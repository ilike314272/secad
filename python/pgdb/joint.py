"""Train P(X, Y) = P(X | Y) P(Y) for one utility and write it as a study for the editor.

    python python/pgdb/joint.py              # fit, test on later years and held-out storms, write the study
    python python/pgdb/joint.py --quick      # fewer posterior draws and no networks

Y, the stress: the daily low of the state. A yearly cycle, and around it a process that switches between regimes, or a GARCH process;
the data choose. X, the units: each trips at a rate that depends on the day's low, on its own record and on a factor that all units
share. Demand follows the low too. Success means that the units left can serve the day's highest demand.

Everything is fitted to days before 2024 outside the two held-out storms, and tested on the rest.
The trips are inferred from hourly output (see build.py). Peaking units that just end their run look the same, so the model learns
from units that run most of the year, and peaking units get the trip rate of an average such unit. Some planned stops remain, which
makes the result pessimistic. So does leaving out imports. Leaving out common causes and partial losses makes it optimistic, and
mattered more in December 2022: see elliott.py. No network is modelled: lines of real systems are not public. Build the database first (build.py), which needs the raw data (tools/data).
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if __package__ in (None, ""):
    sys.path.insert(0, str(ROOT / "python"))

import pgprob  # noqa: E402
from pgprob import hazard, learn, stress  # noqa: E402

STATE, AUTHORITY = "KY", "LGEE"
FROM = "2015-01-01"    # trips: units ran differently before; their rate has been steady since
MOSTLY = 0.55          # share of a year's days with the unit at risk that makes it one that runs most of the year
UTILITIES = ("Louisville Gas & Electric Co", "Kentucky Utilities Co")
DRAWS = 200            # of the posterior, in the study
TEMPERATURE, SHARED, DEMAND = 1, 2, 3  # drivers
START_DAY, DAYS = 10, 14               # of the study: 11 to 24 January
# Distances of the daily low below (-1) or above (1) these °C raise the trip rate. The first differs between states.
COLD = [(0, -1), (-10, -1), (-20, -1)]
HEAT = (20, 1)


class Source:
    def __init__(self, root, raw):
        import duckdb
        self.root, self.raw, self.c = Path(root), Path(raw), duckdb.connect()
        self.c.execute("SET memory_limit = '4GB'; SET TimeZone = 'UTC'")
        self.holdouts = None

    def rows(self, query, *params):
        got = self.c.execute(query, list(params)).fetchnumpy()
        return {k: np.ma.filled(v, np.nan) if np.ma.isMaskedArray(v) and v.dtype.kind == "f" else np.asarray(v) for k, v in got.items()}

    def weather(self):
        r = self.rows(f"SELECT date, tmin FROM '{(self.root / 'weather').as_posix()}/*.parquet' WHERE state = ? ORDER BY date", STATE)
        return r["date"].astype("datetime64[D]"), r["tmin"]

    def state_days(self):
        """Weather, units at risk and trips of every state and day, with the index of its split."""
        folder = self.root / "states"
        meta = json.loads((folder / "meta.json").read_text())
        self.holdouts, self.start = [np.array(h, "datetime64[D]") for h in meta["holdouts"]], np.datetime64(meta["validation_from"], "D")
        x = np.load(folder / "vectors.npy") * np.array(meta["sd"]) + np.array(meta["mean"])
        self.c.execute(f"""CREATE OR REPLACE TABLE steady AS WITH k AS (SELECT *, year(date) AS y FROM '{(self.root / 'unit_days/keys.parquet').as_posix()}'),
            days AS (SELECT y, count(DISTINCT date) AS days FROM k GROUP BY y), mostly AS (SELECT plant, unit, y FROM k JOIN days USING (y) GROUP BY plant, unit, y, days HAVING count(*) >= {MOSTLY} * days)
            SELECT state, date, plant, unit, split, events FROM k JOIN mostly USING (plant, unit, y) WHERE date >= DATE '{FROM}'""")
        k = self.rows(f"""SELECT s.state, s.date, s.split, row, risk, events FROM (SELECT state, date, split, file_row_number AS row FROM read_parquet('{(folder / 'keys.parquet').as_posix()}', file_row_number = true)) s
            JOIN (SELECT state, date, count(*) AS risk, sum(events)::DOUBLE AS events FROM steady GROUP BY ALL) u ON u.state = s.state AND u.date = s.date ORDER BY row""")
        x, y = x[k["row"]], np.stack([k["risk"].astype("f8"), k["events"]], 1)
        return {c: x[:, i] for i, c in enumerate(meta["columns"])}, y, k["state"].astype(str), k["date"].astype("datetime64[D]"), k["split"].astype(str)

    def fleet(self, day="9999-12-31"):
        """Generators of the utilities as last reported by that day: plant, id, winter capacity, technology."""
        path = (self.raw / "pudl/core_eia860m__changelog_generators.parquet").as_posix()
        return self.rows(f"""WITH latest AS (SELECT *, row_number() OVER (PARTITION BY plant_id_eia, generator_id ORDER BY report_date DESC) AS k FROM '{path}' WHERE report_date <= DATE '{day}')
            SELECT plant_id_eia AS plant, plant_name_eia AS name, generator_id AS unit, winter_capacity_mw AS mw, technology_description AS kind FROM latest
            WHERE k = 1 AND utility_name_eia IN {UTILITIES} AND operational_status = 'existing' AND generator_retirement_date IS NULL AND winter_capacity_mw > 0 ORDER BY 1, 3""")

    def unit_days(self, plants):
        return self.rows(f"SELECT plant, unit, date, split, events FROM steady WHERE state = ? AND plant IN ({', '.join(map(str, plants))}) ORDER BY plant, unit, date", STATE)

    def outages(self, plants):
        """Hours until a unit ran again, for every trip of a unit that runs most of the year, before validation."""
        path, zone = (self.raw / "pudl/core_epacems__hourly_emissions.parquet").as_posix(), f"plant_id_epa IN ({', '.join(map(str, plants))})"
        return self.rows(f"""WITH h AS (SELECT plant_id_epa AS plant, emissions_unit_id_epa AS unit, operating_datetime_utc AS t, coalesce(operating_time_hours, 0) > 0 AS on_, gross_load_mw AS mw
                FROM '{path}' WHERE {zone} AND state = ?),
            s AS (SELECT *, max(mw) OVER (PARTITION BY plant, unit) AS capacity, count(*) FILTER (on_) OVER w AS ran, max(mw) OVER (PARTITION BY plant, unit ORDER BY t ROWS BETWEEN 3 PRECEDING AND 1 PRECEDING) AS recent,
                min(t) FILTER (on_) OVER (PARTITION BY plant, unit ORDER BY t ROWS BETWEEN 1 FOLLOWING AND UNBOUNDED FOLLOWING) AS back
                FROM h WINDOW w AS (PARTITION BY plant, unit ORDER BY t ROWS BETWEEN 24 PRECEDING AND 1 PRECEDING))
            SELECT date_diff('hour', t, back)::DOUBLE AS hours FROM s SEMI JOIN steady b ON b.plant = s.plant AND b.unit = s.unit AND year(b.date) = year(s.t) WHERE t >= DATE '{FROM}' AND NOT on_ AND ran = 24 AND recent >= 0.5 * capacity AND back IS NOT NULL AND t < ?""", STATE, self.start.astype(object))["hours"]

    def demand(self):
        """Highest hourly demand of each local day with all its hours."""
        path = (self.raw / "eia930/core_eia930__hourly_operations.parquet").as_posix()
        r = self.rows(f"""SELECT (datetime_utc - INTERVAL 6 HOUR)::DATE AS date, max(demand_adjusted_mwh) AS mw FROM '{path}' WHERE balancing_authority_code_eia = ?
            AND demand_adjusted_mwh BETWEEN 1500 AND 9000 GROUP BY 1 HAVING count(*) = 24 ORDER BY 1""", AUTHORITY)
        return r["date"].astype("datetime64[D]"), r["mw"]


def day_of_year(dates):
    return (dates - dates.astype("datetime64[Y]")).astype(float)


# --- P(Y) ------------------------------------------------------------------------------------------------------------------

def fit_stress(dates, low, split, say, report, draws):
    train = dates < split
    season, u = stress.fit_season(dates[train], low[train])
    later = stress.deviations(season, dates[~train], low[~train])
    candidates = {"one process": stress.fit_regimes(u, 1), "2 regimes": stress.fit_regimes(u, 2), "3 regimes": stress.fit_regimes(u, 3), "GARCH": stress.fit_garch(u)}
    say(f"\nP(Y): daily low of {STATE}. {train.sum():,} days to fit, {(~train).sum():,} later ones to test")
    say(f"  {'':14}{'BIC above best':>16}{'log score, later':>18}{'calibration gap':>17}{'days below 1%':>15}")
    best = min(c.bic for c in candidates.values())
    table = {"climatology": [None, float(stress._log_normal(later, 0, 1).mean()), stress.calibration(pgprob.Dist("normal").cdf(later)), float((pgprob.Dist("normal").cdf(later) < 0.01).mean())]}
    for name, c in candidates.items():
        score, below = c.score(np.r_[u[-30:], later])  # the last days before set the scene
        score, below = score[30:], below[30:]
        table[name] = [float(c.bic - best), float(score.mean()), stress.calibration(below), float((below < 0.01).mean())]
    for name, (bic, score, gap, tail) in table.items():
        say(f"  {name:14}{'' if bic is None else f'{bic:.1f}':>16}{score:>18.4f}{gap:>17.3f}{tail:>15.2%}")
    name = min(candidates, key=lambda n: candidates[n].bic)
    chosen = candidates[name]
    if isinstance(chosen, stress.Garch):
        _, posterior, chains = stress.fit_garch(u, 4, draws, draws)
    else:
        posterior, chains = stress.sample_regimes(u, chosen, 4, draws, draws)
        for i in range(chosen.k):
            say(f"  Regime {i + 1}: {chosen.share[i]:.0%} of days, {chosen.days[i]:.1f} days at a time, {chosen.level[i] * season.spread:+.1f} °C from normal, spread {chosen.sigma[i] * season.spread:.1f} °C")
    say(f"  Chosen: {name}. Posterior: R-hat {chains.rhat.max():.3f}, at least {chains.ess.min():.0f} effective draws, {chains.divergent} divergent")
    report["stress"] = {"table": table, "chosen": name, "rhat": float(chains.rhat.max()), "ess": float(chains.ess.min())}
    return season, chosen, posterior


# --- P(X | Y) ------------------------------------------------------------------------------------------------------------

def terms(low, dates):
    """Inputs shared by all states, and those with effects that differ between them."""
    w = 2 * math.pi * day_of_year(dates) / stress.YEAR
    shared = [hazard.hinge(low, ref, side) for ref, side in [*COLD[1:], HEAT]]
    return np.stack(shared, 1), np.stack([np.ones(len(low)), np.sin(w), np.cos(w), hazard.hinge(low, *COLD[0])], 1)


def fit_trips(data, say, report, draws, quick):
    f, y, state, dates, split = data
    risk, events = y[:, 0], y[:, 1]
    shared, varying = terms(f["tmin"], dates)
    train, start = split == "train", time.time()
    names = [f"low below {COLD[1][0]} °C", f"low below {COLD[2][0]} °C", f"low above {HEAT[0]} °C"]
    h = hazard.fit_hazard(events[train], risk[train], state[train], shared[train], varying[train], names, ["level", "season sin", "season cos", "low below 0 °C"], warmup=draws, draws=draws)
    say(f"\nP(X | Y): trips of units in {len(h.groups)} states, {train.sum():,} state-days with {int(events[train].sum()):,} trips; sampled in {time.time() - start:.0f} s")
    say(f"  R-hat {h.chains.rhat.max():.3f}, at least {h.chains.ess.min():.0f} effective draws, {h.chains.divergent} divergent")
    g = h.groups.index(STATE)
    for name, x in [*zip(names, h.beta.T), (f"low below 0 °C, {STATE}", h.theta[:, g, 3]), ("spread of the shared factor", h.shared_sigma)]:
        say(f"  {name:30}{x.mean():+.4f} ± {x.std():.4f}")
    # Expected trips by the posterior mean of the rate, for all rows.
    rate = np.empty(len(y))
    for i, s in enumerate(h.groups):
        at = state == s
        rate[at] = np.exp(h.beta @ shared[at].T + h.theta[:, i] @ varying[at].T).mean(0)
    kappa = h.kappa.mean()
    models = {"this model": (rate, kappa)}
    month = dates.astype("datetime64[M]").astype(int) % 12
    cell = np.unique(state, return_inverse=True)[1] * 12 + month
    overall = events[train].sum() / risk[train].sum()
    hit, n = np.bincount(cell[train], events[train], cell.max() + 1), np.bincount(cell[train], risk[train], cell.max() + 1)
    models["state and month average"] = (((hit + 5) / (n + 5 / overall))[cell], None)
    if not quick:
        # A network that may use every weather input, as a check that no strong effect is missing.
        start, x = time.time(), np.column_stack([*f.values(), np.log(np.maximum((hit / np.maximum(n, 1))[cell], 1e-4))])
        years = dates.astype("datetime64[Y]").astype(int) + 1970
        tune = train & (years >= years[train].max() - 1)
        fit = train & ~tune
        net = learn.Net((32, 32), members=4, epochs=20, batch=1024, patience=4).fit(x[fit], events[fit], np.log(risk[fit]), (x[tune], events[tune], np.log(risk[tune])))
        models["neural network"] = (np.exp(net.predict(x)[0]), None)
        say(f"  Network trained in {time.time() - start:.0f} s")
    say(f"  {'Log score per state-day':30}{'later years':>14}{'storms':>10}   (higher is better)")
    report["trips"] = {"rhat": float(h.chains.rhat.max()), "ess": float(h.chains.ess.min()), "score": {}}
    for name, (r, k) in models.items():
        k = k or dispersion(events[train], r[train] * risk[train])
        score = [float(hazard.count_logpmf(events[at], r[at] * risk[at], k).mean()) for at in (split == "validation", split == "holdout")]
        report["trips"]["score"][name] = score
        say(f"  {name:30}{score[0]:>14.4f}{score[1]:>10.4f}")
    at = split == "validation"
    say(f"  Later years: {events[at].sum():,.0f} trips, expected {(rate * risk)[at].sum():,.0f}")
    report["trips"]["later"] = [float(events[at].sum()), float((rate * risk)[at].sum())]
    say(f"  Held-out storms, {STATE}:")
    for i in np.flatnonzero((split == "holdout") & (state == STATE) & (f["tmin"] < -10)):
        p = np.cumsum(np.exp(hazard.count_logpmf(np.arange(200.0), rate[i] * risk[i], kappa)))
        say(f"    {dates[i]}  low {f['tmin'][i]:6.1f} °C: {int(events[i])} of {int(risk[i])} units tripped, expected {rate[i] * risk[i]:.1f}, 90% range {np.searchsorted(p, 0.05)} to {np.searchsorted(p, 0.95)}")
    return h


def dispersion(events, mean):
    """kappa that best explains the counts around this mean."""
    grid = np.geomspace(0.3, 300, 40)
    return float(grid[np.argmax([hazard.count_logpmf(events, mean, k).sum() for k in grid])])


def fit_units(source, h, dates, low, plants, say, draws):
    """What each unit adds to the log trip rate of its state, as a second level below the states."""
    r = source.unit_days(plants)
    day, train = r["date"].astype("datetime64[D]"), r["split"].astype(str) == "train"
    recent = train
    at = np.searchsorted(dates, day[recent])
    shared, varying = terms(low[at], day[recent])
    g = h.groups.index(STATE)
    rate = np.exp(shared @ h.beta.mean(0) + varying @ h.theta[:, g].mean(0))
    unit = np.array([f"{p} {u}" for p, u in zip(r["plant"][recent], r["unit"][recent])])
    names, at = np.unique(unit, return_inverse=True)
    expected, seen = np.bincount(at, rate), np.bincount(at, r["events"][recent].astype(float))
    # One row per unit: its trips against those expected of an average unit on the same days.
    u = hazard.fit_hazard(seen, expected, names, spread=1.0, warmup=draws, draws=draws)
    say(f"\nUnits: {int(seen.sum())} trips of {len(names)} units that run most of the year, expected {expected.sum():.0f} of average ones. Spread between units: a factor of {math.exp(u.tau.mean()):.1f}")
    return dict(zip(names.tolist(), u.theta[:, :, 0].T)), u.mu[:, 0] + u.tau[:, 0] * np.random.default_rng(1).standard_normal(len(u.mu))


# --- demand --------------------------------------------------------------------------------------------------------------

def fit_demand(source, dates, low, say, report, until=None):
    """Highest demand of a winter day as level (1 + effects of the low), and how the rest varies from day to day. Uses the days
    before `until`, and gives the level at that time."""
    day, mw = source.demand()
    at = np.searchsorted(dates, day)
    ok = (at < len(dates)) & (dates[np.minimum(at, len(dates) - 1)] == day) & np.isin(day.astype("datetime64[M]").astype(int) % 12, (11, 0, 1))
    day, mw, t = day[ok], mw[ok], low[at[ok]]
    year = (day - (day[-1] if until is None else until)).astype(float) / stress.YEAR

    def fit(rows):
        best = None
        for cold, deep in [(a, b) for a in range(0, 16, 2) for b in range(-12, -2, 2)]:
            a = np.stack([np.ones(len(t)), year, hazard.hinge(t, cold, -1), hazard.hinge(t, deep, -1)], 1)
            c, *_ = np.linalg.lstsq(a[rows], mw[rows], rcond=None)
            rest = mw - a @ c
            if best is None or rest[rows].var() < best[0]:
                best = rest[rows].var(), (cold, deep), c, rest
        return best[1:]
    train = day < source.start
    _, _, rest = fit(train)
    later, coldest = rest[~train], rest[~train & (t < -12)]
    used = np.ones(len(t), bool) if until is None else day < until  # demand has grown of late, so the study uses all days
    (cold, deep), c, rest = fit(used)
    day, t, rest = day[used], t[used], rest[used]
    follows = np.diff(day).astype(int) == 1
    b = np.corrcoef(rest[:-1][follows], rest[1:][follows])[0, 1]
    out = {"level": float(c[0]), "cold": [[cold, float(c[2] / c[0])], [deep, float(c[3] / c[0])]], "sigma": float(rest.std() / c[0]), "reversion_hours": float(-24 / math.log(b))}
    say(f"\nDemand in winter: {c[0]:,.0f} MW on a mild day, {c[2]:+.0f} MW per °C of the low below {cold} °C, {c[3]:+.0f} more below {deep} °C, {c[1]:+.0f} MW per year, the rest ± {rest.std():.0f} MW")
    say(f"  Fitted to days before {source.start} only, later winters are off by {later.mean():+.0f} ± {later.std():.0f} MW, and {len(coldest)} days below -12 °C by {coldest.mean():+.0f} ± {coldest.std():.0f} MW. With all days that becomes {rest[t < -12].mean():+.0f} ± {rest[t < -12].std():.0f} MW")
    report["demand"] = {**out, "later": [float(later.mean()), float(later.std())], "later_cold": [float(coldest.mean()), float(coldest.std())]}
    return out


# --- the study ---------------------------------------------------------------------------------------------------------------

def make_study(season, weather, weather_draws, h, units, new_unit, fleet, repair, demand, seed=1, start_day=START_DAY, days=DAYS):
    from pgweb import study_pb2 as pb
    rng = np.random.default_rng(seed)
    s = pb.Study(name="Kentucky cold spell")
    s.buses.add(id=1, name="LG&E and KU system", x=38, y=20, base_kv=345)
    pick = rng.permutation(len(h.beta))[:DRAWS]

    def uncertain(name, x):
        """Adds draws minus their mean and returns the id and the mean."""
        x = np.asarray(x, "f8")
        mean = float(x.mean())
        s.uncertain.add(id=len(s.uncertain) + 1, name=name, draws=x - mean)
        return len(s.uncertain), mean
    # Y
    t = s.drivers.add(id=TEMPERATURE, name="Daily low", unit="°C", mean=season.level, yearly_swing=season.swing, yearly_peak_day=season.peak, spread_swing=season.spread_swing, spread_peak_day=season.spread_peak)
    half = season.swing2 * math.cos(4 * math.pi / stress.YEAR * (start_day + days / 2 - season.peak2))  # the half-yearly wave hardly changes within the study
    t.mean += half
    chosen = rng.permutation(len(weather_draws))[:DRAWS]
    t.uncertain, _ = uncertain("Average low", [weather_draws[i].mean * season.spread for i in chosen])
    if isinstance(weather, stress.Garch):
        t.sigma, t.reversion_hours, t.mean = weather.sigma * season.spread, -24 / math.log(weather.phi), t.mean + weather.mean * season.spread
        t.garch.alpha, t.garch.beta, t.garch.gamma, t.garch.hours = weather.alpha, weather.beta, weather.gamma, 24
    else:
        s.regime_hours = 24
        names = {1: ["Usual"], 2: ["Cold", "Mild"], 3: ["Cold", "Usual", "Warm"]}[weather.k]
        for i, name in enumerate(names):
            s.regimes.add(name=name, days=weather.days[i], next=weather.move[i])
            t.regimes.add(level=weather.level[i] * season.spread, sigma=weather.sigma[i] * season.spread, reversion_hours=24 * weather.reversion[i])
    sigma = float(h.shared_sigma.mean())
    s.drivers.add(id=SHARED, name="Shared conditions", mean=-sigma ** 2 / 2, sigma=sigma, reversion_hours=24)
    s.drivers.add(id=DEMAND, name="Demand level", unit="pu", sigma=demand["sigma"], reversion_hours=demand["reversion_hours"])
    # X given Y
    g, middle = h.groups.index(STATE), 2 * math.pi * (start_day + days / 2) / stress.YEAR
    level, log_rate = uncertain("Trip rate of the state", h.theta[pick, g, :3] @ [1, math.sin(middle), math.cos(middle)])
    effects = []
    for (reference, _), x in zip(COLD, (h.theta[pick, g, 3], h.beta[pick, 0], h.beta[pick, 1])):
        effects.append((reference, *uncertain(f"Effect of lows below {reference} °C", x)))
    for i, (name, mw, key) in enumerate(fleet):
        unit = s.generators.add(id=i + 1, name=name, bus=1, x=6 + 11 * (i % 8) - 1.8 * (i // 8), y=26 + 10 * (i // 8), capacity_mw=mw)  # so that lines pass between units and names
        if key is None:
            continue  # water power: small, and not in the data on trips
        draws = units.get(key, new_unit)
        own, shift = uncertain(f"Trip rate of {name}", draws[pick] + s.uncertain[level - 1].draws)
        r = unit.reliability
        r.failures_per_year, r.repair_hours, r.uncertain = 365 * math.exp(log_rate + shift), repair, own
        for reference, id, mean in effects:
            r.effects.add(driver=TEMPERATURE, coefficient=mean, reference=reference, side=pb.BELOW, uncertain=id)
        r.effects.add(driver=SHARED, coefficient=1)
    del s.uncertain[level - 1]  # it is part of every unit's own number now
    load = s.loads.add(id=1, name="Highest demand of the day", bus=1, x=38, y=12, demand_mw=demand["level"])
    for reference, coefficient in demand["cold"]:
        load.demand_effects.add(driver=TEMPERATURE, coefficient=coefficient, reference=reference, side=pb.BELOW)
    load.demand_effects.add(driver=DEMAND, coefficient=1)
    s.targets.add(quantity=pb.UNSERVED_MW, comparison=pb.AT_MOST, threshold=0, when=pb.EVERY_STEP)
    s.givens.add(quantity=pb.DRIVER_VALUE, element=TEMPERATURE, comparison=pb.AT_MOST, threshold=-15)
    s.run.scenarios, s.run.steps, s.run.hours_per_step, s.run.start_hour, s.run.seed = 200_000, days, 24, 24 * start_day, 1
    return s


def arrange(fleet):
    """(name, MW, key in the trip data or None) of every unit. A combined cycle's steam turbine counts with its gas turbines."""
    out, water = [], 0.0
    rows = list(zip(*(fleet[k].tolist() for k in ("plant", "name", "unit", "mw", "kind"))))
    for plant, name, unit, mw, kind in rows:
        name = name.replace(" (KY)", "")
        if "Solar" in kind:
            continue  # nothing on a winter evening or morning peak
        if "Hydro" in kind:
            water += mw
        elif unit.endswith("S") and "Combined" in kind:
            continue
        else:
            steam = [r for r in rows if r[0] == plant and r[2] == unit[:-1] + "S"] if "Combined" in kind else []
            mates = [r for r in rows if r[0] == plant and "Combined" in r[4] and r[2][:-1] == unit[:-1] and not r[2].endswith("S")]
            out.append((f"{name} {unit}", mw + sum(r[3] for r in steam) / max(1, len(mates)), f"{plant} {unit}"))
    return out + [("Water power", water, None)]


def check(s, dates, low, say, report):
    """The engine on the finished study, against history, a rare event two ways, and the two storms."""
    from pgweb import engine, study_pb2 as pb
    r = engine.run(s)

    def line(e, c):
        return f"{e.probability:.2%}   90% credible {c.low:.2%} to {c.high:.2%}"
    say(f"\nThe study: {DAYS} days from {np.datetime64('2026-01-01') + START_DAY} with {len(s.generators)} units, {r.scenarios:,} scenarios in {r.elapsed_seconds:.2f} s")
    say(f"  P(Y)      a low of {s.givens[0].threshold:g} °C or less        {line(r.given, r.given_range)}")
    say(f"  P(X | Y)  own units cover demand        {line(r.joint, r.joint_range)}")
    say(f"  P(X, Y)   both                          {line(r.both, r.both_range)}")
    years = dates.astype("datetime64[Y]").astype(int) + 1970
    day = day_of_year(dates)
    window = (day >= START_DAY) & (day < START_DAY + DAYS)
    coldest = np.array([low[window & (years == y)].min() for y in np.unique(years[window])])
    seen = [(int((coldest <= x).sum()), x) for x in (-10, -15, -20)]
    say(f"  The coldest of these {DAYS} days against {len(coldest)} years of history:")
    plain = pb.Study.FromString(s.SerializeToString())
    del plain.givens[:]
    del plain.targets[:]
    plain.targets.add(quantity=pb.DRIVER_VALUE, element=TEMPERATURE, comparison=pb.AT_MOST)
    model = []
    for n, x in seen:
        plain.targets[0].threshold = x
        e = engine.run(plain)
        model.append(e.joint.probability)
        say(f"    {x} °C or less: {n / len(coldest):.0%} of years, model {e.joint.probability:.1%}")
    say(f"    Average low {low[window].mean():.1f} °C, model {np.mean(e.drivers[0].mean):.1f} °C")
    report["study"] = {"stress": r.given.probability, "success_given_stress": r.joint.probability, "both": r.both.probability, "history": [n / len(coldest) for n, _ in seen], "model": model}
    # A failure about once in a thousand: plain sampling against moved samples with weights.
    rare = pb.Study.FromString(s.SerializeToString())
    del rare.givens[:]
    del rare.targets[:]
    rare.targets.add(quantity=pb.UNSERVED_MW, threshold=2000)
    rare.run.scenarios = 2_000_000
    a = engine.run(rare)
    rare.run.scenarios, rare.run.failure_boost = 500_000, 2
    b = engine.run(rare)
    say(f"  Rare event (2,000 MW short): {a.joint.probability:.2e} ± {a.joint_range.sampling_error:.1e} from 2,000,000 plain scenarios, {b.joint.probability:.2e} ± {b.joint_range.sampling_error:.1e} from 500,000 weighted ones")
    report["rare"] = [a.joint.probability, a.joint_range.sampling_error, b.joint.probability, b.joint_range.sampling_error]
    # The storms: the real lows, seen by a model that never saw them, for the units of today.
    for name, first, last in (("Uri", "2021-02-08", "2021-02-21"), ("Elliott", "2022-12-20", "2022-12-27"), ("a mild January week", "2023-01-10", "2023-01-17")):
        storm = pb.Study.FromString(s.SerializeToString())
        del storm.givens[:]
        at = (dates >= np.datetime64(first)) & (dates <= np.datetime64(last))
        storm.drivers[0].ClearField("regimes")
        storm.drivers[0].ClearField("garch")
        storm.drivers[0].observed[:] = low[at].tolist()
        storm.run.steps, storm.run.start_hour = int(at.sum()), 24 * float(day[at][0])
        if storm.run.start_hour + 24 * storm.run.steps > 8784:
            storm.run.start_hour = 0
        e = engine.run(storm)
        say(f"  With the lows of {name} (down to {low[at].min():.1f} °C): own units cover demand with {line(e.joint, e.joint_range)}")
        report["study"][name] = [e.joint.probability, e.joint_range.low, e.joint_range.high]
    return r


def train(root, raw, target, quick=False, say=print):
    report, source = {}, Source(root, raw)
    dates, low = source.weather()
    data = source.state_days()
    draws = 200 if quick else 500
    season, weather, weather_draws = fit_stress(dates, low, source.start, say, report, 200 if quick else 400)
    h = fit_trips(data, say, report, draws, quick)
    fleet = arrange(source.fleet())
    plants = sorted({int(k.split()[0]) for _, _, k in fleet if k})
    units, new_unit = fit_units(source, h, dates, low, plants, say, draws)
    outages = source.outages(plants)
    short = np.minimum(outages, 14 * 24)
    repair = float(short.mean())
    say(f"Outages after a trip: {len(outages):,}, median {np.median(outages):.0f} h, average {repair:.0f} h when those over two weeks count as two weeks")
    demand = fit_demand(source, dates, low, say, report)
    s = make_study(season, weather, weather_draws, h, units, new_unit, fleet, repair, demand)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(s.SerializeToString(deterministic=True))
    say(f"\nFleet: {len(fleet)} units, {sum(mw for _, mw, _ in fleet):,.0f} MW in winter. Wrote {target} ({target.stat().st_size / 1024:.0f} KB)")
    check(s, dates, low, say, report)
    (Path(root) / "joint.json").write_text(json.dumps(report, indent=1))
    return report


def main(argv=None):
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--data", type=Path, default=ROOT / "data/ml")
    p.add_argument("--raw", type=Path, default=ROOT / "data/raw")
    p.add_argument("--study", type=Path, default=ROOT / "apps/web/examples/kentucky.pgstudy")
    p.add_argument("--quick", action="store_true")
    o = p.parse_args(argv)
    train(o.data, o.raw, o.study, o.quick)


if __name__ == "__main__":
    main()
