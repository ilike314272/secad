"""Winter Storm Elliott in Kentucky, 23 December 2022: every number and figure of docs/elliott/report.tex.

    python python/pgdb/elliott.py            # writes docs/elliott/results
    python python/pgdb/elliott.py --quick    # fewer posterior draws, for trying things out

The models of joint.py are fitted again to nothing later than 30 November 2022, for the units that existed then. They are then asked
about the storm. Losses of units that the utility reported are applied one after another, to see what each did to the chance that the
utility's own units cover demand. Reported facts are constants below, with their source. Needs the raw data and the database
(tools/data, build.py).
"""
import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if __package__ in (None, ""):
    sys.path.insert(0, str(ROOT / "python"))

from pgdb import joint  # noqa: E402

CUTOFF = np.datetime64("2022-12-01")
FIRST, STORM, LAST = np.datetime64("2022-12-20"), np.datetime64("2022-12-23"), np.datetime64("2022-12-27")
ALWAYS = 20_000.0  # MW of demand added, so that the unserved power also tells how much is to spare

# Kentucky Public Service Commission, order of 7 January 2025 in case 2023-00422
TRIMBLE_1 = 75 / 370            # share of its output it could give (page 27)
BROWN_3, BROWN_10 = 62, 138     # MW (pages 27 and 28)
GAS = (688, 846)                # MW lost to low gas pressure during the load shed, lowest and highest (page 6)
COAL = {"Trimble County 2": 269, "Mill Creek 4": 120}  # MW (page 7)


class Then(joint.Source):
    """The data as they were at the cutoff, with the storm kept apart."""

    def state_days(self):
        x, y, state, dates, split = super().state_days()
        self.start = CUTOFF
        split = np.where(dates < CUTOFF, "train", np.where((dates >= FIRST) & (dates <= LAST), "holdout", np.where(split == "validation", split, "unused")))
        return x, y, state, dates, split

    def unit_days(self, plants):
        r = super().unit_days(plants)
        r["split"] = np.where(r["date"].astype("datetime64[D]") < CUTOFF, "train", "unused")
        return r

    def hours(self):
        """Hourly balance of the area. `hour` is the end of the hour in Eastern time, counted from midnight on 23 December."""
        eia = self.raw.as_posix()
        r = self.rows(f"""SELECT date_diff('hour', TIMESTAMP '2022-12-23 05:00', datetime_utc)::DOUBLE AS hour, demand_reported_mwh AS demand, demand_forecast_mwh AS forecast, net_generation_reported_mwh AS generation
            FROM '{eia}/eia930/core_eia930__hourly_operations.parquet' WHERE balancing_authority_code_eia = ? AND datetime_utc BETWEEN '2022-12-22 05:00' AND '2022-12-25 05:00' ORDER BY 1""", joint.AUTHORITY)
        n = self.rows(f"""SELECT date_diff('hour', TIMESTAMP '2022-12-23 05:00', datetime_utc)::DOUBLE AS hour, balancing_authority_code_adjacent_eia AS who, -interchange_reported_mwh AS mw
            FROM '{eia}/pudl/core_eia930__hourly_interchange.parquet' WHERE balancing_authority_code_eia = ? AND datetime_utc BETWEEN '2022-12-22 05:00' AND '2022-12-25 05:00'""", joint.AUTHORITY)
        for who in ("PJM", "MISO", "TVA"):
            at = n["who"] == who
            found = dict(zip(n["hour"][at], n["mw"][at]))
            r[who] = np.array([found.get(h, np.nan) for h in r["hour"]])
        return r

    def usual_imports(self):
        """Average net import per winter."""
        path = (self.raw / "eia930/core_eia930__hourly_operations.parquet").as_posix()
        return self.rows(f"""SELECT year(datetime_utc + INTERVAL 1 MONTH)::DOUBLE AS winter, avg(demand_adjusted_mwh - net_generation_adjusted_mwh) AS mw FROM '{path}'
            WHERE balancing_authority_code_eia = ? AND month(datetime_utc) IN (12, 1, 2) AND datetime_utc BETWEEN '2016-12-01' AND '2026-03-01' GROUP BY 1 ORDER BY 1""", joint.AUTHORITY)

    def output(self):
        """Gross output of every unit that reports it, for the hours from noon on 22 December to midnight on 24 December."""
        path = (self.raw / "pudl/core_epacems__hourly_emissions.parquet").as_posix()
        return self.rows(f"""SELECT plant_id_epa AS plant, emissions_unit_id_epa AS unit, date_diff('hour', TIMESTAMP '2022-12-23 05:00', operating_datetime_utc)::DOUBLE + 1 AS hour, coalesce(gross_load_mw, 0)::DOUBLE AS mw
            FROM '{path}' WHERE state = 'KY' AND year = 2022 AND plant_id_epa IN (1355, 1356, 1363, 1364, 1366, 6071) AND operating_datetime_utc BETWEEN '2022-12-22 17:00' AND '2022-12-25 04:00'""")


def winters(dates, low):
    """Lowest daily low of each whole December to February, by the year it ends in."""
    month = dates.astype("datetime64[M]").astype(int) % 12
    year = dates.astype("datetime64[Y]").astype(int) + 1970 + (month == 11)
    at = np.isin(month, (11, 0, 1))
    whole = [y for y in np.unique(year[at]) if (at & (year == y)).sum() >= 90]
    return np.array(whole), np.array([low[at & (year == y)].min() for y in whole])


def table(path, names, *columns):
    """Comma separated, with empty cells where a number is missing."""
    cell = lambda v: "nan" if isinstance(v, (float, np.floating)) and np.isnan(v) else f"{v:.6g}" if isinstance(v, (float, np.floating)) else str(v)  # noqa: E731
    path.write_text("\n".join([",".join(names), *(",".join(map(cell, row)) for row in zip(*columns))]) + "\n", encoding="utf-8", newline="\n")


def run(root, raw, out, quick, say=print):
    from pgweb import engine, study_pb2 as pb
    out.mkdir(parents=True, exist_ok=True)
    number = {}  # what the report quotes: a TeX command for each
    percent = lambda p: "99.9" if 0.9995 <= p < 1 or p == 1 else f"{100 * p:.0f}" if p >= 0.0995 else f"{100 * p:.1f}" if p >= 0.00095 else f"{100 * p:.2f}"  # noqa: E731
    whole = lambda x: f"{x:,.0f}".replace(",", "{,}")  # noqa: E731

    report, source = {}, Then(root, raw)
    dates, low = source.weather()
    data = source.state_days()
    draws = 200 if quick else 500

    # --- what happened ---------------------------------------------------------------------------------------------------
    h = source.hours()
    at = lambda hour: int(np.flatnonzero(h["hour"] == hour)[0])  # noqa: E731
    imports = h["demand"] - h["generation"]
    table(out / "hours.csv", ["hour", "mid", "demand", "forecast", "generation", "pjm", "miso", "tva", "imports"], h["hour"], h["hour"] - 0.5, h["demand"], h["forecast"], h["generation"], h["PJM"], h["MISO"], h["TVA"], imports)
    day = (h["hour"] > 0) & (h["hour"] <= 24)
    top = np.flatnonzero(day)[h["demand"][day].argmax()]
    number |= {"PeakDemand": whole(h["demand"][top]), "PeakHour": f"{h['hour'][top]:.0f}", "PeakGeneration": whole(h["generation"][top]), "PeakImports": whole(imports[top]), "PeakForecast": whole(h["forecast"][top]),
               "ForecastMax": whole(np.nanmax(h["forecast"][day])), "ForecastMiss": whole(h["demand"][top] - np.nanmax(h["forecast"][day])), "GenerationMax": whole(h["generation"][day].max()), "GenerationMin": whole(h["generation"][(h["hour"] >= 12) & (h["hour"] <= 18)].min()),
               "ImportsMax": whole(imports[day].max())}
    usual = source.usual_imports()
    table(out / "imports.csv", ["winter", "mw"], usual["winter"], usual["mw"])
    number["UsualImports"] = whole(usual["mw"][usual["winter"] == 2022][0])
    u = source.output()
    groups = {"cane": [(1363, "7A"), (1363, "7B")], "trimblegas": [(6071, str(i)) for i in range(5, 11)], "trimblecoal": [(6071, "2")], "millfour": [(1364, "4")]}
    hours = np.unique(u["hour"])
    share = {}
    for name, units in groups.items():
        total = np.zeros(len(hours))
        for plant, unit in units:
            rows = (u["plant"] == plant) & (u["unit"] == unit)
            total += np.array([u["mw"][rows & (u["hour"] == t)].sum() for t in hours])
        share[name] = 100 * total / total.max()
    table(out / "units.csv", ["hour", *groups], hours, *share.values())
    say(f"Peak: {h['demand'][top]:,.0f} MW in the hour to {h['hour'][top]:.0f}:00, own generation {h['generation'][top]:,.0f}, net imports {imports[top]:,.0f}")

    # --- the models, as of the cutoff ---------------------------------------------------------------------------------------
    season, weather, weather_draws = joint.fit_stress(dates, low, CUTOFF, say, report, 200 if quick else 400)
    trips = joint.fit_trips(data, say, report, draws, True)
    fleet = joint.arrange(source.fleet(CUTOFF))
    plants = sorted({int(k.split()[0]) for _, _, k in fleet if k})
    units, new_unit = joint.fit_units(source, trips, dates, low, plants, say, draws)
    outages = source.outages(plants)
    repair = float(np.minimum(outages, 14 * 24).mean())
    demand = joint.fit_demand(source, dates, low, say, report, CUTOFF)
    start, days = int((FIRST - FIRST.astype("datetime64[Y]")).astype(int)), int((LAST - FIRST).astype(int)) + 1
    s = joint.make_study(season, weather, weather_draws, trips, units, new_unit, fleet, repair, demand, start_day=start, days=days)
    installed = sum(mw for _, mw, _ in fleet)
    say(f"\nFleet of December 2022: {len(fleet)} units, {installed:,.0f} MW")
    number |= {"Units": str(len(fleet)), "Installed": whole(installed), "TrainDays": whole((dates < CUTOFF).sum()), "Outage": f"{repair:.0f}", "StormLow": f"{-low[dates == STORM][0]:.1f}",
               "StateDays": whole((data[4] == "train").sum()), "TrainTrips": whole(data[1][data[4] == "train", 1].sum())}

    # --- P(Y): how unusual was the cold? -----------------------------------------------------------------------------------
    years, coldest = winters(dates, low)
    cold = pb.Study.FromString(s.SerializeToString())
    del cold.targets[:], cold.givens[:], cold.generators[:], cold.loads[:]
    cold.run.steps, cold.run.start_hour, cold.run.scenarios = 90, 24 * 334, 200_000
    cold.targets.add(quantity=pb.DRIVER_VALUE, element=joint.TEMPERATURE, comparison=pb.AT_MOST, threshold=-20)
    degrees = np.arange(-30, -3.9, 1.0)
    winter = []
    for x in degrees:
        cold.targets[0].threshold = x
        e = engine.run(cold)
        winter.append((e.joint.probability, e.joint_range.low, e.joint_range.high))
    known = years <= 2022
    winter = np.array(winter)
    table(out / "winters.csv", ["low", "p", "lo", "hi", "seen"], degrees, *(100 * winter.T), [100 * float((coldest[known] <= x).mean()) for x in degrees])
    cold.targets[0].threshold = -20.6
    e = engine.run(cold)
    seen = int((coldest[known] <= -20.6).sum())
    say(f"\nP(Y): a winter with a low of -20.6 °C or less: {e.joint.probability:.1%} ({e.joint_range.low:.1%} to {e.joint_range.high:.1%}); {seen} of {known.sum()} winters before, coldest {sorted(zip(coldest, years))[:5]}")
    number |= {"WinterChance": percent(e.joint.probability), "WinterLow": percent(e.joint_range.low), "WinterHigh": percent(e.joint_range.high), "WinterSeen": str(seen), "WinterCount": str(known.sum()), "WinterYears": f"{1 / e.joint.probability:.0f}"}
    week = pb.Study.FromString(s.SerializeToString())
    week.givens[0].threshold, week.run.scenarios = -20.6, 4_000_000
    e = engine.run(week)
    number |= {"WeekStress": percent(e.given.probability), "WeekStressLow": percent(e.given_range.low), "WeekStressHigh": percent(e.given_range.high)}
    say(f"  The same within these {days} days: {e.given.probability:.2%} ({e.given_range.low:.2%} to {e.given_range.high:.2%}). Success given that {e.joint.probability:.1%} ({e.joint_range.low:.1%} to {e.joint_range.high:.1%}), from {e.given.events:,} scenarios")
    number |= {"WeekSuccess": percent(e.joint.probability), "WeekSuccessLow": percent(e.joint_range.low), "WeekSuccessHigh": percent(e.joint_range.high)}
    fail = e.given.probability - e.both.probability
    number["WeekBothFail"] = percent(fail)

    # --- P(X | Y): the lows that came ---------------------------------------------------------------------------------------
    def storm(study, last):
        """The study with the real lows up to a day."""
        r = pb.Study.FromString(study.SerializeToString())
        del r.givens[:]
        r.drivers[0].ClearField("regimes")
        r.drivers[0].ClearField("garch")
        within = (dates >= FIRST) & (dates <= last)
        r.drivers[0].observed[:] = low[within].tolist()
        r.run.steps = int(within.sum())
        return r

    def ask(study):
        """Chance that own units cover demand on 23 December, its range, a function for the chance that at most so many MW are missing
        (negative: to spare), and the 5, 50, 90 and 95% points of that number."""
        study = pb.Study.FromString(study.SerializeToString())
        study.targets[0].when = pb.LAST_STEP
        e = engine.run(study)
        study.loads.add(id=2, name="Always there", bus=1, demand_mw=ALWAYS)
        study.run.scenarios = 1_000_000

        def at_most(mw):
            study.targets[0].threshold = ALWAYS + mw
            return engine.run(study).joint.probability
        quantiles = np.array(engine.run(study).outcomes[0].quantiles) - ALWAYS  # at every 2.5%, too coarse for the tails
        return (e.joint.probability, e.joint_range.low, e.joint_range.high), at_most, np.interp((0.05, 0.5, 0.9, 0.95), np.linspace(0, 1, len(quantiles)), quantiles)

    base = storm(s, STORM)
    stage = {"weather": pb.Study.FromString(base.SerializeToString())}

    def cut_gas(study):
        """Takes the reported power from the units on the pipeline, in proportion to their size."""
        chosen = [g for g in study.generators if g.name in gas_units]
        assert len(chosen) == len(gas_units), [g.name for g in study.generators]
        total = sum(g.capacity_mw for g in chosen)
        for g in chosen:
            g.capacity_mw *= 1 - sum(GAS) / 2 / total

    def after(previous, change):
        r = pb.Study.FromString(stage[previous].SerializeToString())
        change(r)
        return r
    gas_units = ["Cane Run 7A", "Cane Run 7B", *(f"Trimble County {i}" for i in range(5, 11))]

    def known_out(r):
        for g in r.generators:
            if g.name == "Trimble County 1":
                g.capacity_mw *= TRIMBLE_1
            elif g.name == "E W Brown 10":
                g.capacity_mw = max(0.0, g.capacity_mw - BROWN_10)
            elif g.name == "E W Brown 3":
                g.capacity_mw -= BROWN_3
    stage["known"] = after("weather", known_out)
    stage["gas"] = after("known", cut_gas)

    def coal(r):
        for g in r.generators:
            g.capacity_mw -= COAL.get(g.name, 0)
    stage["coal"] = after("gas", coal)
    no_failures = pb.Study.FromString(base.SerializeToString())
    for g in no_failures.generators:
        g.ClearField("reliability")
    stage["sound"] = no_failures
    no_shared = pb.Study.FromString(base.SerializeToString())
    no_shared.drivers[joint.SHARED - 1].mean = 0  # the same average rate, without days on which many units trip
    no_shared.drivers[joint.SHARED - 1].sigma = 1e-9
    stage["alone"] = no_shared

    capacity = {k: sum(g.capacity_mw for g in r.generators) for k, r in stage.items()}
    grid = np.arange(-2500, 2501, 100.0)
    curves, chance, real = {}, {}, imports[top]
    say(f"\nP(X | Y) on {STORM} with a low of {low[dates == STORM][0]:.1f} °C: own units cover demand")
    for name, study in stage.items():
        (p, lo, hi), at_most, middle = ask(study)
        if name in ("weather", "known", "gas", "coal"):
            curves[name] = [100 * at_most(x) for x in grid]
        usual_p, real_p = at_most(usual["mw"][usual["winter"] == 2022][0]), at_most(real)
        chance[name] = p
        say(f"  {name:8} {capacity[name]:7,.0f} MW: {p:6.1%} ({lo:.1%} to {hi:.1%}), with usual imports {usual_p:.1%}, with the real {real:,.0f} MW {real_p:.1%}; MW missing {middle[0]:,.0f} / {middle[1]:,.0f} / {middle[3]:,.0f}")
        key = name.capitalize()
        number |= {f"{key}P": percent(p), f"{key}Low": percent(lo), f"{key}High": percent(hi), f"{key}Usual": percent(usual_p), f"{key}Real": percent(real_p), f"{key}Capacity": whole(capacity[name]),
                   f"{key}Missing": whole(abs(middle[1])), f"{key}MissingHigh": whole(abs(middle[3])), f"{key}Beyond": percent(1 - real_p)}
        if name == "weather":
            spare = -float(middle[1])
    table(out / "curves.csv", ["mw", *curves], grid, *curves.values())
    whole_week = engine.run(storm(s, LAST))
    number |= {"StormP": percent(whole_week.joint.probability), "StormLowP": percent(whole_week.joint_range.low), "StormHighP": percent(whole_week.joint_range.high)}
    say(f"  All of {FIRST} to {LAST}: {whole_week.joint.probability:.1%} ({whole_week.joint_range.low:.1%} to {whole_week.joint_range.high:.1%})")
    # What a cut of the gas supply adds, if it came with such cold this often. The chance itself is an assumption.
    chances = (0, 0.1, 0.25, 0.5)
    mixed = [(1 - c) * chance["known"] + c * chance["gas"] for c in chances]
    number |= {f"Cut{n}": percent(p) for n, p in zip(("None", "Tenth", "Quarter", "Half"), mixed)}
    say("  With a gas cut in " + ", ".join(f"{c:.0%} of such storms {p:.1%}" for c, p in zip(chances, mixed)))

    # Demand alone
    scale = demand["level"] * (1 + sum(c * max(0, ref - low[dates == STORM][0]) for ref, c in demand["cold"]))
    sd = demand["level"] * demand["sigma"]
    z = (h["demand"][top] - scale) / sd
    say(f"\nDemand on {STORM}: model {scale:,.0f} ± {sd:,.0f} MW, real {h['demand'][top]:,.0f} ({z:+.1f} sd), operator's forecast {np.nanmax(h['forecast'][day]):,.0f}")
    number |= {"LaterMiss": whole(report["demand"]["later"][0]), "LaterColdMiss": whole(report["demand"]["later_cold"][0]), "ModelDemand": whole(scale), "ModelDemandSd": whole(sd), "ModelDemandGap": whole(h["demand"][top] - scale), "ModelDemandZ": f"{z:.1f}"}

    # From all the units to what they gave
    losses = [("Installed, winter", installed), ("Trimble County 1, broken since before the storm", -(1 - TRIMBLE_1) * next(m for n, m, _ in fleet if n == "Trimble County 1")), ("Brown 10 and 3, not due to the weather", -(BROWN_10 + BROWN_3)),
              ("Low gas pressure at Cane Run and Trimble County", -sum(GAS) / 2), ("Frozen: Trimble County 2 and Mill Creek 4", -sum(COAL.values()))]
    rest = h["generation"][top] - sum(v for _, v in losses)
    # From the middle of what the model expected to what happened. What is left over are failures beyond those it expected anyway.
    steps = [("expected", -spare), ("demand", h["demand"][top] - scale), ("trimble", -losses[1][1]), ("brown", -losses[2][1]), ("gas", -losses[3][1]), ("coal", -losses[4][1])]
    steps.append(("other", spare + imports[top] - sum(v for _, v in steps[1:])))
    ends = spare - np.cumsum([0, *(v for _, v in steps[1:])])  # MW to spare after each step
    table(out / "bridge.csv", ["step", "from", "to", "mw"], [n for n, _ in steps[1:]], ends[:-1], ends[1:], [v for _, v in steps[1:]])
    number |= {f"Raw{n}": f"{v:.0f}" for n, v in zip("ABCDEFG", ends)}
    number |= {"BridgeOther": whole(steps[-1][1]), "Swing": whole(spare + imports[top])}
    say(f"\nFrom {spare:,.0f} MW to spare to {imports[top]:,.0f} missing: " + ", ".join(f"{n} {v:,.0f}" for n, v in steps[1:]))
    say("\nCapacity to output: " + ", ".join(f"{n} {v:+,.0f}" for n, v in losses) + f", the rest {rest:+,.0f}, output {h['generation'][top]:,.0f}")
    number |= {"LossTrimble": whole(-losses[1][1]), "LossBrown": whole(BROWN_10 + BROWN_3), "LossGas": whole(sum(GAS) / 2), "LossCoal": whole(sum(COAL.values())), "LossRest": whole(-rest), "LossReported": whole(-sum(v for _, v in losses[1:])), "LossAll": whole(installed - h["generation"][top])}

    # --- trips in every state ----------------------------------------------------------------------------------------------
    f, y, state, when, split = data
    risk, events = y[:, 0], y[:, 1]
    storm_rows = np.flatnonzero(split == "holdout")
    shared, varying = joint.terms(f["tmin"][storm_rows], when[storm_rows])
    rng = np.random.default_rng(1)
    groups_ = np.array([trips.groups.index(x) for x in state[storm_rows]])
    pick = rng.integers(0, len(trips.beta), 20_000)
    rate = np.exp(trips.beta[pick] @ shared.T + np.einsum("dsj,sj->ds", trips.theta[pick][:, groups_], varying))  # draws by rows
    kappa = np.broadcast_to(np.asarray(trips.kappa).reshape(-1), (len(trips.beta),))[pick] if np.size(trips.kappa) > 1 else np.full(len(pick), float(np.mean(trips.kappa)))
    count = rng.poisson(rate * risk[storm_rows] * rng.gamma(kappa[:, None], 1 / kappa[:, None], rate.shape))
    say("\nTrips of all states that run most of the year: seen, expected, 90% range")
    rows = []
    for d in np.arange(FIRST, LAST + 1):
        here = when[storm_rows] == d
        total = count[:, here].sum(1)
        rows.append((int((d - STORM).astype(int)) + 23, int(events[storm_rows][here].sum()), float(total.mean()), *map(float, np.quantile(total, (0.05, 0.95))), int(risk[storm_rows][here].sum())))
        say(f"  {d}: {rows[-1][1]:4d} of {rows[-1][5]:,}, expected {rows[-1][2]:.0f}, {rows[-1][3]:.0f} to {rows[-1][4]:.0f}")
    table(out / "trips.csv", ["day", "seen", "expected", "lo", "hi", "risk"], *zip(*rows))
    worst = [(when[storm_rows] == d) for d in (STORM, STORM + 1)]
    both = worst[0] | worst[1]
    by = {}
    for x in np.unique(state[storm_rows]):
        here = both & (state[storm_rows] == x)
        total = count[:, here].sum(1)
        by[x] = (int(events[storm_rows][here].sum()), float(total.mean()), float(np.quantile(total, 0.05)), float(np.quantile(total, 0.95)), int(risk[storm_rows][here].sum() / 2))
    inside = np.mean([b[2] <= b[0] <= b[3] for b in by.values()])
    order = sorted(by, key=lambda x: -by[x][0])[:12]
    table(out / "states.csv", ["state", "place", "seen", "expected", "lo", "hi"], order, range(len(order)), *zip(*[by[x][:4] for x in order]))
    ky = by["KY"]
    peak_day = max(rows, key=lambda r: r[1])
    number |= {"TripsSeen": whole(sum(b[0] for b in by.values())), "TripsExpected": whole(count[:, both].sum(1).mean()), "TripsLow": whole(np.quantile(count[:, both].sum(1), 0.05)), "TripsHigh": whole(np.quantile(count[:, both].sum(1), 0.95)), "StatesOutside": str(sum(not b[2] <= b[0] <= b[3] for b in by.values())), "StatesCount": str(len(by)),
               "KySeen": str(ky[0]), "KyExpected": f"{ky[1]:.1f}", "KyHigh": f"{ky[3]:.0f}", "PeakTrips": str(peak_day[1]), "PeakTripsExpected": f"{peak_day[2]:.0f}", "PeakTripsLow": f"{peak_day[3]:.0f}", "PeakTripsHigh": f"{peak_day[4]:.0f}"}
    say(f"  On 23 and 24 December: {number['TripsSeen']} trips, expected {number['TripsExpected']} ({number['TripsLow']} to {number['TripsHigh']}). {inside:.0%} of {len(by)} states within their range. " + ", ".join(f"{x} {by[x][0]}/{by[x][1]:.1f}" for x in order))

    (out / "numbers.tex").write_text("% Written by python/pgdb/elliott.py\n" + "".join(f"\\newcommand{{\\n{k}}}{{{v}}}\n" for k, v in number.items()), encoding="utf-8", newline="\n")
    say(f"\nWrote {len(number)} numbers and {len(list(out.glob('*.csv')))} tables to {out}")


def main(argv=None):
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--data", type=Path, default=ROOT / "data/ml")
    p.add_argument("--raw", type=Path, default=ROOT / "data/raw")
    p.add_argument("--out", type=Path, default=ROOT / "docs/elliott/results")
    p.add_argument("--quick", action="store_true")
    o = p.parse_args(argv)
    run(o.data, o.raw, o.out, o.quick)


if __name__ == "__main__":
    main()
