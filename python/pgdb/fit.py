"""Fit trip rates of generating units to state, season, weather and the unit's own recent past.

    python python/pgdb/fit.py                                        # fit, test, save data/ml/trips.json
    python python/pgdb/fit.py --show TX 2021-02-15 --capacity 300    # the engine's inputs for one unit

The model is the engine's own: P(trip in a day) = 1 - exp(-rate), and log(rate) is a sum of effects, with weather
entering as "so much per degree below (or above) a reference". Its coefficients therefore go straight into a study.

From Python:
    model = Model.load()
    model.reliability("TX", "2021-02-15", capacity=300, driver=1)    # a Reliability for a driver in daily lows, °C
"""
import argparse
import json
import sys
import time
from datetime import date as Date
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CHUNK = 1 << 16
BELOW, ABOVE = -1, 1
# (feature, side, reference): max(0, reference - x) or max(0, x - reference), in °C.
HINGES = [("tmin", BELOW, 0), ("tmin", BELOW, -10), ("tmin", BELOW, -20), ("tmin_anomaly", BELOW, -5), ("tmin_anomaly", BELOW, -10), ("tmin_3day", BELOW, -5),
          ("tmax", ABOVE, 30), ("tmax", ABOVE, 35), ("tmax_anomaly", ABOVE, 5)]
BY_STATE = ["level", "season_sin", "season_cos", "cold"]  # cold: °C below 0, each state's difference from the common slope
UNIT_TERMS = ["output", "low_output", "full_days", "log_capacity", "log_trips", "trips"]
# Standard deviations of a normal prior centred on 0, per unit of each term. Wide enough to matter only where data is scarce.
PRIOR = {"level": 3, "season_sin": 0.5, "season_cos": 0.5, "cold": 0.03, "hinge": 0.1, "log_precip": 0.3, "unit": 1}


class Design:
    """Turns stored features into the model's columns."""

    def __init__(self, columns, states, with_units=True):
        self.at, self.states, self.units = {c: i for i, c in enumerate(columns)}, list(states), with_units
        self.names = [f"{b} {s}" for b in BY_STATE for s in self.states] + [f"{f} {'below' if side < 0 else 'above'} {ref}" for f, side, ref in HINGES] + ["log_precip"] + (UNIT_TERMS if with_units else [])
        self.prior = np.array([PRIOR[b] for b in BY_STATE for _ in self.states] + [PRIOR["hinge"]] * len(HINGES) + [PRIOR["log_precip"]] + ([PRIOR["unit"]] * len(UNIT_TERMS) if with_units else []))

    def __call__(self, x, state):
        n, s = len(x), len(self.states)
        out, row, f = np.zeros((n, len(self.names))), np.arange(n), {c: x[:, i] for c, i in self.at.items()}
        for b, v in enumerate((1.0, f["season_sin"], f["season_cos"], np.maximum(0, -f["tmin"]))):
            out[row, b * s + state] = v
        k = len(BY_STATE) * s
        for name, side, reference in HINGES:
            out[:, k] = np.maximum(0, side * (f[name] - reference))
            k += 1
        out[:, k] = f["log_precip"]
        if self.units:
            trips = np.maximum(0, f["trips_90day"])
            out[:, k + 1:] = np.stack([f["output_prev"] - 0.75, np.maximum(0, 0.5 - f["output_prev"]), f["full_days"] - 7, f["log_capacity"] - 5.5, np.log1p(trips), trips / 10], 1)
        return out


def loss(events, at_risk, p):
    """Sum of -log likelihood, for counts that share a probability."""
    p = np.clip(p, 1e-12, 1 - 1e-12)
    return -(events * np.log(p) + (at_risk - events) * np.log1p(-p)).sum()


def fit(design, rows, start=None, say=lambda text: None):
    """Penalized maximum likelihood by Newton steps with expected information. rows() yields (x, state, events)."""
    k = len(design.names)
    beta = np.zeros(k) if start is None else np.array(start)
    if start is None:
        n = e = 0
        for _, _, y in rows():
            n, e = n + len(y), e + y.sum()
        beta[:len(design.states)] = np.log(max(e, 0.5) / n)
    previous, best, step = np.inf, beta, None
    for iteration in range(60):
        info, score, total = np.diag(design.prior ** -2), -beta / design.prior ** 2, 0.0
        level = beta[:len(design.states)]
        centre = level.mean()  # states shrink towards each other, not towards a rate of 1
        score[:len(level)] = -(level - centre) / design.prior[0] ** 2
        for x, state, y in rows():
            a = design(x, state)
            rate = np.exp(np.clip(a @ beta, -30, 3))
            p = -np.expm1(-rate)
            total += loss(y, 1, p)
            slope = rate * np.exp(-rate)  # dp / d log rate
            weight = slope / np.maximum(p * (1 - p), 1e-300)
            score += a.T @ ((y - p) * weight)
            info += (a * (slope * weight)[:, None]).T @ a
        total += ((level - centre) ** 2).sum() / (2 * design.prior[0] ** 2) + (beta[len(level):] ** 2 / (2 * design.prior[len(level):] ** 2)).sum()
        say(f"  iteration {iteration}: loss {total:,.1f}")
        if not total <= previous + 1e-9 * abs(previous):  # overshot: halve the step
            step = step / 2
            beta = best + step
            continue
        previous, best = total, beta
        step = np.linalg.solve(info, score)
        if score @ step < 1e-2:  # about twice the log likelihood still to gain
            return beta, info
        step *= min(1, 2 / np.abs(step).max())
        beta = best + step
    raise RuntimeError("the fit did not converge")


class Data:
    """The unit-day arrays, in date and state order within each split."""

    def __init__(self, root):
        import duckdb
        folder = Path(root) / "unit_days"
        self.meta = json.loads((folder / "meta.json").read_text())
        self.columns, self.mean, self.sd = self.meta["columns"], np.array(self.meta["mean"]), np.array(self.meta["sd"])
        self.vectors, self.outcomes = np.load(folder / "vectors.npy", mmap_mode="r"), np.load(folder / "outcomes.npy", mmap_mode="r")
        with duckdb.connect() as c:
            got = c.sql("SELECT state, date FROM read_parquet(?, file_row_number = true) ORDER BY file_row_number", params=[(folder / "keys.parquet").as_posix()]).to_arrow_table()
        state = got["state"].combine_chunks().dictionary_encode()
        state = state if not hasattr(state, "combine_chunks") else state.combine_chunks()
        names = state.dictionary.to_pylist()
        order = np.argsort(names)
        self.states, rank = [names[i] for i in order], np.argsort(order)
        self.state = rank[state.indices.to_numpy()].astype("i4")
        self.date = got["date"].to_numpy().astype("datetime64[D]")

    def span(self, split):
        first = self.meta["first"][split]
        return first, first + self.meta["rows"][split]

    def rows(self, split):
        a, b = self.span(split)
        for i in range(a, b, CHUNK):
            j = min(b, i + CHUNK)
            yield self.vectors[i:j] * self.sd + self.mean, self.state[i:j], self.outcomes[i:j, 1].astype("f8")

    def predict(self, design, beta, split):
        return np.concatenate([-np.expm1(-np.exp(np.clip(design(x, s) @ beta, -30, 3))) for x, s, _ in self.rows(split)] or [np.empty(0)])

    def groups(self, split):
        """Start of each state-day within a split, and its state and date."""
        a, b = self.span(split)
        new = np.ones(b - a, bool)
        new[1:] = (self.state[a + 1:b] != self.state[a:b - 1]) | (self.date[a + 1:b] != self.date[a:b - 1])
        at = np.flatnonzero(new)
        return at, self.state[a:b][at], self.date[a:b][at]


def errors(data, design, beta, info):
    """Standard errors that allow units on the same state-day to fail together."""
    at, _, _ = data.groups("train")
    total, carry, last = np.zeros((len(beta), len(beta))), np.zeros(len(beta)), None
    offset = 0
    group = np.zeros(data.meta["rows"]["train"], "i8")
    group[at] = 1
    group = np.cumsum(group)
    for x, s, y in data.rows("train"):
        a = design(x, s)
        rate = np.exp(np.clip(a @ beta, -30, 3))
        p = -np.expm1(-rate)
        g = group[offset:offset + len(y)]
        offset += len(y)
        start = np.flatnonzero(np.r_[True, g[1:] != g[:-1]])
        sums = np.add.reduceat(a * ((y - p) * rate * np.exp(-rate) / np.maximum(p * (1 - p), 1e-300))[:, None], start, axis=0)
        if last == g[0]:  # a state-day cut by the chunk border
            sums[0] += carry
        elif last is not None:
            total += np.outer(carry, carry)
        carry, last = sums[-1].copy(), g[-1]
        total += sums[:-1].T @ sums[:-1]
    total += np.outer(carry, carry)
    inverse = np.linalg.inv(info)
    return np.sqrt(np.diag(inverse @ total @ inverse))


def shared(events, p, at):
    """How much more trips per state-day vary than for independent units, and the standard deviation of a shared random
    term in the log rate that would explain it. Average errors of the level are taken out first."""
    e, m, v = (np.add.reduceat(q, at) for q in (events, p, p * (1 - p)))
    scale = e.sum() / m.sum() if e.sum() else 1
    m, v = m * scale, v * scale
    extra = ((e - m) ** 2).sum() - v.sum()
    return ((e - m) ** 2).sum() / v.sum(), np.sqrt(np.log1p(max(0.0, extra / (m ** 2).sum())))


def evaluate(data, models):
    """Log-loss gains over one fixed rate on later years, and how the storms came out."""
    a, b = data.span("train")
    events, month = data.outcomes[a:b, 1].astype("f8"), data.date[a:b].astype("datetime64[M]").astype(int) % 12
    cell = data.state[a:b] * 12 + month
    hit, n = np.bincount(cell, events, 12 * len(data.states)), np.bincount(cell, minlength=12 * len(data.states))
    overall = events.mean()
    table = (hit + 200 * overall) / (n + 200)
    out = {}
    for split in ("validation", "holdout"):
        a, b = data.span(split)
        if a == b:
            continue
        y = data.outcomes[a:b, 1].astype("f8")
        cells = data.state[a:b] * 12 + data.date[a:b].astype("datetime64[M]").astype(int) % 12
        base = loss(y, 1, np.full(len(y), overall))
        p = {"state and month average": table[cells], **{name: data.predict(d, beta, split) for name, (d, beta) in models.items()}}
        out[split] = {"gain": {k: 1 - loss(y, 1, v) / base for k, v in p.items()}, "events": y, "p": p}
    return out


class Model:
    def __init__(self, coefficients, states, normals, shared_sigma=0.0):
        self.c, self.states, self.normals, self.shared_sigma = coefficients, states, normals, shared_sigma

    @classmethod
    def load(cls, root=ROOT / "data/ml"):
        m = json.loads((Path(root) / "trips.json").read_text())
        return cls(m["coefficients"], m["states"], m["normals"], m["shared_sigma"])

    def log_rate(self, state, day, effects, capacity=250, output=0.75, trips_90day=1, full_days=7):
        """Log of trips per day without the weather terms, for a unit that ran all the previous day."""
        c, season = self.c, 2 * np.pi * day / 365.25
        v = c[f"level {state}"] + c[f"season_sin {state}"] * np.sin(season) + c[f"season_cos {state}"] * np.cos(season)
        return v + c["output"] * (output - 0.75) + c["low_output"] * max(0, 0.5 - output) + c["full_days"] * (full_days - 7) + c["log_capacity"] * (np.log(capacity) - 5.5) \
            + c["log_trips"] * np.log1p(trips_90day) + c["trips"] * trips_90day / 10 + sum(k * max(0, side * (v_ - ref)) for k, side, ref, v_ in effects)

    def effects(self, state, day):
        """Weather effects on a daily-low temperature, as (coefficient, side, reference) lists, merged by reference.

        Highs follow lows by the usual daily range of the season, and a spell is taken to last, so that one driver is enough."""
        low, high = self.normals[state][(day - 1) * 12 // 366]
        found = {}
        for name, side, ref in [("cold", BELOW, 0), *HINGES]:
            k = self.c[f"cold {state}"] if name == "cold" else self.c[f"{name} {'below' if side < 0 else 'above'} {ref}"]
            at = {"tmin_anomaly": ref + low, "tmax": ref - (high - low), "tmax_anomaly": ref + low}.get(name, float(ref))
            found[(side, round(at, 1))] = found.get((side, round(at, 1)), 0) + k
        return [(k, side, at) for (side, at), k in sorted(found.items()) if abs(k) > 1e-6]

    def shared_driver(self, id, reversion_hours=24):
        """A driver for what units of a state share beyond the weather. Its mean keeps the average rate unchanged."""
        from pgweb import study_pb2 as pb
        return pb.Driver(id=id, name="Shared conditions", mean=-self.shared_sigma ** 2 / 2, sigma=self.shared_sigma, reversion_hours=reversion_hours)

    def reliability(self, state, date, driver=1, shared=0, repair_hours=24, **unit):
        """`driver`: id of a driver in daily lows, °C. `shared`: id of shared_driver(), or 0 to leave it out."""
        from pgweb import study_pb2 as pb
        day = Date.fromisoformat(str(date)).timetuple().tm_yday
        r = pb.Reliability(failures_per_year=365 * float(np.exp(self.log_rate(state, day, [], **unit))), repair_hours=repair_hours)
        for k, side, at in self.effects(state, day):
            r.effects.add(driver=driver, coefficient=k, reference=at, side=pb.BELOW if side == BELOW else pb.ABOVE)
        if shared:
            r.effects.add(driver=shared, coefficient=1)
        return r


def train(root, say=print):
    start, data = time.time(), Data(root)
    say(f"{data.meta['rows']['train']:,} training unit-days in {len(data.states)} states; loaded in {time.time() - start:.0f} s")
    models, report = {}, {}
    for name, with_units in (("with weather", False), ("with weather and the unit's past", True)):
        start, design = time.time(), Design(data.columns, data.states, with_units)
        beta, info = fit(design, lambda: data.rows("train"), say=say)
        models[name] = (design, beta)
        say(f"Fitted {name}: {len(beta)} terms in {time.time() - start:.0f} s")
    error = errors(data, design, beta, info)
    results = evaluate(data, models)
    for split, r in results.items():
        say(f"\n{'Later years' if split == 'validation' else 'Held-out storms'}: log loss reduced against one fixed rate")
        for k, v in r["gain"].items():
            say(f"  {k:34} {v:6.1%}")
        report[split] = r["gain"]
    best = list(models)[-1]
    if "validation" in results:
        y, p = results["validation"]["events"], results["validation"]["p"][best]
        say("\nCalibration on later years (unit-days by predicted probability)")
        edges = np.quantile(p, [0, 0.5, 0.9, 0.99, 0.999, 1])
        for lo, hi in zip(edges[:-1], edges[1:]):
            at = (p >= lo) & (p <= hi)
            say(f"  predicted {p[at].mean():6.2%}   happened {y[at].mean():6.2%}   ({int(at.sum()):,})")
        spread, sigma = shared(y, p, data.groups("validation")[0])
        report["spread"] = float(spread)
        say(f"  Trips per state-day vary {spread:.2f} times as much as independent units would (shared sigma {sigma:.2f}).")
    if "holdout" in results:
        y, p = results["holdout"]["events"], results["holdout"]["p"][best]
        at, s, d = data.groups("holdout")
        size = np.diff(np.r_[at, len(y)])
        e, m = np.add.reduceat(y, at), np.add.reduceat(p, at)
        say("\nHeld-out storm days with the most trips")
        for i in np.argsort(-e)[:6]:
            say(f"  {data.states[s[i]]} {d[i]}: {int(e[i])} of {size[i]} tripped, expected {m[i]:.0f}")
    say("\nEffects on the log trip rate (± standard error)")
    for i, name in enumerate(design.names):
        if i >= len(BY_STATE) * len(data.states):
            say(f"  {name:24} {beta[i]:+.4f} ± {error[i]:.4f}")
    a, b = data.span("train")
    spread, sigma = shared(data.outcomes[a:b, 1].astype("f8"), data.predict(design, beta, "train"), data.groups("train")[0])
    say(f"\nIn training days they vary {spread:.2f} times as much: a shared random term of sigma {sigma:.2f} in the log rate explains that.")
    month, normals = (np.arange(1, 367) - 1) * 12 // 366, {}
    t, at = data.columns.index, data.groups("train")
    x = data.vectors[a + at[0]] * data.sd + data.mean  # one row per state-day
    day = (at[2] - at[2].astype("datetime64[Y]")).astype(int)
    for i, name in enumerate(data.states):
        rows = [(at[1] == i) & (month[day] == k) for k in range(12)]
        overall = at[1] == i
        normals[name] = [[float(np.mean((x[q, t(f)] - x[q, t(f + "_anomaly")]))) for f in ("tmin", "tmax")] for q in (r if r.any() else overall for r in rows)]
    saved = {"coefficients": dict(zip(design.names, beta.tolist())), "standard_errors": dict(zip(design.names, error.tolist())), "states": data.states, "normals": normals, "shared_sigma": float(sigma), "report": report}
    target = Path(root) / "trips.json"
    target.with_suffix(".tmp").write_text(json.dumps(saved, indent=1))
    target.with_suffix(".tmp").replace(target)
    say(f"\nSaved {target}")
    return saved


def main(argv=None):
    if __package__ in (None, ""):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    sys.stdout.reconfigure(encoding="utf-8")
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--data", type=Path, default=ROOT / "data/ml")
    p.add_argument("--show", nargs=2, metavar=("STATE", "DATE"), help="print engine inputs from the saved model instead of fitting")
    p.add_argument("--capacity", type=float, default=250, help="MW")
    p.add_argument("--output", type=float, default=0.75, help="the day before, as a fraction of capacity")
    p.add_argument("--trips", type=float, default=1, help="days with a trip in the last 90")
    o = p.parse_args(argv)
    if not o.show:
        train(o.data)
        return
    try:
        model = Model.load(o.data)
        r = model.reliability(*o.show, capacity=o.capacity, output=o.output, trips_90day=o.trips)
    except FileNotFoundError:
        p.error("no saved model; run this without --show first")
    except KeyError:
        p.error(f"no data for {o.show[0]}")
    print(f"Failures per year without weather effects: {r.failures_per_year:.1f}")
    print("Change of the log failure rate, for a driver that is the day's low in °C:")
    for e in sorted(r.effects, key=lambda e: e.reference):
        print(f"  {e.coefficient:+.4f} per °C {'above' if e.side == 1 else 'below'} {e.reference:.1f}")
    print(f"Shared by all units of the state: a random driver with standard deviation {model.shared_sigma:.2f} and effect 1. Without it, joint failures are underestimated.")


if __name__ == "__main__":
    main()
