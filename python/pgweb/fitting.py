"""Models from data for the editor: FitRequest in, FitResult out (proto/study.proto)."""
import math

import numpy as np

import pgprob
from pgprob import series

from . import study_pb2 as pb

BINS = 24
FAMILY = {"lognormal": pb.LOGNORMAL, "weibull": pb.WEIBULL, "gamma": pb.GAMMA, "gumbel": pb.GUMBEL, "gev": pb.EXTREME_VALUE, "gpd": pb.PARETO, "student": pb.STUDENT}


def run_bytes(body):
    """Raises ValueError with a message for the user."""
    return fit(pb.FitRequest.FromString(body)).SerializeToString()


def fit(q):
    table = series.read(q.csv)
    out = pb.FitResult(columns=table.numbers(), labels=table.labels(), time=q.time or table.time or "", coverage=-1)
    name = q.column or (out.columns[0] if len(out.columns) == 1 else "")
    if not name:
        if not out.columns:
            raise ValueError("The file has no column of numbers besides the time")
        return out
    x, hours = table.column(name), table.hours(q.time or None)
    if x.dtype == object:
        raise ValueError(f"{name} does not hold numbers")
    if np.isfinite(hours).sum() < 2 or np.nanmax(hours) == np.nanmin(hours):
        raise ValueError("The times do not differ")
    out.column = name
    (wear if q.model == pb.WEAR_MODEL else driver)(q, table, hours, x, out)
    return out


def driver(q, table, hours, x, out):
    if q.distribution not in ("", "normal", "auto", "empirical", *FAMILY):
        raise ValueError(f"Unknown distribution {q.distribution}")
    f = pgprob.fit_driver(hours, x, q.distribution or "normal", not q.no_cycle)
    out.count, out.effective = f.count, f.effective
    out.coverage = -1 if f.coverage is None else f.coverage
    d = out.driver
    d.mean, d.daily_swing, d.peak_hour, d.sigma, d.reversion_hours = f.mean, f.swing, f.peak % 24, f.sigma, f.reversion
    if f.dist:
        d.distribution.family, d.distribution.location, d.distribution.scale, d.distribution.shape = FAMILY[f.dist.family], f.dist.location, f.dist.scale, f.dist.shape
    elif f.quantiles is not None:
        d.distribution.family = pb.EMPIRICAL
        d.distribution.quantiles.extend(f.quantiles.tolist())
    shaped = f.dist is not None or f.quantiles is not None
    for key, label in (("mean", "Average"), ("swing", "Rise at the daily peak"), ("sigma", "Typical deviation"), ("reversion", "Deviation fades over (h)")):
        if not (key == "mean" and shaped) and not (key == "swing" and q.no_cycle):
            out.parameters.add(name=label, value=getattr(f, key), error=0 if key == "sigma" and shaped or key == "swing" and not f.swing else f.error[key])
    for c in f.candidates:
        out.candidates.add(name=c.dist.family, aic=c.aic, distance=c.ks)
    # The data without their daily cycle, beside what the model expects in the same bins.
    keep = np.isfinite(x) & np.isfinite(hours)
    rest = x[keep] - f.swing * np.cos((hours[keep] - f.peak) * (math.pi / 12))
    out.low, out.high = float(rest.min()), float(rest.max())
    edges = np.linspace(out.low, out.high, BINS + 1)
    out.seen.extend((np.histogram(rest, edges)[0] / len(rest)).tolist())
    if f.quantiles is None:
        out.expected.extend(np.diff((f.dist or pgprob.Dist("normal", f.mean, f.sigma)).cdf(edges)).tolist())


def wear(q, table, hours, x, out):
    if not math.isfinite(q.limit) or q.limit < 0:
        raise ValueError("The limit must be a positive number")
    days = hours / 24
    unit = table.column(q.unit) if q.unit else None
    reset = np.nan_to_num(number(table, q.maintenance)) != 0 if q.maintenance else None
    z = number(table, q.covariate)[None] if q.covariate else None
    w = pgprob.fit_wear(days, x, unit, reset, z)
    out.count = int(np.isfinite(x).sum())
    r = out.wear
    r.wear_per_day, r.wear_per_day_error, r.wear_sigma = w.drift, w.drift_error, w.sigma
    r.wear_process = pb.GAMMA_PROCESS if w.process == "gamma" else pb.WIENER
    out.parameters.add(name="Average wear per day", value=w.drift, error=w.drift_error)
    out.parameters.add(name="Random variation after one day", value=w.sigma)
    out.parameters.add(name="Error of one reading", value=w.noise)
    if len(w.effects):
        out.parameters.add(name=f"Effect of {q.covariate}", value=w.effects[0], error=w.effect_errors[0])

    def add(name, rate, error, last):
        u = out.units.add(name=name, rate=rate, error=error, last=last)
        if q.limit:
            one = pgprob.Wear(w.process, rate, w.sigma, w.noise, error, 0, 0)
            u.life.extend(0.0 if last >= q.limit else one.life(q.limit - last, p) for p in (0.05, 0.5, 0.95))
    valid = np.isfinite(x) & np.isfinite(days)
    if z is not None:  # readings as they would be under average conditions
        x = x - w.effects[0] * (z[0] - np.nanmean(z[0]))
        valid &= np.isfinite(x)
    latest = lambda rows: float(x[rows][np.argmax(days[rows])])
    if unit is None or len(set(unit[valid].tolist())) < 2:
        add("this unit", w.drift, w.drift_error, latest(valid))
        return
    _, spread, each = pgprob.fit_fleet(days, x, unit, reset, z)
    out.parameters.add(name="Spread of rates between units", value=spread)
    add("", w.drift, math.hypot(w.drift_error, spread), 0)
    for name, (rate, error) in list(each.items())[:500]:
        add(f"{name:g}" if isinstance(name, float) else str(name), rate, error, latest(valid & (unit == name)))


def number(table, name):
    values = table.column(name)
    if values.dtype == object:
        raise ValueError(f"{name} does not hold numbers")
    return values
