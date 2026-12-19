"""Fit a model to a CSV file and print its parameters, ready to type into a study.

    python -m pgprob driver weather.csv --column wind_mps --distribution auto
    python -m pgprob wear readings.csv --column loss_mw --unit transformer --maintenance reset --limit 5
    python -m pgprob failures failures.csv --column age_years --observed 40
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

from . import FitError, fit_driver, fit_failures, fit_fleet, fit_wear, series


def pick(table, name):
    names = table.numbers()
    if name is None and len(names) == 1:
        return names[0]
    if name not in table.columns:
        raise ValueError(f"Choose a column with --column: {', '.join(names)}")
    return name


def show(name, value, error=None, unit=""):
    print(f"  {name:<20}{value:>12.5g}" + (f"  +/- {error:.2g}" if error else "") + (f"  {unit}" if unit else ""))


def main(argv=None):
    a = argparse.ArgumentParser(prog="python -m pgprob", description=__doc__.split("\n")[0])
    a.add_argument("model", choices=("driver", "wear", "failures"))
    a.add_argument("file", type=Path)
    a.add_argument("--column", help="values to fit; needed if the file has several")
    a.add_argument("--time", help="time column; found by itself if it holds dates")
    a.add_argument("--distribution", default="normal", help="driver: normal, auto, empirical, or a family to assume")
    a.add_argument("--no-cycle", action="store_true", help="driver: without a daily cycle")
    a.add_argument("--unit", help="wear: column that names the unit")
    a.add_argument("--maintenance", help="wear: column that is not 0 at the first reading after a reset")
    a.add_argument("--covariate", action="append", default=[], help="wear: column whose effect on the reading is removed")
    a.add_argument("--process", default="auto", choices=("auto", "wiener", "gamma"))
    a.add_argument("--limit", type=float, help="wear: rise that counts as worn out")
    a.add_argument("--observed", type=float, nargs="+", help="failures: age up to which each unit was watched")
    o = a.parse_args(argv)
    try:
        table = series.read(o.file.read_text(encoding="utf-8-sig"))
        table.time = o.time or table.time
        columns, name = table.columns, pick(table, o.column)
        if o.model == "failures":
            if not o.observed:
                raise ValueError("--observed is needed: the age up to which each unit was watched")
            f = fit_failures(columns[name], o.observed)
            show("shape", f.shape)
            show("scale", f.scale)
            print(f"  {'The units age' if f.shape > 1 else 'The units improve'}; chance of such a trend without aging: {f.aging:.3g}")
            return 0
        hours = table.hours()
        if o.model == "driver":
            d = fit_driver(hours, columns[name], o.distribution, not o.no_cycle)
            print(f"{name}: {d.count} values, worth {d.effective:.0f} independent ones")
            for k in ("mean", "swing", "peak", "sigma", "reversion"):
                show(k, getattr(d, k), None if d.dist and k in ("mean", "sigma") else d.error.get(k), {"peak": "hour", "reversion": "hours"}.get(k, ""))
            if d.dist:
                print(f"  distribution: {d.dist.family}, location {d.dist.location:.5g}, scale {d.dist.scale:.5g}, shape {d.dist.shape:.5g}")
            for f in d.candidates[:5]:
                print(f"    {f.dist.family:<10} AIC {f.aic:12.1f}   largest distance {f.ks:.4f}")
            if d.coverage is not None:
                print(f"  90% band fitted on the first 70% of the data covers {d.coverage:.0%} of the rest")
            return 0
        days = hours / 24
        unit = table.column(o.unit) if o.unit else None
        reset = np.nan_to_num(table.column(o.maintenance).astype("f8")) != 0 if o.maintenance else None
        z = np.array([table.column(c) for c in o.covariate], "f8") if o.covariate else None
        w = fit_wear(days, columns[name], unit, reset, z, o.process)
        print(f"{name}: {w.process} process from {w.differences} differences")
        show("drift", w.drift, w.drift_error, "per day")
        show("sigma", w.sigma, None, "after one day")
        show("reading error", w.noise)
        for c, v, e in zip(o.covariate, w.effects, w.effect_errors):
            show("effect of " + c, v, e)
        if unit is not None and len(set(unit.tolist())) > 1:
            _, spread, each = fit_fleet(days, columns[name], unit, reset, z)
            print(f"  spread of drifts between units: {spread:.3g}")
            for u, (drift, error) in each.items():
                show(f"  {u}", drift, error, "per day")
        if o.limit:
            life = [w.life(o.limit, p) for p in (0.05, 0.5, 0.95)]
            print(f"  days until the rise reaches {o.limit:g}: " + ", ".join(f"{v:,.0f}" if math.isfinite(v) else "maybe never" for v in life) + " (5%, 50%, 95%)")
        return 0
    except (ValueError, FitError, OSError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
