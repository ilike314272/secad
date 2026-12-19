"""Probability models from data, on the compiled pg-prob kernels. Needs only NumPy.

    distributions   Dist, fit, compare, fit_tail
    drivers         fit_driver: daily cycle, memory and distribution of a time series
    degradation     fit_wear, fit_fleet, first_passage, fit_failures, aging_factor
    success         form, subset, variance_shares, count, at_least, binomial_interval, conformal

Times are hours for drivers and days for degradation. See libs/pg-prob/include/pgprob/pgprob.h.
"""
import ctypes
import math
import os
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FAMILIES = ("normal", "lognormal", "weibull", "gamma", "gumbel", "gev", "gpd", "student")
LOWER_END = ("lognormal", "weibull", "gamma", "gpd")  # `location` is a fixed lower end, not fitted
_FREE = {"normal": 2, "lognormal": 2, "weibull": 2, "gamma": 2, "gumbel": 2, "gev": 3, "gpd": 2, "student": 3}
_ERRORS = {-1: "invalid input, or too few values", -2: "not enough memory", -3: "the data do not determine this model"}


class FitError(ValueError):
    pass


def _load():
    name = "pg_prob.dll" if sys.platform == "win32" else "pg_prob.so"
    override = os.environ.get("PG_PROB")
    found = [Path(override)] if override else [p / name for p in (ROOT / "build").glob("*/bin") if (p / name).exists()]
    if not found:
        raise FileNotFoundError("pg-prob is not built; run: cmake --preset clang && cmake --build --preset clang")
    return ctypes.CDLL(str(max(found, key=lambda p: p.stat().st_mtime)))


_lib = _load()
_d, _P = ctypes.c_double, ctypes.c_void_p
_lib.pgp_beta_inc.restype = _d


class _Dist(ctypes.Structure):
    _fields_ = [("family", ctypes.c_int), ("location", _d), ("scale", _d), ("shape", _d)]


class _Series(ctypes.Structure):
    _fields_ = [(k, _d) for k in ("mean", "swing", "peak", "sigma", "reversion")]


class _Wear(ctypes.Structure):
    _fields_ = [*((k, _d) for k in ("drift", "sigma", "noise", "ratio", "loglik")), ("differences", ctypes.c_size_t)]


def _f8(a):
    return np.ascontiguousarray(a, "f8")


def _call(name, *args):
    """Call a kernel. NumPy arrays go by address, floats as double, Python ints as size_t."""
    out = [a.ctypes.data_as(_P) if isinstance(a, np.ndarray) else _d(a) if isinstance(a, float) else ctypes.c_size_t(a) if isinstance(a, int) else a for a in args]
    code = getattr(_lib, name)(*out)
    if isinstance(code, int) and code < 0:
        raise FitError(_ERRORS.get(code, f"error {code}"))
    return code


# --- distributions --------------------------------------------------------------------------------------------

@dataclass
class Dist:
    """See pgprob.h for what location, scale and shape mean in each family."""
    family: str
    location: float = 0.0
    scale: float = 1.0
    shape: float = 0.0

    def _raw(self):
        raw = _Dist(FAMILIES.index(self.family), self.location, self.scale, self.shape)
        if not _lib.pgp_valid(ctypes.byref(raw)):
            raise ValueError(f"{self} is not a distribution")
        return ctypes.byref(raw)

    def _map(self, name, x):
        x = np.asarray(x, "f8")
        out = np.empty(x.size)
        getattr(_lib, name)(self._raw(), ctypes.c_size_t(x.size), _f8(x.ravel()).ctypes.data_as(_P), out.ctypes.data_as(_P))
        return out.reshape(x.shape)

    def cdf(self, x):
        return self._both(x)[0]

    def above(self, x):
        """P(X > x), accurate in the upper tail."""
        return self._both(x)[1]

    def _both(self, x):
        x = np.asarray(x, "f8")
        p, q = np.empty(x.size), np.empty(x.size)
        _lib.pgp_cdf(self._raw(), ctypes.c_size_t(x.size), _f8(x.ravel()).ctypes.data_as(_P), p.ctypes.data_as(_P), q.ctypes.data_as(_P))
        return p.reshape(x.shape), q.reshape(x.shape)

    def quantile(self, p):
        return self._map("pgp_quantile", p)

    def logpdf(self, x):
        return self._map("pgp_logpdf", x)

    def from_normal(self, z):
        """The value with the normal score z: turns standard normal numbers into ones with this distribution."""
        return self._map("pgp_from_normal", z)

    def score(self, x):
        """The normal score of x, the inverse of from_normal."""
        p, q = self._both(x)
        low, high = (_normal_ppf(np.clip(tail, 1e-300, 1)) for tail in (p, q))
        return np.where(p < 0.5, low, -high)


def _normal_ppf(p):
    return Dist("normal").quantile(p)


@dataclass
class Fit:
    dist: Dist
    error: Dist       # standard errors of the parameters, for independent data
    loglik: float
    aic: float        # lower is better
    ks: float         # largest distance between the distribution functions of the data and the model
    ad: float         # Anderson-Darling distance, which stresses the tails


def fit(x, family, lower=0.0, weight=1.0):
    """Maximum likelihood fit of one family. `lower` is the fixed lower end where the family has one. `weight` scales the
    likelihood in the AIC: the effective over the actual number of values, for correlated data."""
    x = _f8(x).ravel()
    raw, error, loglik, ks, ad = _Dist(FAMILIES.index(family), float(lower), 1, 0), np.empty(3), _d(), _d(), _d()
    _call("pgp_fit", ctypes.byref(raw), len(x), x, error, ctypes.byref(loglik))
    _lib.pgp_distance(ctypes.byref(raw), ctypes.c_size_t(len(x)), np.sort(x).ctypes.data_as(_P), ctypes.byref(ks), ctypes.byref(ad))
    return Fit(Dist(family, raw.location, raw.scale, raw.shape), Dist(family, *error), loglik.value, 2 * _FREE[family] - 2 * loglik.value * weight, ks.value, ad.value)


def compare(x, families=None, lower=0.0, weight=1.0):
    """Fits of all families that suit the data, best first. Families with a lower end need every value above `lower`."""
    x = _f8(x).ravel()
    out = []
    for family in families or [f for f in FAMILIES if f != "gpd"]:
        if family in LOWER_END and not np.all(x >= lower):
            continue
        try:
            out.append(fit(x, family, lower, weight))
        except FitError:
            pass
    if not out:
        raise FitError("no distribution suits these data")
    return sorted(out, key=lambda f: f.aic)


@dataclass
class Tail:
    """Values above a threshold: how often, and by how much."""
    threshold: float
    share: float
    dist: Dist
    error: Dist

    def above(self, x):
        """P(X > x) for x at or above the threshold, also beyond the data."""
        return self.share * self.dist.above(x)

    def level(self, probability):
        """The value exceeded with this probability."""
        return self.dist.quantile(1 - np.asarray(probability) / self.share)


def fit_tail(x, quantile=0.95):
    """Generalized Pareto tail, for probabilities beyond the range of the data."""
    x = _f8(x).ravel()
    threshold = float(np.quantile(x, quantile))
    f = fit(x[x > threshold], "gpd", threshold)
    return Tail(threshold, float((x > threshold).mean()), f.dist, f.error)


# --- drivers: exogenous time series -------------------------------------------------------------------------------

@dataclass
class Driver:
    """x(t) = mean + swing cos(2 pi (t - peak) / 24) + deviation. The deviation forgets its past as exp(-t / reversion). It is
    Gaussian with standard deviation sigma, or has the distribution `dist` (mean is then 0). Fields match those of a study."""
    mean: float
    swing: float
    peak: float
    sigma: float
    reversion: float
    dist: Dist | None = None
    quantiles: np.ndarray | None = None  # of the deviation, at evenly spaced probabilities from 0 to 1
    error: dict = field(default_factory=dict)
    candidates: list = field(default_factory=list)  # Fit of every distribution tried
    count: int = 0
    effective: float = 0.0               # independent values that would tell as much about the distribution
    coverage: float | None = None        # share of the last 30% of the data inside the 90% band fitted on the rest

    def value(self, hours, score):
        """Values at these hours for standard normal scores."""
        cycle = self.mean + self.swing * np.cos((np.asarray(hours) - self.peak) * (math.pi / 12))
        if self.quantiles is not None:
            p = Dist("normal").cdf(score)
            return cycle + np.interp(p, np.linspace(0, 1, len(self.quantiles)), self.quantiles)
        return cycle + (self.dist.from_normal(score) if self.dist else self.sigma * np.asarray(score))


def _series(hours, x, cycle):
    s, error, loglik = _Series(), np.empty(5), _d()
    _call("pgp_fit_series", len(x), hours, x, ctypes.c_int(bool(cycle)), ctypes.byref(s), error, ctypes.byref(loglik))
    return s, error, loglik.value


def fit_driver(hours, x, distribution="normal", cycle=True, check=True):
    """Fit a driver to a time series. NaN values are gaps.

    distribution: "normal"; "auto" = the family with the lowest AIC; "empirical" = the data's own quantiles, never beyond their
    range; or the name of a family to assume."""
    hours, x = _f8(hours).ravel(), _f8(x).ravel()
    if len(hours) != len(x):
        raise ValueError("hours and x must have the same length")
    order = np.argsort(hours, kind="stable")
    hours, x = hours[order], x[order]
    keep = np.isfinite(x) & np.isfinite(hours)
    hours, x = hours[keep], x[keep]
    first = np.concatenate([[True], np.diff(hours) > 0]) if len(hours) else np.zeros(0, bool)
    hours, x = hours[first], x[first]  # of equal times, the first counts
    s, error, _ = _series(hours, x, cycle)
    step = float(np.median(np.diff(hours)))
    memory = math.exp(-step / s.reversion) if s.reversion > 0 else 0.0
    effective = len(x) * (1 - memory) / (1 + memory)
    d = Driver(s.mean, s.swing, s.peak, s.sigma, s.reversion, error=dict(zip(("mean", "swing", "peak", "sigma", "reversion"), error.tolist())), count=len(x), effective=effective)
    if distribution != "normal":
        if cycle and s.swing < 2 * error[1]:
            s.swing = 0.0  # within its error; leaving it out keeps positive data positive
            d.swing = 0.0
        rest = x - s.swing * np.cos((hours - s.peak) * (math.pi / 12))
        if distribution == "empirical":
            d.mean, d.quantiles = 0.0, np.quantile(rest, np.linspace(0, 1, 201))
            rank = (np.argsort(np.argsort(rest, kind="stable"), kind="stable") + 0.5) / len(rest)
            score = _normal_ppf(rank)
        else:
            if distribution in LOWER_END and rest.min() < 0:
                raise FitError(f"a {distribution} distribution starts at 0, but the data go below it")
            d.candidates = compare(rest, None if distribution == "auto" else [distribution], weight=effective / len(x))
            best = d.candidates[0].dist
            if distribution == "auto" and best.family == "normal":
                best = None
            if best:
                d.mean, d.dist = 0.0, best
                score = np.clip(best.score(rest), -8, 8)
            else:
                score = None
        if score is not None:
            t, e, _ = _series(hours, score, False)
            d.reversion, d.error["reversion"] = t.reversion, float(e[4])
            d.sigma = float(np.std(rest))
    if check and len(x) >= 60:
        cut = int(len(x) * 0.7)
        try:
            past = fit_driver(hours[:cut], x[:cut], distribution, cycle, check=False)
            low, high = (past.value(hours[cut:], np.full(len(x) - cut, z)) for z in (-1.6448536, 1.6448536))
            d.coverage = float(((x[cut:] >= low) & (x[cut:] <= high)).mean())
        except FitError:
            pass
    return d


# --- degradation -----------------------------------------------------------------------------------------------------

@dataclass
class Wear:
    """Wear that drifts by `drift` per day. process "wiener": with Gaussian noise of sigma after one day; "gamma": never
    decreasing, with the same mean and variance."""
    process: str
    drift: float
    sigma: float
    noise: float             # standard deviation of a reading's error
    drift_error: float
    loglik: float
    differences: int
    effects: np.ndarray = field(default_factory=lambda: np.zeros(0))
    effect_errors: np.ndarray = field(default_factory=lambda: np.zeros(0))
    ratio: float = 0.0

    def reach(self, level, days):
        """P(wear rises by `level` within these days), including the uncertainty of the drift."""
        return first_passage(level, self.drift, self.sigma, days, self.drift_error, self.process)

    def life(self, level, probability):
        """Days until the wear has risen by `level` with this probability; infinite if it may never."""
        lo, hi = 0.0, max(level / abs(self.drift), 1.0) if self.drift else 1.0
        while self.reach(level, [hi])[0] < probability:
            hi *= 2
            if hi > 1e9:
                return math.inf
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if self.reach(level, [mid])[0] < probability else (lo, mid)
        return hi


def _readings(days, wear, unit, maintenance, covariates):
    """Readings by unit and time, without gaps: time, value, segment between resets, unit, covariates."""
    t, y = _f8(days).ravel(), _f8(wear).ravel()
    n = len(t)
    z = np.zeros((0, n)) if covariates is None else np.atleast_2d(_f8(covariates))
    unit = np.zeros(n, "i8") if unit is None else np.asarray(unit).ravel()
    reset = np.zeros(n, bool) if maintenance is None else np.asarray(maintenance, bool).ravel()
    if not len(y) == len(unit) == len(reset) == z.shape[1] == n:
        raise ValueError("every column needs one value per reading")
    _, first, code = np.unique(unit.astype(str), return_index=True, return_inverse=True)
    order = np.lexsort((t, first[code]))  # units stay in the order of the file
    t, y, unit, code, reset, z = t[order], y[order], unit[order], code[order], reset[order], z[:, order]
    change = reset.copy()
    change[1:] |= code[1:] != code[:-1]
    segment = np.cumsum(change).astype("i4")  # before gaps go, so that a reset at one still counts
    keep = np.isfinite(t) & np.isfinite(y) & np.isfinite(z).all(axis=0)
    t, y, segment, unit, z = t[keep], y[keep], segment[keep], unit[keep], _f8(z[:, keep])
    if np.any((np.diff(t) == 0) & (np.diff(segment) == 0)):
        raise FitError("there are two readings of one unit at the same time; if the file covers several units, name the column that tells them apart")
    return t, y, segment, unit, z


def fit_wear(days, wear, unit=None, maintenance=None, covariates=None, process="auto", ratio=None):
    """Fit degradation to readings. NaN values are gaps.

    maintenance: true at the first reading after the wear was reset. covariates: rows of readings' conditions, such as load or
    temperature, whose effect on the reading is removed. process: "wiener", "gamma" or "auto", which picks gamma only if the
    wear never falls and the likelihood is higher."""
    t, y, segment, _, z = _readings(days, wear, unit, maintenance, covariates)
    n = len(t)
    raw, effects, error = _Wear(), np.zeros(max(1, len(z))), np.empty(len(z) + 1)
    _call("pgp_fit_wear", n, t, y, segment, len(z), _f8(z), float(-1 if ratio is None else ratio), ctypes.byref(raw), effects, error)
    out = Wear("wiener", raw.drift, raw.sigma, raw.noise, float(error[0]), raw.loglik, raw.differences, effects[:len(z)], error[1:], raw.ratio)
    if process == "wiener":
        return out
    same = segment[1:] == segment[:-1]
    cleaned = y - out.effects @ z if len(z) else y
    step, rise = np.diff(t)[same], np.diff(cleaned)[same]
    if np.all(rise > 0) and len(rise) >= 3:
        drift, sigma, loglik = _d(), _d(), _d()
        _call("pgp_fit_gamma_process", len(rise), _f8(step), _f8(rise), ctypes.byref(drift), ctypes.byref(sigma), ctypes.byref(loglik))
        if process == "gamma" or loglik.value > out.loglik:
            return Wear("gamma", drift.value, sigma.value, 0.0, sigma.value / math.sqrt(step.sum()), loglik.value, len(rise), out.effects, out.effect_errors)
    elif process == "gamma":
        raise FitError("a gamma process never falls, but these readings do; use a Wiener process")
    return out


def fit_fleet(days, wear, unit, maintenance=None, covariates=None):
    """Drift of every unit, pulled toward the fleet's mean as far as its own data are weak (empirical Bayes).

    Returns the pooled Wear, the spread of true drifts between units, and {unit: (drift, error)}."""
    pooled = fit_wear(days, wear, unit, maintenance, covariates, "wiener")
    t, y, segment, unit, z = _readings(days, wear, unit, maintenance, covariates)
    if len(z):
        y = y - pooled.effects @ z
    names, drift, var = [], [], []
    for u in dict.fromkeys(unit.tolist()):
        own = unit == u
        try:
            # Too few readings to estimate a variance: use the fleet's.
            raw, error = _Wear(), np.empty(1)
            _call("pgp_fit_wear", int(own.sum()), _f8(t[own]), _f8(y[own]), segment[own], 0, np.zeros(1), float(pooled.ratio), ctypes.byref(raw), np.zeros(1), error)
            scale = pooled.sigma / raw.sigma if raw.sigma > 0 else 1.0
            names.append(u), drift.append(raw.drift), var.append((error[0] * scale) ** 2)
        except FitError:
            names.append(u), drift.append(pooled.drift), var.append(math.inf)
    drift, var = np.array(drift), np.array(var)
    known = np.isfinite(var)
    spread2 = 0.0
    if known.sum() >= 2:  # DerSimonian and Laird's estimate of the variance between units
        w = 1 / var[known]
        mean = (w * drift[known]).sum() / w.sum()
        spread2 = max(0.0, ((w * (drift[known] - mean) ** 2).sum() - (known.sum() - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    total = np.where(known, 1 / (np.where(known, var, 1) + spread2), 0)
    mean = (total * drift).sum() / total.sum() if total.sum() > 0 else pooled.drift
    own = np.where(known, spread2 / (np.where(known, var, 1) + spread2), 0)  # weight of the unit's own data
    mean_var = 1 / total.sum() if total.sum() > 0 else pooled.drift_error ** 2
    post = np.where(known, spread2 * (1 - own), spread2) + (1 - own) ** 2 * mean_var
    return pooled, math.sqrt(spread2), {u: (float(own[i] * drift[i] + (1 - own[i]) * mean), float(math.sqrt(post[i]))) for i, u in enumerate(names)}


def first_passage(level, drift, sigma, days, drift_error=0.0, process="wiener"):
    """P(wear rises by `level` within these days)."""
    t = np.atleast_1d(_f8(days))
    p = np.empty(len(t))
    _call("pgp_first_passage", ctypes.c_int(process == "gamma"), float(level), float(drift), float(sigma), float(drift_error), len(t), t, p)
    return p


@dataclass
class Failures:
    """Failures at the rate scale * shape * t^(shape - 1) per unit: shape above 1 means aging (Crow-AMSAA)."""
    shape: float
    scale: float
    count: int
    aging: float  # chance of a trend this strong without aging; small = the units do age

    def expected(self, start, end):
        return self.scale * (end ** self.shape - start ** self.shape)

    def none(self, start, end):
        """P(no failure between these ages)."""
        return math.exp(-self.expected(start, end))


def fit_failures(ages, observed):
    """Power-law failure rate of repaired units. ages: at each failure; observed: the age up to which each unit was watched."""
    t, end = _f8(ages).ravel(), np.atleast_1d(_f8(observed)).ravel()
    if len(t) < 2 or not np.all(t > 0):
        raise FitError("needs at least two failures at positive ages")
    top = end.max()
    if np.ptp(end) == 0:
        shape = len(t) / np.log(top / t).sum()
    else:  # units watched for different times: solve the likelihood equation
        f = lambda b: len(t) / b + np.log(t).sum() - len(t) * (end ** b * np.log(end)).sum() / (end ** b).sum()
        lo, hi = 1e-3, 50.0
        for _ in range(100):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
        shape = lo
    p, q = _d(), _d()
    _lib.pgp_gamma_pq(_d(len(t)), _d(len(t) / shape), ctypes.byref(p), ctypes.byref(q))
    return Failures(float(shape), float(len(t) / (end ** shape).sum()), len(t), p.value)


def aging_factor(hot_spot_c):
    """How much faster transformer insulation ages than at 110 C (IEEE C57.91, thermally upgraded paper)."""
    return np.exp(15000 / 383 - 15000 / (np.asarray(hot_spot_c, "f8") + 273))


# --- probability of success ---------------------------------------------------------------------------------------------

def _scores(x):
    return np.atleast_2d(np.asarray(x, "f8"))


@dataclass
class Form:
    probability: float   # of failure, g < 0
    beta: float          # distance of the nearest failure from the mean, in standard deviations
    point: np.ndarray    # that failure, as normal scores
    share: np.ndarray    # part of the variance of g near it that each input causes
    evaluations: int


def form(g, n, start=None, step=1e-4, tolerance=1e-6, rounds=100):
    """First-order reliability: P(g < 0) from the failure nearest to the mean.

    g takes normal scores, variants x n, and returns one margin per variant (below 0 = failure). Use Dist.from_normal inside g for
    other distributions. Good for one smooth limit; it misses other failure regions, so check with `subset`."""
    u = np.zeros(n) if start is None else np.array(start, "f8")
    count, beta = 0, 0.0
    origin = float(g(_scores(np.zeros(n)))[0])
    for _ in range(rounds):
        points = np.vstack([u, u + step * np.eye(n), u - step * np.eye(n)])
        v = np.asarray(g(points), "f8")
        count += len(points)
        grad = (v[1:n + 1] - v[n + 1:]) / (2 * step)
        size = np.linalg.norm(grad)
        if not np.isfinite(size) or size == 0:
            raise FitError("the margin does not depend on the inputs near " + np.array2string(u, precision=3))
        target = (grad @ u - v[0]) / size ** 2 * grad
        move = target - u
        # Halve the step until the merit function falls, so that curved limits do not make it cycle.
        weight = 2 * max(np.linalg.norm(u), 1.0) / size
        merit = lambda a, m: 0.5 * (a * a).sum(axis=-1) + weight * np.abs(m)
        tries = u + move * 0.5 ** np.arange(12)[:, None]
        values = merit(tries, np.asarray(g(tries), "f8"))
        count += len(tries)
        better = np.flatnonzero(values < merit(u, v[0]))
        u = tries[better[0]] if len(better) else tries[-1]
        beta = float(np.linalg.norm(u))
        if np.linalg.norm(move) < tolerance * max(1.0, beta) or not len(better):
            break
    sign = 1.0 if origin > 0 else -1.0  # the mean itself may be a failure
    return Form(float(Dist("normal").cdf(-sign * beta)), sign * beta, u, (grad / size) ** 2, count)


def subset(g, n, samples=2000, level=0.1, seed=1, rounds=50):
    """P(g < 0) by subset simulation, for rare failures of any shape. Returns the probability, its relative error (a lower
    estimate) and the number of evaluations. g as in `form`."""
    rng = np.random.default_rng(seed)
    u = rng.standard_normal((samples, n))
    v = np.asarray(g(u), "f8")
    p, error2, count, keep = 1.0, 0.0, samples, int(samples * level)
    for _ in range(rounds):
        order = np.argsort(v)
        limit = v[order[keep - 1]]
        if limit <= 0:
            share = float((v <= 0).mean())
            return p * share, math.sqrt(error2 + (1 - share) / (share * samples)), count
        p *= level
        error2 += (1 - level) / (level * samples) * 3  # the chains below are correlated
        u, v = u[order[:keep]], v[order[:keep]]
        chains, values, spread = [u], [v], 0.8
        while sum(map(len, chains)) < samples:  # conditional sampling keeps the normal distribution exact
            rho = math.sqrt(1 - spread ** 2)
            trial = rho * chains[-1] + spread * rng.standard_normal(chains[-1].shape)
            w = np.asarray(g(trial), "f8")
            count += len(w)
            ok = w <= limit
            spread = min(1.0, max(0.05, spread * math.exp(ok.mean() - 0.44)))
            chains.append(np.where(ok[:, None], trial, chains[-1]))
            values.append(np.where(ok, w, values[-1]))
        u, v = np.concatenate(chains)[:samples], np.concatenate(values)[:samples]
    return 0.0, math.inf, count


def variance_shares(f, n, samples=4096, seed=1):
    """Sobol's first-order and total shares of each independent input in the variance of f. f takes normal scores as in `form`."""
    rng = np.random.default_rng(seed)
    a, b = rng.standard_normal((2, samples, n))
    fa, fb = np.asarray(f(a), "f8"), np.asarray(f(b), "f8")
    var = np.concatenate([fa, fb]).var()
    first, total = np.zeros(n), np.zeros(n)
    for i in range(n):
        mixed = a.copy()
        mixed[:, i] = b[:, i]
        fm = np.asarray(f(mixed), "f8")
        first[i] = (fb * (fm - fa)).mean() / var
        total[i] = ((fa - fm) ** 2).mean() / (2 * var)
    return first, total


def count(fail):
    """P(exactly k failures), k = 0..n, among independent components."""
    fail = _f8(fail).ravel()
    p = np.empty(len(fail) + 1)
    _lib.pgp_count(ctypes.c_size_t(len(fail)), fail.ctypes.data_as(_P), p.ctypes.data_as(_P))
    return p


def at_least(work, k):
    """P(at least k components work), given each one's probability of working."""
    p = count(1 - _f8(work))
    return float(p[:max(0, len(p) - k)].sum())


def binomial_interval(events, trials, confidence=0.95):
    """Exact interval for a probability from a count of independent trials."""
    lo, hi = _d(), _d()
    _call("pgp_binomial_interval", float(events), float(trials), float(confidence), ctypes.byref(lo), ctypes.byref(hi))
    return lo.value, hi.value


def conformal(errors, confidence=0.9):
    """Half-width of an interval around a prediction that covers with this probability, from errors on held-out data."""
    e = np.sort(np.abs(_f8(errors).ravel()))
    k = math.ceil((len(e) + 1) * confidence)
    return float(e[k - 1]) if k <= len(e) else math.inf
