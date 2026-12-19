"""Models of a daily stress such as temperature, P(Y): a yearly cycle, and around it an Ornstein-Uhlenbeck process whose
level, spread and memory switch with hidden regimes, or whose random steps follow a GARCH process."""
import math
from dataclasses import dataclass

import numpy as np

from . import Dist, FitError, _call, _f8
from .learn import maximize, sample

YEAR = 365.25


@dataclass
class Season:
    """mean(day) = level + swing cos(2 pi (day - peak) / 365.25) + swing2 cos(4 pi (day - peak2) / 365.25), where day counts from
    1 January, and the spread around it = spread (1 + spread_swing cos(2 pi (day - spread_peak) / 365.25))."""
    level: float
    swing: float
    peak: float
    swing2: float
    peak2: float
    spread: float
    spread_swing: float
    spread_peak: float
    trend: float  # per year; `level` is the one at the end of the data

    def mean(self, day):
        w = 2 * math.pi / YEAR
        return self.level + self.swing * np.cos(w * (day - self.peak)) + self.swing2 * np.cos(2 * w * (day - self.peak2))

    def sd(self, day):
        return self.spread * (1 + self.spread_swing * np.cos(2 * math.pi / YEAR * (day - self.spread_peak)))


def _wave(a, b, period):
    """a cos + b sin as a swing and the day of its peak."""
    return math.hypot(a, b), math.atan2(b, a) / (2 * math.pi) * period % period


def _days(dates):
    dates = np.asarray(dates, "datetime64[D]")
    return dates, (dates - dates.astype("datetime64[Y]")).astype(float)


def fit_season(dates, x):
    """dates: ascending days. Returns the season, and the deviations from it divided by their spread."""
    (dates, day), x = _days(dates), _f8(x)
    if len(x) < 2 * YEAR:
        raise FitError("a yearly cycle needs at least two years of days")
    w = 2 * math.pi / YEAR * day
    a = np.stack([np.ones(len(x)), (dates - dates[-1]).astype(float) / YEAR, np.cos(w), np.sin(w), np.cos(2 * w), np.sin(2 * w)], 1)
    c = np.linalg.lstsq(a, x, rcond=None)[0]
    rest = x - a @ c
    s = np.linalg.lstsq(a[:, [0, 2, 3]], np.abs(rest) * math.sqrt(math.pi / 2), rcond=None)[0]
    more, when = _wave(s[1], s[2], YEAR)
    season = Season(c[0], *_wave(c[2], c[3], YEAR), *_wave(c[4], c[5], YEAR / 2), s[0], more / s[0], when, c[1])
    u = rest / season.sd(day)
    season.spread *= u.std()
    return season, u / u.std()


def deviations(season, dates, x):
    """The same deviations for later data. The trend is not carried beyond the data it was fitted to."""
    _, day = _days(dates)
    return (_f8(x) - season.mean(day)) / season.sd(day)


def _log_normal(x, mean, var):
    return -0.5 * (np.log(2 * math.pi * var) + (x - mean) ** 2 / var)


# --- regimes -------------------------------------------------------------------------------------------------------------

@dataclass
class Regimes:
    """A Markov chain of k regimes, lowest level first. In regime r the deviation u reverts to level[r] with the spread sigma[r] and
    forgets its past as exp(-days / reversion[r]). move[r][s]: chance of going from r to s in a day. k = 1 is a plain OU process."""
    level: np.ndarray
    sigma: np.ndarray
    reversion: np.ndarray
    move: np.ndarray
    loglik: float = 0.0
    count: int = 0

    @property
    def k(self):
        return len(self.level)

    @property
    def b(self):
        return np.exp(-1 / self.reversion)

    @property
    def share(self):
        """Long-run share of days in each regime."""
        a = np.vstack([self.move.T - np.eye(self.k), np.ones(self.k)])
        return np.maximum(np.linalg.lstsq(a, np.r_[np.zeros(self.k), 1], rcond=None)[0], 0)

    @property
    def mean(self):
        """Long-run mean of u. The deviation lags behind the regime, so this is not the average of the levels."""
        b, share = self.b, self.share
        return float(np.linalg.solve(np.eye(self.k) - b[:, None] * self.move.T, share * self.level * (1 - b)).sum())

    @property
    def days(self):
        """Average days in each regime before it ends."""
        return 1 / np.maximum(1e-12, 1 - np.diag(self.move))

    @property
    def bic(self):
        return -2 * self.loglik + self.k * (self.k + 2) * math.log(max(2, self.count))

    def simulate(self, n, steps=100, seed=1):
        """n values of u, each at the end of its own path."""
        rng = np.random.default_rng(seed)
        cumulative, at, x = self.move.cumsum(1), rng.integers(0, self.k, n), np.zeros(n)
        noise = self.sigma * np.sqrt(1 - self.b ** 2)
        for _ in range(steps):
            at = np.minimum((rng.random(n)[:, None] > cumulative[at]).sum(1), self.k - 1)
            x = self.level[at] + self.b[at] * (x - self.level[at]) + noise[at] * rng.standard_normal(n)
        return x

    def _predicted(self, u):
        """Mean and variance of every day in each regime, given the day before."""
        mean = np.vstack([self.level, self.level + self.b * (u[:-1, None] - self.level)])
        var = np.vstack([self.sigma ** 2, np.tile(self.sigma ** 2 * (1 - self.b ** 2), (len(u) - 1, 1))])
        return mean, var

    def chances(self, u, smooth=True):
        """Chance of each regime on each day, given all data, or only the data up to that day."""
        u = _f8(u)
        alpha, gamma, _, _ = _hmm(_log_normal(u[:, None], *self._predicted(u))[:, :, None], self.share[:, None], self.move[:, :, None], smooth)
        return (gamma if smooth else alpha)[:, :, 0]

    def score(self, u):
        """Log density of each day given the days before, and the predicted chance of a lower value, which is uniform if the model
        is right."""
        u = _f8(u)
        mean, var = self._predicted(u)
        before = np.vstack([self.share, self.chances(u, False)[:-1] @ self.move])
        return np.log((before * np.exp(_log_normal(u[:, None], mean, var))).sum(1)), (before * Dist("normal").cdf((u[:, None] - mean) / np.sqrt(var))).sum(1)


def _hmm(logdens, start, move, smooth=True):
    n, k, lanes = logdens.shape
    alpha, gamma, pairs, ll = np.empty((n, k, lanes)), np.empty((n, k, lanes)) if smooth else None, np.empty((k, k, lanes)), np.empty(lanes)
    _call("pgp_hmm", n, k, lanes, _f8(start), _f8(move), _f8(logdens), alpha, gamma, pairs, ll)
    return alpha, gamma, pairs, ll


def fit_regimes(u, k=2, starts=16, rounds=500, seed=1):
    """Maximum likelihood by expectation maximization from several random starts at once, which avoids poor local solutions."""
    u = _f8(u)
    if not 1 <= k <= 8 or len(u) < 50 * k:
        raise FitError("needs at least 50 values per regime, and at most 8 regimes")
    rng = np.random.default_rng(seed)
    x, y, n = u[:-1], u[1:], len(u)
    a, b = rng.normal(0, 0.4, (k, starts)), rng.uniform(0.3, 0.9, (k, starts))
    v = rng.uniform(0.2, 1.2, (k, starts)) * np.var(y - x)
    stay = rng.uniform(0.7, 0.97, starts)
    move = np.where(np.eye(k, dtype=bool)[:, :, None], stay if k > 1 else 1.0, (1 - stay) / max(1, k - 1))
    start, last = np.full((k, starts), 1 / k), np.full(starts, -np.inf)
    parts = np.stack([np.ones(n - 1), x, y, x * x, x * y, y * y])
    for _ in range(rounds):
        dens = np.concatenate([np.zeros((1, k, starts)), _log_normal(y[:, None, None], a + b * x[:, None, None], v)])  # the first day is given
        _, gamma, pairs, ll = _hmm(dens, start, move)
        w, wx, wy, wxx, wxy, wyy = (parts @ gamma[1:].reshape(n - 1, -1)).reshape(6, k, starts)
        w = np.maximum(w, 1e-9)
        b = np.clip((w * wxy - wx * wy) / np.maximum(w * wxx - wx ** 2, 1e-12), 0.01, 0.98)
        a = (wy - b * wx) / w
        v = np.maximum((wyy - 2 * a * wy - 2 * b * wxy + a * a * w + 2 * a * b * wx + b * b * wxx) / w, 1e-4 * np.var(y))
        move = np.maximum(pairs, 1e-9)
        move = move / move.sum(1, keepdims=True)
        start = gamma[0]
        if np.all(ll - last < 1e-5):
            break
        last = ll
    best = int(np.argmax(ll))
    a, b, v, move = a[:, best], b[:, best], v[:, best], move[:, :, best]
    level = a / (1 - b)
    order = np.argsort(level)
    out = Regimes(level[order], np.sqrt(v / (1 - b * b))[order], -1 / np.log(b[order]), move[np.ix_(order, order)], 0.0, n)
    out.loglik = float(out.score(u)[0].sum())
    return out


def _regimes_of(q, k):
    eta = np.zeros((k, k))
    eta[~np.eye(k, dtype=bool)] = q[3 * k:]
    return q[:k], np.exp(q[k:2 * k]), 1 / (1 + np.exp(-q[2 * k:3 * k])), np.exp(eta - np.logaddexp.reduce(eta, axis=1, keepdims=True))


def sample_regimes(u, best, chains=4, warmup=300, draws=300, seed=1):
    """Posterior around the result of fit_regimes: a list of Regimes, and the chains."""
    u, k, b = _f8(u), best.k, best.b
    off = ~np.eye(k, dtype=bool)
    start = np.r_[best.level, np.log(best.sigma), np.log(b / (1 - b)), np.log(np.maximum(best.move, 1e-6) / np.diag(best.move)[:, None])[off]]
    centre, wide = np.r_[np.zeros(2 * k), np.ones(k), np.full(k * (k - 1), -2.5)], np.r_[np.full(k, 2.0), np.ones(k), np.full(k, 1.5), np.full(k * (k - 1), 1.5)]
    x, y, even = u[:-1, None], u[1:, None], np.full((k, 1), 1 / k)

    def logp(q):
        if not np.abs(q).max() < 30:
            return -np.inf, np.zeros(len(q))
        level, sigma, b, move = _regimes_of(q, k)
        v = sigma ** 2 * (1 - b * b)
        e, first = y - level - b * (x - level), u[0] - level
        dens = np.vstack([_log_normal(u[0], level, sigma ** 2), _log_normal(e, 0, v)])
        _, gamma, pairs, ll = _hmm(dens[:, :, None], even, move[:, :, None])
        g0, g = gamma[0, :, 0], gamma[1:, :, 0]
        # The gradient of the likelihood is the expected gradient with known regimes (Fisher's identity).
        r = g * e / v
        by_v = 0.5 * ((r * e).sum(0) - g.sum(0)) / v
        by_level = (1 - b) * r.sum(0) + g0 * first / sigma ** 2
        by_sigma = 2 * v * by_v + g0 * ((first / sigma) ** 2 - 1)
        by_b = (r * (x - level)).sum(0) - 2 * b * sigma ** 2 * by_v
        by_move = pairs[:, :, 0] - pairs[:, :, 0].sum(1, keepdims=True) * move
        d = (q - centre) / wide
        return ll[0] - 0.5 * d @ d, np.r_[by_level, by_sigma, by_b * b * (1 - b), by_move[off]] - d / wide
    names = [f"{n} {i + 1}" for n in ("level", "log sigma", "memory") for i in range(k)] + [f"move {i + 1}-{j + 1}" for i in range(k) for j in range(k) if i != j]
    top, _, cov = maximize(logp, start)
    c = sample(logp, top, names, chains, warmup, draws, cov + 1e-6 * np.eye(len(top)), seed=seed)
    out = []
    for q in c.flat:
        level, sigma, b, move = _regimes_of(q, k)
        out.append(Regimes(level.copy(), sigma, -1 / np.log(b), move, 0.0, len(u)))
    return out, c


# --- GARCH -----------------------------------------------------------------------------------------------------------------

@dataclass
class Garch:
    """u[t] = c + phi u[t-1] + e[t], where e has the variance h[t] = omega + (alpha + gamma if e[t-1] < 0) e[t-1]^2 + beta h[t-1]."""
    c: float
    phi: float
    omega: float
    alpha: float
    beta: float
    gamma: float
    h0: float
    loglik: float = 0.0
    count: int = 0

    @property
    def persistence(self):
        return self.alpha + self.beta + self.gamma / 2

    @property
    def mean(self):
        """Long-run mean of u."""
        return self.c / (1 - self.phi)

    @property
    def sigma(self):
        """Long-run standard deviation of u."""
        return math.sqrt(self.omega / (1 - self.persistence) / (1 - self.phi ** 2))

    @property
    def bic(self):
        return -2 * self.loglik + 6 * math.log(max(2, self.count))

    def simulate(self, n, steps=300, seed=1):
        """n values of u, each at the end of its own path."""
        rng = np.random.default_rng(seed)
        x, h = np.full(n, self.mean), np.full(n, self.omega / (1 - self.persistence))
        for _ in range(steps):
            e = np.sqrt(h) * rng.standard_normal(n)
            x = self.c + self.phi * x + e
            h = self.omega + (self.alpha + self.gamma * (e < 0)) * e * e + self.beta * h
        return x

    def variances(self, u):
        u = _f8(u)
        e = np.r_[0.0, u[1:] - self.c - self.phi * u[:-1]]
        news = (np.where(e < 0, self.alpha + self.gamma, self.alpha) * e * e + self.omega).tolist()
        h = [self.h0, self.h0]
        for t in range(2, len(u)):
            h.append(news[t - 1] + self.beta * h[-1])
        return np.array(h[:len(u)])

    def score(self, u):
        """As Regimes.score."""
        u = _f8(u)
        h = self.variances(u)
        h[0] = self.sigma ** 2
        mean = np.r_[self.c / (1 - self.phi), self.c + self.phi * u[:-1]]
        return _log_normal(u, mean, h), Dist("normal").cdf((u - mean) / np.sqrt(h))


def _garch_parameters(q):
    """(c, phi, omega, alpha, beta, gamma) of a stationary process from six free numbers, and the derivatives [parameter][q]."""
    phi, v, rho = 1 / (1 + math.exp(-q[1])), math.exp(q[2]), 1 / (1 + math.exp(-q[3]))
    free = np.r_[q[4:], 0.0]
    part = np.exp(free - np.logaddexp.reduce(free))  # of rho: alpha, gamma / 2, beta
    p = np.array([q[0], phi, v * (1 - rho), rho * part[0], rho * part[2], 2 * rho * part[1]])
    j, d = np.zeros((6, 6)), rho * (1 - rho)
    j[0, 0], j[1, 1], j[2, 2] = 1, phi * (1 - phi), p[2]
    j[2, 3], j[3, 3], j[4, 3], j[5, 3] = -v * d, d * part[0], d * part[2], 2 * d * part[1]
    for a, b, scale in ((3, 0, 1), (4, 2, 1), (5, 1, 2)):
        for s in (0, 1):
            j[a, 4 + s] = scale * rho * part[b] * ((b == s) - part[s])
    return p, j


def fit_garch(u, chains=0, warmup=300, draws=300, seed=1):
    """Posterior mode under weak priors. With chains > 0 returns (fit, list of Garch drawn from the posterior, chains)."""
    u = _f8(u)
    if len(u) < 100:
        raise FitError("needs at least 100 values")
    h0 = float(np.var(u[1:] - np.polyval(np.polyfit(u[:-1], u[1:], 1), u[:-1])))
    centre, wide = np.array([0, 1, math.log(h0), 2, -2, -2]), np.array([1, 1.5, 1, 1.5, 1.5, 1.5])

    def logp(q):
        if not np.abs(q).max() < 30:
            return -np.inf, np.zeros(6)
        p, j = _garch_parameters(q)
        nll, grad = np.empty(1), np.empty(6)
        _call("pgp_garch_nll", len(u), 1, u, p, h0, nll, grad)
        d = (q - centre) / wide
        return -nll[0] - 0.5 * d @ d, -(j.T @ grad) - d / wide
    # Many starting points at once, one per lane.
    tries = centre + wide * np.random.default_rng(seed).standard_normal((512, 6)) * 0.7
    nll = np.empty(512)
    _call("pgp_garch_nll", len(u), 512, u, _f8(np.stack([_garch_parameters(q)[0] for q in tries], 1)), h0, nll, None)
    top, _, cov = maximize(logp, tries[np.nanargmin(nll)])

    def make(q):
        return Garch(*_garch_parameters(q)[0].tolist(), h0, 0.0, len(u))
    best = make(top)
    best.loglik = float(best.score(u)[0].sum())
    if not chains:
        return best
    c = sample(logp, top, ["c", "memory", "log variance", "persistence", "share of shocks", "share of falls"], chains, warmup, draws, cov + 1e-6 * np.eye(6), seed=seed)
    return best, [make(q) for q in c.flat], c


# --- a series of any step length ---------------------------------------------------------------------------------------------

MOVEMENTS = ("plain", "regimes", "garch", "best")


@dataclass
class Path:
    """mean + daily and yearly cycles + spread(day) * u, where u follows `model` in steps of `step` hours."""
    step: float
    mean: float
    swing: float
    peak: float            # hour of the day
    yearly: float
    yearly_peak: float     # days after 1 January
    spread: float          # standard deviation around the cycles
    spread_swing: float
    spread_peak: float
    model: object
    candidates: dict       # name -> model
    u: np.ndarray
    count: int
    coverage: float        # share of the last 30% within the 90% band for the next step, fitted on the first 70%


def fit_path(hours, x, movement="best", daily=True, yearly=False):
    """hours: since 1970 if there is a yearly cycle. The values must be evenly spaced; a few missing ones are filled in."""
    if movement not in MOVEMENTS:
        raise ValueError(f"Unknown movement {movement}")
    hours, x = _f8(hours), _f8(x)
    ok = np.isfinite(hours) & np.isfinite(x)
    hours, at = np.unique(hours[ok], return_index=True)
    x = x[ok][at]
    if len(x) < 200:
        raise FitError("Regimes and GARCH need at least 200 values")
    step = float(np.median(np.diff(hours)))
    place = (hours - hours[0]) / step
    n = int(round(place[-1])) + 1
    if n > 200_000:
        raise FitError("Regimes and GARCH take at most 200,000 values. Use a longer time step")
    if np.any(np.abs(place - np.round(place)) > 0.05) or len(x) < 0.95 * n:
        raise FitError("Regimes and GARCH need evenly spaced times, with at most 5% of the values missing")
    count, grid = len(x), hours[0] + step * np.arange(n)
    x = np.interp(grid, hours, x)
    daily = daily and step <= 6
    start = np.datetime64("1970-01-01T00", "h") + np.round(grid).astype("timedelta64[h]")
    day = (start - start.astype("datetime64[Y]")).astype(float) / 24
    if yearly and n * step < 1.5 * YEAR * 24:
        raise FitError("A yearly cycle needs at least a year and a half of data")
    d, w = grid * (math.pi / 12), day * (2 * math.pi / YEAR)
    columns = [np.ones(n)] + ([np.cos(d), np.sin(d)] if daily else []) + ([np.cos(w), np.sin(w)] if yearly else [])
    a = np.stack(columns, 1)
    c = np.linalg.lstsq(a, x, rcond=None)[0]
    u = x - a @ c
    swing, peak = _wave(c[1], c[2], 24) if daily else (0.0, 0.0)
    wave, when = _wave(*c[-2:], YEAR) if yearly else (0.0, 0.0)
    more, most = 0.0, 0.0
    if yearly:
        s = np.linalg.lstsq(a[:, [0, -2, -1]], np.abs(u), rcond=None)[0]
        more, most = _wave(s[1] / s[0], s[2] / s[0], YEAR)
        more = min(more, 0.9)
        u = u / (1 + more * np.cos(w - 2 * math.pi / YEAR * most))
    spread = float(u.std())
    if not spread > 0:
        raise FitError("The values do not vary around their cycles")
    u = u / spread
    makers = {"One process": lambda v: fit_regimes(v, 1, starts=1)}
    if movement in ("regimes", "best"):
        makers.update({"2 regimes": lambda v: fit_regimes(v, 2, 8, 200), "3 regimes": lambda v: fit_regimes(v, 3, 8, 200)})
    if movement in ("garch", "best"):
        makers["GARCH"] = fit_garch
    found = {name: make(u) for name, make in makers.items()}
    may = [n for n in found if movement == "best" or (movement == "plain") == (n == "One process")]
    name = min(may, key=lambda n: found[n].bic)
    cut = int(0.7 * n)
    _, below = makers[name](u[:cut]).score(u)
    return Path(step, float(c[0]), swing, peak, wave, when, spread, more, most, found[name], found, u, count, float(np.mean((below[cut:] > 0.05) & (below[cut:] < 0.95))))


def calibration(below):
    """Largest gap between the predicted and the seen share of values below any level (Kolmogorov-Smirnov). 0 is perfect."""
    p, n = np.sort(below), len(below)
    return float(np.max(np.abs(p - (np.arange(n) + 0.5) / n)) + 0.5 / n)
