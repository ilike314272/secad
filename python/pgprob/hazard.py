"""How failures respond to stress, P(X | Y): counts of failures among units at risk, with effects that differ between groups
and a shared factor that makes units fail together."""
import ctypes
import math
from dataclasses import dataclass

import numpy as np

from . import FitError, _call, _d, _f8, _lib, _P
from .learn import Chains, _int, _run, _u32, _u64


class _Counts(ctypes.Structure):
    _fields_ = [(k, ctypes.c_size_t) for k in ("rows", "shared", "varying", "groups")] + [(k, _P) for k in ("x", "z", "offset", "y", "first", "prior_mean", "prior_sd")] + [("spread", _d)]


def hinge(x, reference, side):
    """Distance above (side 1) or below (side -1) the reference, as the engine's effects use it."""
    return np.maximum(0.0, side * (_f8(x) - reference))


@dataclass
class Hazard:
    """Draws of the posterior of: log(failures per unit at risk) = beta' x + theta[group]' z. With kappa, the variance of a row's
    count is mean + mean^2 / kappa: the rate is multiplied by a factor of variance 1 / kappa that all units of the row share."""
    beta: np.ndarray     # [draw][shared]
    mu: np.ndarray       # [draw][varying]: the average group
    tau: np.ndarray      # [draw][varying]: spread between groups
    theta: np.ndarray    # [draw][group][varying]
    kappa: np.ndarray    # [draw]
    groups: list
    shared: list
    varying: list
    chains: Chains

    def log_rate(self, x, z, group, draws=slice(None)):
        """Log rate per unit for rows of one group: [draw][row]."""
        x, z = np.atleast_2d(_f8(x)), np.atleast_2d(_f8(z))
        return self.beta[draws] @ x.T + self.theta[draws, self.groups.index(group)] @ z.T

    @property
    def shared_sigma(self):
        """The shared factor as a normal term in the log rate: its standard deviation, for the same variance of the factor."""
        return np.sqrt(np.log1p(1 / self.kappa))


def _arrange(y, exposure, group, x, z):
    y, exposure, group = _f8(y), _f8(exposure), np.asarray(group)
    if not len(y) or not len(y) == len(exposure) == len(group):
        raise ValueError("events, exposure and group must have the same length")
    x = np.zeros((len(y), 0)) if x is None else _f8(x).reshape(len(y), -1)
    z = np.ones((len(y), 1)) if z is None else _f8(z).reshape(len(y), -1)
    if not all(np.isfinite(a).all() for a in (y, exposure, x, z)) or np.any(y < 0) or np.any(y != np.floor(y)) or np.any(exposure <= 0):
        raise ValueError("failures must be whole numbers, units at risk positive, and nothing missing")
    if not y.any():
        raise FitError("there are no failures to learn from")
    order = np.argsort(group, kind="stable")
    names, first = np.unique(group[order], return_index=True)
    return y[order], np.log(exposure[order]), x[order], z[order], names.tolist(), np.r_[first, len(y)].astype("i8")


def _mode(y, offset, x, z, first, mean, sd, spread, rounds=40):
    """Posterior mode of the effects by Newton steps, and the covariance there. Their spread and kappa are updated in between."""
    k, v, groups = x.shape[1], z.shape[1], len(first) - 1
    q = np.zeros(k + v + groups * v)
    q[k] = q[k + v::v] = math.log(y.sum() / np.exp(offset).sum())
    tau, kappa, fleet = np.full(v, spread / 2), 5.0, np.arange(k, k + v)
    for i in range(rounds):
        info, score = np.diag(np.r_[sd ** -2.0, np.zeros(groups * v)]), np.r_[(mean - q[:k + v]) / sd ** 2, np.zeros(groups * v)]
        extra = weight = 0.0
        for g in range(groups):
            a, b = first[g], first[g + 1]
            mine = np.arange(k + v + g * v, k + v + (g + 1) * v)
            at, f = np.r_[np.arange(k), mine], np.hstack([x[a:b], z[a:b]])
            m = np.exp(np.clip(offset[a:b] + f @ q[at], -50, 20))
            w = m * kappa / (m + kappa)
            score[at] += f.T @ ((y[a:b] - m) * kappa / (m + kappa))
            info[np.ix_(at, at)] += f.T @ (f * w[:, None])
            extra += ((y[a:b] - m) ** 2 - m).sum()
            weight += (m ** 2).sum()
            d = (q[fleet] - q[mine]) / tau ** 2
            score[mine] += d
            score[fleet] -= d
            info[mine, mine] += tau ** -2
            info[fleet, fleet] += tau ** -2
            info[mine, fleet] -= tau ** -2
            info[fleet, mine] -= tau ** -2
        cov = np.linalg.inv(info)
        step = cov @ score
        q = q + step * min(1, 2 / np.abs(step).max())
        theta, each = q[k + v:].reshape(groups, v), np.diag(cov)[k + v:].reshape(groups, v)
        tau = np.clip(np.sqrt(((theta - q[fleet]) ** 2 + each).mean(0)), 1e-2 * spread, 3 * spread)
        kappa = float(np.clip(weight / max(extra, 1e-9), 0.05, 1e4))
        if np.abs(step).max() < 1e-4 and i > 3:
            break
    return q, (cov + cov.T) / 2, tau, kappa


def fit_hazard(events, exposure, group, shared=None, varying=None, names=(), varying_names=(), spread=0.5, chains=4, warmup=400, draws=400, seed=1):
    """Sample the posterior. events: failures per row, among `exposure` units at risk. shared: [row][effect], the same in all groups.
    varying: [row][effect], different in each group around a common mean; by default only the level. Its first column should be 1.

    Priors are wide: N(0, 3^2) for the change of the log rate that a typical change of an effect's input makes."""
    y, offset, x, z, groups, first = _arrange(events, exposure, group, shared, varying)
    k, v, many = x.shape[1], z.shape[1], len(groups)
    names, varying_names = list(names) or [f"effect {i + 1}" for i in range(k)], list(varying_names) or ["level"] + [f"effect {k + i}" for i in range(1, v)]
    if len(names) != k or len(varying_names) != v:
        raise ValueError("names must match the effects")
    sx, sz = x.std(0), np.where(z.std(0) > 0, z.std(0), 1)
    if np.any(sx == 0):
        raise FitError(f"{names[int(np.argmin(sx))]} is the same in every row")
    x, z = x / sx, z / sz  # sampled in units of typical changes
    mean, sd = np.zeros(k + v), np.full(k + v, 3.0)
    mean[k] = math.log(y.sum() / np.exp(offset).sum())
    q, cov, tau, kappa = _mode(y, offset, x, z, first, mean, sd, spread)
    size = k + 2 * v + many * v + 1
    at = np.r_[np.arange(k + v), np.arange(k + 2 * v, size - 1)]
    start, guess = np.empty(size), np.zeros((size, size))
    start[at], start[k + v:k + 2 * v], start[-1] = q, np.log(tau), math.log(kappa)
    guess[np.ix_(at, at)] = cov
    spreads = np.arange(k + v, k + 2 * v)
    guess[spreads, spreads] = 1 / (2 * max(1, many - 1))
    guess[-1, -1] = 2 / max(10.0, np.count_nonzero(y))
    chol = np.linalg.cholesky(guess)
    columns = [_f8(x.T), _f8(z.T), offset, y, first, mean, sd]
    m = _Counts(len(y), k, v, many, *(a.ctypes.data_as(_P) for a in columns), spread)

    def one(c, out, stats):
        _call("pgp_sample_counts", ctypes.byref(m), start, chol, _int(warmup), _int(draws), 0.85, _int(10), _u64(seed), _u32(c), out, ctypes.byref(stats))
    labels = [*names, *(f"mean {n}" for n in varying_names), *(f"log spread {n}" for n in varying_names), *(f"{n} {g}" for g in groups for n in varying_names), "log kappa"]
    c = _run(one, size, labels, chains, draws)
    c.draws[..., :k] /= sx
    c.draws[..., k:k + v] /= sz
    c.draws[..., k + v:k + 2 * v] -= np.log(sz)
    c.draws[..., k + 2 * v:-1] /= np.tile(sz, many)
    f = c.flat
    return Hazard(f[:, :k], f[:, k:k + v], np.exp(f[:, k + v:k + 2 * v]), f[:, k + 2 * v:-1].reshape(len(f), many, v), np.exp(f[:, -1]), groups, names, varying_names, c)


def count_logpmf(y, mean, kappa):
    """Log probability of a count with this mean and the variance mean + mean^2 / kappa. Arguments broadcast."""
    y, mean, kappa = np.broadcast_arrays(*(np.asarray(a, "f8") for a in (y, mean, kappa)))
    total = np.log(mean + kappa)
    return _log_gamma(y + kappa) - _log_gamma(kappa) - _log_gamma(y + 1) + kappa * (np.log(kappa) - total) + y * (np.log(np.maximum(mean, 1e-300)) - total)


def _log_gamma(x):
    x = _f8(x)
    out = np.empty(x.shape)
    _lib.pgp_log_gamma(ctypes.c_size_t(x.size), x.ctypes.data_as(_P), out.ctypes.data_as(_P))
    return out
