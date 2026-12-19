"""Markov chain Monte Carlo, neural networks and stochastic differential equations on the kernels of pg-prob."""
import ctypes
import math
import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field

import numpy as np

from . import FitError, _call, _d, _f8, _lib, _P

_size, _int, _u64, _u32 = ctypes.c_size_t, ctypes.c_int, ctypes.c_uint64, ctypes.c_uint32


class _Chain(ctypes.Structure):
    _fields_ = [("step", _d), ("accept", _d), ("divergent", _int), ("truncated", _int), ("leaps", _d)]


@dataclass
class Chains:
    """Draws of a posterior: [chain][draw][parameter], with checks that the chains agree."""
    draws: np.ndarray
    names: list
    stats: list = field(default_factory=list)

    @property
    def flat(self):
        return self.draws.reshape(-1, self.draws.shape[2])

    @property
    def rhat(self):
        """Split R-hat per parameter. Above 1.01 the chains have not settled on one distribution."""
        n = self.draws.shape[1] // 2
        x = np.concatenate([self.draws[:, :n], self.draws[:, n:2 * n]])
        within, between = x.var(1, ddof=1).mean(0), x.mean(1).var(0, ddof=1)
        return np.sqrt((n - 1) / n + between / np.maximum(within, 1e-300))

    @property
    def ess(self):
        """How many independent draws the mean of each parameter is worth (Geyer's initial sequence over all chains)."""
        m, n, k = self.draws.shape
        x = self.draws - self.draws.mean(1, keepdims=True)
        size = 1 << (2 * n - 1).bit_length()
        f = np.fft.rfft(x, size, axis=1)
        cov = np.fft.irfft(f * np.conj(f), size, axis=1)[:, :n].mean(0) / n  # averaged over the chains
        within = cov[0] * n / (n - 1)
        total = cov[0] + (self.draws.mean(1).var(0, ddof=1) if m > 1 else 0)
        rho = 1 - (within - cov) / np.maximum(total, 1e-300)
        rho[0] = 1
        pairs = rho[:n // 2 * 2].reshape(-1, 2, k).sum(1)
        out = np.empty(k)
        for j in range(k):
            end = np.flatnonzero(pairs[:, j] <= 0)
            p = np.minimum.accumulate(pairs[:end[0] if len(end) else None, j])
            out[j] = m * n / max(2 * p.sum() - 1, 1 / math.log10(m * n))
        return out

    @property
    def divergent(self):
        return sum(s.divergent for s in self.stats)

    @property
    def settled(self):
        return bool(self.rhat.max() < 1.02 and self.ess.min() > 100 and self.divergent <= len(self.flat) / 1000)

    def summary(self):
        """(name, mean, standard deviation, 5%, 95%, R-hat, effective draws) per parameter."""
        x, r, e = self.flat, self.rhat, self.ess
        low, high = np.quantile(x, [0.05, 0.95], axis=0)
        return [(name, x[:, i].mean(), x[:, i].std(), low[i], high[i], r[i], e[i]) for i, name in enumerate(self.names)]


def _run(one, size, names, chains, draws):
    """Runs one(chain, out, stats) for every chain on its own thread; the kernels release Python's lock."""
    out, stats = np.empty((chains, draws, size)), [_Chain() for _ in range(chains)]
    with ThreadPoolExecutor(min(chains, os.cpu_count() or 1)) as pool:
        list(pool.map(lambda c: one(c, out[c], stats[c]), range(chains)))
    return Chains(out, list(names), stats)


def sample(logp, start, names=None, chains=4, warmup=500, draws=500, cov=None, target=0.8, depth=10, seed=1):
    """Draws from the density exp(logp) with the no-U-turn sampler. logp(q) returns the log density, up to a constant, and its
    gradient. start: one point, or one per chain. cov: a guess of the covariance, which shortens the warm-up."""
    start = np.atleast_2d(_f8(start))
    n = start.shape[1]
    chol = None if cov is None else np.linalg.cholesky(_f8(cov))
    failed = []

    @ctypes.CFUNCTYPE(_d, _P, ctypes.POINTER(_d), ctypes.POINTER(_d))
    def call(_, q, grad):
        try:
            value, slope = logp(np.ctypeslib.as_array(q, (n,)).copy())
            np.ctypeslib.as_array(grad, (n,))[:] = slope
            return float(value)
        except Exception as e:  # must not cross the C code
            failed.append(e)
            return math.nan

    def one(c, out, stats):
        _call("pgp_nuts", n, call, None, _f8(start[c % len(start)]), chol, _int(warmup), _int(draws), float(target), _int(depth), _u64(seed), _u32(c), out, ctypes.byref(stats))
    try:
        return _run(one, n, names or [f"q{i}" for i in range(n)], chains, draws)
    finally:
        if failed:
            raise failed[0]


def maximize(f, start, rounds=500, tolerance=1e-7):
    """Climb to a maximum of f(q) -> (value, gradient) by the BFGS method. Returns the point, the value and an estimate of the
    covariance."""
    q = _f8(start).copy()
    value, grad = f(q)
    inverse = np.eye(len(q)) / max(1.0, np.abs(grad).max())
    for _ in range(rounds):
        step = inverse @ grad
        gain = grad @ step
        if gain < tolerance:
            break
        t = 1.0
        while True:
            at = q + t * step
            v, g = f(at)
            if math.isfinite(v) and v >= value + 1e-4 * t * gain:
                break
            t /= 2
            if t < 1e-12:
                return q, value, inverse
        s, y = at - q, grad - g
        if s @ y > 1e-12 * np.linalg.norm(s) * np.linalg.norm(y):
            rho = 1 / (s @ y)
            left = np.eye(len(q)) - rho * np.outer(s, y)
            inverse = left @ inverse @ left.T + rho * np.outer(s, s)
        q, value, grad = at, v, g
    return q, value, inverse


# --- neural networks --------------------------------------------------------------------------------------------------

LOSSES = {"square": 0, "event": 1, "count": 2}


class _Training(ctypes.Structure):
    _fields_ = [("loss", _int), ("batch", _size), ("epochs", _int), ("patience", _int), ("rate", _d), ("decay", _d), ("seed", _u64)]


_lib.pgp_net_size.restype = _size


class Net:
    """An ensemble of small tanh networks. Where its members disagree, the data did not settle the answer.

    loss: "count" for numbers of events with the log of the exposure as `offset`, "event" for 0/1 or shares, "square" for values.
    predict() gives the log rate, the log odds or the value."""

    def __init__(self, hidden=(32, 32), loss="count", members=5, epochs=100, batch=256, rate=3e-3, decay=1e-2, patience=15, seed=1):
        self.hidden, self.loss, self.members = tuple(hidden), loss, members
        self.options = dict(loss=LOSSES[loss], batch=batch, epochs=epochs, patience=patience, rate=rate, decay=decay)
        self.seed, self.weights, self.history = seed, None, []

    def _scaled(self, x):
        return _f8((np.atleast_2d(_f8(x)) - self.mean) / self.sd)

    def fit(self, x, y, offset=None, held=None):
        """held: (x, y, offset) rows that decide when to stop. Take them from other times than the training rows."""
        x = np.atleast_2d(_f8(x))
        self.mean, self.sd = x.mean(0), np.where(x.std(0) > 0, x.std(0), 1)
        self.width = (_size * (len(self.hidden) + 2))(x.shape[1], *self.hidden, 1)
        layers = _size(len(self.hidden) + 1)
        size, data = _lib.pgp_net_size(layers, self.width), (self._scaled(x), None if offset is None else _f8(offset), _f8(y))
        other = (None, None, None) if held is None else (self._scaled(held[0]), None if held[2] is None else _f8(held[2]), _f8(held[1]))

        def one(i):
            p, history, epochs = np.empty(size), np.full((self.options["epochs"], 2), np.nan), _int()
            t = _Training(seed=self.seed + i, **self.options)
            _call("pgp_net_train", layers, self.width, p, ctypes.byref(t), len(x), *data, 0 if held is None else len(other[0]), *other, history, ctypes.byref(epochs))
            return p, history[:epochs.value]
        with ThreadPoolExecutor(min(self.members, os.cpu_count() or 1)) as pool:
            done = list(pool.map(one, range(self.members)))
        self.weights, self.history = [p for p, _ in done], [h for _, h in done]
        return self

    def each(self, x):
        """Output of every member: [member][row]."""
        x = self._scaled(x)
        out = np.empty((self.members, len(x)))
        for p, y in zip(self.weights, out):
            _call("pgp_net_eval", _size(len(self.hidden) + 1), self.width, p, len(x), x, y)
        return out

    def predict(self, x):
        """Mean over the members, and their standard deviation."""
        y = self.each(x)
        return y.mean(0), y.std(0, ddof=1) if self.members > 1 else np.zeros(y.shape[1])


# --- stochastic differential equations ----------------------------------------------------------------------------------

def sde(drift, diffusion, start, steps, dt, slope=None, inner=1, jumps=0.0, jump_mean=0.0, jump_sd=0.0, t0=0.0, seed=1, entity=0):
    """Paths of dy = drift(t, y) dt + diffusion(t, y) dW + jumps: [step][scenario], one scenario per value of `start`.

    slope(t, y) is the derivative of the diffusion by y. With it the paths converge with order 1 (Milstein), otherwise 1/2.
    inner: steps per dt. jumps: how many come per unit of time on average, each of size N(jump_mean, jump_sd^2)."""
    start = np.atleast_1d(_f8(start))
    path, failed = np.empty((steps + 1, len(start))), []
    path[0] = start

    @ctypes.CFUNCTYPE(_int, _P, _d, _size, *[ctypes.POINTER(_d)] * 4)
    def call(_, t, n, y, a, b, c):
        try:
            y = np.ctypeslib.as_array(y, (n,))
            np.ctypeslib.as_array(a, (n,))[:] = drift(t, y)
            np.ctypeslib.as_array(b, (n,))[:] = diffusion(t, y)
            if slope:
                np.ctypeslib.as_array(c, (n,))[:] = slope(t, y)
            return 0
        except Exception as e:
            failed.append(e)
            return 1
    try:
        _call("pgp_sde", call, None, len(start), steps, inner, float(t0), float(dt), float(jumps), float(jump_mean), float(jump_sd), _u64(seed), _u32(entity), _u64(0), path)
    except FitError:
        if failed:
            raise failed[0] from None
        raise
    return path
