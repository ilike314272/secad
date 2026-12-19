"""Samplers, regimes, GARCH, failure models, networks and SDEs against known answers and data simulated from known parameters."""
import math
import unittest

import common  # noqa: F401  (import paths)
import numpy as np
import pgprob as pp
from pgprob import hazard, learn, stress


def gradient(f, q, step=1e-5):
    return np.array([(f(q + step * e)[0] - f(q - step * e)[0]) / (2 * step) for e in np.eye(len(q))])


def simulate_regimes(rng, r, days):
    """A path of a switching OU process, and its regimes."""
    u, s, at, x = np.empty(days), np.empty(days, int), 0, 0.0
    sd = r.sigma * np.sqrt(1 - r.b ** 2)
    for t in range(days):
        at = rng.choice(r.k, p=r.move[at])
        x = r.level[at] + r.b[at] * (x - r.level[at]) + sd[at] * rng.standard_normal()
        u[t], s[t] = x, at
    return u, s


class Sampling(unittest.TestCase):
    def test_correlated_normal(self):
        cov = np.array([[4, 1.9, 0], [1.9, 1, 0], [0, 0, 1e-4]])
        mean, inverse = np.array([1, -2, 5]), np.linalg.inv(cov)
        c = learn.sample(lambda q: (-0.5 * (q - mean) @ inverse @ (q - mean), -inverse @ (q - mean)), np.zeros(3), warmup=500, draws=1500)
        self.assertTrue(c.settled, (c.rhat, c.ess, c.divergent))
        error = np.sqrt(np.diag(cov) / c.ess)
        np.testing.assert_array_less(np.abs(c.flat.mean(0) - mean), 4.5 * error)
        np.testing.assert_allclose(np.cov(c.flat.T) / np.sqrt(np.outer(np.diag(cov), np.diag(cov))), cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov))), atol=0.12)

    def test_skewed_density(self):
        # The log of a gamma(3) variable: mean digamma(3), variance trigamma(3).
        c = learn.sample(lambda q: (3 * q[0] - math.exp(min(q[0], 50)), 3 - np.exp(np.minimum(q, 50))), [0.0], warmup=400, draws=4000)
        self.assertAlmostEqual(c.flat.mean(), 0.9227843351, delta=0.03)
        self.assertAlmostEqual(c.flat.var(), 0.3949340668, delta=0.03)

    def test_same_seed_same_draws_and_errors_surface(self):
        f = lambda q: (-0.5 * q @ q, -q)
        a, b = (learn.sample(f, [0.5, 0.5], warmup=50, draws=50, seed=3).draws for _ in range(2))
        np.testing.assert_array_equal(a, b)
        self.assertFalse(np.array_equal(a[0], a[1]))
        with self.assertRaises(ZeroDivisionError):
            learn.sample(lambda q: 1 / 0, [0.0])

    def test_checks_notice_chains_that_disagree(self):
        x = np.random.default_rng(1).standard_normal((4, 500, 2))
        self.assertTrue(learn.Chains(x, ["a", "b"]).settled)
        np.testing.assert_allclose(learn.Chains(x, ["a", "b"]).ess, 2000, rtol=0.25)
        x[0, :, 1] += 1
        self.assertGreater(learn.Chains(x, ["a", "b"]).rhat[1], 1.05)
        slow = np.empty((4, 4000, 1))  # an AR(1) series with b = 0.9 is worth (1 - b) / (1 + b) of its length
        for c in range(4):
            slow[c, :, 0] = simulate_regimes(np.random.default_rng(c), stress.Regimes(np.zeros(1), np.ones(1), np.array([-1 / math.log(0.9)]), np.ones((1, 1))), 4000)[0]
        self.assertAlmostEqual(learn.Chains(slow, ["a"]).ess[0] / 16000, 0.1 / 1.9, delta=0.015)


class Stress(unittest.TestCase):
    TRUE = stress.Regimes(np.array([-1.2, 0.3]), np.array([1.0, 0.6]), np.array([3.0, 2.0]), np.array([[0.85, 0.15], [0.05, 0.95]]))

    def test_season(self):
        dates = np.arange("1995-01-01", "2025-01-01", dtype="datetime64[D]")
        rng = np.random.default_rng(2)
        true = stress.Season(8, 12, 200, 1, 40, 4, 0.3, 15, 0.04)
        day = (dates - dates.astype("datetime64[Y]")).astype(float)
        x = true.mean(day) + 0.04 * (dates - dates[-1]).astype(float) / 365.25 + true.sd(day) * rng.standard_normal(len(dates))
        s, u = stress.fit_season(dates, x)
        for got, want, close in zip((s.level, s.swing, s.peak, s.swing2, s.peak2, s.spread, s.spread_swing, s.spread_peak, s.trend), (8, 12, 200, 1, 40, 4, 0.3, 15, 0.04),
                                    (0.2, 0.15, 1, 0.15, 5, 0.1, 0.04, 6, 0.012)):
            self.assertAlmostEqual(got, want, delta=close)
        self.assertAlmostEqual(u.std(), 1, delta=1e-9)
        np.testing.assert_allclose(stress.deviations(s, dates[-30:], x[-30:]), u[-30:], atol=0.01)

    def test_regimes_are_found(self):
        u, s = simulate_regimes(np.random.default_rng(3), self.TRUE, 12000)
        r = stress.fit_regimes(u, 2)
        np.testing.assert_allclose(r.level, self.TRUE.level, atol=0.15)
        np.testing.assert_allclose(r.sigma, self.TRUE.sigma, rtol=0.1)
        np.testing.assert_allclose(r.move, self.TRUE.move, atol=0.04)
        one, three = stress.fit_regimes(u, 1), stress.fit_regimes(u, 3)
        self.assertLess(r.bic, one.bic)
        self.assertLess(r.bic, three.bic)
        right = lambda m: ((m.chances(u)[:, 0] > 0.5) == (s == 0)).mean()
        self.assertGreater(right(r), right(self.TRUE) - 0.005)  # nothing can tell them apart better than the true model
        score, below = r.score(u)
        self.assertAlmostEqual(score.sum(), r.loglik, delta=1e-6)
        self.assertLess(stress.calibration(below), 0.015)
        self.assertAlmostEqual(r.share[0], (s == 0).mean(), delta=0.04)

    def test_regime_posterior(self):
        u, _ = simulate_regimes(np.random.default_rng(4), self.TRUE, 4000)
        draws, c = stress.sample_regimes(u, stress.fit_regimes(u, 2), draws=250)
        self.assertLess(c.rhat.max(), 1.03)
        self.assertEqual(c.divergent, 0)
        for got, want in (([d.level[0] for d in draws], -1.2), ([d.sigma[1] for d in draws], 0.6), ([d.move[1, 0] for d in draws], 0.05)):
            low, high = np.quantile(got, [0.001, 0.999])
            self.assertTrue(low < want < high, (low, want, high))

    def test_long_run_mean(self):
        u, _ = simulate_regimes(np.random.default_rng(12), self.TRUE, 60_000)
        self.assertAlmostEqual(self.TRUE.mean, u.mean(), delta=0.04)
        self.assertGreater(abs(self.TRUE.share @ self.TRUE.level - self.TRUE.mean), 0.0)

    def test_garch(self):
        rng, n = np.random.default_rng(5), 12000
        u, h, e = np.zeros(n), 0.1 / (1 - 0.95), 0.0
        for t in range(1, n):
            h = 0.1 + (0.05 + (0.1 if e < 0 else 0)) * e * e + 0.85 * h
            e = math.sqrt(h) * rng.standard_normal()
            u[t] = 0.2 + 0.6 * u[t - 1] + e
        g, draws, c = stress.fit_garch(u, chains=4)
        self.assertLess(c.rhat.max(), 1.03)
        for k, want in (("phi", 0.6), ("alpha", 0.05), ("beta", 0.85), ("gamma", 0.1)):
            x = np.array([getattr(d, k) for d in draws])
            self.assertLess(abs(x.mean() - want), 4 * x.std(), k)
        self.assertLess(g.bic, stress.fit_regimes(u, 1).bic)
        self.assertLess(stress.calibration(g.score(u)[1]), 0.015)
        self.assertAlmostEqual(g.sigma, u.std(), delta=0.3)

    def test_path_with_cycles(self):
        """Three years of six-hourly values with both cycles, a few of them missing."""
        hours = 24 * 365.25 * 40 // 24 * 24 + 6.0 * np.arange(4 * 1100)  # from 1 January 2010
        u, _ = simulate_regimes(np.random.default_rng(13), self.TRUE, len(hours))
        u = (u - self.TRUE.mean) / u.std()
        day = (hours / 24 - hours[0] / 24) % 365.25
        x = 10 + 3 * np.cos((hours - 15) * math.pi / 12) + 12 * np.cos((day - 200) * 2 * math.pi / 365.25) + 5 * (1 + 0.3 * np.cos((day - 20) * 2 * math.pi / 365.25)) * u
        keep = np.random.default_rng(1).random(len(x)) > 0.02
        p = stress.fit_path(hours[keep], x[keep], "best", True, True)
        self.assertEqual(p.model.k, 2)
        for got, want, close in ((p.step, 6, 0), (p.mean, 10, 0.5), (p.swing, 3, 0.2), (p.peak, 15, 0.4), (p.yearly, 12, 0.6), (p.yearly_peak, 200, 4), (p.spread, 5, 0.3), (p.spread_swing, 0.3, 0.08), (p.coverage, 0.9, 0.03)):
            self.assertAlmostEqual(got, want, delta=close)
        self.assertLess(p.candidates["2 regimes"].bic, p.candidates["GARCH"].bic)
        self.assertAlmostEqual(p.model.simulate(50_000).std(), 1, delta=0.05)
        self.assertEqual(stress.fit_path(hours, x, "plain").model.k, 1)
        with self.assertRaisesRegex(pp.FitError, "evenly"):
            stress.fit_path(np.cumsum(np.random.default_rng(2).random(500)), x[:500])

    def test_bad_input(self):
        with self.assertRaises(pp.FitError):
            stress.fit_regimes(np.zeros(20), 2)
        with self.assertRaises(pp.FitError):
            stress.fit_season(np.arange("2020-01-01", "2020-06-01", dtype="datetime64[D]"), np.zeros(152))


class Failures(unittest.TestCase):
    def make(self, rng, rows=1500, groups=8):
        group = np.repeat([f"S{i}" for i in range(groups)], rows)
        cold, hot = np.maximum(0, rng.normal(0, 8, len(group))), np.maximum(0, rng.normal(-5, 6, len(group)))
        level, slope = rng.normal(-3.5, 0.4, groups), rng.normal(0.06, 0.02, groups)
        risk = rng.integers(10, 60, len(group)).astype(float)
        at = np.repeat(np.arange(groups), rows)
        rate = np.exp(level[at] + slope[at] * cold + 0.03 * hot)
        return group, cold, hot, level, slope, risk, rng.poisson(risk * rate * rng.gamma(4, 1 / 4, len(group))).astype(float)

    def test_recovers_effects(self):
        group, cold, hot, level, slope, risk, y = self.make(np.random.default_rng(6))
        order = np.random.default_rng(7).permutation(len(y))  # rows may come in any order
        z = np.stack([np.ones(len(y)), cold], 1)
        f = pp.hazard.fit_hazard(y[order], risk[order], group[order], hot[order, None], z[order], ["hot"], ["level", "cold"])
        self.assertTrue(f.chains.settled, (f.chains.rhat.max(), f.chains.ess.min(), f.chains.divergent))
        sure = lambda x, want: self.assertLess(abs(x.mean() - want), 4 * x.std())
        sure(f.beta[:, 0], 0.03)
        sure(f.kappa, 4)
        for g in range(8):
            sure(f.theta[:, g, 0], level[g])
            sure(f.theta[:, g, 1], slope[g])
        np.testing.assert_allclose(f.log_rate([[0.0]], [[1, 10]], "S2")[:, 0], f.theta[:, 2, 0] + 10 * f.theta[:, 2, 1])

    def test_gradient(self):
        import ctypes
        group, cold, hot, *_, risk, y = self.make(np.random.default_rng(8), 40, 3)
        x, z, first = hot[None].copy(), np.stack([np.ones(len(y)), cold]), np.array([0, 40, 80, 120], "i8")
        offset, mean, sd = np.log(risk), np.zeros(3), np.ones(3)
        m = hazard._Counts(len(y), 1, 2, 3, *(a.ctypes.data_as(ctypes.c_void_p) for a in (x, z, offset, y, first, mean, sd)), 0.5)

        def f(q):
            value, grad = ctypes.c_double(), np.empty(len(q))
            pp._call("pgp_counts_logp", ctypes.byref(m), q, ctypes.byref(value), grad)
            return value.value, grad
        q = np.r_[0.02, -3, 0.05, -0.5, -2, -3.2, 0.04, -3.1, 0.06, -2.9, 0.03, 1.2]
        np.testing.assert_allclose(f(q)[1], gradient(f, q), rtol=1e-5, atol=1e-4)

    def test_count_probabilities(self):
        y = np.arange(400.0)
        p = np.exp(hazard.count_logpmf(y, 7.0, 2.5))
        self.assertAlmostEqual(p.sum(), 1, delta=1e-12)
        self.assertAlmostEqual(p @ y, 7, delta=1e-9)
        self.assertAlmostEqual(p @ (y - 7) ** 2, 7 + 49 / 2.5, delta=1e-8)

    def test_bad_input(self):
        for y, risk, error in (([0.5], [1], ValueError), ([1], [0], ValueError), ([0], [1], pp.FitError)):
            with self.assertRaises(error):
                hazard.fit_hazard(y, risk, ["a"])


class Networks(unittest.TestCase):
    def test_gradient(self):
        import ctypes
        rng = np.random.default_rng(9)
        width, layers = (ctypes.c_size_t * 4)(3, 5, 4, 1), ctypes.c_size_t(3)
        x, y, offset, p = rng.standard_normal((7, 3)), rng.integers(0, 2, 7).astype(float), rng.standard_normal(7), rng.standard_normal(learn._lib.pgp_net_size(layers, width))
        for kind in range(3):
            def f(p):
                value, grad = ctypes.c_double(), np.empty(len(p))
                pp._call("pgp_net_loss", layers, width, p, ctypes.c_int(kind), len(x), x, offset, y, ctypes.byref(value), grad)
                return value.value, grad
            np.testing.assert_allclose(f(p)[1], gradient(f, p), rtol=1e-5, atol=1e-7)

    def test_learns_an_interaction(self):
        rng = np.random.default_rng(10)
        x, risk = rng.uniform(-2, 2, (20000, 2)), rng.integers(5, 50, 20000)
        rate = lambda x: -2 + x[:, 0] * x[:, 1]
        y = rng.poisson(risk * np.exp(rate(x)))
        n = learn.Net(members=3).fit(x[:16000], y[:16000], np.log(risk[:16000]), (x[16000:], y[16000:], np.log(risk[16000:])))
        test = rng.uniform(-1.8, 1.8, (2000, 2))
        mean, spread = n.predict(test)
        self.assertLess(np.sqrt(np.mean((mean - rate(test)) ** 2)), 0.08)
        self.assertLess(spread.mean(), 0.1)
        self.assertGreater(n.predict([[9.0, -9.0]])[1][0], 3 * spread.mean())  # it has never seen this
        again = learn.Net(epochs=3, members=1).fit(x, y, np.log(risk)), learn.Net(epochs=3, members=1).fit(x, y, np.log(risk))
        np.testing.assert_array_equal(again[0].weights[0], again[1].weights[0])


class Equations(unittest.TestCase):
    def test_geometric_brownian_motion_and_jumps(self):
        n = 100_000
        y = learn.sde(lambda t, y: 0.1 * y, lambda t, y: 0.4 * y, np.ones(n), 4, 0.25, slope=lambda t, y: 0.4, inner=16)
        self.assertAlmostEqual(y[-1].mean(), math.exp(0.1), delta=5 * y[-1].std() / n ** 0.5)
        self.assertAlmostEqual(np.log(y[-1]).std(), 0.4, delta=0.005)
        jumpy = learn.sde(lambda t, y: 0 * y, lambda t, y: 0 * y, np.zeros(n), 1, 1.0, inner=200, jumps=2.0, jump_mean=-1, jump_sd=0.5)
        self.assertAlmostEqual(jumpy[-1].mean(), -2, delta=0.04)   # 2 jumps of mean -1
        self.assertAlmostEqual(jumpy[-1].var(), 2 * 1.25, delta=0.06)
        with self.assertRaises(KeyError):
            learn.sde(lambda t, y: {}["x"], lambda t, y: y, np.ones(2), 1, 1.0)

    def test_matches_exact_ou(self):
        y = learn.sde(lambda t, y: -(y - 3) / 2, lambda t, y: np.full(len(y), 1.0), np.zeros(50_000), 1, 2.0, inner=400)
        self.assertAlmostEqual(y[-1].mean(), 3 * (1 - math.exp(-1)), delta=0.02)
        self.assertAlmostEqual(y[-1].var(), 1 - math.exp(-2), delta=0.02)


if __name__ == "__main__":
    unittest.main()
