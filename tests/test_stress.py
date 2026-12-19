"""Regimes, GARCH, yearly cycles and uncertain parameters in the engine, and the product P(X, Y) = P(X | Y) P(Y), against exact numbers."""
import math
import unittest

import common  # noqa: F401  (import paths)
import numpy as np
import pgprob
from pgweb import engine, study_pb2 as pb
from test_engine import phi, study


def exponential(q):
    w, v = np.linalg.eig(q)
    return (v @ np.diag(np.exp(w)) @ np.linalg.inv(v)).real


def weather(s, regimes, reversion=0.0, start=0):
    """regimes: (days, next, level, sigma) each."""
    s.start_regime = start
    s.buses.add(id=1)
    d = s.drivers.add(id=1, name="Temperature")
    for i, (days, following, level, sigma) in enumerate(regimes):
        s.regimes.add(name=f"R{i + 1}", days=days, next=following)
        d.regimes.add(level=level, sigma=sigma, reversion_hours=reversion)
    return d


class Stress(unittest.TestCase):
    def near(self, estimate, exact, sigmas=4.5):
        self.assertGreater(estimate.standard_error, 0)
        self.assertLess(estimate.standard_error, 0.1 * exact)
        self.assertLess(abs(estimate.probability - exact), sigmas * estimate.standard_error)

    THREE = [(2, [0, 3, 1], -10, 4), (5, [1, 0, 1], 0, 2), (3, [0, 1, 0], 6, 1)]
    RATES = np.array([[-1 / 2, 3 / 8, 1 / 8], [1 / 10, -1 / 5, 1 / 10], [0, 1 / 3, -1 / 3]])  # per day

    def shares(self):
        a = np.vstack([self.RATES.T, np.ones(3)])
        return np.linalg.lstsq(a, [0, 0, 0, 1], rcond=None)[0]

    def test_regime_chain(self):
        for hours, steps in ((24, 4), (1, 4), (168, 2)):
            with self.subTest(hours=hours):
                s = study(steps=steps, hours=hours)
                weather(s, self.THREE, start=1)
                s.targets.add(quantity=pb.REGIME, comparison=pb.BETWEEN, threshold=2, upper=2, when=pb.LAST_STEP)
                self.near(engine.run(s).joint, exponential(self.RATES * hours / 24 * (steps - 1))[0, 1])
                s.start_regime = 0  # then every step has the long-run shares
                self.near(engine.run(s).joint, self.shares()[1])

    def test_deviation_follows_the_regime(self):
        s = study(steps=3, hours=24)
        weather(s, self.THREE)  # no memory: a mixture of three normal distributions
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, comparison=pb.AT_MOST, threshold=-8, when=pb.LAST_STEP)
        self.near(engine.run(s).joint, sum(p * phi((-8 - level) / sigma) for p, (_, _, level, sigma) in zip(self.shares(), self.THREE)))
        # Given the regime, only its own distribution counts.
        s.givens.add(quantity=pb.REGIME, threshold=1, comparison=pb.AT_MOST, when=pb.LAST_STEP)
        r = engine.run(s)
        self.near(r.joint, phi(0.5))
        self.near(r.given, self.shares()[0])
        self.near(r.both, self.shares()[0] * phi(0.5))

    def test_memory_in_a_regime(self):
        s = study(steps=2, hours=24)
        weather(s, [(1e6, [], 3, 2)], reversion=24)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=3, when=pb.EVERY_STEP)
        self.near(engine.run(s).joint, 0.25 + math.asin(math.exp(-1)) / (2 * math.pi))

    def test_regimes_that_change_daily(self):
        """A cycle that no chain in continuous time can follow, and a deviation that lags behind it."""
        move, level, sigma, b = np.array([[0.5, 0.05, 0.45], [0.3, 0.5, 0.2], [0.1, 0.65, 0.25]]), np.array([-6, 4, 5]), np.array([3, 2.5, 2]), np.exp(-1 / np.array([2.5, 2, 8]))
        s = study(steps=3, hours=48)
        d = weather(s, [(0, row, x, y) for row, x, y in zip(move, level, sigma)], start=1)
        for r, v in zip(d.regimes, b):
            r.reversion_hours = -24 / math.log(v)
        s.regime_hours = 24
        s.targets.add(quantity=pb.REGIME, threshold=3, when=pb.LAST_STEP)
        self.near(engine.run(s).joint, np.linalg.matrix_power(move, 4)[0, 2])
        # From the first step on, mean and spread are those of a long simulation.
        s.start_regime, s.run.hours_per_step = 0, 24
        r, rng, n = engine.run(s), np.random.default_rng(1), 200_000
        at, x = np.zeros(n, int), np.zeros(n)
        for _ in range(80):
            at = (rng.random(n)[:, None] > move.cumsum(1)[at]).sum(1)
            x = level[at] + b[at] * (x - level[at]) + sigma[at] * np.sqrt(1 - b[at] ** 2) * rng.standard_normal(n)
        np.testing.assert_allclose(r.drivers[0].mean, x.mean(), atol=0.06)
        np.testing.assert_allclose(r.drivers[0].sd, x.std(), rtol=0.01)
        s.run.hours_per_step = 36
        with self.assertRaisesRegex(engine.EngineError, "multiple"):
            engine.run(s)

    def test_garch(self):
        s = study(400_000, steps=2)
        s.buses.add(id=1)
        d = s.drivers.add(id=1, sigma=2)
        d.garch.alpha, d.garch.beta, d.garch.gamma, d.garch.hours = 0.1, 0.5, 0.4, 1
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=6, when=pb.LAST_STEP)
        # x2 is normal given z1, with the variance 4 (0.2 + (0.1 + 0.4 [z1 < 0]) z1^2 + 0.5).
        z = np.linspace(-9, 9, 200_001)
        sd = 2 * np.sqrt(0.7 + (0.1 + 0.4 * (z < 0)) * z * z)
        exact = np.sum(np.exp(-z * z / 2) * pgprob.Dist("normal").cdf(-6 / sd)) * (z[1] - z[0]) / math.sqrt(2 * math.pi)
        self.near(engine.run(s).joint, exact)
        self.assertGreater(exact, 1.5 * phi(-3))  # a heavier tail than without it
        s.run.steps = 50
        self.assertAlmostEqual(engine.run(s).drivers[0].sd[-1], 2, delta=0.05)

    def test_yearly_cycle(self):
        s = study(steps=3, hours=24)
        s.run.start_hour = 24 * 14
        s.buses.add(id=1)
        s.drivers.add(id=1, mean=8, sigma=4, yearly_swing=12, yearly_peak_day=200, spread_swing=0.3, spread_peak_day=15)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=-20, comparison=pb.AT_MOST)
        r, day = engine.run(s), np.arange(14, 17)
        np.testing.assert_allclose(r.drivers[0].mean, 8 + 12 * np.cos(2 * np.pi * (day - 200) / 365.25), atol=0.06)
        np.testing.assert_allclose(r.drivers[0].sd, 4 * (1 + 0.3 * np.cos(2 * np.pi * (day - 15) / 365.25)), rtol=0.01)

    def test_uncertain_numbers(self):
        """Every use of an uncertain number against the exact average and quantiles over its draws."""
        draws = np.random.default_rng(1).normal(0, 0.5, 400)
        rate = 8760 * 0.02

        def chance(which, d):
            if which == "rate":
                return 1 - np.exp(-0.02 * np.exp(d))
            if which == "effect":
                return 1 - np.exp(-0.02 * np.exp((0.1 + d) * 2))
            return phi(-1 + d)
        for which in ("rate", "effect", "mean"):
            with self.subTest(which):
                s = study(400_000)
                s.buses.add(id=1)
                s.uncertain.add(id=7, name="x", draws=draws)
                d = s.drivers.add(id=1, mean=0 if which == "mean" else 12, sigma=which == "mean")
                if which == "mean":
                    d.uncertain = 7
                    s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=1)
                else:
                    r = s.generators.add(id=1, bus=1, capacity_mw=1).reliability
                    r.failures_per_year = rate
                    if which == "rate":
                        r.uncertain = 7
                    else:
                        r.effects.add(driver=1, coefficient=0.1, reference=10, side=pb.ABOVE, uncertain=7)
                    s.targets.add(quantity=pb.GENERATORS_OUT, threshold=1)
                p = np.array([chance(which, v) for v in draws])
                got = engine.run(s)
                self.assertLess(abs(got.joint.probability - p.mean()), 4.5 * got.joint_range.sampling_error)
                low, high = np.quantile(p, [0.05, 0.95])
                self.assertAlmostEqual(got.joint_range.low, low, delta=0.1 * p.std())
                self.assertAlmostEqual(got.joint_range.high, high, delta=0.1 * p.std())
                self.assertAlmostEqual(got.joint_range.parameter_sd / p.std(ddof=1), 1, delta=0.06)
                self.assertAlmostEqual(got.joint_range.sampling_error, math.sqrt(np.mean(p * (1 - p)) / 400_000), delta=2e-5)
                self.assertGreater(got.joint.standard_error, got.joint_range.sampling_error)

    def test_range_does_not_show_noise(self):
        s = study(20_000)
        s.buses.add(id=1)
        s.uncertain.add(id=1, draws=[0.0] * 500)
        s.drivers.add(id=1, sigma=1, uncertain=1)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=0.5)
        r = engine.run(s).joint_range
        # With 40 scenarios per draw each share is off by 0.073, so untreated the range would be 0.24 wide. The variance 0.073^2 is
        # itself known to a factor of 1 +- sqrt(2 / 500), which can leave three standard errors of it: a width of 0.11.
        self.assertLess(r.high - r.low, 0.11)

    def test_product(self):
        """P(X, Y) = P(X | Y) P(Y), and success summed over bins of stress, with all of them weighted samples."""
        s = study(60_000)
        s.buses.add(id=1)
        s.drivers.add(id=1, mean=-5, sigma=6, shift=-1)
        g = s.generators.add(id=1, bus=1, capacity_mw=1).reliability
        g.failures_per_year = 2000
        g.effects.add(driver=1, coefficient=0.2, reference=0, side=pb.BELOW)
        s.targets.add(quantity=pb.GENERATORS_OUT, comparison=pb.AT_MOST, threshold=0)
        s.givens.add(quantity=pb.DRIVER_VALUE, element=1, comparison=pb.AT_MOST, threshold=-10)
        r = engine.run(s)
        x = np.linspace(-65, 55, 400_001)
        density = np.exp(-((x + 5) / 6) ** 2 / 2) / (6 * math.sqrt(2 * math.pi)) * (x[1] - x[0])
        works = np.exp(-2000 / 8760 * np.exp(0.2 * np.maximum(0, -x)))
        cold = x <= -10
        self.near(r.both, (density * works)[cold].sum())
        self.near(r.given, phi(-5 / 6))
        self.near(r.joint, (density * works)[cold].sum() / phi(-5 / 6))
        self.assertAlmostEqual(r.both.probability, r.joint.probability * r.given.probability, delta=1.5 * r.both.standard_error)
        f, = r.factors
        self.assertAlmostEqual(sum(f.stress), 1, delta=1e-12)
        self.assertAlmostEqual(np.dot(f.stress, f.success), (density * works).sum(), delta=0.012)  # over all weather
        self.assertEqual(len(f.edge), len(f.stress) + 1)
        middle = np.array(f.edge)
        for i in range(2, 9):
            at = (x >= middle[i]) & (x < middle[i + 1])
            self.assertAlmostEqual(f.success[i], (density * works)[at].sum() / density[at].sum(), delta=0.06)

    def test_threads_and_instruction_sets_do_not_change_results(self):
        s = study(5000, steps=6, hours=24)
        weather(s, self.THREE, reversion=30).uncertain = 1
        s.uncertain.add(id=1, draws=np.linspace(-1, 1, 50))
        g = s.drivers.add(id=2, sigma=1, reversion_hours=40)
        g.garch.alpha, g.garch.beta, g.garch.hours = 0.1, 0.8, 24
        s.correlations.add(a=1, b=2, rho=0.5)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=0)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=2, threshold=1)

        def answer(threads):
            r = engine.run(s, threads=threads)
            r.elapsed_seconds, r.threads = 0, 0
            return r.SerializeToString(deterministic=True)
        self.assertEqual(answer(1), answer(7))

    def test_bad_input_is_refused(self):
        def refuse(message, change):
            s = study(5000, hours=24)
            d = weather(s, self.THREE)
            s.targets.add(quantity=pb.DRIVER_VALUE, element=1)
            change(s, d)
            with self.assertRaisesRegex(engine.EngineError, message):
                engine.run(s)
        refuse("one entry for each regime", lambda s, d: d.regimes.pop())
        refuse("only one of", lambda s, d: setattr(d.garch, "alpha", 0.1))
        refuse("cannot have regimes", lambda s, d: d.observed.append(1))
        refuse("does not exist", lambda s, d: setattr(s, "start_regime", 4))
        refuse("chance for each regime", lambda s, d: s.regimes[0].next.pop())
        refuse("no regime can follow", lambda s, d: s.regimes[2].next.__setitem__(1, 0))
        refuse("refers to id 5", lambda s, d: setattr(d, "uncertain", 5))
        refuse("same number", lambda s, d: (s.uncertain.add(id=1, draws=[0, 1]), s.uncertain.add(id=2, draws=[0])))
        refuse("20 scenarios", lambda s, d: s.uncertain.add(id=1, draws=[0.0] * 300))

        def clustered(hours, beta):
            def change(s, d):
                d.ClearField("regimes")
                d.garch.alpha, d.garch.beta, d.garch.hours = 0.1, beta, hours
            return change
        refuse("steps of 1 h", clustered(1, 0.8))
        refuse("below 1", clustered(24, 0.95))
        s = study()
        s.buses.add(id=1)
        s.targets.add(quantity=pb.REGIME, threshold=1)
        with self.assertRaisesRegex(engine.EngineError, "no regimes"):
            engine.run(s)


class Kentucky(unittest.TestCase):
    """The study that pgdb/joint.py writes from real data."""

    def test_product_and_ranges(self):
        s = pb.Study.FromString((common.ROOT / "apps/web/examples/kentucky.pgstudy").read_bytes())
        r = engine.run(s)
        self.assertGreater(r.given.events, 1000)
        self.assertAlmostEqual(r.both.probability, r.joint.probability * r.given.probability, delta=1e-9)
        for estimate, span in ((r.joint, r.joint_range), (r.given, r.given_range), (r.both, r.both_range)):
            self.assertTrue(0 < span.low < estimate.probability < span.high < 1)
        self.assertEqual({len(u.draws) for u in s.uncertain}, {200})
        f = next(f for f in r.factors if f.driver == 1)
        works = np.array(f.success)[np.array(f.stress) > 0.01]
        self.assertGreater(works[-1], works[0])  # the colder, the harder
        del s.givens[:]
        self.assertAlmostEqual(engine.run(s).joint.probability, np.dot(f.stress, f.success), delta=0.006)


if __name__ == "__main__":
    unittest.main()
