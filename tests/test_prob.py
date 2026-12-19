"""pg-prob against SciPy, closed forms, and data simulated from known parameters."""
import io
import math
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import common  # noqa: F401  (import paths)
import numpy as np
import pgprob as pp
from pgprob import Dist, __main__ as cli, series

try:
    import scipy.special
    import scipy.stats as st
except ModuleNotFoundError:
    st = None

CASES = [Dist("normal", 2, 3), Dist("lognormal", 1, 2, 0.7), Dist("weibull", 0, 8, 2.1), Dist("weibull", 0, 1, 0.6), Dist("gamma", -1, 2, 3.5), Dist("gamma", 0, 1, 0.05),
         Dist("gumbel", 5, 2), Dist("gev", 5, 2, 0.2), Dist("gev", 5, 2, -0.3), Dist("gpd", 1, 2, 0.25), Dist("gpd", 1, 2, -0.2), Dist("student", 1, 2, 4), Dist("student", 0, 1, 1.5)]


def reference(d):
    l, s, k = d.location, d.scale, d.shape
    return {"normal": lambda: st.norm(l, s), "lognormal": lambda: st.lognorm(k, l, s), "weibull": lambda: st.weibull_min(k, l, s), "gamma": lambda: st.gamma(k, l, s),
            "gumbel": lambda: st.gumbel_r(l, s), "gev": lambda: st.genextreme(-k, l, s), "gpd": lambda: st.genpareto(k, l, s), "student": lambda: st.t(k, l, s)}[d.family]()


def ou(rng, hours, reversion):
    """A stationary Gaussian series with unit variance at any times."""
    z, e = np.empty(len(hours)), rng.standard_normal(len(hours))
    z[0] = e[0]
    for i, b in enumerate(np.exp(-np.diff(hours) / reversion)):
        z[i + 1] = b * z[i] + math.sqrt(1 - b * b) * e[i + 1]
    return z


class Distributions(unittest.TestCase):
    @unittest.skipUnless(st, "SciPy is not installed")
    def test_against_scipy(self):
        p = np.array([1e-12, 1e-6, 0.01, 0.3, 0.5, 0.8, 0.999, 1 - 1e-9])
        for d in CASES:
            r = reference(d)
            with self.subTest(d):
                x = r.ppf(p)
                np.testing.assert_allclose(d.quantile(p), x, rtol=1e-7, atol=1e-12)
                x = r.ppf(np.linspace(0.001, 0.999, 57))
                np.testing.assert_allclose(d.cdf(x), r.cdf(x), rtol=1e-9)
                np.testing.assert_allclose(d.logpdf(x), r.logpdf(x), rtol=1e-8, atol=1e-8)
                high = r.isf(1e-14)
                np.testing.assert_allclose(d.above(high), r.sf(high), rtol=1e-6)  # far tail
                z = np.linspace(-6, 7, 27)
                np.testing.assert_allclose(d.cdf(d.from_normal(z[z < 0])), st.norm.cdf(z[z < 0]), rtol=1e-8, atol=1e-15)  # x = location + tiny loses digits
                np.testing.assert_allclose(d.above(d.from_normal(z[z >= 0])), st.norm.sf(z[z >= 0]), rtol=1e-8)

    @unittest.skipUnless(st, "SciPy is not installed")
    def test_fit_beats_or_equals_scipy(self):
        rng = np.random.default_rng(1)
        for d in CASES:
            if d == Dist("gamma", 0, 1, 0.05):
                continue  # most values underflow to 0
            with self.subTest(d):
                x = d.quantile(rng.random(3000))
                f = pp.fit(x, d.family, d.location)
                fixed = {"floc": d.location} if d.family in pp.LOWER_END else {}
                other = {"normal": st.norm, "lognormal": st.lognorm, "weibull": st.weibull_min, "gamma": st.gamma, "gumbel": st.gumbel_r, "gev": st.genextreme, "gpd": st.genpareto, "student": st.t}[d.family]
                start = () if d.family in ("normal", "gumbel") else (-d.shape if d.family == "gev" else d.shape,)
                best = other.logpdf(x, *other.fit(x, *start, **fixed)).sum()
                self.assertGreater(f.loglik, best - 1e-3)
                for k in ("location", "scale", "shape"):
                    self.assertLessEqual(abs(getattr(f.dist, k) - getattr(d, k)), 4.5 * getattr(f.error, k) + 1e-12, k)
                self.assertAlmostEqual(f.ks, st.kstest(x, reference(f.dist).cdf).statistic, 9)

    def test_errors_match_the_spread_of_repeated_fits(self):
        rng = np.random.default_rng(2)
        fits = [pp.fit(Dist("weibull", 0, 8, 2).quantile(rng.random(400)), "weibull") for _ in range(300)]
        for k in ("scale", "shape"):
            spread, said = np.std([getattr(f.dist, k) for f in fits]), np.mean([getattr(f.error, k) for f in fits])
            self.assertLess(abs(said / spread - 1), 0.15)

    def test_comparison_finds_the_family(self):
        rng = np.random.default_rng(3)
        for d in (Dist("weibull", 0, 8, 2.2), Dist("lognormal", 0, 5, 0.6), Dist("student", 50, 3, 3)):
            self.assertEqual(pp.compare(d.quantile(rng.random(5000)))[0].dist.family, d.family)
        self.assertNotIn("weibull", [f.dist.family for f in pp.compare(rng.standard_normal(500))])

    def test_tail_beyond_the_data(self):
        rng = np.random.default_rng(4)
        truth = Dist("student", 0, 1, 4)
        tail = pp.fit_tail(truth.quantile(rng.random(50000)))
        x = float(truth.quantile(1 - 1e-5))
        self.assertLess(abs(math.log(tail.above(x) / 1e-5)), 0.7)
        self.assertAlmostEqual(float(tail.above(tail.level(1e-4))), 1e-4, 10)

    def test_bad_input(self):
        for x in ([1, 2], [1.0] * 50, [1, 2, 3, math.nan, 5, 6]):
            with self.assertRaises(pp.FitError):
                pp.fit(x, "normal")
        with self.assertRaises(ValueError):
            Dist("weibull", 0, -1, 2).cdf(1)
        self.assertTrue(math.isfinite(pp.fit(np.r_[np.zeros(20), np.arange(1, 200)], "weibull").loglik))  # calms in wind data


class Drivers(unittest.TestCase):
    def test_recovers_parameters_with_gaps(self):
        rng = np.random.default_rng(5)
        errors = []
        for trial in range(12):
            hours = np.arange(0, 24 * 300, 1.0)
            hours = hours[rng.random(len(hours)) > 0.2]
            x = 20 + 6 * np.cos((hours - 16) * math.pi / 12) + 4 * ou(rng, hours, 30)
            x[100:130] = math.nan
            d = pp.fit_driver(hours, x, check=False)
            errors.append([(getattr(d, k) - v) / d.error[k] for k, v in (("mean", 20), ("swing", 6), ("peak", 16), ("sigma", 4), ("reversion", 30))])
        e = np.array(errors)
        self.assertLess(np.abs(e).max(), 4.5)
        self.assertTrue(np.all(np.sqrt((e ** 2).mean(0)) < 1.7), e.std(0))  # the stated errors are honest
        self.assertTrue(np.all(np.sqrt((e ** 2).mean(0)) > 0.45), e.std(0))

    def test_likelihood_against_dense_gaussian(self):
        rng = np.random.default_rng(6)
        hours = np.sort(rng.uniform(0, 200, 60))
        x = 3 + 2 * ou(rng, hours, 12)
        s, _, loglik = pp._series(hours, x, False)
        cov = s.sigma ** 2 * np.exp(-np.abs(hours[:, None] - hours) / s.reversion)
        r = x - s.mean
        dense = -0.5 * (r @ np.linalg.solve(cov, r) + np.linalg.slogdet(cov)[1] + len(x) * math.log(2 * math.pi))
        self.assertAlmostEqual(loglik, dense, 6)

    def test_distribution_of_wind(self):
        rng = np.random.default_rng(7)
        hours = np.arange(24 * 730.0)
        wind = Dist("weibull", 0, 8, 2.0).from_normal(ou(rng, hours, 9))
        d = pp.fit_driver(hours, wind, "auto")
        self.assertEqual(d.dist.family, "weibull")
        self.assertLess(abs(d.dist.scale - 8), 0.4)
        self.assertLess(abs(d.reversion - 9), 1)
        self.assertEqual(d.swing, 0)
        self.assertLess(abs(d.coverage - 0.9), 0.03)
        again = d.value(hours, ou(rng, hours, d.reversion))
        np.testing.assert_allclose(np.quantile(again, [0.1, 0.5, 0.9]), np.quantile(wind, [0.1, 0.5, 0.9]), rtol=0.08)
        e = pp.fit_driver(hours, wind, "empirical")
        self.assertAlmostEqual(e.value(0, 0.0), np.median(wind), 6)
        self.assertEqual(pp.fit_driver(hours, wind, "lognormal", check=False).dist.family, "lognormal")  # assumed, though not the best
        with self.assertRaises(pp.FitError):
            pp.fit_driver(hours, wind - 5, "gamma")

    def test_independent_values(self):
        d = pp.fit_driver(np.arange(3000.0), np.random.default_rng(8).standard_normal(3000))
        self.assertLess(d.reversion, 0.6)


class Degradation(unittest.TestCase):
    def test_wear_with_noise_covariates_and_maintenance(self):
        rng = np.random.default_rng(9)
        e = []
        for trial in range(15):
            t, y, unit, reset, load = [], [], [], [], []
            for u in range(6):
                level, day = rng.uniform(0, 5), 0.0
                for i in range(80):
                    dt = rng.uniform(0.5, 6)
                    day += dt
                    level += 0.05 * dt + 0.1 * math.sqrt(dt) * rng.standard_normal()
                    service = i == 40
                    level = rng.uniform(0, 1) if service else level
                    z = rng.uniform(-1, 1)
                    t.append(day), unit.append(u), reset.append(service), load.append(z), y.append(level + 0.7 * z + 0.3 * rng.standard_normal())
            w = pp.fit_wear(t, y, unit, reset, [load])
            e.append([(w.drift - 0.05) / w.drift_error, (w.effects[0] - 0.7) / w.effect_errors[0]])
            self.assertEqual(w.process, "wiener")
            self.assertLess(abs(w.noise - 0.3), 0.06)
            self.assertLess(abs(w.sigma - 0.1), 0.06)
        self.assertLess(np.abs(e).max(), 4)
        self.assertLess(np.sqrt(np.mean(np.square(e))), 1.5)

    def test_likelihood_against_dense_gaussian(self):
        rng = np.random.default_rng(10)
        t = np.cumsum(rng.uniform(0.5, 2, 40))
        y = np.cumsum(rng.standard_normal(40)) + rng.standard_normal(40)
        raw, effect, error = pp._Wear(), np.zeros(1), np.empty(1)
        pp._call("pgp_fit_wear", 40, t, y, np.zeros(40, "i4"), 0, np.zeros(1), 0.8, pp.ctypes.byref(raw), effect, error)
        dt, d = np.diff(t), np.diff(y)
        c = np.diag(dt + 1.6) - 0.8 * (np.eye(39, k=1) + np.eye(39, k=-1))
        inv = np.linalg.inv(c)
        drift = dt @ inv @ d / (dt @ inv @ dt)
        r = d - drift * dt
        s2 = r @ inv @ r / 39
        self.assertAlmostEqual(raw.drift, drift, 12)
        self.assertAlmostEqual(raw.sigma, math.sqrt(s2 * 39 / 38), 10)
        self.assertAlmostEqual(raw.loglik, -0.5 * (39 * math.log(2 * math.pi * s2) + np.linalg.slogdet(c)[1] + 39), 8)

    def test_readings_in_any_order(self):
        rng = np.random.default_rng(17)
        unit, t = np.repeat(["b", "a", "c"], 30), np.tile(np.arange(30.0), 3)
        y = 0.1 * t + 0.1 * rng.standard_normal(90)
        reset = t == 12
        want = pp.fit_fleet(t, y, unit, reset)
        mix = np.argsort(t, kind="stable")  # by date, as a logger writes it
        got = pp.fit_fleet(t[mix], y[mix], unit[mix], reset[mix])
        self.assertEqual((want[0].drift, want[1], want[2]), (got[0].drift, got[1], got[2]))
        with self.assertRaisesRegex(pp.FitError, "several units"):
            pp.fit_wear(t, y)
        y[t == 12] = math.nan  # the reset was not measured, but still ends the segment
        self.assertEqual(pp.fit_wear(t, y, unit, reset).differences, 3 * 27)

    def test_gamma_process(self):
        rng = np.random.default_rng(11)
        days = rng.uniform(0.5, 3, 2000)
        rise = rng.gamma(0.2 ** 2 / 0.3 ** 2 * days, 0.3 ** 2 / 0.2)
        keep = rise > 1e-200
        w = pp.fit_wear(np.cumsum(days[keep]), np.cumsum(rise[keep]), process="gamma")
        self.assertLess(abs(w.drift - 0.2), 4 * w.drift_error)
        self.assertLess(abs(w.sigma - 0.3), 0.03)
        with self.assertRaises(pp.FitError):
            pp.fit_wear([1, 2, 3, 4, 5], [1, 2, 1.5, 3, 4], process="gamma")

    def test_first_passage_against_simulation(self):
        rng = np.random.default_rng(12)
        n, dt, steps = 40000, 0.02, 1500
        drift = rng.normal(0.1, 0.03, n)
        x, top = np.zeros(n), np.zeros(n)
        for _ in range(steps):
            step = drift * dt + 0.3 * math.sqrt(dt) * rng.standard_normal(n)
            # Highest point of the path between two steps, so that the simulation is exact in continuous time.
            peak = x + (step + np.sqrt(step ** 2 - 2 * 0.09 * dt * np.log(rng.random(n)))) / 2
            x += step
            top = np.maximum(top, peak)
        p = pp.first_passage(2, 0.1, 0.3, [steps * dt], 0.03)[0]
        self.assertLess(abs((top >= 2).mean() - p), 4 * math.sqrt(p * (1 - p) / n))
        g = pp.first_passage(2, 0.1, 0.3, [10], process="gamma")[0]
        total = rng.gamma(0.1 ** 2 / 0.3 ** 2 * 10, 0.3 ** 2 / 0.1, 400000)
        self.assertLess(abs((total >= 2).mean() - g), 5 * math.sqrt(g * (1 - g) / 400000))

    @unittest.skipUnless(st, "SciPy is not installed")
    def test_first_passage_is_inverse_gaussian(self):
        t = np.array([1, 10, 40, 100, 1000])
        for level, drift, sigma in ((5, 0.1, 0.2), (5, 1, 0.01), (300, 2, 1)):
            mean, shape = level / drift, (level / sigma) ** 2
            np.testing.assert_allclose(pp.first_passage(level, drift, sigma, t), st.invgauss.cdf(t, mean / shape, scale=shape), rtol=1e-6, atol=1e-13)
        self.assertEqual(pp.first_passage(0, 1, 1, [0])[0], 1)
        self.assertAlmostEqual(pp.first_passage(1, -0.1, 0.5, [1e9])[0], math.exp(-2 * 0.1 / 0.25), 9)  # it may never happen

    def test_life_and_fleet(self):
        w = pp.Wear("wiener", 0.1, 0.2, 0, 0.0, 0, 10)
        self.assertAlmostEqual(w.reach(5, [w.life(5, 0.5)])[0], 0.5, 9)
        self.assertEqual(pp.Wear("wiener", -0.1, 0.1, 0, 0.0, 0, 10).life(5, 0.5), math.inf)
        rng = np.random.default_rng(13)
        truth = rng.normal(0.1, 0.03, 40)
        t, y, unit = [], [], []
        for u, v in enumerate(truth):
            count = 4 if u % 2 else 60
            days = np.cumsum(np.full(count, 5.0))
            t.extend(days), unit.extend([u] * count), y.extend(v * days + np.cumsum(0.15 * math.sqrt(5) * rng.standard_normal(count)))
        pooled, spread, each = pp.fit_fleet(t, y, unit)
        self.assertLess(abs(spread - 0.03), 0.015)
        shrunk = np.array([each[u][0] for u in range(40)])
        alone = np.array([(np.array(y)[np.array(unit) == u][-1] - np.array(y)[np.array(unit) == u][0]) / (5 * (np.sum(np.array(unit) == u) - 1)) for u in range(40)])
        self.assertLess(np.mean((shrunk - truth) ** 2), 0.6 * np.mean((alone - truth) ** 2))
        z = [(each[u][0] - truth[u]) / each[u][1] for u in range(40)]
        self.assertLess(abs(np.std(z) - 1), 0.4)

    def test_failures(self):
        rng = np.random.default_rng(14)
        shape, scale, end = 2.2, 1e-3, np.array([30.0, 45.0, 60.0] * 10)
        ages = np.concatenate([(e ** shape * rng.random(rng.poisson(scale * e ** shape))) ** (1 / shape) for e in end])
        f = pp.fit_failures(ages, end)
        self.assertLess(abs(f.shape - shape), 4 * shape / math.sqrt(len(ages)))
        self.assertAlmostEqual(f.expected(0, 60), f.scale * 60 ** f.shape)
        self.assertLess(f.aging, 0.01)
        steady = pp.fit_failures(rng.uniform(0, 50, 60), 50)
        self.assertGreater(steady.aging, 0.01)
        self.assertAlmostEqual(float(pp.aging_factor(110)), 1, 12)
        self.assertAlmostEqual(float(pp.aging_factor(120)), 2.71, 2)  # table in IEEE C57.91


class Success(unittest.TestCase):
    def test_form_is_exact_for_a_plane(self):
        a = np.array([3.0, -4.0])
        f = pp.form(lambda u: 10 + u @ a, 2)
        self.assertAlmostEqual(f.beta, 2, 6)
        np.testing.assert_allclose(f.share, [0.36, 0.64], atol=1e-6)
        self.assertAlmostEqual(f.probability, 0.02275013, 7)
        self.assertGreater(pp.form(lambda u: -10 + u @ a, 2).probability, 0.97)
        with self.assertRaises(pp.FitError):
            pp.form(lambda u: np.ones(len(u)), 2)

    def test_form_and_subset_with_distributions(self):
        load, capacity = Dist("gumbel", 80, 6), Dist("lognormal", 0, 140, 0.08)
        g = lambda u: capacity.from_normal(u[:, 1]) - load.from_normal(u[:, 0])
        x = np.linspace(0, 400, 400001)
        exact = np.sum(np.exp(load.logpdf(x)) * capacity.cdf(x)) * (x[1] - x[0])
        self.assertLess(abs(pp.form(g, 2).probability / exact - 1), 0.1)
        runs = [pp.subset(g, 2, seed=s) for s in range(12)]
        p = np.array([r[0] for r in runs])
        self.assertLess(abs(p.mean() / exact - 1), 0.25)
        self.assertLess(p.std() / p.mean(), 2 * runs[0][1])
        self.assertEqual(pp.subset(lambda u: np.ones(len(u)), 2, samples=100, rounds=3)[0], 0)

    def test_two_failure_regions(self):
        """FORM sees only the nearer half; subset simulation sees both."""
        g = lambda u: 3 - np.abs(u[:, 0])
        exact = 2 * 0.00134989803
        self.assertLess(pp.form(g, 1, start=[0.5]).probability / exact, 0.51)
        self.assertLess(abs(np.mean([pp.subset(g, 1, seed=s)[0] for s in range(10)]) / exact - 1), 0.2)

    def test_variance_shares(self):
        first, total = pp.variance_shares(lambda u: 2 * u[:, 0] + u[:, 1] + u[:, 1] * u[:, 2], 3, 1 << 16)
        np.testing.assert_allclose(first, [4 / 6, 1 / 6, 0], atol=0.03)
        np.testing.assert_allclose(total, [4 / 6, 2 / 6, 1 / 6], atol=0.03)

    def test_counts_and_intervals(self):
        p = pp.count([0.1, 0.2, 0.5])
        np.testing.assert_allclose(p, [0.36, 0.49, 0.14, 0.01])
        self.assertAlmostEqual(pp.at_least([0.9, 0.8, 0.5], 2), 0.85)
        self.assertEqual(pp.at_least([0.9], 0), 1)
        if st:
            np.testing.assert_allclose(pp.count([0.3] * 40), st.binom.pmf(np.arange(41), 40, 0.3), rtol=1e-10)
            r = st.binomtest(3, 50).proportion_ci(0.95, "exact")
            np.testing.assert_allclose(pp.binomial_interval(3, 50), (r.low, r.high), rtol=1e-9)
        self.assertAlmostEqual(pp.binomial_interval(0, 100)[1], 1 - 0.025 ** 0.01, 9)
        self.assertEqual(pp.binomial_interval(5, 5)[1], 1)

    def test_conformal_covers(self):
        rng = np.random.default_rng(15)
        hits = [abs(rng.standard_t(3)) <= pp.conformal(rng.standard_t(3, 99), 0.9) for _ in range(4000)]
        self.assertLess(abs(np.mean(hits) - 0.9), 0.02)
        self.assertEqual(pp.conformal([1, 2, 3], 0.9), math.inf)


class Files(unittest.TestCase):
    def test_read(self):
        table = series.read("\ufeffwhen,wind,unit\n2021-03-01 06:00,5.5,a\n2021-03-01 07:30,,b\n2021-03-02 06:00,\"1,200\",b\n")
        columns = table.columns
        self.assertEqual((table.time, table.numbers(), table.labels()), ("when", ["wind"], ["unit"]))
        np.testing.assert_allclose(columns["when"], [6, 7.5, 30])  # the hour of the day stays right
        np.testing.assert_array_equal(columns["wind"], [5.5, math.nan, 1200])
        np.testing.assert_array_equal(series.read("day;loss\n1;2\n2;3\n").hours(), [24, 48])
        np.testing.assert_array_equal(series.read("hour_ending,loss\n1,2\n2,3\n").hours(), [1, 2])
        self.assertEqual(series.read("t,x\n01/31/2022 05:00,1\n02/01/2022 05:00,2\n").columns["t"].tolist(), [5, 29])
        for bad in ("", "1,2\n3,4\n", "a,b\n", "a,a\n1,2\n"):
            with self.assertRaises(ValueError):
                series.read(bad)

    def test_command_line(self):
        rng = np.random.default_rng(16)
        hours = np.arange(2000.0)
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp, "a.csv")
            f.write_text("hour,mw\n" + "\n".join(f"{h},{50 + 5 * z}" for h, z in zip(hours, ou(rng, hours, 10))))
            for arguments, word in ((["driver"], "reversion"), (["driver", "--distribution", "auto"], "AIC"), (["wear", "--time", "hour", "--limit", "10"], "days until"), (["failures", "--column", "mw", "--observed", "100"], "shape")):
                out = io.StringIO()
                with redirect_stdout(out):
                    self.assertEqual(cli.main([arguments[0], str(f), *arguments[1:]]), 0)
                self.assertIn(word, out.getvalue())
            with redirect_stderr(io.StringIO()) as err:
                self.assertEqual(cli.main(["driver", str(f), "--column", "nothing"]), 1)
            self.assertIn("mw", err.getvalue())


if __name__ == "__main__":
    unittest.main()
