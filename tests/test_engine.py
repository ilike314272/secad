"""The engine against closed forms, exact enumeration and an independent NumPy solution."""
import importlib.util
import itertools
import math
import unittest

import common
import numpy as np
import pggrid
import pgprob
from pggrid import case
from pgweb import engine, study_pb2 as pb


def study(scenarios=200_000, steps=1, hours=1.0, seed=1):
    s = pb.Study()
    s.run.scenarios, s.run.steps, s.run.hours_per_step, s.run.seed = scenarios, steps, hours, seed
    return s


def phi(x):
    return 0.5 * math.erfc(-x / math.sqrt(2))


class Engine(unittest.TestCase):
    def near(self, estimate, exact, sigmas=4.5):
        """Within 4.5 standard errors, and with a standard error small enough to mean something."""
        self.assertGreater(estimate.standard_error, 0)
        self.assertLess(estimate.standard_error, 0.1 * exact)
        self.assertLess(abs(estimate.probability - exact), sigmas * estimate.standard_error)

    def test_driver_tail_and_daily_cycle(self):
        s = study(steps=3)
        s.buses.add(id=1)
        s.drivers.add(id=1, mean=10, daily_swing=5, peak_hour=2, sigma=2, reversion_hours=6)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=17, when=pb.LAST_STEP)
        r = engine.run(s)
        self.near(r.joint, 1 - phi((17 - 15) / 2))  # hour 2 is the peak
        np.testing.assert_allclose(r.drivers[0].mean, [10 + 5 * math.cos(2 * math.pi * (k - 2) / 24) for k in range(3)], atol=0.03)
        np.testing.assert_allclose(r.drivers[0].sd, [2, 2, 2], rtol=0.01)

    def test_importance_sampling_matches_far_tail(self):
        s = study()
        s.buses.add(id=1)
        s.drivers.add(id=1, sigma=1, shift=5)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=5)
        self.near(engine.run(s).joint, 1 - phi(5))

    def test_given_event(self):
        s = study()
        s.buses.add(id=1)
        s.drivers.add(id=1, sigma=1)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=2)
        s.givens.add(quantity=pb.DRIVER_VALUE, element=1, threshold=1)
        r = engine.run(s)
        self.near(r.joint, phi(-2) / phi(-1))
        self.near(r.given, phi(-1))
        s.drivers[0].shift = 1  # the same answer from shifted samples
        self.near(engine.run(s).joint, phi(-2) / phi(-1))

    def test_observed_path_informs_correlated_driver(self):
        s = study(steps=2)
        s.buses.add(id=1)
        s.drivers.add(id=1, sigma=2, reversion_hours=3)  # listed before the observed driver on purpose
        s.drivers.add(id=2, sigma=1, reversion_hours=3, observed=[1.0, -0.5])
        s.correlations.add(a=1, b=2, rho=0.8)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=0, when=pb.LAST_STEP)
        r = engine.run(s)
        # Equal reversion times: x1 = 2 (0.8 x2 + 0.6 independent) at every step.
        np.testing.assert_allclose(r.drivers[0].mean, [1.6, -0.8], atol=0.02)
        np.testing.assert_allclose(r.drivers[0].sd, [1.2, 1.2], rtol=0.01)
        self.near(r.joint, phi(-0.8 / 1.2))
        np.testing.assert_allclose(r.drivers[1].mean, [1, -0.5], atol=1e-12)

    def test_two_state_availability(self):
        s = study(steps=5, hours=10)
        s.buses.add(id=1)
        g = s.generators.add(id=1, bus=1, capacity_mw=1)
        g.reliability.failures_per_year, g.reliability.repair_hours = 87.6, 40
        s.targets.add(quantity=pb.GENERATOR_OUT, element=1, threshold=1, when=pb.LAST_STEP)
        lam, mu = 0.01, 1 / 40
        self.near(engine.run(s).joint, lam / (lam + mu) * (1 - math.exp(-(lam + mu) * 50)))

    def test_weather_dependent_failures_by_enumeration(self):
        """Joint failure of units that share one driver, integrated exactly over the driver."""
        s = study(400_000)
        s.buses.add(id=1)
        s.drivers.add(id=1, name="cold", mean=-5, sigma=8)
        rates = [200, 400, 800]
        for i, rate in enumerate(rates, 1):
            g = s.generators.add(id=i, bus=1, capacity_mw=100)
            g.reliability.failures_per_year = rate
            g.reliability.effects.add(driver=1, coefficient=0.15, reference=0, side=pb.BELOW)
        s.targets.add(quantity=pb.GENERATORS_OUT, threshold=2)
        z, w = np.polynomial.hermite_e.hermegauss(200)
        y = -5 + 8 * z
        p = [1 - np.exp(-r / 8760 * np.exp(0.15 * np.maximum(0, -y))) for r in rates]
        exact = sum(np.prod([p[i] if up else 1 - p[i] for i, up in enumerate(state)], axis=0)
                    for state in itertools.product([0, 1], repeat=3) if sum(state) >= 2) @ w / w.sum()
        self.near(engine.run(s).joint, exact)

    def test_wear(self):
        s = study(steps=4, hours=24)
        s.buses.add(id=1)
        g = s.generators.add(id=1, bus=1, capacity_mw=1)
        g.reliability.initial_wear, g.reliability.wear_per_day, g.reliability.wear_sigma = 1, 0.5, 0.3
        s.targets.add(quantity=pb.GENERATOR_WEAR, element=1, threshold=3.5, when=pb.LAST_STEP)
        self.near(engine.run(s).joint, phi(-0.5 / 0.6))

    def test_driver_distributions(self):
        families = [(pb.LOGNORMAL, pgprob.Dist("lognormal", 1, 20, 0.5)), (pb.WEIBULL, pgprob.Dist("weibull", 0, 8, 2)), (pb.GAMMA, pgprob.Dist("gamma", 2, 3, 0.8)),
                    (pb.GUMBEL, pgprob.Dist("gumbel", 5, 2)), (pb.EXTREME_VALUE, pgprob.Dist("gev", 5, 2, 0.2)), (pb.PARETO, pgprob.Dist("gpd", 1, 2, -0.3)), (pb.STUDENT, pgprob.Dist("student", 1, 2, 3))]
        for family, d in families:
            with self.subTest(d.family):
                s = study(steps=3)
                s.buses.add(id=1)
                x = s.drivers.add(id=1, mean=4, daily_swing=3, peak_hour=2, reversion_hours=5)
                x.distribution.family, x.distribution.location, x.distribution.scale, x.distribution.shape = family, d.location, d.scale, d.shape
                s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=7 + float(d.quantile(0.97)), when=pb.LAST_STEP)
                r = engine.run(s)
                self.near(r.joint, 0.03)
                np.testing.assert_allclose(r.outcomes[0].quantiles[4:37:4], 7 + d.quantile(np.arange(0.1, 0.95, 0.1)), atol=0.04 * float(d.quantile(0.9) - d.quantile(0.1)))

    def test_empirical_driver_and_its_memory(self):
        """Scores that remember: P(both steps above the median) = 1/4 + asin(b) / (2 pi), whatever the distribution."""
        s = study(steps=2)
        s.buses.add(id=1)
        x = s.drivers.add(id=1, reversion_hours=2)
        x.distribution.family = pb.EMPIRICAL
        x.distribution.quantiles.extend([-1, 0, 5, 6, 100])
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=5, when=pb.EVERY_STEP)
        r = engine.run(s)
        self.near(r.joint, 0.25 + math.asin(math.exp(-0.5)) / (2 * math.pi))
        self.assertGreaterEqual(r.outcomes[0].quantiles[0], -1)
        s.drivers[0].distribution.quantiles.append(50)
        with self.assertRaisesRegex(engine.EngineError, "ascend"):
            engine.run(s)

    def test_observed_value_of_a_shaped_driver(self):
        s = study(steps=1)
        s.buses.add(id=1)
        wind = pgprob.Dist("weibull", 0, 8, 2)
        for i, observed in ((1, [12.0]), (2, [])):
            x = s.drivers.add(id=i, observed=observed)
            x.distribution.family, x.distribution.scale, x.distribution.shape = pb.WEIBULL, 8, 2
        s.correlations.add(a=1, b=2, rho=0.8)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=2, threshold=10)
        r = engine.run(s)
        self.assertEqual(r.drivers[0].mean[0], 12)
        self.near(r.joint, phi((0.8 * float(wind.score(12)) - float(wind.score(10))) / 0.6))

    def test_wear_limit_and_uncertain_rate(self):
        """Worn out when a path first passes the limit. With small steps this nears the first-passage formula."""
        s = study(100_000, steps=400, hours=0.6)
        s.buses.add(id=1)
        g = s.generators.add(id=1, bus=1, capacity_mw=1)
        q = g.reliability
        q.wear_per_day, q.wear_sigma, q.wear_per_day_error, q.wear_limit = 0.2, 0.3, 0.06, 2
        s.targets.add(quantity=pb.GENERATOR_OUT, element=1, threshold=1, when=pb.LAST_STEP)
        # A path seen only every dt passes a limit that is 0.5826 sigma sqrt(dt) higher (Broadie, Glasserman and Kou).
        seen = 2 + 0.5826 * 0.3 * math.sqrt(0.6 / 24)
        self.near(engine.run(s).joint, pgprob.first_passage(seen, 0.2, 0.3, [10], 0.06)[0])
        q.wear_process = pb.GAMMA_PROCESS
        q.wear_per_day_error = 0
        self.near(engine.run(s).joint, pgprob.first_passage(2, 0.2, 0.3, [10], process="gamma")[0])
        q.wear_per_day_error = 0.06  # the normal rate is cut at 0, which hardly matters at 3.3 standard errors
        self.near(engine.run(s).joint, pgprob.first_passage(2, 0.2, 0.3, [10], 0.06, "gamma")[0], 5.5)

    def test_repair_renews_a_worn_part(self):
        s = study(50_000, steps=60, hours=1)
        s.buses.add(id=1)
        q = s.generators.add(id=1, bus=1, capacity_mw=1).reliability
        q.wear_per_day, q.wear_limit, q.repair_hours = 24, 10, 5  # one unit of wear an hour
        s.targets.add(quantity=pb.GENERATOR_WEAR, element=1, threshold=0.5, comparison=pb.AT_MOST)
        r = engine.run(s)
        # Out at hour 10; renewed in each later step with 1 - exp(-1/5).
        self.near(r.joint, 1 - math.exp(-50 / 5), 1e9)
        np.testing.assert_allclose(r.joint_by_step[9:14], [0, *(math.exp(-k / 5) * (1 - math.exp(-0.2)) for k in range(4))], atol=0.01)

    def test_range_of_outcomes(self):
        s = study(steps=2)
        s.buses.add(id=1)
        s.drivers.add(id=1, sigma=1)
        kinds = [(pb.AT_LEAST, pb.ANY_STEP, 1 - phi(1) ** 2), (pb.AT_LEAST, pb.EVERY_STEP, phi(-1) ** 2), (pb.AT_MOST, pb.ANY_STEP, 1 - phi(-1) ** 2), (pb.AT_MOST, pb.EVERY_STEP, phi(1) ** 2),
                 (pb.BETWEEN, pb.ANY_STEP, 1 - (1 - phi(2) + phi(1)) ** 2), (pb.BETWEEN, pb.EVERY_STEP, (phi(2) - phi(1)) ** 2), (pb.BETWEEN, pb.LAST_STEP, phi(2) - phi(1))]
        for comparison, when, _ in kinds:
            s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=1, upper=2, comparison=comparison, when=when)
        r = engine.run(s)
        for (comparison, when, exact), estimate, o in zip(kinds, r.targets, r.outcomes):
            self.near(estimate, exact)
            v = np.array(o.quantiles)  # the share of deciding values on the right side is the probability
            inside = (v >= 1) & (v <= 2) if comparison == pb.BETWEEN else v >= 1 if comparison == pb.AT_LEAST else v <= 1
            self.assertLess(abs(inside.mean() - exact), 0.03)
            np.testing.assert_allclose([o.low, o.middle, o.high], [[-1.645] * 2, [0] * 2, [1.645] * 2], atol=0.12)
        s.targets[4].upper = 0.5
        with self.assertRaisesRegex(engine.EngineError, "Target 5: the lower threshold is above"):
            engine.run(s)

    def test_response_to_drivers(self):
        """Success = 3 a + b > 2 with a, b standard normal; c is noise that does not matter."""
        s = study(100_000)
        s.buses.add(id=1)
        for i in (1, 2, 3):
            s.drivers.add(id=i, sigma=1)
        g = s.generators.add(id=1, bus=1, capacity_mw=100)
        g.capacity_effects.add(driver=1, coefficient=0.03)
        g.capacity_effects.add(driver=2, coefficient=0.01)
        s.loads.add(id=1, bus=1, demand_mw=102)
        s.targets.add(quantity=pb.UNSERVED_MW, threshold=0, comparison=pb.AT_MOST)
        r = engine.run(s)
        p = phi(-2 / math.sqrt(10))
        self.near(r.joint, p)
        self.assertEqual([x.driver for x in r.responses[:2]], [1, 2])
        z, w = np.polynomial.hermite_e.hermegauss(80)
        w = w / w.sum()
        for x, (own, other) in zip(r.responses, ((3, 1), (1, 3))):
            curve = np.array([phi((own * v - 2) / other) for v in z])
            self.assertLess(abs(x.share - (w @ (curve - p) ** 2) / (p * (1 - p))), 0.02)
            np.testing.assert_allclose(x.probability, [phi((own * v - 2) / other) for v in x.value], atol=0.05)
        self.assertLess(r.responses[2].share, 0.005)

    def test_importance_of_components(self):
        s = study(400_000)
        s.buses.add(id=1)
        for i, rate in enumerate((2000, 4000), 1):
            s.generators.add(id=i, bus=1, capacity_mw=50).reliability.failures_per_year = rate
        s.loads.add(id=1, bus=1, demand_mw=50)
        s.targets.add(quantity=pb.UNSERVED_MW, threshold=1)  # both out
        r = engine.run(s)
        a, b = (1 - math.exp(-x / 8760) for x in (2000, 4000))
        self.near(r.joint, a * b)
        np.testing.assert_allclose([g.joint_if_out for g in r.generators], [b, a], rtol=0.03)

    def test_flows_match_numpy(self):
        s = common.nine_bus()
        r = engine.run(self.deterministic(s))
        expected = self.numpy_loading(s, ())
        np.testing.assert_allclose([b.mean_peak_loading for b in r.branches], expected, rtol=1e-12)
        for k in range(len(s.branches)):  # every single outage, including those that split the network
            t = self.deterministic(s)
            t.branches[k].reliability.starts_out = True
            r = engine.run(t)
            np.testing.assert_allclose([b.mean_peak_loading for b in r.branches], self.numpy_loading(s, {k}), atol=1e-12)

    def test_outage_correction_matches_full_solve(self):
        """Several branches out at once on a mesh, where the engine corrects the intact solution."""
        rng = np.random.default_rng(0)
        for _ in range(10):
            t = self.deterministic(common.grid(5))
            out = rng.choice(len(t.branches), 6, replace=False)
            for k in out:
                t.branches[k].reliability.starts_out = True
            r = engine.run(t)
            np.testing.assert_allclose([b.mean_peak_loading for b in r.branches], self.numpy_loading(t, set(out)), atol=1e-10)

    @staticmethod
    def deterministic(s):
        t = pb.Study.FromString(s.SerializeToString())
        t.ClearField("correlations")
        t.ClearField("drivers")
        t.ClearField("targets")
        t.ClearField("givens")
        for x in t.branches:
            x.trip_loading = 0
            x.ClearField("reliability")
            x.ClearField("thermal")
            x.ClearField("rating_effects")
        for x in t.generators:
            x.ClearField("reliability")
            x.ClearField("capacity_effects")
        for x in t.loads:
            x.ClearField("demand_effects")
            x.daily_swing = 0
        t.targets.add(quantity=pb.UNSERVED_MW, threshold=1)
        t.run.scenarios, t.run.steps = 1, 1
        return t

    @staticmethod
    def numpy_loading(s, out):
        n = len(s.buses)
        at = {b.id: i for i, b in enumerate(s.buses)}
        lines = [(k, at[b.from_bus], at[b.to_bus], 1 / b.reactance_pu) for k, b in enumerate(s.branches) if k not in out]
        near = np.eye(n, dtype=bool)
        for _, f, t, _ in lines:
            near[f, t] = near[t, f] = True
        near = np.linalg.matrix_power(near.astype(float), n) > 0
        lap = np.zeros((n, n))
        for _, f, t, y in lines:
            lap[f, f] += y
            lap[t, t] += y
            lap[f, t] -= y
            lap[t, f] -= y
        cap, need = np.zeros(n), np.zeros(n)
        for g in s.generators:
            cap[at[g.bus]] += g.capacity_mw
        for load in s.loads:
            need[at[load.bus]] += load.demand_mw
        have, want = near @ cap, near @ need
        served = np.minimum(have, want)
        inj = np.divide(cap * served, have, out=np.zeros(n), where=have > 0) - np.divide(need * served, want, out=np.zeros(n), where=want > 0)
        angle = np.linalg.pinv(lap) @ inj
        loading = np.zeros(len(s.branches))
        for k, f, t, y in lines:
            loading[k] = abs(y * (angle[f] - angle[t])) / s.branches[k].rating_mw
        return loading

    def test_cascade(self):
        """Two parallel lines share 100 MW. Losing one overloads and trips the other."""
        s = study(1)
        s.buses.add(id=1)
        s.buses.add(id=2)
        for i in (1, 2, 3):
            s.branches.add(id=i, from_bus=1, to_bus=2, reactance_pu=0.1, rating_mw=45, trip_loading=1.1)
        s.branches[0].reliability.starts_out = True
        s.generators.add(id=1, bus=1, capacity_mw=200)
        s.loads.add(id=1, bus=2, demand_mw=100)
        s.targets.add(quantity=pb.UNSERVED_MW, threshold=100)
        s.targets.add(quantity=pb.BRANCHES_OUT, threshold=3)
        r = engine.run(s)
        self.assertEqual(r.joint.probability, 1)
        self.assertEqual(r.expected_unserved_mwh, 100)
        self.assertAlmostEqual(r.branches[1].mean_peak_loading, 50 / 45)
        s.branches[0].reliability.starts_out = False
        self.assertEqual(engine.run(s).joint.probability, 0)

    def test_temperature_lag(self):
        s = study(1, steps=4)
        s.buses.add(id=1)
        s.buses.add(id=2)
        b = s.branches.add(id=1, from_bus=1, to_bus=2, reactance_pu=0.1, rating_mw=100)
        b.thermal.ambient_driver, b.thermal.rise_c, b.thermal.tau_hours, b.thermal.exponent = 1, 60, 3, 1.6
        s.drivers.add(id=1, observed=[30])
        s.drivers.add(id=2, observed=[0, 1])  # demand doubles after the first step
        s.generators.add(id=1, bus=1, capacity_mw=500)
        s.loads.add(id=1, bus=2, demand_mw=50).demand_effects.add(driver=2, coefficient=1)
        low, high = 60 * 0.5 ** 1.6, 60
        exact = 30 + high + (low - high) * math.exp(-1)
        for nudge, want in ((-1e-9, 1), (1e-9, 0)):
            del s.targets[:]
            s.targets.add(quantity=pb.BRANCH_TEMPERATURE, element=1, threshold=exact + nudge, when=pb.LAST_STEP)
            self.assertEqual(engine.run(s).joint.probability, want)

    def test_threads_and_instruction_sets_do_not_change_results(self):
        s = common.nine_bus()
        s.run.scenarios = 5000
        results = []
        for threads in (1, 3, 16):
            r = engine.run(s, threads)
            self.assertGreater(r.joint.events, 0)
            for field in ("elapsed_seconds", "threads"):
                r.ClearField(field)
            results.append(r.SerializeToString())
        self.assertEqual(len(set(results)), 1)

    # --- merit order, voltages, large networks, boosted failures ---------------------------------------------

    @staticmethod
    def two_bus(mw, steps=1, scenarios=1):
        """A generator at 1 pu and one load over a reactance of 0.2: V^4 - V^2 + (0.2 P)^2 = 0, at most 250 MW."""
        s = study(scenarios, steps)
        s.run.ac = True
        s.buses.add(id=1)
        s.buses.add(id=2)
        s.branches.add(id=1, from_bus=1, to_bus=2, reactance_pu=0.2, rating_mw=100)
        s.generators.add(id=1, bus=1, capacity_mw=1000)
        s.loads.add(id=1, bus=2, demand_mw=mw)
        s.targets.add(quantity=pb.VOLTAGE_COLLAPSE, threshold=1)
        return s

    def test_merit_order(self):
        s = study(1)
        for i in (1, 2, 3):
            s.buses.add(id=i)
        s.branches.add(id=1, from_bus=1, to_bus=2, reactance_pu=0.1, rating_mw=100)
        for i, (bus, mw, cost) in enumerate([(2, 500, 50), (1, 60, 10), (1, 20, 10), (3, 40, 70), (3, 40, 5)], 1):
            s.generators.add(id=i, bus=bus, capacity_mw=mw, cost_per_mwh=cost)
        s.loads.add(id=1, bus=2, demand_mw=150)
        s.loads.add(id=2, bus=3, demand_mw=100)  # an island of its own, short by 20 MW
        s.targets.add(quantity=pb.UNSERVED_MW, threshold=20)
        r = engine.run(s)
        self.assertAlmostEqual(r.branches[0].mean_peak_loading, 0.8)
        self.assertAlmostEqual(r.expected_unserved_mwh, 20)
        for g in s.generators:
            g.cost_per_mwh = 0  # in proportion: 80 of 580 MW
        self.assertAlmostEqual(engine.run(s).branches[0].mean_peak_loading, 1.5 * 80 / 580)

    def test_voltage_closed_form(self):
        r = engine.run(self.two_bus(150))
        v = math.sqrt((1 + math.sqrt(1 - 4 * 0.3 ** 2)) / 2)
        self.assertAlmostEqual(r.buses[1].mean_lowest_voltage, v, places=9)
        self.assertAlmostEqual(r.branches[0].mean_peak_loading, 1.5 / v, places=8)  # apparent power at the sending end, I = P / V
        self.assertEqual(r.collapse.events, 0)

    def test_collapse_probability(self):
        s = self.two_bus(200, scenarios=50_000)
        s.drivers.add(id=1, sigma=0.1)
        s.loads[0].demand_effects.add(driver=1, coefficient=1)
        r = engine.run(s)
        self.near(r.joint, phi(-2.5))
        self.assertEqual(r.collapse, r.joint)
        self.assertGreater(r.buses[1].mean_lowest_voltage, 0.8)  # collapsed scenarios do not count as 0
        # Power by voltage: V < 0.9 exactly when 0.2 P > 0.9 sqrt(1 - 0.81).
        s.targets[0].CopyFrom(pb.Condition(quantity=pb.BUS_VOLTAGE, element=2, comparison=pb.AT_MOST, threshold=0.9))
        self.near(engine.run(s).joint, phi((2 - 0.9 * math.sqrt(0.19) / 0.2) / 0.2))
        s.targets[0].element = 0
        self.near(engine.run(s).joint, phi((2 - 0.9 * math.sqrt(0.19) / 0.2) / 0.2))

    def test_bus_without_supply(self):
        s = self.two_bus(50)
        s.branches[0].reliability.starts_out = True
        s.targets[0].CopyFrom(pb.Condition(quantity=pb.BUS_VOLTAGE, element=2, comparison=pb.AT_MOST, threshold=0))
        s.targets.add(quantity=pb.BUS_VOLTAGE, threshold=1)  # the lowest of the supplied buses
        r = engine.run(s)
        self.assertEqual((r.joint.probability, r.expected_unserved_mwh, r.collapse.events), (1, 50, 0))

    def as_case(self, c):
        """The case as the engine will run it: demand shared by capacity, the largest generator bus as reference."""
        n = len(c.pd)
        share = np.where((c.gen_on > 0), np.maximum(c.pmax, 0), 0)
        c = c.replace(pd=np.maximum(0, c.pd + c.gs), gs=np.zeros(n), pmax=share, cost1=np.zeros(len(c.pg)), cost2=np.zeros(len(c.pg)), rate=np.full(len(c.x), 100.0))
        c = c.replace(pg=share * c.pd.sum() / share.sum())
        made = np.bincount(c.gen_bus, c.pg, n)
        holds = np.bincount(c.gen_bus, share > 0, n) * (c.type != 1) > 0
        kind = np.where(holds, 2, 1)
        kind[np.argmax(np.where(holds, made + 1e-9, -1))] = 3
        return c.replace(type=kind.astype("i4"), gen_on=((share > 0)).astype("u1"))

    def test_voltages_match_power_flow(self):
        cases = [self.as_case(case.nine_bus())]
        for name in ("case14", "case39", "case118"):
            if common.case_file(name):
                cases.append(self.as_case(case.load(common.case_file(name))))
        for c in cases:
            with self.subTest(c.name):
                f = pggrid.ac_flow(c, enforce_q=True, flat=True)
                s = case.to_study(c, ac=True)
                s.run.scenarios = s.run.steps = 1
                r = engine.run(s)
                self.assertEqual(r.collapse.events, 0)
                np.testing.assert_allclose([b.mean_lowest_voltage for b in r.buses], f.vm, atol=1e-7)
                mva = np.maximum(np.hypot(f.flow[:, 0], f.flow[:, 1]), np.hypot(f.flow[:, 2], f.flow[:, 3]))
                np.testing.assert_allclose([b.mean_peak_loading for b in r.branches], mva / 100, atol=1e-6 * mva.max())

    @unittest.skipUnless(common.case_file("case_ACTIVSg2000"), "case files are not available")
    def test_collapse_is_real(self):
        """Generators out on a 2,000-bus network. Both states violate reactive limits at first. Following the solution while
        the limits close in shows that the first has one and that the second loses it before the true limits."""
        for out, collapses in (([67, 72, 121, 176, 187, 323, 371, 459, 465], 0), ([45, 75, 90, 136, 151, 225, 264, 282, 318, 446, 495], 1)):
            s = case.to_study(case.load(common.case_file("case_ACTIVSg2000")), ac=True)
            s.run.scenarios = s.run.steps = 1
            for g in s.generators:
                g.reliability.starts_out = g.id - 1 in out
            self.assertEqual(engine.run(s).collapse.events, collapses)

    def dc(self, c, out=()):
        s = case.to_study(c)
        s.run.scenarios = s.run.steps = 1
        for k in out:
            s.branches[k].reliability.starts_out = True
        r = engine.run(s)
        on = c.branch_on.copy()
        on[list(out)] = 0
        np.testing.assert_allclose(np.array([b.mean_peak_loading for b in r.branches]) * 100, np.abs(pggrid.dc_flow(c.replace(branch_on=on))[1]), atol=1e-5)

    def test_taps_and_phase_shifts(self):
        c = self.as_case(case.nine_bus())
        c = c.replace(ratio=np.where(np.arange(9) % 3 == 0, 1.05, 0), shift=np.where(np.arange(9) % 2 == 0, 0.1, 0))
        self.dc(c)
        for k in (1, 2, 3, 4, 5, 6):
            self.dc(c, [k])
        f = pggrid.ac_flow(c, flat=True)
        s = case.to_study(c, ac=True)
        s.run.scenarios = s.run.steps = 1
        np.testing.assert_allclose([b.mean_lowest_voltage for b in engine.run(s).buses], f.vm, atol=1e-7)

    @unittest.skipUnless(importlib.util.find_spec("scipy"), "SciPy is not installed")
    def test_large_network(self):
        s = self.deterministic(common.grid(60))  # 3,600 buses, 7,080 lines
        rng = np.random.default_rng(3)
        n = len(s.buses)
        import scipy.sparse as sp
        from scipy.sparse.linalg import spsolve
        for k in rng.choice(len(s.branches), 12, replace=False):
            s.branches[k].reliability.starts_out = True
        r = engine.run(s)
        on = [b for b in s.branches if not b.reliability.starts_out]
        f, t = np.array([b.from_bus - 1 for b in on]), np.array([b.to_bus - 1 for b in on])
        a = sp.csr_matrix((np.r_[np.ones(len(on)), -np.ones(len(on))], (np.r_[range(len(on)), range(len(on))], np.r_[f, t])), (len(on), n))
        need, cap = np.zeros(n), np.zeros(n)
        for x in s.loads:
            need[x.bus - 1] += x.demand_mw
        for x in s.generators:
            cap[x.bus - 1] += x.capacity_mw
        inject = cap * need.sum() / cap.sum() - need
        angle = np.r_[0, spsolve((a.T @ a / 0.05).tocsc()[1:, 1:], inject[1:])]
        np.testing.assert_allclose([r.branches[b.id - 1].mean_peak_loading for b in on], np.abs(a @ angle) / 0.05 / 150, atol=1e-8)

    def test_unrated_branch_never_loads_or_trips(self):
        s = self.two_bus(100)
        s.run.ac = False
        s.branches[0].rating_mw, s.branches[0].trip_loading = 0, 1
        s.targets[0].CopyFrom(pb.Condition(quantity=pb.BRANCHES_OUT, threshold=1))
        r = engine.run(s)
        self.assertEqual((r.joint.events, r.branches[0].mean_peak_loading), (0, 0))

    def test_boosted_failures(self):
        """Three of four units down within a day: about one in 12 million."""
        s = study(400_000, steps=4, hours=6)
        s.buses.add(id=1)
        for i in range(4):
            s.generators.add(id=i + 1, bus=1).reliability.failures_per_year = 1
        s.targets.add(quantity=pb.GENERATORS_OUT, threshold=3, when=pb.LAST_STEP)
        p = 1 - math.exp(-24 / 8760)
        exact = 4 * p ** 3 * (1 - p) + p ** 4
        self.assertEqual(engine.run(s).joint.events, 0)
        s.run.failure_boost = 100
        r = engine.run(s)
        self.near(r.joint, exact)
        self.assertLess(r.largest_weight_share, 2.1 / 200_000)  # weights are bounded
        self.assertGreater(r.effective_samples, 190_000)
        s.givens.add(quantity=pb.GENERATORS_OUT, threshold=2, when=pb.LAST_STEP)
        two = 6 * p ** 2 * (1 - p) ** 2
        self.near(engine.run(s).joint, exact / (exact + two))

    def test_boost_agrees_with_plain_sampling(self):
        s = common.nine_bus()
        s.run.scenarios = 100_000
        plain, _ = engine.run(s), setattr(s.run, "failure_boost", 5)
        boosted = engine.run(s)
        for x, y in ((plain.joint, boosted.joint), (plain.given, boosted.given), (plain.unserved, boosted.unserved)):
            self.assertLess(abs(x.probability - y.probability), 4.5 * math.hypot(x.standard_error, y.standard_error))

    def test_weights_do_not_blur_likely_events(self):
        s = study(4000, hours=12)
        s.buses.add(id=1)
        s.drivers.add(id=1, sigma=1, shift=1)
        s.generators.add(id=1, bus=1).reliability.failures_per_year = 100
        s.targets.add(quantity=pb.GENERATORS_OUT, threshold=0)  # certain
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=-2)
        s.run.failure_boost = 20
        r = engine.run(s)
        self.assertEqual((r.targets[0].probability, r.targets[0].standard_error), (1, 0))
        self.assertLess(abs(r.targets[1].probability - phi(2)), 4.5 * r.targets[1].standard_error)
        self.assertLess(r.targets[1].standard_error, 0.01)

    def test_threads_do_not_change_voltages_or_boosted_results(self):
        s = common.nine_bus()
        s.run.scenarios, s.run.ac, s.run.failure_boost = 600, True, 20
        s.targets.add(quantity=pb.BUS_VOLTAGE, comparison=pb.AT_MOST, threshold=0.95)
        results = set()
        for threads in (1, 4, 16):
            r = engine.run(s, threads)
            for field in ("elapsed_seconds", "threads"):
                r.ClearField(field)
            results.add(r.SerializeToString())
        self.assertEqual(len(results), 1)

    def test_zero_events_report_a_bound(self):
        s = study(1000)
        s.buses.add(id=1)
        s.drivers.add(id=1, sigma=1)
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1, threshold=50)
        r = engine.run(s)
        self.assertEqual((r.joint.probability, r.joint.upper_95), (0, 0.003))
        s.givens.add(quantity=pb.DRIVER_VALUE, element=1, threshold=50)
        r = engine.run(s)
        self.assertEqual((r.given.events, r.joint.upper_95), (0, 1))

    def test_bad_input_is_refused(self):
        def change(f):
            s = common.nine_bus()
            f(s)
            return s.SerializeToString()
        cases = {
            "does not exist": lambda s: setattr(s.branches[0], "to_bus", 99),
            "same bus": lambda s: setattr(s.branches[0], "to_bus", s.branches[0].from_bus),
            "reactance": lambda s: setattr(s.branches[0], "reactance_pu", 0),
            "not nan": lambda s: setattr(s.loads[0], "demand_mw", math.nan),
            "have id": lambda s: setattr(s.buses[1], "id", s.buses[0].id),
            "turn on AC": lambda s: s.targets.add(quantity=pb.VOLTAGE_COLLAPSE, threshold=1),
            "lowest reactive": lambda s: setattr(s.generators[0], "min_mvar", 5),
            "boost": lambda s: setattr(s.run, "failure_boost", 0.5),
            "Steps": lambda s: setattr(s.run, "steps", 0),
            "too large": lambda s: (setattr(s.run, "scenarios", 10 ** 8), setattr(s.run, "steps", 8784)),
            "target": lambda s: s.ClearField("targets"),
            "contradict": lambda s: (s.ClearField("correlations"), [s.drivers.add(id=i, sigma=1) for i in (90, 91, 92)],
                                     [s.correlations.add(a=a, b=b, rho=r) for a, b, r in ((90, 91, .9), (91, 92, .9), (90, 92, -.9))]),
        }
        for message, f in cases.items():
            with self.subTest(message), self.assertRaisesRegex(engine.EngineError, message) as caught:
                engine.run_bytes(change(f))
            self.assertEqual(caught.exception.code, engine.INVALID)

    def test_cancel(self):
        import ctypes
        with self.assertRaises(engine.EngineError) as caught:
            engine.run_bytes(common.nine_bus().SerializeToString(), cancel=ctypes.c_int32(1))
        self.assertEqual(caught.exception.code, engine.CANCELLED)


if __name__ == "__main__":
    unittest.main()
