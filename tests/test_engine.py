"""The engine against closed forms, exact enumeration and an independent NumPy solution."""
import itertools
import math
import unittest

import common
import numpy as np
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
