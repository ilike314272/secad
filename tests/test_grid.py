"""pg-grid against published values, closed forms, SciPy, and the solutions stored in MATPOWER's case files.

The case files are not part of this repository. Tests that read them look in PG_CASES, or in templib, and are
skipped if neither is there.
"""
import itertools
import math
import unittest
import warnings

import common
import numpy as np
import pggrid as pg
from pggrid import case

try:
    import scipy.optimize
    import scipy.sparse as sparse
    import scipy.sparse.linalg
except ModuleNotFoundError:
    sparse = None



def load(name):
    path = common.case_file(name)
    if not path:
        raise unittest.SkipTest(f"{name}.m is not available; set PG_CASES")
    return case.load(path)


def two_bus(p, q=0.0, x=0.2):
    """A generator at 1 pu feeding one load over a reactance."""
    c = case._case("two", [(3, 0, 0, 1), (1, p, q, 1)], [(1, p, 1, 10000, -1e4, 1e4, 10)], [(1, 2, 0, x, 0, 0)])
    return c


def balance(c, f):
    """Largest power mismatch at any bus, recomputed here from the branch equations in complex arithmetic."""
    v = f.vm * np.exp(1j * f.va)
    tap = np.where(c.ratio == 0, 1, c.ratio) * np.exp(1j * c.shift)
    y, a, b = c.branch_on / (c.r + 1j * c.x), c.from_bus, c.to_bus
    out, back = (y + 1j * c.b * c.branch_on / 2) / abs(tap) ** 2 * v[a] - y / tap.conj() * v[b], (y + 1j * c.b * c.branch_on / 2) * v[b] - y / tap * v[a]
    s = v * ((c.gs + 1j * c.bs) / c.base_mva * v).conj()
    np.add.at(s, a, v[a] * out.conj())
    np.add.at(s, b, v[b] * back.conj())
    made = (f.bus_p + 1j * f.bus_q - c.pd - 1j * c.qd) / c.base_mva
    np.testing.assert_allclose(f.flow[:, 0] + 1j * f.flow[:, 1], c.base_mva * v[a] * out.conj(), atol=1e-6 * c.base_mva)
    np.testing.assert_allclose(f.flow[:, 2] + 1j * f.flow[:, 3], c.base_mva * v[b] * back.conj(), atol=1e-6 * c.base_mva)
    return np.abs(s - made)[f.vm > 0].max()


class Sparse(unittest.TestCase):
    def test_random_systems(self):
        rng = np.random.default_rng(0)
        for n in (1, 2, 7, 60, 300):
            a = np.where(rng.random((n, n)) < 4 / n, rng.normal(size=(n, n)), 0)
            a[np.arange(n), rng.permutation(n)] += 3  # nonsingular, but with a weak or empty diagonal
            row, col = np.nonzero(a)
            b = rng.normal(size=(n, 5))
            x = pg.sparse_solve(np.concatenate([[0], np.cumsum(np.bincount(row, minlength=n))]), col, a[row, col], b)
            np.testing.assert_allclose(a @ x, b, atol=1e-9 * np.linalg.cond(a))

    def test_singular_is_reported(self):
        with self.assertRaises(pg.GridError):
            pg.sparse_solve([0, 2, 4], [0, 1, 0, 1], [1, 2, 2, 4.0], np.ones(2))


class Steady(unittest.TestCase):
    def test_nine_bus_textbook_voltages(self):
        f = pg.ac_flow(case.nine_bus())
        np.testing.assert_allclose(f.vm[3:], [1.026, 0.996, 1.013, 1.026, 1.016, 1.032], atol=6e-4)
        np.testing.assert_allclose(np.degrees(f.va), [0, 9.3, 4.7, -2.2, -4.0, -3.7, 3.7, 0.7, 2.0], atol=0.06)
        np.testing.assert_allclose([f.bus_p[0], f.bus_q[0]], [71.6, 27.0], atol=0.1)

    def test_two_bus_closed_form_and_collapse(self):
        # V^4 - V^2 + (P x)^2 = 0 at unity power factor; the largest transfer is 1 / (2 x).
        p = 1.5
        f = pg.ac_flow(two_bus(100 * p))
        self.assertAlmostEqual(f.vm[1], math.sqrt((1 + math.sqrt(1 - 4 * (0.2 * p) ** 2)) / 2), places=9)
        self.assertAlmostEqual(pg.loading_margin(two_bus(100 * p)), 2.5 / p - 1, places=4)
        with self.assertRaises(pg.GridError) as e:
            pg.ac_flow(two_bus(251))
        self.assertEqual(e.exception.code, -4)

    def test_standard_cases(self):
        for name in ("case14", "case30", "case39", "case57", "case118", "case300", "case_RTS_GMLC", "case89pegase", "case3375wp", "case_ACTIVSg2000", "case_ACTIVSg25k"):
            with self.subTest(name):
                c = load(name)
                f = pg.ac_flow(c, flat=True)
                self.assertLess(balance(c, f), 1e-7)

    def test_stored_solutions(self):
        """These files hold a solved state, computed by other programs."""
        # Two stored states are not exact. In case89pegase the angles of three dead-end buses contradict the file's own
        # injections by 1,700 to 3,000 MW; in case3375wp rounding leaves mismatches of up to 3 MW.
        for name, wrong, within in (("case11kundur", [], 2e-5), ("case39", [], 2e-5), ("case60nordic", [], 2e-5), ("case89pegase", [21, 65, 79], 5e-5), ("case3375wp", [], 1e-4)):
            with self.subTest(name):
                c = load(name)
                f = pg.ac_flow(c, flat=True)
                np.testing.assert_allclose(f.vm, c.vm, atol=2e-5)
                reference = int(np.flatnonzero(c.type == 3)[0])
                error = np.abs((f.va - f.va[reference]) - (c.va - c.va[reference]))
                self.assertEqual(np.flatnonzero(error > within).tolist(), wrong)
                self.assertLess(balance(c, f), 1e-7)

    def test_reactive_limits(self):
        c = load("case118")
        free, held = pg.ac_flow(c), pg.ac_flow(c, enforce_q=True)
        qmax, qmin = (np.bincount(c.gen_bus, v, len(c.pd)) for v in (c.qmax, c.qmin))
        other = c.type != 3
        self.assertTrue(np.any(free.bus_q[other] > qmax[other] + 1))
        made = c.qd + np.bincount(c.from_bus, held.flow[:, 1], len(c.pd)) + np.bincount(c.to_bus, held.flow[:, 3], len(c.pd)) - c.bs * held.vm ** 2
        self.assertTrue(np.all(made[other] <= qmax[other] + 1e-3) and np.all(made[other] >= qmin[other] - 1e-3))
        setpoint = c.vm.copy()
        setpoint[c.gen_bus] = c.vg
        low, high = other & (c.type == 2) & (held.vm < setpoint - 1e-5), other & (c.type == 2) & (held.vm > setpoint + 1e-5)
        self.assertGreater((low | high).sum(), 0)
        np.testing.assert_allclose(made[low], qmax[low], atol=1e-3)  # below its setpoint only for want of reactive power
        np.testing.assert_allclose(made[high], qmin[high], atol=1e-3)

    def test_many_variants_equal_single_solutions(self):
        rng = np.random.default_rng(4)
        for c in [case.nine_bus()] + [load(n) for n in ("case39", "case118", "case_RTS_GMLC") if common.case_file(n)]:
            n = 60
            scale = rng.uniform(0.6, 1.2, (n, 1))
            pd, qd, made = c.pd * scale * rng.uniform(0.9, 1.1, (n, len(c.pd))), c.qd * scale, c.pg * scale
            branch_on, gen_on = np.tile(c.branch_on, (n, 1)), np.tile(c.gen_on, (n, 1))
            for i in range(0, n, 2):  # half of the variants have outages; some split the network
                branch_on[i, rng.choice(len(c.x), 1 + i % 4, replace=False)] = 0
                gen_on[i, rng.integers(len(c.pg))] = 0
            vm, va, steps = pg.ac_flow_many(c, pd, qd, made, gen_on, branch_on)
            solved = 0
            for i in range(n):
                one = c.replace(pd=pd[i], qd=qd[i], pg=made[i], gen_on=gen_on[i], branch_on=branch_on[i], vm=np.ones(len(c.pd)), va=pg.dc_flow(c)[0])
                try:
                    f = pg.ac_flow(one, enforce_q=True)
                except pg.GridError:
                    self.assertLess(steps[i], 0)
                    self.assertTrue(np.isnan(vm[i]).all())
                    continue
                solved += 1
                self.assertEqual(steps[i], f.iterations)
                np.testing.assert_allclose(vm[i], f.vm, atol=1e-9)
                np.testing.assert_allclose(vm[i] * np.exp(1j * va[i]), f.vm * np.exp(1j * f.va), atol=1e-8)
            self.assertGreater(solved, n // 4)
            order = rng.permutation(n)  # company does not matter
            again = pg.ac_flow_many(c, pd[order], qd[order], made[order], gen_on[order], branch_on[order])
            np.testing.assert_array_equal(again[0], vm[order])
        with self.assertRaises(ValueError):
            pg.ac_flow_many(c, pd[:, :-1])

    def test_islands_and_dead_buses(self):
        c = case.nine_bus()
        on = c.branch_on.copy()
        on[[1, 3]] = 0  # bus 5 alone, without a generator
        f = pg.ac_flow(c.replace(branch_on=on))
        self.assertEqual(f.vm[4], 0)
        self.assertTrue(np.all(f.vm[np.arange(9) != 4] > 0.9))

    def dense(self, c):
        """Flows per injection and for the case itself, by dense least squares."""
        n, a = len(c.pd), np.zeros((len(c.x), len(c.pd)))
        a[np.arange(len(a)), c.from_bus], a[np.arange(len(a)), c.to_bus] = 1, -1
        y = c.branch_on / (c.x * np.where(c.ratio == 0, 1, c.ratio))
        inject = (np.bincount(c.gen_bus, c.pg * c.gen_on, n) - c.pd - c.gs) / c.base_mva + a.T @ (y * c.shift)
        inject[np.flatnonzero(c.type == 3)[0]] -= inject.sum()
        angle = np.linalg.lstsq(a.T @ (y[:, None] * a), inject, rcond=None)[0]
        return c.base_mva * y * (a @ angle - c.shift)

    def test_dc_flow_ptdf_lodf(self):
        for c in (case.nine_bus(), *(load(n) for n in ("case118", "case300"))):  # case300 has shifters, taps and bridges
            angle, flow = pg.dc_flow(c)
            np.testing.assert_allclose(flow, self.dense(c), atol=1e-6 * np.abs(flow).max())
            h, n = pg.ptdf(c), len(c.pd)
            extra = np.zeros(n)
            extra[[2, n - 1]] = 10, -10
            np.testing.assert_allclose(pg.dc_flow(c.replace(pd=c.pd - extra))[1] - flow, h @ extra, atol=1e-7 * np.abs(flow).max())
            outages = np.arange(min(25, len(c.x)))
            d = pg.lodf(c, outages)
            splits = 0
            for j, k in enumerate(outages):
                if np.isnan(d[:, j]).any():
                    splits += 1
                    continue
                on = c.branch_on.copy()
                on[k] = 0
                np.testing.assert_allclose(flow + d[:, j] * flow[k], self.dense(c.replace(branch_on=on)), atol=1e-6 * np.abs(flow).max())
            self.assertGreater(splits, 0)  # generator connections are bridges

    def test_contingency_screen(self):
        c = load("case39")
        loading, where = pg.n1(c)
        flow = pg.dc_flow(c)[1]
        bridge = where == -2
        self.assertTrue(0 < bridge.sum() < len(bridge) and np.isnan(loading[bridge]).all())
        after = np.abs(flow[:, None] + pg.lodf(c, np.flatnonzero(~bridge)) * flow[~bridge]) / c.rate[:, None]
        np.testing.assert_allclose(loading[~bridge], after.max(0), rtol=1e-9)
        np.testing.assert_array_equal(where[~bridge], after.argmax(0))


class Optimization(unittest.TestCase):
    def test_small_quadratic(self):
        # Equal marginal cost: 2 x1 + 1 = 4 x2 + 1 with x1 + x2 = 6.
        x, price = pg.qp([2, 4], [1, 1], ([0, 0], [0, 1], [1, 1]), [6], [0, 0], [np.inf, np.inf])
        np.testing.assert_allclose(x, [4, 2], atol=1e-6)
        np.testing.assert_allclose(price, [9], atol=1e-5)

    def test_infeasible(self):
        with self.assertRaises(pg.GridError):
            pg.qp([0.0], [1.0], ([0], [0], [1]), [5], [0.0], [1.0])

    @unittest.skipUnless(sparse, "SciPy is not installed")
    def test_random_linear_programs(self):
        rng = np.random.default_rng(1)
        for trial in range(40):
            n, m = int(rng.integers(3, 40)), int(rng.integers(1, 12))
            m = min(m, n - 1)
            a = np.where(rng.random((m, n)) < 0.5, rng.integers(-4, 5, (m, n)), 0).astype(float)
            lo, hi = rng.integers(-5, 1, n).astype(float), rng.integers(1, 6, n).astype(float)
            lo[rng.random(n) < 0.2] = -np.inf
            inside = np.where(np.isfinite(lo), lo, -5) + rng.random(n) * (hi - np.where(np.isfinite(lo), lo, -5))
            c, b = rng.normal(size=n), a @ inside
            if trial % 4 == 0:
                a, b = np.vstack([a, a[0]]), np.append(b, b[0])  # a repeated equation
            c[~np.isfinite(lo)] = -np.abs(c[~np.isfinite(lo)])  # keeps the problem bounded
            row, col = np.nonzero(a)
            x, _ = pg.qp(np.zeros(n), c, (row, col, a[row, col]), b, lo, hi)
            best = scipy.optimize.linprog(c, A_eq=a, b_eq=b, bounds=list(zip(lo, hi)), method="highs")
            self.assertEqual(best.status, 0)
            self.assertAlmostEqual(c @ x, best.fun, delta=1e-5 * (1 + abs(best.fun)))
            np.testing.assert_allclose(a @ x, b, atol=1e-6)

    @unittest.skipUnless(sparse, "SciPy is not installed")
    def test_network_dispatch(self):
        """Linear cost dispatch of a congested network against HiGHS, including prices."""
        c = load("case_RTS_GMLC")
        c = c.replace(cost2=np.zeros(len(c.pg)), cost0=np.zeros(len(c.pg)), rate=c.rate * 0.6)
        d = pg.dispatch(c)
        on, h, inject = np.flatnonzero(c.gen_on), pg.ptdf(c), -c.pd - c.gs
        n = len(c.pd)
        a = np.hstack([h[:, c.gen_bus[on]], h])
        base = h @ inject
        best = scipy.optimize.linprog(np.concatenate([c.cost1[on], np.full(n, 1e4)]), A_ub=np.vstack([a, -a]), b_ub=np.concatenate([c.rate - base, c.rate + base]),
                                      A_eq=np.ones((1, len(on) + n)), b_eq=[-inject.sum()], bounds=[*zip(c.pmin[on], c.pmax[on]), *((0, max(0, p)) for p in c.pd)], method="highs")
        self.assertAlmostEqual(d.cost, best.fun, delta=1e-5 * best.fun)
        self.assertGreater(np.ptp(d.price), 1)  # congestion separates prices
        self.assertLessEqual(np.max(np.abs(d.flow[0]) / c.rate), 1 + 1e-6)

    def test_dc_optimal_flow_of_standard_cases(self):
        """Costs that MATPOWER's rundcopf prints."""
        for name, cost in (("case9", 5216.03), ("case30", 565.21), ("case118", 125947.88)):
            with self.subTest(name):
                self.assertAlmostEqual(pg.dispatch(load(name)).cost, cost, delta=0.01)

    def test_storage_ramps_and_shedding(self):
        c = case.nine_bus().replace(cost1=np.array([10.0, 50, 100]), pmax=np.array([300.0, 100, 0]))
        load_, scale = c.pd.sum(), np.array([0.5, 1.2])
        plain = pg.dispatch(c, scale, network=False)
        np.testing.assert_allclose(plain.pg.sum(1), load_ * scale, atol=1e-3)
        self.assertAlmostEqual(plain.cost, 10 * 157.5 + 10 * 300 + 50 * 78, delta=0.01)
        stored = pg.dispatch(c, scale, network=False, storage=[dict(bus=4, mw=50, mwh=100, efficiency=0.9, start=0)])
        # 50 MW charged at 10 returns 40.5 MWh, replacing generation at 50.
        self.assertAlmostEqual(stored.cost, plain.cost + 500 - 40.5 * 50, delta=0.1)
        ramped = pg.dispatch(c, scale, network=False, ramp=np.array([100.0, 100, 0]))
        np.testing.assert_allclose(np.diff(ramped.pg, axis=0)[0, :2], [100, 100], atol=1e-3)
        self.assertGreater(ramped.shed[1].sum(), 1)
        self.assertAlmostEqual(ramped.price[1, 0], 10_000, delta=1)


class Stability(unittest.TestCase):
    def infinite_bus(self, pm=0.8, x=0.5, h=4.0):
        """One machine against a huge one over a lossless line; the fault is at the machine's terminal."""
        c = case._case("omib", [(3, 0, 0, 1), (2, 0, 0, 1)], [(1, -100 * pm, 1, 1000, -1e4, 1e4, 1), (2, 100 * pm, 1, 1000, -1e4, 1e4, 1)], [(1, 2, 0, x, 0, 0), (1, 2, 0, x, 0, 0)])
        return pg.Machines(c, pg.ac_flow(c), np.array([1e7, h]), np.array([1e-6, 0.3]), fault_bus=1)

    def equal_area(self, m):
        pmax = m.e[0] * m.e[1] * m.post_b[0, 1]
        d0 = m.delta[1] - m.delta[0]
        pm = pmax * math.sin(d0)
        top = math.pi - d0
        dc = math.acos((pm * (top - d0) + pmax * math.cos(top)) / pmax)
        return math.sqrt(2 * m.m[1] * (dc - d0) / pm), 2 * pmax * math.cos(d0) - pm * (math.pi - 2 * d0)

    def test_equal_area_criterion(self):
        for pm in (0.4, 0.8, 1.2):
            m = self.infinite_bus(pm)
            t, energy = self.equal_area(m)
            self.assertAlmostEqual(m.critical_clearing(horizon=8, accuracy=1e-5), t, delta=2e-4)
            by_energy, critical = m.energy_clearing()
            self.assertAlmostEqual(by_energy, t, delta=5e-4)
            self.assertAlmostEqual(critical, energy, delta=1e-3)

    def test_oscillation_frequency(self):
        m = self.infinite_bus()
        k = m.e[0] * m.e[1] * m.post_b[0, 1] * math.cos(m.delta[1] - m.delta[0])
        np.testing.assert_allclose(m.modes(), [math.sqrt(k / m.m[1]) / (2 * math.pi)], rtol=1e-5)

    def test_nine_bus(self):
        c = case.nine_bus()
        m = pg.Machines(c, pg.ac_flow(c), case.NINE_BUS_H, case.NINE_BUS_XD, fault_bus=6, open_branch=3)
        np.testing.assert_allclose(m.e, [1.0566, 1.0502, 1.0170], atol=2e-4)  # textbook values
        np.testing.assert_allclose(np.degrees(m.delta), [2.27, 19.73, 13.17], atol=0.02)
        t = m.critical_clearing()
        self.assertAlmostEqual(t, 0.162, delta=0.003)
        stable, spread = m.swing([0, t - 0.002, t + 0.002])
        self.assertEqual(stable.tolist(), [True, True, False])
        self.assertLess(spread[0], spread[1])
        np.testing.assert_allclose(m.modes(), [1.09, 2.13], atol=0.4)

    def test_energy_is_conserved_and_damping_removes_it(self):
        c = case.nine_bus()
        m = pg.Machines(c, pg.ac_flow(c), case.NINE_BUS_H, case.NINE_BUS_XD, fault_bus=6, open_branch=3)
        m.post_g = np.diag(np.diag(m.post_g))  # lossless transfer, as the energy function assumes

        def rate(y, d):
            delta, omega = y[:3], y[3:]
            a = delta[:, None] - delta[None]
            electric = (np.outer(m.e, m.e) * (m.post_g * np.cos(a) + m.post_b * np.sin(a))).sum(1)
            return np.concatenate([omega, (mechanical - electric - d * omega) / m.m])
        a = m.delta[:, None] - m.delta[None]
        mechanical = (np.outer(m.e, m.e) * (m.pre_g * np.cos(a) + m.pre_b * np.sin(a))).sum(1)
        for damping in (0.0, 0.02):
            y, h, d = np.concatenate([m.delta, [0.5, -2, 3]]), 1e-3, damping * m.m / m.m.max()
            path = [y]
            for _ in range(500):
                k1 = rate(y, d)
                k2 = rate(y + h / 2 * k1, d)
                k3 = rate(y + h / 2 * k2, d)
                y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + rate(y + h * k3, d))
                path.append(y)
            path = np.array(path).T
            e = m.energy(path[:3], path[3:])
            if damping:
                self.assertLess(np.diff(e).max(), 1e-9)
                self.assertLess(e[-1], e[0] - 1e-3)
            else:
                np.testing.assert_allclose(e, e[0], atol=1e-7)

    def test_frequency(self):
        hz, cut = pg.frequency([0.1], 5, 0.0, damping=2, horizon=200)  # no governor: settles at -loss / damping
        self.assertAlmostEqual(hz[0], 60 * (1 - 0.05), places=4)
        hz, _ = pg.frequency([0.1], 5, 0.0, damping=0, horizon=1)      # straight line: -loss t / 2H
        self.assertAlmostEqual(hz[0], 60 * (1 - 0.01), places=4)
        small, large = pg.frequency([0.05, 0.1], 4, 0.2)[0]
        self.assertGreater(small, large)
        hz, cut = pg.frequency([0.02, 0.3], 4, 0.05, shedding=[(59.5, 0.1), (59.3, 0.1), (59.1, 0.1)])
        self.assertEqual(cut[0], 0)
        self.assertAlmostEqual(cut[1], 0.3)


class Weather(unittest.TestCase):
    def test_ieee_738_example(self):
        # Drake at 100 °C, 40 °C air, 0.61 m/s across, full sun: about 1025 A in the standard's worked example.
        self.assertAlmostEqual(pg.line_rating(40, 0.61, 90, 1000, limit=100)[0], 1025, delta=3)
        cold, hot = pg.line_rating([-10, 40], 0.61)
        self.assertGreater(cold, 1.3 * hot)
        np.testing.assert_array_less(pg.line_rating(20, [0.0, 1, 3], 90)[:-1], pg.line_rating(20, [0.0, 1, 3], 90)[1:])
        self.assertEqual(pg.line_rating(90, 1)[0], 0)

    def test_reliability_test_system(self):
        """The published LOLE of the 1979 IEEE system with daily peaks: 1.36886 days per year."""
        mw, q = case.rts79_units()
        self.assertEqual(mw.sum(), 3405)
        self.assertAlmostEqual(pg.adequacy(mw, q, case.rts79_daily_peaks())[0], 1.36886, places=4)

    def test_adequacy_by_enumeration(self):
        mw, q, load_ = np.array([50, 30, 30, 20]), np.array([0.1, 0.05, 0.2, 0.02]), np.array([60.0, 100, 130])
        lole = eue = 0
        for out in itertools.product([0, 1], repeat=4):
            p = np.prod(np.where(out, q, 1 - q))
            short = np.maximum(0, load_ - mw @ (1 - np.array(out)))
            lole, eue = lole + p * (short > 0).sum(), eue + p * short.sum()
        got = pg.adequacy(mw, q, load_)
        np.testing.assert_allclose(got[:2], [lole, eue], rtol=1e-12)
        perfect = pg.capacity_credit(mw, q, load_, np.full(3, 10.0))
        self.assertAlmostEqual(perfect, 10, delta=0.02)


class Cases(unittest.TestCase):
    def test_refuses_tables_changed_by_code(self):
        with self.assertRaises(ValueError):
            load("case33bw")

    def test_notes_what_is_left_out(self):
        self.assertTrue(any("DC lines" in n for n in load("case_RTS_GMLC").notes))
        self.assertTrue(any("piecewise" in n for n in load("case30pwl").notes))

    def test_layout_gives_every_bus_its_own_place(self):
        for c in (case.nine_bus(), load("case118"), load("case_ACTIVSg2000")):
            xy = case.layout(c)
            self.assertEqual(len({tuple(p) for p in xy}), len(c.pd))


if __name__ == "__main__":
    warnings.simplefilter("error", RuntimeWarning)
    unittest.main()
