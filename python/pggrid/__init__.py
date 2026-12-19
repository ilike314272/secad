"""Power network analysis on the compiled pg-grid kernels. Arrays in, arrays out; needs only NumPy.

    from pggrid import case, ac_flow
    c = case.load("case14.m")
    r = ac_flow(c)              # r.vm, r.va, r.flow, ...

Powers are MW and MVAr, impedances per unit, angles radians. See libs/pg-grid/include/pggrid/pggrid.h.
"""
import ctypes
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
_ERRORS = {-1: "invalid input", -2: "not enough memory", -3: "the network matrix is singular", -4: "no solution found"}


class GridError(Exception):
    """`code` is a negative PGG_ERR value; -4 means no convergence, which can itself be the answer."""

    def __init__(self, code):
        super().__init__(_ERRORS.get(code, f"error {code}"))
        self.code = code


def _load():
    name = "pg_grid.dll" if sys.platform == "win32" else "pg_grid.so"
    override = os.environ.get("PG_GRID")
    found = [Path(override)] if override else [p / name for p in (ROOT / "build").glob("*/bin") if (p / name).exists()]
    if not found:
        raise FileNotFoundError("pg-grid is not built; run: cmake --preset clang && cmake --build --preset clang")
    return ctypes.CDLL(str(max(found, key=lambda p: p.stat().st_mtime)))


_lib = _load()
_d = ctypes.c_double
_P = ctypes.c_void_p


class _Case(ctypes.Structure):
    ARRAYS = [("type", "i4"), *((k, "f8") for k in ("pd", "qd", "gs", "bs")), ("from_bus", "i4"), ("to_bus", "i4"), *((k, "f8") for k in ("r", "x", "b", "ratio", "shift", "rate")),
              ("branch_on", "u1"), ("gen_bus", "i4"), *((k, "f8") for k in ("pg", "qmin", "qmax", "vg")), ("gen_on", "u1")]
    _fields_ = [("buses", ctypes.c_size_t), ("branches", ctypes.c_size_t), ("gens", ctypes.c_size_t), ("base_mva", _d), *((k, _P) for k, _ in ARRAYS)]


class _Machines(ctypes.Structure):
    ARRAYS = ("e", "delta", "m", "d", "pre_g", "pre_b", "fault_g", "fault_b", "post_g", "post_b")
    _fields_ = [("n", ctypes.c_size_t), *((k, _P) for k in ARRAYS)]


class _Conductor(ctypes.Structure):
    _fields_ = [(k, _d) for k in ("diameter_mm", "ohm_per_m_low", "ohm_per_m_high", "t_low", "t_high", "emissivity", "absorptivity", "elevation_m")]


def _f8(a):
    return np.ascontiguousarray(a, "f8")


def _call(name, *args):
    """Call a kernel. NumPy arrays go by address, floats as double, Python ints as size_t."""
    out = []
    for a in args:
        if isinstance(a, np.ndarray):
            out.append(a.ctypes.data_as(_P))
        elif isinstance(a, float):
            out.append(_d(a))
        elif isinstance(a, int):
            out.append(ctypes.c_size_t(a))
        else:
            out.append(a)
    code = getattr(_lib, name)(*out)
    if code < 0:
        raise GridError(code)
    return code


def _case(c):
    held = [np.ascontiguousarray(getattr(c, k), t) for k, t in _Case.ARRAYS]
    s = _Case(len(c.pd), len(c.x), len(c.pg), c.base_mva, *(a.ctypes.data_as(_P) for a in held))
    s.held = held  # keeps the arrays alive
    return s


def sparse_solve(ptr, col, val, b):
    """Solve A x = b for a square matrix in CSR form; b may hold several columns."""
    x = np.array(b, "f8", order="C")
    flat = x.reshape(len(x), -1)
    _call("pgg_sparse_solve", len(flat), np.ascontiguousarray(ptr, "i8"), np.ascontiguousarray(col, "i4"), _f8(val), flat.shape[1], flat)
    return x


# --- steady state ----------------------------------------------------------------------------------------

def dc_flow(c):
    """Angles and branch flows."""
    angle, flow = np.empty(len(c.pd)), np.empty(len(c.x))
    _call("pgg_dc_flow", ctypes.byref(_case(c)), angle, flow)
    return angle, flow


def ptdf(c):
    out = np.empty((len(c.x), len(c.pd)))
    _call("pgg_ptdf", ctypes.byref(_case(c)), out)
    return out


def lodf(c, outages):
    k = np.ascontiguousarray(outages, "i4")
    out = np.empty((len(c.x), len(k)))
    _call("pgg_lodf", ctypes.byref(_case(c)), len(k), k, out)
    return out


def n1(c):
    """Highest loading after each single branch outage, and the branch that has it. NaN and -2: the network splits."""
    loading, where = np.empty(len(c.x)), np.empty(len(c.x), "i4")
    _call("pgg_n1", ctypes.byref(_case(c)), loading, where)
    return loading, where


@dataclass
class Flow:
    vm: np.ndarray
    va: np.ndarray
    flow: np.ndarray    # branches x 4: P and Q entering at the from end, then at the to end
    bus_p: np.ndarray   # generation per bus, including the losses that reference buses cover
    bus_q: np.ndarray
    iterations: int


def ac_flow(c, enforce_q=False, tolerance=1e-8, flat=False):
    """Newton's method from the case's own voltages, or with `flat` from 1 pu and the angles of the DC flow."""
    vm, va = (np.ones(len(c.pd)), dc_flow(c)[0]) if flat else (np.array(c.vm, "f8"), np.array(c.va, "f8"))
    flow, p, q = np.empty((len(c.x), 4)), np.empty(len(c.pd)), np.empty(len(c.pd))
    n = _call("pgg_ac_flow", ctypes.byref(_case(c)), ctypes.c_int(enforce_q), float(tolerance), vm, va, flow, p, q)
    return Flow(vm, va, flow, p, q, n)


def ac_flow_many(c, pd=None, qd=None, pg=None, gen_on=None, branch_on=None, tolerance=1e-8):
    """AC flows of many variants of one case with reactive limits, eight at a time: several times faster than a loop.

    Every argument is one row per variant, or None to keep the case's values. Returns vm, va (NaN without a solution) and the
    number of Newton steps per variant (negative without a solution)."""
    given = {"pd": (pd, len(c.pd), "f8"), "qd": (qd, len(c.pd), "f8"), "pg": (pg, len(c.pg), "f8"), "gen_on": (gen_on, len(c.pg), "u1"), "branch_on": (branch_on, len(c.x), "u1")}
    rows = {k: np.ascontiguousarray(a, t) for k, (a, _, t) in given.items() if a is not None}
    count = len(next(iter(rows.values()))) if rows else 1
    for k, a in rows.items():
        if a.shape != (count, given[k][1]):
            raise ValueError(f"{k} must have the shape {(count, given[k][1])}, not {a.shape}")
    vm, va = np.ones((count, len(c.pd))), np.tile(dc_flow(c)[0], (count, 1))
    steps = np.empty(count, "i4")
    _call("pgg_ac_flow_many", ctypes.byref(_case(c)), count, *(rows.get(k) for k in given), float(tolerance), vm, va, steps)
    return vm, va, steps


def loading_margin(c, enforce_q=False, t_max=10.0, accuracy=1e-5):
    """How far all loads and generation can grow together before no voltage solution exists (0.3 = 30%)."""
    out = _d()
    _call("pgg_loading_margin", ctypes.byref(_case(c)), ctypes.c_int(enforce_q), float(t_max), float(accuracy), ctypes.byref(out))
    return out.value


# --- optimization -------------------------------------------------------------------------------------------

def qp(q, c, a, b, lo, hi):
    """minimize sum(q x^2 / 2 + c x) with A x = b, lo <= x <= hi. `a` is (row, col, value) triplets. Returns x and d cost / d b."""
    n, m = len(c), len(b)
    row, col, val = (np.asarray(v) for v in a)
    order = np.lexsort((col, row))
    row, col, val = row[order], col[order], val[order]
    first = np.ones(len(row), bool)
    first[1:] = (row[1:] != row[:-1]) | (col[1:] != col[:-1])  # add repeated entries together
    val = np.add.reduceat(val, np.flatnonzero(first)) if len(val) else val
    ptr = np.concatenate([[0], np.cumsum(np.bincount(row[first], minlength=m))])
    x, price = np.empty(n), np.empty(m)
    _call("pgg_qp", n, m, _f8(q), _f8(c), ptr.astype("i8"), col[first].astype("i4"), _f8(val), _f8(b), _f8(lo), _f8(hi), x, price)
    return x, price


@dataclass
class Dispatch:
    cost: float
    pg: np.ndarray       # hours x generators
    shed: np.ndarray     # hours x buses
    flow: np.ndarray     # hours x branches
    price: np.ndarray    # hours x buses: cost of one more MWh there
    stored: np.ndarray   # hours x storage units, at the end of each hour


def dispatch(c, scale=(1.0,), available=None, ramp=None, storage=None, voll=10_000.0, network=True):
    """Cheapest operation over consecutive hours, with line ratings (DC) and load shedding at `voll` per MWh.

    scale: demand multiplier per hour. available: hours x generators, capacity factors. ramp: MW per hour per
    generator. storage: list of dicts with bus, mw, mwh, efficiency (one way) and start (MWh). Units are never
    switched off, so minimum outputs always apply when pmin > 0; on/off decisions are not modelled.
    """
    hours, nb, on, live = len(scale), len(c.pd), np.flatnonzero(c.gen_on), np.flatnonzero(c.branch_on)
    storage = storage or []
    ng, nl, ns = len(on), len(live) if network else 0, len(storage)
    sizes = {"pg": ng, "shed": nb, "flow": nl, "angle": nb if network else 0, "charge": ns, "give": ns, "level": ns}
    at, width = {}, 0
    for k, v in sizes.items():
        at[k], width = width, width + v
    per_hour = (nb if network else 1) + nl + ns
    ramps = hours - 1 if ramp is not None else 0
    n, m = width * hours + ng * ramps, per_hour * hours + ng * ramps
    q, cost, lo, hi, rhs = np.zeros(n), np.zeros(n), np.full(n, -np.inf), np.full(n, np.inf), np.zeros(m)
    R, C, V = [], [], []

    def put(r, k, v):
        r, k, v = np.broadcast_arrays(r, k, np.asarray(v, "f8"))
        R.append(r.ravel()), C.append(k.ravel()), V.append(v.ravel())

    tap = np.where(c.ratio == 0, 1, c.ratio)[live]
    y = c.base_mva / (np.where(c.x == 0, 1e-5, c.x)[live] * tap)
    reference = np.flatnonzero(c.type == 3)[:1]
    where = (lambda b: np.asarray(b)) if network else (lambda b: np.zeros(len(b), int))
    for h in range(hours):
        v = {k: width * h + a for k, a in at.items()}
        e = per_hour * h
        g, s = v["pg"] + np.arange(ng), v["shed"] + np.arange(nb)
        top = c.pmax[on] * (1 if available is None else np.asarray(available)[h][on])
        q[g], cost[g], lo[g], hi[g] = 2 * c.cost2[on], c.cost1[on], np.minimum(c.pmin[on], top), top
        demand = c.pd * scale[h] + c.gs
        cost[s], lo[s], hi[s] = voll, 0, np.maximum(0, c.pd * scale[h])
        put(e + where(c.gen_bus[on]), g, 1)
        put(e + where(np.arange(nb)), s, 1)
        np.add.at(rhs, e + where(np.arange(nb)), demand)
        if network:
            f, a, row = v["flow"] + np.arange(nl), v["angle"], e + nb + np.arange(nl)
            limit = np.where(c.rate[live] > 0, c.rate[live], np.inf)
            lo[f], hi[f] = -limit, limit
            put(e + c.from_bus[live], f, -1), put(e + c.to_bus[live], f, 1)
            put(row, f, 1), put(row, a + c.from_bus[live], -y), put(row, a + c.to_bus[live], y)
            rhs[row] = -y * c.shift[live]
            lo[a + reference] = hi[a + reference] = 0
        for i, u in enumerate(storage):
            charge, give, level, row = v["charge"] + i, v["give"] + i, v["level"] + i, e + per_hour - ns + i
            lo[[charge, give, level]], hi[[charge, give]], hi[level] = 0, u["mw"], u["mwh"]
            cost[[charge, give]] = 1e-4  # no pointless cycling
            put(e + where([u["bus"]]), charge, -1), put(e + where([u["bus"]]), give, 1)
            put(row, level, 1), put(row, charge, -u["efficiency"]), put(row, give, 1 / u["efficiency"])
            if h:
                put(row, level - width, -1)
            else:
                rhs[row] = u["start"]
        if h and ramp is not None:
            row, step = per_hour * hours + ng * (h - 1) + np.arange(ng), width * hours + ng * (h - 1) + np.arange(ng)
            put(row, g, 1), put(row, g - width, -1), put(row, step, -1)
            lo[step], hi[step] = -np.asarray(ramp)[on], np.asarray(ramp)[on]
    x, price = qp(q, cost, (np.concatenate(R), np.concatenate(C), np.concatenate(V)), rhs, lo, hi)
    table = x[:width * hours].reshape(hours, width)
    pg, flow = np.zeros((hours, len(c.pg))), np.zeros((hours, len(c.x)))
    pg[:, on] = table[:, :ng]
    if network:
        flow[:, live] = table[:, at["flow"]:at["flow"] + nl]
    prices = price[:per_hour * hours].reshape(hours, per_hour)
    shed = table[:, at["shed"]:at["shed"] + nb]
    total = (c.cost2 * pg ** 2 + c.cost1 * pg + c.cost0 * c.gen_on).sum() + voll * shed.sum()
    return Dispatch(float(total), pg, shed, flow, prices[:, :nb] if network else np.repeat(prices[:, :1], nb, 1), table[:, at["level"]:])


# --- stability -------------------------------------------------------------------------------------------------

class Machines:
    """Classical machines of a solved case, for one fault. h in seconds on base_mva, xd per unit on base_mva."""

    def __init__(self, c, flow, h, xd, damping=0.0, fault_bus=-1, open_branch=-1, hz=60.0):
        on = np.flatnonzero(c.gen_on)
        share = np.zeros(len(c.pg))  # generation at a bus is split in proportion to machine size
        size = np.maximum(c.pmax, 1e-6) * c.gen_on
        for b in np.unique(c.gen_bus[on]):
            at = (c.gen_bus == b) & (c.gen_on > 0)
            share[at] = size[at] / size[at].sum()
        p, q = flow.bus_p[c.gen_bus] * share, flow.bus_q[c.gen_bus] * share
        n, s, xd = len(on), _case(c), _f8(np.broadcast_to(xd, len(c.pg)))
        self.n = n
        self.e, self.delta = np.empty(n), np.empty(n)
        for name, fault, opened in (("pre", -1, -1), ("fault", fault_bus, -1), ("post", -1, open_branch)):
            g, b = np.empty((n, n)), np.empty((n, n))
            _call("pgg_reduce", ctypes.byref(s), _f8(flow.vm), _f8(flow.va), _f8(p), _f8(q), xd, ctypes.c_int32(fault), ctypes.c_int32(opened), g, b, self.e, self.delta)
            setattr(self, name + "_g", g), setattr(self, name + "_b", b)
        self.m = _f8(np.broadcast_to(h, len(c.pg))[on] / (np.pi * hz))
        self.d = _f8(np.broadcast_to(damping, len(c.pg))[on])

    def _ref(self):
        s = _Machines(self.n, *(getattr(self, k).ctypes.data_as(_P) for k in _Machines.ARRAYS))
        return ctypes.byref(s)

    def swing(self, clearing, horizon=5.0):
        t = _f8(np.atleast_1d(clearing))
        stable, spread = np.empty(len(t), "u1"), np.empty(len(t))
        _call("pgg_swing", self._ref(), len(t), t, float(horizon), stable, spread)
        return stable.astype(bool), spread

    def critical_clearing(self, t_max=2.0, horizon=5.0, accuracy=1e-4):
        out = _d()
        _call("pgg_critical_clearing", self._ref(), float(t_max), float(horizon), float(accuracy), ctypes.byref(out))
        return out.value

    def energy_clearing(self, t_max=2.0):
        """Clearing time and critical energy from the energy function."""
        t, h = _d(), _d()
        _call("pgg_energy_clearing", self._ref(), float(t_max), ctypes.byref(t), ctypes.byref(h))
        return t.value, h.value

    def energy(self, delta, omega):
        delta, omega = _f8(delta), _f8(omega)
        out = np.empty(delta.shape[1])
        _lib.pgg_energy(self._ref(), ctypes.c_size_t(len(out)), delta.ctypes.data_as(_P), omega.ctypes.data_as(_P), out.ctypes.data_as(_P))
        return out

    def modes(self):
        out = np.empty(self.n - 1)
        _call("pgg_modes", self._ref(), out)
        return out


def frequency(loss, h, reserve, damping=1.0, droop=0.05, lag=8.0, shedding=(), horizon=60.0, hz=60.0):
    """Lowest frequency (Hz) and load shed (pu) after losing `loss` pu. shedding: (frequency in Hz, share of load) pairs."""
    loss, h, reserve = (_f8(a) for a in np.broadcast_arrays(np.atleast_1d(loss), h, reserve))
    stages = sorted(shedding, reverse=True)
    trip, shed = _f8([f / hz - 1 for f, _ in stages]), _f8([s for _, s in stages])
    nadir, cut = np.empty(len(loss)), np.empty(len(loss))
    _call("pgg_frequency", len(loss), loss, h, reserve, float(damping), float(droop), float(lag), len(stages), trip, shed, float(horizon), nadir, cut)
    return hz * (1 + nadir), cut


# --- weather and adequacy ------------------------------------------------------------------------------------------

#: 795 kcmil 26/7 ACSR "Drake", a common transmission conductor.
DRAKE = dict(diameter_mm=28.14, ohm_per_m_low=7.283e-5, ohm_per_m_high=8.688e-5, t_low=25, t_high=75, emissivity=0.8, absorptivity=0.8, elevation_m=0)


def line_rating(ambient, wind, wind_angle=90.0, solar=0.0, limit=75.0, conductor=DRAKE):
    """Current limit in A of an overhead line from air temperature (°C), wind (m/s) and sun (W/m²)."""
    arrays = [_f8(a) for a in np.broadcast_arrays(np.atleast_1d(ambient), wind, wind_angle, solar)]
    out = np.empty(len(arrays[0]))
    _lib.pgg_line_rating(ctypes.c_size_t(len(out)), ctypes.byref(_Conductor(**conductor)), _d(limit), *(a.ctypes.data_as(_P) for a in arrays), out.ctypes.data_as(_P))
    return out


def outage_table(mw, unavailability, step=1.0):
    """P(capacity on outage = k steps) for independent units; capacities are rounded to whole steps."""
    k = np.rint(np.asarray(mw) / step).astype("i4")
    p = np.empty(int(k.sum()) + 1)
    _call("pgg_outage_table", len(k), k, _f8(unavailability), len(p), p)
    return p


def adequacy(mw, unavailability, load, step=1.0):
    """Expected hours of shortage (LOLE) and unserved MWh (EUE) over an hourly load, and the hourly probabilities."""
    p, load = outage_table(mw, unavailability, step), _f8(load) / step
    lolp, short = np.empty(len(load)), np.empty(len(load))
    _lib.pgg_adequacy(ctypes.c_size_t(len(p)), p.ctypes.data_as(_P), _d(len(p) - 1), ctypes.c_size_t(len(load)), load.ctypes.data_as(_P), lolp.ctypes.data_as(_P), short.ctypes.data_as(_P))
    return float(lolp.sum()), float(short.sum() * step), lolp


def capacity_credit(mw, unavailability, load, output, step=1.0):
    """Extra load (MW, every hour) that a resource with this hourly output can carry at unchanged LOLE (ELCC)."""
    target = adequacy(mw, unavailability, load, step)[0]
    low, high = 0.0, float(np.max(output))
    while high - low > 0.01 * step:
        middle = (low + high) / 2
        if adequacy(mw, unavailability, np.asarray(load) - output + middle, step)[0] <= target:
            low = middle
        else:
            high = middle
    return low
