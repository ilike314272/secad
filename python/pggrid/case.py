"""Read MATPOWER case files, and turn them into studies for the engine and editor.

    python python/pggrid/case.py case39.m                                   # summary and power flow
    python python/pggrid/case.py case39.m --study ne39.pgstudy --ac         # a study the editor can open

Only the table data of a case file is read. Files that change their tables with code afterwards (such as the
distribution feeders in kW and ohms) are refused rather than misread. Case files have their own terms of use.
"""
import argparse
import dataclasses
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


@dataclass
class Case:
    """One array entry per bus, branch or generator. Buses are numbered from 0; `bus_id` has the original numbers."""
    name: str
    base_mva: float
    bus_id: np.ndarray
    type: np.ndarray       # 1 load bus, 2 generator bus, 3 reference
    pd: np.ndarray
    qd: np.ndarray
    gs: np.ndarray
    bs: np.ndarray
    vm: np.ndarray
    va: np.ndarray
    base_kv: np.ndarray
    from_bus: np.ndarray
    to_bus: np.ndarray
    r: np.ndarray
    x: np.ndarray
    b: np.ndarray
    ratio: np.ndarray      # 0 = no tap changer
    shift: np.ndarray
    rate: np.ndarray       # 0 = unrated
    branch_on: np.ndarray
    gen_bus: np.ndarray
    pg: np.ndarray
    qmin: np.ndarray
    qmax: np.ndarray
    vg: np.ndarray
    gen_on: np.ndarray
    pmin: np.ndarray
    pmax: np.ndarray
    cost2: np.ndarray      # cost per hour = cost2 p^2 + cost1 p + cost0
    cost1: np.ndarray
    cost0: np.ndarray
    fuel: list = field(default_factory=list)
    notes: list = field(default_factory=list)

    def replace(self, **changes):
        return dataclasses.replace(self, **changes)


def load(path):
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    text = re.sub(r"%[^\n]*", "", text)
    if m := re.search(r"^\s*mpc\.\w+\s*\(.*=", text, re.M):
        raise ValueError(f"{Path(path).name} changes its tables with code ({m[0].strip()[:60]}), which is not supported")
    tables = {}
    for name, body in re.findall(r"mpc\.(\w+)\s*=\s*\[(.*?)\]\s*;", text, re.S):
        rows = [r.replace(",", " ").split() for r in re.split(r"[;\n]", body) if r.strip()]
        if rows:
            width = max(map(len, rows))
            tables[name] = np.array([[float(v) for v in r] + [0.0] * (width - len(r)) for r in rows])
    base = re.search(r"mpc\.baseMVA\s*=\s*([\d.eE+-]+)", text)
    if not base or not {"bus", "gen", "branch"} <= tables.keys():
        raise ValueError(f"{Path(path).name} is not a MATPOWER version 2 case")
    bus, gen, branch, notes = tables["bus"], tables["gen"], tables["branch"], []
    fuels = re.search(r"mpc\.genfuel\s*=\s*\{(.*?)\}", text, re.S)
    fuel = re.findall(r"'([^']*)'", fuels[1]) if fuels else []
    if "dcline" in tables:
        notes.append(f"{len(tables['dcline'])} DC lines left out")
    ids = bus[:, 0].astype(int)
    keep = bus[:, 1] != 4  # isolated
    bus, ids = bus[keep], ids[keep]
    index = {int(b): i for i, b in enumerate(ids)}
    live = np.array([int(f) in index and int(t) in index for f, t in branch[:, :2]], bool)
    made = np.array([int(b) in index for b in gen[:, 0]], bool)
    at = lambda v: np.array([index[int(b)] for b in v], "i4")  # noqa: E731
    cost = np.zeros((len(gen), 3))
    if "gencost" in tables:
        for i, row in enumerate(tables["gencost"][:len(gen)]):
            n = int(row[3])
            if row[0] == 2:
                c = row[4:4 + n][-3:]
                cost[i, 3 - len(c):] = c
                if n > 3 and np.any(row[4:4 + n - 3]):
                    notes.append(f"generator {i + 1}: cost terms above the square left out")
            elif n > 1:
                x, y = row[4:4 + 2 * n:2], row[5:5 + 2 * n:2]
                cost[i, 1] = (y[-1] - y[0]) / (x[-1] - x[0])
                if "piecewise costs replaced by their average slope" not in notes:
                    notes.append("piecewise costs replaced by their average slope")
    if len(fuel) == len(gen):
        fuel = [f for f, m in zip(fuel, made) if m]
    gen, cost, branch = gen[made], cost[made], branch[live]
    on = (branch[:, 10] > 0).astype("u1")
    return Case(Path(path).stem, float(base[1]), ids, bus[:, 1].astype("i4"), *bus[:, 2:6].T, bus[:, 7], np.radians(bus[:, 8]), bus[:, 9],
                at(branch[:, 0]), at(branch[:, 1]), *branch[:, 2:5].T, branch[:, 8], np.radians(branch[:, 9]), np.where(np.isfinite(branch[:, 5]), branch[:, 5], 0), on,
                at(gen[:, 0]), gen[:, 1], gen[:, 4], gen[:, 3], gen[:, 5], (gen[:, 7] > 0).astype("u1"), gen[:, 9], gen[:, 8], *cost.T, fuel, notes)


def _case(name, bus, gen, branch):
    b, g, l = (np.array(t, "f8") for t in (bus, gen, branch))
    z, i4 = np.zeros, lambda v: v.astype("i4")  # noqa: E731
    n, m, k = len(b), len(l), len(g)
    return Case(name, 100.0, np.arange(1, n + 1), i4(b[:, 0]), b[:, 1], b[:, 2], z(n), z(n), np.ones(n), z(n), b[:, 3], i4(l[:, 0]) - 1, i4(l[:, 1]) - 1, l[:, 2], l[:, 3], l[:, 4], z(m), z(m),
                l[:, 5], np.ones(m, "u1"), i4(g[:, 0]) - 1, g[:, 1], g[:, 4], g[:, 5], g[:, 2], np.ones(k, "u1"), z(k), g[:, 3], z(k), g[:, 6], z(k))


def nine_bus():
    """The WSCC nine-bus textbook system (Anderson and Fouad). Costs and ratings are made up."""
    return _case("nine-bus", [(3, 0, 0, 16.5), (2, 0, 0, 18), (2, 0, 0, 13.8), (1, 0, 0, 230), (1, 125, 50, 230), (1, 90, 30, 230), (1, 0, 0, 230), (1, 100, 35, 230), (1, 0, 0, 230)],
                 [(1, 71.6, 1.04, 250, -300, 300, 20), (2, 163, 1.025, 300, -300, 300, 15), (3, 85, 1.025, 270, -300, 300, 30)],
                 [(1, 4, 0, 0.0576, 0, 250), (4, 5, 0.01, 0.085, 0.176, 250), (4, 6, 0.017, 0.092, 0.158, 250), (5, 7, 0.032, 0.161, 0.306, 250), (6, 9, 0.039, 0.17, 0.358, 150),
                  (7, 8, 0.0085, 0.072, 0.149, 250), (8, 9, 0.0119, 0.1008, 0.209, 150), (2, 7, 0, 0.0625, 0, 250), (3, 9, 0, 0.0586, 0, 300)])


#: Inertia constants H (s) and transient reactances of nine_bus() on 100 MVA, from the same source.
NINE_BUS_H, NINE_BUS_XD = np.array([23.64, 6.4, 3.01]), np.array([0.0608, 0.1198, 0.1813])


def rts79_units():
    """Capacities (MW) and forced outage rates of the 32 units of the 1979 IEEE Reliability Test System."""
    table = [(12, .02, 5), (20, .10, 4), (50, .01, 6), (76, .02, 4), (100, .04, 3), (155, .04, 4), (197, .05, 3), (350, .08, 1), (400, .12, 2)]
    return np.repeat([t[0] for t in table], [t[2] for t in table]), np.repeat([t[1] for t in table], [t[2] for t in table])


def rts79_daily_peaks(peak=2850.0):
    weeks = [86.2, 90, 87.8, 83.4, 88, 84.1, 83.2, 80.6, 74, 73.7, 71.5, 72.7, 70.4, 75, 72.1, 80, 75.4, 83.7, 87, 88, 85.6, 81.1, 90, 88.7, 89.6, 86.1, 75.5, 81.6, 80.1, 88, 72.2, 77.6, 80,
             72.9, 72.6, 70.5, 78, 69.5, 72.4, 72.4, 74.3, 74.4, 80, 88.1, 88.5, 90.9, 94, 89, 94.2, 97, 100, 95.2]
    return peak * np.outer(weeks, [93, 100, 98, 96, 94, 77, 75]).ravel() / 1e4


# --- drawing and studies --------------------------------------------------------------------------------------

def layout(c, spacing=9):
    """Diagram positions: distances along the network from a few landmark buses, flattened to two dimensions (pivot
    MDS), then moved to free places on a grid. Not a map."""
    n = len(c.pd)
    near = [[] for _ in range(n)]
    for f, t in zip(c.from_bus, c.to_bus):
        near[f].append(int(t)), near[t].append(int(f))
    distance, least, start = [], np.full(n, np.inf), int(np.argmax([len(v) for v in near]))
    for _ in range(min(n, 40)):
        d, queue = np.full(n, -1.0), [start]
        d[start] = 0
        for i in queue:
            for j in near[i]:
                if d[j] < 0:
                    d[j] = d[i] + 1
                    queue.append(j)
        d[d < 0] = d.max() + 3  # another island
        distance.append(d)
        least = np.minimum(least, d)
        start = int(np.argmax(least))
    a = np.array(distance).T ** 2
    a = a - a.mean(0) - a.mean(1, keepdims=True) + a.mean()
    axes = np.linalg.svd(a, full_matrices=False)[2][:2]
    xy = np.zeros((n, 2))
    xy[:, :len(axes)] = a @ axes.T
    xy *= np.sqrt(n) / np.maximum(1e-9, np.abs(xy).max(0)) * [0.75, 0.6]
    taken, out = set(), np.empty((n, 2))
    for i in np.argsort(-np.array([len(v) for v in near]), kind="stable"):
        cx, cy = np.rint(xy[i]).astype(int)
        for ring in range(n):
            cells = [(cx + dx, cy + dy) for dx in range(-ring, ring + 1) for dy in range(-ring, ring + 1) if max(abs(dx), abs(dy)) == ring and (cx + dx, cy + dy) not in taken]
            if cells:
                cell = min(cells, key=lambda p: (p[0] - xy[i, 0]) ** 2 + (p[1] - xy[i, 1]) ** 2)
                break
        taken.add(cell)
        out[i] = cell
    return out * [spacing, spacing + 5]


def to_study(c, ac=False, failures_per_year=0.0, repair_hours=48.0, line_failures_per_year=0.0, line_repair_hours=12.0, trip_loading=0.0):
    """A study of this network. Case files hold no failure data, so the rates are whatever you pass, the same for all."""
    from pgweb import study_pb2 as pb
    s = pb.Study(name=c.name[:80])
    xy = layout(c)
    for i in range(len(c.pd)):
        s.buses.add(id=i + 1, name=f"Bus {c.bus_id[i]}", x=xy[i, 0], y=xy[i, 1], base_kv=c.base_kv[i], shunt_mvar=c.bs[i])
    scale = 100 / c.base_mva  # impedances in a study are on 100 MVA
    for k in np.flatnonzero(c.branch_on):
        kind = pb.TRANSFORMER if c.ratio[k] or c.base_kv[c.from_bus[k]] != c.base_kv[c.to_bus[k]] else pb.LINE
        f, t = int(c.from_bus[k]) + 1, int(c.to_bus[k]) + 1
        b = s.branches.add(id=int(k) + 1, name=f"{'T' if kind else 'L'}{c.bus_id[f - 1]}-{c.bus_id[t - 1]}", kind=kind, from_bus=f, to_bus=t, reactance_pu=c.x[k] * scale or 1e-5,
                           resistance_pu=c.r[k] * scale, charging_pu=c.b[k] / scale, tap_ratio=c.ratio[k], phase_shift_deg=np.degrees(c.shift[k]), rating_mw=c.rate[k], trip_loading=trip_loading if c.rate[k] > 0 else 0)
        b.reliability.failures_per_year, b.reliability.repair_hours = line_failures_per_year, line_repair_hours
    used, demand = np.zeros(len(c.pd), int), c.pd + c.gs  # shunt losses become load
    for i in np.flatnonzero(c.gen_on):
        at = int(c.gen_bus[i])
        mw = max(0.0, c.pmax[i])
        g = s.generators.add(id=int(i) + 1, name=f"G{i + 1}" + (f" {c.fuel[i]}" if len(c.fuel) == len(c.pg) else ""), bus=at + 1, x=xy[at, 0] - 1 + 3 * used[at], y=xy[at, 1] - 5, capacity_mw=mw,
                             voltage_pu=c.vg[i], no_voltage_control=bool(c.type[at] == 1), min_mvar=max(-1e6, c.qmin[i]), max_mvar=min(1e6, c.qmax[i]), cost_per_mwh=max(0.0, c.cost1[i] + c.cost2[i] * mw))
        g.reliability.failures_per_year, g.reliability.repair_hours = failures_per_year, repair_hours
        used[at] += 1
    for i in np.flatnonzero((demand != 0) | (c.qd != 0)):
        if demand[i] < 0:  # generation entered as negative demand
            s.generators.add(id=len(c.pg) + int(i) + 1, name=f"Feed-in {c.bus_id[i]}", bus=int(i) + 1, x=xy[i, 0] - 1 + 3 * used[i], y=xy[i, 1] - 5, capacity_mw=-demand[i], no_voltage_control=True)
        s.loads.add(id=int(i) + 1, name=f"Load {c.bus_id[i]}", bus=int(i) + 1, x=xy[i, 0] + 1, y=xy[i, 1] + 5, demand_mw=max(0.0, demand[i]), demand_mvar=c.qd[i])
    s.targets.add(quantity=pb.UNSERVED_MW, threshold=1)
    s.run.scenarios, s.run.steps, s.run.hours_per_step, s.run.seed, s.run.ac = 2000, 24, 1, 1, ac
    return s


def main(argv=None):
    import pggrid
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("case", type=Path)
    p.add_argument("--study", type=Path, help="write a study file here")
    p.add_argument("--ac", action="store_true", help="the study computes voltages and losses")
    p.add_argument("--failures", type=float, default=0, help="failures per year of every generator")
    p.add_argument("--line-failures", type=float, default=0, help="failures per year of every line and transformer")
    p.add_argument("--trip", type=float, default=0, help="protection opens branches at this multiple of their rating; 0 = never")
    o = p.parse_args(argv)
    try:
        c = load(o.case)
    except (OSError, ValueError) as e:
        p.error(str(e))
    print(f"{c.name}: {len(c.pd)} buses, {len(c.x)} branches ({int((c.rate <= 0).sum())} unrated), {len(c.pg)} generators, {c.pd.sum():,.0f} MW load, {c.pmax[c.gen_on > 0].sum():,.0f} MW capacity")
    for note in c.notes:
        print("Note:", note)
    try:
        f = pggrid.ac_flow(c, enforce_q=True)
        print(f"AC flow: {f.bus_p.sum() - c.pd.sum():,.1f} MW losses, voltages {f.vm[f.vm > 0].min():.3f} to {f.vm.max():.3f} pu")
    except pggrid.GridError as e:
        print("AC flow:", e)
    if o.study:
        o.study.write_bytes(to_study(c, o.ac, o.failures, line_failures_per_year=o.line_failures, trip_loading=o.trip).SerializeToString(deterministic=True))
        print("Wrote", o.study)


if __name__ == "__main__":
    main()
