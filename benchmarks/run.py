"""Measure the kernels, network analysis, model fitting, engine, web server and database. Close other programs first.

    python benchmarks/run.py                          # everything
    python benchmarks/run.py engine server            # some of it
    python benchmarks/run.py --save build/bench.json  # keep the numbers, with machine details
"""
import argparse
import asyncio
import json
import multiprocessing
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "python"))


def show(name, value, unit):
    print(f"  {name:<52}{value:>12,.4g} {unit}", flush=True)
    RESULTS.append({"name": name, "value": value, "unit": unit})


RESULTS = []


def math_kernels():
    name = "pgm_bench.exe" if sys.platform == "win32" else "pgm_bench"
    found = sorted((ROOT / "build").glob(f"*/libs/pg-math/{name}"), key=lambda p: p.stat().st_mtime)
    if not found:
        return print("  not built: cmake --preset clang && cmake --build --preset clang")
    text = subprocess.run([found[-1]], capture_output=True, text=True, check=True).stdout
    print(text)
    RESULTS.append({"name": "pgm_bench", "text": text})


def best(f, at_least=0.3):
    """Shortest time of several runs, in ms."""
    times = []
    while sum(times) < at_least or len(times) < 3:
        start = time.perf_counter()
        f()
        times.append(time.perf_counter() - start)
    return min(times) * 1e3


def network():
    import common
    import numpy as np
    import pggrid as pg
    from pggrid import case
    for name in ("case118", "case_ACTIVSg2000", "case_ACTIVSg25k"):
        path = common.case_file(name)
        if not path:
            print(f"  {name}.m is not available; set PG_CASES")
            continue
        c = case.load(path)
        buses = f"{len(c.pd):,} buses"
        show(f"{buses}: AC power flow from a flat start", best(lambda: pg.ac_flow(c, flat=True)), "ms")
        show(f"{buses}: DC power flow", best(lambda: pg.dc_flow(c)), "ms")
        if len(c.pd) < 10_000:
            show(f"{buses}: every single outage (DC)", best(lambda: pg.n1(c)), "ms")
            show(f"{buses}: cheapest dispatch within line limits", best(lambda: pg.dispatch(c)), "ms")
    c = case.nine_bus()
    m = pg.Machines(c, pg.ac_flow(c), case.NINE_BUS_H, case.NINE_BUS_XD, fault_bus=6, open_branch=3)
    show("9 buses: critical clearing time by simulation", best(m.critical_clearing), "ms")
    show("9 buses: the same from the energy function", best(m.energy_clearing), "ms")
    mw, q = case.rts79_units()
    show("32 units: loss of load over 8,760 hours", best(lambda: pg.adequacy(mw, q, np.full(8760, 2500.0))), "ms")


def probability():
    import numpy as np
    import pgprob as pp
    rng = np.random.default_rng(1)
    hours = np.arange(8760.0 * 5)
    z = np.empty(len(hours))
    z[0] = 0
    e = rng.standard_normal(len(hours)) * np.sqrt(1 - 0.95 ** 2)
    for i in range(1, len(z)):
        z[i] = 0.95 * z[i - 1] + e[i]
    wind = pp.Dist("weibull", 0, 8, 2).from_normal(z)
    show("5 years of hourly data: normal driver", best(lambda: pp.fit_driver(hours, wind, check=False)), "ms")
    show("5 years of hourly data: best of all distributions", best(lambda: pp.fit_driver(hours, wind, "auto", check=False)), "ms")
    unit, days = np.repeat(np.arange(200), 500), np.tile(np.arange(500.0), 200)
    wear = (0.05 * days + rng.standard_normal(len(days)) * 0.1 + np.cumsum(rng.standard_normal((200, 500)) * 0.1, 1).ravel())
    show("wear of 200 units, 500 readings each, by unit", best(lambda: pp.fit_fleet(days, wear, unit)), "ms")
    t = np.linspace(1, 5000, 10_000)
    show("first-passage probability at 10,000 times", best(lambda: pp.first_passage(5, 0.01, 0.1, t, 0.002)), "ms")
    load, strength = pp.Dist("gumbel", 80, 6), pp.Dist("lognormal", 0, 170, 0.08)
    g = lambda u: strength.from_normal(u[:, 1]) - load.from_normal(u[:, 0])
    show("rare failure by FORM", best(lambda: pp.form(g, 2)), "ms")
    show("the same by subset simulation", best(lambda: pp.subset(g, 2)), "ms")


def learning():
    import numpy as np
    import pgprob as pp
    from pgprob import hazard, learn, stress
    rng = np.random.default_rng(1)
    at, x, u = 0, 0.0, np.empty(10_000)
    for i in range(len(u)):
        at = at if rng.random() < (0.8, 0.93)[at] else 1 - at
        x = (-1.3, 0.4)[at] + 0.4 * (x - (-1.3, 0.4)[at]) + 0.5 * rng.standard_normal()
        u[i] = x
    show("10,000 days: fit 2 regimes", best(lambda: stress.fit_regimes(u, 2)), "ms")
    show("10,000 days: fit GARCH", best(lambda: stress.fit_garch(u)), "ms")
    two = stress.fit_regimes(u, 2)
    show("the same 2 regimes: 4 chains of 600 steps", best(lambda: stress.sample_regimes(u, two)) / 1e3, "s")
    rows, groups = 50_000, 50
    group, a, b = np.repeat(np.arange(groups), rows // groups), rng.standard_normal(rows), rng.standard_normal(rows)
    y = rng.poisson(np.exp(-1 + 0.2 * a + (0.1 + 0.1 * rng.standard_normal(groups)[group]) * b) * rng.gamma(2, 0.5, rows)).astype(float)
    show("50,000 rows in 50 groups: 4 chains of 800 steps", best(lambda: hazard.fit_hazard(y, np.ones(rows), group, a[:, None], np.stack([np.ones(rows), b], 1))) / 1e3, "s")
    logp = lambda q: (-0.5 * float(q @ q), -q)
    show("Python function, 10 parameters: 4 chains of 1,000 steps", best(lambda: learn.sample(logp, np.zeros(10))) / 1e3, "s")
    features = np.stack([a, b], 1)
    show("50,000 rows: 5 networks, 10 epochs", best(lambda: learn.Net(epochs=10).fit(features, y)) / 1e3, "s")
    f = lambda t, y: -0.5 * y
    show("SDE: 10,000 paths of 1,000 steps", best(lambda: learn.sde(f, lambda t, y: 0.3 * np.ones_like(y), np.zeros(10_000), 1000, 0.01)), "ms")


def engine():
    import common
    from pgweb import engine as e
    cores = os.cpu_count()
    # Enough scenarios that every thread has plenty of work.
    for study, blocks, steps in ((common.nine_bus(), 400, 48), (common.grid(10), 200, 12), (common.grid(20), 200, 6)):
        study.run.scenarios, study.run.steps = 512 * blocks, steps
        base = None
        for threads in sorted({1, 4, 8, cores}):
            best = min(e.run(study, threads).elapsed_seconds for _ in range(2))
            base = base or best
            work = study.run.scenarios * study.run.steps
            show(f"{len(study.buses)} buses, {threads} threads: scenario-steps", work / best / 1e6, f"million/s  ({base / best:.1f}x one thread)")
        study.run.ac, study.run.scenarios = True, 512 * blocks // 50
        best = min(e.run(study).elapsed_seconds for _ in range(2))
        show(f"{len(study.buses)} buses, {cores} threads, with voltages", study.run.scenarios * study.run.steps / best / 1e6, "million/s")
    from pgweb import study_pb2 as pb
    study = pb.Study.FromString((ROOT / "apps/web/examples/kentucky.pgstudy").read_bytes())
    study.run.scenarios = 1_000_000
    for name in ("regimes and uncertain numbers", "uncertain numbers as exact", "one process instead of regimes"):
        if name.startswith("uncertain"):
            for o in (*study.drivers, *(g.reliability for g in study.generators), *(x for g in study.generators for x in g.reliability.effects), *(x for d in study.loads for x in d.demand_effects)):
                o.uncertain = 0
            del study.uncertain[:]
        if name.startswith("one"):
            del study.regimes[:]
            study.regime_hours = 0
            for d in study.drivers:
                del d.regimes[:]
            study.drivers[0].sigma, study.drivers[0].reversion_hours = 6, 50
        show(f"Kentucky, {cores} threads: {name}", study.run.scenarios * study.run.steps / min(e.run(study).elapsed_seconds for _ in range(3)) / 1e6, "million/s")


# --- web server ---------------------------------------------------------------------------------------

class Client(asyncio.Protocol):
    """Sends the next request as soon as the last answer is complete."""

    def __init__(self, request, size, latencies):
        self.request, self.size, self.latencies, self.got = request, size, latencies, 0

    def connection_made(self, transport):
        self.transport = transport
        self.send()

    def send(self):
        self.got, self.start = 0, time.perf_counter()
        self.transport.write(self.request)

    def data_received(self, data):
        self.got += len(data)
        if self.got >= self.size:
            self.latencies.append(time.perf_counter() - self.start)
            self.send()


def client_process(port, request, size, connections, seconds, queue):
    async def go():
        latencies = []
        loop = asyncio.get_running_loop()
        made = [await loop.create_connection(lambda: Client(request, size, latencies), "127.0.0.1", port) for _ in range(connections)]
        latencies.clear()
        start = time.perf_counter()
        await asyncio.sleep(seconds)
        elapsed = time.perf_counter() - start
        count = len(latencies)
        for t, _ in made:
            t.abort()
        return count / elapsed, sorted(latencies)[::max(1, count // 2000)]
    queue.put(asyncio.run(go()))


def load(port, request, connections=32, processes=4, seconds=4):
    import socket
    with socket.create_connection(("127.0.0.1", port)) as s:  # learn the exact size of the answer
        s.sendall(request)
        data = s.recv(1 << 20)
        head, _, body = data.partition(b"\r\n\r\n")
        assert head.startswith(b"HTTP/1.1 200"), head
        length = int(next(h for h in head.split(b"\r\n") if h.lower().startswith(b"content-length")).split(b":")[1])
        size = len(head) + 4 + length
        while len(data) < size:
            data += s.recv(1 << 20)
    context = multiprocessing.get_context("spawn")
    queue = context.Queue()
    pool = [context.Process(target=client_process, args=(port, request, size, connections // processes, seconds, queue)) for _ in range(processes)]
    [p.start() for p in pool]
    parts = [queue.get(timeout=seconds + 60) for _ in pool]
    [p.join() for p in pool]
    latencies = sorted(x for _, part in parts for x in part)
    return sum(r for r, _ in parts), latencies[len(latencies) // 2], latencies[int(len(latencies) * 0.99)]


def server():
    import http.client
    import socket
    import tempfile

    import common
    study = common.nine_bus()
    study.run.scenarios, study.run.steps = 512, 1
    body = study.SerializeToString()
    get = "GET {} HTTP/1.1\r\nHost: localhost\r\nAccept-Encoding: gzip\r\n\r\n"
    run = b"POST /api/run HTTP/1.1\r\nHost: localhost\r\nContent-Type: application/x-protobuf\r\nContent-Length: %d\r\n\r\n" % len(body) + body
    for workers in (1, 4):
        with socket.create_server(("127.0.0.1", 0)) as s:
            port = s.getsockname()[1]
        with tempfile.TemporaryDirectory() as folder:
            p = subprocess.Popen([sys.executable, str(ROOT / "python/pgweb/server.py"), "--port", str(port), "--workers", str(workers), "--studies", folder], stdout=subprocess.DEVNULL)
            try:
                for _ in range(200):
                    try:
                        c = http.client.HTTPConnection("127.0.0.1", port, timeout=5)
                        c.request("GET", "/healthz")
                        c.getresponse().read()
                        break
                    except OSError:
                        time.sleep(0.05)
                    finally:
                        c.close()
                for name, request in (("small file (icon.svg)", get.format("/icon.svg").encode()), ("largest file (main.js, gzip)", get.format("/main.js").encode())):
                    rate, middle, slow = load(port, request)
                    show(f"{workers} workers, {name}", rate, f"requests/s  (median {middle * 1e3:.2f} ms, 99% under {slow * 1e3:.2f} ms)")
                if workers == 1:
                    start, n = time.perf_counter(), 0
                    with socket.create_connection(("127.0.0.1", port)) as s:
                        while time.perf_counter() - start < 2:
                            s.sendall(run)
                            s.recv(1 << 20)
                            n += 1
                    show("small study, request to answer", (time.perf_counter() - start) / n * 1e3, "ms")
            finally:
                p.terminate()
                p.wait()


# --- database --------------------------------------------------------------------------------------------

def database():
    import faiss
    import numpy as np
    from pgdb import search
    if not (search.ROOT / "data/ml/grid.duckdb").exists():
        return print("  not built: python python/pgdb/build.py")
    for name in ("states", "unit_days"):
        for mode in ("disk", "ram"):
            start = time.perf_counter()
            with search.Analogs(name, mode=mode) as a:
                show(f"{name}, {mode}: open", (time.perf_counter() - start) * 1e3, "ms")
                first, count = a.meta["first"]["validation"], a.meta["rows"]["validation"]
                q = np.array(a.vectors[first + np.sort(np.random.default_rng(0).choice(count, 500, replace=False))])
                a.search(q[:50], 100)
                start = time.perf_counter()
                for x in q[:200]:
                    a.search(x[None], 100)
                show(f"{name}, {mode}: one query, 100 neighbours", (time.perf_counter() - start) / 200 * 1e3, "ms")
                start = time.perf_counter()
                _, got = a.search(q, 100)
                show(f"{name}, {mode}: 500 queries at once", 500 / (time.perf_counter() - start), "queries/s")
                if mode == "ram" and not a.exact:
                    _, true = faiss.knn(q, np.asarray(a.vectors[:a.meta["rows"]["train"]]), 100)
                    show(f"{name}: share of true neighbours found", np.mean([len(set(g) & set(t)) / 100 for g, t in zip(got, true)]), "")
    quality(search, np)


def quality(search, np):
    """Do similar days predict trips? Compared on validation days with each state's training rate for the month."""
    with search.Analogs("states", mode="ram") as a:
        keys = a.rows("split IN ('train', 'validation')", [])
        state, month, split = keys["state"].to_numpy(zero_copy_only=False), np.array([d.month for d in keys["date"].to_pylist()]), keys["split"].to_numpy(zero_copy_only=False)
        n, events = (np.array(a.outcomes[keys["row"].to_numpy()]).T).astype("f8")
        rate = {}
        for s in np.unique(state):
            here = (state == s) & (split == "train")
            whole = events[here].sum() / max(1, n[here].sum())
            for m in range(1, 13):
                w = here & (month == m)
                rate[s, m] = (events[w].sum() + 50 * whole) / (n[w].sum() + 50)
        pick = np.flatnonzero(split == "validation")
        usual = np.array([rate[s, m] for s, m in zip(state[pick], month[pick])])
        overall = np.full(len(pick), events[split == "train"].sum() / n[split == "train"].sum())
        _, near = a.search(np.asarray(a.vectors[keys["row"].to_numpy()[pick]]), 500)
        out = a.outcomes[near].astype("f8")
        analog = (out[:, :, 1].sum(1) + 1e-3) / (out[:, :, 0].sum(1) + 1e-2)

        def loss(p):
            p = np.clip(p, 1e-4, 1 - 1e-4)
            return -(events[pick] * np.log(p) + (n[pick] - events[pick]) * np.log1p(-p)).sum() / n[pick].sum()
        base = loss(overall)
        for name, p in (("state and month average", usual), ("similar weather, any state", analog)):
            show(f"validation gain over one fixed rate: {name}", (1 - loss(p) / base) * 100, "% lower log loss")


def main():
    parts = {"math": math_kernels, "network": network, "probability": probability, "learning": learning, "engine": engine, "server": server, "database": database}
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("parts", nargs="*", metavar="PART", help=f"any of: {', '.join(parts)}")
    p.add_argument("--save", type=Path)
    o = p.parse_args()
    if unknown := set(o.parts) - set(parts):
        p.error(f"unknown part: {', '.join(unknown)}")
    for name, f in parts.items():
        if not o.parts or name in o.parts:
            print(name)
            f()
    if o.save:
        o.save.parent.mkdir(parents=True, exist_ok=True)
        o.save.write_text(json.dumps({"time": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "system": platform.platform(), "processor": platform.processor(), "cores": os.cpu_count(),
                                      "python": platform.python_version(), "results": RESULTS}, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
