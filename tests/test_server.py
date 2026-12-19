"""The web server over real sockets: normal use, hostile input, and several requests at once."""
import math
import asyncio
import gzip
import http.client
import socket
import tempfile
import threading
import time
import unittest

import common
import numpy as np
from pgweb import server, study_pb2 as pb

PROTOBUF = {"Content-Type": "application/x-protobuf"}


class Running:
    """A server on a free port in a background thread."""

    def __init__(self, *argv):
        self.folder = tempfile.TemporaryDirectory()
        self.options = server.parse_options(["--studies", self.folder.name, "--port", "0", *argv])
        started = threading.Event()

        def go():
            async def main():
                self.loop, self.stop = asyncio.get_running_loop(), asyncio.Event()
                await server.serve(self.options, server.listener("127.0.0.1", 0, False), lambda port: (setattr(self, "port", port), started.set()), self.stop)
            asyncio.run(main())
        self.thread = threading.Thread(target=go, daemon=True)
        self.thread.start()
        if not started.wait(20):
            raise RuntimeError("the server did not start")

    def close(self):
        self.loop.call_soon_threadsafe(self.stop.set)
        self.thread.join(20)
        self.folder.cleanup()


class Server(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.server = Running()
        cls.addClassCleanup(cls.server.close)

    def ask(self, method, path, body=None, headers=None):
        c = http.client.HTTPConnection("127.0.0.1", self.server.port, timeout=60)
        try:
            c.request(method, path, body, headers or {})
            r = c.getresponse()
            return r.status, r.read(), r.headers
        finally:
            c.close()

    def raw(self, data, parts=1):
        """Send bytes, perhaps in pieces, and read until the server closes or goes quiet."""
        with socket.create_connection(("127.0.0.1", self.server.port), timeout=10) as s:
            size = max(1, len(data) // parts)
            for i in range(0, len(data), size):
                s.sendall(data[i:i + size])
                if parts > 1:
                    time.sleep(0.002)
            s.settimeout(0.5)
            out = b""
            try:
                while chunk := s.recv(65536):
                    out += chunk
            except TimeoutError:
                pass
            return out

    def test_files(self):
        status, body, headers = self.ask("GET", "/")
        self.assertEqual(status, 200)
        self.assertIn(b"<canvas", body)
        self.assertIn("default-src 'self'", headers["Content-Security-Policy"])
        status, packed, h = self.ask("GET", "/", headers={"Accept-Encoding": "gzip"})
        self.assertEqual((h["Content-Encoding"], gzip.decompress(packed)), ("gzip", body))
        self.assertEqual(self.ask("GET", "/", headers={"If-None-Match": headers["ETag"]})[:2], (304, b""))
        status, body, h = self.ask("HEAD", "/")
        self.assertEqual((status, body, h["Content-Length"]), (200, b"", headers["Content-Length"]))
        for path in ("/missing", "/../python/pgweb/server.py", "/%2e%2e/README.md", "/..%5cREADME.md", "/index.html/"):
            self.assertEqual(self.ask("GET", path)[0], 404, path)
        self.assertEqual(self.ask("POST", "/", b"")[0], 405)

    def test_run(self):
        s = common.nine_bus()
        s.run.scenarios = 2000
        status, body, _ = self.ask("POST", "/api/run", s.SerializeToString(), PROTOBUF)
        self.assertEqual(status, 200)
        r = pb.Result.FromString(body)
        self.assertEqual((r.scenarios, len(r.branches)), (2000, 9))
        s.branches[0].to_bus = 77
        status, body, _ = self.ask("POST", "/api/run", s.SerializeToString(), PROTOBUF)
        self.assertEqual((status, body), (422, b"Branch T1-4 refers to id 77, which does not exist"))
        self.assertEqual(self.ask("POST", "/api/run", b"\xff\xff\xff", PROTOBUF)[0], 422)

    def test_fit(self):
        def ask(**q):
            status, body, _ = self.ask("POST", "/api/fit", pb.FitRequest(**q).SerializeToString(), PROTOBUF)
            return pb.FitResult.FromString(body) if status == 200 else (status, body.decode())
        rng = np.random.default_rng(0)
        wind = 8 * rng.weibull(2, 24 * 120)
        csv = "when,wind,site\n" + "\n".join(f"2024-{1 + i // 720:02d}-{1 + i // 24 % 30 if i // 720 != 1 else 1 + i // 24 % 28:02d} {i % 24:02d}:00,{v:.3f},a" for i, v in enumerate(wind))
        r = ask(csv=csv, distribution="auto")
        self.assertEqual((r.time, r.column, list(r.labels), r.driver.distribution.family), ("when", "wind", ["site"], pb.WEIBULL))
        self.assertLess(abs(r.driver.distribution.scale - 8), 0.5)
        np.testing.assert_allclose(r.seen, r.expected, atol=0.03)
        s = common.nine_bus()  # what comes back can go straight into a study
        for field in ("mean", "daily_swing", "peak_hour", "sigma", "reversion_hours"):
            setattr(s.drivers[1], field, getattr(r.driver, field))
        s.drivers[1].distribution.CopyFrom(r.driver.distribution)
        s.run.scenarios = 500
        self.assertEqual(self.ask("POST", "/api/run", s.SerializeToString(), PROTOBUF)[0], 200)
        # A daily series that switches between two regimes around a yearly cycle.
        level, x, at, rows = (-6.0, 2.0), 0.0, 0, ["date,low"]
        for i in range(2000):
            at = at if rng.random() < (0.8, 0.93)[at] else 1 - at
            x = level[at] + 0.4 * (x - level[at]) + 2 * rng.standard_normal()
            rows.append(f"{np.datetime64('2015-01-01') + i},{10 + 12 * math.cos((i % 365.25 - 200) * 2 * math.pi / 365.25) + x:.2f}")
        r = ask(csv="\n".join(rows), movement=pb.BEST, yearly=True)
        self.assertEqual((len(r.regimes), len(r.driver.regimes), r.regime_hours, r.candidates[0].name), (2, 2, 24, "2 regimes"))
        self.assertLess(abs(r.driver.yearly_swing - 12), 1)
        np.testing.assert_allclose(r.seen, r.expected, atol=0.03)
        s = pb.Study(regimes=r.regimes, regime_hours=r.regime_hours)
        s.buses.add(id=1)
        s.drivers.add().CopyFrom(r.driver)
        s.drivers[0].id = 1
        s.targets.add(quantity=pb.DRIVER_VALUE, element=1)
        s.run.scenarios, s.run.steps, s.run.hours_per_step = 500, 5, 24
        self.assertEqual(self.ask("POST", "/api/run", s.SerializeToString(), PROTOBUF)[0], 200)
        g = ask(csv="\n".join(rows), movement=pb.GARCH, yearly=True)
        self.assertEqual((g.driver.garch.hours, len(g.regimes)), (24, 0))
        self.assertEqual(ask(csv="hour,x\n" + "\n".join(f"{i},{i % 7}" for i in range(400)), yearly=True), (422, "A yearly cycle needs a column of dates"))
        rows = ["day,loss,unit,load"]
        for u, rate in (("T1", 0.02), ("T2", 0.06)):
            y = 1.0
            for day in range(200):
                y += rate + 0.02 * rng.standard_normal()
                rows.append(f"{day},{y},{u},{rng.random()}")
        csv = "\n".join(rows)
        r = ask(csv=csv, model=pb.WEAR_MODEL)
        self.assertEqual((list(r.columns), r.column), (["loss", "load"], ""))
        r = ask(csv=csv, model=pb.WEAR_MODEL, column="loss", unit="unit", covariate="load", limit=20)
        self.assertEqual([u.name for u in r.units], ["", "T1", "T2"])
        self.assertLess(abs(r.units[2].rate - 0.06), 0.01)
        self.assertLess(r.units[2].life[0], r.units[2].life[1])
        self.assertLess(abs(r.units[2].life[1] - (20 - r.units[2].last) / r.units[2].rate), 5)
        self.assertEqual(ask(csv="a,b\nx,y\n")[0], 422)
        self.assertEqual(ask(csv=csv, column="nothing"), (422, "There is no column nothing"))
        self.assertEqual(ask(csv=csv, column="loss", distribution="odd")[0], 422)
        self.assertEqual(ask(csv="day,x\n1,1\n2,1\n3,1\n")[0], 422)
        self.assertEqual(self.ask("POST", "/api/fit", b"\xff\xff", PROTOBUF)[0], 400)

    def test_studies(self):
        data = common.nine_bus().SerializeToString()
        name = "/api/studies/Caf%C3%A9%20(1)"
        self.assertEqual(self.ask("GET", name)[0], 404)
        self.assertEqual(self.ask("PUT", name, data, PROTOBUF)[0], 204)
        self.assertEqual(self.ask("GET", name)[:2], (200, data))
        listed = pb.StudyList.FromString(self.ask("GET", "/api/studies")[1]).studies
        self.assertEqual([(x.name, x.bytes) for x in listed], [("Café (1)", len(data))])
        self.assertEqual(self.ask("DELETE", name)[0], 204)
        self.assertEqual(self.ask("DELETE", name)[0], 404)
        self.assertEqual(self.ask("PUT", name, b"\xff", PROTOBUF)[0], 400)
        for bad in ("..%2f..%2fx", "a%2fb", "a%5cb", ".hidden", "NUL", "com1.x", "x.", "a%00b", "a:b", "x" * 81):
            self.assertEqual(self.ask("PUT", "/api/studies/" + bad, data, PROTOBUF)[0], 400, bad)

    def test_other_sites_are_refused(self):
        self.assertEqual(self.ask("GET", "/", headers={"Host": "evil.example"})[0], 421)
        data = common.nine_bus().SerializeToString()
        self.assertEqual(self.ask("POST", "/api/run", data, {**PROTOBUF, "Origin": "http://evil.example"})[0], 403)
        self.assertEqual(self.ask("POST", "/api/run", data, {"Content-Type": "text/plain"})[0], 415)
        own = f"http://127.0.0.1:{self.server.port}"
        self.assertEqual(self.ask("PUT", "/api/studies/own", data, {**PROTOBUF, "Origin": own})[0], 204)
        self.ask("DELETE", "/api/studies/own")

    def test_malformed_requests(self):
        host = b"Host: localhost\r\n"
        cases = {
            b"GET / HTTP/1.0\r\n\r\n": b"505", b"GET /\r\n\r\n": b"400", b"GET / HTTP/1.1\r\n\r\n": b"421",
            b"GET / HTTP/1.1\r\n" + host + b"Bad Header: x\r\n\r\n": b"400",
            b"GET / HTTP/1.1\r\n" + host + b"X: a\nY: b\r\n\r\n": b"400",
            b"GET / HTTP/1.1\r\n" + host + host + b"\r\n": b"400",
            b"POST /api/run HTTP/1.1\r\n" + host + b"Transfer-Encoding: chunked\r\n\r\n0\r\n\r\n": b"501",
            b"POST /api/run HTTP/1.1\r\n" + host + b"Content-Length: 5\r\nContent-Length: 6\r\n\r\nhello": b"400",
            b"POST /api/run HTTP/1.1\r\n" + host + b"Content-Length: -1\r\n\r\n": b"400",
            b"POST /api/run HTTP/1.1\r\n" + host + b"Content-Length: 99999999\r\n\r\n": b"413",
            b"GET / HTTP/1.1\r\n" + host + b"X: " + b"a" * 20000 + b"\r\n\r\n": b"431",
            b"GET /%ff HTTP/1.1\r\n" + host + b"\r\n": b"400",
        }
        for data, want in cases.items():
            got = self.raw(data)
            self.assertEqual(got[9:12], want, data[:60])
            self.assertEqual(got.count(b"Connection: close"), 1, data[:60])  # nothing after the first error

    def test_pipelining_and_split_requests(self):
        s = common.nine_bus()
        s.run.scenarios = 600
        body = s.SerializeToString()
        run = b"POST /api/run HTTP/1.1\r\nHost: localhost\r\nContent-Type: application/x-protobuf\r\nContent-Length: %d\r\n\r\n" % len(body) + body
        health = b"GET /healthz HTTP/1.1\r\nHost: localhost\r\n\r\n"
        for parts in (1, 40):
            got = self.raw(health + run + health + b"GET /nope HTTP/1.1\r\nHost: localhost\r\nConnection: close\r\n\r\n", parts)
            statuses = [x[:3] for x in got.split(b"HTTP/1.1 ")[1:]]
            self.assertEqual(statuses, [b"200", b"200", b"200", b"404"], f"{parts} parts")

    def test_stays_responsive_and_cancels_when_the_client_leaves(self):
        s = common.grid(12, 10_000_000, 24)  # would take many minutes
        body = s.SerializeToString()
        c = http.client.HTTPConnection("127.0.0.1", self.server.port, timeout=60)
        c.request("POST", "/api/run", body, PROTOBUF)
        time.sleep(0.3)
        slowest = 0
        for _ in range(50):
            start = time.perf_counter()
            self.assertEqual(self.ask("GET", "/healthz")[0], 200)
            slowest = max(slowest, time.perf_counter() - start)
        self.assertLess(slowest, 1)
        c.close()
        s = common.nine_bus()
        s.run.scenarios = 1000
        start = time.perf_counter()
        self.assertEqual(self.ask("POST", "/api/run", s.SerializeToString(), PROTOBUF)[0], 200)  # waits for the cancelled run to end
        self.assertLess(time.perf_counter() - start, 20)


class Workers(unittest.TestCase):
    def test_several_processes(self):
        import subprocess
        import sys
        with socket.create_server(("127.0.0.1", 0)) as s:
            port = s.getsockname()[1]
        p = subprocess.Popen([sys.executable, str(common.ROOT / "python/pgweb/server.py"), "--port", str(port), "--workers", "2"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        try:
            for attempt in range(100):
                try:
                    c = http.client.HTTPConnection("127.0.0.1", port, timeout=10)
                    c.request("GET", "/healthz")
                    self.assertEqual(c.getresponse().read(), b"ok")
                    break
                except OSError:
                    time.sleep(0.1)
                finally:
                    c.close()
            else:
                self.fail("the workers did not answer")
            results = []

            def client():
                for _ in range(20):
                    c = http.client.HTTPConnection("127.0.0.1", port, timeout=30)
                    c.request("GET", "/")
                    results.append(c.getresponse().status)
                    c.close()
            threads = [threading.Thread(target=client) for _ in range(8)]
            [t.start() for t in threads]
            [t.join() for t in threads]
            self.assertEqual(results, [200] * 160)
        finally:
            p.terminate()
            p.wait(20)
            p.stdout.close()
        for _ in range(100):  # workers end with the main process
            try:
                socket.create_connection(("127.0.0.1", port), timeout=1).close()
            except OSError:
                return
            time.sleep(0.1)
        self.fail("workers outlived the main process")


if __name__ == "__main__":
    unittest.main()
