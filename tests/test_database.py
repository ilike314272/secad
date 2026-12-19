"""The database scripts on a small made-up data set with known answers."""
import contextlib
import io
import os
import tempfile
import unittest
from datetime import datetime, timedelta
from pathlib import Path

import common  # noqa: F401

try:
    import duckdb
    import numpy as np
    import pyarrow as pa
    import pyarrow.parquet as pq
    from pgdb import build, fit, search
except ModuleNotFoundError as e:
    raise unittest.SkipTest(f"{e.name} is not installed") from e

# Two Texas units through 2021 and 2024. Unit A trips on these local days at noon, after running flat out.
TRIPS = {"2021-03-05", "2021-07-10", "2024-02-02"}


def make_raw(raw):
    (raw / "noaa_yearly").mkdir(parents=True)
    (raw / "pudl").mkdir()
    rng = np.random.default_rng(0)
    e = {k: [] for k in ("state", "plant_id_epa", "emissions_unit_id_epa", "plant_id_eia", "operating_datetime_utc", "operating_time_hours", "gross_load_mw", "year")}
    for year in (2021, 2024):
        lines, day = [], datetime(year, 1, 1)
        while day.year == year:
            for station in ("USC00410001", "USC00410002", "USC00410003"):
                for element, value in (("TMIN", -50 + int(rng.integers(100))), ("TMAX", 150), ("PRCP", 0)):
                    lines.append(f"{station},{day:%Y%m%d},{element},{value},,,7,0700")
            lines.append(f"USC00410001,{day:%Y%m%d},TMIN,-9999,,X,7,0700")   # failed NOAA's check
            lines.append(f"US1TXAA0001,{day:%Y%m%d},TMIN,900,,,N,0700")     # not a cooperative station
            day += timedelta(1)
        (raw / f"noaa_yearly/{year}.csv").write_text("\n".join(lines) + "\n")
        for unit in "AB":
            t, end, out = datetime(year, 1, 1), datetime(year + 1, 1, 1), 0
            while t < end:
                if unit == "A" and t.hour == 12 and str(t.date()) in TRIPS:
                    out = 30
                daily = unit == "B" and not 8 <= t.hour < 20               # stops every night: never a trip
                on = out <= 0 and not daily
                out -= 1
                for k, v in zip(e, ("TX", 1, unit, 1, t + timedelta(hours=6), float(on), 100.0 if on else 0.0, year)):
                    e[k].append(v)
                t += timedelta(hours=1)
    pq.write_table(pa.table({**e, "operating_datetime_utc": pa.array(e["operating_datetime_utc"], pa.timestamp("us"))}), raw / "pudl/core_epacems__hourly_emissions.parquet")
    pq.write_table(pa.table({"plant_id_eia": [1], "timezone": ["America/Chicago"]}), raw / "pudl/core_eia__entity_plants.parquet")


class Database(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        cls.addClassCleanup(folder.cleanup)
        cls.raw, cls.out = Path(folder.name) / "raw", Path(folder.name) / "ml"
        make_raw(cls.raw)
        cls.log = cls.build()

    @classmethod
    def build(cls, *argv):
        text = io.StringIO()
        with contextlib.redirect_stdout(text):
            build.main(["--raw", str(cls.raw), "--out", str(cls.out), "--years", "2021-2024", "--threads", "2", "--memory", "1", *argv])
        return text.getvalue()

    def query(self, sql):
        c = duckdb.connect(str(self.out / "grid.duckdb"), read_only=True)
        try:
            c.execute(f"SET file_search_path='{self.out.as_posix()}'")
            return c.execute(sql).fetchall()
        finally:
            c.close()

    def test_trips(self):
        self.assertEqual({(u, str(d)) for u, d in self.query("SELECT unit, date FROM units WHERE trips > 0")}, {("A", d) for d in TRIPS})

    def test_weather_ignores_flagged_and_foreign_stations(self):
        [(low, high, stations)] = self.query("SELECT min(tmin), max(tmin), max(stations) FROM weather")
        self.assertGreaterEqual(low, -5)
        self.assertLess(high, 5)
        self.assertEqual(stations, 3)

    def test_splits_and_scaling(self):
        with search.Analogs("states", self.out) as a:
            n = a.meta["rows"]
            self.assertEqual(a.index.ntotal, n["train"])
            self.assertGreater(n["validation"], 300)
            dates = {s: {str(d) for d in a.rows("split = ?", [s]).column("date").to_pylist()} for s in n}
            self.assertTrue(all("2021-02-08" <= d <= "2021-02-21" for d in dates["holdout"]))
            self.assertFalse(dates["train"] & dates["holdout"])
            self.assertTrue(all(d < "2024" for d in dates["train"]))
            train = a.vectors[:n["train"]]
            np.testing.assert_allclose(train.mean(0), 0, atol=1e-3)
            self.assertTrue(all(abs(s - 1) < 1e-3 or s == 0 for s in train.std(0)))

    def test_unit_features_are_known_beforehand(self):
        with search.Analogs("unit_days", self.out) as a:
            on_trip_day = a.rows("unit = 'A' AND date = DATE '2021-03-05'", [])
            self.assertEqual(on_trip_day.column("events").to_pylist(), [1])
            x = dict(zip(a.columns, a.vectors[on_trip_day.column("row")[0].as_py()] * a.sd + a.mean))
            self.assertAlmostEqual(x["output_prev"], 1, places=4)
            self.assertAlmostEqual(x["full_days"], 7, places=4)
            self.assertAlmostEqual(x["trips_90day"], 0, places=4)

    def test_every_index_kind_and_mode_agrees_with_brute_force(self):
        for limit in ("1000000", "1"):  # exact, then compressed lists
            for f in self.out.glob("*/*.faiss"):
                f.unlink()
            self.build("--exact-below", limit)
            answers = []
            for mode in ("ram", "disk"):
                with search.Analogs("unit_days", self.out, mode, nprobe=10 ** 6, refine=8) as a:
                    self.assertEqual(a.exact, limit != "1")
                    train = np.array(a.vectors[:a.meta["rows"]["train"]])
                    q = train[::37] + np.float32(0.01)
                    d, rows = a.search(q, 5)
                    brute = np.sort(((train[None] - q[:, None]) ** 2).sum(2), 1)[:, :5]
                    np.testing.assert_allclose(d, brute, atol=1e-4)
                    answers.append(rows)
            np.testing.assert_array_equal(*answers)

    def test_estimate(self):
        with search.Analogs("states", self.out) as a:
            r = a.estimate(a.features("TX", "2021-06-01"), k=10 ** 6)  # every training day
            self.assertEqual((r["events"], r["days"]), (2, a.meta["rows"]["train"]))
            self.assertAlmostEqual(r["probability"], 2 / r["at_risk"])
            self.assertEqual(a.keys([7, 2, 5])["row"].to_pylist(), [7, 2, 5])
            self.assertEqual(str(a.keys(r["rows"][:1])["date"][0]), "2021-06-01")
            with self.assertRaises(LookupError):
                a.features("TX", "1900-01-01")
            with self.assertRaises(KeyError):
                a.scale({"tmin": 1})

    def test_model_recovers_known_rates(self):
        """Made-up units whose log trip rate is a known sum of effects, plus a shock shared within each state-day."""
        rng = np.random.default_rng(2)
        columns, days, units, states = build.SETS["unit_days"], 1500, 40, ["AA", "BB", "CC"]
        n = days * units * 3
        group = np.repeat(np.arange(days * 3), units)
        low = np.repeat(rng.normal(-2, 9, days * 3), units)
        f = dict.fromkeys(columns, np.zeros(n)) | {"tmin": low, "tmin_3day": low, "tmin_anomaly": low - 1, "tmax": low + 10, "tmax_anomaly": low - 1, "output_prev": rng.uniform(0.3, 1, n),
                                                  "full_days": np.full(n, 7.0), "log_capacity": rng.normal(5.5, 1, n), "trips_90day": rng.poisson(1.5, n)}
        x, state = np.stack([f[c] for c in columns], 1), group % 3
        design = fit.Design(columns, states)
        truth = dict.fromkeys(design.names, 0.0) | {"level AA": -4, "level BB": -3.5, "level CC": -3, "tmin below -10": 0.1, "log_capacity": 0.4, "log_trips": 0.6}
        log_rate = design(x, state) @ np.array([truth[k] for k in design.names])
        sigma = 0.5
        shock = rng.normal(-sigma ** 2 / 2, sigma, days * 3)[group]
        y = (rng.random(n) < -np.expm1(-np.exp(log_rate + shock))).astype("f8")
        beta, info = fit.fit(design, lambda: ((x[i:i + 50_000], state[i:i + 50_000], y[i:i + 50_000]) for i in range(0, n, 50_000)))
        got = dict(zip(design.names, beta))
        p = -np.expm1(-np.exp(design(x, state) @ beta))
        self.assertLess(np.abs(np.log(p) - np.log(-np.expm1(-np.exp(log_rate)))).mean(), 0.08)
        self.assertAlmostEqual(got["log_capacity"], 0.4, delta=0.05)
        self.assertAlmostEqual(got["log_trips"] * np.log(4) + got["trips"] * 0.3, 0.6 * np.log(4), delta=0.1)
        spread, shared = fit.shared(y, p, np.arange(0, n, units))
        self.assertGreater(spread, 1.2)
        self.assertAlmostEqual(shared, sigma, delta=0.08)
        # The same rates written as a study's effects of one temperature driver.
        model = fit.Model(got, states, {s: [[1.0, 11.0]] * 12 for s in states}, shared)
        for temperature in (-25.0, -12.0, -3.0, 4.0, 27.0):
            r = model.reliability("BB", "2023-07-01", capacity=400, output=0.6, trips_90day=3)
            rate = np.log(r.failures_per_year / 365) + sum(e.coefficient * max(0, (temperature - e.reference) * (1 if e.side == 1 else -1)) for e in r.effects)
            day = dict.fromkeys(columns, 0.0) | {"tmin": temperature, "tmin_3day": temperature, "tmin_anomaly": temperature - 1, "tmax": temperature + 10, "tmax_anomaly": temperature - 1,
                                                "output_prev": 0.6, "full_days": 7, "log_capacity": np.log(400), "trips_90day": 3,
                                                "season_sin": np.sin(2 * np.pi * 182 / 365.25), "season_cos": np.cos(2 * np.pi * 182 / 365.25)}
            self.assertAlmostEqual(rate, float((design(np.array([[day[c] for c in columns]]), np.array([1])) @ beta)[0]), places=3)

    def test_train_on_the_database(self):
        saved = fit.train(self.out, say=lambda text: None)
        self.assertEqual(saved["states"], ["TX"])
        r = fit.Model.load(self.out).reliability("TX", "2021-03-01", shared=2)
        self.assertTrue(0 < r.failures_per_year < 100)

    def test_rebuild_skips_finished_work(self):
        before = {p: p.stat().st_mtime_ns for p in self.out.rglob("*.parquet")}
        self.build()
        self.assertEqual(before, {p: p.stat().st_mtime_ns for p in self.out.rglob("*.parquet")})
        os.utime(self.raw / "noaa_yearly/2021.csv", ns=(1, 1))
        self.assertIn("weather 2021", self.build())


if __name__ == "__main__":
    unittest.main()
