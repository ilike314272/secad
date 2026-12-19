"""Build the machine-learning database from data/raw: Parquet tables, a DuckDB catalogue and FAISS indexes.

    python python/pgdb/build.py                       # everything, 1995 to the last year
    python python/pgdb/build.py --years 2018-2022     # fewer years
    python python/pgdb/build.py --memory 6 --threads 8

Output, in data/ml:
    weather/<year>.parquet    one row per state and day, from NOAA cooperative stations
    units/<year>.parquet      one row per generating unit and day, from EPA hourly output
    states/vectors.npy ...    feature vectors and outcomes, one row per state and day
    unit_days/vectors.npy ... the same per unit and day, only for units that ran the whole day before
    <set>/flat.faiss or ivf.faiss, meta.json
    grid.duckdb               views over all the Parquet files

Work goes year by year, so memory stays near --memory however many years there are. Finished years are
skipped unless their inputs or this file's VERSION changed. Files are written under a temporary name and
then renamed, so an interrupted run leaves nothing half-written.

A "trip" here is inferred, not observed: the unit ran in each of the previous 24 hours, at half or more of
its highest output of the year shortly before, and then produced nothing for a full hour. Planned
shutdowns that stop quickly are counted too, and trips on 1 January are missed. See docs/agents/data-us.md#traps.
"""
import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

import duckdb
import faiss
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[2]
VERSION = 1

# NOAA cooperative station ids start with USC00 and a two-digit state number (alphabetical, then AK and HI).
COOP_STATES = dict(zip([f"{i:02}" for i in range(1, 49)] + ["50", "51"],
                       "AL AZ AR CA CO CT DE FL GA ID IL IN IA KS KY LA ME MD MA MI MN MS MO MT NE NV NH NJ NM NY NC ND OH OK OR PA RI SC SD TN TX UT VT VA WA WV WI WY AK HI".split()))
# Hours from UTC to local standard time; EPA reports in standard time all year.
ZONES = {"America/New_York": -5, "America/Detroit": -5, "America/Indiana/Indianapolis": -5, "America/Kentucky/Louisville": -5, "America/Chicago": -6, "America/Indiana/Tell_City": -6,
         "America/Menominee": -6, "America/North_Dakota/Center": -6, "America/Denver": -7, "America/Boise": -7, "America/Phoenix": -7, "America/Los_Angeles": -8, "America/Anchorage": -9,
         "Pacific/Honolulu": -10, "America/Puerto_Rico": -4}
# Kept out of every index and every statistic, for an honest test later: winter storms Uri and Elliott.
HOLDOUTS = [("2021-02-08", "2021-02-21"), ("2022-12-20", "2022-12-27")]
VALIDATION_FROM = "2024-01-01"

WEATHER = ["tmin", "tmax", "tmin_prev", "tmax_prev", "tmin_3day", "tmax_3day", "tmin_anomaly", "tmax_anomaly", "log_precip", "season_sin", "season_cos"]
UNIT = ["output_prev", "full_days", "log_capacity", "trips_90day"]
SETS = {"states": WEATHER, "unit_days": WEATHER + UNIT}


def say(text):
    print(f"[{time.strftime('%H:%M:%S')}] {text}", flush=True)


def connect(options, database=":memory:"):
    c = duckdb.connect(database)
    c.execute(f"SET memory_limit='{options.memory}GB'")
    c.execute(f"SET threads={options.threads}")
    c.execute("SET preserve_insertion_order=false")
    c.execute("SET enable_progress_bar=false")
    if database == ":memory:":
        c.execute(f"SET temp_directory='{(options.out / 'tmp').as_posix()}'")
    return c


def fingerprint(paths, extra=None):
    """Changes when any input file, the settings or VERSION change."""
    return json.dumps([VERSION, extra, [[p.name, p.stat().st_size, p.stat().st_mtime_ns] for p in paths]])


def current(target, stamp):
    note = target.with_suffix(".stamp")
    return target.exists() and note.exists() and note.read_text() == stamp


def publish(temporary, target, stamp=None):
    os.replace(temporary, target)
    if stamp is not None:
        target.with_suffix(".stamp").write_text(stamp)


def copy(c, query, target, stamp, order):
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(".tmp")
    target.with_suffix(".stamp").unlink(missing_ok=True)
    c.execute(f"COPY ({query} ORDER BY {order}) TO '{temporary.as_posix()}' (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 122880)")
    publish(temporary, target, stamp)


# --- weather --------------------------------------------------------------------------------------

def weather_source(raw, year):
    for p in (raw / f"noaa_yearly/{year}.csv", raw / f"ghcnd/by_year/{year}.csv.gz"):
        if p.exists():
            return p


def build_weather(c, options, year):
    source, target = weather_source(options.raw, year), options.out / f"weather/{year}.parquet"
    if source is None:
        return
    stamp = fingerprint([source])
    if current(target, stamp):
        return
    start = time.time()
    states = ", ".join(f"('{k}', '{v}')" for k, v in COOP_STATES.items())
    columns = "{'id': 'VARCHAR', 'day': 'VARCHAR', 'element': 'VARCHAR', 'value': 'INTEGER', 'm': 'VARCHAR', 'quality': 'VARCHAR', 's': 'VARCHAR', 'at': 'VARCHAR'}"
    # Values failing a NOAA quality check are dropped. Medians resist the bad stations that remain.
    copy(c, f"""
        WITH codes(code, state) AS (VALUES {states})
        SELECT state, strptime(day, '%Y%m%d')::DATE AS date,
               median(value) FILTER (element = 'TMIN')::DOUBLE / 10 AS tmin, median(value) FILTER (element = 'TMAX')::DOUBLE / 10 AS tmax,
               avg(value) FILTER (element = 'PRCP')::DOUBLE / 10 AS precip, count(*) FILTER (element = 'TMIN')::INTEGER AS stations
        FROM read_csv('{source.as_posix()}', header = false, columns = {columns}) JOIN codes ON code = substr(id, 6, 2)
        WHERE id LIKE 'USC00%' AND element IN ('TMIN', 'TMAX', 'PRCP') AND quality IS NULL
        GROUP BY ALL HAVING tmin IS NOT NULL AND tmax IS NOT NULL""", target, stamp, "state, date")
    say(f"weather {year}: {pq.read_metadata(target).num_rows:,} state-days in {time.time() - start:.1f} s")


# --- generating units --------------------------------------------------------------------------------

def build_units(c, options, year):
    cems, plants = options.raw / "pudl/core_epacems__hourly_emissions.parquet", options.raw / "pudl/core_eia__entity_plants.parquet"
    target = options.out / f"units/{year}.parquet"
    stamp = fingerprint([cems, plants])
    if current(target, stamp):
        return
    start = time.time()
    zones = ", ".join(f"('{k}', {v})" for k, v in ZONES.items())
    # "gap" makes sure that earlier rows really are the hours just before, with none missing.
    copy(c, f"""
        WITH zones(timezone, shift) AS (VALUES {zones}),
        places AS (SELECT plant_id_eia, shift FROM '{plants.as_posix()}' p JOIN zones ON zones.timezone = p.timezone::VARCHAR),
        hours AS (
            SELECT state::VARCHAR AS state, plant_id_epa::INTEGER AS plant, emissions_unit_id_epa::VARCHAR AS unit,
                   operating_datetime_utc + to_hours(coalesce(shift, -6)) AS t, coalesce(operating_time_hours, 0)::FLOAT AS op, gross_load_mw::FLOAT AS mw
            FROM '{cems.as_posix()}' e LEFT JOIN places ON places.plant_id_eia = e.plant_id_eia WHERE year = {year}),
        sized AS (SELECT *, max(mw) OVER (PARTITION BY plant, unit) AS capacity FROM hours),
        steps AS (
            SELECT *, count(*) FILTER (op > 0) OVER before AS ran, min(t) OVER before AS earliest, max(mw) OVER recent AS recent_mw
            FROM sized WHERE capacity > 0
            WINDOW before AS (PARTITION BY plant, unit ORDER BY t ROWS BETWEEN 24 PRECEDING AND 1 PRECEDING),
                   recent AS (PARTITION BY plant, unit ORDER BY t ROWS BETWEEN 3 PRECEDING AND 1 PRECEDING))
        SELECT state, plant, unit, t::DATE AS date, any_value(capacity) AS capacity, count(*) FILTER (op > 0)::TINYINT AS hours_on, coalesce(sum(mw * op), 0)::FLOAT AS mwh,
               count(*) FILTER (op = 0 AND ran = 24 AND earliest = t - INTERVAL 24 HOUR AND recent_mw >= 0.5 * capacity)::TINYINT AS trips
        FROM steps GROUP BY ALL HAVING count(*) = 24""", target, stamp, "state, plant, unit, date")
    say(f"units {year}: {pq.read_metadata(target).num_rows:,} unit-days in {time.time() - start:.1f} s")


# --- feature vectors -------------------------------------------------------------------------------------

def features(c, options):
    """Create the views `weather_features`, `states` and `unit_days` over all finished years."""
    out = options.out.as_posix()
    held = " OR ".join(f"date BETWEEN DATE '{a}' AND DATE '{b}'" for a, b in HOLDOUTS)
    c.execute(f"CREATE OR REPLACE VIEW weather AS SELECT * FROM read_parquet('{out}/weather/*.parquet')")
    c.execute(f"CREATE OR REPLACE VIEW units AS SELECT * FROM read_parquet('{out}/units/*.parquet')")
    c.execute(f"CREATE OR REPLACE MACRO split_of(date) AS CASE WHEN {held} THEN 'holdout' WHEN date >= DATE '{VALIDATION_FROM}' THEN 'validation' ELSE 'train' END")
    # Normal temperatures come from training days only: a 31-day window around each day of the year.
    c.execute("""CREATE OR REPLACE TABLE normals AS
        WITH daily AS (SELECT state, dayofyear(date) AS doy, sum(tmin) AS a, sum(tmax) AS b, count(*) AS n FROM weather WHERE split_of(date) = 'train' GROUP BY ALL),
        days AS (SELECT DISTINCT state, range AS doy FROM daily, range(1, 367))
        SELECT d.state, d.doy, sum(a) / sum(n) AS tmin, sum(b) / sum(n) AS tmax FROM days d JOIN daily w
          ON w.state = d.state AND least(abs(w.doy - d.doy), 366 - abs(w.doy - d.doy)) <= 15 GROUP BY ALL""")
    c.execute("""CREATE OR REPLACE VIEW weather_features AS
        SELECT w.state, w.date, w.tmin, w.tmax, p1.tmin AS tmin_prev, p1.tmax AS tmax_prev, (w.tmin + p1.tmin + p2.tmin) / 3 AS tmin_3day, (w.tmax + p1.tmax + p2.tmax) / 3 AS tmax_3day,
               w.tmin - n.tmin AS tmin_anomaly, w.tmax - n.tmax AS tmax_anomaly, ln(1 + coalesce(w.precip, 0)) AS log_precip,
               sin(2 * pi() * dayofyear(w.date) / 365.25) AS season_sin, cos(2 * pi() * dayofyear(w.date) / 365.25) AS season_cos
        FROM weather w JOIN weather p1 ON p1.state = w.state AND p1.date = w.date - 1 JOIN weather p2 ON p2.state = w.state AND p2.date = w.date - 2
        JOIN normals n ON n.state = w.state AND n.doy = dayofyear(w.date)""")
    # Only what was known the day before may describe a unit, so every unit column is lagged.
    c.execute("""CREATE OR REPLACE VIEW unit_features AS
        SELECT * FROM (
            SELECT state, plant, unit, date, capacity, trips,
                   lag(date) OVER w AS previous, lag(mwh) OVER w / (24 * capacity) AS output_prev, lag(hours_on) OVER w AS hours_on_prev,
                   ln(capacity) AS log_capacity, coalesce(sum(least(trips, 1)) OVER (PARTITION BY plant, unit ORDER BY date RANGE BETWEEN INTERVAL 90 DAY PRECEDING AND INTERVAL 1 DAY PRECEDING), 0) AS trips_90day,
                   count(*) FILTER (hours_on = 24) OVER (PARTITION BY plant, unit ORDER BY date RANGE BETWEEN INTERVAL 7 DAY PRECEDING AND INTERVAL 1 DAY PRECEDING) AS full_days
            FROM units WINDOW w AS (PARTITION BY plant, unit ORDER BY date))
        WHERE previous = date - 1 AND hours_on_prev = 24""")


QUERIES = {
    "states": f"""SELECT w.state, w.date, split_of(w.date) AS split, {', '.join('w.' + f for f in WEATHER)}, u.at_risk, u.events
        FROM weather_features w JOIN (SELECT state, date, count(*)::INTEGER AS at_risk, count(*) FILTER (trips > 0)::INTEGER AS events FROM unit_features GROUP BY ALL) u
          ON u.state = w.state AND u.date = w.date""",
    "unit_days": f"""SELECT w.state, w.date, split_of(w.date) AS split, u.plant, u.unit, {', '.join('w.' + f for f in WEATHER)}, u.output_prev, u.full_days, u.log_capacity, u.trips_90day,
               1 AS at_risk, least(u.trips, 1)::INTEGER AS events
        FROM unit_features u JOIN weather_features w ON w.state = u.state AND w.date = u.date""",
}


class Array:
    """A .npy file that grows by appending, so that rows never all sit in memory."""

    def __init__(self, path, dtype, columns=None):
        self.path, self.dtype, self.columns, self.rows = path, np.dtype(dtype), columns, 0
        self.file = open(path.with_suffix(".tmp"), "wb")
        self.file.write(b"\0" * 128)

    def append(self, a):
        self.file.write(np.ascontiguousarray(a, self.dtype).data)
        self.rows += len(a)

    def close(self):
        shape = (self.rows,) if self.columns is None else (self.rows, self.columns)
        head = repr({"descr": self.dtype.str, "fortran_order": False, "shape": shape}).encode()
        self.file.seek(0)
        self.file.write(b"\x93NUMPY\x01\x00" + (118).to_bytes(2, "little") + head.ljust(117) + b"\n")
        self.file.close()
        os.replace(self.path.with_suffix(".tmp"), self.path)


def build_vectors(c, options, name):
    """Write scaled vectors and outcomes for one set, in date order. Returns whether anything changed."""
    folder, columns = options.out / name, SETS[name]
    inputs = sorted([*(options.out / "weather").glob("*.parquet"), *(options.out / "units").glob("*.parquet")])
    stamp = fingerprint(inputs, [columns, HOLDOUTS, VALIDATION_FROM])
    if current(folder / "meta.json", stamp):
        return
    start = time.time()
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "meta.stamp").unlink(missing_ok=True)
    c.execute(f"CREATE OR REPLACE TABLE chosen AS {QUERIES[name]}")  # spills to disk when it must
    checks = " OR ".join(f"{f} IS NULL OR NOT isfinite({f})" for f in columns)
    bad = c.execute(f"SELECT count(*) FROM chosen WHERE {checks}").fetchall()[0][0]
    stats = c.execute(f"SELECT {', '.join(f'avg({f}), stddev_pop({f})' for f in columns)} FROM chosen WHERE split = 'train' AND NOT ({checks})").fetchall()[0]
    if stats[0] is None:
        sys.exit(f"{name}: no training rows. Include at least one year before {VALIDATION_FROM[:4]}.")
    mean, sd = np.array(stats[::2], "f4"), np.array(stats[1::2], "f4")
    sd[sd == 0] = 1
    vectors, outcome = Array(folder / "vectors.npy", "<f4", len(columns)), Array(folder / "outcomes.npy", "<i4", 2)
    keys = None
    counts = {}
    first = {}
    for split in ("train", "validation", "holdout"):  # training rows first, so index ids equal row numbers
        first[split] = vectors.rows
        rows = c.sql(f"SELECT * FROM chosen WHERE split = '{split}' AND NOT ({checks}) ORDER BY date, state{', plant, unit' if name == 'unit_days' else ''}").to_arrow_reader(1 << 17)
        for batch in rows:
            x = np.empty((len(batch), len(columns)), "f4")
            for j, f in enumerate(columns):
                x[:, j] = batch.column(f).to_numpy(zero_copy_only=False)
            vectors.append((x - mean) / sd)
            outcome.append(np.stack([batch.column(f).to_numpy(zero_copy_only=False) for f in ("at_risk", "events")], 1))
            table = pa.table({f: batch.column(f) for f in batch.schema.names if f not in columns})
            keys = keys or pq.ParquetWriter(folder / "keys.tmp", table.schema, compression="zstd")
            keys.write_table(table)
        counts[split] = vectors.rows - first[split]
    vectors.close()
    outcome.close()
    keys.close()
    publish(folder / "keys.tmp", folder / "keys.parquet")
    for old in folder.glob("*.faiss"):
        old.unlink()
    meta = {"columns": columns, "mean": mean.tolist(), "sd": sd.tolist(), "rows": counts, "first": first, "dropped": bad, "holdouts": HOLDOUTS, "validation_from": VALIDATION_FROM}
    (folder / "meta.tmp").write_text(json.dumps(meta, indent=1))
    publish(folder / "meta.tmp", folder / "meta.json", stamp)
    c.execute("DROP TABLE chosen")
    say(f"{name}: {counts} rows, {bad} incomplete rows dropped, in {time.time() - start:.1f} s")


# --- indexes ----------------------------------------------------------------------------------------------

def build_index(options, name):
    """Index the training rows. Small sets are searched exactly; large ones through compressed lists."""
    folder = options.out / name
    meta = json.loads((folder / "meta.json").read_text())
    n, x = meta["rows"]["train"], np.load(folder / "vectors.npy", mmap_mode="r")
    exact = n < options.exact_below
    target = folder / ("flat.faiss" if exact else "ivf.faiss")
    if target.exists():
        return
    start = time.time()
    if exact:
        index = faiss.IndexFlatL2(x.shape[1])
    else:
        lists = int(min(4 * np.sqrt(n), n / 39))
        quantizer = faiss.IndexHNSWFlat(x.shape[1], 32)  # finds the nearest lists without comparing all centres
        index = faiss.IndexIVFScalarQuantizer(quantizer, x.shape[1], lists, faiss.ScalarQuantizer.QT_8bit)
        pick = np.sort(np.random.default_rng(0).choice(n, min(n, 64 * lists), replace=False))
        index.cp.niter = 10
        index.train(np.ascontiguousarray(x[pick]))
    for i in range(0, n, 1 << 18):
        index.add(np.ascontiguousarray(x[i:min(n, i + (1 << 18))]))
    for old in folder.glob("*.faiss"):
        old.unlink()
    temporary = folder / "index.tmp"
    faiss.write_index(index, str(temporary))
    publish(temporary, target)
    say(f"{name}: {target.name} with {n:,} vectors, {target.stat().st_size / 1e6:,.0f} MB, in {time.time() - start:.1f} s")


def build_catalogue(options):
    """grid.duckdb holds views only; the data stays in Parquet. Paths are relative to data/ml."""
    target = options.out / "grid.duckdb"
    temporary = options.out / "grid.tmp"
    temporary.unlink(missing_ok=True)
    c = duckdb.connect(str(temporary))
    c.execute(f"SET file_search_path='{options.out.as_posix()}'")
    for view, path in (("weather", "weather/*.parquet"), ("units", "units/*.parquet"), ("state_keys", "states/keys.parquet"), ("unit_day_keys", "unit_days/keys.parquet")):
        c.execute(f"CREATE VIEW {view} AS SELECT * FROM read_parquet('{path}')")
    c.close()
    publish(temporary, target)


def years(text):
    m = re.fullmatch(r"(\d{4})(?:-(\d{4}))?", text)
    if not m or (m[2] and m[2] < m[1]):
        raise argparse.ArgumentTypeError("use 2021 or 2018-2022")
    return range(int(m[1]), int(m[2] or m[1]) + 1)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0], formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--raw", type=Path, default=ROOT / "data/raw")
    p.add_argument("--out", type=Path, default=ROOT / "data/ml")
    p.add_argument("--years", type=years, default=years(f"1995-{time.localtime().tm_year}"))
    p.add_argument("--memory", type=float, default=4, help="DuckDB memory limit in GB; FAISS needs about 0.5 GB more per 10 million unit-days")
    p.add_argument("--threads", type=int, default=os.cpu_count())
    p.add_argument("--exact-below", type=int, default=1_000_000, help="search exactly when a set has fewer rows than this")
    options = p.parse_args(argv)
    faiss.omp_set_num_threads(options.threads)
    (options.out / "tmp").mkdir(parents=True, exist_ok=True)
    c = connect(options)
    for year in options.years:
        build_weather(c, options, year)
        if (options.out / f"weather/{year}.parquet").exists():
            build_units(c, options, year)
    features(c, options)
    for name in SETS:
        build_vectors(c, options, name)
    c.close()
    for name in SETS:
        build_index(options, name)
    build_catalogue(options)
    say(f"done: {sum(f.stat().st_size for f in options.out.rglob('*') if f.is_file()) / 1e9:.2f} GB in {options.out}")


if __name__ == "__main__":
    main()
