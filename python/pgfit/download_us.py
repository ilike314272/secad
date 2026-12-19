"""Download public US grid, outage and weather data. No account or key needed.

Standard library only, Python 3.9 or later. Runs on a PC or an EC2 instance;
scripts/aws/run_download.sh wraps it for EC2. Safe to rerun: finished files are
skipped, and a size that no longer matches the source is fetched again.

    python python/pgfit/download_us.py --dry-run          # counts and sizes only
    python python/pgfit/download_us.py                    # default datasets
    python python/pgfit/download_us.py --only caiso nyiso_lines
    python python/pgfit/download_us.py --sample 1         # smallest file of each

Start years follow the outage records, since a failure model needs both sides:
2008 New York transmission (2002 with --since 2002), 2014 county outages,
2021 California generators.
Weather extremes need a longer record: add ghcnd_history (1979 on) for those.

Each file is checked by content, because some hosts answer a missing file with
an HTML page and a success status. Results go to <out>/manifest.json.
See docs/agents/data-us.md.
"""

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import re
import shutil
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

AGENT = {"User-Agent": "pgfit-download/1.0"}
TODAY = dt.date.today()
SINCE = 2008  # --since changes it; New York line outages go back to 2002
EAGLEI_FIRST = 2014
CAISO_FIRST = dt.date(2021, 6, 17)  # earliest report found
CAISO_AM_FIRST = dt.date(2015, 6, 1)  # older HTML reports; nothing earlier found
REFUSED = set()  # hosts that answered 401, 403 or 429: stop asking them

PUDL_TABLES = [
    "core_eia860m__changelog_generators",  # fuel, age, capacity, location
    "core_eia__entity_plants",  # coordinates and county
    "core_epa__assn_eia_epacamd",  # joins EPA units to EIA generators
    "core_eia923__monthly_generation_fuel",
    "core_eia923__fuel_receipts_costs",  # monthly delivered fuel price by plant
    "core_eia861__yearly_reliability",
    "core_eia930__hourly_net_generation_by_energy_source",
    "core_eia930__hourly_interchange",
    "core_ferc714__hourly_planning_area_demand",
    "out_ferc714__respondents_with_fips",
]


def get(url, timeout=90):
    return urllib.request.urlopen(urllib.request.Request(url, headers=AGENT), timeout=timeout).read()


def s3_list(endpoint, prefix):
    """Return {key: size} for a public bucket prefix."""
    out, token = {}, ""
    while True:
        q = {"list-type": "2", "prefix": prefix}
        if token:
            q["continuation-token"] = token
        x = get(f"{endpoint}/?{urllib.parse.urlencode(q)}").decode()
        out.update((k, int(s)) for k, s in re.findall(r"<Key>(.*?)</Key>.*?<Size>(\d+)</Size>", x))
        m = re.search(r"<NextContinuationToken>(.*?)<", x)
        if not m:
            return out
        token = m[1]


# --- content checks -------------------------------------------------------

def check_gzip(p):
    with gzip.open(p) as f:
        while f.read(1 << 20):
            pass


def check_parquet(p):
    with open(p, "rb") as f:
        head = f.read(4)
        f.seek(-4, 2)
        if head != b"PAR1" or f.read(4) != b"PAR1":
            raise ValueError("not a complete parquet file")


def check_zip(p):
    with zipfile.ZipFile(p) as z:
        if z.testzip() or not z.namelist():
            raise ValueError("damaged or empty zip")


def starts(*prefixes):
    def check(p):
        with open(p, "rb") as f:
            head = f.read(64).lstrip(b"\xef\xbb\xbf")
        if not head.startswith(prefixes):
            raise ValueError(f"unexpected start {head[:30]!r}")
    return check


def contains(text):
    def check(p):
        if text not in p.read_bytes():
            raise ValueError(f"{text!r} not found")
    return check


# --- datasets: each yields (url, relative path, check, size or None) -------

PUDL = "https://s3.us-west-2.amazonaws.com/pudl.catalyst.coop"
GHCN = "https://noaa-ghcn-pds.s3.amazonaws.com"
ISD = "https://noaa-isd-pds.s3.amazonaws.com"
NYISO = "http://mis.nyiso.com/public/csv"
NRC = "https://www.nrc.gov/reading-rm/doc-collections/event-status/reactor-status"


def pudl(folder, *tables):
    for t in tables:
        key = f"stable/{t}.parquet"
        size = s3_list(PUDL, key).get(key)
        if size is None:
            raise ValueError(f"PUDL no longer has {t}")
        yield f"{PUDL}/{key}", f"{folder}/{t}.parquet", check_parquet, size


def months(first_year):
    for y in range(first_year, TODAY.year + 1):
        for m in range(1, 13):
            if dt.date(y, m, 1) < TODAY.replace(day=1):  # complete months only
                yield f"{y}{m:02d}01"


def nyiso(kind, suffix, first_year):
    for m in months(first_year):
        yield f"{NYISO}/{kind}/{m}{suffix}", f"nyiso/{kind}/{m}{suffix}", check_zip, None


def ghcnd():
    yield f"{GHCN}/csv.gz/by_station/USW00093821.csv.gz", "ghcnd/USW00093821.csv.gz", check_gzip, None


def ghcnd_years(first, last):
    sizes = s3_list(GHCN, "csv.gz/by_year/")
    for y in range(first, last + 1):
        key = f"csv.gz/by_year/{y}.csv.gz"
        if key in sizes:
            yield f"{GHCN}/{key}", f"ghcnd/by_year/{y}.csv.gz", check_gzip, sizes[key]


def ghcnd_us():
    yield f"{GHCN}/ghcnd-stations.txt", "ghcnd/ghcnd-stations.txt", starts(b"ACW"), None
    yield from ghcnd_years(SINCE, TODAY.year)


def isd_hourly():
    """Hourly weather at airport stations in the lower 48 states."""
    url = f"{ISD}/isd-history.csv"
    yield url, "isd/isd-history.csv", starts(b'"USAF"', b"USAF"), None
    skip = {"", "AK", "HI", "PR", "GU", "VI", "AS", "MP"}
    us = {f"{r['USAF']}-{r['WBAN']}" for r in csv.DictReader(io.StringIO(get(url).decode()))
          if r["CTRY"] == "US" and r["STATE"] not in skip and r["ICAO"].startswith("K") and r["WBAN"] != "99999"}
    with ThreadPoolExecutor(6) as ex:
        years = range(SINCE, TODAY.year + 1)
        for found in ex.map(lambda y: s3_list(ISD, f"isd-lite/data/{y}/"), years):
            for key, size in found.items():
                name = key.rsplit("/", 1)[1]
                if name[:12] in us and size:
                    yield f"{ISD}/{key}", f"isd/{key.split('/')[-2]}/{name}", check_gzip, size


def eaglei():
    for f in json.loads(get("https://api.figshare.com/v2/articles/24237376"))["files"]:
        m = re.fullmatch(r"eaglei_outages_(\d{4})\.csv", f["name"])
        if m and int(m[1]) >= EAGLEI_FIRST or f["name"] in ("MCC.csv", "coverage_history.csv", "DQI.csv"):
            check = starts(b"fips") if m else starts(b"")
            yield f["download_url"], f"eaglei/{f['name']}", check, f["size"]


def storms():
    base = "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/"
    for n in sorted(set(re.findall(r'href="(StormEvents_[^"]+\.csv\.gz)"', get(base).decode()))):
        if int(re.search(r"_d(\d{4})_", n)[1]) >= SINCE:
            yield base + n, f"storms/{n}", check_gzip, None


def drivers():
    """Small files: geomagnetic index and hurricane tracks."""
    for y in range(SINCE, TODAY.year + 1):
        yield (f"https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/omni2_{y}.dat",
               f"drivers/omni2_{y}.dat", starts(str(y).encode()), None)
    base = "https://www.nhc.noaa.gov/data/hurdat/"
    names = re.findall(r'href="(hurdat2-1851-(\d{4})-[^"]+\.txt)"', get(base).decode("latin1"))
    if names:
        n = max(names, key=lambda a: a[1])[0]
        yield base + n, f"drivers/{n}", starts(b"AL"), None


def caiso():
    d = CAISO_FIRST
    while d < TODAY:
        n = f"curtailed-non-operational-generator-prior-trade-date-report-{d:%Y%m%d}.xlsx"
        yield f"https://www.caiso.com/documents/{n}", f"caiso/{d.year}/{n}", check_zip, None
        d += dt.timedelta(days=1)


def caiso_am():
    """Older morning snapshots: forced or planned and MW per unit, but no cause or times."""
    d = CAISO_AM_FIRST
    while d <= CAISO_FIRST:
        n = f"curtailed-non-operational-generator-am-report-{d:%Y%m%d}.html"
        yield f"https://www.caiso.com/documents/{n}", f"caiso_am/{d.year}/{n}", contains(b"Resource ID"), None
        d += dt.timedelta(days=1)


def gas():
    """Daily Henry Hub price: an open copy of the EIA series, which EIA itself will not serve to scripts."""
    yield ("https://raw.githubusercontent.com/datasets/natural-gas/main/data/daily.csv",
           "drivers/henry_hub_daily.csv", starts(b"Date,Price"), None)


def texas():
    """Unit outages in Texas, February 2021 (Zenodo 5902745, CC BY 4.0). Hold out for testing."""
    yield ("https://zenodo.org/api/records/5902745/files/data.zip/content",
           "texas_feb2021/data.zip", check_zip, 289453146)


def nrc():
    for y in range(2005, TODAY.year):
        yield f"{NRC}/{y}/{y}powerstatus.txt", f"nrc/{y}powerstatus.txt", starts(b"ReportDt|"), None


DATASETS = {
    # name: (description, in the default set, generator)
    "ghcnd": ("Louisville daily temperature", True, ghcnd),
    "eia930": ("Hourly demand by balancing authority", True, lambda: pudl("eia930", "core_eia930__hourly_operations")),
    "caiso": ("California unit outages, 2021 on", True, caiso),
    "caiso_am": ("California unit outages, 2015 to June 2021, without causes", True, caiso_am),
    "gas": ("Daily Henry Hub gas price", True, gas),
    "texas": ("Texas unit outages, February 2021", True, texas),
    "nyiso_lines": ("New York line outages as observed", True,
                    lambda: nyiso("realtimelineoutages", "RTLineOutages_csv.zip", SINCE)),
    "nyiso_sched": ("New York scheduled line outages, to separate planned ones", True,
                    lambda: nyiso("schedlineoutages", "SCLineOutages_csv.zip", SINCE)),
    "nyiso_price": ("New York day-ahead zonal prices", True,
                    lambda: nyiso("damlbmp", "damlbmp_zone_csv.zip", SINCE)),
    "eaglei": ("County customer outages, 2014 on", True, eaglei),
    "cems": ("Hourly output and fuel by unit, one file for all years", True,
             lambda: pudl("pudl", "core_epacems__hourly_emissions")),
    "pudl": ("Plant inventory, generation, reliability, demand tables", True, lambda: pudl("pudl", *PUDL_TABLES)),
    "renewables": ("Hourly wind and solar capacity factor by county", True,
                   lambda: pudl("pudl", "out_vcerare__hourly_available_capacity_factor")),
    "isd": ("Hourly airport weather, to 2025", True, isd_hourly),
    "ghcnd_us": ("Daily weather, all stations", True, ghcnd_us),
    "storms": ("NOAA storm events", True, storms),
    "drivers": ("Geomagnetic index and hurricane tracks", True, drivers),
    "ghcnd_history": ("Daily weather from 1979 up to the start year, for extremes", False, lambda: ghcnd_years(1979, SINCE - 1)),
    "nrc": ("Reactor power; the site blocked bulk requests", False, nrc),
}


# --- download -------------------------------------------------------------

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def fetch(out, old, dataset, job, tries=4):
    url, rel, check, size = job
    path = out / rel
    host = url.split("/")[2]
    rec = {"dataset": dataset, "url": url, "path": rel}
    if path.exists() and (size is None or path.stat().st_size == size):
        n, prev = path.stat().st_size, old.get(rel, {})
        if prev.get("status") == "ok" and prev.get("bytes") == n:
            return prev
        when = dt.datetime.fromtimestamp(path.stat().st_mtime, dt.timezone.utc)
        return {**rec, "status": "ok", "bytes": n, "sha256": sha256(path), "retrieved": when.isoformat(timespec="seconds")}
    if host in REFUSED:
        return {**rec, "status": "failed", "error": "skipped: host refused an earlier request"}
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    err = ""
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=AGENT), timeout=120) as r, open(tmp, "wb") as f:
                want = size or r.headers.get("Content-Length")
                shutil.copyfileobj(r, f, 1 << 20)
            if want and tmp.stat().st_size != int(want):
                raise ValueError(f"got {tmp.stat().st_size} bytes, expected {want}")
            check(tmp)
            tmp.replace(path)
            return {**rec, "status": "ok", "bytes": path.stat().st_size, "sha256": sha256(path),
                    "retrieved": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")}
        except urllib.error.HTTPError as e:
            err = f"HTTP {e.code}"
            if e.code in (401, 403, 429):
                REFUSED.add(host)
            if e.code in (401, 403, 404, 429):
                break
        except Exception as e:  # network or content problem: retry
            err = f"{type(e).__name__}: {e}"
        if i + 1 < tries:
            time.sleep(2 ** i)
    tmp.unlink(missing_ok=True)
    return {**rec, "status": "missing" if err == "HTTP 404" else "failed", "error": err}


def ranges(paths):
    """Shorten a long list of missing files for printing."""
    return paths if len(paths) <= 4 else [paths[0], f"... {len(paths) - 2} more ...", paths[-1]]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", nargs="+", choices=DATASETS, metavar="NAME", help=", ".join(DATASETS))
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[2] / "data" / "raw")
    ap.add_argument("--dry-run", action="store_true", help="list counts and known sizes, download nothing")
    ap.add_argument("--sample", type=int, metavar="N", help="only the N smallest files of each dataset")
    ap.add_argument("--s3-workers", type=int, default=16, help="parallel S3 downloads (default 16)")
    ap.add_argument("--since", type=int, default=SINCE, metavar="YEAR",
                    help="first year for weather, storms and New York data (default 2008, earliest useful 2002)")
    a = ap.parse_args()
    globals()["SINCE"] = a.since
    names = a.only or [n for n, d in DATASETS.items() if d[1]]

    plan, broken = {}, []
    for n in names:
        try:
            jobs = list(DATASETS[n][2]())
        except Exception as e:
            print(f"{n}: could not list files ({type(e).__name__}: {e})", file=sys.stderr)
            broken.append(n)
            continue
        if a.sample:
            jobs = sorted(jobs, key=lambda j: j[3] or 0)[:a.sample]
        plan[n] = jobs
        known = sum(j[3] or 0 for j in jobs)
        unknown = sum(j[3] is None for j in jobs)
        print(f"{n:14} {len(jobs):6} files {known / 1e9:7.2f} GB" + (f" + {unknown} of unknown size" if unknown else "")
              + f"  {DATASETS[n][0]}", flush=True)
    need = sum(j[3] or 0 for js in plan.values() for j in js if not (a.out / j[1]).exists())
    print(f"to download, where size is known: {need / 1e9:.1f} GB")
    if a.dry_run:
        return 1 if broken else 0

    a.out.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(a.out).free
    if need * 1.1 > free:
        print(f"not enough space: {free / 1e9:.1f} GB free", file=sys.stderr)
        return 2
    manifest = a.out / "manifest.json"
    old = {r["path"]: r for r in json.loads(manifest.read_text())} if manifest.exists() else {}
    results = []

    def save():
        merged = {**old, **{r["path"]: r for r in results}}
        tmp = manifest.with_suffix(".part")
        tmp.write_text(json.dumps(sorted(merged.values(), key=lambda r: r["path"]), indent=1))
        tmp.replace(manifest)

    # S3 is built for parallel reads; everyone else gets four connections in all.
    with ThreadPoolExecutor(a.s3_workers) as s3, ThreadPoolExecutor(4) as web:
        futures = [(s3 if "amazonaws.com" in j[0] else web).submit(fetch, a.out, old, n, j)
                   for n, js in plan.items() for j in js]
        try:
            for i, f in enumerate(as_completed(futures), 1):
                results.append(f.result())
                if i % 500 == 0:
                    print(f"{i}/{len(futures)} files", flush=True)
                    save()
        except BaseException:
            for f in futures:
                f.cancel()
            raise
        finally:
            save()

    for n in plan:
        rs = sorted((r for r in results if r["dataset"] == n), key=lambda r: r["path"])
        ok = [r for r in rs if r["status"] == "ok"]
        print(f"{n}: {len(ok)}/{len(rs)} files, {sum(r['bytes'] for r in ok) / 1e6:.1f} MB")
        for s in ("missing", "failed"):
            for line in ranges([f"{r['path']} ({r['error']})" for r in rs if r["status"] == s]):
                print(f"  {s}: {line}")
    return 1 if broken or any(r["status"] == "failed" for r in results) else 0


if __name__ == "__main__":
    raise SystemExit(main())
