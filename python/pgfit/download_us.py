"""Download the starter US datasets into data/raw (git-ignored).

Standard library only. Safe to rerun: finished files are skipped.

    python python/pgfit/download_us.py [--only ghcnd eia930 nrc caiso]

Every file is checked by content, because some hosts answer a missing file with
an HTML page and a success status. Results go to data/raw/manifest.json.
See docs/agents/data-us.md for what each dataset contains.
"""

import argparse
import datetime as dt
import gzip
import hashlib
import json
import time
import urllib.error
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

RAW = Path(__file__).resolve().parents[2] / "data" / "raw"
CAISO_FIRST = dt.date(2021, 6, 17)  # earliest report found
REFUSED = set()  # hosts that answered 401, 403 or 429: stop asking them
NRC = "https://www.nrc.gov/reading-rm/doc-collections/event-status/reactor-status"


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


def check_nrc(p):
    if not p.read_bytes()[:40].lstrip(b"\xef\xbb\xbf").startswith(b"ReportDt|Unit|Power"):
        raise ValueError("not a reactor status file")


def check_xlsx(p):
    with zipfile.ZipFile(p) as z:
        if z.testzip() or "xl/workbook.xml" not in z.namelist():
            raise ValueError("not a valid workbook")


def jobs(today):
    """Yield (dataset, url, relative path, check, refresh)."""
    yield ("ghcnd", "https://www.ncei.noaa.gov/pub/data/ghcn/daily/by_station/USW00093821.csv.gz",
           "ghcnd/USW00093821.csv.gz", check_gzip, False)
    yield ("eia930", "https://s3.us-west-2.amazonaws.com/pudl.catalyst.coop/stable/core_eia930__hourly_operations.parquet",
           "eia930/core_eia930__hourly_operations.parquet", check_parquet, False)
    for y in range(1999, today.year):
        yield "nrc", f"{NRC}/{y}/{y}powerstatus.txt", f"nrc/{y}powerstatus.txt", check_nrc, False
    yield ("nrc", f"{NRC}/powerreactorstatusforlast365days.txt", "nrc/last365days.txt", check_nrc, True)
    d = CAISO_FIRST
    while d < today:
        name = f"curtailed-non-operational-generator-prior-trade-date-report-{d:%Y%m%d}.xlsx"
        yield "caiso", f"https://www.caiso.com/documents/{name}", f"caiso/{d.year}/{name}", check_xlsx, False
        d += dt.timedelta(days=1)


def fetch(job, tries=4):
    dataset, url, rel, check, refresh = job
    out = RAW / rel
    host = url.split("/")[2]
    rec = {"dataset": dataset, "url": url, "path": rel}
    if out.exists() and not refresh:
        return rec | {"status": "ok", "bytes": out.stat().st_size, "sha256": sha256(out),
                      "retrieved": dt.datetime.fromtimestamp(out.stat().st_mtime, dt.timezone.utc).isoformat(timespec="seconds")}
    if host in REFUSED:
        return rec | {"status": "failed", "error": "skipped: host refused an earlier request"}
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".part")
    err = ""
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "pgfit-download/1.0"})
            with urllib.request.urlopen(req, timeout=90) as r, open(tmp, "wb") as f:
                want = r.headers.get("Content-Length")
                while chunk := r.read(1 << 20):
                    f.write(chunk)
            if want and tmp.stat().st_size != int(want):
                raise ValueError("short download")
            check(tmp)
            tmp.replace(out)
            return rec | {"status": "ok", "bytes": out.stat().st_size, "sha256": sha256(out),
                          "retrieved": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")}
        except urllib.error.HTTPError as e:
            err = f"HTTP {e.code}"
            if e.code in (401, 403, 429):
                REFUSED.add(host)
            if e.code in (401, 403, 404, 429):
                break
        except Exception as e:  # network or content problem: retry
            err = f"{type(e).__name__}: {e}"
        time.sleep(2 ** i)
    tmp.unlink(missing_ok=True)
    return rec | {"status": "missing" if err == "HTTP 404" else "failed", "error": err}


def sha256(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", nargs="+", choices=["ghcnd", "eia930", "nrc", "caiso"])
    a = ap.parse_args()
    todo = [j for j in jobs(dt.date.today()) if not a.only or j[0] in a.only]
    RAW.mkdir(parents=True, exist_ok=True)
    path = RAW / "manifest.json"
    old = {r["path"]: r for r in json.loads(path.read_text())} if path.exists() else {}
    done = 0
    with ThreadPoolExecutor(4) as ex:  # four at a time, to be polite
        for r in ex.map(fetch, todo):
            old[r["path"]] = r
            done += 1
            if done % 200 == 0:
                print(f"{done}/{len(todo)}", flush=True)
    path.write_text(json.dumps(sorted(old.values(), key=lambda r: r["path"]), indent=1))
    bad = 0
    for ds in dict.fromkeys(j[0] for j in todo):
        rs = [r for r in old.values() if r["dataset"] == ds]
        ok = [r for r in rs if r["status"] == "ok"]
        bad += sum(r["status"] == "failed" for r in rs)
        print(f"{ds}: {len(ok)}/{len(rs)} files, {sum(r['bytes'] for r in ok) / 1e6:.1f} MB")
        for r in [r for r in rs if r["status"] != "ok"][:40]:
            print(f"  {r['status']}: {r['path']} ({r['error']})")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
