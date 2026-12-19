"""Estimate P(a running unit trips | weather like this) from the most similar days on record.

    python python/pgdb/search.py --like TX 2021-02-15            # Uri, judged only by days before and after it
    python python/pgdb/search.py --like TX 2021-02-15 --set tmin=-25 tmin_anomaly=-30
    python python/pgdb/search.py --like TX 2021-02-15 --units --mode ram

From Python:
    with Analogs("states") as days:
        answer = days.estimate(days.features("TX", "2021-02-15"), k=200)

--mode disk maps the index and vectors from disk: it opens at once, and the operating system keeps only the
pages in use in memory. --mode ram loads them fully, for steady speed on a machine with room. Both give the
same answers. Only training days are indexed, so the held-out storms never find themselves.
"""
import argparse
import json
import sys
from pathlib import Path

import duckdb
import faiss
import numpy as np

ROOT = Path(__file__).resolve().parents[2]


class Analogs:
    def __init__(self, name, root=ROOT / "data/ml", mode="disk", nprobe=32, refine=4):
        """`nprobe`: lists searched by a compressed index. `refine`: candidates per neighbour re-ranked exactly."""
        if mode not in ("disk", "ram"):
            raise ValueError("mode must be disk or ram")
        self.root, self.folder, self.name = Path(root), Path(root) / name, name
        self.meta = json.loads((self.folder / "meta.json").read_text())
        self.columns = self.meta["columns"]
        self.mean, self.sd = np.array(self.meta["mean"], "f4"), np.array(self.meta["sd"], "f4")
        [path] = self.folder.glob("*.faiss")
        # FAISS for Windows has no on-disk inverted lists, but this flag maps any index without copying it.
        self.index = faiss.read_index(str(path), faiss.IO_FLAG_MMAP_IFC if mode == "disk" else 0)
        self.exact = path.stem == "flat"
        self.refine = refine
        if not self.exact:
            self.index.nprobe = min(nprobe, self.index.nlist)
            faiss.downcast_index(self.index.quantizer).hnsw.efSearch = max(64, 2 * nprobe)
        load = {"mmap_mode": "r"} if mode == "disk" else {}
        self.vectors = np.load(self.folder / "vectors.npy", **load)
        self.outcomes = np.load(self.folder / "outcomes.npy", **load)
        self.db = duckdb.connect()

    def close(self):
        self.db.close()
        self.index = self.vectors = self.outcomes = None  # releases the mapped files

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()

    def rows(self, where, values):
        """Row numbers and keys that match an SQL condition."""
        path = (self.folder / "keys.parquet").as_posix()
        return self.db.sql(f"SELECT file_row_number AS row, * EXCLUDE (file_row_number) FROM read_parquet('{path}', file_row_number = true) WHERE {where} ORDER BY row", params=values).to_arrow_table()

    def keys(self, rows):
        """Keys for these row numbers, in the order given."""
        found = self.rows(f"file_row_number IN ({','.join(str(int(r)) for r in rows)})", [])
        return found.take(np.searchsorted(found["row"].to_numpy(), rows))

    def features(self, state, date):
        """Features, in natural units, of a state on a day. For unit-days, the average over that day's units."""
        found = self.rows("state = ? AND date = CAST(? AS DATE)", [state, str(date)]).column("row").to_numpy()
        if not len(found):
            raise LookupError(f"no data for {state} on {date}")
        return dict(zip(self.columns, (np.mean(self.vectors[found], 0) * self.sd + self.mean).tolist()))

    def scale(self, features):
        unknown = set(features) ^ set(self.columns)
        if unknown:
            raise KeyError(f"missing or unknown features: {', '.join(sorted(unknown))}")
        return ((np.array([features[f] for f in self.columns], "f4") - self.mean) / self.sd)[None]

    def search(self, x, k):
        """Squared distances and row numbers of the k nearest training rows, for scaled float32 queries."""
        k = min(k, self.index.ntotal)
        if self.exact:
            return self.index.search(x, k)
        _, rough = self.index.search(x, min(k * self.refine, self.index.ntotal))
        distance, row = np.full((len(x), k), np.inf, "f4"), np.full((len(x), k), -1)
        for i, candidates in enumerate(rough):
            candidates = np.sort(candidates[candidates >= 0])  # in file order, which is kinder to a disk
            d = ((self.vectors[candidates] - x[i]) ** 2).sum(1)
            best = np.argsort(d, kind="stable")[:k]
            distance[i, :len(best)], row[i, :len(best)] = d[best], candidates[best]
        return distance, row

    def estimate(self, features, k=200):
        distance, row = (a[0] for a in self.search(self.scale(features), k))
        distance, row = distance[row >= 0], row[row >= 0]
        at_risk, events = self.outcomes[row].T.astype("f8")
        p = events.sum() / at_risk.sum()
        # Units on one day share their weather, so days, not units, are the independent samples.
        n = len(row)
        residual = events - p * at_risk
        error = np.sqrt((residual ** 2).sum() * n / max(1, n - 1)) / at_risk.sum()
        return {"probability": p, "standard_error": error, "days": n, "at_risk": int(at_risk.sum()), "events": int(events.sum()), "nearest": float(np.sqrt(distance[0])),
                "farthest": float(np.sqrt(distance[-1])), "rows": row}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--like", nargs=2, metavar=("STATE", "DATE"), required=True, help="start from this state's weather on this day")
    p.add_argument("--set", nargs="*", default=[], metavar="FEATURE=VALUE", help="change features, in °C and hours")
    p.add_argument("--units", action="store_true", help="search single units rather than whole states")
    p.add_argument("--mode", choices=("disk", "ram"), default="disk")
    p.add_argument("-k", type=int, default=200, help="neighbours")
    p.add_argument("--data", type=Path, default=ROOT / "data/ml")
    o = p.parse_args(argv)
    if o.k < 1:
        p.error("-k must be at least 1")
    sys.stdout.reconfigure(encoding="utf-8")
    with Analogs("unit_days" if o.units else "states", o.data, o.mode) as a:
        try:
            x = a.features(*o.like)
            for item in o.set:
                name, _, value = item.partition("=")
                if name not in x:
                    p.error(f"unknown feature {name}; choose from {', '.join(a.columns)}")
                x[name] = float(value)
        except (LookupError, ValueError) as e:
            p.error(str(e))
        r = a.estimate(x, o.k)
        print("Looking for: " + ", ".join(f"{f} {v:.3g}" for f, v in x.items()))
        print(f"P(trip in a day | weather like this) = {r['probability']:.2%} ± {r['standard_error']:.2%}  ({r['events']:,} of {r['at_risk']:,} unit-days, {r['days']} neighbours)")
        if r["nearest"] > 1:
            print(f"Warning: even the closest match is {r['nearest']:.1f} standard deviations away. History has nothing like this, so treat the estimate as extrapolation.")
        print("Closest:")
        for row in a.keys(r["rows"][:5]).to_pylist():
            print("  " + "  ".join(str(row[c]) for c in row if c not in ("row", "split")))


if __name__ == "__main__":
    main()
