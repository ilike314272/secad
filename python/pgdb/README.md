# Machine-learning database

Turns the downloaded files in `data/raw` into Parquet tables, a DuckDB catalogue and FAISS indexes in `data/ml`, which is git-ignored.

```powershell
python -m pip install -r requirements.txt
```
```powershell
python python/pgdb/build.py
```
```powershell
python python/pgdb/search.py --like TX 2021-02-15
```

It needs `noaa_yearly` or `ghcnd/by_year`, and two files from `pudl`; see [data-us.md](../../docs/agents/data-us.md).

| Output | One row per |
| --- | --- |
| `weather/<year>.parquet` | state and day: median low, median high, mean precipitation |
| `units/<year>.parquet` | generating unit and day: hours on, energy, inferred trips |
| `states/` | state and day: weather features, units at risk, units that tripped |
| `unit_days/` | unit that ran all the day before, and day: weather plus unit features |
| `grid.duckdb` | views over the Parquet files |

`states/` and `unit_days/` each hold `vectors.npy` and `outcomes.npy` (memory-mappable), `keys.parquet` in the same row order, the scaling in `meta.json`, and one FAISS index.

## Design

- **DuckDB** scans and joins one year at a time, with a memory limit, spilling to disk. **PyArrow** streams batches from DuckDB into the arrays. Nothing is copied through Python objects.
- **FAISS on disk or in RAM:** `--mode disk` maps the index and vectors, so only the pages in use take memory. `--mode ram` loads them. Answers are identical. FAISS's own on-disk lists are not in the Windows build, so mapping is used instead.
- Sets under a million rows are searched exactly. Larger ones use 8-bit compressed lists, and the candidates are re-ranked with the exact vectors.
- Finished years are skipped. A changed input file or `VERSION` rebuilds what depends on it. Files are renamed into place only when complete.

## Read before using the numbers

- **Trips are inferred** from hourly output, so they include quick planned stops. Treat probabilities as relative, not as outage rates.
- **Splits:** 2024 onward is for validation. Uri (8–21 February 2021) and Elliott (20–27 December 2022) are held out. Neither is ever indexed or used for scaling.
- **Same-day weather** is used as a feature. This estimates a conditional probability given weather, not a forecast made the day before.
- Extreme days have few similar days. `search.py` warns when the nearest match is more than one standard deviation away.
- Only fossil units that report to EPA are covered: no wind, solar, hydro or nuclear.

## How well it predicts

Tested on 2024 onward, as the reduction in log loss against one fixed trip rate (higher is better):

| Method | Gain |
| --- | --- |
| Average for the state and month | 1.5% |
| 500 most similar state-days, any state | 0.7% |

**Similar weather alone predicts worse than a plain state-and-month average**, because the weather features do not say which state, and so which fleet, a day belongs to. Use these tables to train a model that has both. Do not use the neighbour estimate as a forecast.

Uri shows the same limit: for Texas on 15 February 2021 the neighbours suggest 4.7%, but 59 of 224 units at risk (26%) tripped.
