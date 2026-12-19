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
| `trips.json` | the fitted trip model, from `fit.py` |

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

## Trip model

```powershell
python python/pgdb/fit.py
```
```powershell
python python/pgdb/fit.py --show TX 2021-02-15 --capacity 300
```

The first command fits a trip rate per unit and day (4 minutes) and saves `trips.json`. The second prints failure rates and weather effects in the form a study uses. `Model.load().reliability(...)` returns them as a `Reliability` message. The model has the same form as the engine: the log of the rate is a sum of state, season, weather and unit effects.

## How well it predicts

Reduction in log loss against one fixed trip rate (higher is better). None of these days were used in fitting.

| Method | 2024 onward | Uri and Elliott |
| --- | --- | --- |
| 500 most similar state-days, any state | 0.7% | not measured |
| Average for the state and month | 1.5% | 1.1% |
| Model with weather | 1.7% | 4.8% |
| Model with weather and the unit's past | **17.5%** | **16.0%** |

- **The unit's own past matters most:** recent trips, output the day before and days without a stop. Weather adds little on ordinary days, more in storms.
- **The neighbour estimate is not a forecast.** It does not know which state, and so which fleet, a day belongs to.
- **Calibration:** good for the lower half of unit-days (1.8% predicted and observed), 18 to 21% too low in the next tenths, and too high at the very top: 67% predicted, 49% observed, for the top 0.1%.
- **Severe storms are still underestimated.** Texas, 15 February 2021: 32 trips expected, 59 happened. 27 December 2022: 11 expected, 43 happened.
- Single weather coefficients are hard to read on their own, because the weather terms overlap. Some are negative. Use them together.

## Trips cluster more than weather explains

On later years, trips per state-day vary 3.4 times as much as they would if units failed independently given the model (2.0 times in training years). Ignoring this makes joint failures look too rare. A random term shared by all units of a state, with standard deviation 0.52 in the log rate, explains the training figure; later years suggest 0.61. `Model.shared_driver(id)` returns it as a study driver, and `reliability(..., shared=id)` links a unit to it. How long such a spell lasts was not fitted; the default is 24 hours.
