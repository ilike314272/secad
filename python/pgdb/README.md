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
| `joint.json` | results of `joint.py` |

[`elliott.py`](elliott.py) writes to `docs/elliott/results` instead.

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

## P(X, Y) for one utility

```powershell
python python/pgdb/joint.py
```

This fits the stress and the success of Louisville Gas & Electric and Kentucky Utilities, multiplies them, and writes the study that the editor offers as **Kentucky, from data** (about a minute). Success `X`: the utility's own units cover demand on each of 14 days from 11 January. Stress `Y`: a low of −15 °C or less on one of them.

| | Probability | 90% credible range |
| --- | --- | --- |
| `P(Y)` | 21.8% | 20.8 to 22.9% |
| `P(X \| Y)` | 70.4% | 61.9 to 78.8% |
| `P(X, Y)` | 15.4% | 13.3 to 17.6% |

`P(X, Y) = P(X | Y) P(Y)` always holds. That weather is not caused by the grid is what allows drawing the weather first and the outages after it.

**Do not read these as blackout risks.** Two kinds of error pull in opposite directions:

- **Too pessimistic:** imports and reserves are left out, some planned stops count as trips, and the demand is that of the whole balancing area, part of which others may supply.
- **Too optimistic:** there are no failures with a common cause, no partial losses, and no network. On 23 December 2022 these decided the day; see [the Elliott study](#the-elliott-study).

### The stress

Daily lows of Kentucky, 10,592 days up to 2023. The 1,078 later days only test. Uri and Elliott were held out throughout.

| Model | BIC above the best | Log score on later days | Calibration gap | Days below the predicted 1% |
| --- | --- | --- | --- | --- |
| Climatology | – | −1.477 | 0.062 | 0.83% |
| One process | 1,683 | −1.025 | 0.073 | 1.95% |
| GARCH | 1,625 | −1.012 | 0.077 | 2.04% |
| 2 regimes | 757 | −0.940 | **0.030** | 0.74% |
| **3 regimes**, used | **0** | **−0.902** | 0.042 | 1.02% |

Over 32 years, 22% had a low of −15 °C or less in these two weeks; the model gives 21.8%. For −10 °C it gives 62% against 69%, and for −20 °C 2.9% against none.

### The success

Trips of units that run most of the year, all states since 2015: 145,466 state-days with 82,391 trips.

| Log score per state-day | 2024 onward | Uri and Elliott |
| --- | --- | --- |
| This model | −0.8891 | −0.9102 |
| Average for the state and month | −0.8882 | −0.9156 |
| Neural networks on top | **−0.8871** | **−0.9087** |

- **On ordinary days, weather adds nothing** over the average for the state and month. In the two storms it helps a little. The networks gain 0.002 at most, so the study does not use them.
- **The slope for cold has the wrong sign in places.** Trips rise with cold below −10 °C in all states, but fall in Kentucky below 0 °C and everywhere below −20 °C. Perhaps units are kept running when demand is high. Do not trust a single slope.
- **Elliott is underestimated:** on 23 December 2022, 3 of 30 units tripped in Kentucky; the model expected 0.5, with a 90% range of 0 to 2.
- Success falls with cold mostly because **demand rises**: by 86 MW per °C below 8 °C, and by 47 more below −4 °C. A fit to the years before 2024 was 617 MW too low on 28 later days below −12 °C. The study uses a fit to all days, which is right on average there but has not been tested on new ones.

### The product

| Daily lows of | `P(X \| Y)` | 90% credible range |
| --- | --- | --- |
| A mild January week, down to −6.7 °C | 99.3% | 98.7 to 99.7% |
| Uri, down to −13.3 °C | 85.9% | 78.5 to 91.2% |
| Elliott, down to −20.6 °C | 46.4% | 37.8 to 54.5% |

The last line uses today's units and a demand fit that includes the storm. It is not a forecast of that day; the next section has one.

A rare event, 2,000 MW short, comes out the same from 2 million plain scenarios (3.76 ± 0.14 in 10,000) as from 500,000 weighted ones (3.77 ± 0.28).

## The Elliott study

```powershell
python python/pgdb/elliott.py
```

This fits the same models to nothing later than 30 November 2022, for the units of that time, and asks about the storm. It takes about a minute and a half and writes every number and figure of the [report](../../docs/elliott/report.pdf).

| Told to the model | Own units cover demand on 23 December | 90% credible range |
| --- | --- | --- |
| Only the temperatures | 97% | 96 to 98% |
| Also the units already broken | 86% | 82 to 90% |
| Also the loss of gas pressure, 767 MW | 41% | 37 to 45% |
| Also two frozen coal units, 389 MW | 15% | 13 to 18% |

Own units were 1,437 MW short. With only the temperatures, the model gave that a chance of 0.03%. In the whole country 88 units tripped that day, where it expected 30 (18 to 45).
