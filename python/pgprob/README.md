# pgprob

Finds the distribution behind a time series, or assumes one, and turns it into inputs for a study: weather drivers, wear and failure rates. Python interface to [`pg-prob`](../../libs/pg-prob/README.md); it needs NumPy and the compiled library. The editor offers the driver and wear fits under "Fit to a data file".

Run these from the `python` folder:

```powershell
python -m pgprob driver weather.csv --column wind_mps --distribution auto
```
```powershell
python -m pgprob wear readings.csv --column loss_mw --unit transformer --maintenance reset --limit 5
```
```powershell
python -m pgprob failures failures.csv --column age_years --observed 40
```

| Question | Function |
| --- | --- |
| Which distribution fits, and how well? | `fit`, `compare`, `fit_tail` |
| How does a driver vary over time? | `fit_driver` |
| How fast does a component wear, and when does it reach a limit? | `fit_wear`, `first_passage`, `Wear.life` |
| How do units of a fleet differ? | `fit_fleet`: weak data are pulled toward the fleet's mean |
| Do repaired units fail more with age? | `fit_failures` (Crow–AMSAA) |
| How fast does transformer insulation age? | `aging_factor` (IEEE C57.91) |
| How likely is a rare failure given a margin function? | `form`, `subset` |
| Which input matters most? | `variance_shares` (Sobol) |
| How many components fail at once? | `count`, `at_least` |
| Does a series switch between regimes, or come in bursts? | `stress.fit_regimes`, `stress.fit_garch`, `stress.fit_path`; the lowest BIC wins |
| Which parameters do the data allow? | `learn.sample` (MCMC, for any log density with a gradient), `stress.sample_regimes`, `stress.fit_garch(chains=4)` |
| How do events depend on conditions, and how does that differ between groups? | `hazard.fit_hazard`, a Bayesian hierarchical count model |
| What does the model miss? | `learn.Net`, small neural networks on top of it, as an `offset` |
| How does an equation with noise and jumps evolve? | `learn.sde` (Milstein's method) |
| How sure is a probability or a prediction? | `binomial_interval`, `conformal` |

## Choosing a distribution for a driver

| `distribution` | Use |
| --- | --- |
| `normal` | The default |
| A family name | You assume the shape; its parameters are fitted |
| `auto` | The family with the lowest AIC |
| `empirical` | The data's own quantiles. Cannot exceed what was observed |

The fit uses all the data. As a check, it is repeated on the first 70%, and `coverage` reports how much of the rest falls in that fit's 90% band. Well below 90% means that the past does not describe the future: a trend, a season, or the wrong shape.

## Checking a fit by MCMC

`Chains.settled` is true if all R-hat values are below 1.02, every parameter has more than 100 effective draws, and at most one draw in 1,000 diverged. Do not use draws that have not settled. `summary()` prints the numbers.

Regimes are found by EM from 16 random starts, because a single start can end in a poor fit. More regimes always fit better, so compare them by BIC and on later data. `score` gives the log density of each value given the past, and `calibration` how far the predicted chances are from the observed shares.

## Read before using the numbers

- **Autocorrelated readings are worth fewer.** `effective` is the number of independent values that would say as much.
- **FORM assumes one failure region with a nearly flat edge.** Check it with `subset`, whose relative error is a lower bound.
- `conformal` assumes that new errors are like the held-out ones.
- Readings need a time for each row. Two readings of one unit at the same time are refused.
