# pg-prob

Distributions, time-series fits, degradation and first-passage models, built on [`pg-math`](../pg-math/README.md). C interface: [`pgprob.h`](include/pgprob/pgprob.h). It is built twice: as a static library inside the [engine](../pg-mc/README.md), and as `pg_prob` in `build/*/bin` for [Python](../../python/pgprob/README.md).

| File | Does |
| --- | --- |
| `distributions.cpp` | Eight families: tail probabilities, quantiles, maximum likelihood fits, distance from data; incomplete gamma and beta functions; exact binomial intervals; number of failures among independent components |
| `processes.cpp` | Mean-reverting series with a daily cycle and gaps; wear as a Wiener or gamma process; probability that wear reaches a limit in time |
| `learning.cpp` | MCMC (the No-U-Turn sampler), a hierarchical count model, small neural networks, stochastic differential equations with jumps |

## Models

- **Family:** normal, lognormal, Weibull, gamma, Gumbel, GEV, GPD, Student. `pgprob.h` defines location, scale and shape for each.
- **Series:** `x(t) = mean + swing cos(2π (t − peak) / 24) + deviation`. The deviation is an Ornstein–Uhlenbeck process, so readings may be unevenly spaced.
- **Wiener wear** drifts, may recover, and is read with error. Readings are split into segments at maintenance, and covariates can be removed.
- **Gamma wear** never decreases. It is read without error.
- **First passage** includes the uncertainty of the drift.
- **Counts:** negative binomial, with effects that differ between groups and are pulled toward their mean. The sampler starts from the most likely values and uses the centred form, which suits groups with many events. With few events per group it can get stuck; check for divergent steps.
- **Networks** have tanh layers and are trained with Adam. They return the weights that did best on held-out rows.

## Limits

- The daily cycle is one cosine. Seasons and trends must be removed first.
- Families are fitted to values as if independent. The Python layer corrects the errors for autocorrelation; the C functions do not.
- A fitted family says little beyond the range of its data. Use a tail fit there, and distrust both.
