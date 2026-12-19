# pg-mc

Monte Carlo engine. It takes a [`Study`](../../proto/study.proto) (network, weather drivers, reliability, question) and returns a `Result` with `P(X | Y)`, the probability of all targets given all givens, `P(Y)`, their product `P(X, Y)`, standard errors, per-element statistics and the range of each outcome. Built on [`pg-math`](../pg-math/README.md), [`pg-grid`](../pg-grid/README.md) and [`pg-prob`](../pg-prob/README.md) as a shared library with a C interface: [`pgmc.h`](include/pgmc/pgmc.h). Python calls it through [`pgweb/engine.py`](../../python/pgweb/engine.py).

```powershell
cmake --preset clang
cmake --build --preset clang
ctest --preset clang
```

## What one step simulates

1. **Exogenous drivers:** mean, daily cycle and a mean-reverting deviation, correlated between drivers. The deviation is Gaussian, follows one of eight families, or follows quantiles taken from data. An observed driver follows its given path, and the others are drawn from the exact conditional distribution.
   A Gaussian driver may instead follow **regimes**, such as cold spells, that the whole study shares, or a **GARCH** process, whose quiet and wild periods cluster. The average and the spread may have a yearly cycle.
2. **Failure and repair:** a two-state Markov chain per generator and branch, using exact transition probabilities over the step. Weather and wear multiply the failure rate.
3. **Degradation:** wear grows from its initial value as a Wiener process (may recover) or a gamma process (never decreases). It can raise the failure rate. With a wear limit, the component fails on reaching it, and a repair sets the wear back to 0. An uncertain drift is drawn once per scenario.
4. **Power flow:** one balance per island. The cheapest generators run first; equal costs share in proportion to capacity. A shortage cuts load in proportion to demand. Flows are DC, with taps and phase shifts.
   With `run.ac`, voltages, reactive power and losses follow from a full AC flow with generator reactive limits. The unit that produces most in each island covers the losses. If no solution exists, the step counts as a **voltage collapse**: its voltages are 0, its line loadings come from the DC flow, and its load still counts as served.
5. **Cascade:** branches above their trip loading open, and the flow is solved again, for up to 20 rounds. Hitting that limit is counted in the result.
6. **Branch temperature:** follows loading and ambient temperature with a first-order lag.

## What the result answers

- **Success conditions:** at least, at most, or between two values; at the end, in any step or in every step.
- **Range:** for each condition, the quantiles of the value that decides it, and how the probability of success changes with the threshold. One run therefore answers for every threshold between the 2.5% and 97.5% quantiles. The quantiles come every 2.5%, so beyond those, set the threshold and run again.
- **Stress × success:** for each driver, the probability of 12 ranges of its value, and of success in each. The products add up to the probability of success over all weather.
- **Credible range:** numbers of the study may be **uncertain**, given as draws from a posterior. Scenario `s` uses draw `s mod S`, the same one for all numbers, so their correlation is kept. The result then has a 90% range for each probability. The spread between draws minus what sampling alone would cause is the part that only better data can reduce.
- **Response:** the probability of success at low to high values of each driver.
- **Importance:** the probability of success given that a branch or generator was out in some step. These are associations, not effects: bad weather causes both.

Ranges and responses use the first 65,536 scenarios of a longer run.

## How it is fast

- 8 to 128 scenarios are stepped together, fewer on larger networks, so each kernel works on whole arrays that still fit in a core's cache when all cores are busy.
- The sparse network matrix is factorized once. Up to 32 open branches are handled by a low-rank correction; islanding or more outages factor it again with the same pivot order.
- The AC flow starts from the DC angles and solves eight scenarios with the same open branches at once. It still costs 6.5 times as much as DC on 9 buses and 23 times on 400.
- Random numbers depend only on seed, scenario, step and element, so results are the same for any thread count.

## Rare events

- **Weather:** a driver's `shift` moves its random input toward extremes.
- **Failures:** `failure_boost` multiplies failure probabilities in half of the scenarios. Every scenario is weighted as a draw from the mixture, so the boost alone never gives a weight above 2. Three of four units failing on one day, about 1 in 12 million, comes out with a standard error of 1% from 400,000 scenarios.

Both are corrected for exactly. Check the effective sample size in the result.

## Limits

- A branch counts as overloaded above its rating by more than one part in a billion. Without that tolerance, rounding decides for a branch at exactly 100%.
- Dispatch ignores line limits, ramping, start-up and operator action. [`pggrid.dispatch`](../../python/pggrid/README.md) respects line limits, ramps and storage, outside the simulation.
- No frequency or rotor dynamics inside a step; [`pg-grid`](../pg-grid/README.md) has them as separate calculations.
- At most 20,000 buses, 50,000 elements of each kind, 64 drivers, 8 regimes, 8,784 steps.
- Drivers with regimes or GARCH cannot follow an observed path or have another distribution than the normal one. GARCH holds for one step length only, and so do regimes given as chances per `regime_hours`.
- A credible range needs at least 20 scenarios per draw. With few per draw, it is rough.
- Units are on or off; partial losses need a lower capacity. There are no failures with a common cause, which decided [the Elliott case](../../docs/elliott/report.pdf).
- Failures are independent given the drivers. Real trips are not quite: see [pgdb](../../python/pgdb/README.md#trips-cluster-more-than-weather-explains) for a shared driver that corrects this.
- Networks imported from snapshots may collapse under merit-order dispatch, because it differs from the dispatch they were solved with.
- Very rare events need more scenarios, a shift or a boost. With no event seen, the result gives a 95% upper bound, not zero.
- The AVX-512 path has not run on real hardware.
