# pg-mc

Monte Carlo engine. It takes a [`Study`](../../proto/study.proto) (network, weather drivers, reliability, question) and returns a `Result` with `P(all targets | all givens)`, a standard error and per-element statistics. Built on [`pg-math`](../pg-math/README.md) and [`pg-grid`](../pg-grid/README.md) as a shared library with a C interface: [`pgmc.h`](include/pgmc/pgmc.h). Python calls it through [`pgweb/engine.py`](../../python/pgweb/engine.py).

```powershell
cmake --preset clang
cmake --build --preset clang
ctest --preset clang
```

## What one step simulates

1. **Exogenous drivers:** mean, daily cycle and a mean-reverting Gaussian deviation, correlated between drivers. An observed driver follows its given path, and the others are drawn from the exact conditional distribution.
2. **Failure and repair:** a two-state Markov chain per generator and branch, using exact transition probabilities over the step. Weather and wear multiply the failure rate.
3. **Degradation:** wear drifts and diffuses from its initial value.
4. **Power flow:** one balance per island. The cheapest generators run first; equal costs share in proportion to capacity. A shortage cuts load in proportion to demand. Flows are DC, with taps and phase shifts.
   With `run.ac`, voltages, reactive power and losses follow from a full AC flow with generator reactive limits. The unit that produces most in each island covers the losses. If no solution exists, the step counts as a **voltage collapse**: its voltages are 0, its line loadings come from the DC flow, and its load still counts as served.
5. **Cascade:** branches above their trip loading open, and the flow is solved again, for up to 20 rounds. Hitting that limit is counted in the result.
6. **Branch temperature:** follows loading and ambient temperature with a first-order lag.

## How it is fast

- 128 scenarios are stepped together (32 above 512 buses and branches, 8 above 4,096), so each kernel works on whole arrays that still fit in the L2 cache.
- The sparse network matrix is factorized once. Up to 32 open branches are handled by a low-rank correction; islanding or more outages factor it again with the same pivot order.
- The AC flow starts from the DC angles and is solved per scenario, so it costs 17 times as much on 9 buses and about 50 times on 400.
- Random numbers depend only on seed, scenario, step and element, so results are the same for any thread count.

## Rare events

- **Weather:** a driver's `shift` moves its random input toward extremes.
- **Failures:** `failure_boost` multiplies failure probabilities in half of the scenarios. Every scenario is weighted as a draw from the mixture, so the boost alone never gives a weight above 2. Three of four units failing on one day, about 1 in 12 million, comes out with a standard error of 1% from 400,000 scenarios.

Both are corrected for exactly. Check the effective sample size in the result.

## Limits

- Dispatch ignores line limits, ramping, start-up and operator action. [`pggrid.dispatch`](../../python/pggrid/README.md) respects line limits, ramps and storage, outside the simulation.
- No frequency or rotor dynamics inside a step; [`pg-grid`](../pg-grid/README.md) has them as separate calculations.
- At most 20,000 buses, 50,000 elements of each kind, 64 drivers, 8,784 steps.
- Failures are independent given the drivers. Real trips are not quite: see [pgdb](../../python/pgdb/README.md#trips-cluster-more-than-weather-explains) for a shared driver that corrects this.
- Networks imported from snapshots may collapse under merit-order dispatch, because it differs from the dispatch they were solved with.
- Very rare events need more scenarios, a shift or a boost. With no event seen, the result gives a 95% upper bound, not zero.
- The AVX-512 path has not run on real hardware.
