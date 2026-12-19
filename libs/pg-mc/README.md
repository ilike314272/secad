# pg-mc

Monte Carlo engine. It takes a [`Study`](../../proto/study.proto) (network, weather drivers, reliability, question) and returns a `Result` with `P(all targets | all givens)`, a standard error and per-element statistics. Built on [`pg-math`](../pg-math/README.md) as a shared library with a C interface: [`pgmc.h`](include/pgmc/pgmc.h). Python calls it through [`pgweb/engine.py`](../../python/pgweb/engine.py).

```powershell
cmake --preset clang
cmake --build --preset clang
ctest --preset clang
```

## What one step simulates

1. **Exogenous drivers:** mean, daily cycle and a mean-reverting Gaussian deviation, correlated between drivers. An observed driver follows its given path, and the others are drawn from the exact conditional distribution.
2. **Failure and repair:** a two-state Markov chain per generator and branch, using exact transition probabilities over the step. Weather and wear multiply the failure rate.
3. **Degradation:** wear drifts and diffuses from its initial value.
4. **Power flow:** DC, one balance per island. Generators share load in proportion to capacity; a shortage cuts load in proportion to demand.
5. **Cascade:** branches above their trip loading open, and the flow is solved again, for up to 20 rounds. Hitting that limit is counted in the result.
6. **Branch temperature:** follows loading and ambient temperature with a first-order lag.

## How it is fast

- 128 scenarios are stepped together (32 for networks above 512 buses and branches), so each kernel works on whole arrays that still fit in the L2 cache.
- The network matrix is factorized once. Up to 32 open branches are handled by a low-rank correction; islanding or more outages cause a full solve.
- Random numbers depend only on seed, scenario, step and element, so results are the same for any thread count.

## Limits

- DC flow only: no voltage, reactive power or losses. No unit commitment, ramping or operator action.
- Dense solver: at most 1,000 buses. 5,000 elements of each kind, 64 drivers, 8,784 steps.
- Importance sampling shifts driver inputs only, not failure draws.
- Very rare events need more scenarios or a shift. With no event seen, the result gives a 95% upper bound, not zero.
- The AVX-512 path has not run on real hardware.
