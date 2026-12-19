# Benchmarks

```powershell
python benchmarks/run.py --save build/bench.json
```

Name parts to run fewer: `math`, `network`, `probability`, `learning`, `engine`, `server`, `database`. Close other programs first.

## Desktop results, 2026-12-19

i7-12700F, 16 GB, Windows 11, Clang, AVX2, Python 3.14. Math kernels are in [pg-math](../libs/pg-math/README.md).

**Engine**, million scenario-steps per second:

| Network | 1 thread | 4 | 8 | 20 | Gain at 20 | 20, with voltages |
| --- | --- | --- | --- | --- | --- | --- |
| 9 buses | 5.6 | 20.5 | 33.1 | 60.6 | 10.8x | 9.3 |
| 100 buses | 0.89 | 2.99 | 5.23 | 7.60 | 8.5x | 0.53 |
| 400 buses | 0.148 | 0.54 | 0.82 | 1.35 | 9.1x | 0.058 |

Block size matters when all cores are busy, because hyperthreads share a cache. On a grid of 196 buses, 20 threads took 41 ms with 32 scenarios per block and 176 ms with 128. The sizes in `engine.cpp` were chosen on this PC; measure them again on EPYC.

**Against the engine before batched AC flow and the lane kernels** (commit `0bc74cd`), same studies and same results:

| Study | 1 thread | 20 threads |
| --- | --- | --- |
| 9 buses, DC | 1.4x | 1.2x |
| 9 buses, AC | 4.5x | 3.4x |
| 39 buses, DC | 3.3x | 1.8x |
| 39 buses, AC | 7.7x | 6.4x |
| 118 buses, DC | 2.8x | 3.4x |
| 118 buses, AC | 7.1x | 20x |
| 400 buses, DC | 2.1x | 2.0x |
| 2,000 buses, DC | 1.9x | 2.3x |
| 2,000 buses, AC | 7.4x | 7.0x |

The new engine also collects ranges and responses in this time. The only results that changed are overload probabilities of branches at exactly 100%, which rounding used to decide. On nine buses, one fell from 12.7% to 0.

**Regimes and uncertain numbers** cost little. The [Kentucky study](../python/pgdb/README.md#px-y-for-one-utility) has 30 units on one bus and runs on 20 threads at 43 million scenario-steps per second with one process per driver, the same with three regimes, and 37 million with 200 posterior draws. Older studies run within about 1% of the speed of the engine before these features (commit `3f506d9`) and give identical results.

**Probability models**, one thread:

| Task | Time |
| --- | --- |
| Fit a normal driver to 5 years of hourly data | 36 ms |
| The same, choosing the best distribution | 419 ms |
| Wear of 200 units, 500 readings each, by unit | 137 ms |
| First-passage probability at 10,000 times, uncertain drift | 32 ms |
| Rare failure by FORM | 0.40 ms |
| The same by subset simulation | 1.6 ms |

**Learning** (chains and networks run in parallel):

| Task | Time |
| --- | --- |
| Fit 2 regimes to 10,000 days, 16 starts | 0.90 s |
| Fit GARCH to the same | 22 ms |
| Posterior of the 2 regimes, 4 chains of 600 steps | 9.2 s |
| Posterior of a hierarchical count model, 50,000 rows in 50 groups, 4 chains of 800 steps | 13.4 s |
| Posterior of a Python function, 10 parameters, 4 chains of 1,000 steps | 0.28 s |
| Train 5 networks on 50,000 rows, 10 epochs | 0.28 s |
| SDE in Python functions, 10,000 paths of 1,000 steps | 91 ms |

**Network analysis**, one thread:

| Task | 118 buses | 2,000 | 25,000 |
| --- | --- | --- | --- |
| AC power flow, flat start | 0.53 ms | 14 ms | 169 ms |
| DC power flow | 0.10 ms | 2.3 ms | 27 ms |
| Every single outage, DC | 0.22 ms | 29 ms | not measured |
| Cheapest dispatch within line limits | 1.4 ms | 74 ms | not measured |

Times include the Python call. A critical clearing time on nine buses takes 5 ms by simulation and 0.13 ms from the energy function.

**Server**, 32 connections from 4 client processes on the same PC:

| Workers | Request | Requests per second | Median | 99% under |
| --- | --- | --- | --- | --- |
| 1 | icon.svg | 57,000 | 0.53 ms | 0.88 ms |
| 1 | main.js, gzip | 46,000 | 0.67 ms | 1.06 ms |
| 4 | icon.svg | 215,000 | 0.13 ms | 0.39 ms |
| 4 | main.js, gzip | 229,000 | 0.11 ms | 0.41 ms |

A 512-scenario, one-step study takes 0.7 ms from request to answer.

**Database:** 10.8 million indexed unit-days and 473,000 state-days, 1.2 GB. A full build takes about 10 minutes, measured while tests were also running.

| 100 neighbours | Open | One query | 500 at once, per second |
| --- | --- | --- | --- |
| State-days, disk | 25 ms | 0.90 ms | 6,800 |
| State-days, RAM | 37 ms | 0.91 ms | 7,300 |
| Unit-days, disk | 34 ms | 0.90 ms | 4,900 |
| Unit-days, RAM | 464 ms | 0.73 ms | 7,500 |

The compressed unit-day index finds 99.5% of the true neighbours. Disk figures are with the files already in the operating system's cache; a first query after a restart is slower and was not measured.
