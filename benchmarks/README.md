# Benchmarks

```powershell
python benchmarks/run.py --save build/bench.json
```

Name parts to run fewer: `math`, `network`, `engine`, `server`, `database`. Close other programs first.

## Desktop results, 2026-12-19

i7-12700F, 16 GB, Windows 11, Clang, AVX2, Python 3.14. Math kernels are in [pg-math](../libs/pg-math/README.md).

**Engine**, million scenario-steps per second:

| Network | 1 thread | 4 | 8 | 20 | Gain at 20 | 20, with voltages |
| --- | --- | --- | --- | --- | --- | --- |
| 9 buses | 4.0 | 14.9 | 22.9 | 42.6 | 10.7x | 2.5 |
| 100 buses | 0.33 | 1.18 | 2.02 | 3.08 | 9.3x | 0.105 |
| 400 buses | 0.065 | 0.24 | 0.40 | 0.61 | 9.4x | 0.012 |

With blocks of 512 scenarios, the two larger networks stopped at about 3.3x: each thread's arrays overflowed its L2 cache. Measure block sizes again on EPYC, where the caches differ.

**Network analysis**, one thread:

| Task | 118 buses | 2,000 | 25,000 |
| --- | --- | --- | --- |
| AC power flow, flat start | 0.54 ms | 15 ms | 169 ms |
| DC power flow | 0.11 ms | 2.4 ms | 27 ms |
| Every single outage, DC | 0.23 ms | 31 ms | not measured |
| Cheapest dispatch within line limits | 1.4 ms | 76 ms | not measured |

Times include the Python call. A critical clearing time on nine buses takes 8 ms by simulation and 0.2 ms from the energy function.

**Server**, 32 connections from 4 client processes on the same PC:

| Workers | Request | Requests per second | Median | 99% under |
| --- | --- | --- | --- | --- |
| 1 | icon.svg | 59,000 | 0.52 ms | 0.84 ms |
| 1 | main.js, gzip | 49,000 | 0.63 ms | 0.97 ms |
| 4 | icon.svg | 242,000 | 0.11 ms | 0.37 ms |
| 4 | main.js, gzip | 204,000 | 0.12 ms | 0.44 ms |

A 512-scenario, one-step study takes 0.6 ms from request to answer.

**Database:** 10.8 million indexed unit-days and 473,000 state-days, 1.2 GB. A full build takes about 10 minutes, measured while tests were also running.

| 100 neighbours | Open | One query | 500 at once, per second |
| --- | --- | --- | --- |
| State-days, disk | 25 ms | 0.90 ms | 6,800 |
| State-days, RAM | 37 ms | 0.91 ms | 7,300 |
| Unit-days, disk | 34 ms | 0.90 ms | 4,900 |
| Unit-days, RAM | 464 ms | 0.73 ms | 7,500 |

The compressed unit-day index finds 99.5% of the true neighbours. Disk figures are with the files already in the operating system's cache; a first query after a restart is slower and was not measured.
