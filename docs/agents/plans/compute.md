# Compute plan: Alder Lake desktop and EPYC c8a.48xlarge

Status: plan; numbers marked *target* are goals. The kernels exist in [`pg-math`](../../../libs/pg-math/README.md), with desktop timings. Nothing has run on EPYC.

## Roles

The desktop only builds caches. The EPYC instance runs the Monte Carlo. The browser only displays.

| Workload | Desktop | EPYC | Browser |
| --- | --- | --- | --- |
| Ingest and reduce raw data to sufficient statistics | Yes | | |
| Fit seasonal, OU, tail and fragility parameters | Yes | Large hierarchies only | |
| Network preprocessing: ordering, factorization, selected PTDF/LODF rows | Yes, up to the memory limit | Large cases | |
| Transition-matrix, rating and energy-barrier tables | Yes | | |
| Surrogate training (RTX 3060) | Yes | Generates the labels | |
| Baking web tiles from finished results | Yes | | |
| Replay of one scenario by id, and tests | Yes | | |
| **Production Monte Carlo, cascades, rare events** | **No** | **Yes** | |
| AC and DAE solves for flagged samples | Replay only | Yes | |
| Rendering and scrubbing cached results | | | Yes |
| Small illustrative simulator | | | Yes, labelled as such |

This reads "only running certain workload for caching to desktop" as: the desktop is limited to jobs whose output is a reusable cache artifact. `pg-cache` enforces it by refusing any job type that is not registered as a cache producer.

## Hardware facts

| | Desktop | c8a.48xlarge |
| --- | --- | --- |
| CPU | Core i7-12700F (Alder Lake) [a] | 5th Gen AMD EPYC "Turin" (Zen 5), up to 4.5 GHz [b] |
| Cores | 8 P + 4 E, 20 threads [a] | 192 vCPU, each a physical core, no SMT [b] |
| Memory | 16 GB DDR4-3200 [a] | 384 GiB, 2 GiB per core [b] |
| SIMD for our builds | **AVX2 + FMA, 4 doubles** | AVX-512, 8 doubles |
| AVX-512 | Not supported by Intel on this part; some early chips exposed it with E-cores off [c]. Do not rely on it | Yes |
| AMX | No [d] | No [d] |
| L2 / L3 | 12 MB total / 25 MB [a] | 1 MB per core / check on the instance [d] |
| GPU | RTX 3060 [a] | None |
| Storage | Local disk | EBS only, 60 Gbps EBS bandwidth [b] |

[a] Read from this PC on 2026-12-18. [b] [AWS C8a page](https://aws.amazon.com/ec2/instance-types/c8a) and [announcement](https://aws.amazon.com/about-aws/whats-new/2025/12/compute-optimized-amazon-ec2-c8a-instances). [c] [Intel support article](https://www.intel.com/content/www/us/en/support/articles/000089918.html), [community batch notes](https://github.com/zingaburga/alderlake_avx512/wiki). [d] General knowledge; confirm with `lscpu` on first boot.

**Two consequences for the notes' kernels:** all of them are AVX-512, so none runs on the desktop as written; and the AMX training path applies to neither machine.

## One source, several widths

Write each kernel once against a small vector type, `vf64<W>`, and compile one translation unit per target. Detect features at startup and pick a table of function pointers once per block, never inside a loop.

| Build | Flags | Width |
| --- | --- | --- |
| `scalar` | baseline | 1, reference for tests |
| `avx2` | `-mavx2 -mfma -mbmi2 -mpopcnt` (`x86-64-v3`) | 4 |
| `avx512` | `-march=znver5` (GCC 14 or later [e]) or `znver4` | 8 |
| `wasm128` | `-msimd128` | 2 |

[e] [GCC 14.1 added `-march=znver5`](https://phoronix.com/news/GCC-14.1-Released). The notes used GCC 13.3, which is too old for it.

Detection must check AVX-512 F, DQ, VL, BW and VPOPCNTDQ separately, plus operating-system register support. On Windows use `clang-cl`, which is already installed; GCC is not.

### Replacements needed for AVX2

| AVX-512 in the notes | AVX2 replacement |
| --- | --- |
| `_mm512_mullo_epi64` (RNG) | Not needed after moving to Philox, which uses `_mm256_mul_epu32` |
| `_mm512_roundscale_pd` | `_mm256_round_pd` |
| `_mm512_scalef_pd` | Add `k` to the exponent bits; split in two for results near the subnormal range |
| `_mm512_getexp_pd`, `_mm512_getmant_pd` | Mask and shift exponent and mantissa bits |
| `_mm512_popcnt_epi64` | Scalar `popcnt`, or a `vpshufb` nibble table |
| `__mmask8` compares | `_mm256_cmp_pd` with `movemask` or `blendv` |
| `_mm512_reduce_add_pd` | Fixed-order reduction, below |

## Reproducibility across machines

A cache built on the desktop must match what the EPYC would have built.

1. **Counter-based RNG.** Philox4x32-10 with key `(seed, stream)` and counter `(scenario, step, entity, draw)`. A draw depends on what it is for, not on lane, thread or machine. Any scenario can be replayed alone.
2. **Same operation sequence on every path.** AVX2 and AVX-512 FMA round identically per element, so elementwise results can match bit for bit if every path uses the same polynomial and the same FMA placement. Compile with `-ffp-contract=off` and write FMAs explicitly. Never use `-ffast-math`.
3. **Own `exp`, `log`, `sincos`.** Library versions differ by platform. This also removes the scalar `std::cos` bottleneck the notes mention.
4. **Fixed-order reductions.** Always accumulate into 8 logical lanes (two AVX2 registers), then combine in a fixed tree. Merge blocks in block-id order.
5. **Tolerance tier.** BLAS, sparse solvers and WebAssembly are compared by tolerance, not bits. Baseline WebAssembly SIMD has no FMA.

Artifacts record which tier they satisfy: `bitwise` or `tolerance`.

## Data layout

A **block** is the unit of work: `B` scenarios with consecutive ids over the full horizon.

- Continuous state is `state[var][scenario]`, 64-byte aligned, with `B` a multiple of 8.
- Size `B` so the hot state fits in about half of L2. With 64 doubles per scenario, `B = 1024` takes 512 KiB. That suits a P-core (1.25 MB L2) and the expected 1 MB on Zen 5. `B` is an input to the tuner, not a constant.
- Discrete state is **bit-sliced**: `failed[component]` is a bitset over *scenarios*. One AVX-512 register then holds one component across 512 scenarios.
  - Series and parallel logic are plain OR and AND across components.
  - `k`-out-of-`n` uses bit-sliced counters (carry-save adders), then a bitwise comparison.
  - This replaces the per-component bitsets in the notes and needs no transpose.
- Do not store paths. Keep power sums, histograms, failure counts, log-weights and the ids of scenarios worth replaying.

## Network kernels

**Do not form a full dense PTDF for large cases.** Dense double-precision sizes, from bus and branch counts in the bundled MATPOWER cases:

| Case | Buses | Branches | PTDF (L×B) | LODF (L×L) |
| --- | --- | --- | --- | --- |
| `case118` | 118 | 186 | 0.2 MB | 0.3 MB |
| `case_ACTIVSg2000` | 2,000 | 3,206 | 51 MB | 82 MB |
| `case_ACTIVSg10k` | 10,000 | 12,706 | 1.0 GB | 1.3 GB |
| `case_ACTIVSg70k` | 70,000 | 88,207 | 49 GB | 62 GB |

| Size | Method |
| --- | --- |
| Up to about 2,000 buses | Dense PTDF and batched GEMM; fits the desktop |
| About 10,000 | Sparse factorization of `B'` with many right-hand sides; PTDF rows for monitored lines only |
| 70,000 | Sparse only, on EPYC |

- **Multiple outages.** LODF columns are exact for one outage. For `k` simultaneous outages solve the `k×k` system (Woodbury); do not add single-outage columns.
- **Islanding.** If the LODF denominator is near zero or the `k×k` system is singular, the network has split. Detect it, then rebalance each island before continuing. Cascades reach this case often, so it is a normal path, not an error.
- **Batched AC and DAE.** Scenarios sharing a topology share the sparsity pattern and symbolic factorization, so numeric factorization can run with scenarios in lanes and a static pivot order. The notes assume one solve per thread. Benchmark both; keep a pivoting scalar fallback for lanes that fail a residual check.
- **Error control per lane.** Do not average the error norm over a batch. With `S` stacked scenarios, one can exceed its tolerance by up to `sqrt(S)` and still pass, and the first event in any of them stops all of them ([SUNDIALS](../tools/sundials.md) behaves this way when scenarios are stacked). Take the maximum over lanes, mask finished lanes, and refill them from the queue.
- **Events within a step.** A limit can be crossed and recrossed between step ends. Check an interpolated extremum of the margin, not just its sign at the ends.
- **BLAS.** Put it behind an interface. Try AOCL-BLAS or OpenBLAS on EPYC; do not assume oneMKL is the fastest choice on AMD. Run BLAS single-threaded inside blocks so it does not compete with our own threads.

## Alder Lake specifics

- **Uneven cores.** Static partitioning leaves P-cores waiting for E-cores. Use dynamic scheduling with small chunks from one atomic counter.
- **Core classes.** Query `EfficiencyClass` through `GetSystemCpuSetInformation`. Put latency-sensitive work on P-cores with CPU sets, and leave the E-cores for I/O, compression and background jobs.
- **Hyper-threading.** Start with 8 P-threads plus 4 E-threads. Test the extra 8 P-core siblings; dense FMA work often gains little from them.
- **Memory is the binding limit.** With 16 GB installed, cap `pg-cache` at 8 GB by default and stream inputs. Two DDR4-3200 channels peak at 51.2 GB/s in theory, so use blocking and avoid large out-of-cache sweeps.
- **Stay usable.** Below-normal priority, pause and resume at artifact boundaries, optional limit on cores.
- **GPU.** Surrogate training only. The RTX 3060 is much faster in FP32 than FP64, so statistics stay on the CPU.

## EPYC specifics

- **One worker per core**, pinned: 192 workers. Check topology at startup with `lscpu` and `numactl -H`; do not hard-code NUMA nodes or cache groups.
- **First touch.** Each worker allocates and initializes its own block. Copy read-only network data once per NUMA node.
- **Budget 2 GiB per core.** A private 1 GB PTDF per worker would consume half the machine. Share read-only data.
- **Grouping.** Keep workers that share a factorization within one L3 group.
- **No shared writes in the loop.** Per-worker accumulators, padded to cache lines, merged in block-id order at the end.
- **Huge pages** for network matrices; measure before keeping them.
- **Checkpoint by block.** Write each finished block with its id and parameter hash. An interrupted run resumes from the missing ids, so interruptible capacity becomes an option.
- **Start only when the cache is complete.** Launch after the manifest verifies, upload results, then stop the instance. Do not fit parameters there.

## Adaptive fidelity

```
all scenarios            → exogenous path, Markov states, DC screen
margin below threshold   → AC power flow
AC near or past a limit  → energy function H vs H_crit
small energy margin      → DAE trajectory
```

Compact flagged scenario ids into a queue so lanes stay full. Send a random sample of *unflagged* scenarios to the next level too. Without it, the miss rate of the screen is unknown and the probability is biased low.

## Tuning and acceptance

Benchmark in this order: one kernel on one core, one block on one core, then scaling across cores. Run nothing else during a measurement.

| Check | Accept when |
| --- | --- |
| Scalar, AVX2 and AVX-512 agree on `bitwise` kernels | Identical |
| Same seed with 1, 8 and 192 threads | Identical |
| `exp8` and `log8` against a high-precision reference | Within the bound documented for each |
| Desktop-built and EPYC-built artifact | Same content hash in the `bitwise` tier |
| Scaling from 1 to 192 cores on the screening loop | *Target* at least 80% efficiency; else find the memory bottleneck |
| AVX-512 against AVX2, on EPYC | Keep AVX-512 only where it wins |

Report scenarios per second **and** variance-adjusted cost (time × variance). A faster sampler with a worse effective sample size is a loss.
