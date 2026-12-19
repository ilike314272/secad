# pg-math

Numerical kernels for this project: vector math, random numbers, statistics, linear algebra, time stepping, bit sets and training losses. Plain C interface in [pgmath.h](include/pgmath/pgmath.h), which documents every function. No dependencies.

Each kernel has a scalar, an AVX2 (Intel Alder Lake) and an AVX-512 (AMD EPYC Zen 4/5) version in one binary. The library picks the best one the CPU supports.

## Build and test

Needs CMake 3.21, Ninja, and Clang or GCC. On Windows use `clang`, not `cl` or `clang-cl`. From the repository root:

```
cmake --preset clang
cmake --build --preset clang
ctest --preset clang
```

On Linux `gcc` works in place of `clang`. GCC 14 or later is needed for Zen 5 tuning; older versions fall back to Zen 4 or generic tuning. The benchmark is `build/clang/libs/pg-math/pgm_bench`.

From another CMake project, use `add_subdirectory(libs/pg-math)` or an installed copy with `find_package(pg-math)`, then link `pg::math`.

| Option | Default | Effect |
| --- | --- | --- |
| `PGM_USE_ASM` | `ON` | Assembly matrix-multiply tiles; `OFF` uses the compiled ones |
| `PGM_BUILD_TESTS`, `PGM_BUILD_BENCH` | On when built directly | Set by `PG_BUILD_TESTS` and `PG_BUILD_BENCH` at the repository root |

## What is in it

| Area | Contents |
| --- | --- |
| Functions | `exp`, `log`, `expm1`, `log1p`, `sincos`, `tanh`, sigmoid, softplus, power, log-gamma, normal density, distribution and quantile, GEV and GPD quantiles. Several also in `float` |
| Random numbers | Philox4x32-10 uniforms and normals, addressed by seed, scenario, step and entity |
| Statistics | Sum, dot, min and max, log-sum-exp, effective sample size, mergeable moments |
| Dense algebra | Matrix multiply, Cholesky, LU with pivoting, least squares (QR), symmetric eigenproblem |
| Sparse and batched | CSR products, conjugate gradients, many small LU or tridiagonal systems at once |
| Time stepping | Exact Ornstein–Uhlenbeck step with importance weight, first-order lag, DOPRI5 with error control per scenario, RODAS3 for stiff systems and index-1 DAEs |
| Bit sets | Compare to bits, count, pack, `k`-out-of-`n` counting across scenarios, table lookup |
| Training | Logistic and Poisson likelihoods with gradients, pinball loss, normal CRPS, softmax, Adam, scalar Kalman filters |

Not here yet: sparse LU (needed for networks above about 2,000 buses), copulas, quasi-random numbers, automatic differentiation, threading, and WebAssembly.

## How it is built

| File | Role |
| --- | --- |
| `src/kernels.def` | List of every kernel that has one version per instruction set |
| `src/kernels.inl`, `src/vmath.hpp` | One body per kernel, written on logical vectors of 8 doubles or 16 floats |
| `src/vec_scalar.hpp`, `vec_avx2.hpp`, `vec_avx512.hpp` | Those vectors in plain C++, two 256-bit registers, or one 512-bit register |
| `src/isa_*.cpp` | Compile the bodies once per instruction set |
| `src/gemm_x86.S`, `gemm_tile.inc` | Matrix-multiply inner loops in assembly; AVX2 and AVX-512 share one body |
| `src/dispatch.cpp` | CPU detection and public entry points |
| `src/linalg.c`, `ode.c`, `util.c` | Algorithms in C on top of the kernels |
| `tools/gen_tables.py` | Regenerates the normal-tail coefficients and test reference values |

**Adding a kernel:** a line in `kernels.def`, a body in `kernels.inl`, a declaration in `pgmath.h`, and an entry in `run_all` plus an accuracy check in the test.

**Rules that keep results identical:** write every FMA explicitly; use only `sqrt` and rounding from the C library; sum in the fixed lane order of `reduce`; do not include C++ standard library templates in `kernels.inl`.

## Accuracy and agreement

Every dispatched kernel is compared bit for bit with the scalar version, for 77 sizes and with infinities, NaN and subnormal inputs. On 2026-12-19 the outputs also matched between Clang 22 on Windows and GCC 16 and Clang on Linux. The test prints a fingerprint to compare on other machines.

Largest errors found against 60-digit references, in units in the last place:

| Function | Error | | Function | Error |
| --- | --- | --- | --- | --- |
| `exp`, `log` | 0.8 | | normal distribution | 2.8 |
| `expm1`, `log1p` | 1.0 | | normal quantile | 3.9 |
| `sin`, `cos`, up to 1e5 | 1.2 | | log-gamma | Absolute error 6e-15 near 1 and 2 |
| `tanh`, sigmoid, softplus | 1.6 | | `float` functions | 2.2 |

These are the largest values over a few hundred points per function (200,001 for `float`), not proven bounds.

## Speed

Core i7-12700F, one performance core, 1,024 elements, Clang 22, 2026-12-19. Nanoseconds per element:

| Kernel | Scalar | AVX2 |
| --- | --- | --- |
| `exp`, double | 21.6 | 0.94 |
| `sin` and `cos` together, double | 22.7 | 1.0 |
| Normal draw, double | 21.1 | 2.6 |
| Normal draw, float | 14.4 | 1.1 |
| OU step, weight and normal draw, double | 24.0 | 2.8 |
| OU step, weight and normal draw, float | 17.6 | 1.2 |

The scalar column exists to check results, not for speed: it calls a library function for every FMA. The standard library's `exp` took 3.4 ns here.

Matrix multiply at 768 × 768 reaches about 62 GFLOP/s in double and 127 in float. The compiled tile was 2 to 5% faster than the assembly in five runs.

## AVX-512 has not run on real hardware

The desktop has no AVX-512, so that path has been checked in three indirect ways:

1. Its source passes the full test with every intrinsic replaced by a plain-C version ([avx512_emul.h](tests/avx512_emul.h)).
2. The assembly tiles share their body with the tested AVX2 tiles, and the disassembly of the double tile was read.
3. No AVX-512 instructions appear in the objects that run on every CPU.

**Before using it on EPYC, run `ctest` and `pgm_bench` there.** The test covers AVX-512 automatically when the CPU has it. There are no AVX-512 timings yet.

## Limits worth knowing

- `float` normals cannot exceed about 5.8 in size. Use `double`, or a mean shift, for the far tail.
- The batched LU does not pivot. Check `quality` and solve weak lanes again with `pgm_dgetrf`.
- `pgm_dpow` uses `exp(p log x)`, so its error grows with `|p log x|`. That is fine for thermal exponents near 0.8.
- The Jacobi eigensolver is slow above a few hundred rows.
- The assembly has no Windows unwind data, so a debugger may not walk the stack from inside a tile.

## Differences from the strategy notes

- **Thermal exponent.** The notes replace `ratio^n` with one degree-6 polynomial over `K` from 0 to 2, with error below 1e-6. Interpolation at Chebyshev nodes gives 0.09% to 2.6% depending on `R` and `n`, and even degree 14 misses 1e-6. Use `pgm_dpow1` or `pgm_spow1`.
- **Packing on AVX-512.** The notes use `compressstoreu`, whose memory form is slow on Zen 4. This library compresses in a register, then stores.
- **Random numbers.** The scalar cosine is gone. Philox replaces the earlier generator.
- **Failures** are stored as one bit per scenario for each component, as in the [compute plan](../../docs/agents/plans/compute.md#data-layout), not one bit per component.
- **Power sums** merge to the same bits only when merged in the same order, because floating-point addition is not associative.
