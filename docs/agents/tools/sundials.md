# SUNDIALS

SUNDIALS (SUite of Nonlinear and DIfferential/ALgebraic equation Solvers) is a C library of time integrators and nonlinear solvers from Lawrence Livermore National Laboratory. It is not a power-system tool: it solves equations the caller writes. The templib copy is **7.9.0** (`S/CMakeLists.txt:69-72`, `S/README.md:7`), mostly C with C++, Fortran and beta Python interfaces (`S/README.md:13-16`); the default C standard is C99 (`S/cmake/SundialsSetupCompilers.cmake:219`). License: **BSD 3-Clause** (`S/LICENSE:1`), with a US DOE sponsorship disclaimer in `S/NOTICE:1`.

Path shorthand in this file: `S/` = `templib/sundials-main/sundials-main/`.

## How it works

### Packages

| Package | Solves | Method | Evidence |
|---|---|---|---|
| CVODE | `y' = f(t,y)` | Variable-step, variable-order multistep: Adams (order <= 12) or BDF (order <= 5) | `S/README.md:30-32`, `S/src/cvode/cvode_impl.h:55-56` |
| CVODES | `y' = f(t,y,p)` | CVODE plus forward and adjoint sensitivities | `S/README.md:34-37`, `S/include/cvodes/cvodes.h:384`, `S/include/cvodes/cvodes.h:523` |
| IDA | `F(t,y,y') = 0` | Variable-order (1-5) BDF in fixed-leading-coefficient form | `S/README.md:39-41`, `S/doc/ida/guide/source/Mathematics.rst:70-77` |
| IDAS | `F(t,y,y',p) = 0` | IDA plus sensitivities | `S/README.md:43-46` |
| ARKODE | `M(t) y' = f1(t,y) + f2(t,y)` | One-step methods, see the stepper list below | `S/README.md:26-28` |
| KINSOL | `F(u) = 0` or `G(u) = u` | Newton (optional line search), Picard, fixed point with Anderson acceleration | `S/README.md:48-50`, `S/include/kinsol/kinsol.h:76-79`, `S/doc/kinsol/guide/source/Mathematics.rst:24-31` |

ARKODE steppers each have a create function in `S/include/arkode/`: ERKStep (explicit RK), ARKStep (additive implicit-explicit RK), MRIStep (multirate), SPRKStep (symplectic), LSRKStep (low-storage RK), SplittingStep and ForcingStep (operator splitting and forcing). See `S/doc/arkode/guide/source/Mathematics.rst:71-88`.

### Object model

Integrators never touch the data layout. They call function pointers on three abstract classes:

- **N_Vector**: the operation table is `S/include/sundials/sundials_nvector.h:106`. It includes `nvlinearsum` (`:129`), the weighted RMS norm `nvwrmsnorm` (`:139`) and optional fused operations (`:156`).
- **SUNMatrix**: `S/include/sundials/sundials_matrix.h:93-106` (clone, zero, scale-add, matvec).
- **SUNLinearSolver**: four types (direct, iterative, matrix-iterative, matrix-embedded), `S/include/sundials/sundials_linearsolver.h:77-80`.

| Class | Implementations in this version | Evidence |
|---|---|---|
| N_Vector | serial, MPI parallel, OpenMP, Pthreads, hypre ParHyp, PETSc, CUDA, HIP, SYCL, RAJA, Kokkos, OpenMP device, Trilinos, ManyVector, MPIManyVector, MPIPlusX, custom | `S/include/sundials/sundials_nvector.h:68-84` |
| SUNMatrix | dense, band, sparse (CSC/CSR), MAGMA dense, oneMKL dense, SuperLU_DIST NRloc, cuSPARSE, Ginkgo, Ginkgo batch, Kokkos dense, custom | `S/include/sundials/sundials_matrix.h:65-75` |
| SUNLinearSolver | band, dense, KLU, LAPACK band/dense, PCG, SPBCGS, SPFGMR, SPGMR, SPTFQMR, SuperLU_DIST, SuperLU_MT, cuSolverSp batch QR, MAGMA dense, oneMKL dense, Ginkgo, Ginkgo batch, Kokkos dense, custom | `S/include/sundials/sundials_linearsolver.h:89-107` |
| SUNNonlinearSolver | Newton, fixed point, auto-switching, PETSc SNES | directories under `S/src/sunnonlinsol/` |

ManyVector composes several sub-vectors into one; it is a data-partitioning device, not a scenario batcher.

### Run path (CVODE; IDA is analogous)

```
SUNContext_Create -> N_VNew_* -> CVodeCreate(CV_BDF) -> CVodeInit(f,t0,y0)
  -> tolerances -> matrix + linear solver -> [CVodeRootInit(g)]
loop: CVode(tout)
  cvStep:  predict -> nonlinear solve -> constraints -> projection -> error test
           -> complete step -> choose next h and order
  cvRcheck3: did any g_i change sign over this step? -> CV_ROOT_RETURN
```

- `cvStep` is at `S/src/cvode/cvode.c:2382`. A failed error test restores the history, shrinks the step and retries (`S/src/cvode/cvode.c:3452-3483`).
- The test is one scalar: `dsm = acnrm * tq[2]`, accepted if `dsm <= 1` (`S/src/cvode/cvode.c:3458-3462`), where `acnrm` is the WRMS norm of the whole correction vector (`S/src/cvode/cvode.c:3170`).
- IDA does the same in `IDATestError` (`S/src/ida/ida.c:2961-2972`).

### Sparse direct solves (KLU)

The wrapper runs symbolic analysis once and then refactors numerically with the same pattern and pivots (`S/src/sunlinsol/klu/sunlinsol_klu.c:336-370`). If a cheap reciprocal condition estimate is too small it computes a better one, and only then repivots with a full factorization (`S/src/sunlinsol/klu/sunlinsol_klu.c:383-411`). This suits networks whose topology does not change. KLU itself is an external SuiteSparse library, off unless enabled.

### Rootfinding for limit-state events

The user registers `nrtfn` functions `g_i(t,y)` with `CVodeRootInit` (`S/src/cvode/cvode.c:833`) or `g_i(t,y,y')` with `IDARootInit` (`S/include/ida/ida.h:95`, `S/include/ida/ida.h:181`). ARKODE has `ARKodeRootInit` (`S/include/arkode/arkode.h:278`).

1. After each accepted step, all `g_i` are evaluated at the end of the step and compared with the start (`S/src/cvode/cvode.c:1552-1554`).
2. On a sign change, the Illinois (modified secant) method brackets the earliest root using dense output, so no extra integration steps are needed (`S/src/cvode/cvode.c:4552`, `S/src/cvode/cvode.c:4711-4713`).
3. The tolerance is `100 * uround * (|t_n| + |h|)` (`S/src/cvode/cvode.c:4518-4519`).
4. The integrator returns `CV_ROOT_RETURN`; the array from `CVodeGetRootInfo` gives which `g_i` crossed and in which direction (`S/src/cvode/cvode.c:1556-1561`, `S/include/cvode/cvode.h:233`).
5. Direction filters (`rootdir`) and automatic deactivation of `g_i` that start at zero are supported (`S/src/cvode/cvode.c:4565-4577`).

SUNDIALS stops; it does not apply the trip. The documented pattern is to change a flag in `user_data`, then call `CVodeReInit`, while the right-hand side stays smooth across the event (`S/doc/cvode/guide/source/Usage/index.rst:3539-3552`). `S/examples/cvode/serial/cvRocket_dns.c:195-206` is a worked example. Two limits follow: roots of even multiplicity "will probably be missed" (`S/doc/cvode/guide/source/Mathematics.rst:675-680`), and since only step endpoints are compared, two crossings of the same `g_i` inside one step are also invisible.

### Consistent initialization (IDACalcIC)

A trip changes algebraic variables (voltages) at once, so a DAE restart needs a state satisfying `F = 0`. `IDACalcIC` (`S/src/ida/ida_ic.c:107`) has two modes (`S/include/ida/ida.h:41-42`):

- `IDA_YA_YDP_INIT`: given differential states, find the algebraic states and the derivatives. This is the post-trip case. It requires `IDASetId` marking (`S/src/ida/ida_ic.c:156-159`).
- `IDA_Y_INIT`: given `y'` (usually zero), find all of `y`. This is the equilibrium case.

It is a Newton iteration with line search, and covers problems including semi-explicit index-1 systems (`S/doc/ida/guide/source/Mathematics.rst:42-63`). It is a local solve: if no post-trip solution exists, it returns a failure code such as `IDA_CONV_FAIL` (`S/src/ida/ida_ic.c:99-103`), which does not by itself distinguish voltage collapse from a poor initial guess.

## Mathematical model

SUNDIALS contains no physical model. States are the entries of `y`; inputs reach the equations only through `t` and the opaque `user_data` pointer in the callback (`S/include/cvode/cvode.h:93`, `S/include/ida/ida.h:92`). For this project the caller would supply:

| Project layer | SUNDIALS form |
|---|---|
| Swing equations plus algebraic network | IDA residual, index 1 |
| Reduced classical swing model (ODE) | CVODE or ARKODE |
| Transformer top-oil, conductor temperature | CVODE or ARKODE; MRIStep when mixed with fast dynamics |
| AC power flow | KINSOL `F(u) = 0` |
| Limit states `g_i(X,Y) <= 0` | Root functions |

### Symplectic integration (SPRKStep)

SPRKStep targets partitioned systems `p' = f1(t,q)`, `q' = f2(t,p)` arising from a **separable** Hamiltonian `H(t,p,q) = T(t,p) + V(t,q)` (`S/doc/arkode/guide/source/Mathematics.rst:1027-1041`). With separability the method is explicit, and it approximately conserves a nearby Hamiltonian for exponentially long times (`S/doc/arkode/guide/source/Mathematics.rst:1071-1073`).

- Orders 1, 2, 3, 4, 5, 6, 8 and 10 are available (`S/doc/arkode/guide/source/Mathematics.rst:1075`, method ids in `S/include/arkode/arkode_sprk.h:38-50`).
- The step size is fixed. The ARKODE default is "no adaptivity" (`S/src/arkode/arkode.c:1596`), SPRKStep never overrides it, and the adaptivity setters return an error (`S/src/arkode/arkode_io.c:1050-1054`).
- Optional compensated summation reduces roundoff (`S/doc/arkode/guide/source/Mathematics.rst:1094-1098`).

Fit to the grid: the classical swing model with zero damping and constant voltages is separable, with kinetic energy in speed and potential energy in angle (general knowledge, not verified). Damping, governors, voltage dynamics and the algebraic network break that form. The project notes reach the same conclusion: a purely conservative Hamiltonian does not fit the grid. No port-Hamiltonian support was found (searched `port-hamiltonian` and `port hamiltonian` in `S/src`, `S/include`, `S/doc`, `S/examples`).

### Relaxation methods

ERKStep and ARKStep can enforce conservation or dissipation of a user function `xi(y)` (`S/src/arkode/arkode_erkstep.c:114`, `S/src/arkode/arkode_arkstep.c:150`). After each step with update `d`, they solve one scalar equation for `r` (`S/doc/arkode/guide/source/Mathematics.rst:2734-2744`):

```
xi(y_{n-1} + r d) - xi(y_{n-1}) - r e = 0,    e = h * sum_i b_i <xi'(z_i), f_i>
```

The code is `S/src/arkode/arkode_relaxation.c:62-85`; Newton and Brent solvers are provided (`S/src/arkode/arkode_relaxation.c:367-372`). `r` outside the default range 0.8 to 1.2 causes a step retry (`S/doc/arkode/guide/source/Mathematics.rst:2756-2763`).

This is more relevant to a dissipative grid than SPRKStep, with three caveats:

- The documentation assumes `xi` is smooth and **convex** (`S/doc/arkode/guide/source/Mathematics.rst:2709-2713`). A swing-equation energy with cosine potential terms is not globally convex (general knowledge, not verified), so the guarantee would hold at most near the operating point.
- The method must be at least second order with non-negative weights (`S/doc/arkode/guide/source/Mathematics.rst:2728-2731`).
- It is unavailable in CVODE, IDA and SPRKStep. CVODE instead has user-supplied projection onto a constraint manifold (`S/include/cvode/cvode_proj.h:43`, example `S/examples/cvode/serial/cvPendulum_dns.c:17-29`).

## Inputs and outputs

- **No model or case file format.** Problems are C callbacks and vectors. `CVodeSetOptions` and `IDASetOptions` take a file name and command-line arguments, for solver settings only (`S/include/cvode/cvode.h:128`, `S/include/ida/ida.h:124-126`).
- **Outputs:** the solution vector at requested times, interpolated derivatives (`CVodeGetDky`, `S/include/cvode/cvode.h:205`), root information, local error estimates (`S/include/cvode/cvode.h:231`) and statistics (`CVodePrintAllStats`, `S/include/cvode/cvode.h:255`).
- **Units:** none. Per-unit base, degrees or radians, and bus numbering are entirely the caller's responsibility.

Exchange traps:

- `sunrealtype` is a build-time choice of float, double or long double (`S/include/sundials/sundials_types.h:93-119`), and index size is 32 or 64 bit (`S/cmake/SundialsBuildOptionsPre.cmake:50-52`). Mixing builds breaks the ABI. The KLU wrapper switches between `klu_` and `klu_l_` functions accordingly (`S/include/sunlinsol/sunlinsol_klu.h:50-73`).
- Absolute tolerances must match variable scale: weights are `1 / (rtol*|y_i| + atol_i)` (`S/doc/ida/guide/source/Mathematics.rst:97-99`). Mixing speed deviations near zero with voltages near one under a scalar tolerance is a common mistake.
- In IDA, set `IDASetId` and consider `IDASetSuppressAlg` (`S/include/ida/ida.h:150-151`), which masks algebraic variables out of the error test (`S/src/ida/ida.c:3508`).

## Randomness, Markov states and time-varying parameters

| Feature | Present? | Evidence |
|---|---|---|
| SDE integrators | No | No match in `S/src`, `S/include`, `S/doc`, `S/examples`, `S/bindings`, `S/test/unit_tests`, `S/benchmarks` for `stochastic`, `wiener`, `brownian`, `euler.maruyama`, `milstein`, `langevin` (`.out` files excluded) |
| RNG in the library | No | No `rand(`, `srand(`, `mt19937`, `random_device` in `S/src` or `S/include`; uses are in examples and tests, e.g. `S/examples/cvode/ginkgo/cv_bruss_batched_ginkgo.cpp:181-182` |
| Markov chains, Monte Carlo | No | Terms `markov`, `monte.carlo` in `S/src`, `S/include`, `S/doc`, `S/examples` match only a bibliography title, `S/doc/shared/sundials.bib:1886` |
| Time-varying parameters | Through the callback | `t` and `user_data` in `S/include/cvode/cvode.h:93` |
| Scheduled events | Stop times | `CVodeSetStopTime`, `S/include/cvode/cvode.h:156`; `IDASetStopTime`, `S/include/ida/ida.h:147` |
| State-dependent events | Rootfinding | above |

An Ornstein-Uhlenbeck path can be sampled outside, interpolated, and read inside the callback. Because the path is rough, high-order adaptive methods lose their order and tend to take very small steps; holding the driver constant or linear between grid points and setting stop times at those points is the usual remedy (general knowledge, not verified). A Cox-process failure can be handled by the standard trick of adding the state `Lambda' = lambda(t,x,y)` and the root function `g = Lambda - E`, with `E` a pre-drawn Exp(1) variate. SUNDIALS supplies the mechanics, not the sampling.

## Parallelism and performance design

### Batching independent scenarios: one step size for all

SUNDIALS does support ensembles, by stacking `S_n` independent systems in one vector. The Jacobian is then block diagonal and a batched linear solver handles the blocks. Examples: `S/examples/cvode/serial/cvRoberts_block_klu.c:18-34`, `S/examples/cvode/cuda/cvRoberts_block_cusolversp_batchqr.cu`, and the Ginkgo, Kokkos and MAGMA versions of `cv_bruss_batched_*`, which give each batch different parameters (`S/examples/cvode/ginkgo/cv_bruss_batched_ginkgo.cpp:24-26`).

Only the linear algebra is batched. The integrator keeps one time, step size and order for the whole vector (`S/src/cvode/cvode_impl.h:259`, `:268`, `:273`; IDA `S/src/ida/ida_impl.h:178-189`) and one WRMS norm averaged over its full length (`S/src/nvector/serial/nvector_serial.c:641-647`). For equal-size scenarios:

```
||e||^2 = (1/S_n) * sum_s ||e_s||^2     accept if ||e|| <= 1
```

Consequences for scenarios that fail at different times:

1. **Error dilution.** A step can pass while one scenario has `||e_s||` up to `sqrt(S_n)`: up to 32 times its tolerance in a batch of 1024. This follows from the formula above. The scenario in trouble is the one a risk estimate depends on.
2. **Step-size coupling.** Conversely, once the failing scenario's error is large enough to dominate, every healthy scenario takes its small steps and shares its rejected steps and Newton iterations.
3. **Event synchronization.** With one root function per scenario and limit, the first crossing in any scenario returns control for the whole batch (`S/src/cvode/cvode.c:1556-1561`). Restarting with `CVodeReInit` resets the whole vector to order 1 (`S/src/cvode/cvode.c:608`), so every scenario loses its multistep history. Total restarts therefore grow with the sum of events across the batch.
4. **No retirement.** There is no per-block "finished" mask. Finished scenarios stay in the vector, unless the caller rebuilds the problem.

Workarounds the API allows: a custom N_Vector whose `nvwrmsnorm` returns the maximum over blocks (fixes 1, worsens 2); grouping scenarios of similar stiffness and event time; small batches; or one integrator instance per scenario. The last gives correct per-scenario control and is the natural use on CPU. One-step ARKODE methods avoid most of the history loss in point 3.

### Batched linear solvers

| Solver | Batch type | Hardware | Evidence |
|---|---|---|---|
| MAGMA dense | Batched LU when `nblocks > 1` | CUDA or HIP (`S/cmake/SundialsTPLOptions.cmake:184-188`) | `S/src/sunlinsol/magmadense/sunlinsol_magmadense.cpp:336-339` |
| cuSolverSp batch QR | Sparse blocks with the same pattern; marked experimental | CUDA | `S/doc/shared/sunlinsol/SUNLinSol_cuSolverSp.rst:32`, `:43-57` |
| Ginkgo batch | Batched iterative | Ginkgo back ends REF, OMP, CUDA, HIP, SYCL | `S/include/sunlinsol/sunlinsol_ginkgobatch.hpp:123-135`, `S/cmake/SundialsTPLOptions.cmake:157-160` |
| oneMKL dense | Block-diagonal dense | SYCL | `S/examples/cvode/CXX_onemkl/cvRoberts_blockdiag_onemkl.cpp:33` |

The sparse batch solver requires one shared sparsity pattern. Line outages can keep the pattern by storing explicit zeros; the KLU wrapper refactors with the old pivots and monitors conditioning.

### Threads, SIMD, allocation

- **No explicit SIMD.** No match in `S/src`, `S/include`, `S/cmake` or `S/CMakeLists.txt` for AVX/SSE/NEON intrinsics headers, `_mm256_`, `_mm512_`, `avx`, `simd`, `vectoriz` or `#pragma omp simd`. Serial kernels are plain loops (`S/src/nvector/serial/nvector_serial.c:1628`). Vectorization depends on compiler flags the user supplies; the reduction at `S/src/nvector/serial/nvector_serial.c:662-666` would normally need relaxed floating-point flags to vectorize (general knowledge, not verified).
- **No `restrict`** in those directories either, so compilers must add alias checks or give up.
- Vector data comes from plain `malloc` (`S/src/nvector/serial/nvector_serial.c:188`), with no 64-byte alignment request. User-owned arrays can be wrapped instead.
- **OpenMP vectors** open one `parallel for` per vector operation (`S/src/nvector/openmp/nvector_openmp.c:515-517`). That fork-join overhead helps only long vectors; for many small scenarios, thread over scenarios instead.
- **Thread safety:** safe provided each thread has its own `SUNContext` (`S/include/sundials/sundials_context.h:18-19`).
- **Memory:** CVODE clones its work and history vectors once at init (`S/src/cvode/cvode.c:1885-1949`), and IDA likewise (`S/src/ida/ida.c:1783-1876`). `CVodeReInit` and `IDAReInit` allow reuse across scenarios of the same size.

### CMake options and Windows

| Option | Meaning | Evidence |
|---|---|---|
| `SUNDIALS_ENABLE_ARKODE`, `_CVODE`, `_CVODES`, `_IDA`, `_IDAS`, `_KINSOL` | Choose packages; all default ON | `S/cmake/SundialsBuildOptionsPre.cmake:166-206` |
| `SUNDIALS_PRECISION`, `SUNDIALS_INDEX_SIZE` | Default DOUBLE; 32 or 64 | `S/cmake/SundialsBuildOptionsPre.cmake:37`, `:50-52` |
| `SUNDIALS_ENABLE_KLU`, `_OPENMP`, `_PTHREAD`, `_CUDA`, `_HIP`, `_SYCL`, `_GINKGO`, `_MAGMA`, `_ONEMKL`, `_KOKKOS` | Third-party back ends | `S/cmake/SundialsTPLOptions.cmake:38-526` |
| `SUNDIALS_ENABLE_ERROR_CHECKS` | ON in Debug, otherwise OFF; "may affect performance" | `S/cmake/SundialsBuildOptionsPre.cmake:95-103` |
| `CMAKE_BUILD_TYPE` | Defaults to RelWithDebInfo, so set Release explicitly | `S/CMakeLists.txt:160` |

Windows is a tested platform: the repository has CI workflows for MSVC (`S/.github/workflows/windows-latest.yml:28`), Intel `icx-cl` (`S/.github/workflows/windows-latest-intel.yml`) and MinGW, where the 64-bit job enables KLU from a SuiteSparse package (`S/.github/workflows/windows-latest-mingw.yml:56`, `:73`). The install guide has a Windows section (`S/doc/shared/sundials/Install.rst:156-159`).

## Interoperability

| templib tool | Link | Evidence |
|---|---|---|
| Dynawo | Direct dependency, pinned to SUNDIALS **6.3.0**. Uses IDA, KINSOL and KLU; registers its discontinuity functions as IDA roots; uses `IDACalcIC` | `templib/dynawo-master/dynawo-master/dynawo/3rdParty/CMakeLists.txt:159`; `templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/VariableTimeStep/SolverIDA/DYNSolverIDA.cpp:227`, `:312`, `:336`, `:470`; `templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/AlgebraicSolvers/DYNSolverKINCommon.cpp:101` |
| PowerSimulationsDynamics.jl | `ResidualModel` can be run with `IDA()` from the Julia Sundials package; a test and docs dependency | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/docs/src/execute.md:9-20`; `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/test/Project.toml:19` |
| ANDES, PyPSA, pandapower, MATPOWER, OpenDSS, PRAS | None found | Searched `sundials`, `cvode`, `scikits.odes`, `assimulo` in their `.py .toml .txt .md .rst .m .pas .jl` files |

In the other direction, SUNDIALS source mentions no power tool (searched `matpower`, `pandapower`, `opendss`, `dynawo`, `pypsa`, `andes`). Python access is through `sundials4py` (`S/README.md:71-83`), which in 7.9.0 also exposes KLU (`S/CHANGELOG.md:21`) and is the simplest way to drive it from a reference script. Dynawo is the best in-tree example of hybrid grid DAEs on top of IDA. Note the major-version gap (6.3.0 against 7.9.0) before copying call sequences.

## Limitations for this project

| Limitation | Evidence | Consequence for P(X\|Y) |
|---|---|---|
| Equations only: no network, machine, protection or component model | Callback API, `S/include/ida/ida.h:92`; no match for power grid/system/network/flow, `swing equation`, `transmission line` or `cascad` in `S/src`, `S/include`, `S/doc`, `S/examples` (`.bib` excluded) | The whole of X, C_i and g_i is our code in any case |
| No probability layer: no dependence of failures given Y, weights or rare-event sampling | `markov` and `monte.carlo` searches above | It can evaluate one path of X given one path of Y; the joint probability is built entirely outside |
| No SDE integrators or RNG | Searches above | Weather, fuel and price drivers must be generated elsewhere |
| Markov and degradation states have no native type | Same searches; state is a real vector | Discrete states live in `user_data`, with stop and reinitialize at each jump; slow degradation is better as parameters fixed per run |
| Batched scenarios share step, order, error norm and events | `S/src/cvode/cvode_impl.h:259-273`, `S/src/nvector/serial/nvector_serial.c:641-647`, `S/src/cvode/cvode.c:1556-1561` | Error dilution in exactly the failing scenarios, and wasted work in the others |
| Cascades: each trip is a stop, caller update, `IDACalcIC` and restart | `S/doc/ida/guide/source/Usage/index.rst:3307-3317` | Works for one cascade; serializes a large batch. Simultaneous trips and ordering rules are ours to define |
| Root detection checks sign change at step ends only | `S/doc/cvode/guide/source/Mathematics.rst:675-684` | Short or grazing limit violations can be missed, biasing failure probability low unless the maximum step is capped |
| Symplectic stepper needs separable H and a fixed step | `S/doc/arkode/guide/source/Mathematics.rst:1072-1073`, `S/src/arkode/arkode.c:1596` | Useful only for the lossless reduced swing model, not the full dissipative grid |
| Relaxation theory assumes convex xi, and ERK/ARK only | `S/doc/arkode/guide/source/Mathematics.rst:2709-2718` | Not a guarantee for swing energy near separation, which is the region of interest |
| No explicit SIMD or CPU dispatch | Search above | On Alder Lake (AVX2) and Zen 5 (AVX-512), no scenario-per-lane execution; the engine would provide that itself |
| Batched solvers are mainly aimed at GPUs | Table above | No sparse batched **direct** solver for CPU-only c8a or the desktop; Ginkgo's OpenMP back end offers batched iterative solvers. KLU handles one matrix (or one large block-diagonal matrix) at a time |
| No browser target | No match for `emscripten`, `wasm`, `webgl`, `webgpu` anywhere in the tree | Cannot serve the WebGL client; use it server-side or offline only |

Licensing is **not** a limitation: BSD 3-Clause permits reuse, including in closed products, if the notices are kept (`S/LICENSE:8-20`). KLU has its own license, which was not checked here.

In fairness, for a single stiff DAE trajectory with events, SUNDIALS is stronger than anything we should expect to write ourselves. The reasons not to depend on it are the shape of the workload (many short, event-desynchronized scenarios, mostly quasi-static) and the target hardware, not solver quality.

## What to borrow

The BSD license allows copying with attribution. The most valuable items are:

1. **Per-scenario version of the error test.** Same WRMS weights and step controller (`S/src/cvode/cvode.c:3458`, `S/src/cvode/cvode.c:3631`), but evaluated per lane, giving vectors of `h`, accept masks and events. This directly fixes the batching problem.
2. **Root bracketing** (`S/src/cvode/cvode.c:4620-4825`): Illinois update, interval safeguards, direction filter, deactivation at zero. It converts well to a fixed-iteration masked SIMD loop.
3. **Post-event initialization** (`S/src/ida/ida_ic.c:107`): hold the differential states, solve for the algebraic ones with line search, and return distinct failure codes. Record a failed solve as a candidate collapse, then confirm it.
4. **Refactor-then-check policy** for sparse LU (`S/src/sunlinsol/klu/sunlinsol_klu.c:364-418`).
5. **Scalar relaxation** (`S/src/arkode/arkode_relaxation.c:62-112`): one scalar solve per scenario, cheap to vectorize. Useful as an energy-balance diagnostic, even where the convexity assumption fails.
6. **Symplectic coefficients**, `S/src/arkode/arkode_sprk.c`, for an energy-drift test of the lossless swing kernel.
7. **Multirate structure** of MRIStep and SplittingStep for thermal (minutes) against electromechanical (seconds) time scales.
8. **Operation-table design** (`S/include/sundials/sundials_nvector.h:106`): a model for keeping one algorithm across AVX2 and AVX-512 back ends. Dispatch per block of scenarios, not per small vector.
9. **Test problems:** `S/examples/arkode/C_serial/ark_harmonic_symplectic.c`, `S/examples/arkode/C_serial/ark_damped_harmonic_symplectic.c`, `S/examples/arkode/C_serial/ark_dissipated_exp_entropy.c`, `S/examples/cvode/serial/cvRocket_dns.c` (events), `S/examples/ida/serial/idaRoberts_dns.c` (DAE).

## Use as an offline reference

| Engine quantity | Check with SUNDIALS |
|---|---|
| Swing trajectory and critical clearing time | IDA or CVODE (BDF, tight tolerances) on a few scenarios; compare angle, speed and first trip time |
| Trip times for `g_i = 0` | `IDARootInit` with a capped maximum step (`IDASetMaxStep`, `S/include/ida/ida.h:145`) |
| Top-oil exponential step | CVODE with the same load and ambient path, compared at the same grid times |
| Energy `H` along a path | SPRKStep for the lossless case; for the damped case, integrate the dissipated power with `CVodeQuadInit` (`S/include/cvodes/cvodes.h:345`) and compare with the change in H |
| Post-trip algebraic state | `IDACalcIC`, or KINSOL on the power-flow residual |
| Gradient of a smooth limit state for importance-sampling directions | CVODES or IDAS sensitivities; not valid across trips without jump conditions (general knowledge, not verified) |
| Batch integrator correctness | One SUNDIALS instance per scenario, **not** a stacked vector, so that the reference has no error dilution |

Suggested protocol: freeze the exogenous paths and pre-drawn Exp(1) thresholds to a file, replay the same scenarios in both codes, and repeat the reference at tolerances ten times tighter to show that it has converged.

## Unverified

- Nothing was built or run. No performance figures were found or claimed.
- The dilution bound `sqrt(S_n)` is derived from the norm definition, not measured.
- Whether compilers auto-vectorize the serial kernels on Alder Lake or Zen 5 was not checked.
- The `magmadense`, `onemkldense` and Ginkgo batch code was read only in part; the Ginkgo OpenMP back end is a build option, but its suitability for the batch solvers on CPU was not confirmed.
- The SuiteSparse/KLU license and its current performance characteristics are outside this tree.
- Power-system statements marked "(general knowledge, not verified)" need a textbook citation.
- Dynawo may carry local patches to its SUNDIALS 6.3.0; that was not checked.
