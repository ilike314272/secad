# ANDES

ANDES is a Python library for positive-sequence (phasor) power system modeling: power flow, time-domain simulation, eigenvalue analysis, continuation power flow and static state estimation. Its distinguishing feature is that device models are written as symbolic equation strings, from which SymPy generates vectorized NumPy residual and Jacobian code. The manifest declares a dynamic version (`templib/andes-master/andes-master/pyproject.toml:7`, `templib/andes-master/andes-master/pyproject.toml:118`), and the generated `andes/_version.py` is absent from this snapshot, so a source import falls back to `0.0.0+unknown` (`templib/andes-master/andes-master/andes/__init__.py:1`). The release notes list an "Unreleased" section above v2.0.0 dated 2026-03-11 (`templib/andes-master/andes-master/docs/source/reference/release-notes.md:13`, `templib/andes-master/andes-master/docs/source/reference/release-notes.md:21`), so this is v2.0.0 or slightly later. Python >= 3.11 (`templib/andes-master/andes-master/pyproject.toml:12`). License: GPL-3.0-or-later (`templib/andes-master/andes-master/LICENSE:5`, `templib/andes-master/andes-master/pyproject.toml:10`).

Nothing here was run. All statements come from reading source.

## How it works

```
case file (xlsx/json/raw+dyr/m)
   -> io.parse -> System.add(...) -> System.setup()     per-unit, addresses, sparsity, islands
   -> PFlow.run()      Newton on f,g of static models
   -> TDS.init()       dynamic devices take over static generators, y is compacted
   -> TDS.run()        implicit integration + scheduled events
   -> EIG / CPF / SE   optional
   -> dae.ts (memory), .npz + .lst (disk)
symbolic models -> SymPy -> ~/.andes/pycode/<Model>.py -> loaded as model.calls.{f,g,j,s}
```

**Entry points.** `andes.run` handles one or several files (`templib/andes-master/andes-master/andes/main.py:596`), `andes.load` returns a `System`, and the CLI is `andes.cli:main` (`templib/andes-master/andes-master/pyproject.toml:94`). `run_case` runs PFlow, then each requested routine (`templib/andes-master/andes-master/andes/main.py:431`).

**System.** One `System` object owns all models, routines, the DAE arrays and the connectivity manager (`templib/andes-master/andes-master/andes/system/facade.py:48`). `setup()` resolves references, converts per-unit parameters, assigns variable addresses, stores the Jacobian pattern, then checks connectivity (`templib/andes-master/andes-master/andes/system/facade.py:279`). It may be called once; later device additions need a reload (`templib/andes-master/andes-master/andes/system/facade.py:288`). Devices of one type form one vectorized model, so each equation is evaluated once per model type over all its devices.

**Symbolic models and code generation.**

- Models declare `State`, `Algeb`, `ExtAlgeb`, parameters, services, transfer-function blocks and discrete components. Equations are strings (`e_str`), e.g. the swing equation at `templib/andes-master/andes-master/andes/models/synchronous/genbase.py:125` and `templib/andes-master/andes-master/andes/models/synchronous/genbase.py:130`.
- `generate_equations` sympifies the strings and calls `sp.lambdify` (`templib/andes-master/andes-master/andes/core/symprocessor.py:323`, `templib/andes-master/andes-master/andes/core/symprocessor.py:344`).
- `generate_jacobians` differentiates `f` and `g` with respect to the variable list, keeps only structural nonzeros, and stores them as fx, fy, gx, gy triplets (`templib/andes-master/andes-master/andes/core/symprocessor.py:436`, `templib/andes-master/andes-master/andes/core/symprocessor.py:463`). Derivatives with respect to **parameters** are not generated.
- The output is one Python file per model in `~/.andes/pycode`, stamped with an MD5 of the equations (`templib/andes-master/andes-master/andes/core/symprocessor.py:575`, `templib/andes-master/andes-master/andes/core/symprocessor.py:605`). Stale models are found by MD5 and regenerated incrementally (`templib/andes-master/andes-master/andes/system/codegen.py:192`).
- Numba is optional and off by default (`templib/andes-master/andes-master/andes/system/config_runtime.py:266`). It wraps `f`, `g`, the Jacobian functions and variable services (`templib/andes-master/andes-master/andes/core/model/model.py:1217`), not the Newton loop or the assembly.

**Jacobian assembly.** `j_update` evaluates per-model triplets, restores the stored pattern, then adds them in place with KVXOPT `ipadd` (`templib/andes-master/andes-master/andes/system/facade.py:941`, `templib/andes-master/andes-master/andes/system/facade.py:964`). The pattern always reserves the `gy` diagonal (`templib/andes-master/andes-master/andes/system/facade.py:1021`). Constant entries go into the template once (`templib/andes-master/andes-master/andes/system/facade.py:1032`).

**PFlow.** Newton-Raphson (default), a dishonest variant that stops refactorizing after `n_factorize` iterations, or SciPy Newton-Krylov (`templib/andes-master/andes-master/andes/routines/pflow.py:47`). A nonmonotone backtracking line search is on by default (`templib/andes-master/andes-master/andes/routines/pflow.py:33`). Q limits are optional through `pv2pq`; voltage limits are not enforced (`templib/andes-master/andes-master/andes/routines/pflow.py:20`).

**TDS.** Four methods are registered (`templib/andes-master/andes-master/andes/routines/daeint.py:559`):

| Name | Scheme | Step control |
| --- | --- | --- |
| `trapezoid` (default) | Implicit trapezoid | Newton-iteration heuristic |
| `backeuler` | Backward Euler | Same heuristic |
| `trap_adapt` | Trapezoid, one full step vs two half steps | Local error, order 2 (`templib/andes-master/andes-master/andes/routines/daeint.py:525`) |
| `qndf` | Variable order 1-5 NDF | Local error and order selection (`templib/andes-master/andes-master/andes/routines/qndf.py:1`) |

The differential and algebraic equations are solved simultaneously. With `h` the step, the trapezoid Newton matrix is (`templib/andes-master/andes-master/andes/routines/daeint.py:390`; KVXOPT lists blocks by column):

```
[ T - h/2 fx    -h/2 fy ]
[ s h gx         s h gy ]      s = g_scale (default 1)
```

- Defaults: fixed 1/30 s step, tolerance 1e-4, 15 iterations (`templib/andes-master/andes-master/andes/routines/tds.py:34`, `templib/andes-master/andes-master/andes/routines/tds.py:40`). The fixed step may shrink after non-convergence (`templib/andes-master/andes-master/andes/routines/tds.py:38`).
- Heuristic: at most 6 iterations grows the step 1.1x, 15 or more halves it, otherwise 0.95x (`templib/andes-master/andes-master/andes/routines/daeint.py:32`). Failure multiplies by 0.9 until a floor stops the run (`templib/andes-master/andes-master/andes/routines/daeint.py:65`).
- The Jacobian is refreshed lazily: at t=0, after a failed step, every third iteration beyond the fourth, and within 0.1 s of an event (`templib/andes-master/andes-master/andes/routines/daeint.py:162`).
- Detected chattering is accepted as **converged** (`templib/andes-master/andes-master/andes/routines/daeint.py:305`).

**Events.** Event times must be known in advance. `store_switch_times` gathers them and adds stops 1e-4 s before and after each (`templib/andes-master/andes-master/andes/system/facade.py:1844`, `templib/andes-master/andes-master/andes/system/facade.py:1874`), and `calc_h` never steps over one (`templib/andes-master/andes-master/andes/routines/tds.py:658`).

| Model | Effect | Source |
| --- | --- | --- |
| `Toggle` | Flips a device's `u` at time `t` | `templib/andes-master/andes-master/andes/models/timer.py:28` |
| `Fault` | Bus shunt fault from `tf` to `tc`; restores pre-fault algebraic values on clearing | `templib/andes-master/andes-master/andes/models/timer.py:88` |
| `Alter` | Applies `+ - * / =` to a parameter or constant at `t` | `templib/andes-master/andes-master/andes/models/timer.py:357` |
| `TimeSeries` | Sets fields at exact timestamps from xlsx/xls/csv | `templib/andes-master/andes-master/andes/models/timeseries.py:243` |
| `pert(t, system)` | User callback at every step attempt; sets `custom_event` to force rebuilds | `templib/andes-master/andes-master/andes/routines/tds.py:450`, `templib/andes-master/andes-master/andes/cases/ieee14/pert.py:6` |

**Status and islanding.** `set_status` changes a device's `u` and propagates effective status `ue = u * parent.ue` to its children, such as exciters of a tripped machine (`templib/andes-master/andes-master/andes/system/facade.py:1667`). A topology change marks the connectivity manager dirty; after the event it finds zero-degree buses and connected components by DFS over Line, Jumper and Fortescue (`templib/andes-master/andes-master/andes/core/connman.py:98`, `templib/andes-master/andes-master/andes/core/connman.py:162`). Only **single isolated buses** get special equations: their mismatch is zeroed and their diagonal set to a small value (`templib/andes-master/andes-master/andes/system/facade.py:931`, `templib/andes-master/andes-master/andes/system/facade.py:980`). Multi-bus islands are reported but not solved separately, shut down or given a new reference.

**Stability criterion.** After each accepted step, TDS stops if the maximum rotor angle spread among machines in the largest island reaches 180 degrees (`templib/andes-master/andes-master/andes/routines/criteria.py:10`, `templib/andes-master/andes-master/andes/routines/tds.py:1285`, `templib/andes-master/andes-master/andes/core/connman.py:243`).

**EIG.** Reduces to `As = T^-1 (fx - fy gy^-1 gx)`, folding zero-time-constant states into the algebraic part (`templib/andes-master/andes-master/andes/routines/eig.py:61`), then uses dense `numpy.linalg.eig` and participation factors (`templib/andes-master/andes-master/andes/routines/eig.py:229`, `templib/andes-master/andes-master/andes/routines/eig.py:247`). `sweep` recomputes eigenvalues over parameter values (`templib/andes-master/andes-master/andes/routines/eig.py:562`).

**CPF.** Predictor-corrector continuation with natural, arc-length or pseudo-arc-length parameterization, toward a load and generation target (`templib/andes-master/andes-master/andes/routines/cpf.py:79`, `templib/andes-master/andes-master/andes/routines/cpf.py:139`). Also traces QV curves (`templib/andes-master/andes-master/andes/routines/cpf.py:273`).

**SE.** Static weighted least squares (Gauss-Newton) or least absolute value, with a chi-squared test (`templib/andes-master/andes-master/andes/se/algorithms.py:19`, `templib/andes-master/andes-master/andes/se/algorithms.py:104`, `templib/andes-master/andes-master/andes/routines/se.py:212`). Dynamic estimation (EKF/UKF) is stated as future work (`templib/andes-master/andes-master/andes/routines/se.py:22`). The measurement Jacobian is numerical (`templib/andes-master/andes-master/andes/se/measurement.py:321`).

## Mathematical model

The documented form (`templib/andes-master/andes-master/andes/variables/dae.py:304`):

```
T x' = f(x, y)
0    = g(x, y)
```

- **States x:** rotor angle and speed, machine fluxes and transient voltages, exciter, governor, PSS, converter and PLL states, DC inductors and capacitors.
- **Algebraic y:** bus angle `a` and voltage magnitude `v` (polar form), machine currents and torques, controller signals. Static-generator variables replaced by dynamic models are removed at TDS start (`templib/andes-master/andes-master/andes/system/dae_compactor.py:34`).
- **Discrete z:** limiter and deadband flags, stored on request (`templib/andes-master/andes-master/andes/routines/tds.py:90`).
- **Inputs:** parameters and constants, changed only by events, callbacks or user code. There is no separate input vector `u(t)` or disturbance term in the DAE.

Swing equation, with `M` = 2H and speed in per unit:

```
delta' = 2 pi fn (omega - 1)
M omega' = tm - te - D (omega - 1)
```

Machine library: GENCLS, GENROU and PLBVFU1, with exciters, governors, PSS, WECC-style renewables, grid-forming converters (REGF1-3), distributed resources, motors, DC network and a 5-mass shaft (`templib/andes-master/andes-master/andes/models/__init__.py:12`). Lines are algebraic pi equivalents (`templib/andes-master/andes-master/andes/models/line/line.py:208`); line current is not a state or stored variable (`templib/andes-master/andes-master/andes/models/line/line.py:144`).

**Energy.** No energy or Hamiltonian function exists. Searched `andes/`, `docs/source` and `README.md` for hamilton, lyapunov, energy func, transient energy, TEF, equal area, kinetic and passiv: no hits. For classical machines on a lossless network one can be computed outside from ANDES outputs (our derivation, not ANDES code):

```
H = sum_i 1/2 M_i (2 pi fn) (omega_i - 1)^2  -  sum_i Pm_i delta_i  +  U_network(delta, a, v)
```

This is in per-unit power times radians; divide by `2 pi fn` for per-unit seconds. Resistance, constant-impedance loads and controllers break exact conservation, so it is then an accounting quantity, not a certificate.

**Critical clearing time.** There is no library routine. Two notebooks compute it by repeated simulation: a binary search (`templib/andes-master/andes-master/docs/source/tutorials/09-contingency-analysis.ipynb:571`) and a bus-by-clearing-time sweep (`templib/andes-master/andes-master/docs/source/gallery/critical-clearing-time.ipynb:232`).

## Inputs and outputs

**Read:** ANDES xlsx and json, MATPOWER `.m`, PSS/E `.raw` and `.dyr` (`templib/andes-master/andes-master/andes/io/__init__.py:23`). RAW v32, v33 and v34 are supported; other versions are parsed as v33 with a warning (`templib/andes-master/andes-master/andes/io/psse.py:28`, `templib/andes-master/andes-master/andes/io/psse.py:92`, `templib/andes-master/andes-master/andes/io/psse.py:232`). The RAW reader creates buses, loads, fixed and switched shunts, generators, lines, transformers and areas; it calls no parser for the two-terminal DC, VSC DC or FACTS blocks (`templib/andes-master/andes-master/andes/io/psse.py:284`). **Write:** xlsx and json only (`templib/andes-master/andes-master/andes/io/__init__.py:33`).

**Results.**

- `dae.ts` holds t, x, y and optionally z, f, h, i, plus observables (`templib/andes-master/andes-master/andes/variables/dae.py:579`). `TDS.get_timeseries(var)` returns a DataFrame with device `idx` columns (`templib/andes-master/andes-master/andes/routines/tds.py:1294`).
- Disk output is a compressed `.npz` with one matrix `[t, x, y, z]` and a `.lst` name file (`templib/andes-master/andes-master/andes/variables/dae.py:881`, `templib/andes-master/andes-master/andes/variables/dae.py:824`).
- The `Output` model limits which variables are stored (`templib/andes-master/andes-master/andes/models/misc/output.py:27`).
- EIG can export `As` to `.mat` (`templib/andes-master/andes-master/andes/routines/eig.py:949`). CPF exposes `lam`, `V`, `theta`, `max_lam` (`templib/andes-master/andes-master/andes/routines/cpf.py:152`).

**Traps when exchanging data.**

| Trap | Evidence |
| --- | --- |
| Values are converted to system base at setup; inputs stay in `vin`. Default bases are 100 MVA and 60 Hz | `templib/andes-master/andes-master/andes/system/facade.py:771`, `templib/andes-master/andes-master/andes/system/config_runtime.py:244` |
| `M` is 2H on machine base before conversion, not H | `templib/andes-master/andes-master/andes/models/synchronous/genbase.py:48` |
| `idx` is an external id of any type; `uid` is the 0-based position; `.a` is the DAE address. MATPOWER export falls back to `uid + 1` for string ids | `templib/andes-master/andes-master/andes/io/matpower.py:297` |
| Angles are radians internally; MATPOWER degrees are converted | `templib/andes-master/andes-master/andes/io/matpower.py:199` |
| MATPOWER export **assigns** rather than sums load per bus, so several PQ devices on one bus lose load; shunts behave the same | `templib/andes-master/andes-master/andes/io/matpower.py:355`, `templib/andes-master/andes-master/andes/io/matpower.py:361` |
| PQ loads become 100% constant impedance in TDS by default | `templib/andes-master/andes-master/andes/models/static/pq.py:98` |
| Altering `p0`/`q0` during TDS has no effect; change `Ppf`/`Qpf` with constant-power weights | `templib/andes-master/andes-master/andes/models/timer.py:375` |
| Line equations apply from-side shunts `gh`, `bh` at the to-bus, although `gk`, `bk` are defined; `build_ybus` uses the to-side values. The two disagree when from and to shunts differ | `templib/andes-master/andes-master/andes/models/line/line.py:195`, `templib/andes-master/andes-master/andes/models/line/line.py:216`, `templib/andes-master/andes-master/andes/models/line/line.py:277` |
| `rate_a/b/c` are labelled placeholders | `templib/andes-master/andes-master/andes/models/line/line.py:113` |

## Randomness, Markov states and time-varying parameters

Everything random found in the library:

| Feature | What it does | Source |
| --- | --- | --- |
| `Alter.rand` | One uniform draw in `[lb, ub]` at the event time | `templib/andes-master/andes-master/andes/models/timer.py:318` |
| `RandomService` | Redraws on every access. Accepts `func` but ignores it and calls `np.random.rand`. Not instantiated anywhere in `andes/` | `templib/andes-master/andes-master/andes/core/service.py:1587`, `templib/andes-master/andes-master/andes/core/service.py:1618` |
| Global seed | `np.random.seed` from runtime config, only if an int | `templib/andes-master/andes-master/andes/system/config_runtime.py:420` |
| SE measurement noise | Independent Gaussian noise from a local generator; the noise function is replaceable | `templib/andes-master/andes-master/andes/se/measurement.py:14`, `templib/andes-master/andes-master/andes/se/measurement.py:167` |
| `AndesEnv.disturbance_fn` | User hook called after each reset | `templib/andes-master/andes-master/andes/rl/env.py:181` |

**Not found.** Searched `andes/` (`.py`) for stochastic, random, noise, wiener, markov, ornstein, monte, probab, degrad, outage, reliab, weather, temperature; and `andes/` plus `docs/source` for hawkes, cox, poisson, weibull, mttf, mttr, failure rate, hazard, copula, importance sampling, SDE, Euler-Maruyama. The only hits were those above and unrelated text (NERC document titles, PVD1 "degrading" of output under abnormal voltage, the GAST temperature limiter, exponential exciter saturation). So there is no SDE integrator, outage model, Markov component state or ageing process.

**Time-varying inputs.** `TimeSeries` covers profiles with two limits its own docstring states: it is not applied in power flow, and interpolation is not implemented (`templib/andes-master/andes-master/andes/models/timeseries.py:262`, `templib/andes-master/andes-master/andes/models/timeseries.py:230`). Each timestamp also adds two extra stops at +/-1e-4 s.

**Delays.** A fixed `Delay` discrete block exists, in steps or seconds with interpolation (`templib/andes-master/andes-master/andes/core/discrete.py:1271`).

**State-dependent trips.** PVD1 has voltage and frequency trip curves with latching or self-resetting recovery (`templib/andes-master/andes-master/andes/models/distributed/pvd1.py:146`). DGPRCT1 implements timed IEEE 1547-2018 DG protection (`templib/andes-master/andes-master/andes/models/distributed/dgprct.py:486`). In DGPRCT1, reading the code suggests two wiring slips: the second over-frequency timer is driven by the under-frequency flag `Lfl2_zi`, and the third under-voltage timer by `LVl2_zi` (`templib/andes-master/andes-master/andes/models/distributed/dgprct.py:385`, `templib/andes-master/andes-master/andes/models/distributed/dgprct.py:447`). Check these before using it as a reference.

## Parallelism and performance design

- **Within a case:** NumPy vectorization over devices of one type, in double precision. Numba is optional; `numba_parallel` is off by default (`templib/andes-master/andes-master/andes/system/config_runtime.py:267`).
- **Linear solver:** KLU by default, with UMFPACK, SciPy `splu` and CuPy as options (`templib/andes-master/andes-master/andes/system/config_runtime.py:302`). KLU caches the symbolic factorization (`templib/andes-master/andes-master/andes/linsolvers/suitesparse.py:120`), but `solve` runs the numeric factorization on every call, i.e. each Newton iteration (`templib/andes-master/andes-master/andes/linsolvers/suitesparse.py:125`), and TDS requests a new symbolic factorization whenever it refreshes the Jacobian (`templib/andes-master/andes-master/andes/routines/daeint.py:180`).
- **GPU:** the CuPy path solves one system by iterative `lsqr` and copies matrix and result across the bus each call (`templib/andes-master/andes-master/andes/linsolvers/cupy.py:11`). Residuals and Jacobians stay on the CPU.
- **Allocation:** each Newton iteration builds a new sparse block matrix and a new dense right-hand side (`templib/andes-master/andes-master/andes/routines/daeint.py:390`, `templib/andes-master/andes-master/andes/routines/daeint.py:212`); Jacobian refresh rebuilds four sparse matrices (`templib/andes-master/andes-master/andes/variables/dae.py:467`); each stored step copies x and y into a dict (`templib/andes-master/andes-master/andes/variables/dae.py:595`).
- **Many cases:** one process per case file, joined in groups of `ncpu`, so a slow case holds up its group (`templib/andes-master/andes-master/andes/main.py:541`, `templib/andes-master/andes-master/andes/main.py:549`). This mode discards return values (`templib/andes-master/andes-master/andes/main.py:536`). `pool=True` returns full `System` objects (`templib/andes-master/andes-master/andes/main.py:558`) and the docs warn of high memory use (`templib/andes-master/andes-master/docs/source/tutorials/08-parameter-sweeps.ipynb:1004`).
- **Reuse:** `TDS.reinit()` restores the post-initialization state without reloading (`templib/andes-master/andes-master/andes/routines/tds.py:1164`). It does not rebuild the event schedule or RNG state; the CCT notebook clears `switch_dict` by hand after moving an event (`templib/andes-master/andes-master/docs/source/gallery/critical-clearing-time.ipynb:255`). Dill snapshots work only with the version that wrote them (`templib/andes-master/andes-master/andes/utils/snapshot.py:47`).
- **Claims in the source (not checked):** a 20 s simulation of a 2000-bus system "completes in seconds" on a desktop (`templib/andes-master/andes-master/README.md:65`), and `reinit` takes about 1 ms (`templib/andes-master/andes-master/andes/rl/env.py:22`).

## Interoperability

| Tool | Link in source | Direction |
| --- | --- | --- |
| MATPOWER | File reader (`templib/andes-master/andes-master/andes/io/matpower.py:23`); live exchange through `matpower-pip` with MATLAB/Octave (`templib/andes-master/andes-master/andes/interop/matpower.py:48`, `templib/andes-master/andes-master/andes/interop/matpower.py:123`) | Both, static data only |
| pandapower | `to_pandapower`, AC power flow check on by default (`templib/andes-master/andes-master/andes/interop/pandapower.py:436`); OPF setpoint mapping back (`templib/andes-master/andes-master/andes/interop/pandapower.py:137`); `make_GSF` shift factors (`templib/andes-master/andes-master/andes/interop/pandapower.py:579`) | Out, plus OPF results in |
| GridCal | `to_gridcal` (`templib/andes-master/andes-master/andes/interop/gridcal.py:174`) | Out |
| pypowsybl | `to_pypowsybl`, power flow explicitly unverified (`templib/andes-master/andes-master/andes/interop/pypowsybl.py:33`, `templib/andes-master/andes-master/andes/interop/pypowsybl.py:54`) | Out |
| PSS/E | RAW and DYR import only | In |
| PowerSimulationsDynamics.jl | No converter. PSID's tests compare eigenvalues of an 11-bus case with stored ANDES values (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/test/test_case_eigs.jl:2`) | Benchmark |

No reference to Dynawo, PyPSA, OpenDSS, SUNDIALS, PowerSimulations or PRAS was found in `andes/` `.py` files, `README.md` or `docs/source` `.md`/`.rst` files. Possible indirect routes: pypowsybl to a powsybl/Dynawo chain, and MATPOWER cases to PyPSA (both general knowledge, not verified). DiME streaming allows co-simulation messaging (`templib/andes-master/andes-master/andes/io/streaming.py:23`).

The pandapower docstring warns not to re-run PFlow on a system after TDS initialization because it breaks addressing (`templib/andes-master/andes-master/andes/interop/pandapower.py:468`).

## Limitations for this project

| Limitation | Evidence | Consequence for P(X\|Y) |
| --- | --- | --- |
| No joint failure model given Y | Search above; events are user-listed devices and times (`templib/andes-master/andes-master/andes/models/timer.py:14`) | Failure sampling, common-mode weather dependence and correlation must all come from outside |
| No exogenous SDEs | Only a single uniform draw per `Alter` event | Y paths can only be injected as pre-computed timestamps, each adding three stops |
| No Markov or degradation states | Search above | Component state history, repair and ageing must live outside ANDES |
| Limit states are not located in time | Events are scheduled ahead (`templib/andes-master/andes-master/andes/system/facade.py:1844`); search for zero-crossing, root finding, event location and bisection in `andes/` found nothing | A callback can trip on `g(x) <= 0`, but only at step boundaries, so trip time error is up to one step |
| No thermal line trip or cascade logic | `rate_a` is a placeholder and no model uses it; no "cascad" or "overload" in `andes/`; searches for UFLS, UVLS, distance relay, overcurrent and load shed found none | Cascades need a user callback for overload, relay and shedding rules |
| Weak island handling | Only single isolated buses are treated (`templib/andes-master/andes-master/andes/core/connman.py:140`, `templib/andes-master/andes-master/andes/system/facade.py:931`) | A multi-bus island without generation may go singular or diverge. Post-separation states, central to cascades, are unreliable |
| Failure label is coarse | 180-degree spread in the largest island only (`templib/andes-master/andes-master/andes/routines/criteria.py:24`). Offline machines are not filtered when addresses are gathered (`templib/andes-master/andes-master/andes/models/group.py:1088`), so a tripped machine's frozen angle may trigger it | `busted` mixes real instability with numerical failure. Using it as the event {X in C} biases the estimate |
| No Hamiltonian or energy margin | Search above | H(x) and its dissipation must be computed from outputs |
| No parameter sensitivities | Jacobian is taken with respect to variables only (`templib/andes-master/andes-master/andes/core/symprocessor.py:436`) | First-order variance propagation needs finite differences or separate differentiation |
| No rare-event sampling | No importance sampling, splitting or weights found | Plain Monte Carlo only; small probabilities need impractically many runs |
| No scenario batching | One `System` holds one set of x, y (`templib/andes-master/andes-master/andes/variables/dae.py:334`) | Opposite layout to ours: ANDES vectorizes across devices, we put scenarios in SIMD lanes |
| Interpreter in the hot loop | Newton loop, events and assembly are Python (`templib/andes-master/andes-master/andes/routines/daeint.py:159`) | Runs are suited to hundreds or thousands of cases, not millions (our judgment, not measured) |
| No ISA-specific or browser target | No avx, simd, webgl, wasm, emscripten or pyodide in `andes/`, `README.md` or `docs/source` text files | AVX2 on Alder Lake and AVX-512 on EPYC depend on NumPy, Numba and KLU builds; nothing reaches WebGL |
| Positive-sequence phasor scope | Algebraic network (`templib/andes-master/andes-master/andes/models/line/line.py:208`) | Electromagnetic inverter trips cannot be represented |
| GPL-3.0-or-later | `templib/andes-master/andes-master/LICENSE:5` | Linking or copying into a distributed engine would require GPL terms for the combined work. Running it internally and comparing numbers does not (general knowledge, not legal advice) |

**Fair strengths.** Broad, readable model library; exact symbolic Jacobians; native PSS/E input; several routines on one consistent model; documented comparisons with TSAT on NPCC 140-bus and with TSAT and PSS/E on WECC 179-bus (`templib/andes-master/andes-master/README.md:70`). Most rows above are scope differences, not defects.

## What to borrow

GPL applies to all ANDES code, including generated-code templates and probably its edited case files. **Take ideas only; do not copy or translate source.** Write from the published papers and standards.

1. **Single symbolic source, many outputs** (`templib/andes-master/andes-master/andes/core/symprocessor.py:290`). Generate C++ AVX2, AVX-512 and GLSL kernels from one equation definition, with scenarios as the vector dimension. Also emit `df/dp` and `dg/dp`, which ANDES omits.
2. **Fixed sparsity pattern with constant entries separated** (`templib/andes-master/andes-master/andes/system/facade.py:1003`). Compute once per topology and share across scenarios.
3. **Simultaneous implicit DAE step with lazy Jacobians** (`templib/andes-master/andes-master/andes/routines/daeint.py:162`), and scaling of algebraic residuals by the step size (`templib/andes-master/andes-master/andes/routines/daeint.py:186`).
4. **Error-controlled integration with a restart window after events** (`templib/andes-master/andes-master/andes/routines/daeint.py:414`). The NDF method is published (Shampine and Reichelt 1997), so it can be written independently.
5. **Status propagation** `ue = u * parent.ue` (`templib/andes-master/andes-master/andes/system/facade.py:1667`). This maps well onto AND operations on our failure bitsets.
6. **Cheap episode reset** (`templib/andes-master/andes-master/andes/routines/tds.py:1164`). Solve one initial condition, then branch many scenarios, but reset the event list and RNG too.
7. **Three-way outcome labels:** stable, unstable, non-convergent (`templib/andes-master/andes-master/docs/source/gallery/critical-clearing-time.ipynb:205`). Keep numerical failure separate from physical failure in every estimator.
8. **CPF maximum loading** as a smooth limit state: `g = lambda_max - 1`.

## Use as an offline reference

Run ANDES as a separate process and exchange files. Bundled cases (bus counts read from the RAW files): WSCC 9, Kundur 10, IEEE 14, IEEE 39, Nordic 44, NPCC 140 and WECC 179, under `templib/andes-master/andes-master/andes/cases`. The GB network's dynamic data is randomly generated, so use it for power flow only (`templib/andes-master/andes-master/andes/cases/GBnetwork/README.md`).

| Our quantity | ANDES check | Setup notes |
| --- | --- | --- |
| AC power flow V, angle | `PFlow`, `dae.y` | Match PV-to-PQ and load conversion settings |
| DC or PTDF screening error | `PFlow` flows on flagged samples | Compute flows from V; they are not stored |
| Swing and GENROU trajectories | `TDS` with `trapezoid`, then `qndf` | Same load model; halve the step and confirm both agree |
| Hamiltonian H(x) drift | Our H evaluated on `omega`, `delta`, `a`, `v` | GENCLS, D=0, ra=0, lossless lines, no controllers; H should be constant between events up to integration error |
| Trip and limit-state decisions | Replay a sampled trip sequence with `Toggle` and `Fault` | Compare state before and after each event |
| Critical clearing time | Bisection on `Fault.tc` | Reload or clear `switch_dict` each time |
| Small-signal margin | `EIG.mu` | Compare the rightmost eigenvalues |
| Voltage collapse margin | `CPF.max_lam` | Same loading direction |

Recommended order: GENCLS on 9 buses, then IEEE 39 with controls, then a stratified sample of flagged Monte Carlo scenarios, including near-boundary ones. Agreement with ANDES checks equations and integration. It says nothing about probabilities, which ANDES does not model.

## Unverified

- Nothing was executed: no timings, accuracy or convergence claims were tested, including the README performance and TSAT/PSS/E statements.
- Exact release version, because `_version.py` is absent.
- The apparent defects (line to-side shunt, DGPRCT1 timers, MATPOWER export of several loads per bus, offline machines in the angle criterion) come from reading code, not from a failing test.
- Behavior of multi-bus islands without generation was inferred from missing handling.
- Renewable, DC and motor model equations were not reviewed against their standards.
- Internal threading of KLU, NumPy or Numba builds, and behavior on Alder Lake or EPYC.
- License status of the bundled case data.
