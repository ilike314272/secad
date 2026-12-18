# pandapower

pandapower is a Python library for steady-state modelling and analysis of electric networks: balanced and three-phase power flow, DC flow, distribution factors, OPF, IEC 60909 short circuit, static state estimation, quasi-static time series with controllers, contingency analysis and simple overcurrent protection. The network is a set of pandas tables of physical equipment; the solvers work on a PYPOWER-style array case derived from them. Version 4.0.0 (`templib/pandapower-develop/pandapower-develop/pandapower/_version.py:1`), Python >= 3.11 (`templib/pandapower-develop/pandapower-develop/pyproject.toml:19`), BSD 3-Clause (`templib/pandapower-develop/pandapower-develop/LICENSE:1`). Native speed comes from SciPy, numba and optional external packages; the repository itself is Python.

Citations are relative to the repository root. A bare `:123` or bare file name refers to the file or directory cited just before it. Everything cited was read; nothing was run.

## How it works

```
net (pandas tables)          one row per physical element, arbitrary indices
  | _pd2ppc                  templib/pandapower-develop/pandapower-develop/pandapower/pd2ppc.py:133
  v
ppc  (bus/branch/gen arrays) all elements; switches fused, trafos -> equivalent branches
  | _ppc2ppci                templib/pandapower-develop/pandapower-develop/pandapower/pd2ppc.py:309   drop out-of-service, sort, renumber 0..n-1
  v
ppci --> Ybus/Sbus --> Newton (or bfsw/gs/fdxb/fdbx/helm, DC)
  | _ppci_to_net             templib/pandapower-develop/pandapower-develop/pandapower/powerflow.py:207
  v
net.res_* tables
```

- **Net.** `pandapowerNet` is a dict of DataFrames. The element table list starts at `templib/pandapower-develop/pandapower-develop/pandapower/network_structure.py:43` (bus, load, sgen, storage, gen, switch, shunt, svc, ssc, vsc, ext_grid, line, trafo, trafo3w and so on).
- **Conversion.** `_pd2ppc` builds buses, branches, PQ injections, shunts, auxiliary buses for open line ends, then runs a connectivity check and adds generators (`templib/pandapower-develop/pandapower-develop/pandapower/pd2ppc.py:182-251`). The connectivity check is a breadth-first search from a virtual node tied to all slack buses; unreachable buses are taken out of service (`templib/pandapower-develop/pandapower-develop/pandapower/auxiliary.py:820-833`). An island without a slack is therefore de-energized. It is not re-dispatched.
- **AC solve.** `runpp` (`templib/pandapower-develop/pandapower-develop/pandapower/run.py:105`) selects among `nr`, `iwamoto_nr`, `bfsw`, `gs`, `fdbx`, `fdxb`, `helm` (`templib/pandapower-develop/pandapower-develop/pandapower/run.py:130-139`), default tolerance 1e-8 (`templib/pandapower-develop/pandapower-develop/pandapower/run.py:111`). Failure raises `LoadflowNotConverged` (`templib/pandapower-develop/pandapower-develop/pandapower/powerflow.py:216-220`).
- **Q limits.** With enforcement on, an outer loop converts violating PV buses to PQ and re-solves (`templib/pandapower-develop/pandapower-develop/pandapower/pf/run_newton_raphson_pf.py:239-298`).
- **DC solve.** `rundcpp` (`templib/pandapower-develop/pandapower-develop/pandapower/run.py:409`) builds B matrices and does one sparse solve (`templib/pandapower-develop/pandapower-develop/pandapower/pf/run_dc_pf.py:34`, `templib/pandapower-develop/pandapower-develop/pandapower/pypower/dcpf.py:42`).
- **Distribution factors.** `makePTDF` (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/make_ptdf.py:23`), `makeLODF` and `makeOTDF` (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/make_lodf.py:33`, `:68`), table-level wrappers and phase-shift factors in `templib/pandapower-develop/pandapower-develop/pandapower/sensitivity/` (`templib/pandapower-develop/pandapower-develop/pandapower/sensitivity/ptdf.py:493`, `templib/pandapower-develop/pandapower-develop/pandapower/sensitivity/lodf.py:391`, `templib/pandapower-develop/pandapower-develop/pandapower/sensitivity/psdf.py:39`).
- **Control.** `run_control` (`templib/pandapower-develop/pandapower-develop/pandapower/control/run_control.py:261`) alternates controller actions and power flows until every controller reports convergence, by level and order (`templib/pandapower-develop/pandapower-develop/pandapower/control/run_control.py:205-246`). Controllers derive from `Controller` (`templib/pandapower-develop/pandapower-develop/pandapower/control/basic_controller.py:138`).
- **Time series.** `run_timeseries` (`templib/pandapower-develop/pandapower-develop/pandapower/timeseries/run_time_series.py:394`) is a sequential loop over steps (`templib/pandapower-develop/pandapower-develop/pandapower/timeseries/run_time_series.py:387-391`). `ConstControl` copies profile values from a `DFData` frame into the net; `OutputWriter` logs selected results.
- **Contingency.** `run_contingency` (`templib/pandapower-develop/pandapower-develop/pandapower/contingency/contingency.py:91`) sets one element out of service, re-solves, restores it (`:184-199`), and keeps aggregate extremes (`:463-470`). `run_contingency_ls2g` (`:216`) hands the batch to lightsim2grid's C++ `ContingencyAnalysisCPP` (`:312`).
- **State estimation.** Static estimators: WLS, WLS with zero-injection constraints, IRWLS, LP, general optimization, AF-WLS (`templib/pandapower-develop/pandapower-develop/pandapower/estimation/state_estimation.py:35-41`), with chi-square and largest-normalized-residual bad-data tests (`:340-393`, `:398-476`).
- **Protection.** `calculate_protection_times` (`templib/pandapower-develop/pandapower-develop/pandapower/protection/run_protection.py:6`) evaluates each fuse or overcurrent relay once against a solved short circuit or power flow and returns a DataFrame of trip times.
- **OPF.** Built-in AC OPF uses PIPS (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/pipsopf_solver.py:27`); the Julia bridge (`templib/pandapower-develop/pandapower-develop/pandapower/runpm.py`) adds AC/DC OPF, redispatch, expansion planning, switching and storage variants (`:170`, `:235`, `:300`, `:397`, `:475`, `:548`).

## Mathematical model

**AC power flow.** Unknowns are bus voltage angles (PV, PQ) and magnitudes (PQ). Residual `F = V conj(Ybus V) - Sbus(|V|)`, with the convergence test on the infinity norm (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/newtonpf.py:904-913`, `:1071-1073`). Each iteration assembles a Jacobian and solves `dx = -J^-1 F` (`:580`, `:708`). FACTS and DC-grid unknowns extend the same system. Loads can be ZIP: `S(V) = S0 (cp + ci |V| + cz |V|^2)` (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/make_s_bus.py:22-36`).

**Line parameters.** R and X are scaled by `kV^2/sn_mva`; B comes from `c_nf_per_km` and `f_hz` (`templib/pandapower-develop/pandapower-develop/pandapower/build_branch.py:286-291`, `:320-323`).

**DC flow.** `P = Bbus theta + Pshift` (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/make_b_dc.py:28-40`), where susceptance is `1/(x tap)`, i.e. resistance is ignored.

**Outage factors.** `LODF_lk = H_lk / (1 - h_k)` from the PTDF; bridge outages (`h_k = 1`) have no finite factor (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/make_lodf.py:33-65`) and the table wrapper reports NaN (`templib/pandapower-develop/pandapower-develop/pandapower/sensitivity/lodf.py:70-81`).

**Conductor temperature (TDPF).** This is the most relevant physics in the package. With `tdpf=True`, line temperature becomes a Newton unknown and resistance is updated inside the iteration (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/newtonpf.py:570-576`, `:725-726`, residual at `:787-793`):

```
R(T)  = R_ref (1 + alpha (T - T_ref))
T_ss  = a0 + a1 I^2 + a2 I^4                (Ngoko)    templib/pandapower-develop/pandapower-develop/pandapower/pf/create_jacobian_tdpf.py:135, :234-236
T_ss  = T_air + R_theta P_loss              (Frank)    templib/pandapower-develop/pandapower-develop/pandapower/pf/create_jacobian_tdpf.py:126
T(dt) = T_ss - (T_ss - T0) exp(-dt/tau)                templib/pandapower-develop/pandapower-develop/pandapower/pf/create_jacobian_tdpf.py:131
tau   = m c / (h_r + h_c)                              templib/pandapower-develop/pandapower-develop/pandapower/pf/create_jacobian_tdpf.py:241
```

`h_r` is linearized radiation (`:227`), `h_c` is the larger of forced and natural convection correlations as a function of wind speed, wind angle and air temperature (`:246-269`), and solar gain enters `a0` (`:234`). The heat-balance terms are those of IEEE 738, but the code implements a linearized/quartic approximation after Frank et al. and Ngoko et al. (`:88`, `:91`), not the standard's iterative balance. The tests do compare it with worked examples quoted from the IEEE conductor standard; example 1 asserts agreement within about 4 °C (`templib/pandapower-develop/pandapower-develop/test/loadflow/test_tdpf.py:373-428`). `delay = None` gives steady state; otherwise it is the exact solution of a first-order ODE for constant inputs over the step.

**Transformer temperature.** Optional post-processing through the external `transformer-thermal-model` library (IEC 60076-7); the result never changes the power flow (`templib/pandapower-develop/pandapower-develop/pandapower/pf/transformer_thermal.py:6-13`).

**Short circuit.** IEC 60909 three-, two- and single-phase faults (`templib/pandapower-develop/pandapower-develop/pandapower/shortcircuit/calc_sc.py:32`, `:53-58`): a quasi-static equivalent-source calculation.

**Relay and fuse curves.** IDMT: `t = tms k / ((I/Is)^alpha - 1) + t_grade` (`templib/pandapower-develop/pandapower-develop/pandapower/protection/protection_devices/ocrelay.py:249`). Fuse melting curves are interpolated by log-log PCHIP (`templib/pandapower-develop/pandapower-develop/pandapower/protection/protection_devices/fuse.py:83-93`).

**State estimation.** Gauss-Newton on `min (z-h(x))^T R^-1 (z-h(x))`, gain matrix `G = H^T R^-1 H` (`templib/pandapower-develop/pandapower-develop/pandapower/estimation/algorithm/base.py:75-172`).

States versus inputs:

| Quantity | Role |
|---|---|
| Bus V, theta; optional line T; FACTS/VSC unknowns | Solved algebraic states |
| Load, sgen, gen P, gen V setpoints, weather columns, `in_service`, switch positions | Exogenous inputs, deterministic |
| Transformer taps, shunt steps | Discrete controller states |
| Storage energy | Table metadata only; "not considered in the power flow" (`templib/pandapower-develop/pandapower-develop/doc/elements/storage.rst:51`) |
| Rotor angle, frequency, flux, governor and exciter states | Absent |

## Inputs and outputs

- **Files.** JSON, pickle and Excel (`templib/pandapower-develop/pandapower-develop/pandapower/file_io.py:51-269`); SQLite/PostgreSQL (`templib/pandapower-develop/pandapower-develop/pandapower/sql_io.py:271-463`); converters below.
- **Results.** `res_bus` (`vm_pu`, `va_degree`, `p_mw`, `q_mvar`), `res_line` (P/Q at both ends, `i_ka`, `loading_percent`, and with TDPF `temperature_degree_celsius` and `r_theta_kelvin_per_mw`) (`templib/pandapower-develop/pandapower-develop/pandapower/results_branch.py:136-166`), and matching tables for other elements.
- **Units.** MW, Mvar, kV, kA, %, degrees; transformer iron losses are in kW (`templib/pandapower-develop/pandapower-develop/doc/about/units.rst:61`). Voltages are line-to-line and powers three-phase (`templib/pandapower-develop/pandapower-develop/doc/about/units.rst:33-35`).

Traps for anyone comparing results:

| Trap | Evidence |
|---|---|
| Default frequency 50 Hz; US nets need `f_hz=60`. The frequency scales charging only, because X is given in ohms | `templib/pandapower-develop/pandapower-develop/pandapower/network.py:223`; `templib/pandapower-develop/pandapower-develop/doc/about/units.rst` (Frequency) |
| `from_mpc` also defaults to 50 Hz | `templib/pandapower-develop/pandapower-develop/pandapower/converter/matpower/from_mpc.py:28` |
| Base power defaults to 1 MVA, not 100 | `templib/pandapower-develop/pandapower-develop/pandapower/network.py:224`; `templib/pandapower-develop/pandapower-develop/doc/about/units.rst:67` |
| `load`, `storage`, `shunt`, `ward` and `res_bus` use the consumer sign; `gen`, `sgen`, `ext_grid` use the generator sign | `templib/pandapower-develop/pandapower-develop/doc/about/units.rst:79-90` |
| DataFrame bus indices are arbitrary; `ppci` indices are consecutive, after fusing and dropping | `templib/pandapower-develop/pandapower-develop/pandapower/pd2ppc.py:332-367` |
| `loading_percent` is maximum-end current over `max_i_ka * df * parallel` (one rating; not MATPOWER MVA rateA) | `templib/pandapower-develop/pandapower-develop/pandapower/results_branch.py:125-151` |
| TDPF docs name the column `outer_diameter_m`; the code requires `conductor_outer_diameter_m` | `templib/pandapower-develop/pandapower-develop/doc/powerflow/ac.rst:119`; `templib/pandapower-develop/pandapower-develop/pandapower/auxiliary.py:1502` |
| TDPF weather defaults: air 35 °C, wind 0.6 m/s at 45°, solar 900 W/m², start 20 °C. Missing data does not raise an error | `templib/pandapower-develop/pandapower-develop/pandapower/auxiliary.py:1484-1501` |

## Randomness, Markov states and time-varying parameters

**Randomness.** There is no sampling engine. Searching `np.random`, `import random`, `random.`, `default_rng` in `templib/pandapower-develop/pandapower-develop/pandapower/` (`*.py`) finds only Gaussian noise for synthetic measurements (`templib/pandapower-develop/pandapower-develop/pandapower/estimation/util.py:168`), random cable-type choice in test-network generators (`templib/pandapower-develop/pandapower-develop/pandapower/networks/kerber_networks.py:243`), and random picks in verification helpers (`templib/pandapower-develop/pandapower-develop/pandapower/sensitivity/lodf.py:111`, `templib/pandapower-develop/pandapower-develop/pandapower/sensitivity/ptdf.py:89`).

A tutorial, `templib/pandapower-develop/pandapower-develop/tutorials/uncertainties_in_powerflow.ipynb`, does show Monte Carlo use: it draws 1000 samples of two loads (triangular) and one PV unit (beta) with NumPy and pushes them through `run_timeseries` as if they were time steps. So scenario studies are possible, with the sampling, dependence and statistics all supplied by the user. The draws in that example are independent.

**Markov states, reliability.** None. Searched `monte carlo|reliab|markov|mttr|mtbf|saidi|weibull|failure rate|forced outage|cascad|hamiltonian|energy function|stochastic|probabil|degradation|ageing|aging` and `weather|fragil|common.mode|copula|hazard|lole|eue|unserved|energy not supplied` (case-insensitive) in `templib/pandapower-develop/pandapower-develop/pandapower/` and `templib/pandapower-develop/pandapower-develop/doc/` (`*.py`, `*.rst`). Hits were unrelated (cascade control, chi-square false alarm, a PowerFactory probabilistic-load-flow warning at `templib/pandapower-develop/pandapower-develop/pandapower/converter/powerfactory/pf_export_functions.py:188`).

**Time-varying parameters.** Any table column can be driven by a profile, including `in_service`, `r_ohm_per_km`, `max_i_ka` and weather (`templib/pandapower-develop/pandapower-develop/pandapower/control/controller/const_control.py:127-143`). Degradation could therefore be *replayed*, not modelled. Line-parameter changes force a Ybus rebuild (`:121-122`).

**Thermal memory.** Transformer top-oil state is chained between steps automatically (`templib/pandapower-develop/pandapower-develop/pandapower/timeseries/run_time_series.py:143-160`). Conductor temperature is not: each step starts from `net.line.temperature_degree_celsius` (`templib/pandapower-develop/pandapower-develop/pandapower/build_branch.py:298`), and the user must copy the result back with a small controller, as `templib/pandapower-develop/pandapower-develop/tutorials/temperature_dependent_power_flow_timeseries.ipynb` explains. Omitting this gives plausible-looking wrong temperatures.

## Parallelism and performance design

- **numba.** Jacobian assembly and several conversion loops are `jit(nopython=True, cache=True)` (`templib/pandapower-develop/pandapower-develop/pandapower/pf/create_jacobian.py:23-52`, `templib/pandapower-develop/pandapower-develop/pandapower/auxiliary.py:925-927`). No `prange`, `parallel=True` or `fastmath` was found in `templib/pandapower-develop/pandapower-develop/pandapower/`.
- **Linear algebra.** Newton calls `spsolve` each iteration (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/newtonpf.py:708`), so factorization is repeated and no symbolic analysis is kept. Arithmetic is double precision: no `float32` or `complex64` in `templib/pandapower-develop/pandapower-develop/pandapower/pf/` or `templib/pandapower-develop/pandapower-develop/pandapower/pypower/`.
- **Recycling.** Time series can skip rebuilding Ybus, PQ or generator arrays when only some inputs change (`templib/pandapower-develop/pandapower-develop/pandapower/timeseries/run_time_series.py:170-248`, `templib/pandapower-develop/pandapower-develop/pandapower/pf/run_newton_raphson_pf.py:137`). Contingency analysis disables it (`templib/pandapower-develop/pandapower-develop/pandapower/contingency/contingency.py:135-136`).
- **Processes.** The only in-package parallelism is `multiprocessing.Pool` over contingencies, default one process (`templib/pandapower-develop/pandapower-develop/pandapower/contingency/contingency_parallel.py:57`, `:148-150`). Searched `multiprocess|joblib|ThreadPool|concurrent|cupy|prange|parallel=True|torch|fastmath` in `templib/pandapower-develop/pandapower-develop/pandapower/`.
- **Batched DC.** `run_ptdf_dc_profile` evaluates all time steps with one dense product `dP * PTDF^T` (`templib/pandapower-develop/pandapower-develop/pandapower/sensitivity/ptdf.py:222-224`). This is a genuine many-scenario kernel for fixed topology.
- **Dense factors.** PTDF is a dense branch-by-bus array (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/make_ptdf.py:74`), with a factorized path working in blocks of 32 rows (`:92-95`).
- **lightsim2grid (C++).** Two separate hooks:
  - *Newton in `runpp`*: `newtonpf_new` (`templib/pandapower-develop/pandapower-develop/pandapower/pf/run_newton_raphson_pf.py:45`, `:190-193`). **In this snapshot the hook appears unreachable**: availability is tested with the misspelled module name `find_spec("lightsim2gird")` (`templib/pandapower-develop/pandapower-develop/pandapower/auxiliary.py:84`), so the flag stays False and `_check_lightsim2grid_compatibility` falls back to the Python Newton (`:1386-1392`). The fallback is silent with the default `"auto"`. Even when available it excludes voltage-dependent loads, TDPF, FACTS and DC grids (`:1397-1463`).
  - *Batch contingency*: uses the correctly spelled name (`templib/pandapower-develop/pandapower-develop/pandapower/contingency/contingency.py:30`) and prefers KLU (`:62-67`), but does not support three-winding transformer outages (`:320`).
- **power-grid-model (C++).** `runpp_pgm` converts the net and calls `calculate_power_flow` for one case (`templib/pandapower-develop/pandapower-develop/pandapower/run.py:315-406`); generators, DC lines, SVC, TCSC, xward and impedance elements are not converted (`templib/pandapower-develop/pandapower-develop/doc/powerflow/ac.rst:229-230`).
- **Target hardware.** No SIMD, AVX or WebGL code: searched `webgl|avx|simd` in `templib/pandapower-develop/pandapower-develop/pandapower/` and `templib/pandapower-develop/pandapower-develop/doc/` (`*.py`, `*.rst`, `*.toml`).

## Interoperability

Core converters:

| Format | Direction | What is lost or altered |
|---|---|---|
| PYPOWER ppc | out, `templib/pandapower-develop/pandapower-develop/pandapower/converter/pypower/to_ppc.py:21` | In-service elements only, buses renumbered (`:135`); voltage-dependent loads not represented (`:122-132`); controllers, thermal and protection data have no place in ppc. Suspected defect: the delete list omits `BR_X_ASYM` and repeats `BR_G_ASYM` (`:146`), leaving one extra branch column |
| PYPOWER ppc | in, `templib/pandapower-develop/pandapower-develop/pandapower/converter/pypower/from_ppc.py:53` | Areas (`:98`), mBase, PQ capability, ramps, APF (`:231-232`), rateB/rateC (`:392`) unused; rateA 0 becomes a very large rating (`:270`); line length set to 1 km (`:294`); costs above quadratic truncated (`:618-623`) |
| MATPOWER `.mat`/`.m` | in, `templib/pandapower-develop/pandapower-develop/pandapower/converter/matpower/from_mpc.py:26`; out, `templib/pandapower-develop/pandapower-develop/pandapower/converter/matpower/to_mpc.py:20` (`.mat`) | As ppc. `.m` reading needs `matpowercaseframes` |
| PowerModels / PandaModels.jl | out and results back, `templib/pandapower-develop/pandapower-develop/pandapower/converter/pandamodels/to_pm.py:99` | Voltage-dependent loads unsupported (`:221-227`), angle limits clamped to ±60° (`:351-357`), reactive costs ignored (`:523-525`), at most quadratic cost (`:539-540`) |
| PowerFactory `.pfd` | in, `templib/pandapower-develop/pandapower-develop/pandapower/converter/powerfactory/export_pfd_to_pp.py:18` | Needs a working PowerFactory; "Not all possible settings" import (`templib/pandapower-develop/pandapower-develop/doc/converter/powerfactory.rst:34`); parallel three-winding units give wrong results (`templib/pandapower-develop/pandapower-develop/pandapower/converter/powerfactory/pp_import_functions.py:3371-3375`); only fuses come from protection |
| CIM CGMES 2.4.15 / 3.0 | in, `templib/pandapower-develop/pandapower-develop/pandapower/converter/cim/cim2pp/from_cim.py:148` | Errors ignored by default (`:176-177`); non-voltage regulation targets ignored; machine dynamics are not a listed input profile (`templib/pandapower-develop/pandapower-develop/doc/converter/cgmes.rst`) |
| UCTE | in, `templib/pandapower-develop/pandapower-develop/pandapower/converter/ucte/from_ucte.py:37` | Steady-state data only; missing line rating filled with 9999 kA (`templib/pandapower-develop/pandapower-develop/pandapower/converter/ucte/ucte_converter.py:237`) |
| JAO static grid | in, `templib/pandapower-develop/pandapower-develop/pandapower/converter/jao/from_jao.py:23` | No load or generation (`:43-46`); missing ratings filled with 999 kA (`:64`) |
| pypowsybl (XIIDM) | in, `templib/pandapower-develop/pandapower-develop/pandapower/converter/pypowsybl/from_pypowsybl.py:16` | Buses, generators, lines, transformers, loads, switches only (`templib/pandapower-develop/pandapower-develop/pandapower/converter/pypowsybl/pypowsybl_converter.py:172-178`), so shunts, SVC and HVDC are not created; fictitious default ratings and 1 km lengths (`:99-118`) |
| OpenDSS | in, `templib/pandapower-develop/pandapower-develop/pandapower/converter/opendss/from_dss.py:171` | Positive sequence only (`:6-15`); taps frozen (`:442-446`); transformers with more than two windings (`:418`) and shunt reactors (`:353`) skipped |

A status trap in `from_ppc`: branch status is applied to lines only (`templib/pandapower-develop/pandapower-develop/pandapower/converter/pypower/from_ppc.py:305`). The transformer and impedance calls (`:368-389`, `:415-430`) pass no `in_service`, whose default is True (`templib/pandapower-develop/pandapower-develop/pandapower/network_schema/trafo.py:189`). An out-of-service transformer in a MATPOWER case would therefore import as in service. Read from code, not executed.

Exchange with the other surveyed tools:

| Tool | Link |
|---|---|
| MATPOWER | Both directions through mpc files |
| ANDES | ANDES provides `to_pandapower` (`templib/andes-master/andes-master/andes/interop/pandapower.py:436`), but pins `pandapower>=3,<=3.4` (`templib/andes-master/andes-master/pyproject.toml:76`), which excludes this 4.0.0 snapshot |
| PyPSA | PyPSA provides a beta import from pandapower (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2632`) that does not support three-winding transformers, switches, `in_service`, shunt impedances or taps (`:2672`). No export back |
| OpenDSS | Import only, above |
| Dynawo | No direct link. Both sides touch IIDM data through PowSyBl (general knowledge, not verified) |
| PRAS, PowerSimulationsDynamics.jl, SUNDIALS | None: names not found in `templib/pandapower-develop/pandapower-develop/pandapower/` or `templib/pandapower-develop/pandapower-develop/doc/` (`*.py`, `*.rst`). A MATPOWER file is the plausible static bridge to the Sienna stack (general knowledge, not verified) |

## Limitations for this project

pandapower is strong at what it targets: broad equipment models, readable tables, many importers, coupled conductor heating, and a substantial test suite. The gaps below are mostly scope differences.

| Limitation | Evidence | Consequence for P(X\|Y) |
|---|---|---|
| No joint probability model | No sampling or dependence code (searches above); profiles are looked up per step, `templib/pandapower-develop/pandapower-develop/pandapower/timeseries/data_sources/frame_data.py:40` | Gives `X = f(Y)` for one deterministic Y. Joint dependence of X_1..X_n given Y, common-mode shocks and conditional probabilities must be built outside |
| No exogenous SDEs | Only user-supplied DataFrames drive the net, `templib/pandapower-develop/pandapower-develop/pandapower/timeseries/data_sources/frame_data.py:13` | Wind, temperature, load and fire processes need an external generator |
| No Markov or degradation states | Searches above; `in_service` is a boolean | Failure/repair chains, hazard rates and ageing have no state or parameters here |
| No dynamics, so no Hamiltonian or stored-energy state | Unknowns are algebraic, `templib/pandapower-develop/pandapower-develop/pandapower/pypower/newtonpf.py:904-913`; searches for swing, rotor, `hamiltonian`, `energy function` found no model | Kinetic/potential energy, synchronism margins and energy-based limit states cannot be obtained |
| Protection does not act on the network | One pass, returns a table, `templib/pandapower-develop/pandapower-develop/pandapower/protection/run_protection.py:24-30`; `status_to_net` is defined in both devices (`templib/pandapower-develop/pandapower-develop/pandapower/protection/protection_devices/fuse.py:101`, `templib/pandapower-develop/pandapower-develop/pandapower/protection/protection_devices/ocrelay.py:222`) but has no caller in `templib/pandapower-develop/pandapower-develop/pandapower/` | Trip times are available; the trip, re-solve, trip-again cascade is not. A user could write it as a `Controller` |
| Protection covers only overcurrent | `templib/pandapower-develop/pandapower-develop/pandapower/protection/protection_devices/` holds only `fuse.py` and `ocrelay.py` | No distance, under-voltage or under-frequency limit states |
| N-1 only, aggregate results, failures skipped | Loop at `templib/pandapower-develop/pandapower-develop/pandapower/contingency/contingency.py:184-199`; non-convergence is logged (`:195`); min/max only (`:463-470`) | Correlated multi-outage sets are outside the API. Non-converged cases, often the important ones, drop out of the summary and would bias a tail estimate |
| Islands without a slack are switched off | `templib/pandapower-develop/pandapower-develop/pandapower/auxiliary.py:828-833` | No balancing or load shedding within an island; cascade consequence would be overstated or misattributed |
| No rare-event sampling | Searches above | No importance sampling, splitting or subset simulation |
| AC path handles one scenario per call | Sequential loop, `templib/pandapower-develop/pandapower-develop/pandapower/timeseries/run_time_series.py:387-391`; one Newton solve per call; DataFrame extraction each run | No structure-of-arrays batch across scenarios. The DC PTDF profile function is the exception, for fixed topology |
| PTDF is dense (single reference by default, optional distributed-slack vector, `templib/pandapower-develop/pandapower-develop/pandapower/pypower/make_ptdf.py:110-120`); no N-k outage update found | `templib/pandapower-develop/pandapower-develop/pandapower/pypower/make_ptdf.py:52-54`, `:74`; function lists of `make_lodf.py` and `sensitivity/lodf.py` | Simultaneous outages need our own low-rank update |
| Conductor model is an approximation with a fixed 80 °C linearization point | `templib/pandapower-develop/pandapower-develop/pandapower/pypower/newtonpf.py:534`; `templib/pandapower-develop/pandapower-develop/pandapower/pf/create_jacobian_tdpf.py:225` | Should be checked against a full IEEE 738 balance well above 80 °C, where fire-weather limit states lie |
| Temperature terms use dense Jacobian blocks | `templib/pandapower-develop/pandapower-develop/pandapower/pf/create_jacobian_tdpf.py:420` | Memory grows with lines times buses; large TDPF cases need care |
| No explicit support for target hardware | No AVX, SIMD or WebGL code; Python and numba runtime | Alder Lake AVX2 and EPYC Zen 5 AVX-512 use depends on numba/LLVM and BLAS, without project-level batch layout. It does not target the browser |
| Licensing | BSD 3-Clause, `templib/pandapower-develop/pandapower-develop/LICENSE:1` | **Not a limitation.** Reuse is allowed with notice; optional tools (PowerFactory) carry their own terms |

## What to borrow

BSD 3-Clause permits reuse and adaptation with the copyright notice and disclaimer retained. Files under `templib/pandapower-develop/pandapower-develop/pandapower/pypower/` also carry a PSERC BSD-style notice (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/newtonpf.py:1-3`), and `ADict` in `templib/pandapower-develop/pandapower-develop/pandapower/network.py:5-25` is MIT. Reimplementing from the published equations avoids the bookkeeping.

1. **Coupled line temperature**: the a0/a1/a2/tau coefficients and exact step update (`templib/pandapower-develop/pandapower-develop/pandapower/pf/create_jacobian_tdpf.py:101-269`). The expression is elementwise per line, so it suits SIMD batches. Carry T between steps in our own state.
2. **Table-to-array split**: human-friendly tables mapped to compact renumbered arrays with stored lookups (`templib/pandapower-develop/pandapower-develop/pandapower/pd2ppc.py:133-143`, `:309-367`). Our engine needs the same separation.
3. **Batched DC flow**: scenarios by buses times PTDF transpose (`templib/pandapower-develop/pandapower-develop/pandapower/sensitivity/ptdf.py:222-224`).
4. **Blocked PTDF and bridge handling**: block solves (`templib/pandapower-develop/pandapower-develop/pandapower/pypower/make_ptdf.py:92-95`) and explicit NaN for islanding outages (`templib/pandapower-develop/pandapower-develop/pandapower/sensitivity/lodf.py:70-81`).
5. **Relay and fuse curves** as limit-state functions, trip time minus exposure time (`templib/pandapower-develop/pandapower-develop/pandapower/protection/protection_devices/ocrelay.py:202-249`, `templib/pandapower-develop/pandapower-develop/pandapower/protection/protection_devices/fuse.py:83-133`).
6. **Recycle rules**: the classification of which input changes invalidate which matrix (`templib/pandapower-develop/pandapower-develop/pandapower/control/controller/const_control.py:103-125`).
7. **Bad-data tests** for filtering SCADA-like inputs (`templib/pandapower-develop/pandapower-develop/pandapower/estimation/state_estimation.py:340-476`).
8. **Converter field maps** as a checklist of unit conversions and losses.

Two defects to avoid copying: manual DTOC pickup sets the instantaneous threshold `I_gg` from the `I_g` column (`templib/pandapower-develop/pandapower-develop/pandapower/protection/protection_devices/ocrelay.py:168`), and the test `== "t" or "b"` is always true (`:154`).

## Use as an offline reference

In a separate environment, outside the product build:

- **AC and DC flow.** Solve the same MATPOWER case, export V, theta and branch flows, compare with our kernels. `templib/pandapower-develop/pandapower-develop/pandapower/networks/power_system_test_cases.py` ships case24_ieee_rts (`:235`), case118 (`:395`), Illinois 200 (`:432`), case300 (`:451`) and larger European cases. Use `f_hz=60`, check transformer status after import, and fix slack treatment and load voltage dependence on both sides.
- **PTDF/LODF.** Compare single-outage factors, including the NaN pattern for bridges.
- **Conductor temperature.** Compare single-line step responses; `templib/pandapower-develop/pandapower-develop/test/loadflow/test_tdpf.py:375`, `:433`, `:490` supply parameterized IEEE-standard examples.
- **Relay times.** Compare IDMT and fuse times at given currents.
- **Cascade replay.** Take a sampled outage set from our engine, apply it through `in_service`, re-solve, and compare post-outage flows. Record non-convergence as an outcome.

It cannot act as a reference for P(X|Y), transient stability, energy functions or restoration. `case24_ieee_rts` supplies network data only; no reliability parameters were found.

Relation to the project notes (`templib/Probabilistic grid risk SIMD kernels, data sources and ML.md`): "no dynamics" (`:250`) agrees with the source. "Limited OPF" (`:250`) understates the PandaModels bridge, and the notes do not mention the line-temperature or protection features. The notes' "minimal open stack" names pandapower for flow (`:236`), which the later no-dependency decision supersedes.

## Unverified

- Nothing was executed. Both converter defects, the transformer-status behaviour, the two relay defects and the unreachable lightsim2grid Newton hook are conclusions from reading code.
- Internals and accuracy of lightsim2grid, power-grid-model, PandaModels.jl and transformer-thermal-model: not in `templib`.
- No performance figure is given, because none was measured.
- Accuracy of the TDPF approximation above 80 °C. Of the tests, only the assertions of IEEE example 1 were read.
- That SciPy's `spsolve` uses SuperLU or UMFPACK depending on installation (general knowledge, not verified).
- CGMES, PowerFactory, UCTE and JAO losses come from docs, warnings and selected converter code, not a field-by-field audit. Round-trip fidelity was not tested.
- Whether the misspelled module name is fixed in a later release.
