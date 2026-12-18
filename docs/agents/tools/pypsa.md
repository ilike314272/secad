# PyPSA

PyPSA ("Python for Power Systems Analysis") is a Python library for optimising dispatch and investment in energy systems, with linear and AC power flow as companion functions. The version is dynamic (`templib/PyPSA-master/PyPSA-master/pyproject.toml:11`, setuptools_scm at `templib/PyPSA-master/PyPSA-master/pyproject.toml:113`), so the manifest has no number. The release notes put this snapshot after v1.4.0 of 9 October 2026, on an "Upcoming Release" that adds unreleased features (`templib/PyPSA-master/PyPSA-master/docs/release-notes.md:9`, `templib/PyPSA-master/PyPSA-master/docs/release-notes.md:117`). It needs Python >= 3.11 (`templib/PyPSA-master/PyPSA-master/pyproject.toml:30`). The code is MIT (`templib/PyPSA-master/PyPSA-master/LICENSE:1`). Example networks and docs notebooks are CC-BY-4.0 (`templib/PyPSA-master/PyPSA-master/REUSE.toml:29`).

## How it works

```
 CSV / netCDF / HDF5 / Excel / pypower ppc / pandapower net
                        |
                  pypsa.Network  n
     n.c.<type>.static (DataFrame)   n.c.<type>.dynamic (dict of DataFrames)
          |                                   |
   n.optimize()                         n.lpf() / n.pf()
   linopy Model -> LP/MILP/QP solver    scipy.sparse spsolve per sub-network
          |                                   |
   assign_solution, assign_duals        p0/p1/q0/q1, v_ang, v_mag_pu
          +------------> n.c.<type>.dynamic <-+
```

**Component tables.** A `Network` holds one container per component type (Bus, Generator, Load, Link, Store, StorageUnit, Line, Process, Transformer, ShuntImpedance, GlobalConstraint and so on, `templib/PyPSA-master/PyPSA-master/pypsa/data/components.csv:2`).

- `static` is a DataFrame with one row per asset (`templib/PyPSA-master/PyPSA-master/pypsa/components/components.py:99`).
- `dynamic` maps an attribute name to a DataFrame with snapshots as rows and assets as columns (`templib/PyPSA-master/PyPSA-master/pypsa/components/components.py:112`).
- `piecewise` holds breakpoint curves (`templib/PyPSA-master/PyPSA-master/pypsa/components/components.py:125`).
- Attributes, units and defaults come from CSV schemas, for example `templib/PyPSA-master/PyPSA-master/pypsa/data/component_attrs/generators.csv:14`. An attribute typed "static or series" can live in either table; `get_switchable_as_dense` merges both (`templib/PyPSA-master/PyPSA-master/pypsa/network/descriptors.py:112`).

**Topology.** `determine_network_topology` splits the passive network into connected `SubNetwork` objects (`templib/PyPSA-master/PyPSA-master/pypsa/networks.py:1238`). Lines and transformers are passive, and Links and Processes are controllable (`templib/PyPSA-master/PyPSA-master/pypsa/data/components.csv:6`, `templib/PyPSA-master/PyPSA-master/pypsa/data/components.csv:9`).

**Optimisation path.** `n.optimize()` (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:569`) does the following:

1. Runs consistency checks, then `create_model` builds a `linopy.Model` (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:864`).
2. Defines capacity, dispatch, commitment and maintenance variables (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:870`).
3. Adds nodal balance, Kirchhoff voltage law, voltage angle and storage constraints (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:939`, `templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:949`).
4. Builds the objective (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:1004`).
5. Calls `m.solve` (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:725`) and writes primal values and duals back if the status is "ok" (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:731`).

The default solver is HiGHS (`templib/PyPSA-master/PyPSA-master/pypsa/_options.py:513`), a hard dependency (`templib/PyPSA-master/PyPSA-master/pyproject.toml:49`). Gurobi is an optional extra (`templib/PyPSA-master/PyPSA-master/pyproject.toml:63`). Other solvers are reached through linopy. `extra_functionality(n, snapshots)` lets a caller add constraints before the solve (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:721`).

**Linear power flow.** `n.lpf()` builds `H = diag(b) K^T` and `B = K H` (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:750`) and solves all snapshots as one sparse multi-right-hand-side system (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:1877`).

**Newton-Raphson AC power flow.** `n.pf()` builds the admittance matrix (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:1188`), then loops over snapshots in Python (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:1623`). Each iteration rebuilds the sparse Jacobian (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:1506`) and calls `spsolve` (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:299`). The limit is 100 iterations (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:279`) and the default tolerance from `n.pf` is 1e-6 (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:923`). It starts flat unless `use_seed=True` (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:1554`), and slack can be distributed (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:925`). It returns `n_iter`, `error` and `converged` per snapshot and sub-network (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:244`).

**PTDF and BODF.** PTDF is dense, from a sparse solve against the identity (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:756`). BODF (PyPSA's name for LODF, also covering transformers) is `PTDF K / (1 - diag(PTDF K))` with diagonal -1 (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:780`). `lpf_contingency` applies one BODF column per outage to the base flow (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:1045`) and handles one snapshot only (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:991`).

**SCLOPF.** `optimize_security_constrained` creates the normal model, then adds `flow_k + BODF[k,l] * flow_l` within the branch limits for each monitored branch, chosen outage and snapshot (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:564`, `templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:170`, `templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:187`). It is preventive: no post-contingency dispatch variables are added there. Only branch outages are covered (`templib/PyPSA-master/PyPSA-master/docs/user-guide/optimization/contingencies.md:11`).

**Rolling horizon.** `optimize_with_rolling_horizon` solves overlapping windows in order (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:732`, `templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:780`). It carries over storage levels, dispatch and commitment status (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:682`) and tracks volume and cycle limits (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:768`). A failed window only logs a warning unless such limits are tracked (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:781`).

**Other modes.** Multi-investment pathways, unit commitment, maintenance scheduling, near-optimal alternatives (MGA), clustering, and `optimize_and_run_non_linear_powerflow`, which runs `n.pf` on the optimised dispatch (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:800`).

## Mathematical model

Optimisation, per snapshot t:

```
min   capital cost + sum_t w_t * operating cost
s.t.  nodal balance at every bus and t                     (KCL)
      sum_l C_lk (x_l s_l + phase_shift_l) = 0             (KVL on a cycle basis)
      |s_l| <= s_max_pu_lt * s_nom_l
      p_min_pu_t p_nom <= p <= p_max_pu_t p_nom
      soc_t = (1 - standing_loss)^h soc_{t-1} + charge - discharge + inflow - spill
      optional: commitment, ramps, maintenance, loss approximation, global limits
```

KVL is at `templib/PyPSA-master/PyPSA-master/pypsa/optimization/constraints.py:1794`, storage decay at `templib/PyPSA-master/PyPSA-master/pypsa/optimization/constraints.py:2423`, and loss linearisation is opt-in (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:958`). The network inside the optimisation is always linear; the FAQ says AC flow is post-processing only (`templib/PyPSA-master/PyPSA-master/docs/user-guide/faq.md:77`).

| Quantity | Role |
|---|---|
| Storage level, commitment status, previous dispatch (ramps) | Inter-temporal states, as decision variables |
| Dispatch, branch flow, capacity | Decision variables |
| `v_ang`, `v_mag_pu` | Algebraic results of `lpf`/`pf`, with no dynamics |
| Load, `p_max_pu`, `s_max_pu`, `inflow`, costs, efficiencies | Exogenous inputs per snapshot |
| `active`, `build_year`, `lifetime` | Exogenous availability |

Power flow is algebraic and steady state. A search of `pypsa/` (`*.py`, `*.csv`) for "kinetic", "rotor", "transient", "eigenval", "fault", "relay" and "trip" found no machine, protection or energy-function model (the only non-"default" hits were CSV "round-trips" and a notice being "tripped"). A search of `pypsa/` and `docs/` for "hamilton", "inertia" and "swing" also found nothing.

## Inputs and outputs

**Formats.** Read and write: CSV folder, Excel, HDF5, netCDF (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:1653`, `templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:1739`, `templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:1817`, `templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:1882`). Import only: PYPOWER ppc and pandapower (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2379`, `templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2632`); the docs state that export to either is unsupported (`templib/PyPSA-master/PyPSA-master/docs/user-guide/import-export.md:113`, sections "PYPOWER" and "Pandapower"). netCDF is the best exchange format for other languages, and can be written as float32 (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:1262`).

**Results.** `n.objective`; `dynamic` tables such as `p`, `p0`, `p1`, `state_of_charge`, `status`; `*_nom_opt`; and duals such as `buses_t.marginal_price`.

**Units and traps**

- The internal base power is 1 MVA (`templib/PyPSA-master/PyPSA-master/docs/user-guide/design.md:354`). Other tools usually use a 100 MVA system base (general knowledge, not verified).
- Line `r`, `x` are in ohm and `b` in siemens, but transformer values are per unit on the transformer's own `s_nom` (`templib/PyPSA-master/PyPSA-master/docs/user-guide/design.md:349`). Conversions are at `templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:840` and `templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:856`.
- Voltage angles are in radians, but transformer `phase_shift` is in degrees (`templib/PyPSA-master/PyPSA-master/docs/user-guide/design.md:348`).
- `p0` and `p1` are positive when the branch withdraws from that bus, so losses are `p0 + p1` (`templib/PyPSA-master/PyPSA-master/docs/user-guide/design.md:372`).
- Component names are the keys. PYPOWER import keeps integer bus numbers but renames generators `G0...`, loads and lines `L0...`, transformers `T0...` (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2417`, `templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2506`, `templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2600`). It keeps `original_index` on branches (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2539`), which is the safe join key.
- PYPOWER import warns that component status and gencosts are unsupported (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2409`). It copies a `status` column but never sets `active`, so remove out-of-service branches and units first.
- PYPOWER branches with `rateA = 0` (unlimited) import as `s_nom = 0` unless `overwrite_zero_s_nom` is given (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2544`). For transformers this also corrupts the impedance, since `x` is multiplied by `s_nom` and `b` divided by it (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2573`).
- PYPOWER `angmax` is imported as `v_ang_max` (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2532`), and any finite value becomes a hard cap in the optimisation (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/constraints.py:1945`). Check cases that use 0 to mean "no limit".
- pandapower import is described as beta: no three-winding transformers, `in_service` status or transformer tap positions (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2640`). Closed bus-bus switches are merged, other switches are not handled (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2837`). Generators arrive without `p_nom` (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2700`), so an optimisation needs it added.
- Reactive limits are not enforced in `n.pf`: `q_min`/`q_max` appear in `pypsa/` only as PYPOWER import columns (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2486`). `v_mag_pu_min` and `v_mag_pu_max` are unused placeholders (`templib/PyPSA-master/PyPSA-master/pypsa/data/component_attrs/buses.csv:12`).

## Randomness, Markov states and time-varying parameters

**What "scenario" means here.** This is the nearest feature to our uncertainty, and it is an input list, not a sampler.

- `set_scenarios({"low": 0.3, ...})` takes names and probabilities, which must sum to 1 (`templib/PyPSA-master/PyPSA-master/pypsa/network/index.py:774`). It copies every static and dynamic table once per scenario (`templib/PyPSA-master/PyPSA-master/pypsa/network/index.py:796`). The user then edits the values. Scenarios cannot be changed afterwards (`templib/PyPSA-master/PyPSA-master/pypsa/network/index.py:736`).
- One scenario is a whole trajectory of inputs over all snapshots, revealed at once. The docs describe stage two as having perfect information (`templib/PyPSA-master/PyPSA-master/docs/user-guide/optimization/stochastic.md:62`). There is no branching within the horizon.
- Stage one is capacity: those variables have no scenario dimension (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/variables.py:364`). Stage two is all dispatch, including commitment. The docs say this split is fixed (`templib/PyPSA-master/PyPSA-master/docs/user-guide/optimization/stochastic.md:67`). If nothing is extendable, the scenarios share no capacity decision; risk terms, or constraints added by the user, can still couple them.
- It is solved as one deterministic equivalent with scenario-indexed variables (`templib/PyPSA-master/PyPSA-master/docs/user-guide/optimization/stochastic.md:208`), with a probability-weighted objective (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:478`). A search of `pypsa/` and `docs/user-guide/` for "benders", "decompos" and "progressive hedg" found no scenario decomposition.
- Topology, `active`, `committable`, effective impedances, `build_year` and `lifetime` must match across scenarios (`templib/PyPSA-master/PyPSA-master/pypsa/constants.py:27`, enforced at `templib/PyPSA-master/PyPSA-master/pypsa/consistency.py:1371`). A line outage therefore cannot be a scenario difference through `active`. A generator outage can, through `p_max_pu = 0`, as the docs suggest (`templib/PyPSA-master/PyPSA-master/docs/user-guide/optimization/contingencies.md:15`).
- `lpf`, `pf` and `lpf_contingency` refuse stochastic networks (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:897`, `templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:918`, `templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:978`).
- In a stochastic SCLOPF, outages apply to every scenario with the first scenario's BODF (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:586`). Outages have no probabilities.

**CVaR.** `set_risk_preference(alpha, omega)` (`templib/PyPSA-master/PyPSA-master/pypsa/network/index.py:845`) uses the standard linear form:

```
a_s >= OPEX_s - theta,  a_s >= 0
theta + 1/(1-alpha) * sum_s p_s a_s <= CVaR
min  E[CAPEX] + (1-omega) E[OPEX] + omega CVaR
```

See `templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:514`, `templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:528` and `templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:537`. The risk is in operating **cost**, not load loss or component failure, and quadratic operating costs are rejected (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:497`). Its tail is only as good as the scenario list supplied.

**RNG.** In `pypsa/`, a search for "np.random", "default_rng", "RandomState", "random_state" and "seed" found RNG use only in MGA search directions (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/mga.py:62`, `templib/PyPSA-master/PyPSA-master/pypsa/optimization/mga.py:142`), plot layout (`templib/PyPSA-master/PyPSA-master/pypsa/plot/maps/common.py:214`) and docstring examples.

**Outage and stochastic models.** None. The FAQ says Monte Carlo unplanned outages are not offered directly but can be built in an outer loop (`templib/PyPSA-master/PyPSA-master/docs/user-guide/faq.md:29`). Searches of `pypsa/` (`*.py`, `*.csv`) for "forced", "mttr", "mttf", "failure", "fragil", "reliab", "LOLE" and "EUE" found no outage-rate or adequacy model. Searches of `pypsa/` and `docs/` for "markov", "copula", "ornstein", "wiener", "degrad", "monte carlo", "importance sampl" and "rare event" found only that FAQ entry and a part-load efficiency remark.

**Time-varying parameters.** Well supported as supplied profiles: `p_max_pu`, `s_max_pu` (documented for weather-dependent line rating, `templib/PyPSA-master/PyPSA-master/pypsa/data/component_attrs/lines.csv:17`), seasonal ratings (`templib/PyPSA-master/PyPSA-master/pypsa/components/_types/lines.py:100`), efficiencies, inflow, costs. `build_year` and `lifetime` give deterministic retirement. Planned maintenance is a decision (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/variables.py:240`), not a random event.

## Parallelism and performance design

- Pure Python over pandas, xarray and scipy. No C, C++, Cython or Rust sources exist in the tree, and a search of `pypsa/*.py` for "avx", "simd", "cuda", "opencl" and "webgl" found nothing.
- `lpf` is vectorised over snapshots. `pf` is a serial Python loop, with a new sparse factorisation at every Newton step.
- PTDF and BODF are dense float64 arrays, so memory grows with branches x buses and branches squared.
- Library-level parallelism appears only in MGA, through a spawned process pool that passes the network via a temporary netCDF file because it cannot be pickled (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/mga.py:735`). One docs notebook uses a thread pool for a SALib sensitivity study (`templib/PyPSA-master/PyPSA-master/docs/examples/gsa.ipynb`). Solver threading is up to the solver.
- Rolling horizon prefers linopy's direct API to avoid writing a problem file per window (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:746`).
- The only timing found that matters to us: `lpf_contingency` on SciGrid-DE with all 948 branch outages went from 1.7 s to 0.52 s (`templib/PyPSA-master/PyPSA-master/docs/release-notes.md:49`, "Enhancements"; hardware not stated).

## Interoperability

| Tool | Link found in source |
|---|---|
| pandapower | PyPSA imports a pandapower net (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2632`). One way, partial |
| MATPOWER | No direct reader (`templib/PyPSA-master/PyPSA-master/docs/user-guide/faq.md:164`). Route: `.m`/`.mat` case to ppc dict, then `import_from_pypower_ppc` |
| PYPOWER | Imports ppc version 2 (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2402`). One way |
| ANDES | None direct. Both can meet through pandapower or MATPOWER data |
| PRAS, PowerSimulationsDynamics.jl, Dynawo, OpenDSS, SUNDIALS | None found |

A case-insensitive search for "pypsa" in the other eight templib trees (`*.py`, `*.jl`, `*.m`, `*.md`, `*.rst`, `*.toml`, `*.txt`, `*.cpp`) returned no files, so no tool there exports to PyPSA.

pandapower has its own MATPOWER, PYPOWER, CIM and OpenDSS converter folders (`templib/pandapower-develop/pandapower-develop/pandapower/converter/`), which makes it the natural hub: source format, then pandapower, then `to_ppc` or a net, then PyPSA. The loss of switches, status and limits described above applies on the last step. PyPSA's own pandapower comparison test is skipped under pandas 3 (`templib/PyPSA-master/PyPSA-master/test/test_pf_against_pandapower.py:22`), while PyPSA requires pandas >= 3 (`templib/PyPSA-master/PyPSA-master/pyproject.toml:35`). The main comparison therefore does not run in a supported environment.

A sensible chain, if used offline: pandapower or MATPOWER supplies the network, PyPSA supplies hourly dispatch and commitment over weather years, and ANDES or Dynawo checks dynamics for selected hours. Only the first step has a converter here.

## Limitations for this project

| Limitation | Evidence | Consequence for P(X\|Y) |
|---|---|---|
| No failure model, so no joint dependence of failures given Y | FAQ `templib/PyPSA-master/PyPSA-master/docs/user-guide/faq.md:29`; searches above | All of P(X\|Y) for component states must come from our engine |
| Scenarios are user-supplied and few, with given probabilities | `templib/PyPSA-master/PyPSA-master/pypsa/network/index.py:774` | Evaluates a distribution we already have; does not generate one |
| Perfect foresight within a scenario | `templib/PyPSA-master/PyPSA-master/docs/user-guide/optimization/stochastic.md:62` | Dispatch anticipates outages and weather, which biases unserved energy low. Rolling horizon reduces this |
| No exogenous SDEs | RNG search above | Weather, fuel and price paths must be simulated elsewhere and loaded as profiles |
| No Markov or degradation states | Search above; only storage, commitment and ramp memory | Ageing can enter only as a precomputed `p_max_pu` or efficiency series, with no feedback from loading |
| Topology and `active` fixed across scenarios | `templib/PyPSA-master/PyPSA-master/pypsa/constants.py:57` | Scenario-specific branch outages need separate networks |
| Single-outage BODF; singular for bridges | `templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:799`; `templib/PyPSA-master/PyPSA-master/docs/user-guide/optimization/contingencies.md:100` | Multi-element outages and islanding need our own update and re-solve |
| No trips or cascades | Limits are hard constraints in the LP; search above | The optimiser redispatches to avoid g <= 0, so it never shows a limit being crossed. `lpf` and `pf` can show overloads but do not act on them |
| No Hamiltonian, inertia or frequency | Search above; algebraic `pf` | Cannot supply or check grid energy-state probabilities. Storage energy (MWh) is tracked, kinetic energy is not |
| AC flow ignores Q and V limits | `templib/PyPSA-master/PyPSA-master/pypsa/data/component_attrs/buses.csv:12`; search above | Voltage limit states must be evaluated outside, and PV buses may hold voltage with unrealistic Q |
| No rare-event sampling | Search above | Small probabilities need our own importance sampling |
| Batching is one large LP, or one network per sample | `templib/PyPSA-master/PyPSA-master/docs/user-guide/optimization/stochastic.md:208`; `templib/PyPSA-master/PyPSA-master/pypsa/optimization/mga.py:735` | Poor fit for very many scenarios. `lpf` batches injections over snapshots for one topology only |
| No control of Alder Lake AVX2 or Zen 5 AVX-512 kernels | Pure Python; search above | Vector width depends on the numpy, scipy and solver builds |
| No browser or WebGL compute path | Search above | Could only serve precomputed results to a viewer |
| Licence | MIT, `templib/PyPSA-master/PyPSA-master/LICENSE:1` | Not a limitation |

Strengths worth stating: it is a mature, well-tested production-cost and expansion model with duals, storage, unit commitment, sector coupling and open solvers, and it does stochastic planning with CVaR out of the box. The mismatch is one of purpose.

## What to borrow

PyPSA is MIT, so code can be reused if the copyright and permission notice is kept. `calculate_B_H` and `calculate_Y` say they lean heavily on PYPOWER, which is credited as BSD-style (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:1162`, `templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:1209`); carry that credit too. Example data is CC-BY-4.0 and needs attribution.

- **PTDF/BODF in a few lines**, `_susceptance_matrices`, `_ptdf`, `_bodf` (`templib/PyPSA-master/PyPSA-master/pypsa/network/power_flow.py:737`), as a reference for our batched kernel. Add an explicit bridge test and a multi-outage formula.
- **Cycle-based KVL** with a sparse refined cycle basis (`templib/PyPSA-master/PyPSA-master/pypsa/network/graph.py:406`), if we ever need an LP for minimum load shedding.
- **Static/dynamic split with a schema** holding type, unit, default and status for each attribute (`templib/PyPSA-master/PyPSA-master/pypsa/data/component_attrs/`). A good pattern for the app/server data contract, stored as structure-of-arrays.
- **Linear CVaR form** as a reporting metric on unserved energy, computed from our weighted samples.
- **Rolling-horizon state carry-over** (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/abstract.py:760`) for dispatch without perfect foresight.
- **Load shedding as priced generators** (`templib/PyPSA-master/PyPSA-master/pypsa/optimization/optimize.py:1475`) to keep every outage case feasible and measure unserved energy.
- **Test cases**: SciGrid-DE, 585 buses, 852 lines, 96 transformers, 24 snapshots (`templib/PyPSA-master/PyPSA-master/pypsa/examples.py:164`); the small meshed AC-DC network with stored `lpf` results (`templib/PyPSA-master/PyPSA-master/test/data/ac-dc-meshed/results-lpf/`); IEEE case30 through PYPOWER (`templib/PyPSA-master/PyPSA-master/test/test_pf_against_pypower.py:18`).

## Use as an offline reference

| Our quantity | PyPSA check | Notes |
|---|---|---|
| DC flows for batched injections | `n.lpf()` with samples loaded as snapshots | Same topology for all; compare `lines_t.p0` in MW |
| PTDF and LODF matrices | `sub_network.calculate_PTDF()`, `calculate_BODF()` | Align by `sub_network.buses_o` (slack first) and `branches_i()`; skip bridges |
| Post-outage flow, single outage | `n.lpf_contingency(snapshot, branch_outages)` | One snapshot per call |
| Post-outage flow, multiple outages or islands | Remove the branches, then rerun `n.lpf()` | Independent check on our multi-outage update; check slack per island |
| AC flow for flagged samples | `n.pf()` with `converged` checked | No Q limits, so compare with them off |
| Minimum unserved energy for a given state X | `add_load_shedding()` then `n.optimize()` | Set failed units through `p_max_pu`; remove failed lines |
| Value of foresight | Full horizon against rolling horizon | Bounds the bias in storage-dependent results |
| CVaR estimator | Small stochastic network with `omega = 1` | Compare on a few discrete scenarios |

Suggested order: DC flow on the AC-DC network, then PTDF/LODF on SciGrid-DE, then minimum shedding on sampled failure states. Use a relative tolerance and compare angles in radians. These checks validate the conditional physics, g(X, Y), and not any probability.

## Unverified

- Nothing was installed or run. Behaviour is read from source and docs.
- The exact version string cannot be resolved without git tags.
- linopy and the solvers are outside templib, so their solver list, threading and instruction sets were not checked. `uv.lock` pins linopy 0.10.1 and highspy 1.15.1 (`templib/PyPSA-master/PyPSA-master/uv.lock:2480`, `templib/PyPSA-master/PyPSA-master/uv.lock:1650`).
- How `optimize_security_constrained` behaves numerically for bridge outages. The docs warn that BODF is singular there, and no filter was seen in `_add_security_constraints`.
- The effect of a zero `angmax` after PYPOWER import was inferred from the constraint code, not tested.
- Scale limits for our expected network sizes and scenario counts. No benchmark for that was found.
- pandapower's and ANDES's converters were located, not reviewed here; see their own documents.
