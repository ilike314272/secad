# MATPOWER

MATPOWER is a set of MATLAB/Octave M-files for steady-state power flow (PF), continuation power flow (CPF) and optimal power flow (OPF). The copy in templib is a development snapshot, **8.1.1-dev, dated 12-Dec-2026** (`templib/matpower-master/matpower-master/lib/mpver.m:37-39`), bundling MIPS 1.5.3-dev (`templib/matpower-master/matpower-master/mips/lib/mipsver.m:27`), MP-Opt-Model 5.1-dev (`templib/matpower-master/matpower-master/mp-opt-model/lib/mpomver.m:27`), MOST 1.3.2-dev (`templib/matpower-master/matpower-master/most/lib/mostver.m:27`) and MP-Test. The code is **3-clause BSD**. The case files are explicitly **not** covered by that license (`templib/matpower-master/matpower-master/LICENSE:1-5`). "MATPOWER Extras" is not in this copy: there is no `extras/` directory, and the README says a development download omits it (`templib/matpower-master/matpower-master/README.md:53`).

## How it works

### Entry points

| Function | Purpose | Source |
| --- | --- | --- |
| `runpf` / `rundcpf` | AC / DC power flow | `templib/matpower-master/matpower-master/lib/runpf.m` |
| `runcpf` | AC continuation from a base to a target case | `templib/matpower-master/matpower-master/lib/runcpf.m:1-12` |
| `runopf` / `rundcopf` | AC / DC OPF, thin wrapper over `opf` | `templib/matpower-master/matpower-master/lib/runopf.m:77` |
| `runuopf` / `uopf` | OPF plus heuristic unit decommitment | `templib/matpower-master/matpower-master/lib/uopf.m:47-48` |
| `makePTDF`, `makeLODF` | DC sensitivity matrices | `templib/matpower-master/matpower-master/lib/makePTDF.m`, `templib/matpower-master/matpower-master/lib/makeLODF.m` |
| `run_pf`, `run_cpf`, `run_opf` -> `run_mp` | Flexible framework (MP-Core) | `templib/matpower-master/matpower-master/lib/run_mp.m:9-14` |
| `loadmd`, then `most` | Multiperiod stochastic scheduling | `templib/matpower-master/matpower-master/most/lib/loadmd.m:1`, `templib/matpower-master/matpower-master/most/lib/most.m:1` |

```
case file -> loadcase -> mpc struct -> ext2int (drop offline rows, renumber 1..nb)
   |-- MP-Core: task -> data model -> network model -> math model -> solver
   |-- legacy : bustypes, makeYbus/makeBdc -> newtonpf | fdpf | dcpf -> pfsoln
   '-> int2ext -> results struct (input fields + flows, voltages, success, et)
```

### Legacy framework vs MP-Core

These are two axes, and they are easy to confuse:

- **Legacy framework** means the `run*pf` function names, the `mpc` struct and `mpoption`. It is not the same as old code. `runpf` uses MP-Core internally for DC and for most AC algorithms unless `exp.use_legacy_core` is set (`templib/matpower-master/matpower-master/lib/runpf.m:102-116`). The default for that option is 0 (`templib/matpower-master/matpower-master/lib/mpoption.m:487-489`).
- **Legacy core** is the procedural code. `runpf` still uses it for the hybrid-voltage Newton variants and the radial methods, because they are missing from the MP-Core list (`templib/matpower-master/matpower-master/lib/runpf.m:107-113`).
- **Flexible framework** is `run_mp`. It takes a task class and optional extensions (`mpx`), and the solution lives in tables such as `task.dm.elements.bus.tab` (`templib/matpower-master/matpower-master/lib/run_mp.m:36-42`).

MP-Core is layered as data model, network model and mathematical model, coordinated by `mp.task` (`templib/matpower-master/matpower-master/lib/+mp/task.m:7-10`). `task.run` nests three loops, so a task can modify data, network or math model and solve again (`templib/matpower-master/matpower-master/lib/+mp/task.m:204-262`). Q-limit enforcement is implemented this way (`templib/matpower-master/matpower-master/lib/+mp/task_pf.m:97-142`). Every AC network element uses one form, with port current `I = Y v + L z + i` plus a power part `M v + N z + s` and optional nonlinear terms (`templib/matpower-master/matpower-master/lib/+mp/form_ac.m:16-36`).

### Power flow algorithms

- **Newton** (default, `pf.alg = 'NR'`). The mismatch is `V .* conj(Ybus*V) - Sbus(Vm)`. It is real at PV and PQ buses and imaginary at PQ buses. Each iteration rebuilds a sparse Jacobian and solves one linear system (`templib/matpower-master/matpower-master/lib/newtonpf.m:64-67`, `:93-129`). The tolerance is 1e-8 p.u. in infinity norm, with at most 10 iterations (`templib/matpower-master/matpower-master/lib/mpoption.m:81-84`). Polar, Cartesian and hybrid voltages are each available with power or current mismatch (`templib/matpower-master/matpower-master/lib/mpoption.m:59-66`).
- **Fast-decoupled** (`FDXB`, `FDBX`). `B'` and `B''` are factored once, then P-angle and Q-magnitude half-steps alternate (`templib/matpower-master/matpower-master/lib/fdpf.m:72-87`, `:90-130`). `makeB` ignores shunts, line charging and taps in `B'`, and the XB variant also ignores resistance (`templib/matpower-master/matpower-master/lib/makeB.m:68-75`). The limit is 30 iterations (`templib/matpower-master/matpower-master/lib/mpoption.m:95-96`).
- **DC**. One sparse solve for the non-reference angles. It reports failure if the solve raises any warning or if any angle exceeds 1e5 in magnitude (`templib/matpower-master/matpower-master/lib/dcpf.m:24`, `:34-43`).
- Also present: Gauss-Seidel, implicit Z-bus Gauss and three radial-only sweep methods (`templib/matpower-master/matpower-master/lib/mpoption.m:69-73`).
- **Generator Q limits** are off by default (`templib/matpower-master/matpower-master/lib/mpoption.m:107-111`). When on, violating buses become PQ and the flow is solved again (`templib/matpower-master/matpower-master/lib/runpf.m:365-437`).

### Continuation power flow

`runcpf` traces solutions as loading moves from a base case to a target, using a tangent predictor and a corrector (`templib/matpower-master/matpower-master/lib/runcpf.m:9-12`). It stops at the nose, at a target lambda, or after the full curve (`templib/matpower-master/matpower-master/lib/mpoption.m:118-121`). Reaching a Q or P limit changes the problem and continues. Reaching a **voltage or branch-flow limit terminates** the trace (`templib/matpower-master/matpower-master/lib/runcpf.m:95-101`). It locates a first limit hit; it does not trip the line and continue.

### OPF and MIPS

MIPS is the default AC OPF solver (`templib/matpower-master/matpower-master/lib/mpoption.m:171-174`). It is a primal-dual interior-point method for `min f(x)` subject to `g(x)=0`, `h(x)<=0`, linear constraints and bounds (`templib/matpower-master/matpower-master/mips/lib/mips.m:25-40`). Each iteration solves the reduced KKT system `[M dg; dg' 0]`, with `M = Lxx + dh*diag(mu/z)*dh'` (`templib/matpower-master/matpower-master/mips/lib/mips.m:521-523`). Success means first-order optimality only (`templib/matpower-master/matpower-master/mips/lib/mips.m:148`), so for a nonconvex AC OPF it is not a certificate of global optimality. External solvers such as Ipopt, Knitro, Gurobi and HiGHS are optional.

### PTDF: exact formulas

`makeBdc` (`templib/matpower-master/matpower-master/lib/makeBdc.m:63-86`) defines, for branch l from bus f to bus t:

```
b_l     = status_l / (x_l * tap_l)        (tap 0 is read as 1; r is ignored)
Bf      = diag(b) * Cft                   Cft(l,f)=+1, Cft(l,t)=-1
Bbus    = Cft' * Bf
Pfinj   = b .* (-shift_radians)           Pbusinj = Cft' * Pfinj
```

`makePTDF` (`templib/matpower-master/matpower-master/lib/makePTDF.m:111-186`) then computes:

```
dTheta(2:nb, :) = Bbus(noslack, 2:nb) \ dP(noslack, :)      dP = I(nb) for the full matrix
H               = Bf * dTheta                               nbr x nb
distributed slack w (sum = 1):  H <- H - (H*w) * ones(1,nb)
```

Points that matter when reusing it:

- The slack bus (row removed) and the angle reference (column removed, always bus 1) are separate choices (`templib/matpower-master/matpower-master/lib/makePTDF.m:117-118`). With no slack given, the first reference bus is used (`:91-93`).
- `Bbus` and `Bf` are sparse, but `dTheta` is allocated dense, so `H` is dense (`:158-162`).
- Selected buses or selected transfers can be computed without forming the full matrix (`:136-155`). This is the route for large cases.
- Recovering actual flow needs the affine terms: `f = H*(Pbus - Pbusinj - Gs/baseMVA) + Pfinj`. The same corrections appear in the DC flow at `templib/matpower-master/matpower-master/lib/runpf.m:208` and `:215`. `F = PTDF*P` alone is wrong if phase shifters are present.
- Buses must already be numbered 1..nb, or it raises an error (`templib/matpower-master/matpower-master/lib/makePTDF.m:121-123`).

### LODF: exact formula and islanding failure

`templib/matpower-master/matpower-master/lib/makeLODF.m:54-61`, with `Cft` here sized nb x nl:

```
Hb        = PTDF * Cft                    nl x nl, branch-to-branch transfer factors
LODF(l,k) = Hb(l,k) / (1 - Hb(k,k))       l != k
LODF(k,k) = -1
post-outage flow:  f_l' = f_l + LODF(l,k) * f_k
```

If branch k is a **bridge**, its removal islands the network, `Hb(k,k) = 1`, and the denominator is zero. The default call has no guard. Column k is then Inf or NaN in exact arithmetic, or very large numbers when rounding leaves a small nonzero denominator. The bundled test suppresses the divide-by-zero warning and skips those branches (`templib/matpower-master/matpower-master/lib/t/t_makeLODF.m:49-52`, `:58`).

The optional `mask_bridge` argument replaces bridge columns with NaN (`templib/matpower-master/matpower-master/lib/makeLODF.m:63-71`). It identifies a problem but does not compute the post-islanding state. From reading the code (not executed), the masking also looks unsafe in these situations:

1. **Parallel circuits.** `find_bridges` stores branch indices in a bus-by-bus sparse matrix (`templib/matpower-master/matpower-master/lib/find_bridges.m:35-39`). MATLAB `sparse` sums duplicate entries, so parallel branches 5 and 6 become "branch 11". The search also skips the parent bus rather than the parent edge (`:70-72`), so a double circuit can be reported as a bridge, under the wrong index.
2. **Radial networks.** That matrix is sized nl x nl although it is indexed by bus (`:35-38`). A connected radial network has nb = nl + 1.
3. **Multiple islands.** `makeLODF` uses `setdiff(1:nb, ...)` to select rows of a matrix that has nl rows (`templib/matpower-master/matpower-master/lib/makeLODF.m:69`).

The only test found uses one case, `t_auction_case` (`templib/matpower-master/matpower-master/lib/t/t_makeLODF.m:19`, `:68-77`). Our implementation should use an edge-indexed bridge search.

### Islands in power flow

The PF path does not detect or rebalance islands; a search of `runpf.m` and `bustypes.m` for `island` finds nothing. `bustypes` picks a replacement reference only if there is none in the entire case (`templib/matpower-master/matpower-master/lib/bustypes.m:40-46`). After a split, an island without its own reference has a singular system. The caller must use `find_islands` and `extract_islands`, then assign references and balance power. `find_islands` has a TODO for DC lines (`templib/matpower-master/matpower-master/lib/find_islands.m:15`).

## Mathematical model

Everything is quasi-static and algebraic.

| Role | Quantities |
| --- | --- |
| Unknowns (PF) | Va at PV and PQ buses, Vm at PQ buses; slack P and generator Q follow |
| Decision variables (OPF) | Va, Vm, Pg, Qg, plus user variables |
| Inputs | Loads, generator setpoints, network parameters, topology (status flags), limits, costs |
| MOST variables | Dispatch per (period t, scenario j, contingency k), reserves, storage, commitment |

There is no time derivative, rotor angle, frequency, inertia, thermal state or protection state. Dynamic test systems such as `case39` and `case145` carry only their power-flow data. MOST links periods through ramping, storage and commitment constraints. It solves linear constraints with a DC network or a simple power balance (`templib/matpower-master/matpower-master/most/lib/most.m:8-11`), not AC.

## Inputs and outputs

### mpc case struct, version 2

Fields: `version`, `baseMVA`, `bus`, `gen`, `branch`, optional `gencost`, plus optional `dcline`, `bus_name`, `gentype`, `genfuel` and user fields (`templib/matpower-master/matpower-master/lib/caseformat.m:4-9`, `:35-42`). Column numbers below are 1-based. Definitions: `templib/matpower-master/matpower-master/lib/caseformat.m:44-142`, `templib/matpower-master/matpower-master/lib/idx_bus.m:60-85`, `templib/matpower-master/matpower-master/lib/idx_gen.m:64-91`, `templib/matpower-master/matpower-master/lib/idx_brch.m:66-91`.

| Matrix | Columns |
| --- | --- |
| `bus` | 1 BUS_I, 2 TYPE, 3 Pd MW, 4 Qd MVAr, 5 Gs MW at 1 p.u., 6 Bs MVAr **injected** at 1 p.u., 7 area, 8 Vm p.u., 9 Va **degrees**, 10 baseKV, 11 zone, 12 Vmax, 13 Vmin; OPF adds 14-17 multipliers |
| `gen` | 1 bus, 2 Pg MW, 3 Qg MVAr, **4 Qmax, 5 Qmin**, 6 Vg p.u., 7 mBase, 8 status (>0 is on), **9 Pmax, 10 Pmin**, 11-16 PQ capability curve, 17 ramp AGC MW/min, 18 ramp 10-min MW, 19 ramp 30-min MW, 20 ramp Q MVAr/min, 21 APF; OPF adds 22-25 |
| `branch` | 1 from, 2 to, 3 r, 4 x, 5 b (total charging), all p.u.; 6-8 rateA/B/C MVA, 9 tap, 10 shift degrees, 11 status, 12-13 angle-difference limits degrees; results 14 PF, 15 QF, 16 PT, 17 QT (MW, MVAr **injected** at each end); OPF adds 18-21 |
| `gencost` | 1 model (1 piecewise, 2 polynomial), 2 startup $, 3 shutdown $, 4 N, 5+ parameters, highest order first, in $/hr with P in MW |

Bus types: 1 PQ, 2 PV, 3 reference, 4 isolated.

### Traps for data exchange

- **Rating 0 means unlimited** (`templib/matpower-master/matpower-master/lib/caseformat.m:102-104`). Read literally, every line is overloaded. In `case118`, all 186 rateA values are 0.
- **Tap 0 means a line**, equivalent to tap 1. The tap is on the from side, the impedance on the to side, and a positive shift is a delay (`templib/matpower-master/matpower-master/lib/caseformat.m:105-110`).
- **External vs internal numbering.** `ext2int` removes isolated buses and offline rows, then renumbers buses consecutively (`templib/matpower-master/matpower-master/lib/ext2int.m:153-191`). Row k of an internal PTDF is therefore not row k of the file when anything is offline. Map with `order.branch.status.on` and `order.bus.i2e`.
- `mpc2 = ext2int(mpc)` with an outage changes matrix dimensions. For batched scenarios we should keep fixed dimensions and use status masks.
- **Dispatchable loads** are generators with Pmin < 0 and Pmax = 0 (`templib/matpower-master/matpower-master/lib/isload.m:5-7`). Counting `gen` rows as generating units can be wrong.
- **Case files are programs.** Several distribution cases list loads in kW and impedance in ohms, then convert in code after the tables, e.g. `templib/matpower-master/matpower-master/data/case33bw.m:21`, `:124-125`. A parser that only reads the tables gets values wrong by 1000.
- No circuit identifier exists (`templib/matpower-master/matpower-master/lib/caseformat.m:98`). Parallel branches are distinguished by row only.

Results from `runpf` are the input struct with solved columns filled in, plus `success`, `iterations` and `et` (`templib/matpower-master/matpower-master/lib/runpf.m:463-469`). Check `success`; non-convergence is a flag, not an error.

## Randomness, Markov states and time-varying parameters

**Core MATPOWER:** no random sampling. Calls to `rand`, `randn`, `randi`, `randperm`, `rng`, `mvnrnd`, `normrnd` and `exprnd` in `*.m` occur only in tests, help text, and the Ipopt and Knitro wrappers (random points used to derive sparsity structure, e.g. `templib/matpower-master/matpower-master/mp-opt-model/lib/nlps_ipopt.m:246`).

**Change tables.** `apply_changes` edits a case from rows `[label prob table row col chgtype newval]` (`templib/matpower-master/matpower-master/lib/idx_ct.m:77-88`). `prob` is a stored number supplied by the user. `contab_ACTIVSg*` files provide contingency lists, but every branch and generator row in the four files has probability 0 (e.g. `templib/matpower-master/matpower-master/data/contab_ACTIVSg200.m:23-25`). `scenarios_ACTIVSg200` holds 8760 hours of zonal load (`templib/matpower-master/matpower-master/data/scenarios_ACTIVSg200.m:4-7`).

### MOST: what its probabilities mean

Each period t has a finite set of base scenarios j. Each can have contingencies k, with k=0 meaning none.

| Symbol | Field | Meaning |
| --- | --- | --- |
| phi(t, j2, j1) | `transmat{t}(j2,j1)` | P(scenario j2 at t given scenario j1 at t-1) |
| psi0(t,j,k) | `contab` column 2 | P(contingency k given scenario j at t) |
| psi(t,j,k) | `CostWeights(k,j,t)` | Unconditional weight of that state |
| gamma(t) | `StepProb(t)` | P(reaching t with no earlier contingency) |

- `transmat{t}` is n_j(t) x n_j(t-1): **columns are the origin and sum to 1** (`templib/matpower-master/matpower-master/most/lib/loadmd.m:24-29`; `templib/matpower-master/matpower-master/most/docs/src/MOST-manual/MOST-manual.tex:1087`). This is the transpose of the common row-stochastic convention. `transmat{1}` is a column vector of initial probabilities. The matrices may differ by period, so the chain is time-inhomogeneous. `loadmd` checks dimensions (`templib/matpower-master/matpower-master/most/lib/loadmd.m:351-365`); no check of the column sums was seen there.
- The recursion is `p(t) = Phi(t) * psi(t-1, :, 0)`, then `psi(t,j,0) = p_j * (1 - sum psi0)` and `psi(t,j,k) = p_j * psi0(k)` (`templib/matpower-master/matpower-master/most/lib/most.m:449-490`).
- Only no-contingency states continue. Paths after a contingency are trimmed, so gamma(t) falls below 1 (`templib/matpower-master/matpower-master/most/docs/src/MOST-manual/MOST-manual.tex:632`, `:1069-1075`). Repair, a second failure and cascades after the first are therefore outside the model.
- Identity matrices turn the scenarios into separate whole-horizon trajectories (`:3017`).
- Wind is represented by user-supplied profiles: numbers per period, scenario and element that modify case data such as generator Pmax (`templib/matpower-master/matpower-master/most/lib/loadmd.m:39-49`). MOST does not fit or sample a wind process.
- The same contingency table applies to every scenario and period when built with `loadmd`, although the underlying struct permits per-(t,j) tables (`templib/matpower-master/matpower-master/most/docs/src/MOST-manual/MOST-manual.tex:1536`). The manual also says contingency probabilities ignore commitment status (`:1109`).

**Comparison with our Markov states.** A MOST state is a *system-wide operating scenario* with an exogenous probability. It is not a component's healthy/degraded/failed state, and failure probabilities are not functions of load, temperature or age. MOST uses the probabilities as **weights in one optimization**, and returns dispatch and prices, not a probability distribution of failure. Enough customization could make contingency probabilities weather dependent (per-scenario tables), giving a small discrete mixture over Y. It would still enumerate listed contingencies rather than sample joint failures.

Two details to check before using MOST as a reference (static reading, not run):

- When security constraints are on and one (t,j) has an empty contingency table, its weight is set to 1 rather than to the scenario probability (`templib/matpower-master/matpower-master/most/lib/most.m:458-460`).
- `filter_ramp_transitions` documents weighting by the origin probability, but the code scales rows by the updated destination probability (`templib/matpower-master/matpower-master/most/lib/filter_ramp_transitions.m:7-11`, `:26-32`).

**Reliability or Monte Carlo tools:** none found here. A case-insensitive search of all `*.m` for `monte carlo`, `LOLP`, `EENS`, `MTTF`, `MTTR`, `forced outage`, `failure rate`, `weibull`, `hazard`, `importance sampling`, `markov`, `hamiltonian`, `energy function` and `inertia` hit only Ipopt option help text and five case files; the case-file hits inspected are bus names ("GREENSBORO", "Hazard") and a book title. `case24_ieee_rts` comes from the IEEE Reliability Test System, but carries **no outage rates or repair times** (no `MTTF`, `MTTR` or `failure rate` match). `install_matpower.m` lists the extras it would load: maxloadlim, misc, reduction, sdp_pf, se, simulink_matpower, smartmarket, state_estimator, syngrid (`templib/matpower-master/matpower-master/install_matpower.m:108-135`). None is named as a reliability tool, but their contents are not here to check.

## Parallelism and performance design

- Interpreted MATLAB/Octave with vectorized, sparse matrix operations. A search for `parfor`, `spmd`, `parpool`, `gpuArray` and `matlabpool` in `*.m` found no use. Any multithreading comes from the runtime's libraries (general knowledge, not verified).
- Linear solves go through `mplinsolve`: backslash, LU variants (Gilbert-Peierls with AMD, or UMFPACK) or optional PARDISO. It can return and reuse factors (`templib/matpower-master/matpower-master/mips/lib/mplinsolve.m:5-11`, `:39-57`).
- `newtonpf` solves with a new Jacobian each iteration and takes one case per call (`templib/matpower-master/matpower-master/lib/newtonpf.m:94-112`). There is no batch PF interface.
- Dense sensitivity storage (our arithmetic, 8-byte doubles): a full LODF for `case_ACTIVSg10k` (12,706 branches) is about 1.3 GB. A full PTDF for `case_SyntheticUSA` (104,121 x 82,000) is about 68 GB.
- MOST builds one large problem over all (t,j,k), so size grows with the product of the three. With unit commitment it is mixed-integer.

## Interoperability

| Tool | Link found in source |
| --- | --- |
| pandapower | Reads `.mat` with SciPy, or `.m` through the optional `matpowercaseframes` package (`templib/pandapower-develop/pandapower-develop/pandapower/converter/matpower/from_mpc.py:37-40`); writes with `to_mpc` (`templib/pandapower-develop/pandapower-develop/pandapower/converter/matpower/to_mpc.py:20`). Default frequency is **50 Hz**; pass 60 for US cases (`templib/pandapower-develop/pandapower-develop/pandapower/converter/matpower/from_mpc.py:28`). Its `pypower` directory is a MATPOWER-derived Python port |
| ANDES | Own `.m` text parser (`templib/andes-master/andes-master/andes/io/matpower.py:32`), and a live link through `matpower-pip` (`templib/andes-master/andes-master/andes/interop/matpower.py:1-15`). The parser reads tables by regex and does not run conversion code, so kW/ohm cases would load wrongly |
| PyPSA | `import_from_pypower_ppc` takes the equivalent Python dictionary (`templib/PyPSA-master/PyPSA-master/pypsa/network/io.py:2379`). It warns that areas, gencosts and component status are unsupported (same file, about line 2409) |
| PowerSimulationsDynamics.jl | No `matpower` match in its directory. It has PSS/E `.raw` test data, and MATPOWER writes RAW (`templib/matpower-master/matpower-master/lib/save2psse.m:2`), so RAW is a possible route, untested |
| OpenDSS | No converter found. One three-phase example was built from an OpenDSS feeder (`templib/matpower-master/matpower-master/lib/t/t_case3p_a.m:5`) |
| PRAS, Dynawo, SUNDIALS | No `matpower` match in their directories |

MATPOWER itself imports PSS/E RAW (`templib/matpower-master/matpower-master/lib/psse2mpc.m:2`) and IEEE CDF (`templib/matpower-master/matpower-master/lib/cdf2mpc.m:2`), and saves `.m` or `.mat` (`templib/matpower-master/matpower-master/lib/savecase.m:18-22`). The mpc format is the most useful interchange point among these tools for static network data.

## Limitations for this project

| Limitation | Evidence | Consequence for P(X\|Y) |
| --- | --- | --- |
| No joint failure sampling | No RNG use in solvers (search above); probabilities are user inputs (`templib/matpower-master/matpower-master/lib/idx_ct.m:80`) | It evaluates one given state; dependence among X given Y must come from our engine |
| No exogenous stochastic processes | MOST takes finite scenario profiles and matrices (`templib/matpower-master/matpower-master/most/lib/loadmd.m:24-49`) | Weather, fuel and price SDEs need an external sampler and discretization |
| Markov states are system scenarios, not components | `templib/matpower-master/matpower-master/most/docs/src/MOST-manual/MOST-manual.tex:1077` | Cannot represent degradation, repair or state-dependent failure rates without a large state expansion |
| Post-contingency paths are trimmed | `templib/matpower-master/matpower-master/most/docs/src/MOST-manual/MOST-manual.tex:632` | No sequence of failures, the part that matters most for cascades |
| No dynamics or energy function | Algebraic models only; term search above | No Hamiltonian, stored kinetic energy, frequency or transient stability |
| Limits do not trigger trips | CPF stops at flow and voltage limits (`templib/matpower-master/matpower-master/lib/runcpf.m:95-101`); no `cascad`, `protection` or `relay` match in the library directories | The trip, redistribute, recheck loop has to be written around it |
| LODF fails at islanding | `templib/matpower-master/matpower-master/lib/makeLODF.m:60` | Invalid exactly where load loss is most direct; needs bridge detection and island rebalancing |
| No rare-event methods | `importance sampling` search above | Small probabilities would need many repeated calls, with no variance reduction |
| One case per solve | `templib/matpower-master/matpower-master/lib/newtonpf.m:1-38` | No scenario lanes; call overhead and refactorization per sample |
| Runtime | Needs MATLAB R2016a+ or Octave 6.2+ for all features (`templib/matpower-master/matpower-master/README.md:25-27`) | No native AVX2 or AVX-512 kernel under our control, and no browser/WebGL target |
| Case-data licensing varies | `templib/matpower-master/matpower-master/LICENSE:1-5` | Cases cannot be assumed BSD; check each before shipping it |

BSD licensing of the code is **not** a limitation. The steady-state solvers are strong; the reasons above concern scope and execution model.

## What to borrow

The code license permits reuse, including copying, if the copyright notice, conditions and disclaimer are retained, and contributor names are not used for endorsement (`templib/matpower-master/matpower-master/LICENSE:18-30`).

- **DC matrices with the affine phase-shift terms** (`templib/matpower-master/matpower-master/lib/makeBdc.m`), and **PTDF for selected transfers** (`templib/matpower-master/matpower-master/lib/makePTDF.m:136-162`) to avoid storing a full dense matrix.
- **LODF formula**, with two changes: flag bridges by edge, and handle islanding in a separate path.
- **Fixed factorization idea** from `fdpf`: factor once, then many right-hand sides. This suits scenario batches sharing a topology.
- **Change-table format** (`templib/matpower-master/matpower-master/lib/idx_ct.m`) as a compact, labelled description of a contingency or scenario.
- **MOST probability recursion** (`templib/matpower-master/matpower-master/most/lib/most.m:449-490`) as a small exact test for our Markov propagation.
- **CPF event location** (`templib/matpower-master/matpower-master/mp-opt-model/lib/pne_detect_events.m`) as an idea for finding the load level at which a limit state is first reached.
- **Analytic derivatives**, `dSbus_dV` and `d2Sbus_dV2` in `templib/matpower-master/matpower-master/lib/`, for limit-state gradients (FORM design points).

### Bundled cases as fixtures

Counts come from a script that read the table rows in `templib/matpower-master/matpower-master/data/`. "No limit" counts branches with rateA = 0. "Parallel" counts branches sharing a bus pair with another.

| Case | Buses / branches / gens | No limit | Parallel | Use | Data terms stated in the file |
| --- | --- | --- | --- | --- | --- |
| `case5` | 5 / 6 / 5 | 4 | 0 | Hand checks | "Distributed with permission" (`:10`) |
| `case9` | 9 / 9 / 3 | 0 | 0 | Newton and CPF basics | None, source cited |
| `case14` | 14 / 20 / 5 | 20 | 0 | PTDF/LODF basics | None, from the UW archive |
| `case24_ieee_rts` | 24 / 38 / 33 | 0 | 8 | Reliability topology; add outage data | None, source cited |
| `case30` | 30 / 41 / 6 | 0 | 0 | Limits present | None, source cited |
| `case39` | 39 / 46 / 10 | 0 | 0 | Shared with dynamics tools | None, source cited |
| `case_RTS_GMLC` | 73 / 120 / 158 | 0 | 24 | Adequacy; also has a DC line | NREL data agreement: use and copy allowed if the notice is kept; credit and **indemnity** terms (`:21-53`) |
| `case118` | 118 / 186 / 54 | 186 | 14 | Flow only; **no ratings** | None, from the UW archive |
| `case_ACTIVSg200` | 200 / 245 / 49 | 0 | 0 | First cascade fixture | CC BY 4.0 |
| `case300` | 300 / 411 / 69 | 411 | 4 | Non-consecutive bus ids | None, from the UW archive |
| `case_ACTIVSg500` | 500 / 597 / 90 | 0 | 26 | Mid-size | CC BY 4.0 |
| `case1354pegase` | 1354 / 1991 / 260 | 559 | 519 | Parallel circuits | CC BY 4.0; fictitious data |
| `case_ACTIVSg2000` | 2000 / 3206 / 544 | 0 | 959 | Synthetic Texas; load scenarios supplied | CC BY 4.0 |
| `case2383wp` | 2383 / 2896 / 327 | 0 | 20 | Real Polish grid | "With the permission of" the provider (`:13-14`); redistribution by us unclear |
| `case2869pegase` | 2869 / 4582 / 510 | 1839 | 1157 | Larger meshed case | CC BY 4.0 |
| `case6468rte` | 6468 / 9000 / 1296 | 6687 | 1745 | French snapshot | CC BY 4.0 |
| `case9241pegase` | 9241 / 16049 / 1445 | 9754 | 3503 | Scale test | CC BY 4.0 |
| `case_ACTIVSg10k` | 10000 / 12706 / 2485 | 2462 | 765 | **Synthetic WECC**, closest to California | CC BY 4.0 |
| `case_ACTIVSg25k` | 25000 / 32230 / 4834 | 8899 | 3386 | Scale test | CC BY 4.0 |
| `case_ACTIVSg70k` | 70000 / 88207 / 10390 | 19590 | 8371 | Scale test | CC BY 4.0 |
| `case_SyntheticUSA` | 82000 / 104121 / 13419 | 22052 | 10097 | Full US; 9 DC lines | CC BY 4.0 |

CC BY 4.0 allows reuse with attribution. The ACTIVSg, PEGASE and RTE files also ask for specific papers to be cited. The ACTIVSg headers say the data is synthetic and contains no CEII (`templib/matpower-master/matpower-master/data/case_ACTIVSg2000.m:20-22`). "None" means no license text was found, not public domain. `case3375wp` has 3,374 bus rows despite its name.

## Use as an offline reference

Run MATPOWER separately, save results as `.mat`, and compare in internal numbering.

| Our quantity | MATPOWER reference | Check |
| --- | --- | --- |
| DC flows, including phase shifters | `rundcpf` | Difference near rounding |
| PTDF | `makePTDF` with the same slack | Elementwise; or compare slack-independent transfers |
| LODF, non-bridge branches | `makeLODF`, or an outage plus `rundcpf` as in `templib/matpower-master/matpower-master/lib/t/t_makeLODF.m:59-66` | Elementwise; exclude bridges |
| AC voltages and flows | `runpf`, same Q-limit setting on both sides | Agreement at the 1e-8 p.u. mismatch tolerance |
| Voltage-collapse margin | `runcpf`, `results.cpf.max_lam` | Same load direction |
| Redispatch or load shed | `rundcopf` with dispatchable loads, `loadshed` | Objective and total MW; dispatch may not be unique |
| Final cascade states | Recompute a sample of final topologies per island | Independent power balance and limits |
| Discrete Markov propagation | `CostWeights`, `StepProb` from a small MOST case | Exact to rounding |

It cannot validate P(X\|Y), failure rates, cascade timing, thermal states or Hamiltonian quantities.

## Unverified

- Nothing was installed or run. Solver behaviour is from source; the concerns in `find_bridges`, `makeLODF`, `most.m` and `filter_ramp_transitions` need a small test before being reported upstream.
- MATPOWER Extras is absent, so whether it holds any reliability tool is not confirmed from source.
- PDF manuals were not read; MOST statements use the LaTeX source and code.
- Case counts are table rows, including offline ones. Code after the tables was not executed.
- License terms come from file headers. Reuse rights for cases without stated terms, and for "with permission" cases, need a legal or provider check.
- No performance claims are made. Storage sizes are arithmetic from matrix dimensions.
- MP-Core was read at the task, form and PF level, not every element class.
