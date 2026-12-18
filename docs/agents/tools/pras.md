# PRAS

The Probabilistic Resource Adequacy Suite (PRAS) estimates how often, where and by how much a power system fails to serve load, by sequential Monte Carlo over random unit and line outages with a zonal transport dispatch in every period. The copy in templib is **v0.9.0** (`templib/PRAS-main/PRAS-main/PRAS.jl/Project.toml:11`, `templib/PRAS-main/PRAS-main/PRASCore.jl/Project.toml:11`), written in Julia (>= 1.10, `templib/PRAS-main/PRAS-main/PRASCore.jl/Project.toml:36`) and **MIT** licensed (`templib/PRAS-main/PRAS-main/PRASCore.jl/LICENSE.md:1`). It is a monorepo of four packages: `PRASCore.jl` (model, simulation, results), `PRASFiles.jl` (HDF5 and JSON), `PRASCapacityCredits.jl` (EFC and ELCC) and `PRAS.jl` (umbrella).

Path shorthand: `PRAS:` below means `templib/PRAS-main/PRAS-main/`. All other paths are relative to the repo root. Nothing was built or run; everything here comes from reading source.

## How it works

`assess(system, SequentialMonteCarlo(...), resultspecs...)` is the single entry point (`PRAS:PRASCore.jl/src/Simulations/Simulations.jl:122`).

```text
SystemModel (.pras or in memory)
   |
assess: split 1:nsamples into contiguous ranges, one task per thread
   |
   +-- task k: own DispatchProblem, SystemState, RNG, recorders
         for each global sample id s
            seed!(rng, (seed, s)); initialize! states
            for t in 1:N
               advance!  availability, storage decay, DR counters, update flow problem
               solve!    min-cost flow, then update storage and DR energy
               record!   every requested result spec
            reset! recorders
         put!(channel, recorders)
   |
finalize: merge statistics, copy per-sample partitions, build result objects
```

| Structure | Role | Source |
| --- | --- | --- |
| `SystemModel{N,L,T,P,E}` | Immutable container; step count, step length and units are type parameters | `PRAS:PRASCore.jl/src/Systems/SystemModel.jl:46` |
| `Generators`, `Storages`, `GeneratorStorages`, `DemandResponses`, `Lines` | Structure of arrays; time-varying fields are `asset x time` matrices | `PRAS:PRASCore.jl/src/Systems/assets.jl:61` |
| `SystemState` | Per-task mutable availability, next-transition time, energy | `PRAS:PRASCore.jl/src/Simulations/SystemState.jl:1` |
| `DispatchProblem` | Per-task flow network with node and edge index ranges | `PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:82` |
| `ResultSpec` / accumulator / `Result` | Pluggable recorders | `PRAS:PRASCore.jl/src/Results/Results.jl:34` |

### The time loop

The loop is at `PRAS:PRASCore.jl/src/Simulations/Simulations.jl:174`. `advance!` (`PRAS:PRASCore.jl/src/Simulations/Simulations.jl:240`) updates generators, storages, generator-storages, demand responses and lines in that fixed order, then decays stored energy and rewrites injections, limits and costs. `solve!` (`PRAS:PRASCore.jl/src/Simulations/Simulations.jl:278`) runs the flow solver and writes charge and discharge back to the energy state. Information flows one way: outages enter the dispatch, but the dispatch never changes an outage state or rate.

### The dispatch solver

Each period is an integer **minimum-cost network flow**, solved by `solveflows!` from the external package `MinCostFlows` (`PRAS:PRASCore.jl/src/Simulations/Simulations.jl:282`, `PRAS:PRASCore.jl/Project.toml:15`). That package is not vendored in templib, so its algorithm could not be read here.

- **Nodes:** one per region, two per storage, four per generator-storage, two per demand response, one slack (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:46`).
- **Region injection:** available generation minus load (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:294`). Positive means surplus.
- **Interface limit:** `min(sum of available line capacity, interface limit)`, separately per direction (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:310`).
- **Priority through cost:** generation is free; each interface hop costs 1 (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:223`); storage, then DR borrowing, then unserved energy get increasing costs (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:138`). Storage with the longest time-to-discharge goes first (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:347`), following Evans, Tindemans and Angeli (2019).
- **Shortage penalty:** the code computes `10 * (nifaces + max_borrowcost_dr)` (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:153`). The docstring still says 9999 (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:38`); trust the code.

The network topology is built once per task and only its numbers change each period (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:281`).

## Mathematical model

**Availability.** Asset i has a binary state a_i(t), where 1 means available. λ and μ are *per-step transition probabilities*, not hourly rates (`PRAS:PRASCore.jl/src/Systems/assets.jl:56`):

```text
P(a_i(t)=0 | a_i(t-1)=1) = λ_i[t]
P(a_i(t)=1 | a_i(t-1)=0) = μ_i[t]
P(a_i(1)=1) = μ_i[1] / (λ_i[1] + μ_i[1])
```

The initial draw is at `PRAS:PRASCore.jl/src/Simulations/utils.jl:10`. It is the stationary law of period-1 parameters, so it ignores any weather before the horizon starts.

**Dispatch in period t.** With f the interface flows and u the unserved load:

```text
min  penalty*sum(u) + sum(|f|) + storage and DR priority costs
s.t. available generation + net imports + discharge - charge + DR + u - unused = load,  per region
     -backward_limit <= f <= forward_limit,  per interface
```

This is a transport ("pipe-and-bubble") model (`PRAS:docs/src/PRAS/simulations.md:30`). It has conservation of power but no Kirchhoff voltage law: there are no impedances or angles, so flows do not divide physically between parallel paths. A region is a copper sheet (`PRAS:docs/src/PRAS/sysmodelspec.md:89`).

**Energy.** Stored energy decays by a carryover efficiency and is clipped to the current limit (`PRAS:PRASCore.jl/src/Simulations/utils.jl:130`), then changes by the dispatched charge and discharge with efficiencies (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:496`). Dispatch is myopic, one period at a time.

| Kind | Quantities |
| --- | --- |
| Random Markov state | Two-state availability of each generator, storage, generator-storage, DR device and line |
| Deterministic state given outages | Storage, generator-storage and DR energy; DR payback counter |
| Fixed input path | Load, capacities, inflow, efficiencies, limits, λ, μ |
| Output | Unserved energy, surplus, flow, utilization, availability, energy |

There is no voltage, frequency, rotor angle or line temperature. Stored energy in MWh is an inventory, not a Hamiltonian of grid dynamics.

## Inputs and outputs

### The `.pras` format

An HDF5 file; the full specification is `PRAS:docs/src/SystemModel_HDF5_spec.md`. Root attributes are `pras_dataversion`, `start_timestamp`, `timestep_count`, `timestep_length`, `timestep_unit`, `power_unit` and `energy_unit` (`PRAS:docs/src/SystemModel_HDF5_spec.md:47`); extra string attributes are kept as metadata. Each group has a `_core` compound table (names, categories, regions) plus 2-D time-series datasets.

| Group | Time-series datasets read by the code |
| --- | --- |
| `regions` | `load` |
| `generators` | `capacity`, `failureprobability`, `repairprobability` |
| `storages` | charge, discharge and energy capacity; charge, discharge and carryover efficiency; λ, μ; vector `initialsoc` |
| `generatorstorages` | As storages, plus `inflow`, `gridwithdrawalcapacity`, `gridinjectioncapacity` |
| `demandresponses` | Borrow, payback and energy capacity; `borrowefficiency`, `paybackefficiency`, `borrowedenergyinterest`, `allowablepaybackperiod`; λ, μ; vector `initialborrowedload` |
| `interfaces` | `forwardcapacity`, `backwardcapacity` |
| `lines` | `forwardcapacity`, `backwardcapacity`, λ, μ |

Traps when writing files from another tool:

- **Axis order.** HDF5/C order is `[time, asset]`; Julia sees `[asset, time]` (`PRAS:docs/src/SystemModel_HDF5_spec.md:185`).
- **λ and μ are probabilities per step.** Convert a constant hourly rate r over step h as `1 - exp(-r*h)`, and change them when the step length changes.
- **A perfectly reliable unit needs λ=0 and μ>0.** With λ=μ=0 the initial test compares against `0/0 = NaN`, which is false, so the unit starts out of service and never returns. Constructors accept this input because they only check each value lies in [0,1] (`PRAS:PRASCore.jl/src/Systems/assets.jl:85`). Inferred from the code, not run.
- **Power, energy and load are integers** (`PRAS:PRASCore.jl/src/Systems/assets.jl:66`). Units are physical (kW to TW), not per-unit. Rounding to whole MW matters for small zones; use kW if needed.
- **Energy updates round up** on both charge and discharge (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:498`), so short steps accumulate rounding error.
- **The "optional" fields are required at v0.9.0.** The spec calls `initialsoc` optional (`PRAS:docs/src/SystemModel_HDF5_spec.md:301`), but the reader loads it unconditionally for files newer than v0.8.0 (`PRAS:PRASFiles.jl/src/Systems/read.jl:223`).
- **Names that differ from the spec.** The spec says `borrowed_energy_interest` (`PRAS:docs/src/SystemModel_HDF5_spec.md:405`); the reader wants `borrowedenergyinterest` (`PRAS:PRASFiles.jl/src/Systems/read.jl:330`). The spec omits `borrowefficiency` and `paybackefficiency`, which the reader needs.
- **Time unit `sec`** is in the spec (`PRAS:docs/src/SystemModel_HDF5_spec.md:112`) but not in the code's lookup table (`PRAS:PRASCore.jl/src/Systems/units.jl:25`).
- **Identity is by region and asset name**, with no bus numbers. Assets are re-sorted by region on load (`PRAS:PRASFiles.jl/src/Systems/read.jl:91`), and interface direction is normalised to lower-then-higher region index (`PRAS:PRASFiles.jl/src/Systems/read.jl:122`). Join results on names, never on position.

### Results

| Specs | Content |
| --- | --- |
| `Shortfall`, `DemandResponseShortfall` | Mean and variance by region and period, plus per-sample horizon totals for CVaR |
| `Surplus`, `Flow`, `Utilization`, `StorageEnergy` and similar | Mean and variance |
| `...Samples` variants | Dense `entity x time x sample` arrays |
| `GeneratorAvailability`, `LineAvailability` and similar | Dense Boolean `asset x time x sample` arrays (`PRAS:PRASCore.jl/src/Results/GeneratorAvailability.jl:64`) |

The exported list is at `PRAS:PRASCore.jl/src/Results/Results.jl:20`. Metrics are LOLE, EUE, NEUE, LOLD, CVaR and NCVaR, with standard errors (`PRAS:PRASCore.jl/src/Results/Results.jl:16`). `saveshortfall` writes aggregate JSON only, not samples (`PRAS:PRASFiles.jl/src/Results/write.jl:67`).

Every spec requested in one `assess` call shares the same sample index. A **joint event such as "unit A out, line B out, region C short at hour t" can therefore be counted** by intersecting sample arrays in user code. PRAS has no built-in query for it.

## Randomness, Markov states and time-varying parameters

**RNG.** Each task creates one counter-based `Philox4x` generator with 10 rounds (`PRAS:PRASCore.jl/src/Simulations/Simulations.jl:172`) and re-seeds it with `(seed, global_sample_id)` before every sample (`PRAS:PRASCore.jl/src/Simulations/Simulations.jl:176`). A sample's trajectory therefore does not depend on the thread count. Tests require exact equality of per-sample shortfall between serial and threaded runs (`PRAS:PRASCore.jl/test/Simulations/runtests.jl:758`), and only approximate equality for aggregates (`PRAS:PRASCore.jl/test/Simulations/runtests.jl:777`).

Draws within a sample are sequential, not keyed by asset and time. If one unit's rates change, the order of later draws can shift for every unit. Common random numbers across system variants are therefore not guaranteed.

**Transition sampling.** PRAS does not draw per step. At each state change it draws one uniform x and scans forward for the next transition time, accumulating the exact discrete CDF (`PRAS:PRASCore.jl/src/Simulations/utils.jl:41`):

```text
P(next transition at t) = p[i,t] * product over s = t_now+1 .. t-1 of (1 - p[i,s])
```

This is exact for time-varying p and uses few random numbers when failures are rare.

**λ and μ can vary by period: yes, per asset and per step.** The constructor requires `(n_assets, N)` matrices (`PRAS:PRASCore.jl/src/Systems/assets.jl:83`), the sampler reads `p[i,t]` (`PRAS:PRASCore.jl/src/Simulations/utils.jl:53`), and the documentation says so (`PRAS:docs/src/PRAS/sysmodelspec.md:115`).

### What weather-conditioned rates achieve

Take one exogenous path y and precompute λ_i(t; y), μ_i(t; y), load(t; y), capacities and line limits. PRAS then samples exactly

```text
P(a_1..a_U | Y=y) = product over units i of  P_i(a_i(1..N) | λ_i(y), μ_i(y))
```

| Approach | Dependence obtained |
| --- | --- |
| One path y, one `SystemModel` | Units are **conditionally independent** given y. All units can have high rates in the same cold hour, but their outage draws remain independent |
| Outer loop over many paths y_k, then mix the results | **Marginal dependence through Y is correct**: covariance between units equals the covariance of their conditional outage probabilities. PRAS supplies none of this loop |
| Average λ over weather, then run once | **Wrong.** The common mode is erased |
| Outer loop over (y, θ), θ a latent fleet-fragility draw | Adds dependence from any shared latent variable that can be drawn before the run, including factor copulas |
| λ, μ set to 0 or 1 | Replays any precomputed exogenous outage trajectory, so any dependence made outside PRAS passes through. PRAS is then only a dispatch evaluator |
| Rates that depend on flow, storage or another unit's trip | **Not possible** in stock PRAS: matrices are fixed inputs and nothing in the loop rewrites them |

Illustration (our arithmetic): two units have outage probability 0.30 in a cold state of probability 0.01, and 0.02 otherwise. The mixture gives P(both out) = 0.01 x 0.09 + 0.99 x 0.0004 = 0.00130. Averaging first gives 0.0228² = 0.00052, which is 2.5 times too small.

So the gap is narrower than "PRAS cannot do weather". It can represent conditional independence given Y. It does not represent residual dependence given Y (copula, frailty, Hawkes) unless that is generated outside, and it can never represent dependence through endogenous state.

PRAS's own advice for multiple weather years is separate models per year or one concatenated model (`PRAS:docs/src/PRAS/sysmodelspec.md:38`). Neither provides a stochastic model of Y.

**Degradation.** A deterministic calendar trend can go into λ(t) or capacity(t). Age since last repair, cumulative thermal stress and multi-level health states cannot, because the hazard depends only on the calendar step and the state is one bit.

## Parallelism and performance design

- **Threads over samples.** Contiguous static ranges, one `@spawn` per range (`PRAS:PRASCore.jl/src/Simulations/Simulations.jl:139`). The system is shared; working state is per task. There is no distributed or GPU path in the source (terms in the Limitations section).
- **An outer loop over weather gets no help.** With few samples per path, PRAS has few workers (`PRAS:PRASCore.jl/src/Simulations/Simulations.jl:81`), and each `assess` rebuilds its flow problem. The caller must parallelise over paths.
- **Reuse is possible.** Matrices inside the immutable struct are mutable; the EFC code overwrites capacity in place between runs (`PRAS:PRASCapacityCredits.jl/src/EFC.jl:186`). λ and μ could be overwritten the same way between paths.
- **Memory.** Sample-level results are dense. v0.9.0 partitions them by worker to reduce duplication (`PRAS:docs/src/changelog.md:8`), then builds the full array at the end (`PRAS:PRASCore.jl/src/Results/Results.jl:236`).
- **Access pattern.** Matrices are `asset x time` in column-major Julia, but the transition scan walks time for one asset (`PRAS:PRASCore.jl/src/Simulations/utils.jl:52`), which is strided access.
- **No explicit SIMD.** One scenario per flow solve, with graph-based control flow. Any vectorization is left to the compiler.
- **Runtime.** Julia JIT, with N and units as type parameters, so a new horizon length triggers new specialisation (general knowledge, not verified).

The source contains no benchmark figures that we found.

## Interoperability

PRAS source contains no converter to or from any other templib tool. Searched `*.jl`, `*.md` and `Project.toml` under `templib/PRAS-main/PRAS-main` for `pypsa|plexos|matpower|pandapower|powersimulations|powersystems|sienna|andes|dynawo|opendss|sundials|csv|reeds` (case-insensitive): no hits. Searching the other eight tool directories for `PRAS` in `*.jl, *.py, *.toml, *.md, *.rst, *.txt, *.m` also returned nothing.

| Tool | Practical exchange (we would write all of it) |
| --- | --- |
| PyPSA | Closest match: buses or clusters to regions, `p_max_pu` to capacity, links to interfaces. PyPSA has the dispatch detail, PRAS the outage sampling |
| MATPOWER, pandapower | Aggregate buses to zones and compute interface limits; impedances are lost. In reverse, a PRAS outage sample gives an N-k case, but zonal flow must be disaggregated to buses |
| ANDES, PowerSimulationsDynamics.jl, Dynawo | One way: pick severe PRAS samples, build an AC operating point, then simulate. PRAS supplies no voltages, machine data or bus dispatch |
| OpenDSS | None useful; different scale |
| SUNDIALS | None; PRAS has no differential equations |

An external package from the Sienna ecosystem that builds PRAS systems from PowerSystems.jl data is reported to exist (general knowledge, not verified).

## Limitations for this project

| Limitation | Evidence | Consequence for P(X\|Y) |
| --- | --- | --- |
| Units independent given rates | Each device draws its own transition in a loop with no shared variable (`PRAS:PRASCore.jl/src/Simulations/utils.jl:29`). No hits for `copula`, `correlat`, `common.?mode` in `*.jl`, `*.md` | No residual dependence given Y unless generated outside; joint tail underestimated if latent causes are left out |
| Y is not modelled | Load, capacity and λ are fixed matrices for a run. The only `weather` hit is the multi-year advice (`PRAS:docs/src/PRAS/sysmodelspec.md:39`); no hits for `sde`, `ornstein`, `stochastic diff` | No SDEs and no distribution over Y; conditioning and mixing must be built around it |
| Only two states, hazard by calendar step | Availability is `Vector{Bool}` (`PRAS:PRASCore.jl/src/Simulations/SystemState.jl:3`). No hits for `derat`, `degrad`, `aging`, `weibull`, `semi-markov` | No partial outages, wear or age since repair. A derated unit can only be approximated by splitting it into blocks, which are then independent |
| No feedback from network to failures | `solve!` updates only energy and DR states (`PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:485`). No hits for `cascad`, `hawkes` | No overload trips, protection or cascades. Limits are constraints that are never violated, not limit states g_i <= 0 |
| Zonal transport flow | No hits for `reactance`, `susceptance`, `admittance`; copper-sheet regions (`PRAS:docs/src/PRAS/sysmodelspec.md:89`) | Line loading is not physical, so branch-level X_i cannot be evaluated |
| No dynamics or energy function | No hits for `hamiltonian`, `inertia`, `voltage` in code; docs place voltage and frequency outside adequacy (`PRAS:docs/src/resourceadequacy.md:8`) | Hamiltonian state and stability failures are out of scope |
| Plain Monte Carlo | Equal-weight statistics (`PRAS:PRASCore.jl/src/Results/utils.jl:1`). No hits for `importance`, `antithetic`, `stratif`, `splitting`, `variance reduction` | Rare joint events need about 1/p samples. The accumulators carry no likelihood ratios |
| Samples share one exogenous input | One `SystemModel` per `assess` (`PRAS:PRASCore.jl/src/Simulations/Simulations.jl:122`) | Batching many Y paths means many calls, each with full matrices |
| Hardware fit | No hits for `simd`, `gpu`, `cuda`, `turbo`, `distributed` or `mpi` as parallel constructs | Threads will use Alder Lake or EPYC cores, but nothing targets AVX2 or AVX-512 lanes, and there is no WebGL path |
| Capacity-credit code drops demand response | The rebuilt systems omit the DR arguments (`PRAS:PRASCapacityCredits.jl/src/EFC.jl:164`, `PRAS:PRASCapacityCredits.jl/src/ELCC.jl:118`), which selects the constructor that inserts empty DR (`PRAS:PRASCore.jl/src/Systems/SystemModel.jl:133`) | EFC and ELCC are unreliable for systems with DR. Found by reading, not run |

Licensing is **not** a limitation: MIT permits reuse with attribution.

Strengths to acknowledge: exact sampling of time-varying two-state chains, reproducible threading, coordinated storage dispatch, sample-level output with a common index, and tests against stored reference values.

## What to borrow

MIT allows copying with the copyright notice; a C++ rewrite of the ideas is still the better fit.

1. **Counter RNG keyed by (seed, sample).** Go further and key on (seed, scenario, component, step) to get common random numbers and lane-independent draws. Source: `PRAS:PRASCore.jl/src/Simulations/Simulations.jl:172`.
2. **Next-transition sampling** for purely exogenous hazards. In our engine use `-log(U)` against a cumulative hazard per path, and fall back to per-step thinning when the hazard depends on endogenous state. Source: `PRAS:PRASCore.jl/src/Simulations/utils.jl:41`.
3. **Time-to-discharge storage priority** encoded as flow costs. Source: `PRAS:PRASCore.jl/src/Simulations/DispatchProblem.jl:320`.
4. **Pluggable recorders** with `record!`, `reset!`, `merge!` and `finalize`, plus sample partitions. Add a log-weight argument from the start. Source: `PRAS:docs/src/extending.md:197`.
5. **`.pras` as an export target** for zonal cases.
6. **Test systems with expected values**: `PRAS:PRASCore.jl/src/Systems/TestData.jl:163` (two generators, two regions, one line) and the storage cases after it.
7. **RTS-GMLC system** shipped as `PRAS:PRASFiles.jl/src/Systems/rts.pras`, loaded by `rts_gmlc()` (`PRAS:PRASFiles.jl/src/PRASFiles.jl:37`).

## Use as an offline reference

| Check | Method | Expected agreement |
| --- | --- | --- |
| Two-state sampler | Constant λ, μ; compare outage fraction and run lengths with `GeneratorAvailability` samples | Within standard error |
| Time-varying hazard | Feed one weather path's λ(t; y) to both; compare hourly unit availability | Within standard error |
| Conditional independence given Y | Same path; copula, frailty and Hawkes terms off; compare joint outage frequencies | Within standard error. Turning a term on should then produce a measurable difference |
| Law of total variance | Run PRAS for K paths y_k and compute E[Var] and Var[E] outside it | Matches our split with the same paths |
| Zonal adequacy | Our engine in transport mode; compare LOLE and EUE by region and hour | Within standard error, after matching integer MW and storage rounding |
| Small exact cases | Test 1: LOLE 0.19, EUE 0.647 (`PRAS:PRASCore.jl/src/Systems/TestData.jl:195`) | Within standard error. LOLE 0.19 equals 1 - 0.9² for the two units |

Compare distributions, not individual samples, since the random streams differ. Do not use PRAS to check branch flows, cascades, frequency, voltage or a Hamiltonian.

## Unverified

- The algorithm, warm-start behaviour and allocation profile of `MinCostFlows`, which is an external package.
- All runtime behaviour, including the λ=μ=0 case, the DR loss in capacity credits and the v0.9.0 missing-field error. These follow from reading the code.
- How the stored reference values in `TestData.jl` were derived. Only the Test 1 LOLE was checked by hand.
- The external Sienna-to-PRAS converter.
- Actual speed, memory use and multi-socket scaling on Alder Lake or EPYC.
- The contents of `rts.pras`, which is binary and was not inspected beyond its HDF5 signature.
