# Why the templib tools are not used

Decision: none of the nine templib tools is a dependency of the engine. They are references for ideas and offline checks.

The target is `P(X_1 ∈ C_1, ..., X_n ∈ C_n | Y_1, ..., Y_m)`, defined in [model.md](model.md). Full evidence is in the [tool pages](README.md#tool-pages); a sample is cited here. All findings come from reading source. Nothing was built or run.

## Summary

**Most do their own job well. None samples the joint distribution.** Six of the nine answer "what happens, given this state?" for power systems, SUNDIALS answers it for general equations, PRAS samples independent outages, and PyPSA optimizes over scenarios the user supplies.

| Requirement | PRAS | PyPSA | MATPOWER | pandapower | OpenDSS | ANDES | PSID | Dynawo | SUNDIALS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Joint failures with dependence beyond given rates | No | No | No | No | No | No | No | No | n/a |
| Stochastic process for `Y` | No | No | No | No | Partial [1] | No | No | No | No |
| Markov component states | **Two-state** | No | Scenario-level [2] | No | No | No | No | No | n/a |
| Degradation feeding failure rates | Rates can be supplied | No | No | No | No | No | No | No | n/a |
| Energy function `H` | No | No | No | No | No | No | No | No | Integrators only [3] |
| Trips triggered by state | No | No | No | Times only [4] | **Yes** | Partial [5] | No [6] | **Yes** | Root finding |
| Cascade loop | No | No | No | No | Through modelled protection | No | No | Through modelled protection | n/a |
| Rare-event sampling | No | No | No | No | No | No | No | No | No |
| Many scenarios in one batched solve | No | DC only, one topology | No | DC only | No | No | No | No | Shared step [7] |
| Runs in a browser as is | No | No | No | No | No | No | No | No | Not checked |

1. Random load multipliers: independent per load, or one multiplier for all. No time-correlated process.
2. MOST's transition matrix links system-wide scenarios between periods and weights an optimization. It is not a component failure chain.
3. Symplectic and energy-relaxation methods, if the user supplies `H`.
4. Computes when fuses and overcurrent relays would trip; does not apply the trip and re-solve.
5. Distributed-generation protection only. No line overload trip, relay or load-shedding model was found; other events must be scheduled ahead, and crossings are not located exactly.
6. Perturbation times are fixed before the run.
7. Stacked scenarios share one step size, one error norm and the first event.

## By tool

### PRAS
- **Strength:** the closest fit. Sequential Monte Carlo with `λ` and `μ` per unit **and per hour**. Feeding it rates computed from one weather path gives correct conditional independence given that path. The notes understate this.
- **Why not:** each unit draws its own transition with no reference to others (`templib/PRAS-main/PRAS-main/PRASCore.jl/src/Simulations/utils.jl:29`). Rates cannot respond to flows, trips or temperature during the run. Availability is a single up/down value, so no derating or wear. Zonal transport flow has no impedances.
- **Trap:** a unit with `λ = μ = 0` starts failed and never returns, because `0/0` compares false (`templib/PRAS-main/PRAS-main/PRASCore.jl/src/Simulations/utils.jl:10`).

### PyPSA
- **Strength:** broad optimization, including two-stage stochastic planning and CVaR.
- **Why not:** its scenarios are complete input sets with probabilities the user assigns, and dispatch has perfect foresight within each. Its own FAQ says Monte Carlo outages need an outer loop (`templib/PyPSA-master/PyPSA-master/docs/user-guide/faq.md:29`). Topology must match across scenarios, so failures cannot vary by scenario.

### MATPOWER
- **Strength:** reference-quality steady-state algorithms and the most widely shared case format.
- **Why not:** contingency probabilities are inputs. MOST drops paths after a contingency, so there is no cascade or repair. `makeLODF` divides by zero when an outage splits the network (`templib/matpower-master/matpower-master/lib/makeLODF.m:60`). Needs MATLAB or Octave, one case per solve.

### pandapower
- **Strength:** many converters, weather-driven conductor temperature, protection device models.
- **Why not:** algebraic states only. Time series are table lookups, run one step at a time. Contingency analysis is N-1, and cases that fail to converge are logged and left out of the results (`templib/pandapower-develop/pandapower-develop/pandapower/contingency/contingency.py:195`). For us, non-convergence is often the event of interest.

### OpenDSS
- **Strength:** detailed unbalanced feeders with relays, reclosers and fuses.
- **Why not:** its fault Monte Carlo mode enables exactly one fault, chosen uniformly, and disables the rest (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1100`). Joint failures are therefore impossible in that mode. Mainly a distribution tool.
- **Trap:** the C++ port's Gaussian sums raw integer `rand()` values (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Shared/mathutil.cpp:322`), so its Gaussian and lognormal draws look wrong by orders of magnitude. The Pascal version is correct.

### ANDES
- **Strength:** symbolic models, transient simulation, eigenvalues and continuation power flow in one package.
- **Why not:** no failure or stochastic process models. "Unstable" means an angle spread above a threshold, not an energy margin (`templib/andes-master/andes-master/andes/routines/criteria.py:10`). Only single isolated buses get island handling. One scenario per system object. GPL-3.0.

### PowerSimulationsDynamics.jl
- **Strength:** detailed inverter models and automatic state Jacobians.
- **Why not:** events fire only at preset times (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:326`), and its documentation says islanding is unsupported (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/perturbations.jl:12`). Cannot run from templib alone: PowerSystems.jl and others are missing.

### Dynawo
- **Strength:** the best protection and cascade behaviour of the nine, documented as used at the French operator RTE.
- **Why not:** nominal frequency is hard-coded at **50 Hz** and enters the line equations (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNModelConstants.h:26`). North America runs at 60 Hz. Jobs run one after another with full setup, and an error in one stops the rest. The fixed-step solver notices trips only at step ends, so cascade order can depend on step size. No random sampling.

### SUNDIALS
- **Strength:** robust, well-documented integrators with root finding, sensitivities and symplectic methods.
- **Why not:** a library, not a grid model, and with no stochastic integrators. Batching scenarios in one vector averages the error over all of them (`templib/sundials-main/sundials-main/src/nvector/serial/nvector_serial.c:645`), and the first event in any scenario stops them all. One instance per scenario avoids this but gives up scenarios in SIMD lanes, which is our main speedup.
- **Note:** this is the weakest exclusion. Its licence is permissive and the code is sound. Writing our own integrator is a real cost, justified only by batched, flagged-sample throughput. If milestone 7 stalls, one SUNDIALS instance per scenario is the first thing to reconsider.

## Wrapping them is not enough

An outer loop in our code around these tools could produce a valid estimate. The objections are practical and structural:

1. **Feedback.** The dependence we want to measure comes partly from flow → trip → flow. That loop would cross process and language boundaries several times per scenario.
2. **Throughput.** None batches scenarios with different topologies. Rare events need very many.
3. **Reproducibility.** Runtimes and random generators differ; OpenDSS offers no seed control (PRAS, by contrast, seeds every sample). Scenario replay across machines would not be exact.
4. **Failure as data.** Several tools treat non-convergence, islanding or collapse as errors. For us these are outcomes with a probability.

## Licences

| Tool | Licence | What we may take |
| --- | --- | --- |
| PRAS, PyPSA | MIT | Ideas, and code with attribution |
| MATPOWER, pandapower, PSID, SUNDIALS, OpenDSS engine | BSD 3-Clause | Same |
| KLU/KLUSolve bundled with OpenDSS | LGPL 2.1 | Separate review before use |
| Dynawo | MPL-2.0 | Ideas only by project policy; copied files would stay under MPL |
| ANDES | GPL-3.0-or-later | **Ideas only.** Do not copy or translate code |

This repository is Apache-2.0. Case data has its own terms, separate from the code. This table is an engineering summary, not legal advice.

## Worth borrowing

| Idea | From |
| --- | --- |
| Counter-based Philox generator re-seeded per sample, so results do not depend on thread count | PRAS |
| Draw the next transition time instead of testing every unit every step | PRAS |
| Scenario trimming and transition-matrix notation | MATPOWER MOST |
| Bridge detection before computing LODFs, with masked results | MATPOWER, pandapower |
| Weather-driven conductor temperature; relay and fuse time curves | pandapower |
| Distinct trip, delay and reset phases in protection models | Dynawo |
| Root finding for events, consistent re-initialization after a trip | SUNDIALS (IDA) |
| Symplectic steps for the undamped, lossless energy check | SUNDIALS (SPRKStep) |
| State Jacobians from automatic differentiation | PSID |
