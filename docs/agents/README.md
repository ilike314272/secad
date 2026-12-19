# Agent documentation

Start here before working on this repository. People new to it may prefer the [user guide](../user-guide.md) or the [developer guide](../developer-guide.md).

**Goal:** estimate the joint probability that grid components and system states meet given conditions, given stochastic exogenous drivers: `P(X_1 ∈ C_1, ..., X_n ∈ C_n | Y_1, ..., Y_m)`. Some `X` and `Y` are Markov states; some are fitted processes such as degradation over time.

**Scope:** the United States for now, modelled by interconnection. Canada is deferred.

**Status (2026-12-19):** the math library [`pg-math`](../../libs/pg-math/README.md), the network kernels [`pg-grid`](../../libs/pg-grid/README.md), the probability models [`pg-prob`](../../libs/pg-prob/README.md), the Monte Carlo engine [`pg-mc`](../../libs/pg-mc/README.md), the [grid editor and server](../../python/pgweb/README.md) and the [machine-learning database](../../python/pgdb/README.md) are built and tested on the desktop. `P(X, Y) = P(X | Y) P(Y)` has been [trained on real data for one utility](../../python/pgdb/README.md#px-y-for-one-utility) and opens in the editor. The [Elliott study](../elliott/report.pdf) tests it on 23 December 2022 and finds it far too confident. AVX-512 code has not run on real hardware. Other modules are still plans. No tool in templib has been built or run; tests read its MATPOWER case files when they are present.

## Read in this order

| Page | Contents |
| --- | --- |
| [data-us.md](data-us.md) | Tested US data sources that need no login, and what each can train |
| [scope.md](scope.md) | US now; notes kept for adding Canada later |
| [model.md](model.md) | The target quantity, state variables, Hamiltonian layer, estimators, corrections to the notes |
| [limitations.md](limitations.md) | Why no templib tool is used, with evidence and licences |
| [interoperability.md](interoperability.md) | How the tools connect, conventions, test cases, offline reference use |
| [libs/pg-math](../../libs/pg-math/README.md) | Math library: contents, accuracy, speed, limits, how to add a kernel |
| [libs/pg-grid](../../libs/pg-grid/README.md) | Network kernels: power flow, outages, dispatch, stability, ratings, adequacy |
| [python/pggrid](../../python/pggrid/README.md) | The same from Python, and import of MATPOWER cases |
| [libs/pg-prob](../../libs/pg-prob/README.md) | Distributions, time-series fits, degradation, first passage |
| [python/pgprob](../../python/pgprob/README.md) | The same from Python and the command line, with fleets, rare events and intervals |
| [libs/pg-mc](../../libs/pg-mc/README.md) | Engine: what a step simulates, limits |
| [python/pgweb](../../python/pgweb/README.md) | Editor, Python server and protobuf schema |
| [python/pgdb](../../python/pgdb/README.md) | Database for machine learning, and the fitted trip model |
| [benchmarks](../../benchmarks/README.md) | How to measure, and desktop results |
| [roadmap.md](../roadmap.md) | What comes next, in order, and why |
| [plans/architecture.md](plans/architecture.md) | Modules, dependency rules, artifacts, milestones |
| [plans/compute.md](plans/compute.md) | Alder Lake desktop and EPYC c8a.48xlarge |
| [plans/webgl.md](plans/webgl.md) | Browser graphics |

## Tool pages

| Tool | Version in templib | Licence |
| --- | --- | --- |
| [PRAS](tools/pras.md) | 0.9.0 | MIT |
| [PyPSA](tools/pypsa.md) | After 1.4.0, unreleased | MIT |
| [MATPOWER](tools/matpower.md) | 8.1.1-dev | BSD 3-Clause; case data separate |
| [pandapower](tools/pandapower.md) | 4.0.0 | BSD 3-Clause |
| [OpenDSS](tools/opendss.md) | 11.0.0.1 | BSD 3-Clause; bundled KLU LGPL 2.1 |
| [ANDES](tools/andes.md) | 2.0.0 or slightly later | GPL-3.0-or-later |
| [PowerSimulationsDynamics.jl](tools/powersimulationsdynamics.md) | 0.16.2 | BSD 3-Clause |
| [Dynawo](tools/dynawo.md) | 2.0.0 | MPL-2.0 |
| [SUNDIALS](tools/sundials.md) | 7.9.0 | BSD 3-Clause |

## Rules

1. **Never link, import or ship anything from `templib/`.** It is git-ignored and temporary. Offline comparison goes in `python/pgref` only.
2. **Do not copy or translate ANDES code** (GPL) or Dynawo files (MPL).
3. **The desktop builds caches; it does not run production Monte Carlo.** That runs on EPYC. The grid editor may run small studies on the desktop. The browser itself never computes results.
4. **No AVX-512 on the desktop.** It is an i7-12700F. Every kernel needs an AVX2 path and a scalar reference.
5. **Random draws depend on scenario, step and entity**, never on thread, lane or machine.
6. **Non-convergence, islanding and iteration limits are recorded outcomes**, never dropped samples.
7. **Every probability is stored with its query type, sample count and standard error.**
8. Synthetic networks are labelled as synthetic everywhere.

## How far to trust these pages

- Tool pages were written by one agent each, from source. A script confirmed that every `file:line` citation points to an existing file and line. The main claims in [limitations.md](limitations.md) were then checked by a second reader; most other details were not.
- Defects described as "suspected" or "from reading" have not been reproduced.
- Line numbers refer to the local templib snapshot, which has no recorded commit ids. They will drift if it is replaced.
- Plans contain targets, not measurements.
