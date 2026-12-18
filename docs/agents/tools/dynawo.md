# Dynawo

Dynawo (Dyna-omega-o) is RTE's hybrid C++/Modelica time-domain simulator for power systems: models are written in Modelica or C++, assembled into one DAE, and integrated by solver plugins built on SUNDIALS. The templib copy declares version **2.0.0** (`templib/dynawo-master/dynawo-master/dynawo/CMakeLists.txt:29-32`), although its README still links to v1.8.0 binaries (`templib/dynawo-master/dynawo-master/README.md:105`), so this is a development snapshot rather than the released 1.8.0. Languages: C++ and Modelica, plus Python code generators. License: **MPL-2.0** (`templib/dynawo-master/dynawo-master/LICENSE.txt:1`). The documentation says DynaWaltz, its long-term stability configuration, is used daily in RTE's national control centre (`templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:126`).

## How it works

### Architecture

The central design rule is a strict split between models and solvers. A solver sees only an abstract `Model`: residual, root functions, discrete update, mode update and transposed Jacobian (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNModel.h:74`, `:131`, `:138`, `:145`, `:154`).

```
.jobs --> Launcher --> SimulationLauncher --> Simulation
                                               |
   .iidm --> DataInterface (static grid) ------+
   .dyd/.par --> DynamicData --> Compiler -----+--> Modeler --> ModelMulti
                                  |                              |- ModelNetwork (C++)
                                  |                              |- other C++ SubModels
                  Modelica -> omc -> C -> Python -> C++ -> .so/.dll SubModels
                                                                 |
   solver library (SIM | TRAP | IDA) <--- evalF/G/Z/Mode/Jt -----+
                                               |
              curves, timeline, constraints, final state, linearization
```

| Object | Role | Source |
| --- | --- | --- |
| `Simulation` | Owns one job: load, compile, initialize, time loop, export | `templib/dynawo-master/dynawo-master/dynawo/sources/Simulation/DYNSimulation.cpp:841`, `:1014` |
| `ModelMulti` | Concatenates submodels; loops over them, then over connectors | `templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNModelMulti.cpp:354-374` |
| `SubModel` | Common base class of native C++ and compiled Modelica models | `templib/dynawo-master/dynawo-master/dynawo/sources/Models/CPP/Common/DYNModelCPP.h:37` |
| `ModelNetwork` | Native C++ network, default behavior for every static component | `templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:262` |
| `Solver::Impl` | Shared event propagation and state flags | `templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/Common/DYNSolverImpl.cpp:251`, `:263` |

### Run path

1. The launcher imports the `.jobs` file and runs its jobs one after another in a plain loop, with a new `Simulation` per job (`templib/dynawo-master/dynawo-master/dynawo/sources/Simulation/DYNSimulationLauncher.cpp:85`, `:99`).
2. `init()` loads dynamic data, compiles or locates models, builds the system, optionally loads a dump, and computes initial conditions (`templib/dynawo-master/dynawo-master/dynawo/sources/Simulation/DYNSimulation.cpp:849-856`, `:896`, `:913`).
3. Initialization is local first (each model separately), then global (`templib/dynawo-master/dynawo-master/dynawo/sources/Simulation/DYNSimulation.cpp:957-960`, `:994-995`).
4. `simulate()` repeats: `solver_->solve`, inspect state flags, `solver_->reinit()` after a mode change, update curves, check criteria (`templib/dynawo-master/dynawo-master/dynawo/sources/Simulation/DYNSimulation.cpp:1053-1110`).
5. `terminate()` writes the results (`templib/dynawo-master/dynawo-master/dynawo/sources/Simulation/DYNSimulation.cpp:1300`).

### Modelica models and native C++ models

| | Modelica | Native C++ |
| --- | --- | --- |
| Typical use | Machines, converters, controls, protections, events | Network, frequency reference, wide-area automata, many-connection models |
| Build | `omc` generates C (`templib/dynawo-master/dynawo-master/dynawo/sources/ModelicaCompiler/DYNCompileModelicaModel.cpp:361-364`), `writeModel.py` rewrites it (`:405`), CMake builds a library (`:421`) | Built with Dynawo |
| Jacobian | Adept automatic differentiation (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/ModelManager/DYNModelManager.cpp:317`) | Hand-coded, e.g. `templib/dynawo-master/dynawo-master/dynawo/sources/Models/CPP/ModelFrequency/ModelOmegaRef/DYNModelOmegaRef.cpp:217-218` |
| Loading | `boost::dll`, symbol `getFactory` (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNSubModelFactory.cpp:90-93`) | Same factory mechanism |

"Preassembled" Modelica models are compiled when Dynawo is built and only instantiated at run time (`templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:730`). Models described in the `.dyd` as Modelica can also be compiled during `init()`; the Windows CI tests that case (`templib/dynawo-master/dynawo-master/.github/workflows/ci.yml:255-256`).

### Solvers

| Solver | Method | SUNDIALS calls |
| --- | --- | --- |
| `SolverIDA` | Variable-step, variable-order BDF | `IDACreate`, `IDAInit`, `IDARootInit`, `IDASolve` in `IDA_ONE_STEP` mode (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/VariableTimeStep/SolverIDA/DYNSolverIDA.cpp:227`, `:233`, `:336`, `:812`) |
| `SolverSIM` | Backward Euler, y' = (y - y_prev)/h (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/FixedTimeStep/SolverSIM/DYNSolverSIM.cpp:170`) | KINSOL Newton per step |
| `SolverTRAP` | Trapezoidal, y' = 2(y - y_prev)/h - y'_prev (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/FixedTimeStep/SolverTRAP/DYNSolverTRAP.cpp:154`) | KINSOL Newton per step |

- All use KLU: IDA at `templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/VariableTimeStep/SolverIDA/DYNSolverIDA.cpp:312`, KINSOL at `templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/AlgebraicSolvers/DYNSolverKINCommon.cpp:140`.
- IDA excludes algebraic variables from its error test (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/VariableTimeStep/SolverIDA/DYNSolverIDA.cpp:301`). Order may be 1-5; the documentation says all tests used 1 or 2 (`templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:1181`).
- "Fixed step" is nominal. On Newton failure the step is multiplied by `kReduceStep`, floored at `hMin`, then grown back to `hMax` (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/FixedTimeStep/DYNSolverCommonFixedTimeStep.cpp:386`, `:397-402`).
- Separate KINSOL problems restore algebraic variables after a mode change and initialize individual submodels (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/FixedTimeStep/DYNSolverCommonFixedTimeStep.cpp:479`, `templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/AlgebraicSolvers/DYNSolverKINSubModel.cpp:77`).

### Events, roots and mode changes

After a root change, `evalZMode` repeats `evalZ` then `evalG` until discrete values stop changing, then calls `evalMode` (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/Common/DYNSolverImpl.cpp:263-325`). It throws after 10 rounds (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/Common/DYNSolver.h:41`). Mode changes are ranked: differential, algebraic, algebraic with new Jacobian (`templib/dynawo-master/dynawo-master/dynawo/sources/Common/DYNEnumUtils.h:78-83`).

The solvers differ in event timing, which matters for trip order:

- **IDA** locates the root inside the step and stops there (`templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:1221-1222`).
- **SIM and TRAP** check roots only at the end of the step and do not redo it (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/FixedTimeStep/DYNSolverCommonFixedTimeStep.cpp:339`, `:404-411`). The event can be late by up to one step, with a documented default of 1 s (`templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:1005`, `:1065`).

### Protection automata

Limit-state trips are a real strength. Most follow one pattern: arm when a threshold is crossed, disarm on recovery, trip after a delay.

| Automaton | Source |
| --- | --- |
| Line and transformer overload, built into the network | `templib/dynawo-master/dynawo-master/dynawo/sources/Models/CPP/ModelNetwork/DYNModelCurrentLimits.cpp:86-98`, `:134-162` |
| Current-limit automaton | `templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Current/CurrentLimitAutomaton.mo:41-56` |
| Under-voltage generator trip | `templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Machines/Protections/UVA.mo:36-48` |
| Loss of synchronism (never disarms) | `templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Machines/Protections/LossOfSynchronismProtection.mo:33-42` |
| Distance protection, up to four zones | `templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Protections/BaseClasses/BaseDistanceProtectionLine.mo:46-110` |

The same folders hold under-frequency load shedding, voltage ride-through, over-voltage and speed protections (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Protections/UFLS10Steps.mo`, `templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Machines/Protections/SpeedProtection.mo`). After a line opens, the network rebuilds its admittance matrix and connected components (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/CPP/ModelNetwork/DYNModelNetwork.cpp:1064-1068`). Deterministic cascades therefore emerge from the physics and the relays.

### Related tools

| Name | Status in this repository |
| --- | --- |
| DynaFlow (steady state by simplified time simulation), DynaWaltz, DynaSwing | Model and solver configurations, with examples in `templib/dynawo-master/dynawo-master/examples/` |
| DySym (short circuit) | Described as at a research stage (`templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:111`); no file name contains "dysym" except a logo |
| DynaFlow-launcher | Separate repository (`templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:96`) |
| dynawo-algorithms: contingency analysis, voltage margin, critical clearing time | Separate repository (`templib/dynawo-master/dynawo-master/documentation/introduction/introduction.tex:57`) |

## Mathematical model

The system is an implicit hybrid DAE, F(y, y', z, t) = 0, with continuous y and discrete z (`templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:771-775`). Modes change the form of F.

- **Differential states:** rotor angle and speed, rotor fluxes, controller states, restorative loads. The synchronous machine uses `der(theta) = (omega - omegaRef)*omegaNom` and `2H der(omega) = cm - ce - D(omega - omegaRef)` (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Machines/OmegaRef/BaseClasses/BaseGeneratorSynchronous.mo:160-161`).
- **Algebraic states:** network voltages and currents; buses enforce Kirchhoff's current law (`templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:290`). The default network is phasor. Line dynamics are optional through `line_isDynamic` (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/CPP/ModelNetwork/DYNModelLine.cpp:1353`).
- **Discrete states:** breaker positions, tap positions, relay timers, running flags.
- **Frequency reference:** an inertia-weighted mean speed per connected component (`templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:230-234`).
- **Inputs:** set points, event times and tables. They are deterministic functions of time.

There is no energy function or Hamiltonian. Case-insensitive searches for `hamiltonian`, `energy function`, `lyapunov` and `transient energy` in `.cpp`, `.h` and `.mo` files under `templib/dynawo-master/dynawo-master/dynawo/sources` returned nothing; `kinetic energy` appears only in descriptions of H.

## Inputs and outputs

| File | Content |
| --- | --- |
| `.jobs` | Solver, network, models, start/stop time, outputs; example `templib/dynawo-master/dynawo-master/examples/DynaWaltz/IEEE14/IEEE14_GeneratorDisconnections/IEEE14.jobs:15-31` |
| `.iidm` / `.xiidm` | Static grid, limits and the load-flow solution used for initialization (`templib/dynawo-master/dynawo-master/documentation/configuringDynawo/DynawoInputFiles.tex:144-146`) |
| `.dyd` | Dynamic models and connections (`templib/dynawo-master/dynawo-master/documentation/configuringDynawo/DynawoInputFiles.tex:151`) |
| `.par` | Typed parameter sets for models and solver (`:168` in the same file) |
| `.crv`, `.fsv` | Variables to record over time, or at the end only (`:193`, `:202`) |
| `.crt` | Voltage, power and current criteria, checked during the run or at the end (`:211-228`) |

Outputs listed in the documentation: timeline, constraints, curves (CSV, XML, HDF5), final state values, final IIDM, a binary state dump, lost equipment, linearized matrices and logs (`templib/dynawo-master/dynawo-master/documentation/configuringDynawo/DynawoInputFiles.tex:77-89`, `:475`).

Traps when exchanging data:

- **50 Hz is hard-coded.** Modelica has `final constant fNom = 50` (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/SystemBase.mo:21`) and C++ has `FNOM = 50.` (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNModelConstants.h:26`). A US/Canada 60 Hz study needs both changed and every model rebuilt. Otherwise rotor-angle and flux dynamics use the wrong base.
- **Power base is 100 MVA** (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNModelConstants.h:28`); machine quantities may use the machine rating instead.
- **IIDM uses physical units.** The line model converts with vNom^2/Sbase and from amperes (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/CPP/ModelNetwork/DYNModelLine.cpp:75-78`), and bus angles from degrees (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/CPP/ModelNetwork/DYNModelBus.cpp:32`).
- **Identifiers are strings**, e.g. `_BUS___10_TN`, not integer bus numbers. `staticId` links a dynamic model to an IIDM component (`templib/dynawo-master/dynawo-master/examples/DynaWaltz/IEEE14/IEEE14_GeneratorDisconnections/IEEE14.dyd:15`).
- **Limits carry durations.** A limit whose duration is the maximum integer is permanent and never trips (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/CPP/ModelNetwork/DYNModelCurrentLimits.cpp:76-81`).

## Randomness, Markov states and time-varying parameters

- **Random numbers: none found.** Searches for `rand(`, `srand`, `random`, `mt19937`, `normal_distribution`, `monte carlo`, `stochastic`, `markov`, `poisson`, `weibull`, `brownian`, `wiener` and `probabilit` in C++, Modelica, Python, XSD and C files under `templib/dynawo-master/dynawo-master/dynawo/sources` matched only a comment in a timeline test.
- **Outage or aging models: none found.** Searches for `degradation`, `ageing`, `aging`, `failure rate`, `hazard`, `MTTR`, `MTBF`, `forced outage`, `weather` and `fragility` in C++ and Modelica files there found no such model. Temperature appears only in turbine governors.
- **Scheduled events:** fire when `time >= tEvent` (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Events/Event/EventEquations.mo:38`). Faults run from `tBegin` to `tEnd` (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Events/NodeFault.mo:36-42`).
- **Time profiles:** `CombiTimeTable` reads a table from file (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Basics/CombiTimeTable.mo:28-33`). Externally sampled paths of Y could enter this way.
- **External logic:** `GenericAutomaton` calls an external C function at a sampling interval (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Generic/GenericAutomaton.mo:37-41`). This is the cleanest hook for an outside Markov or hazard model.
- **Interactive actions:** the experimental mode applies parameter changes received while running (`templib/dynawo-master/dynawo-master/dynawo/sources/Simulation/DYNSimulationRT.cpp:362`).

Tap positions and breakers are discrete states, but their transitions are deterministic. They are not Markov chains with probabilities.

## Parallelism and performance design

- **One simulation is serial.** Submodels are evaluated in a plain loop (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNModelMulti.cpp:363-366`) and SUNDIALS uses serial vectors (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/Common/DYNSolverImpl.cpp:132`). Outside tests, `std::thread` appears only in the real-time input code (`templib/dynawo-master/dynawo-master/dynawo/sources/RT/Engine/DYNInputDispatcherAsync.cpp:55`, `templib/dynawo-master/dynawo-master/dynawo/sources/RT/IO/DYNZmqInputChannel.cpp:50`).
- **Parallel cases are separate processes.** The non-regression runner uses a Python process pool (`templib/dynawo-master/dynawo-master/nrt/nrt.py:180`). Mutexes around library loading suggest that several simulations per process were considered (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNSubModelFactory.h:151`).
- **No explicit SIMD or GPU code.** Searches for AVX intrinsics, `immintrin`, `cuda`, `opencl`, `fopenmp`, `march=`, `mavx` and `arch:AVX` in C++ and CMake files under `templib/dynawo-master/dynawo-master/dynawo` found none.
- **Model code is compiled `-O3` on GCC 10 and later** (`templib/dynawo-master/dynawo-master/dynawo/sources/ModelicaCompiler/compileCppModelicaModelInDynamicLib.cmake.in:58-59`).
- **Automatic differentiation is dense per submodel.** Each evaluation allocates a (2n x n) array and an Adept stack (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/ModelManager/DYNModelManager.cpp:322-327`). That is reasonable for small models and costly for large assembled ones.
- **Work avoidance is well developed:** the Jacobian is reused across steps (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/FixedTimeStep/DYNSolverCommonFixedTimeStep.cpp:322-328`), Newton is skipped when the initial guess already satisfies it (`:306-308`), and discrete variables are classed as "silent" to avoid needless re-evaluation (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/Common/DYNSolverImpl.cpp:277-295`).

### Build and Windows

- Windows is supported: pre-built binaries, and source builds on Visual Studio 2022 (`templib/dynawo-master/dynawo-master/README.md:105`, `:165`). Running the supplied models needs nothing extra; adding models needs Visual Studio, CMake and Python (`templib/dynawo-master/dynawo-master/README.md:128-132`).
- Source builds need short install paths (`templib/dynawo-master/dynawo-master/README.md:288`). Windows CI builds only a subset of models and runs three jobs (`templib/dynawo-master/dynawo-master/.github/workflows/ci.yml:236-256`).

| Dependency | Version | License as stated in the README |
| --- | --- | --- |
| OpenModelica | 1.24.5 | GPL-3.0 or OSMC-PL 1.2 (`templib/dynawo-master/dynawo-master/README.md:400`) |
| Modelica Standard Library | 4.1.0 | BSD-3-Clause (`:401`) |
| SUNDIALS | 6.3.0 | BSD-3-Clause (`:402`) |
| SuiteSparse / KLU | 5.10.1 | LGPL-2.1+ (`:403`) |
| Adept | 2.1.1 | Apache-2.0 (`:404`) |
| Xerces-C++ / libxml2 | 3.2.2 / 2.9.4 | Apache-2.0 / MIT (`:405-406`) |
| PowSyBl iidm4cpp | 1.5.1 | MPL-2.0 (`:407`) |
| HDF5 (optional) | 1.12.2 | BSD-style (`:410`) |

Boost, zlib and libarchive are also fetched (`templib/dynawo-master/dynawo-master/dynawo/3rdParty/CMakeLists.txt:73`, `:83`, `:129`). ZeroMQ is optional and needed for interactive channels (`templib/dynawo-master/dynawo-master/dynawo/CMakeLists.txt:312-316`).

## Interoperability

Dynawo reads and writes IIDM through PowSyBl's C++ library. A search of its C++, Modelica, TeX, Markdown and Python files for `matpower`, `pandapower`, `pypsa`, `psse`, `powerfactory`, `opendss`, `andes`, `cgmes` and `fmi` found no converter or FMU export.

| Templib tool | Link |
| --- | --- |
| SUNDIALS | Direct dependency, pinned to 6.3.0 (`templib/dynawo-master/dynawo-master/dynawo/3rdParty/CMakeLists.txt:159`) |
| pandapower | Imports `.xiidm` files through pypowsybl (`templib/pandapower-develop/pandapower-develop/pandapower/converter/pypowsybl/from_pypowsybl.py:16`, `:28`). One direction, static data only |
| MATPOWER | No direct link. PowSyBl can import MATPOWER cases (general knowledge, not verified) |
| ANDES, PowerSimulationsDynamics.jl | None found. Compare by rebuilding the same case by hand |
| PRAS, PyPSA, OpenDSS | None found |

## Limitations for this project

| Limitation | Evidence | Consequence for P(X\|Y) |
| --- | --- | --- |
| No random sampling or joint failure model | Search above; events are fixed times (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Events/Event/EventEquations.mo:38`) | One run gives one deterministic trajectory. Dependence between failures given Y must come from outside |
| No exogenous SDEs | Time tables only (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Electrical/Controls/Basics/CombiTimeTable.mo:28-33`) | Weather, fuel and price paths must be sampled and written to files per scenario |
| No stochastic Markov, hazard or degradation states | Search above | Component condition can only be fixed as parameters before a run, or supplied by external code |
| No Hamiltonian or energy function | Search above | Stored energy must be computed from exported speeds and parameters |
| Trips are deterministic, with no relay failure or hidden-failure probability | `templib/dynawo-master/dynawo-master/dynawo/sources/Models/CPP/ModelNetwork/DYNModelCurrentLimits.cpp:152-157` | Gives X for one realization, not trip uncertainty |
| SIM and TRAP detect events at step end | `templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:1005` | Trip order in a fast cascade can depend on step size; IDA avoids this at higher cost |
| Backward Euler can report a stable result for an unstable system | `templib/dynawo-master/dynawo-master/documentation/functionalDoc/functionalDoc.tex:924` | SIM could bias instability probability low |
| No importance sampling or splitting | Search above found no sampling code | Rare joint failures need an external driver. State dumps could support restarts |
| No scenario batching; full setup per job | `templib/dynawo-master/dynawo-master/dynawo/sources/Simulation/DYNSimulationLauncher.cpp:85-101` | XML parsing, model building and initialization are repeated for every sample |
| A failing job stops the remaining jobs in the file | Rethrown at `templib/dynawo-master/dynawo-master/dynawo/sources/Simulation/DYNSimulationLauncher.cpp:122-130` | Divergent samples, often the interesting ones, need separate processes and explicit classification |
| 50 Hz hard-coded | `templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNModelConstants.h:26` | Not usable unmodified for North American dynamics |
| No AVX2/AVX-512 scenario lanes, GPU or browser path | Search above; also no `emscripten` or `wasm` in its build files | On Alder Lake or EPYC it scales only by running more processes. WebGL can only display exported results |
| Heavy toolchain with mixed licenses | `templib/dynawo-master/dynawo-master/README.md:400-410` | Awkward to embed. MPL-2.0 itself permits a larger work under other terms (`templib/dynawo-master/dynawo-master/LICENSE.txt:185-187`) |

## What to borrow

MPL-2.0 is file-level copyleft: modified Dynawo files stay under MPL, while separate files may use other terms. To keep our code free of that obligation, reimplement ideas and do not copy code.

- **Model/solver contract** `F, G, Z, Mode, Jt` (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNModel.h:74-154`). It maps well to batched kernels: G becomes a SIMD compare mask, Z a masked update.
- **Arm, disarm, delay, trip** as a limit-state primitive, with a duration per limit (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/CPP/ModelNetwork/DYNModelCurrentLimits.cpp:86-162`). It needs one timer and two masks per limit and scenario.
- **Bounded event propagation** with an explicit failure after a set number of rounds (`templib/dynawo-master/dynawo-master/dynawo/sources/Solvers/Common/DYNSolverImpl.cpp:272-299`).
- **Ranked mode changes**, so that only topology-type changes trigger refactorization (`templib/dynawo-master/dynawo-master/dynawo/sources/Common/DYNEnumUtils.h:78-83`).
- **Two solver tiers**: a cheap damped solver for long horizons and an accurate event-locating solver for flagged cases.
- **Timeline format** of time, component and event (`templib/dynawo-master/dynawo-master/examples/DynaWaltz/IEEE14/IEEE14_GeneratorDisconnections/reference/outputs/timeLine/timeline.log`) as a compact cascade record.
- **Test cases with stored reference outputs:** IEEE14 generator loss, WSCC9 fault and Nordic (`templib/dynawo-master/dynawo-master/examples/DynaWaltz/`, `templib/dynawo-master/dynawo-master/examples/DynaSwing/`), and the Modelica "Reliability and voltage stability test system" (`templib/dynawo-master/dynawo-master/dynawo/sources/Models/Modelica/Dynawo/Examples/RVS/package.mo:16`).

## Use as an offline reference

| Quantity in our engine | Check |
| --- | --- |
| Overload trip time and order | Same IIDM limits and durations; compare our trip log with the timeline. Use IDA, not SIM |
| Post-fault angle and speed | WSCC9: fault from 1 s to 1.1 s, IDA order 2 (`templib/dynawo-master/dynawo-master/examples/DynaSwing/WSCC9/WSCC9_Fault/WSCC9.par:201-202`, `templib/dynawo-master/dynawo-master/examples/DynaSwing/WSCC9/WSCC9_Fault/WSCC9.jobs:16`) |
| Kinetic energy | Export `omegaPu` per machine and compute the sum of H * SNom * omega^2. By the swing equation above, its rate is mechanical minus electrical power, less the damping term |
| Small-signal stability | Export dF/dy and dF/dy' (`templib/dynawo-master/dynawo-master/dynawo/sources/Modeler/Common/DYNModelMulti.cpp:1352-1367`) and compare generalized eigenvalues |
| Steady state after a trip | DynaFlow examples against our post-contingency AC solution |
| Conditional check of P(X\|Y) | Draw a small stratified sample of scenarios, run each as its own process, and compare the X bitsets. This tests g_i, not the probability model |

Existing reference outputs can be compared without installing Dynawo. Run such checks at 50 Hz first, so that a mismatch points to the model rather than to a modified Dynawo build.

## Unverified

- Nothing was built or run. No speed, accuracy or scaling figure was measured, and none is quoted.
- dynawo-algorithms and DynaFlow-launcher are not in templib, so their parallel and contingency features were not examined.
- Whether several `Simulation` objects can run safely in one process was not established.
- Whether changing both 50 Hz constants is enough was not tested. Some controller parameters may also assume 50 Hz.
- Dependency licenses are quoted from the README, not checked against each project.
- The README and the CMake version disagree (1.8.0 and 2.0.0); the exact upstream commit is unknown.
- The binary dump was read in code only. Its portability between builds is unknown.
