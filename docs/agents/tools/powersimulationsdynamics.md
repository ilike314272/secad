# PowerSimulationsDynamics.jl

PowerSimulationsDynamics.jl (PSID) is a Julia package for deterministic time-domain simulation and small-signal analysis of balanced power systems with synchronous machines and inverters. The templib copy is version 0.16.2 (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/Project.toml:4`) and allows Julia `^1.6` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/Project.toml:43`). The license is BSD 3-Clause, copyright Alliance for Sustainable Energy, LLC and The Regents of the University of California (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/LICENSE:1`, `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/LICENSE:3`). It is one layer of the Sienna stack: data structures, parsers, power flow and Ybus construction live in other packages that are not in templib (see Interoperability).

Findings marked "by reading" are code-reading conclusions; nothing was built or run.

## How it works

### Run path

```
PowerSystems.System (PSS/E raw+dyr, JSON, or built in Julia)
  -> Simulation(Model, sys, folder, tspan, perturbations)
       SimulationInputs : wrap devices, Float32 Ybus, mass matrix, delays
       power flow -> per-component initialization -> ForwardDiff Jacobian
       -> NLsolve refinement -> one callback per perturbation -> SciML problem
  -> execute!(sim, solver)   solver comes from Sundials / OrdinaryDiffEq / DelayDiffEq
  -> read_results(sim)       SimulationResults + get_*_series accessors
  -> small_signal_analysis(sim)   (needs only the built simulation)
```

1. **Construct.** `Simulation` deep-copies the system (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:174`); `Simulation!` uses and modifies the caller's system (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:109`). Both call `build!`, whose steps are in `_build!` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:412`).
2. **Inputs.** `SimulationInputs` holds device wrappers, branch wrappers, index ranges, the rectangular Ybus, the mass matrix and delays (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_inputs.jl:1`). `DynamicWrapper` stores each device's connection status, reference setpoints and state indices (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/device_wrapper.jl:33`).
3. **Initialize.** A trust-region AC power flow from PowerFlows.jl gives bus voltages (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_initialization.jl:14`), then static injectors, dynamic injectors and dynamic branches are initialized in turn (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_initialization.jl:160`). `refine_initial_condition!` solves the whole system with NLsolve, trying trust region then Newton at tolerance 1e-9 and then 1e-6 (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/nlsolve_wrapper.jl:167`, `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/definitions.jl:127`).
4. **Perturbations.** Each becomes a SciML `DiscreteCallback` that fires when `t` equals its preset time (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:326`).
5. **Execute.** `_execute!` calls `SciMLBase.solve` with those callbacks and stop times (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:535`). Exceptions are caught and turned into a `SIMULATION_FAILED` status (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:580`), so a caller must check the returned status.

### ResidualModel vs MassMatrixModel

Both share the same device equations and the same state vector.

| | `ResidualModel` | `MassMatrixModel` |
| --- | --- | --- |
| Form | `r = f(x) - M dx/dt` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/system.jl:100`) | `M dx/dt = f(x)` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/system.jl:272`) |
| SciML problem | `DAEProblem` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:341`) | `ODEProblem` with mass matrix (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:364`), or `DDEProblem` with delays (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:394`) |
| Documented solver | Sundials `IDA()` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/docs/src/execute.md:20`) | `Rodas4()` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/docs/src/execute.md:40`) |
| Default Jacobian storage | Sparse, pattern sampled (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/jacobian.jl:132`) | Dense, `sparse_retrieve_loop = 0` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/jacobian.jl:92`) |
| Delays | Error (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/system.jl:20`) | Supported |

### Solvers and how SUNDIALS is reached

PSID ships no integrator. Its runtime dependencies include `SciMLBase`, `ForwardDiff` and `NLsolve`, but neither Sundials nor OrdinaryDiffEq (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/Project.toml:6`). The user loads a solver package and passes an algorithm object to `execute!`.

The SUNDIALS path is: PSID `DAEProblem` -> `SciMLBase.solve` -> Sundials.jl -> IDA. Sundials.jl appears only in the test and docs environments (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/test/Project.toml:19`, `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/docs/Project.toml:16`). The tests exercise IDA with the Dense, LapackDense and KLU linear solvers; GMRES and the other Krylov options are commented out (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/test/test_sundials.jl:17`). Sundials.jl normally uses its own prebuilt binary, not `templib/sundials-main` (general knowledge, not verified).

### Jacobians and small-signal analysis

- The state Jacobian comes from `ForwardDiff.jacobian!` with a cached chunk configuration (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/jacobian.jl:97`, `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/jacobian.jl:100`). There is no column colouring, so all state directions are seeded even when storage is sparse.
- The sparsity pattern is found by evaluating the Jacobian at `x0 + randn(n)` a few times (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/jacobian.jl:145`). An entry that is zero at every sample, such as one behind an inactive limiter, could be missed (by reading).
- Small-signal analysis reduces `J = fx - fy * inv(gy) * gx`, scaled by the inverse mass (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/small_signal.jl:104`), then runs a dense eigendecomposition (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/small_signal.jl:109`). It returns eigenvalues, damping, participation factors and a stability flag (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/small_signal.jl:2`).
- The project's docs say validation of small-signal results is still in progress (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/docs/src/small.md:10`).

## Mathematical model

The system is a semi-explicit DAE in the network's real-imaginary (RI) frame:

```
M dx/dt = f(x, v, refs, t)
0       = i(x, v) - Y v        (M > 0 at buses with dynamic-line shunts)
```

**State vector order:** real bus voltages, imaginary bus voltages, dynamic-branch states, then injector states (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_inputs.jl:38`, `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/system.jl:245`). Bus voltages are algebraic by default (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_inputs.jl:328`). With dynamic lines, buses that have positive line shunts get voltage dynamics (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_inputs.jl:391`).

**Network.** Static branches use Ybus. Dynamic lines add two series-current states (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/dynline_model.jl:20`). This is a balanced dq representation; no unbalanced or phase-by-phase network model was seen in the network files read.

**Frequency reference.** `ReferenceBus` (default) uses the frequency state of a device at the slack bus; `ConstantFrequency` fixes 1.0 pu. A `Source` at the slack bus forces constant frequency (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/frequency_reference.jl:83`).

### Generators

A `DynamicGenerator` is assembled from machine, shaft, AVR, governor and PSS. The table counts machine states only.

| Machine | States | Evidence |
| --- | --- | --- |
| `BaseMachine` | none | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/machine_models.jl:19` |
| `OneDOneQMachine` | eq', ed' | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/machine_models.jl:81` |
| `SauerPaiMachine` | 6: stator fluxes, eq', ed', two subtransient fluxes | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/machine_models.jl:151` |
| `MarconatoMachine`, `AndersonFouadMachine` | 6: stator fluxes, eq', ed', eq'', ed'' | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/machine_models.jl:243`, `:420` |
| `SimpleMarconatoMachine`, `SimpleAFMachine` | 4: eq', ed', eq'', ed'' | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/machine_models.jl:332`, `:503` |
| `RoundRotorQuadratic/Exponential` (GENROU/GENROE) | 4 | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/machine_models.jl:587` |
| `SalientPoleQuadratic/Exponential` (GENSAL/GENSAE) | 3 | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/machine_models.jl:681` |
| `FullMachine` / `SimpleFullMachine` | 5 / 3 fluxes | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/machine_models.jl:853`, `:937` |

- `SingleMass` shaft: `d(delta)/dt = 2*pi*f0*(w - w_sys)` and `dw/dt = (Tm - Te - D*(w-1)/w)/(2H)` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/shaft_models.jl:36`). `FiveMassShaft` has 10 states (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/shaft_models.jl:94`).
- Governors include TGSimple, TGTypeI, TGTypeII, SteamTurbineGov1, GasTG, HydroTurbineGov, DEGOV, DEGOV1, PIDGOV and WPIDHY (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/tg_models.jl:96` onward). AVR and PSS equations are in `avr_models.jl` and `pss_models.jl` in the same folder.

### Inverters

A `DynamicInverter` combines DC source, frequency estimator, outer control, inner control, converter, filter and an optional current limiter.

| Component | Models and states | Evidence |
| --- | --- | --- |
| DC source | `FixedDCSource` only; constant voltage, no state | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/inverter_models/DCside_models.jl:29` |
| PLL | `KauraPLL` 4, `ReducedOrderPLL` 3, `FixedFrequency` | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/inverter_models/frequency_estimator_models.jl:44`, `:112`, `:144` |
| Outer control | Virtual inertia (theta, omega, qm); droop (theta, pm, qm); virtual oscillator (theta, E); PI (4) | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/inverter_models/outer_control_models.jl:603`, `:691`, `:783`, `:883` |
| Generic renewable outer control | Active/Reactive `RenewableControllerAB` | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/inverter_models/outer_control_models.jl:947` |
| Inner control | `VoltageModeControl` 6; `CurrentModeControl` 2; `RECurrentControlB` | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/inverter_models/inner_control_models.jl:217`, `:456`, `:490` |
| Converter | `AverageConverter`; renewable type A current or voltage source (3) | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/inverter_models/converter_models.jl:14`, `:96`, `:229` |
| Filter | `LCLFilter` 6 (converter current, capacitor voltage, grid current); `RLFilter` | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/inverter_models/filter_models.jl:80`, `:126` |
| Current limiter | Instantaneous, magnitude, saturation, hybrid | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/inverter_models/output_current_limiter_models.jl:10` |

### Other injectors

Induction motors (two types), CSVGN1 static shunt compensator, a 12-state active constant-power load, aggregate DER (DERA) and a periodic source (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/device.jl:682`, `:766`, `:863`, `:959`, `:1119`, `:235`). Static loads are ZIP or exponential (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/load_models.jl:4`).

### Inputs versus states

Inputs are the setpoints `V_ref`, `w_ref`, `P_ref`, `Q_ref` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/definitions.jl:137`), load parameters, Ybus entries and device parameters. Setpoints are piecewise constant, changed only by perturbations. Weather, ambient temperature, fuel and price do not appear.

### Delays

Only constant delays are supported (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/docs/src/time_delays.md:19`). `get_delays` registers a delay only for `DEGOV` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/device_wrapper.jl:24`). `DEGOV1` also evaluates a delayed state (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/generator_models/tg_models.jl:536`) but is not registered, so a nonzero `Td` would reach a history function that is `nothing` and fail (by reading). Delayed systems cannot use small-signal analysis (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/small_signal.jl:206`).

### Energy or Hamiltonian function

None exists. A case-insensitive search for `hamilton`, `lyapunov`, `energy`, `passiv`, `critical clearing` and `CCT` in `src`, `docs/src`, `README.md` and `test` found only device names, data types and prose, and no energy, storage or Lyapunov function.

## Inputs and outputs

**Input.** The only system input is a `PowerSystems.System`. PSS/E `.raw`/`.dyr` pairs are loaded by `PSY.System(raw, dyr)` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/docs/src/code_base_developer_guide/adding_a_model.md:309`), and serialized JSON systems are also used (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/test/performance/performance_test.jl:15`). Both parsers are in PowerSystems.jl.

**Output.** `SimulationResults` holds the state index map, bus lookup, system, time log, raw SciML solution and setpoints (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_results.jl:8`). Accessors return time series for states, bus voltages, device currents and powers, field quantities, torque, frequency and branch flows (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/PowerSimulationsDynamics.jl:34`). No results exporter was found: a search of `src` for `csv`, `hdf5`, `json` and `export_results` found only `to_json` calls that save the system (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:133`).

**Traps when exchanging data**

- **Bus ids.** Bus numbers map to dense indices through `lookup`; use the number in accessors, not the array position (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_inputs.jl:178`).
- **Units.** Construction switches the system to `DEVICE_BASE` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:37`), while network currents are on the system base (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/device.jl:1073`).
- **dq frames.** Machines and inverters use different dq conventions (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/docs/src/reference_frames.md:1`). At zero angle a machine has `vq = 1`; an inverter has `vd = 1`.
- **Ybus precision.** The rectangular Ybus is `Float32`, though states are `Float64` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_inputs.jl:12`). Expect single-precision parameter rounding when comparing with Float64 tools.
- **Load model.** Initialization treats all ZIP load as constant power in the power flow (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/utils/pf_utils.jl:26`).
- **Post-event consistency.** The solve uses `NoInit` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:543`), so PSID itself asks for no algebraic re-initialization at start.

## Randomness, Markov states and time-varying parameters

| Item | What exists |
| --- | --- |
| RNG | Only `randn` offsets for Jacobian sparsity detection, and the default RNG state is restored afterwards (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/jacobian.jl:147`) |
| SDE support | None. No `SDEProblem`, noise function or Wiener process. `:save_noise`, `:seed` and `:trajectories` are only names in the list of solver keywords passed through (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/definitions.jl:198`) |
| Outage model, Markov state, degradation | None |
| Time-series profiles | None. Only a deterministic sinusoidal source, `PeriodicVariableSource` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/device.jl:226`) |
| Events | Deterministic, at preset times |

Searches behind the absence claims (case-insensitive, in `src`, `docs/src`, `README.md`, `test`): `rand(`, `randn`, `stochas`, `SDE`, `noise`, `wiener`, `brown`, `ornstein`, `markov`, `monte`, `probab`, `weibull`, `degrad`, `outage`, `seed`. "Outage" occurs only in test descriptions of a scheduled line trip. A search for `time_series` and `forecast` in `src` and `docs/src` found no input profiles.

**Perturbation types** (all in `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/perturbations.jl`)

| Type | Line | Effect |
| --- | --- | --- |
| `BranchTrip` | 20 | Subtracts the branch from Ybus; dynamic branches rejected (line 55) |
| `BranchImpedanceChange` | 44 | Adds a multiple of the branch admittance |
| `NetworkSwitch` | 345 | Replaces Ybus; used for faults and clearing |
| `ControlReferenceChange` | 397 | Steps a setpoint |
| `SourceBusVoltageChange` | 497 | Steps source voltage or angle |
| `GeneratorTrip` | 532 | Zeroes device states and sets connection status to 0 |
| `LoadChange`, `LoadTrip` | 571, 728 | Changes or removes load terms |
| `PerturbState` | 831 | Adds a value to one state |

**Semantics to check before relying on them (by reading)**

- `BranchImpedanceChange` with multiplier 2 adds one more copy of the branch admittance (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/perturbations.jl:89`), which halves the impedance. The docs describe the result as two circuits (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/docs/src/perturbations.md:133`). Multiplier 0.5 also raises admittance, to 1.5 times. No test uses this type.
- A `TapTransformer` trip has the opposite off-diagonal sign from the line version: it appears to double the mutual admittance instead of removing it (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/perturbations.jl:249` versus `:169`). `PhaseShiftingTransformer` has the same pattern (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/perturbations.jl:296`). The docstring claims support only for `Line` and `Transformer2W`.
- Tripping the generator that supplies the frequency reference zeroes its speed state (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/perturbations.jl:547`), and the global frequency is read from that state (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/global_variables.jl:8`). System frequency would then read 0.
- `PeriodicVariableSource` uses the angle frequencies for its voltage terms as well (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/device.jl:240`). The time gradient given to mass-matrix solvers is always zero (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:371`), although this device depends on `t`.

## Parallelism and performance design

- **No parallel execution in the package.** A search of `src` for `@threads`, `Threads.`, `Distributed`, `pmap`, `@simd`, `@turbo`, `LoopVectorization`, `CUDA`, `KernelAbstractions`, `EnsembleProblem` and `StaticArrays` found nothing. Devices are evaluated in a serial loop (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/system.jl:252`).
- **Dispatch.** Device equations specialize by type, but the wrapper container is an untyped `Vector`, which the source flags with a TODO (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_inputs.jl:164`). The device loop therefore uses dynamic dispatch.
- **Allocation.** Work vectors are cached for both `Float64` and dual numbers (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/caches.jl:7`). Allocations remain in the hot path: `ybus .+ total_shunts` in each network evaluation (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/network_model.jl:8`), 2x2 rotation matrices (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/ref_transformations.jl:3`) and `zeros(n)` in each Jacobian call (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/jacobian.jl:100`).
- **Scaling.** A dense Jacobian is the default for `MassMatrixModel`, and the docs recommend `IDA()` for larger systems (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/docs/src/models.md:27`).
- **Shared state.** Callbacks mutate the inputs object (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/perturbations.jl:473`), each run writes a log file in its folder (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:211`), and the build timer is a module-level constant (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/definitions.jl:226`). Concurrent scenarios need separate `Simulation` objects and folders. Separate processes are the safest choice.
- **Re-running.** Executing a finalized simulation rebuilds it, including power flow and initialization (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:501`).
- **Benchmarks.** A script times a WECC 240-bus case with both formulations (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/test/performance/performance_test.jl:15`). It stores no results in the source, so no timings are given here.

## Interoperability

### What lives outside templib

PSID cannot be loaded from templib alone. No PowerSystems.jl directory was found there.

| Package (compat) | Provides |
| --- | --- |
| PowerSystems.jl (5) | `System`, every device and parameter struct, state names and counts (`PSY.get_states`, `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/device_wrapper.jl:131`), units, PSS/E parsers, JSON |
| PowerFlows.jl (^0.16) | Initial AC power flow (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/utils/pf_utils.jl:28`) |
| PowerNetworkMatrices.jl (^0.20) | Ybus and subnetwork detection (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_inputs.jl:300`) |
| InfrastructureSystems.jl (3) | Logging, assertions, exceptions |
| PowerSystemCaseBuilder.jl | Ready-made cases for tests and tutorials |

So PSID holds the differential equations, while model parameters, defaults and state declarations belong to PowerSystems.jl. Compat bounds are in `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/Project.toml:25`.

### Links to the other templib tools

| Tool | Link |
| --- | --- |
| SUNDIALS | Direct at run time through Sundials.jl and IDA |
| ANDES | No converter. Both read PSS/E raw/dyr (`templib/andes-master/andes-master/andes/io/__init__.py:27`). PSID's tests compare eigenvalues of an 11-bus Kundur case against stored ANDES output (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/test/test_case_eigs.jl:14`) |
| MATPOWER | No converter in PSID. MATPOWER can import PSS/E raw with `psse2mpc` (`templib/matpower-master/matpower-master/lib/psse2mpc.m`), so raw is a shared static format |
| pandapower, PyPSA, Dynawo, OpenDSS, PRAS | No reference in PSID's source, docs or tests |

Search terms: `andes`, `matpower`, `dynawo`, `pandapower`, `pypsa`, `PRAS`, `opendss` in `src`, `docs/src`, `test` and `scripts`. A search of the other tools' Julia, TOML, Python and Markdown files for `PowerSystems`, `Sienna` and `PowerSimulationsDynamics` found no link back.

PSS/E raw/dyr is the practical bridge. Model coverage on each side must be checked record by record. A common check should first match power flow, then eigenvalues, then trajectories.

## Limitations for this project

| Limitation | Evidence | Consequence for P(X\|Y) |
| --- | --- | --- |
| No joint failure model | No outage or probability code (search above) | Dependence of failures given Y must come entirely from outside; PSID returns one trajectory per fully specified scenario |
| No exogenous SDEs or profiles | Setpoints change only at preset events; only a periodic source varies in time | Y would have to be discretized into many step events, or added as new models |
| No Markov or degradation states | Search above; outages are scheduled, with no reconnection perturbation in the list | Component state and aging must be sampled first, then passed as parameters and topology |
| No energy or Hamiltonian function | Search above | Stored energy must be computed from trajectories by our code; PSID cannot validate it directly |
| No limit-state trips | Callbacks fire on time only (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:326`); no `ContinuousCallback` in `src`; DERA voltage and frequency tripping is "not yet implemented" (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/device_wrapper.jl:189`) | `g_i(X,Y) <= 0` cannot trigger an outage, so endogenous cascades do not occur without custom callbacks |
| No islanding support | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/perturbations.jl:12`; `NetworkSwitch` rejects a split network (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/perturbations.jl:354`) | Severe cascade end states, which matter most in the tail, are out of scope |
| No thermal or protection layer | Search of `src` for `relay`, `protection`, `overcurrent`, `thermal`, `shedding`, `UFLS` found no such model | Minutes-to-hours limit states need separate equations |
| No rare-event sampling | No Monte Carlo code (search above) | Importance sampling, splitting and weights must be external |
| No scenario batching | One system per `Simulation`; serial device loop; rebuild on re-run | Very many scenarios pay repeated setup cost; suited to a small flagged subset |
| State Jacobian only | Dual numbers are seeded on `x` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/jacobian.jl:96`); setpoints are stored as `Float64` (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/device_wrapper.jl:40`) | Parameter gradients for FORM or variance propagation are not available from this API |
| Not designed for the target hardware | No explicit SIMD, GPU or structure-of-arrays code; Julia runtime required | AVX2 and AVX-512 use depends on the compiler and solver libraries; no browser or WebGL path was found |
| Missing pieces in templib | PowerSystems.jl, PowerFlows.jl and PowerNetworkMatrices.jl absent | Needs a pinned external Julia environment even for reference runs |

**Strengths, for balance.** Inverter modeling is detailed and modular, the same equations serve two solver families, Jacobians are exact for the active model branch, dynamic lines are available, and results are tested against PSS/E, PSCAD, PSAT and ANDES data. The BSD license is not an obstacle. The gaps above are mostly matters of scope: PSID is a deterministic dynamics simulator, not a risk engine.

A custom SciML callback could add state-dependent trips, because `sim.callbacks` is an ordinary vector (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation.jl:10`). That is an extension we would write, not an existing feature.

## What to borrow

BSD 3-Clause permits copying and adaptation if the copyright notice, conditions and disclaimer are kept, and contributor names are not used for endorsement (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/LICENSE:6`).

| Idea | Source |
| --- | --- |
| One `f(x)` with two thin wrappers (residual and mass matrix) | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/system.jl` |
| Component assembly through typed ports and shared inner variables | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/ports.jl`, `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/device.jl:18` |
| Initialization order: power flow, component back-solve, full refinement | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/simulation_initialization.jl`, `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/initialization/` |
| In-place local Ybus update for a branch outage | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/perturbations.jl:111` |
| Control blocks with anti-windup rules, useful as branchless SIMD masks | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/common_controls.jl:90`, `:1566` |
| Jacobian reduction and participation factors | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/base/small_signal.jl:71`, `:140` |
| Virtual inertia, droop and virtual-oscillator equations | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/inverter_models/outer_control_models.jl` |
| Test cases with stored reference curves | `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/test/benchmarks/`, `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/test/data_tests/` |

Do differently: use `Float64` Ybus, a fixed symbolic sparsity pattern, per-type structure-of-arrays storage, state-triggered events, and explicit re-solve of algebraic variables after each event. Check the provenance of third-party benchmark files before redistributing them.

Avoid copying the dynamic transformer model without review. By reading, both shunt-current components use state 3, and the imaginary current injection uses the real series current (`templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/src/models/dynline_model.jl:51`, `:59`).

## Use as an offline reference

| Our quantity | PSID check |
| --- | --- |
| Equilibrium | `read_initial_conditions`: bus voltages and device states |
| Swing and inverter trajectories | `get_state_series`, `get_frequency_series`, `get_voltage_magnitude_series` after the same scheduled trip |
| Survival of one sampled scenario | Replay sampled trips as a perturbation list; compare minimum voltage, frequency nadir and rotor-angle separation |
| Eigenvalues and damping | `small_signal_analysis(sim)` and `summary_eigenvalues` |
| State Jacobian | `get_jacobian`, compared with our analytic or automatic derivatives |
| Stored energy | Compute our energy function on PSID states; check its balance against our damping and input-power terms |
| Critical clearing time | Bisect the clearing time with two `NetworkSwitch` events; PSID has no built-in search |

Suggested order:

1. Start with the OMIB and three-bus cases, then the 11-bus Kundur case, then the 240-bus WECC case in `templib/PowerSimulationsDynamics.jl-main/PowerSimulationsDynamics.jl-main/test/data_tests/`.
2. Match network data, load model, base power and frequency reference before comparing dynamics.
3. Run both `ResidualModel` with IDA and `MassMatrixModel` with a Rosenbrock solver. Disagreement between them bounds the numerical error.
4. Tighten `abstol`, `reltol` and `dtmax`, and confirm the status is `SIMULATION_FINALIZED`.
5. Avoid the questionable perturbations listed above. Use `NetworkSwitch` with an explicitly built matrix instead.

These checks validate the deterministic map from scenario to outcome. They cannot validate the probability law, the dependence between failures or the tail estimates.

## Unverified

- Nothing was installed or run. All "by reading" defects need a minimal reproduction before being reported upstream.
- PowerSystems.jl, PowerFlows.jl, PowerNetworkMatrices.jl and Sundials.jl source was not available. Parser coverage, parameter types, default values and exact state names were not checked.
- AVR and PSS equations were not reviewed individually, nor were the state counts of the generic renewable controls.
- Solver behaviour after a callback changes the algebraic equations depends on the solver package and was not checked.
- Accuracy against PSS/E, PSCAD, PSAT and ANDES rests on the presence of tests and reference files, not on observed test results.
- Performance on Alder Lake or EPYC is unknown.
