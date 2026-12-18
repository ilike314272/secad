# OpenDSS

OpenDSS is EPRI's multiphase, frequency-domain (phasor) distribution system simulator: unbalanced power flow, quasi-static time series, fault studies, harmonics, and simplified electromechanical dynamics. The templib copy is a mirror of the SVN trunk and contains **version 11.0.0.1 ("Charlottesville")** in two parallel implementations: Object Pascal/Delphi in `Version8/` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Version8/Source/Current_ver.txt:1`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Version8/README.txt:6`) and a C++11 port, OpenDSS-C, in `VersionC/` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Current_ver.txt:1`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/CMakeLists.txt:11`). `Version7/` is an older Pascal tree. The directory name "Version8" is therefore not the release number. License: 3-clause BSD, EPRI (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/License.txt:1`); the bundled KLUSolve and KLU are **LGPL 2.1** (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/klusolve/License.txt:4`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/klusolve/KLU/README.txt:20`).

This document follows the C++ port, with the Pascal checked where the two differ. Nothing was built or run.

## How it works

**Entry points.** A text script language (`.dss`) drives everything. Front ends are the Delphi GUI/console, a COM server (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Version8/Source/DLL/OpenDSSengine.ridl`, with `Impl*.pas` per interface), a flat-function "Direct DLL" (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Version8/Source/DDLL/OpenDSSDirect.dpr`), and for the port a command-line program and a C-ABI shared library (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/CMD/OpenDSSC.cpp`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/DLL/OpenDSSCDLL.h:39`). The C ABI exposes the admittance matrix and solver (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/DLL/OpenDSSCDLL.h:321`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/DLL/OpenDSSCDLL.h:330`) and actor control (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/DLL/OpenDSSCDLL.h:185`).

**Data structures.** One `TDSSCircuit` per actor, held in the global vector `ActiveCircuit` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/DSSGlobals.h:213`). Elements are heap objects reached through pointer lists:

| Kind | Examples | Role in solution |
| --- | --- | --- |
| Power delivery (PD) | Line, Transformer, Capacitor, Reactor, Fuse*, Fault | Primitive Y stamped in system Y |
| Power conversion (PC) | Load, Generator, PVSystem, Storage, WindGen, VSource | Norton equivalent: Y part plus compensation current |
| Control | Relay, Recloser, RegControl, CapControl, InvControl | Sampled after each converged flow; push actions to a queue |
| Meter | Monitor, EnergyMeter, Sensor | Sampled per step |

*Fuse sources are in `PDElements/`, but the class behaves as a control.

**Run path** (script to result):

```
Solve -> TSolutionObj::Solve -> message SIMULATE -> actor thread (TSolver::Execute)
      -> switch(mode): SolveDaily / SolveMonte1 / SolveDynamic / ...
           per step: SolveSnap
             repeat  SolveCircuit (power flow)          <- inner loop
                     CheckControls (sample, act, rebuild Y if changed)
             until   ControlActionsDone or MaxControlIterations
           Monitors/EnergyMeters sample
```

Sources: `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:353`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:427`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:4217`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:2100`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:1996`.

**Solver algorithms.** There are three, selected by `set algorithm` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Executive/ExecOptions.cpp:325`):

- *Normal* (default): fixed point, `V(n+1) = Y^-1 * I_inj(V(n))`, with only PC elements injecting (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:699`). Y stays factored between iterations unless an element changes it. This is the "compensation current" method.
- *Newton*: `V(n+1) = V(n) - Y^-1 * I_term`, driving the current sum at each node to zero (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:831`). It reuses Y in place of a true Jacobian, so it is not a full Newton-Raphson.
- *NCIM*: N-conductor current injection, described in source as Newton-Raphson-like and meant for "transmission system-like simulations" (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:762`). It deletes and recreates its real 2N Jacobian on each iteration (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:1778`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:1783`).

Convergence for Normal and Newton is on change in voltage magnitude only, tolerance 1e-4, at most 15 iterations and 10 control iterations by default (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:441`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:190`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:193`). NCIM tests the mismatch vector.

**Linear algebra.** Complex sparse LU through KLUSolve/KLU (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:3630`). In the bundled KLUSolve, a factorization always frees and repeats both symbolic analysis and numeric factorization (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/klusolve/KLUSolve/Source/KLUSystem.cpp:231`). Incremental Y updates and refactorization exist only with the alternative KLUSolveX, off by default (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/CMakeLists.txt:33`).

**Solution modes** (constants at `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Shared/Dynamics.h:23`):

| Mode | What it does | Source |
| --- | --- | --- |
| Snapshot, Direct | One power flow / one linear solve with loads as admittance | `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:2100`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:2147` |
| Daily, Yearly, Dutycycle, Time | Sequential quasi-static steps driven by LoadShapes | `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:159`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:97`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:344`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:398` |
| M1, M2, M3 | Monte Carlo on load (see Randomness) | `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:702`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:764`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:849` |
| MF | Monte Carlo fault study | `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1120` |
| LD1, LD2 | Load-duration curve over a day / at one fixed hour | `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:929`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1018` |
| Faultstudy | Short-circuit quantities at all buses | `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1310` |
| Dynamic | Predictor-corrector electromechanical steps | `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:544` |
| Harmonic, HarmonicT | One direct linear solve per frequency | `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1495`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1594` |
| EMP, EMPdaily | Constants and routines present in the C++ port | `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:601` |

## Mathematical model

**Network (algebraic).** `Y(f) V = I_inj(V, t)` over every *node* (phase conductor), complex phasors, unbalanced, arbitrary phases and neutrals. Unknowns are node voltages; inputs are source voltages, load and generator schedules, and switch/tap states.

**Dynamics (differential).** Network remains algebraic. The built-in generator model has two states, speed deviation and angle:

```
dSpeed = (Pshaft + Re(S_terminal) - D*Speed) / Mmass
dTheta = Speed
```

(`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/generator.cpp:3348`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/generator.cpp:3350`), with trapezoidal formulas (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/generator.cpp:3355`). `Re(S_terminal)` is power into the terminal, so it is negative while generating. Each step does one predictor and one corrector pass, each followed by a full `SolveSnap` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:567`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:571`). This is a partitioned scheme, not a simultaneous DAE solve with error control.

Extensions: user DLLs for generator and shaft (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/generator.cpp:202`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/generator.cpp:205`); `DynamicExp`, a user-written differential equation in RPN (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/General/DynamicExp.cpp:100`); induction machine, wind (WTG3), PV and storage inverter models, including grid-forming mode for storage (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/Storage.cpp:328`). GENCLS, GENROU, an exciter and a governor are present but compiled only under `OPENDSSC_EXPERIMENTAL`, off by default and labelled incomplete (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/CMakeLists.txt:31`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/CMakeLists.txt:247`).

**Harmonics.** Linear superposition by frequency: set frequency, rebuild, solve directly, sample (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1532`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1538`). Injections come from per-element Spectrum objects. No harmonic power-flow coupling in this loop.

**Reliability.** `RelCalc` is an analytical expected-rate calculation on a radial tree, not a simulation:

- Branch rate = `FaultRate * PctPerm * 0.01`; lines also multiply by length (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PDElements/PDElement.cpp:72`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PDElements/Line.cpp:1087`).
- A backward sweep accumulates rates toward the source, stopping at an overcurrent protective device (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PDElements/PDElement.cpp:59`).
- A forward sweep gives interruptions per bus (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PDElements/PDElement.cpp:87`).
- SAIFI, SAIDI, CAIDI and a kW-weighted SAIFI follow (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Meters/EnergyMeter.cpp:2810`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Meters/EnergyMeter.cpp:2805`). The calculation aborts if no relay, recloser or fuse is defined (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Meters/EnergyMeter.cpp:2691`).

**What is state?** Within one actor: node voltages, machine and inverter states, storage and generator-fuel levels, taps, switch positions, relay/recloser operation counts, and pending control-queue events. There is no probability distribution over state.

## Inputs and outputs

**Inputs.** Plain-text `.dss` scripts (`New Class.Name prop=value`, `Redirect`, `Compile`).

*LoadShape* formats (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/General/LoadShape.cpp:112`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/General/LoadShape.cpp:142`): inline arrays; one-column text; CSV, including a chosen column of a multi-column file; packed binary `float32` (`sngfile`) or `float64` (`dblfile`); P,Q pair CSV (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/General/LoadShape.cpp:177`). Intervals are in hours, minutes or seconds, or irregular with explicit hours when `interval=0` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/General/LoadShape.cpp:109`). `UseActual` switches from multiplier to actual kW (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/General/LoadShape.cpp:165`). A memory-mapping property exists, but its own help says "not in use yet" (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/General/LoadShape.cpp:179`).

**Outputs.** `Export` writes voltages, currents, powers, overloads, unserved energy, Y, incidence matrix, Jacobian, event log, and bus and branch reliability (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Executive/ExportOptions.cpp:40`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Executive/ExportOptions.cpp:56`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Executive/ExportOptions.cpp:76`). Monitors store time series; EnergyMeters accumulate registers such as EEN and UE (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Meters/EnergyMeter.h:120`).

**Traps when exchanging data**

- Physical units, not per unit: kV, kW, kvar, ohms, with line length units. The bundled 30-bus case shows the conversion from a 100 MVA base (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Distrib/IEEETestCases/IEEE 30 Bus/Lines.DSS:4`).
- `kV` is phase-to-phase for 2- and 3-phase generators (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/generator.cpp:109`). Single-phase devices take the voltage across the element.
- Buses are names with node suffixes, e.g. `650.1` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Distrib/IEEETestCases/13Bus/IEEE13Nodeckt.dss:28`), not integers. Index 0 in the voltage vector is ground (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:3623`). Use the exported node order, not an assumed bus*3+phase.
- `set mode=` resets monitors, meters and time step (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Executive/ExecOptions.cpp:244`).
- Line `FaultRate` uses the line's own length unit, despite the "per mile" comment on its default of 0.1 (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PDElements/Line.cpp:1086`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PDElements/Line.cpp:924`).
- Generator model 1 is constant kW and power factor; a PV bus needs model 3 (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/generator.cpp:127`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/generator.cpp:131`).

## Randomness, Markov states and time-varying parameters

**What each Monte Carlo mode draws**

| Mode | Random quantity | Dependence across loads |
| --- | --- | --- |
| M1 | One multiplier per load per sample (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/Load.cpp:1251`) | Independent |
| M2 | One global load multiplier per day, then a 24 h run (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:796`) | Common factor: fully dependent |
| M3 | One global multiplier per sample at fixed hour (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:881`) | Common factor: fully dependent |
| MF | One defined Fault, chosen uniformly, others disabled; its resistance is randomized (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1100`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1149`) | Exactly one fault at a time |

Nothing lies between independence and full dependence: no correlation matrix, copula or exogenous driver. Further details that matter:

- **Only loads are randomized in M1.** Generator, PV, Storage and WindGen each have a `Randomize` method, but in those files it is called only with option 0, which resets the multiplier to 1 (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/generator.cpp:778`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/PVsystem.cpp:843`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/Storage.cpp:1043`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/WindGen.cpp:813`).
- **MF ignores `faultrate`.** The pick is uniform over Fault objects, not weighted by element failure rate. It calls `SolveDirect` once, so the control loop and protection do not run (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1150`).
- **Distributions** are uniform on [0,1], Gaussian, and "lognormal". Gaussian is the sum of 12 uniforms minus 6 (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Version8/Source/Shared/mathutil.pas:322`), so it cannot exceed 6 standard deviations and its tails are too light. Lognormal is `exp(N(0,1)) * Mean`: unit log-variance is fixed, the user's standard deviation is ignored, and `Mean` is really the median (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Shared/mathutil.cpp:334`).
- M2 has no lognormal branch, so that option leaves the multiplier unchanged (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:796`).

**Defect in the C++ port (from reading; not executed).** The Pascal sums `Random`, uniform on [0,1). The port sums raw C `rand()`, an integer from 0 to `RAND_MAX`, without scaling (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Shared/mathutil.cpp:322`), although a scaled helper exists (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Support/d2c_structures.cpp:277`). No redefinition of `rand` was found in `VersionC` outside `klusolve`. Any Gaussian draw with nonzero standard deviation, and every lognormal draw, would be wrong by orders of magnitude. Gaussian is the default type (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:246`). **Do not use OpenDSS-C's M1/M2/M3 Gaussian or lognormal results**; use the Pascal engine or drive samples externally.

**Seeding.** Pascal calls `Randomize` at startup (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Version8/Source/Shared/mathutil.pas:557`), so runs are not repeatable. The C++ port never calls `srand` (search: `srand` in `VersionC`, excluding `klusolve`), so it starts from the C library's default seed. No seed option was found in the executive source. The generator is process-global, not one stream per actor.

**Time-varying inputs.** LoadShape, GrowthShape (annual), PriceShape and TempShape are deterministic. Faults can have an on-time and be temporary, clearing when current falls below `MinAmps` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PDElements/Fault.cpp:631`).

**Absent.** Case-insensitive searches for `markov`, `weibull`, `copula`, `correlat`, `poisson`, `hamiltonian`, `energy function`, `importance sampl`, `degrad` and `cascad` in `VersionC/{Common,Controls,General,Meters,PCElements,PDElements,Executive,Shared,GenModels,GenControls}` return zero hits. A subset (`markov|weibull|copula|hamiltonian|importance sampl|poisson`) also returns zero in the matching `Version8/Source` Pascal directories.

## Parallelism and performance design

- **Actors.** Each actor is a `std::thread` with its own circuit and a message queue (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:3884`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:3847`). Coarse-grained: one scenario set per actor.
- **Actor limits.** Actors cannot exceed logical CPUs (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/DSSGlobals.cpp:1099`), with a hard cap of 256 (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/DSSGlobals.cpp:172`). `Clone` recompiles the script for each copy; it does not share the network (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/DSSGlobals.cpp:1075`).
- **A-Diakoptics** tears one circuit into subcircuits solved by different actors, coordinated by actor 1 (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Executive/ExecOptions.cpp:509`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Diakoptics.cpp:30`). This speeds one large case, not many scenarios.
- **Shared solver state.** KLUSolve keeps one `static klu_common Common` for the process and passes it to every analyze, factor and solve call (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/klusolve/KLUSolve/Source/KLUSystem.cpp:14`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/klusolve/KLUSolve/Source/KLUSystem.cpp:276`). With concurrent actors this looks like a data race. Inference from source, not tested.
- **Allocation.** `Solve` allocates a right-hand-side buffer on each call (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/klusolve/KLUSolve/Source/KLUSystem.cpp:266`), and factorization reallocates as noted above.
- **Single right-hand side.** The solve passes `nrhs = 1` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/klusolve/KLUSolve/Source/KLUSystem.cpp:276`). Scenarios sharing Y are not batched, although KLU's API has that argument.
- **SIMD/GPU.** Searches for `avx`, `_mm256`, `_mm512`, `simd`, `cuda`, `opencl` and `#pragma omp` across `VersionC` C/C++ files found no use. Matrices are array-of-complex and elements are virtual objects, so any vectorization is left to the compiler.
- **Runtime.** Native code, no garbage collector. The port builds on Windows and Linux by CMake; the Delphi GUI and COM server are Windows-oriented.

## Interoperability

| Partner | Evidence | Assessment |
| --- | --- | --- |
| pandapower | `from_opendss` importer (`templib/pandapower-develop/pandapower-develop/pandapower/converter/opendss/from_dss.py:171`), through optional OpenDSSDirect.py (`templib/pandapower-develop/pandapower-develop/pyproject.toml:74`) | Direct, one way. Result is **balanced positive sequence**, approximate for unsymmetrical feeders (`templib/pandapower-develop/pandapower-develop/doc/converter/opendss.rst:16`) |
| MATPOWER | Three-phase test data derived from OpenDSS's 4-bus case (`templib/matpower-master/matpower-master/lib/t/t_case3p_a.m:5`) | Shared test case, not a converter. Indirect path: OpenDSS to pandapower to MATPOWER, inheriting the balanced approximation |
| PyPSA, ANDES, Dynawo, PRAS, PowerSimulationsDynamics.jl, SUNDIALS | No mention of `opendss` in their `.py/.jl/.md/.rst/.m/.toml` files | No direct link found |
| CIM | `Export CIM100` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Executive/ExportOptions.cpp:60`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/ExportCIMXML.cpp:57`) | Distribution profile (IEC 61968-13); do not assume it matches transmission CIM readers |
| MATLAB, Python, Excel, VB, C# | COM examples in `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Distrib/Examples/` | Scripted control |
| Co-simulation | TCP `Connect` (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Executive/ExecCommands.cpp:628`), FNCS topics (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Executive/ExecCommands.cpp:648`) | Generic coupling |

The most useful coupling is external: our engine supplies samples, OpenDSS solves. `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Distrib/Examples/Matlab/DSSMonteCarlo.m:14` is EPRI's own example of that pattern (it varies conductor spacing from MATLAB, not through M1-M3). A transmission solver could supply feeder-head voltage, with OpenDSS returning feeder P and Q.

## Limitations for this project

| Limitation | Evidence | Consequence for P(X\|Y) |
| --- | --- | --- |
| No joint failure model | No correlation or copula code (searches above); MF enables one uniformly chosen fault (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:1100`) | Cannot represent simultaneous failures or common-mode dependence given Y |
| Load randomness is either independent or fully common | `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/Load.cpp:1253`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/SolutionAlgs.cpp:799` | Spatially correlated weather-driven load must be sampled outside |
| No exogenous SDEs | Shapes are deterministic; no process terms found | Y must arrive as precomputed shapes |
| No Markov or degradation states | Zero hits for `markov`, `weibull`, `degrad`; `faultrate` is one constant per element (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PDElements/PDClass.cpp:57`) | Failure intensity cannot depend on age, x or y unless a script rewrites it |
| Reliability is expectation only | Closed-form SAIFI/SAIDI sweeps (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Meters/EnergyMeter.cpp:2637`) | No joint distribution, variance or tail; radial zones only |
| Transformer thermal data is inert | Time constant, exponent and rises are parsed and copied (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PDElements/Transformer.cpp:470`); no other use found in `Common`, `Executive`, `Meters`, `Controls`, `PDElements` or `DLL` | No hot-spot limit state or loss of life |
| No energy function | Zero hits for `hamiltonian`, `energy function` | Stored energy must be computed from exported speed, H, V and I |
| Cascades only through modelled protection | Relay, recloser and fuse actions change topology and re-solve (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:2007`) | Real trip logic exists, but there is no cascade statistic, probabilistic misoperation or Hawkes-type intensity |
| Simplified machine dynamics by default | Two-state swing model, one corrector (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/generator.cpp:3348`); GENROU and controls experimental (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/CMakeLists.txt:247`) | Not a reference for bulk-system transient stability |
| No rare-event sampling; weak RNG | 12-uniform Gaussian, no importance weights, no seed control; suspected scaling defect in port (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Shared/mathutil.cpp:322`) | Built-in Monte Carlo is unsuitable for tail probability |
| No batching across scenarios | One right-hand side; one circuit copy per actor | Memory and factorization work are duplicated for each thread |
| Hardware fit | No explicit AVX2/AVX-512/GPU; no browser target found in CMake | Scales by threads up to core count on Alder Lake or EPYC. WebGL could only display exported results |
| License mix | Engine BSD; KLUSolve/KLU LGPL 2.1 | Engine is easy to reuse; static linking of the solver needs LGPL compliance |

**Fair summary of strengths.** Its focus is unbalanced multi-conductor feeders with regulators, inverters, and detailed relay/recloser/fuse timing. Its BSD engine license is permissive. The limits above are mostly scope, not faults: it was not designed as a probabilistic bulk-grid engine.

## What to borrow

BSD code may be adapted if the copyright notice and disclaimer are retained. For `klusolve/`, use ideas only; take KLU from upstream SuiteSparse under its own license instead.

1. **Fixed Y, varying injections.** While topology is unchanged, factor once and iterate on currents (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:699`). For our batch this becomes one factorization with scenarios as many right-hand sides in SoA layout, the step OpenDSS does not take.
2. **Inner flow loop, outer control loop** (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:2100`), a clean template for "solve, check g_i <= 0, trip, re-solve", including an iteration cap.
3. **Time-ordered control queue** with static, event and time-driven policies (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/Solution.cpp:3114`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/ControlQueue.cpp:130`), for protection delays in cascades.
4. **Protection logic**: overcurrent, distance, TD21, directional overcurrent, voltage and negative-sequence relays (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Controls/Relay.cpp:1933`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Controls/Relay.cpp:2224`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Controls/Relay.cpp:2655`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Controls/Relay.cpp:3243`). These are concrete limit-state definitions with inverse-time behaviour.
5. **Two-sweep SAIFI/SAIDI** as a cheap analytical check or control variate on radial feeders (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Meters/EnergyMeter.cpp:2662`).
6. **Low-voltage load fallback**: changing load characteristics outside Vminpu/Vmaxpu to keep solutions convergent (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/PCElements/Load.cpp:1320`).
7. **Incremental Y update** that aborts to a full rebuild if the sparsity pattern changes (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/YMatrix.cpp:233`, `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/Common/YMatrix.cpp:296`).
8. **Test cases** in `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Distrib/IEEETestCases/`: 4-bus variants, 13, 34, 37, 123, 8500-node, European and North American low voltage, NEV, DG protection, and a 30-bus *transmission* case. EPRI circuits `ckt5`, `ckt7`, `ckt24` are in `templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Distrib/EPRITestCircuits/`. Check each case's data terms separately before redistribution.

Lessons to avoid: global mutable RNG, process-global solver workspace, symbolic refactorization on each switch, and text recompilation to clone a case.

## Use as an offline reference

| Our quantity | OpenDSS check | Method |
| --- | --- | --- |
| Deterministic AC flow | Node voltages and branch currents on IEEE 13, 34, 123 | Same injections; controls off first (`set controlmode=off`); compare by node name |
| Balanced meshed flow | 30-bus case, Normal and NCIM | Cross-check with MATPOWER/pandapower. Expect more iterations: the supplied run script raises the maximum to 100 (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/Distrib/IEEETestCases/IEEE 30 Bus/Run_IEEE30.DSS:13`) |
| Y assembly | Exported Y and node order | Compare entries, not only voltages |
| Trip sequence for one sample | Event log, time-driven controls, fixed Fault | Compare order and time of operations for flagged scenarios |
| Mean interruption indices | `RelCalc` SAIFI/SAIDI | Configure our sampler with constant independent rates on a radial feeder; its mean should converge to the analytical result. Tests the sampler, not the dependence model |
| Fault current limit states | Faultstudy mode | Compare short-circuit current at selected buses |
| Joint probability P(X\|Y) | None | Draw samples in our engine, run a small subset here as a deterministic oracle for g_i |

Use the Pascal engine as the reference for built-in Gaussian sampling. For deterministic solves, comparing Pascal and C++ results is itself a useful check.

## Unverified

- The C++ `Gauss` defect and KLUSolve data race are source-reading conclusions. Neither was reproduced, and upstream may have fixed them later.
- No accuracy, speed or scaling claim was tested.
- KLUSolveX is fetched from GitHub when enabled and is not in this mirror, so its behaviour was not inspected (`templib/opendss-svn-mirror-svn/opendss-svn-mirror-svn/trunk/VersionC/CMakeLists.txt:77`).
- The `.docx`/`.doc` manuals and packaged binaries in `Distrib/x64` were not opened. Which revision those binaries match is unknown.
- `Version7` was only listed. Pascal/C++ equivalence was checked for version, Gaussian sampling and seeding, not line by line.
- EMP modes, WTG3, InvControl and the Python control interface were only surveyed.
- No use of `normamps` or `emergamps` was found in `VersionC/Controls`, which suggests an overload alone does not trip a line; other paths were not traced exhaustively.
- The LGPL comment is a reading of the license files, not legal advice.
