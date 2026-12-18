# How the templib tools work together

How data could flow between the nine tools, what breaks on the way, and how to use them as offline references. They are **not** part of our engine; see [limitations.md](limitations.md). Evidence with file and line numbers is in each [tool page](README.md#tool-pages). Nothing was run, so every link below is read from source, not tested.

## What each tool covers

| Tool | Scale and time | Role in a combined workflow |
| --- | --- | --- |
| [PRAS](tools/pras.md) | Zones, hourly | Samples unit outages, computes LOLE and EUE |
| [PyPSA](tools/pypsa.md) | Buses, hourly to years | Dispatch, commitment and investment optimization |
| [MATPOWER](tools/matpower.md) | Buses, steady state | Power flow, OPF, common case format |
| [pandapower](tools/pandapower.md) | Buses, steady state | Power flow, protection, format conversion |
| [OpenDSS](tools/opendss.md) | Feeders, unbalanced | Distribution, protection, interruption indices |
| [ANDES](tools/andes.md) | Machines, ms to s | Transient and small-signal stability |
| [PowerSimulationsDynamics.jl](tools/powersimulationsdynamics.md) (PSID) | Machines and inverters, ms to s | Inverter-heavy dynamics |
| [Dynawo](tools/dynawo.md) | Machines, ms to min | Dynamics with protection automata |
| [SUNDIALS](tools/sundials.md) | No grid model | ODE, DAE and nonlinear solvers |

## Links found in source

```mermaid
flowchart LR
  MP[MATPOWER] <--> PP[pandapower]
  MP <--> AN[ANDES]
  AN --> PP
  ODSS[OpenDSS] --> PP
  PP -->|beta, partial| PY[PyPSA]
  MP -.->|via PYPOWER dict| PY
  RAW[(PSS/E RAW/DYR)] --> AN
  RAW --> PS[PSID]
  MP <-->|RAW only| RAW
  AN -.->|stored eigenvalues| PS
  SU[SUNDIALS] --> DY[Dynawo]
  SU -->|via Sundials.jl| PS
  II[(IIDM)] <--> DY
  II --> PP
  PR[PRAS]
```

PRAS is isolated: no converter to or from any other tool was found.

| From → to | Mechanism | Main loss or trap |
| --- | --- | --- |
| MATPOWER ↔ pandapower | `from_mpc`, `to_mpc` | Frequency defaults to **50 Hz**; unrated lines get a very large rating; out-of-service transformers appear to import as in service |
| MATPOWER ↔ ANDES | `.m` parser; live link through `matpower-pip` | Static data only. Conversion code inside `.m` files is not executed, so kW/ohm cases load wrongly |
| ANDES → pandapower | `to_pandapower` | ANDES pins pandapower to 3.4 or older; the templib copy is 4.0.0 |
| OpenDSS → pandapower | `from_opendss` | Balanced positive sequence only, taps frozen |
| pandapower → PyPSA | `import_from_pandapower_net` (beta) | Switches, service status, taps and three-winding transformers are lost |
| MATPOWER → PyPSA | PYPOWER dictionary | Service status ignored; `rateA = 0` becomes zero capacity and corrupts transformer impedance unless overridden |
| PSS/E RAW/DYR → ANDES, PSID | Native parsers (PSID's is in PowerSystems.jl, not in templib) | Device coverage differs by record |
| IIDM → pandapower | pypowsybl | Shunts, SVC and HVDC dropped; ratings and lengths are placeholders |
| SUNDIALS → Dynawo | Built in, pinned to 6.3.0 | templib holds 7.9.0 |
| SUNDIALS → PSID | `IDA()` from Sundials.jl | User supplies the package |

**MATPOWER's `mpc` is the best hub for static data; PSS/E RAW/DYR for dynamics.** No format found carries network, dynamics, outage rates and weather together.

## A complete workflow, if they were used

```mermaid
flowchart TD
  W[Weather path y<br/>our code] --> R[Failure rates λ, μ per unit and hour<br/>our code]
  R --> P[PRAS<br/>outage samples]
  W --> D[PyPSA<br/>dispatch]
  P --> B[Map zones to buses<br/>our code]
  D --> B
  B --> F[MATPOWER or pandapower<br/>DC or AC flow]
  F --> C{Limit exceeded?}
  C -- no --> Z[Record]
  C -- yes --> S[ANDES, PSID or Dynawo<br/>trip sequence]
  S --> Z
  F --> O[OpenDSS<br/>feeder impact]
  O --> Z
  Z --> E[Weights and P of X given Y<br/>our code]
```

This clarifies what is missing:

1. The probability model, the weather-to-failure map, zone-to-bus mapping, the cascade loop and the estimator are all our code. Those are the hard parts.
2. Information flows one way. Flows cannot raise PRAS failure rates, because its transitions are drawn without reference to dispatch. Iterating means restarting it.
3. It needs three language runtimes (Julia, Python, MATLAB or Octave) plus C++ and Pascal builds, with process or file boundaries inside the Monte Carlo loop.

## Conventions to fix at every boundary

| Item | Rule for our importers |
| --- | --- |
| Frequency | Require 60 Hz explicitly. pandapower's MATPOWER import defaults to 50; Dynawo hard-codes 50 |
| Power base | Store MW and system base; convert machine-base data once |
| Bus ids | Keep external ids as strings; use separate dense internal indices |
| Rating of 0 | MATPOWER means *unlimited*. Store it as "unrated", never as 0 or a large number |
| Service status | Import for every element type and check counts against the source |
| Phase shifters, shunts | Keep their injection terms. The notes' `F = PTDF·P` omits them |
| Slack | Record the slack distribution with every PTDF. LODFs do not depend on it |
| Line direction | Record from and to; flow signs depend on it |

## Test cases

Counted from `templib/matpower-master/matpower-master/data/`:

| Case | Buses | Branches | Branches without a rating | Use |
| --- | --- | --- | --- | --- |
| `case39` | 39 | 46 | 0 | Small overload and cascade tests |
| `case_RTS_GMLC` | 73 | 120 | 0 | Adequacy; read its terms before redistribution |
| `case118` | 118 | 186 | **186** | Flow and LODF only |
| `case300` | 300 | 411 | **411** | Flow and LODF only |
| `case_ACTIVSg2000` | 2,000 | 3,206 | 0 | Main development case; CC BY 4.0 |
| `case_ACTIVSg10k` | 10,000 | 12,706 | 2,462 | Scaling |
| `case_ACTIVSg70k` | 70,000 | 88,207 | 19,590 | Scaling |

`case118` and `case300` cannot test overload trips: with no ratings, nothing overloads. MATPOWER's BSD licence does not cover its case files, so check each header before committing one.

## Offline reference use

Reference runs live in `python/pgref`, are executed by hand or in a separate job, and exchange files only.

| Our quantity | Reference | Conditions |
| --- | --- | --- |
| Two-state sampler, conditional independence given `y` | PRAS | Same hourly rates; coupling terms off |
| LOLE and EUE, zonal | PRAS | Our engine in transport mode; match integer MW rounding |
| DC flow, PTDF, LODF | MATPOWER, pandapower, PyPSA | Same slack; skip bridge outages |
| Several simultaneous outages | PyPSA or MATPOWER re-solve | Remove branches, solve each island |
| AC power flow | MATPOWER, ANDES, pandapower | Same reactive-limit setting |
| Voltage-collapse margin | MATPOWER `runcpf`, ANDES `CPF` | Same loading direction |
| Swing trajectory, critical clearing time | ANDES, PSID, SUNDIALS | Classical machine first |
| Energy `H` | Our `H` evaluated on ANDES or PSID states | Lossless, undamped, no controls: `H` constant between events |
| Trip order | Dynawo with IDA | Run at 50 Hz first, as it is hard-coded |
| Conductor temperature | pandapower | Its model is not IEEE 738 itself |
| Feeder flow and interruption indices | OpenDSS | Use the Pascal engine for any random sampling |
| **Joint probability P(X\|Y)** | **None** | Exact enumeration on small systems instead |

Freeze the exogenous path and random thresholds to a file and replay the same scenarios in both codes. Include scenarios near the limit; agreement on easy ones proves little.
