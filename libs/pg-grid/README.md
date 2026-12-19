# pg-grid

Power network kernels: what the tools in `templib/` do that this project needs, written from the equations. No code from those tools is used. C interface: [`pggrid.h`](include/pggrid/pggrid.h). Built on [`pg-math`](../pg-math/README.md).

It is built twice: as a static library inside the [engine](../pg-mc/README.md), and as `pg_grid` in `build/*/bin` for [Python](../../python/pggrid/README.md).

| File | Does | Comparable tool |
| --- | --- | --- |
| `sparse.cpp` | Sparse LU with a minimum-degree ordering, fast refactoring, many right-hand sides | SuperLU, KLU |
| `network.cpp` | DC flow, PTDF, LODF, N-1 screening, AC flow with reactive limits, loading margin | MATPOWER, pandapower |
| `batch.cpp` | AC flow for many scenarios with one set of open branches, eight at a time | None of them |
| `qp.cpp` | Interior point method for linear and diagonal quadratic costs: dispatch, storage, ramps | PyPSA with a solver |
| `dynamics.cpp` | Network reduction to machines, swings, critical clearing time, energy function, oscillation modes, system frequency | ANDES, Dynawo, PowerSimulationsDynamics |
| `weather.cpp` | Overhead line ratings (IEEE 738 steady state), outage capacity tables, loss of load | PRAS |

## Conventions

- Arrays, not objects. MW and MVAr, impedances per unit on `base_mva`, angles in radians, 60 Hz.
- Negative return values are errors. `PGG_ERR_CONVERGENCE` is often the answer itself: no voltage solution exists.
- Buses without a path to a generator are reported at voltage 0, not as an error.
- Functions are thread-safe; none keeps global state.

## AC flow and reactive limits

Newton's method in polar form. Generators that run out of reactive power are moved to their limit a few at a time, and released when the voltage moves back past the setpoint. Moving all of them at once is simpler, but on a 2,000-bus case it reported a collapse in 5 of 60 outage states that do have a solution. Following the solution while the limits close in confirmed every remaining failure there and on the 73-bus case, to within 0.1% of the limits.

## Many AC flows at once

`pgg_ac_flow_many` solves variants of one case that differ in load, generation and outages. Those with the same open branches are solved eight at a time. Cases that do not converge this way, or whose shared pivots are too weak, are solved again one by one, so the answers have the same quality.

## Not included

- **Unbalanced three-phase feeders.** MATPOWER feeder files in kW and ohms are refused.
- **Unit commitment.** Dispatch takes the units that are on as given. On/off choices need integer variables.
- **Detailed generator, inverter and relay models.** Machines are constant voltages behind a reactance, which is fair for the first swing only. Hourly steps outlast relay delays.
- **AC optimal power flow.** Dispatch uses DC flows. Check the result with the AC flow.
- The energy function leaves out the losses in transfers between machines, so its clearing time is a screen: 0.174 s against 0.161 s by simulation on the nine-bus case, on the unsafe side.
