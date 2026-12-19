# Model specification

What the engine computes. Everything in [limitations.md](limitations.md) is judged against this page, and every module in [plans/architecture.md](plans/architecture.md) implements a part of it.

Source: the project notes, `templib/Probabilistic grid risk SIMD kernels, data sources and ML.md` ("the notes"). Where this page departs from the notes, [Corrections](#corrections-to-the-notes) says so.

## Target quantity

```
P( X_1 ∈ C_1, ..., X_n ∈ C_n | Y_1, ..., Y_m )
```

- `X_i`: endogenous component or system state. `C_i` is a condition on it, usually a limit state `g_i(X, Y) <= 0` (failed, overloaded, unstable, unserved load).
- `Y_k`: exogenous driver (temperature, wind, irradiance, fuel supply, price).

Three different questions share this notation. Every run must say which one it answers:

| Query | Meaning | Outer samples | Inner samples |
| --- | --- | --- | --- |
| **Conditional** | `Y` is a fixed path, e.g. Elliott as observed | None: one `y` | Many |
| **Marginal** | `∫ P(X ∈ C \| y) p(y) dy`, e.g. annual LOLE | Many `y` | One or a few per `y` |
| **Decomposition** | How much variance is common-mode, `Var(E[X\|Y])` | Many `y` | At least 2 per `y` |

### Joint probability

```
P(X ∈ C, Y ∈ D) = P(X ∈ C | Y ∈ D) · P(Y ∈ D),    P(X ∈ C) = ∫ P(X ∈ C | y) p(y) dy
```

With success conditions `C` and stress `D`, this is success under stress times the probability of the stress. It holds for any `X` and `Y`. Exogeneity, meaning that the grid does not change the weather, is a separate assumption: it allows simulating `y` first and reading `P(X | y)` as an effect. Built in [`pg-mc`](../../libs/pg-mc/README.md), which returns all three from one run.

## Variables

| Class | Examples | Representation | Memory carried between steps |
| --- | --- | --- | --- |
| Continuous exogenous | Temperature, transformed wind speed, price | Seasonal OU, jump diffusion, or resampled weather year | Current value |
| Markov exogenous | Weather regime, fuel-supply regime | Finite chain, seasonal transition matrix | Regime index |
| Markov endogenous | Unit up / derated / down / maintenance | Continuous-time chain with rates depending on `(x, y, D, θ)` | State index |
| Non-Markov durations | Repair times, time since maintenance | Age clock added to the state | State index and age |
| Degradation | Heat-rate drift, insulation life used | Wiener or gamma process, or Arrhenius integral | `D_i` |
| Thermal | Top-oil, hot spot, conductor temperature | ODE, exponential step | Temperature |
| Latent fragility | Class, plant and unit effects | Posterior draw, constant within a scenario | `θ_i` |
| Cascade excitation | Recent trips | Exponential-kernel Hawkes | One value per component or zone |
| Electromechanical | Rotor angle and speed, voltage | DAE, flagged samples only | `(δ, ω)` and algebraic `V` |

**Principle: augment the state until it is Markov.** Age, degradation, excitation and regime all become state variables. The whole system is then one Markov process, `Z = (X, Y, D, age, excitation, θ)`, which can be checkpointed, replayed and split for rare-event simulation. An exponential Hawkes kernel fits this directly: excitation decays by `e^{-γΔt}` and jumps by `α_ij` on a trip. A power-law kernel does not.

## Dependence structure

```mermaid
flowchart LR
  R[Weather and fuel regime] --> Y[Exogenous path Y]
  Y --> L[Load, renewables, ratings]
  Y --> Q[Failure and repair rates]
  TH[Fragility θ] --> Q
  D[Degradation D] --> Q
  L --> F[Network flows]
  F --> T[Thermal state]
  T --> D
  T --> Q
  Q --> S[Component Markov states]
  S --> F
  F --> E[Cascade excitation]
  E --> Q
  F -. flagged only .-> H[Swing DAE and energy H]
  H -. loss of synchronism .-> S
```

Given `(Y, θ, D)` and **before** any network feedback, component failures are conditionally independent:

```
P(X | Y, θ, D) = Π_i P(X_i | Y, θ_i, D_i)
```

Once flows redistribute, trips excite other trips and this product is wrong. Two consequences:

1. **Pre-cascade counts need no component sampling.** The number of failed units given `y` is Poisson-binomial, and its exact distribution comes from a short dynamic program. Average that over `y` and `θ`. This is Rao–Blackwellization, and it removes inner sampling noise from `P(>= k failures)`.
2. **Anything after the first redistribution must be simulated.**

## Transition kernels

**OU drivers.** Use the exact AR(1) step, not Euler, whenever coefficients are constant over a step:

```
T' = s(t+Δ) + b (T − s(t)) + sd · N(0,1),   b = e^{−κΔ},   sd² = σ²(1 − b²)/(2κ)
```

Correlate sites with one Cholesky factor of the innovation covariance. Independent site noise would erase the common mode the project exists to measure.

**Two-state units with repair.** With failure rate `λ` and repair rate `μ` held over the step:

```
P(up → down)  = λ/(λ+μ) · (1 − e^{−(λ+μ)Δ})
P(down → up)  = μ/(λ+μ) · (1 − e^{−(λ+μ)Δ})
```

This gives the state at the end of the step and hides any failure-and-repair inside it. Choose `Δ` so `(λ+μ)Δ` is small, or simulate event times.

**More states.** `P(Δ) = exp(QΔ)` by uniformization. Tabulate over a grid of `(y, D)`; this table is a good desktop cache artifact.

**Intensity.**

```
λ_i = λ0_i(age) · exp( β_N·x + β_X·y + β_NX·(x⊗y) + β_D D_i + θ_i ) + excitation_i
```

**Degradation.** Wiener drift (may recover) for heat rate, gamma increments (monotone) for wear, and the C57.91 aging integral driven by the simulated hot spot for transformers. Maintenance resets only the recoverable part. Built in [`pg-prob`](../../libs/pg-prob/README.md), except the thermal integral; there, a repair resets all wear.

## Hamiltonian layer

The classic network-preserving energy function for a lossless network with constant voltage magnitudes is

```
H(δ, ω) = ½ Σ_i M_i ω_i²  −  Σ_i P_i δ_i  −  Σ_{(i,j)} V_i V_j B_ij cos(δ_i − δ_j)
```

with `P_i` net injection, `M_i = 2 H_inertia / ω_s`, and angles relative to the centre of inertia.

- **Fixed inputs:** `dH/dt = −Σ D_i ω_i² <= 0`. Energy only decreases, so it works as a stability certificate.
- **Time-varying injections:** adds `−Σ Ṗ_i δ_i`. This is where exogenous drivers do work on the system.
- **Fast stochastic injections** of intensity `σ_i`: by Itô's formula,

```
dH = Σ_i ( −D_i ω_i² + σ_i² / (2 M_i) ) dt + Σ_i σ_i ω_i dW_i
```

**Limit state:** `g_H = H_crit − H(x_post-fault) <= 0`, with `H_crit` the energy at the controlling unstable equilibrium (a saddle of the potential).

**Link from energy to failure rate.** If `σ_i²/(2D_i) = T` is the same at every machine, the stationary density is proportional to `e^{−H/T}`, and for small `T` the escape rate from the operating point scales as `exp(−ΔH/T)`, where `ΔH` is the saddle height. That turns an energy margin into an intensity the Markov layer can use. With unequal `T_i` the formula is not exact; use a minimum-action path or direct simulation.

**Where this layer is not valid:** resistive networks with large transfer conductances (no exact energy function exists in general), inverter-dominated areas without a port-Hamiltonian model, and voltage collapse. There, `H` is a screening score and the DAE decides. Record which of the two produced each result.

**When it runs:** only for flagged samples. From minutes upward the network is quasi-static, and solving rotor dynamics for every scenario would waste nearly all of the compute.

## Limit states

| Limit state | `g` (failure when `<= 0`) | Layer |
| --- | --- | --- |
| Line thermal | `rating(y) − \|flow\|`, or `T_max − T_conductor` | DC screen, then thermal |
| Transformer | `Θ_max − Θ_hotspot` | Thermal |
| Voltage | `V − V_min`, `V_max − V` | AC |
| Synchronism | `H_crit − H` | Energy, then DAE |
| Frequency | `f − f_shed` | Aggregated swing, then DAE |
| Adequacy | `available − load − reserve` | Structure function |
| Wear-out | `D* − D` | Degradation |

Keep `g` as a signed, normalized margin, not a Boolean. Rare-event splitting, surrogates and sensitivities all need the distance to failure.

## Estimators

| Purpose | Estimator | Must report |
| --- | --- | --- |
| Ordinary probability | Weighted mean | Standard error across independent blocks |
| Failure counts | Poisson-binomial given `y`, averaged | Standard error over `y` |
| Rare event, light tail in `Y` | Importance sampling on `Y` | Effective sample size and largest weight share |
| Rare cascades | Multilevel splitting on a margin | Per-level survival, replicate variance |
| Common-mode share | Nested ANOVA | Bias-corrected estimate, below |

**Nested variance is biased if done naively.** With `M` inner samples per `y`, the variance of the per-`y` means overestimates the common-mode term:

```
E[ Var_y( mean_M ) ] = Var(E[X|Y]) + E[Var(X|Y)] / M
```

Subtract the within-`y` variance divided by `M`.

Model uncertainty (posterior of `θ`, `β`) is reported separately from Monte Carlo error. More scenarios shrink only the second. Built: `P̂_s` is the estimate from the scenarios that use posterior draw `s`, and the spread of `P̂_s` minus its sampling variance is the model's share.

## Corrections to the notes

Derived by reading the notes; no code was run.

| Notes say | Issue | Use instead |
| --- | --- | --- |
| The system is a piecewise-deterministic Markov process | A PDMP has deterministic flow between jumps; OU drivers diffuse | Stochastic hybrid system (switching jump diffusion) |
| Variance of per-`y` means is `Var(E[X\|Y])` | Biased upward by `E[Var(X\|Y)]/M` | Nested ANOVA correction |
| `ou_step` uses Euler–Maruyama | Avoidable discretization bias | Exact AR(1) step |
| `cox_step` failures are absorbing | No repair, so multi-week adequacy is wrong | Two-state or multi-state kernel |
| `cox_step` mask is one bit per *scenario*, but `count_failed_in_cutset` reads one bit per *component* | The layouts do not connect; the final loop would count the wrong axis | Bit-sliced evaluation, see [compute plan](plans/compute.md#data-layout) |
| One xorshift state per lane and thread | Results change with lane width and thread count | Counter-based RNG keyed by scenario |
| "AVX-512 + AMX" build machine, AMX for training | Neither target machine offers AMX, and the desktop has no AVX-512 | AVX2 and AVX-512 paths only |
| `∇_θ g` for `Var(g)` "comes free" from ANDES and PowerSimulationsDynamics.jl Jacobians | Both differentiate with respect to states and algebraic variables, not parameters ([ANDES](tools/andes.md), [PSID](tools/powersimulationsdynamics.md)) | Differentiate our own kernels with respect to `θ`, or use finite differences with common random numbers |
| Line flows are `F = PTDF · P` | Leaves out phase-shifter and shunt terms | Add the constant phase-shift flow and shunt injections |
| SUNDIALS IDA, PRAS, ANDES and others in the minimal stack | Superseded: templib tools are not dependencies | [Architecture](plans/architecture.md) |

## Open modelling questions

- **Canada is deferred.** Scope is the US for now ([scope.md](scope.md)).
- **Hydro.** Reservoir level and inflow need their own slow states; the notes do not cover them.
- **Fragility without GADS.** Open unit-level outage data exists for California (CAISO) and for reactors (NRC), and trips can be inferred from EPA hourly output ([data-us.md](data-us.md)). None gives labelled cold-weather failures for gas and coal units nationally, so results still need prior-sensitivity runs.
- **Cold and trips.** The trend of inferred trips with cold is weak and changes sign ([results](../../python/pgdb/README.md#the-success)). Causes of outages would be needed to say how much is cold and how much is planned.
- **Synthetic networks.** Real base cases are restricted. Line-level results on synthetic grids say nothing about real lines.
