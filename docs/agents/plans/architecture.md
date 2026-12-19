# Architecture plan

Status: plan, except the parts marked BUILT below. [`pg-math`](../../../libs/pg-math/README.md) covers what this plan first split into `pg-simd`, `pg-rng` and `pg-linalg`. Its AVX-512 path still needs a run on EPYC.

## Decisions

| Decision | Reason |
| --- | --- |
| No templib tool is a build or run-time dependency | See [limitations.md](../limitations.md) |
| Core in C++20 with a C ABI | One source for AVX2, AVX-512 and WebAssembly; callable from Python and the server |
| Python only for fitting and data preparation | Never inside the Monte Carlo loop |
| Immutable, content-addressed artifacts connect everything | Desktop, EPYC and web never need to be online together |
| Static web app first, server optional | Published results are read-only files |

General numerical libraries (BLAS, a sparse LU) are allowed behind an interface, because the decision concerns the power-system applications and SUNDIALS in templib. `pg-math` now has its own matrix multiply, dense factorizations and stiff solver, and `pg-grid` its own sparse LU.

## Layout

```
libs/
  pg-math      BUILT: vector math, Philox, linear algebra, ODE steps, bit sets, losses
  pg-exo       OU, jump diffusion, regimes, spatial correlation
  pg-markov    two-state, multi-state, semi-Markov age, Hawkes excitation
  pg-prob      BUILT: distributions, series fits, Wiener and gamma wear, first passage (was pg-degrade); MCMC, count models, networks, SDEs
  pg-grid      BUILT: sparse LU, DC, PTDF/LODF, islanding, AC, dispatch; also swings, energy function, ratings, adequacy
  pg-dyn       detailed machine and inverter models; the classical model is in pg-grid
  pg-limit     limit states as signed margins, structure functions
  pg-mc        BUILT: study engine with drivers of any distribution, regimes, GARCH, uncertain numbers, outages, wear, DC or AC flow, cascades, importance sampling
  pg-io        artifacts, manifests, tiles
apps/
  pg-cache     desktop: builds cache artifacts
  pg-run       EPYC: runs Monte Carlo from a manifest
  web          BUILT: WebGL grid editor; the replay viewer is still a plan
python/
  pggrid       BUILT: network analysis from Python, MATPOWER case import
  pgprob       BUILT: fits drivers, wear and failures to data; rare events, sensitivity, intervals; regimes, GARCH, MCMC, networks
  pgfit        fitting and data preparation, writes artifacts
  pgweb        BUILT: web server without a framework, engine binding
  pgdb         BUILT: Parquet, DuckDB and FAISS database, trip model, joint model of one utility, Elliott study
  pgref        offline comparison with templib tools; never shipped
proto/         BUILT: study and result schema
benchmarks/    BUILT
tests/         BUILT
```

The first `pg-mc` contains simple versions of the process models itself. They move into their own libraries when a second user needs them.

## Dependency rules

```mermaid
flowchart TD
  math[pg-math] --> exo[pg-exo]
  math --> markov[pg-markov]
  math --> prob[pg-prob]
  math --> grid[pg-grid]
  grid --> dyn[pg-dyn]
  dyn --> limit[pg-limit]
  exo --> mc[pg-mc]
  markov --> mc
  prob --> mc
  limit --> mc
  io[pg-io] --> mc
  mc --> cache[pg-cache]
  mc --> run[pg-run]
  mc --> wasm[WebAssembly build]
  io --> server[pg-server]
  wasm --> web[pg-web]
  server -. files or HTTP .-> web
```

1. Dependencies point one way. `pg-exo`, `pg-markov`, `pg-prob` and `pg-grid` never include each other; `pg-mc` joins them.
2. Libraries do no I/O, start no threads and own no global state. They work on caller-owned blocks. Only `pg-mc` schedules and only `pg-io` touches storage.
3. `pg-web` sees tiles and the WebAssembly interface, never engine internals.
4. A process model, limit state or estimator can be added without editing `pg-mc`, through the interfaces below.
5. Continuous integration fails if a target links anything under `templib/`.

## Interfaces

Called once per block, so virtual dispatch cost is negligible. Sketch:

```cpp
struct BlockCtx { uint64_t first_scenario; uint32_t count; uint32_t step; double dt; StreamKey key; };

struct Process {                         // OU, Markov chain, degradation, Hawkes
  virtual StateLayout layout() const = 0;                    // variables it owns
  virtual void init(const BlockCtx&, StateView) const = 0;
  virtual void step(const BlockCtx&, ConstStateView in, StateView own) const = 0;
};
struct LimitState {                      // margin <= 0 means failed
  virtual void margin(const BlockCtx&, ConstStateView, double* g) const = 0;
};
struct Estimator {
  virtual void observe(const BlockCtx&, ConstStateView, const double* log_w) = 0;
  virtual void merge(const Estimator&) = 0;                  // in block-id order
};
```

Each process declares what it reads and writes. `pg-mc` sorts them at startup and rejects undeclared cycles. The one intended cycle, flow → trip → flow, is an explicit inner loop with an iteration limit. Reaching the limit is recorded as its own outcome, not dropped.

## Artifacts and cache

| Artifact | Built by | Used by |
| --- | --- | --- |
| `params`: seasonal, OU, tail, fragility draws | `pgfit` on desktop | `pg-run`, WebAssembly |
| `network`: case, ordering, factors, PTDF/LODF rows | `pg-cache` | `pg-run` |
| `tables`: transition matrices, ratings, energy barriers | `pg-cache` | `pg-run`, WebAssembly |
| `surrogate`: weights and validity region | `pgfit` on desktop | `pg-run` |
| `blocks`: per-block estimator states | `pg-run` | merge step |
| `result`: merged estimates and replay ids | `pg-run` | `pg-cache`, web |
| `tiles`: GPU-ready textures | `pg-cache` | `pg-web` |

**Key:** a hash of schema version, kernel version, all input hashes and parameters. Nothing is overwritten. If an input changes the key changes, so a stale cache cannot be used by accident.

**Manifest:** inputs, units, build id, instruction set, precision tier (`bitwise` or `tolerance`), seed range, data licences and attribution. `pg-run` refuses a manifest with missing or mismatched hashes.

**Formats:** JSON manifest, raw little-endian arrays aligned to 64 bytes for memory mapping, Parquet for tables people will query. Write to a temporary name, then rename.

## Data flow

```mermaid
sequenceDiagram
  participant D as Desktop (pgfit, pg-cache)
  participant O as Object storage
  participant E as EPYC (pg-run)
  participant W as Browser (pg-web)
  D->>O: params, network, tables + manifest
  E->>O: fetch and verify
  E->>E: Monte Carlo blocks
  E->>O: blocks, result
  D->>O: fetch result
  D->>O: tiles
  W->>O: tiles only
```

## Server

[`pgweb`](../../../python/pgweb/README.md) is a local server: it has no sign-in and computes on the machine it runs on. The points below are for a public one, which does not exist yet.

- Read endpoints return immutable artifacts by hash, cached indefinitely.
- `POST /runs` accepts a manifest reference, not arbitrary parameters, and needs authentication and a spending limit, because it starts a paid instance.
- The public server never computes. It queues work for `pg-run`.

## Verification

| Level | Check |
| --- | --- |
| Kernels | Scalar against SIMD; known distributions |
| Processes | OU stationary moments, two-state availability `μ/(λ+μ)`, Wiener first-passage mean |
| Network | Kirchhoff residuals; LODF against a full re-solve with the line removed |
| Dynamics | Energy conserved at zero damping, and falling under damping; one-machine equal-area criterion |
| Joint probability | Exact enumeration of `2^n` states on a small system |
| Estimators | Importance sampling and splitting against brute force at moderate probability |
| System | Offline comparison with templib tools, through `pgref` |
| Reality | Hold out Uri (2021) and Elliott (2022) entirely |

[interoperability.md](../interoperability.md#offline-reference-use) says which tool can check which quantity.

## Milestones

| # | Deliverable | Done when |
| --- | --- | --- |
| 1 | `pg-math` | AVX2 and scalar match: **done**. AVX-512 checked on an EPYC instance: open |
| 2 | `pg-exo`, `pg-markov`, `pg-prob`, estimators | `pg-prob`: **done**, checked against closed forms and SciPy. The rest is still inside `pg-mc` |
| 3 | `pg-grid` DC, LODF, islanding | Matches a full re-solve: **done** on `case118` and `case300` |
| 4 | `pg-io`, `pg-cache`, `pg-run` | Artifact built on the desktop runs unchanged on EPYC |
| 5 | Cascades, rare events | Tested on `case39` and `case_ACTIVSg2000`, which have line ratings (`case118` has none). Splitting agrees with brute force; random audit of unflagged scenarios reported |
| 6 | `pg-web` with tiles | Replay meets the [WebGL budgets](webgl.md#budgets) |
| 7 | AC, energy function, swing DAE | Equal-area and energy checks: **done** for classical machines. AC flow matches stored solutions of five cases: **done**. Detailed models and comparison with templib tools: open |
| 8 | Elliott study | Held-out evaluation published with uncertainty: **done** for one utility, [report](../../elliott/report.pdf). It sets the order of the [roadmap](../../roadmap.md) |

Milestone 2 already answers the notes' hook question, independent against weather-conditioned `P(>= k)`, without any network model.

## Risks

| Risk | Response |
| --- | --- |
| Inferred trips from hourly output are mislabelled | Vary the labelling rule; check it against CAISO, where causes are known; see [data-us.md](../data-us.md#traps) |
| Fragility data is too sparse to identify weather effects | Prior-sensitivity runs; report intervals, not points |
| Our own DAE solver is subtly wrong | Keep it narrow (swing plus algebraic network); compare offline before use |
| Screening discards scenarios that would fail | Random audit at every level |
| EPYC time spent on debugging | Everything runs first on the desktop with few blocks |
| Copyleft code leaks in | `pgref` is isolated and never shipped; see [licences](../limitations.md#licences) |
