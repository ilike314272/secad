# Developer guide

How the code is organized, how to change it, and how to know that a change is right. What comes next is in the [roadmap](roadmap.md). To use the program, see the [user guide](user-guide.md).

- [Set up](#set-up)
- [How the parts fit together](#how-the-parts-fit-together)
- [Where things are](#where-things-are)
- [What happens in a run](#what-happens-in-a-run)
- [Rules that must not break](#rules-that-must-not-break)
- [Recipes](#recipes)
- [Test](#test)
- [Measure speed](#measure-speed)
- [Data and training](#data-and-training)
- [The Elliott report](#the-elliott-report)
- [Style](#style)
- [Further reading](#further-reading)

## Set up

Install what the [user guide](user-guide.md#install-and-start) lists, plus [Node.js](https://nodejs.org/) 24 for the editor's tests. Then, from the repository root, run these one after another:

```powershell
python -m pip install -r requirements.txt
```
```powershell
cmake --preset clang
```
```powershell
cmake --build --preset clang
```
```powershell
ctest --preset clang
```

On Linux, the preset `gcc` (GCC 14 or later) works too. Use `clang` on Windows, not `cl` or `clang-cl`.

While you work on the editor, let the server read its files again on every request:

```powershell
python python/pgweb/server.py --dev --port 8137
```

After changing C or C++ code, rebuild and restart the server. After changing the editor, reload the page.

## How the parts fit together

```mermaid
flowchart TD
  subgraph Browser
    web[apps/web: editor, WebGL 2]
  end
  subgraph Python
    pgweb[pgweb: server]
    pgdb[pgdb: database, training]
    pgprob[pgprob: fits, MCMC, networks]
    pggrid[pggrid: network analysis]
  end
  subgraph C++
    mc[pg-mc: Monte Carlo engine]
    prob[pg-prob: distributions, learning]
    grid[pg-grid: power flow, dynamics]
    math[pg-math: SIMD kernels]
  end
  web -- protobuf over HTTP --> pgweb
  pgweb --> mc
  pgweb --> pgprob
  pgdb -- writes studies --> web
  pgdb --> pgprob
  pgprob --> prob
  pggrid --> grid
  mc --> prob
  mc --> grid
  prob --> math
  grid --> math
  mc --> math
```

- **Dependencies point down only.** `pg-grid` and `pg-prob` never include each other; `pg-mc` joins them.
- **Each C++ library has a plain C interface,** one header in `include/`. Python calls it through `ctypes`, so there is nothing to compile for Python.
- **One schema, [`proto/study.proto`](../proto/study.proto), is the contract** between editor, server, engine and training.
- **`pg-math` has no dependencies.** The engine uses only the three libraries above and the system's threads.

## Where things are

| Folder | Contents | Start reading at |
| --- | --- | --- |
| [`libs/pg-math`](../libs/pg-math/README.md) | Kernels in scalar, AVX2 and AVX-512 versions, some in assembly | `include/pgmath/pgmath.h` |
| [`libs/pg-grid`](../libs/pg-grid/README.md) | Sparse LU, DC and AC flow, outages, dispatch, stability, ratings | `include/pggrid/pggrid.h` |
| [`libs/pg-prob`](../libs/pg-prob/README.md) | Distributions, fits, wear, MCMC, regimes, networks, SDEs | `include/pgprob/pgprob.h` |
| [`libs/pg-mc`](../libs/pg-mc/README.md) | The engine | `src/engine.cpp` |
| [`python/pgweb`](../python/pgweb/README.md) | Server without a framework, engine binding, example studies | `server.py`, `engine.py` |
| [`python/pgprob`](../python/pgprob/README.md) | Fits from Python and the command line | `series.py`, `stress.py`, `hazard.py`, `learn.py` |
| [`python/pggrid`](../python/pggrid/README.md) | Network analysis, MATPOWER import | `case.py` |
| [`python/pgdb`](../python/pgdb/README.md) | Database, trip model, joint model, Elliott study | `build.py`, `joint.py`, `elliott.py` |
| `python/pgfit` | Download of public data | `download_us.py` |
| `apps/web` | Editor: plain JavaScript modules, no build step | `main.js`, `panels.js`, `model.js`, `view.js` |
| `proto`, `tools/protogen.py` | Schema, and the generator of its three codecs | `study.proto` |
| `tests`, [`benchmarks`](../benchmarks/README.md) | | `test_engine.py`, `run.py` |
| [`docs/agents`](agents/README.md) | Design notes, model specification, data sources, plans | `README.md` |

`templib/` and `data/` are local and ignored by git. `templib/` holds copies of other power-system programs, kept for comparison. **Nothing may link, import or ship from it.**

## What happens in a run

1. The editor encodes its `Study` object and posts it to `/api/run`. The server passes the bytes to the engine unread.
2. `Plan` in `engine.cpp` checks the study, resolves ids to positions, and prepares whatever is the same for all scenarios: the factorized network, transition tables, distributions.
3. Scenarios are split into **blocks** of 8 to 128. Each thread takes the next free block and steps all its scenarios together, so every kernel works on whole arrays.
4. One step draws the drivers, then failures and repairs, then wear, solves the flow, lets overloaded lines trip until nothing changes, and updates temperatures. The [engine's README](../libs/pg-mc/README.md#what-one-step-simulates) has the details.
5. Each block keeps its own sums. They are merged in block order.
6. The `Result` goes back as bytes, and the editor decodes and draws it.

If you change the order or the number of random draws, results change. That is allowed, but say so, and compare old and new within their standard errors.

## Rules that must not break

| Rule | Why | Checked by |
| --- | --- | --- |
| **Same bits on every instruction set.** Write each FMA out, use the library's own `exp` and `log`, sum in the fixed lane order | A result computed on one machine can be checked on another | `pgmath` test |
| **Results do not depend on the number of threads** | Debugging, caching, trust | `test_engine.py` |
| **A random draw depends only on seed, scenario, step and element** | Any scenario can be replayed alone | `test_engine.py` |
| **Assembly has a C++ twin with the same bits** | Otherwise nobody can check it | `pgmath` test |
| **Never reuse or renumber a protobuf field** | Saved studies depend on the numbers | Review |
| **Failure to converge, islands and iteration limits are results,** never dropped scenarios | Dropping them hides the worst cases | Review |
| **Every probability comes with its error** | | Review |
| **Uri and Elliott are never used for fitting** | They are the only severe tests we have. The Elliott report fits on Uri, which came before | `build.py`, review |
| **No code from GPL programs,** such as ANDES | This project is Apache 2.0 | Review |

## Recipes

### Add a kernel to pg-math

1. Add a line to `src/kernels.def`.
2. Write the body once in `src/kernels.inl`, on logical vectors of 8 doubles. It is compiled for every instruction set.
3. Declare it in `include/pgmath/pgmath.h`, with its accuracy and what it does with special values.
4. Add it to `run_all` in `tests/test_pgmath.cpp`, which compares all versions bit by bit, and add an accuracy check.
5. Time it in `bench/bench_pgmath.cpp`.

Write assembly only if the compiled version leaves something to gain. Often it does not: see [the measurements](../libs/pg-math/README.md#is-the-assembly-worth-it).

### Add a field to the study

1. Add it to `proto/study.proto` with the next free number. Choose its meaning so that **0 is the old behavior**, because old studies do not have it.
2. Generate the codecs:

   ```powershell
   python tools/protogen.py
   ```
3. Check its range in `Plan`, with an error message that names the element.
4. Use it in the engine, and add an input in `apps/web/panels.js`.
5. Add a test to `test_engine.py`, against a closed form if there is one.

### Add a measure that a question can use

1. Add it to `enum Quantity` in the schema, and generate.
2. In `engine.cpp`, resolve its element in `Plan`, and return its values for a block where the other quantities are returned.
3. Describe it in `QUANTITIES` in `apps/web/model.js`: label, unit and kind of element. The editor builds its form from that.

### Add a kind of weather process

Put the step in `pg-math` if it runs for many scenarios at once, the fit in `pg-prob` and `pgprob/stress.py`, and a message next to `DriverRegime` and `Garch` in the schema. Test the fit by recovering known parameters from simulated data, and the step by its long-run mean and variance.

### Fit another utility

`python/pgdb/joint.py` starts with `STATE`, `AUTHORITY` and `UTILITIES`. Change them and write to another file with `--study`. Then check three things that differ between areas: net imports on ordinary days, demand that others supply inside the same balancing area, and units whose output is not in the EPA data.

## Test

```powershell
ctest --preset clang
```

| Suite | Checks |
| --- | --- |
| `pgmath` and its variants | Accuracy against reference values, equal bits across instruction sets, AVX-512 in an emulation |
| `engine` | Closed forms, exact enumeration of small systems, threads, sampling corrections |
| `stress` | `P(X, Y)`, regimes, GARCH, uncertain numbers, the Kentucky study |
| `grid` | Power flow, outages against full solutions, dispatch, stability |
| `prob`, `learn` | Fits and samplers against SciPy and known answers |
| `server`, `codec`, `editor` | HTTP, the three codecs against each other, editor logic |
| `database` | Built on a small made-up data set; skipped without DuckDB and FAISS |

Run one suite with `ctest --preset clang -R engine`, or one Python file directly:

```powershell
python -m unittest discover -s tests -p test_engine.py
```

Tests that need MATPOWER case files look in `PG_CASES` or `templib/`, and are skipped without them. GitHub Actions runs everything on Linux with GCC and Clang, and on Windows with Clang.

**Good tests here compare with something independent:** a closed form, an exact enumeration, SciPy, or the same event sampled in two ways. A test that only repeats today's output protects mistakes.

**For a change in the editor,** also look at it in a browser, with the nine-bus and the Kentucky example, at a small and a large window.

## Measure speed

```powershell
python benchmarks/run.py engine
```

Close other programs, and run old and new code in turn, several times. Compare results bit by bit before you compare times. Desktop numbers are in [benchmarks](../benchmarks/README.md).

Where the engine's speed comes from, in order: many scenarios per block, blocks that fit in a core's cache, one factorization for all scenarios, then assembly.

## Data and training

Only needed if you want to fit models again. The database takes a few gigabytes, the raw files it needs about 10 GB more.

```powershell
python python/pgfit/download_us.py --dry-run
```

This lists what would be downloaded. [data-us.md](agents/data-us.md#download-scripts) says what each set is for. Then, in order:

| Command | Does | Time on the desktop |
| --- | --- | --- |
| `python python/pgdb/build.py` | Builds `data/ml` | About 10 minutes |
| `python python/pgdb/fit.py` | Trip model for every unit and day | 4 minutes |
| `python python/pgdb/joint.py` | `P(X, Y)` for Kentucky; writes the editor's example | About a minute |
| `python python/pgdb/elliott.py` | Numbers and figures of the Elliott report | About a minute and a half |

Training gives the same bytes every time. If `kentucky.pgstudy` changes without a reason you know, something is wrong.

## The Elliott report

| File | Contents |
| --- | --- |
| [`docs/elliott/report.pdf`](elliott/report.pdf) | The report |
| `docs/elliott/report.tex` | Its source, with the figures drawn by pgfplots |
| `docs/elliott/results/` | Written by `elliott.py`: tables for the figures, and `numbers.tex` with every number in the text |
| [`python/pgdb/elliott.py`](../python/pgdb/elliott.py) | The analysis. Figures from official reports are constants at the top, with page numbers |

To typeset it, run this twice in `docs/elliott` with a LaTeX installation such as MiKTeX or TeX Live:

```powershell
pdflatex report.tex
```

If a run changes the numbers, read the text again. It describes them in words that may no longer fit.

## Style

- **C++20 and C11**, 2-space indent, lines as long as they read well. **Python** with standard-library modules first. **JavaScript** without packages.
- Short names for short lives, full words for anything public. Comments say why, not what.
- Errors tell the user what is wrong with which element, and what would be valid.
- No new dependency without a strong reason. `requirements.txt` lists five packages at run time and one for tests.
- Documentation: plain words, short sentences, a table where it helps. Give a number with its date and machine. Say what was **not** checked.

## Further reading

| Page | Contents |
| --- | --- |
| [Roadmap](roadmap.md) | What is built, what comes next and why |
| [Model specification](agents/model.md) | The mathematics behind the engine |
| [Architecture plan](agents/plans/architecture.md) | Modules, interfaces, artifacts |
| [Compute plan](agents/plans/compute.md) | Desktop and EPYC |
| [Browser graphics](agents/plans/webgl.md) | Drawing results of large runs |
| [US data](agents/data-us.md) | Sources, sizes, traps, licenses |
| [Why not an existing tool](agents/limitations.md) | Nine programs compared with this task |
