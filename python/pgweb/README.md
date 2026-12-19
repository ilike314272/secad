# Grid editor and server

Draw a network, set the weather and the question, and run it. The server is Python's standard library plus the protobuf runtime: no web framework. The editor is plain JavaScript modules and WebGL 2, with no packages and no build step.

```powershell
python python/pgweb/server.py
```

Then open http://127.0.0.1:8080. Build the [engine](../../libs/pg-mc/README.md) first. To start from a real network, [import a MATPOWER case](../pggrid/README.md).

**There is no sign-in.** Anyone who can reach the port can run calculations and change saved studies, so it listens on this computer only. Put it behind a proxy that authenticates people before using `--host` and `--allow-host`.

## How a run travels

```mermaid
flowchart LR
  editor[Editor: Study object] -- protobuf --> server[Python server]
  server -- same bytes --> engine[pg-mc, releases the GIL]
  engine -- protobuf Result --> server --> editor
```

[`proto/study.proto`](../../proto/study.proto) is the single schema. After changing it, run:

```powershell
python tools/protogen.py
```

That writes the Python, C++ and JavaScript codecs. It does not need `protoc`. If `protoc` is on the PATH, the tests also check that both read the schema identically.

`POST /api/fit` takes a `FitRequest` with a time series and returns a `FitResult`. It runs [`pgprob`](../pgprob/README.md).

## Where inputs go in the editor

| Input | Place |
| --- | --- |
| Exogenous: weather drivers, correlations, observed paths | **Weather** tab |
| Endogenous: ratings, failure and repair, wear, thermal lag, weather effects | **Network** tab, after selecting an element |
| Conditions `X` and `Y`, scenarios, steps, seed | **Question** tab |
| Time-series data, as a CSV file | **Fit to a data file**, next to a driver or a component's wear |

For each driver, choose a distribution yourself or let the data choose. For wear, the fit gives the rate, its uncertainty, the process and the remaining life of each unit. Nothing changes in the study until you accept the fit.

The nine-bus example uses a textbook layout with **made-up** ratings, failure rates and weather effects. Its percentages say nothing about a real grid.

## Server design

- HTTP/1.1 is parsed on asyncio protocols. Files are compressed once at start and sent from memory; repeated identical requests skip parsing.
- `--workers N` starts several processes. On Linux each has its own listening socket (`SO_REUSEPORT`); on Windows they share one.
- Runs go to a thread pool. Eight may wait; after that the answer is 503. Closing the page cancels its run.
- Requests from other sites are refused by Host, Origin and content type.
