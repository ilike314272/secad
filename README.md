# us-ca-powergrid-ml

**How likely is it that a power grid copes with stress?** Draw a network, describe the weather and how equipment fails, ask a question, and get a probability with its uncertainty.

![The editor after a run: a nine-bus network with colored line loadings, and the probability that two generators fail and load goes unserved in a cold spell](docs/images/results.png)

The program estimates

```
P(X, Y)  =  P(X | Y)  ×  P(Y)
```

where `Y` is stress from outside, such as a cold spell, and `X` is what you need to hold inside the grid, such as "everyone is served". Both may be lists of conditions. It plays the period through many thousand times with random weather, failures, repairs, wear and cascading line trips, and counts.

## What is in it

- **An editor** in the browser for the network, the weather and the question
- **A Monte Carlo engine** in C++ with AVX2, AVX-512 and assembly kernels of its own: 100,000 scenarios of 48 hours on nine buses in 0.1 seconds on a desktop
- **Models fitted to public US data** since 1995: weather regimes, unit trips by temperature, demand, with the uncertainty that the data leave
- **Network analysis** from Python: AC and DC power flow, outages, dispatch, stability, adequacy

No power-system package and no web framework is needed.

## Quick start

You need Python 3.14, CMake, Ninja and Clang; the [user guide](docs/user-guide.md#install-and-start) has the details. Run these one after another:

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
python python/pgweb/server.py
```

Open http://127.0.0.1:8080, choose **Open**, then **Nine-bus example**, then **Run**.

## Does it work? A test on a real storm

<a href="docs/elliott/report.pdf"><img src="docs/images/report.png" alt="First page of the report Winter Storm Elliott in Kentucky" width="300" align="right"></a>

On 23 December 2022, two Kentucky utilities had to cut power in rotation. We fitted the models only to data from before that month and gave them the temperatures that came.

| | |
| --- | --- |
| Chance the model gave that own units cover demand | **97%** |
| What happened | **1,437 MW short** at the peak |
| Chance after entering the losses reported later | **15%** |

The cold was not the surprise; the model expects such a winter about once in 11 years. It was too confident because it lacks failures that hit many units at once and units that only lose part of their output.

**[Read the report (PDF, 8 pages)](docs/elliott/report.pdf)**, or repeat the analysis with [`elliott.py`](python/pgdb/elliott.py).

<br clear="right">

## Before you rely on a result

- **This is a research tool.** Results are not blackout forecasts and do not replace planning studies.
- A credible range covers what the data leave open *within* the model, not causes that the model lacks.
- Trips are inferred from hourly output, not reported. Real transmission networks are not public; the nine-bus example is made up.
- The AVX-512 code has not run on a real processor yet.
- The server has no sign-in. Keep it on your own computer.

## Documentation

| | |
| --- | --- |
| [User guide](docs/user-guide.md) | Install, first run, reading results, your own studies and data |
| [Developer guide](docs/developer-guide.md) | Architecture, rules, recipes, tests, training |
| [Roadmap](docs/roadmap.md) | What is built, what comes next and why |
| [Winter Storm Elliott](docs/elliott/report.pdf) | The case study |
| [Design notes](docs/agents/README.md) | Model specification, data sources, comparison with other tools |

The long-term aim is the US and Canada. For now, it covers the United States.

## License and data

Code: [Apache License 2.0](LICENSE). Data come from the US Energy Information Administration, the Environmental Protection Agency and the National Oceanic and Atmospheric Administration, largely through the [Public Utility Data Liberation project](https://catalyst.coop/pudl/) of Catalyst Cooperative. They are not part of this repository; [each has its own terms](docs/agents/data-us.md#licences).
