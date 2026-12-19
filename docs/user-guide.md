# User guide

How to ask a question about a power grid and read the answer. For how the program works inside, see the [developer guide](developer-guide.md).

- [The idea in one minute](#the-idea-in-one-minute)
- [Install and start](#install-and-start)
- [First run: the nine-bus example](#first-run-the-nine-bus-example)
- [Read the results](#read-the-results)
- [Build your own study](#build-your-own-study)
- [Use your own data](#use-your-own-data)
- [The Kentucky example](#the-kentucky-example)
- [Real networks](#real-networks)
- [Common tasks](#common-tasks)
- [What not to conclude](#what-not-to-conclude)
- [When something goes wrong](#when-something-goes-wrong)
- [Words used here](#words-used-here)

## The idea in one minute

You describe three things:

1. **A network** of buses, lines, generators and loads, and how each part fails and is repaired.
2. **The weather**, or anything else from outside that the grid cannot influence.
3. **A question**, such as "what is the chance that 50 MW or more goes unserved, if it gets colder than −15 °C?"

The program plays the period through many thousand times. Each time, weather and failures take a different random course. The answer is the share of those scenarios in which your conditions hold.

In symbols, `X` is what you ask about and `Y` is what you take as given:

```
P(X, Y)  =  P(X | Y)  ×  P(Y)
both happen   X if Y      Y happens
```

You get all three numbers from one run.

## Install and start

You need [Python](https://www.python.org/downloads/) 3.14, [CMake](https://cmake.org/download/) 3.21 or later, [Ninja](https://ninja-build.org/) and a C++ compiler:

- **Windows:** [LLVM/Clang](https://releases.llvm.org/), plus the C++ workload of the Visual Studio Build Tools for the system libraries.
- **Linux:** Clang, or GCC 14 or later. With GCC, write `gcc` instead of `clang` below.

The processor must be x86-64. From the project folder, run these one after another:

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

Then open http://127.0.0.1:8080 in a browser. Stop the server with Ctrl+C. If port 8080 is taken, add `--port 8090`.

The server has no sign-in. It answers only this computer unless you tell it otherwise, and you should leave it that way.

## First run: the nine-bus example

1. Choose **Open**, then **Nine-bus example**. You see a small textbook network: three generators, three loads, nine buses.
2. Open the **Question** tab. It asks for the chance that at least two generators are out *and* at least 50 MW is unserved, given that the temperature falls to −15 °C or less.
3. Choose **Run**. The answer appears in well under a second.

![The nine-bus example after a run. The sheet shows each line's loading in color; the Results tab shows 3.95%.](images/results.png)

The ratings and failure rates in this example are **made up**. Use it to learn the program, not to learn about a real grid.

## Read the results

| Part | What it tells you |
| --- | --- |
| **Large number** | `P(X \| Y)`: the chance that all your conditions hold, among scenarios where the givens hold |
| **± standard error** | Sampling noise. Four times the scenarios halve it |
| **Success and stress** | `P(Y)`, `P(X \| Y)` and their product |
| **90% credible** | Only if the study was fitted to data: what the limited data leave open. More scenarios do not shrink it |
| **Each condition alone** | Which of your conditions is the hard one |
| **When all conditions hold at once** | The chance at each moment of the period |
| **Chart for each condition** | The middle 90% of scenarios over time, and the answer had you asked about another value |
| **Stress × success** | How likely each level of weather is, and how much of it the system survives |
| **What the answer depends on** | Which driver matters most |
| **Lines, generators** | How often each is loaded, overloaded or out, and the answer in scenarios where it was out |

**Colors on the sheet** show peak loading. Choose overload or outage risk instead under **Colour the sheet by**.

Three things to keep in mind:

- **No event seen does not mean impossible.** The program then shows an upper bound instead of 0.
- **"Answer if out" is not a cause.** Bad weather takes out generators and raises demand at once.
- **"Had you asked about another value"** is rough below 2.5% and above 97.5%. For a rare threshold, set it and run again.

## Build your own study

Choose **New**, then work from left to right through the tabs.

### Draw the network

Pick a tool on the left. Click the sheet to place a bus. Click a bus to connect a generator or load to it. For a line or transformer, click one bus and then the other.

| Key | Does | Key | Does |
| --- | --- | --- | --- |
| V | Select | F | Fit everything into view |
| H, or hold Space | Pan | + and − | Zoom |
| B | Bus | Arrow keys | Move the selection, or the view |
| L, T | Line, transformer | Delete | Remove the selection |
| G, D | Generator, load | Esc | Cancel, or back to Select |
| Ctrl+Z, Ctrl+Y | Undo, redo | Ctrl+S, Ctrl+Enter | Save, run |

### Describe each part

Select an element and fill in the **Network** tab.

![The Network tab for a transformer, with its reactance, rating, protection, temperature and failure rate](images/branch.png)

| Setting | Meaning |
| --- | --- |
| **Rating** | What a line may carry. 0 means no limit |
| **Protection trips at** | The line opens at this percentage of its rating, and the flow moves elsewhere. This is how cascades start. 0 means never |
| **Failures per year**, **Mean repair time** | In normal conditions. A repair time of 0 means no repair within the study |
| **Weather effect on failures** | A log failure rate of 0.1 for each °C below 0 °C multiplies the rate by `e^(0.1 × 10)` = 2.7 at −10 °C |
| **Weather effect on rating, capacity or demand** | A percentage for each unit. −0.5% for each °C above 25 °C takes 5% off at 35 °C |
| **Wear over time** | Slow damage that raises the failure rate, or fails the part at a limit |
| **Out of service at the start** | For a unit that you know is broken |

### Describe the weather

On the **Weather** tab, a **driver** is anything from outside: temperature, wind, a price, the general level of demand. Each has an average, a daily and perhaps a yearly cycle, and a random deviation that fades over the number of hours you set.

**Deviation moves as** chooses the kind of randomness:

| Choice | Use for |
| --- | --- |
| **One process** | Most drivers. You can also choose its distribution, such as Weibull for wind |
| **Regimes that switch** | Weather that stays cold or mild for days at a time |
| **Bursts (GARCH)** | Values with quiet and wild periods |

To replay a real event, enter it under **Known path**, one value per time step. The answer is then conditional on that path.

### Ask the question

![The Question tab with two conditions](images/question.png)

- **Probability that** holds the conditions you ask about. *All* of them must hold.
- **Given that** holds what you take as known. Leave it empty to ask about the whole range of weather.
- Each condition has a time: **at some point**, **the whole time**, or **at the end**.

| To ask | Set |
| --- | --- |
| Will everyone be served? | Unserved load, at most 0 MW, the whole time |
| Will two units fail together? | Number of generators out, at least 2, at some point |
| Will this transformer overload in a cold spell? | Line loading, at least 100%, at some point; given temperature, at most −15 °C, at some point |
| Will the insulation last the year? | Line wear, at most your limit, at the end |

Under **Simulation**:

- **Scenarios:** 100,000 gives a chance of about 5% to within ±0.07 percentage points. Rare events need more.
- **Time steps and their length:** 48 steps of 1 hour are two days.
- **Compute voltages and losses** is needed for voltage questions and costs 6 to 25 times as much time.
- **Boost rare failures** finds rare joint outages sooner. The answer stays correct.

### Save and share

**Save** keeps the study on the server. **Download** gives you a `.pgstudy` file that anyone can open with **Open a file**. Unsaved work is kept in your browser until you return.

## Use your own data

**For weather:** choose **Fit to a data file** next to a driver and pick a CSV file with a column of times and one of values. The program fits the average, the cycles and the randomness, and shows how well they match.

**For wear:** choose the same next to **Wear over time**. The file needs times and readings. It may also name the unit, mark maintenance, and hold a column such as load whose effect should be removed. You get the rate of wear and the remaining life of each unit.

Nothing changes in your study until you choose **Use this fit**. Before you do, look at the check on the last 30% of the data: if a 90% band covers much less than 90% of it, the past does not describe the future. Common reasons are a trend or a missing yearly cycle.

The same fits and more run from the command line; see [pgprob](../python/pgprob/README.md).

## The Kentucky example

**Open**, then **Kentucky, from data**, loads a study fitted to real weather, generating units and demand. It asks: if one day in mid-January falls to −15 °C or less, can the units of Louisville Gas & Electric and Kentucky Utilities cover their area's demand on all 14 days without imports?

![The Kentucky study after a run: 30 units, P(Y) 21.8%, P(X | Y) 70.4% and P(X, Y) 15.4%, each with a credible range](images/kentucky.png)

**Do not read this as the risk of a blackout.** It leaves out imports, which this area normally has, and it leaves out failures that hit many units at once.

We tested the same kind of model on the one day when this area did run short, 23 December 2022. It was far too confident. The [Winter Storm Elliott report](elliott/report.pdf) shows by how much and why, and is worth reading before you rely on any result of this program.

## Real networks

The editor can open networks in the MATPOWER case format. Convert the file first:

```powershell
python python/pggrid/case.py case39.m --study case39.pgstudy --ac --failures 8
```

Then use **Open a file**. Case files hold no failure rates, so you choose them; here, 8 failures per generator and year. Publicly available case files are usually simplified or synthetic networks.

## Common tasks

| You want to | Do this |
| --- | --- |
| Make an answer more precise | Raise **Scenarios** |
| Find a rare joint outage | Set **Boost rare failures** to 10 or so, and check the standard error |
| Replay a real storm | Enter its values under **Known path** |
| Start with a unit already broken | Tick **Out of service at the start** |
| See what a weaker line would do | Change its rating, run, undo, run |
| Compare two versions | **Download** each under its own name |
| Use it from Python | `engine.run(study)` in [`pgweb/engine.py`](../python/pgweb/engine.py); [`examples.py`](../python/pgweb/examples.py) builds a study in code |

The same study, seed and scenarios always give the same answer, on any supported processor and any number of threads.

## What not to conclude

- **A credible range covers only what is in the model.** It does not warn you about a cause that the model lacks. In the Elliott test the range was 96 to 98%, and the day was a failure.
- **Units fail independently, apart from the drivers you give them.** If several depend on one pipeline or one site, give them a shared driver, or your answer will be too optimistic.
- **Units are either fully on or fully off.** Reduced output must be entered as less capacity.
- **Nothing is dispatched around an overload.** Operators would act; the simulation does not.
- **This is a research tool.** It is not a substitute for a utility's own planning studies.

The full list is in [pg-mc](../libs/pg-mc/README.md#limits).

## When something goes wrong

| Message or symptom | Do this |
| --- | --- |
| `engine not built` | Run the two `cmake` commands above |
| `No module named 'google'` | Run the `pip install` command above |
| The page does not open | Check that the server is still running, and the port |
| "This browser or graphics driver does not support WebGL 2" | Turn on hardware acceleration in the browser |
| "No scenario met the givens", or a very large error | The givens hardly ever happen. Relax them, or raise **Scenarios** |
| "Too many calculations are waiting" | Try again in a moment |

## Words used here

| Word | Meaning |
| --- | --- |
| **Bus** | A point where lines, generators and loads connect |
| **Conditional probability** | The chance of one thing among cases where another holds |
| **Credible range** | Where a number lies with 90% probability, given the model and the data |
| **Driver** | An outside influence, such as temperature |
| **Endogenous, exogenous** | Decided inside the grid; coming from outside |
| **Regime** | A state of the weather that lasts for days, such as a cold spell |
| **Scenario** | One random course of the whole period |
| **Trip** | A unit or line that stops suddenly |
| **Unserved load** | Demand that could not be met |
