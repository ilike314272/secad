# Roadmap

As of 19 December 2026. The order follows one finding: in the [Winter Storm Elliott test](elliott/report.pdf) the model was 97% sure of a day that failed. The mathematics held. Ways to fail were missing. So causes come before speed, networks and new regions.

No dates are given, because nobody has committed to any.

## Where the project stands

| Part | State |
| --- | --- |
| Math kernels, network analysis, probability models | Built and tested on the desktop |
| Monte Carlo engine, editor, server | Built and tested |
| Database of weather and unit trips, all states | Built |
| `P(X, Y)` for one utility, from real data | Built; tested on later years and two storms |
| Elliott study | Published, with a script that repeats it |
| AVX-512 code | Passes in an emulation; **never run on a real processor** |
| Runs on EPYC, stored results, replay in the browser | Planned |
| Real transmission networks, Canada | Not started |

## Now: ways to fail that the model lacks

Each item is done when the Elliott and Uri tests have been run again and the result written down, better or worse.

| # | Work | Why | Done when |
| --- | --- | --- | --- |
| 1 | **Common causes.** An event that hits a group of units, such as one pipeline, site or fuel | One valve cost 767 MW across eight units | A group event exists in the study, the engine and the editor. Its rate is fitted, or marked as assumed |
| 2 | **Partial losses.** Units with reduced states between on and off | Two coal units lost 389 MW without stopping. The trip data never saw it | States are fitted to hourly output. Average lost MW matches later years |
| 3 | **A factor shared between states** | 88 units tripped in the country on 23 December; 30 were expected, 45 at most | The daily national count falls within its 90% range on about 90% of later days |
| 4 | **Trip rate in deep cold.** The slope is weak, and has the wrong sign below −20 °C | Ordinary winters teach little about storms | Better log score on storms left out of the fit, not only on ordinary days |
| 5 | **Demand.** Weekday, wind, recent growth; the utility's own load rather than the area's | Demand was 836 MW above expectation. Weekends are about 400 MW lower, which the fit ignores | Error on later cold days is centered on zero |
| 6 | **Imports,** limited by the neighbors' own stress | They covered 1,437 MW at the peak, then were cut | Success is defined with and without imports |
| 7 | **Start from known outages** in fitted studies | 607 MW were missing before the storm | `joint.py` accepts a date, and reads which units were out |

Items 1 and 2 need new fields in the schema and come first. Items 3 to 5 are fits. Item 6 depends on 3.

## Next: trust and reach

| # | Work | Done when |
| --- | --- | --- |
| 8 | **Run on EPYC.** Check the AVX-512 kernels on a real Zen 5 processor and measure block sizes there | All tests pass on a `c8a` instance, with the same bits as the desktop |
| 9 | **Test on more events and utilities.** Uri in Texas, with the published outage data of ERCOT units | A table of forecast and outcome for at least five events |
| 10 | **Check inferred trips against labeled outages** in California's data | The share of mislabeled trips is known |
| 11 | **Finer tails in the result.** Quantiles come every 2.5%; rare thresholds need a run of their own | The editor shows tail probabilities without interpolation |
| 12 | **Uncertain numbers in the editor** | A user can give a failure rate with a range |

## Later: networks and scale

| # | Work | Done when |
| --- | --- | --- |
| 13 | **Synthetic networks at scale.** Cascades on the 2,000-bus Texas case, labeled as synthetic | Rare-event methods agree with brute force |
| 14 | **Operator action.** Redispatch before load is cut | A line overload no longer always ends in a trip |
| 15 | **Stored runs.** Files with a hash of every input, built on the desktop, run on EPYC, shown in the browser | The same file gives the same result on both |
| 16 | **Replay in the browser,** within the [graphics budget](agents/plans/webgl.md#budgets) | One scenario of a large run can be played back |
| 17 | **Detailed machine models** for the few scenarios that need them | Agreement with a reference program on standard cases |
| 18 | **Canada** | Needs its own data and cold-weather fits; see [scope](agents/scope.md) |

## Open questions

- **What fills the gap between the area's demand and the utility's?** On 23 December 2022 they were 7,544 and 6,559 MW. Until this is known, the Kentucky study is likely too strict about demand.
- **How often does fuel fail in extreme cold?** There is no open data set. The report shows what different assumptions would do.
- **How should a storm be weighted in a fit?** There are few, and they matter most.
- **Are inferred trips good enough?** The only labeled data are from California, where extreme cold is rare.

## Not planned

- A blackout forecast for the public. The models are not good enough, and the data are incomplete.
- A replacement for planning tools of utilities.
- Dependence on another power-system program. The [comparison](agents/limitations.md) explains why.

## How to help

Pick an item and read [Recipes](developer-guide.md#recipes). Before you change a model, run the Elliott script and keep its output. A negative result counts: write it down here, so that nobody repeats it.

Module-level milestones are in the [architecture plan](agents/plans/architecture.md#milestones).
