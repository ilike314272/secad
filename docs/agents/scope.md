# Scope: US and Canada

**Current scope: United States only.** Canada is deferred (project owner, 2026-12-18) because its data and grid differ enough to need separate work. "us-ca" still means US and Canada as the long-term aim. Use [data-us.md](data-us.md) now; the rest of this page is kept for when Canada is taken up.

Until then, treat flows from Canada as an exogenous input, taken from EIA-930 interchange.

The notes list US data sources only. This page adds the Canadian side. Sources were found by web search; **no file has been downloaded and no licence read in full**. Statements marked † are general knowledge, not checked.

## What the wider scope changes

- **Model interconnections, not countries.** The synchronous areas are Eastern, Western, Texas and Québec †. The first two cross the border. Québec and Texas connect to their neighbours mainly through DC ties †, so rotor dynamics and the energy function `H` apply within an area, and a DC tie is a controlled injection.
- **Weather must be one joint field across the border.** A cold outbreak hits Ontario, New York and the Midwest together. Sampling each country separately would remove the dependence this project measures.
- **Imports are not independent supply.** The ability to export depends on the neighbour's own load and outages in the same cold snap. Model both sides.
- **Cold is the normal design case in Canada.** Units there may be winterized differently, so fragility needs a region or design-temperature effect. US fits must not be applied to Canadian units unchanged.
- **Hydro needs its own states:** reservoir level and inflow, at seasonal to multi-year scale. The notes cover thermal, wind and solar only.

## Canadian data sources

| Input | Source | What was confirmed | To check |
| --- | --- | --- | --- |
| Weather, all regions | ERA5 (already in the notes) | Global reanalysis, so one source covers both countries | |
| Station temperature | [ECCC hourly climate API](https://api.weather.gc.ca/collections/climate-hourly?lang=en) and [historical site](https://climate.weather.gc.ca/) | Public; CSV and GeoJSON; hourly back to 1953 | [Licence terms](https://eccc-msc.github.io/open-data/msc-data/climate_obs/readme_climateobs_en), rate limits |
| Ontario demand, generator output and capability | [IESO data directory](https://www.ieso.ca/power-data/data-directory) | Hourly, per generator, 20 MW and above | Archive file ranges |
| Québec demand | [Hydro-Québec history](https://www.hydroquebec.com/documents-data/open-data/history-electricity-demand-quebec/) | Hourly, published yearly, marked as not official data | Years covered |
| Multi-province demand and generation | [High-Frequency Electricity Data](https://energy-information.canada.ca/en/resources/high-frequency-electricity-data) | Collected from provincial utilities into one format; history for some provinces | Which provinces, from when |
| Cross-border flows | [EIA-930](https://www.eia.gov/electricity/930-content/about.html), [cleaned in PUDL](https://docs.catalyst.coop/pudl/en/stable/data_sources/eia930.html) | Hourly interchange between US and adjacent Canadian balancing authorities, [reported by the US side](https://www.eia.gov/todayinenergy/detail.php?id=63684) | Sign convention, gaps |
| Québec outages | [Hydro-Québec open data](https://hydroquebec.com/documents-data/open-data/data-outages-interruptions.html) | API and files for the **current day** | No history found; we would have to archive it |
| Reliability statistics | [Electricity Canada](https://www.electricity.ca/deliver/analytics/) | Over 30 years of generation, transmission and distribution records | Access; assume restricted until confirmed |

## Gaps

| Gap | Effect | Response |
| --- | --- | --- |
| No Canadian equivalent of EAGLE-I found | Outage model cannot be validated the same way in Canada | Fit on US counties; report Canadian results as extrapolation |
| No open unit-level forced outage data found | Fragility is prior-driven, as in the US without GADS | IESO output against capability gives a proxy for derates; test this first |
| Alberta and BC load not located directly | Western Canada incomplete | Check the High-Frequency tool, then the AESO and BC Hydro sites |
| No detailed Canadian network case found in templib. The only Canadian buses found by name are a lumped `CANADA` equivalent in two reduced western cases: ANDES `wecc.raw` and the 240-bus WECC case in PowerSimulationsDynamics.jl | No line-level Canadian results. Those two cases are still useful for cross-border dynamics checks | Zonal model for Canada; synthetic bus-level cases for the US only. The large bundled cases cover Texas (`ACTIVSg2000`), the western US (`ACTIVSg10k`) and the eastern US (`ACTIVSg70k`) |
| Plant ids stop at the border | EIA ids and PUDL links do not cover Canadian plants | Own id table with a country prefix |

## Conventions

- Store time in UTC. Both countries span several zones, and daylight-saving rules are not uniform (most of Saskatchewan does not change clocks †).
- Use °C, MW and 60 Hz everywhere.
- Region ids: `US-` or `CA-` prefix, then balancing area. Counties use FIPS codes in the US and census divisions in Canada.
- The map and text for Canada should be ready for French labels.

## Order of work

1. Keep Elliott in Louisville as the lead case. The storm also affected eastern Canada †, so extend the weather field north from the start.
2. Add Ontario first: it has per-generator hourly output.
3. Add Québec as a separate synchronous area with DC ties.
4. Add the western provinces once load data is located.
