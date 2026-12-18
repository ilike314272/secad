# US training data without logins, keys or bot checks

Every source marked **tested** answered a plain, unauthenticated HTTP request from this PC on 2026-12-18 and returned real data. Only samples were read; nothing was saved. Sites change, so rerun the check before relying on one.

**Exception found later the same day:** NRC answered sample requests, then refused a 28-file download and every request after it with "Access Denied". Fetch those files by hand in a browser, or ask NRC. Do not disguise the client to get past the block.

Replaces the access advice in the notes where they differ: EAGLE-I does **not** need a Globus login, and the DOE OE-417 address in the notes did not respond.

## Start with these

| # | Data | Trains | Size |
| --- | --- | --- | --- |
| 1 | GHCN-Daily, one station | Cold and heat tails, seasonal mean | About 2 MB per station |
| 2 | PUDL EIA-930 hourly operations | Load given weather, forecast error | 93 MB |
| 3 | NRC reactor power | Trip and repair rates, nuclear units | Small text file per year; **blocks scripted bulk download** |
| 4 | CAISO outage reports | Forced outage rates by cause and unit type | About 0.15 MB per day |
| 5 | EAGLE-I county outages | Customer outages given weather | 0.6 to 1.4 GB per year from 2015 |

Items 1, 2 and 4 are fetched by `python/pgfit/download_us.py`. Together they are enough for a first `P(failure | temperature)` model, for California heat rather than severe cold.

## Exogenous drivers (Y)

| Variable | Source | Coverage seen | Access |
| --- | --- | --- | --- |
| Daily min and max temperature | `https://www.ncei.noaa.gov/pub/data/ghcn/daily/by_station/USW00093821.csv.gz` | Louisville from 1948 | Tested |
| Same, on S3 | `https://noaa-ghcn-pds.s3.amazonaws.com/csv/by_station/USW00093821.csv` | Same | Tested |
| Hourly station weather, compact | `https://noaa-isd-pds.s3.amazonaws.com/isd-lite/data/2022/724230-93821-2022.gz` | 1979, 2022, 2025 present; **no 2026 file** | Tested |
| Hourly station weather, current | `https://www.ncei.noaa.gov/oa/global-historical-climatology-network/hourly/access/by-year/2022/psv/GHCNh_USW00093821_2022.psv` | 2022 and 2025 | Tested |
| Gridded weather, ERA5 | Zarr: `gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3` | From 1940 | Metadata tested |
| ERA5 at a point | `https://archive-api.open-meteo.com/v1/archive?...` | From 1940 | Tested; free tier is non-commercial |
| Weather forecasts, for forecast error | `https://noaa-hrrr-bdp-pds.s3.amazonaws.com/`, `https://noaa-gefs-retrospective.s3.amazonaws.com/` | Elliott dates checked in HRRR | Listing tested |
| Solar and wind resource | `https://nrel-pds-nsrdb.s3.amazonaws.com/`, `https://nrel-pds-wtk.s3.amazonaws.com/` | | Listing tested |
| Storm events | `https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/` | 1950 to 2026 | Tested |
| Hurricane tracks | `https://www.nhc.noaa.gov/data/hurdat/` | From 1851 | Listing tested |
| Geomagnetic index and solar wind | `https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/omni2_2022.dat` | Hourly, yearly files | Tested |
| Henry Hub gas price | `https://www.eia.gov/dnav/ng/hist_xls/RNGWHHDd.xls` | Daily, from 1997 | Tested |
| Power price, New York | `http://mis.nyiso.com/public/csv/damlbmp/20221201damlbmp_zone_csv.zip` | Monthly zips | Tested |

NOAA's older paths `pub/data/noaa/isd-lite/` and `data/global-hourly/access/` returned a web page instead of data, with status 206. Check the content, not only the status code. Use the S3 paths.

## Endogenous states (X)

| State | Source | What it contains | Access |
| --- | --- | --- | --- |
| **Unit outages, California** | `https://www.caiso.com/documents/curtailed-non-operational-generator-prior-trade-date-report-20221223.xlsx` | Unit, forced or planned, cause (including `AMBIENT_DUE_TO_TEMP`, `PLANT_TROUBLE`), start and end, curtailed MW, maximum MW | Downloaded. Daily from 2021-06-17, **except 2024-05-31 to 2025-01-12** (227 days), where no file was found |
| **Reactor power, all US units** | `https://www.nrc.gov/reading-rm/doc-collections/event-status/reactor-status/2022/2022powerstatus.txt` | Daily percent power per unit | Samples worked, then **blocked**. 2005 to 2025 usable in the years sampled; the 1999 file looks to have blank power values |
| **Transmission outages, New York** | `http://mis.nyiso.com/public/csv/realtimelineoutages/20221201RTLineOutages_csv.zip`, [index](http://mis.nyiso.com/public/P-54Blist.htm) | Every few minutes: equipment out and since when | Tested. Monthly; 2008 to 2026 |
| **Unit hourly output and heat input** | `https://s3.us-west-2.amazonaws.com/pudl.catalyst.coop/stable/core_epacems__hourly_emissions.parquet` | Gross load, heat input, operating time per unit: heat-rate drift, starts, stops | Tested. 4.9 GB, CC BY 4.0 |
| Customer outages by county | [Figshare 24237376](https://doi.org/10.6084/m9.figshare.24237376), e.g. `https://ndownloader.figshare.com/files/42547897` (2022) | Customers out every 15 minutes, 2014 to 2025 | Tested, no login |
| Demand, forecast, generation by fuel | PUDL `core_eia930__hourly_operations.parquet`, `core_eia930__hourly_net_generation_by_energy_source.parquet` | Hourly by balancing authority | Tested |
| Longer demand history | PUDL `core_ferc714__hourly_planning_area_demand.parquet` | Hourly by planning area | Tested |
| Generator inventory, age, fuel, location | PUDL `core_eia860m__changelog_generators.parquet` | Monthly changes | Tested |
| Monthly generation and fuel | PUDL `core_eia923__monthly_generation_fuel.parquet` | Degradation of solar, wind and thermal plants | Tested |
| Utility reliability (SAIDI, SAIFI) | PUDL `core_eia861__yearly_reliability.parquet` | Yearly by utility | Tested |
| Transmission outages, Pacific Northwest | [BPA summary 1999–2008](https://transmission.bpa.gov/business/operations/outages/outage_analysis/TLineOutages_9908x.xls) | Counts, durations and causes by voltage class | Tested; a summary, not events |
| Major disturbances | `https://www.eia.gov/electricity/monthly/xls/table_b_1.xlsx` | Recent events only | Tested |

All PUDL files sit under `https://s3.us-west-2.amazonaws.com/pudl.catalyst.coop/stable/`. Original EIA files also worked: `https://api.eia.gov/bulk/EBA.zip` (712 MB) and the yearly EIA-860, 861 and 923 zips.

## Avoid

| Source | Problem |
| --- | --- |
| NERC GADS | Restricted to registered entities |
| PJM Data Miner 2, EIA API v2, NSRDB API | Need a key or account (from the notes and general knowledge, not tested) |
| PHMSA pipeline incidents | Refused the request with "Access Denied" |
| `oe.netl.doe.gov` (OE-417) | Did not respond. A [Federal Register notice](https://public-inspection.federalregister.gov/2026-24504.pdf) gives `doe417.energy.gov` as the new site, which is a script-only page; no direct archive link found |
| Copernicus CDS | Account and queue; use the Google copy of ERA5 |

## What can be fitted

| Model piece | Data | Method |
| --- | --- | --- |
| Seasonal OU temperature, cold tail | GHCN-Daily, ERA5 | Least squares, then GEV on winter minima |
| Joint weather across sites | ERA5 on cold days | Keep simultaneous values; do not fit sites separately |
| Load given weather | EIA-930 or FERC-714 with ERA5 | Gradient boosting, quantile loss |
| Nuclear failure rate `λ` and repair rate `μ` | NRC | Count transitions; gamma–Poisson pooling by unit |
| Forced outage rate by cause and type | CAISO | Cox model with temperature; hierarchical by type |
| Thermal unit trips against cold | CEMS with ERA5 | Label candidate trips (below), then logistic or Cox model |
| Transmission `λ`, clustering | NYISO | Rebuild events from snapshots, then Hawkes fit on close start times |
| Heat-rate degradation | CEMS | Regress out temperature and load, fit the trend per unit |
| Customer outages given weather | EAGLE-I with ERA5 | Outcome check, not generator failure |

**Feasibility check.** In the NRC files, units went from at least 90% power one day to 0% the next **61 times in 2021 and 61 times in 2022**, over 34,649 and 33,828 unit-days. That is about 0.65 per unit-year: enough for a pooled rate, too few for reliable rates by unit. It is a crude count and includes some planned shutdowns.

## Downloaded so far

In `data/raw/` as of 2026-12-18, with hashes in `manifest.json`. Rerun `python python/pgfit/download_us.py --only ghcnd eia930 caiso` to add new CAISO days; finished files are skipped, so delete the temperature and demand files first to refresh them.

| Dataset | Result | Checked |
| --- | --- | --- |
| GHCN-Daily, Louisville | 1948-01-01 to 2026-12-11; 5 days without a minimum, 6 without a maximum | Parsed in full |
| EIA-930 hourly operations | 93 MB | File size and parquet markers only; contents not read yet |
| CAISO reports | 1,783 of 2,010 days, 271 MB | All parsed: 3.4 million rows, 250,381 distinct outage and unit pairs, 1,877 units |
| NRC reactor power | None: blocked | |

In CAISO, 93% of distinct outages are labelled forced, and the largest forced cause is `AMBIENT_DUE_TO_TEMP` (91,506), ahead of `PLANT_TROUBLE` (47,784). Most temperature entries are probably partial derates, not trips, so model lost MW and full outages separately.

## Traps

1. **The CAISO gap covers summer 2024**, a heat season. Treat those days as unobserved, not as days without outages, and censor outages that span the gap.
2. **Zero output is not failure.** In CEMS a unit may be off because it was uneconomic. Candidate forced trips are sudden drops from high load, or zero output while prices or demand were very high. Keep the label uncertain and test how results change with the rule.
3. **CAISO covers one mild state.** It can teach heat effects, causes and repair times. It cannot teach severe-cold failure; use CEMS in colder regions with Uri and Elliott.
4. **Reports are snapshots.** One CAISO outage appears in many daily files, and one NYISO outage in thousands of rows. Deduplicate by outage id, or by equipment and start time, before counting.
5. **NYISO rows mix planned and forced outages** and give no cause. Join the scheduled-outage lists to separate them.
6. **EAGLE-I measures customers, mostly distribution.** Missing data is not zero outages, and coverage grew over the years.
7. **Reactors are not typical units.** Do not transfer their rates to gas or coal.
8. **Hold out Uri (February 2021) and Elliott (December 2022)** from every fit, including the weather-tail and load models.

## Licences

PUDL is CC BY 4.0 (read from its metadata). NOAA, EIA, NRC and EPA data are US government works, generally free to reuse. Check the terms for CAISO, NYISO and Open-Meteo before redistributing raw files. Figshare's interface returned no licence for EAGLE-I, so check its page. Fitted parameters go in the repository; raw data stays in the git-ignored `data/`.
