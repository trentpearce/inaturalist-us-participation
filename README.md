# inaturalist-us-participation

Code for: Access to Nature Isn't Enough: Social Inequalities Shape Citizen Science Engagement Beyond Ecological Opportunity.

Authors: Trent Pearce, Bradley Allf, Constanza Arévalo, Veronica Yovovich, Sara P. Bombaci

Data: https://doi.org/10.5281/zenodo.25305597

Models iNaturalist observation effort in United States census tracts, 2020 to 2024.

## Reproducing the analysis

1. Extract the Zenodo archive into the repository root, alongside `code/`.
2. Download the two ICPSR files not redistributed in the archive (see its readme): NaNDA parks (ICPSR 38586; required) and NaNDA daily PRISM by tract (optional).
3. Run scripts 03, 04, and 05 in order. Scripts 04 and 05 need only `data/modeling/model_data_final.csv`.

Scripts 01 and 02 document how the archived census and observation files were built. 
Script 01 reruns with a Census API key. 
Script 02 cannot be rerun from the archive; its raw needs-ID exports include observations that are not openly licensed.

## Requirements

R packages: `here`, `tidyverse`, `lubridate`, `hms`, `janitor`, `sf`, `tigris`, `tidycensus`, `arrow`, `jsonlite`, `ggthemes`, `glmmTMB`, `DHARMa`, `performance`, `MuMIn`, `spdep`, `ggeffects`, `patchwork`.
Scripts find the repository root with `here::here()`. 
Scripts 02 to 05 download TIGER/Line tract boundaries; an internet connection is required.
Script 02 queries the iNaturalist API; an internet connection is required. 
Script 01 requires a Census API key (`tidycensus::census_api_key("<key>", install = TRUE)`).

## Scripts

1. `01_census_extraction.R`: ACS 5-year tract estimates, 50 states and DC, 2020 to 2024. Output: `data/census/`.
2. `02_observation_assembly.R`: assigns observations to tracts; filters needs-ID licenses to public; removes cross-source duplicates; unifies observer IDs, taxonomy, and local time. Output: `data/observations/master/master_<year>.parquet`.
3. `03_tract_assembly.R`: counts observations, observers, and observer-days per tract-year; joins covariates; reports records removed at each filter step. Output: `data/modeling/model_data_final.csv`.
4. `04_global_model_selection.R`: Predictor correlation screen; global model on 5% tract sample; compares error structure by AIC; collinearity and spatial autocorrelation checks.
5. `05_full_candidate_model_fit.R`: fits the candidate model set to the full data, ranks by AICc, runs diagnostics, plots effects. Output: `output/`.

`data/` and `output/` are excluded from version control. Data layout and column definitions are in the Zenodo archive readme.

## Rerunning

Script 02 skips years whose `master_<year>.parquet` exists; script 05 skips models cached in `output/fitted_models_cache/`. Delete these files to rebuild; delete the cache whenever `model_data_final.csv` changes.

## Processing decisions

- Scope: 50 states and DC; Alaska and Hawaii removed in 03 (no PRISM coverage).
- Tract boundaries: 2020 for 2020 to 2021; 2022 for 2022 to 2024. Connecticut converted to 2022 planning-region identifiers.
- Taxonomy: both sources matched to the iNaturalist taxonomy table (snapshot 2026-11-27).
- Positional accuracy: needs-ID records use public accuracy. Script 03 excludes obscured coordinates, missing accuracy, and accuracy circles covering ≥ half of tract land area.
- Climate: PRISM tract means; missing tracts filled from NaNDA daily PRISM (2021 to 2024).
- Parks: absent tracts set to zero in covered states.
- Variables: `_pct` columns are 0 to 100.
- Missing data: tract-years with zero population or missing covariates removed; counts reported by 03.

## Citation

Cite the manuscript, the data (https://doi.org/10.5281/zenodo.25305597), this repository, and the GBIF download (GBIF.org (18 May 2026) GBIF Occurrence Download https://doi.org/10.15468/dl.at2m3y).

## AI Statement

Anthropic Claude Opus 5.5 and OpenAI GPT-6 were used to assemble, clean, and condense code.
