# 03_tract_assembly.R
# Purpose: build tract-year modeling data, 2020-2024, check integrity,
# write data/modeling/model_data_final.csv
#
# Created: 2026-10-15
# Revised: 2026-12-22
# Author: Trent Pearce
# AI Statement: Claude Opus 5.5 used to clean and condense code via Posit Assistant

library(tidyverse)
library(sf)
library(janitor)
library(arrow)
library(tigris)
library(ggthemes)

options(tigris_use_cache = TRUE)

# Directories and configuration
# ==============================================================================
years       <- 2020:2024
root        <- here::here()   # repository root
census_dir  <- file.path(root, "data/census")
root_geo    <- file.path(root, "data/geospatial")
nanda_dir   <- file.path(root_geo, "NaNDA_PRISM_climate_data/PRISM_daily_tract_2021-2024_csvs")
parquet_dir <- file.path(root, "data/observations/master")

# Scale to make NaNDA data compatible with PRISM extract
nanda_scale <- 100

# Positional accuracy circle area as a share of tract area
accuracy_cutoff <- 0.5

# States lacking PRISM coverage (AK & HI)
drop_states <- c("02", "15")
# ==============================================================================


# Helper functions
# ==============================================================================
# Adds leading zero to geoid col
pad11 <- function(x) str_pad(as.character(x), 11, side = "left", pad = "0")

# 2020 -> 2022 CT identifiers. No-op for 2020-vintage years and non-CT tracts.
remap_ct <- function(df, vintage) {
  if (vintage < 2022) return(df)
  df %>%
    left_join(ct_xwalk, by = "geoid") %>%
    mutate(geoid = coalesce(geoid_22, geoid)) %>%
    select(-geoid_22)
}

# Create unique_observers and observer_days columns
tract_counts <- function(obs, census) {
  obs %>%
    count(geoid, source) %>%
    pivot_wider(names_from = source, values_from = n, values_fill = 0) %>%
    rename(rg_obs = gbif_research, needs_id_obs = inat_needs_id) %>%
    mutate(total_obs = rg_obs + needs_id_obs) %>%
    left_join(obs %>% distinct(geoid, user_key) %>% count(geoid, name = "unique_observers"),
              by = "geoid") %>%
    left_join(obs %>% distinct(geoid, user_key, observed_on) %>%
                count(geoid, name = "observer_days"), by = "geoid") %>%
    right_join(census, by = "geoid") %>%
    mutate(across(c(rg_obs, needs_id_obs, total_obs, unique_observers, observer_days),
                  ~ replace_na(.x, 0)))
}
# ==============================================================================


# Scope, CT crosswalk, tract attributes by vintage
# 50 states + DC, FIPS <= 56 excludes territories
# ==============================================================================
state_scope <- unique(fips_codes$state_code[as.integer(fips_codes$state_code) <= 56])

ct_xwalk <- read_csv(file.path(census_dir, "reference/2022CEtractcrosswalk.csv"),
                     col_types = cols(.default = col_character())) %>%
  clean_names() %>%
  select(geoid = tract_fips_2020, geoid_22 = tract_fips_2022) %>%
  mutate(across(everything(), pad11)) %>%
  distinct()

stopifnot(!any(duplicated(ct_xwalk$geoid)))

vintages <- sort(unique(if_else(years >= 2022, 2022, 2020)))

tract_lookups <- setNames(
  lapply(vintages, function(v)
    lapply(state_scope, function(s) tracts(s, year = v, cb = FALSE)) %>%
      bind_rows() %>%
      st_drop_geometry() %>%
      transmute(geoid = pad11(GEOID), state_fp = STATEFP, county_fp = COUNTYFP,
                aland = ALAND, awater = AWATER)),
  as.character(vintages))
# ==============================================================================


# Year-invariant covariates - loaded unremapped, CT remap applied per year
# ==============================================================================
biod_raw <- read_csv(file.path(root_geo, "biodiversity/richness_CONUS_USGS.csv"),
                     show_col_types = FALSE) %>%
  clean_names() %>%
  select(geoid = fips, mean_richness_usgs = mean) %>%
  mutate(geoid = pad11(geoid))

parks_raw <- read_tsv(
  file.path(root_geo, "greenspace/38586-0003-Data.tsv"),
  col_types = cols(TRACT_FIPS20 = col_character(), .default = col_guess())) %>%
  clean_names() %>%
  select(geoid = tract_fips20, park_count = count_open_parks,
         park_area = tot_park_area) %>%
  mutate(geoid = pad11(geoid))

# Inside these states an absent tract is a true zero; outside them it is
# missing coverage and must stay NA.
parks_states <- unique(substr(parks_raw$geoid, 1, 2))

ruca <- read_csv(file.path(census_dir, "reference/RUCA-codes-2020-tract.csv"),
                 locale = readr::locale(encoding = "Latin1"),
                 show_col_types = FALSE) %>%
  clean_names() %>%
  mutate(ruca_class = factor(
    case_when(primary_ruca <= 3  ~ "Metropolitan",
              primary_ruca <= 6  ~ "Micropolitan",
              primary_ruca <= 9  ~ "Small town",
              primary_ruca == 10 ~ "Rural",
              primary_ruca == 99 ~ "Water"),
    levels = c("Metropolitan", "Micropolitan", "Small town", "Rural", "Water"),
    ordered = TRUE)) %>%
  rename(ruca_num = primary_ruca) %>%
  select(tract_fips20, tract_fips23, ruca_num, ruca_class)

# Education (adults 25+ with BA+) and race/ethnicity (B03002), all years
edu <- read_csv(file.path(census_dir, "edu_attainment_updated.csv"),
                col_types = cols(geoid = "c"), show_col_types = FALSE) %>%
  select(year, geoid, pop25, edu_ba_plus)

race <- read_csv(file.path(census_dir, "race_ethnicity_b03002.csv"),
                 col_types = cols(geoid = "c"), show_col_types = FALSE)

# Impervious cover (ArcGIS zonal stats MEAN), year-invariant, joined by geoid
imperv <- read_csv(file.path(root_geo, "imperv/Impervious_Stats.csv"),
                   col_types = cols(geoid = "c"), show_col_types = FALSE) %>%
  select(geoid, pct_impervious = MEAN) %>%
  mutate(geoid = pad11(geoid)) %>%
  distinct()
# ==============================================================================


# Per-year build
# ==============================================================================
out_unfiltered <- vector("list", length(years))
out_filtered   <- vector("list", length(years))
out_steps      <- vector("list", length(years))
names(out_unfiltered) <- names(out_filtered) <- names(out_steps) <- as.character(years)

for (yr in years) {

  message(sprintf("\n=== %d ===", yr))
  vintage      <- if (yr >= 2022) 2022 else 2020
  tract_lookup <- tract_lookups[[as.character(vintage)]]

  # Census demographics and disability_pct from 01_census_extraction.R; strip the 2-digit year suffix
  census_data <- read_csv(file.path(census_dir, sprintf("main/Census_Data_%s.csv", yr)),
                          show_col_types = FALSE) %>%
    clean_names() %>%
    rename_with(~ str_remove(.x, "\\d{2}$"), -c(geoid, name)) %>%
    mutate(geoid = pad11(geoid)) %>%
    filter(substr(geoid, 1, 2) %in% state_scope)

  # Stop on rename duplicate, missing column, or a census/geometry vintage mismatch
  stopifnot(!any(duplicated(names(census_data))),
            all(c("totpop", "medage", "males", "med_income") %in% names(census_data)),
            !any(duplicated(census_data$geoid)),
            all(census_data$geoid %in% tract_lookup$geoid))

  # Spatial accuracy cleanup: label each record with the first filter step
  # that removes it (steps sum to the raw total), then keep steps 5-7
  obs_steps <- open_dataset(file.path(parquet_dir, sprintf("master_%s.parquet", yr))) %>%
    select(record_id, source, geoid, positional_accuracy, coordinates_obscured,
           user_key, observed_on) %>%
    left_join(tract_lookup, by = "geoid") %>%
    mutate(accuracy_area_ratio = pi * positional_accuracy^2 / aland,
           step = case_when(
             !is.na(coordinates_obscured) & coordinates_obscured ~ "1_coordinates_obscured",
             is.na(geoid)                                        ~ "2_missing_geoid",
             is.na(positional_accuracy)                          ~ "3_missing_accuracy",
             is.na(aland)                                        ~ "4_geoid_not_in_tiger",
             !geoid %in% census_data$geoid | aland <= 0 |
               state_fp %in% drop_states                         ~ "5_tract_out_of_scope",
             accuracy_area_ratio >= accuracy_cutoff              ~ "6_accuracy_area_ratio",
             TRUE                                                ~ "7_kept"))

  out_steps[[as.character(yr)]] <- obs_steps %>% count(step) %>% collect() %>% mutate(year = yr)

  # Unfiltered: not obscured, accuracy known, tract in TIGER; filtered: also within accuracy cutoff
  observations <- obs_steps %>%
    filter(step %in% c("5_tract_out_of_scope", "6_accuracy_area_ratio", "7_kept")) %>%
    collect()

  observations_acc <- observations %>% filter(accuracy_area_ratio < accuracy_cutoff)

  message(sprintf("Census %d tracts | obs %d | obs within accuracy cutoff %d",
                  nrow(census_data), nrow(observations), nrow(observations_acc)))

  # Year-specific covariates
  precip <- read_csv(file.path(root_geo, sprintf("precip/mean_ppt_%s.csv", yr)),
                     show_col_types = FALSE) %>%
    clean_names() %>%
    select(geoid = fips, mean_precip = mean) %>%
    mutate(geoid = pad11(geoid)) %>%
    remap_ct(vintage)

  temp <- read_csv(file.path(root_geo, sprintf("temp/avg_tmean_%s.csv", yr)),
                   show_col_types = FALSE) %>%
    clean_names() %>%
    select(geoid = fips, mean_temp = mean) %>%
    mutate(geoid = pad11(geoid)) %>%
    remap_ct(vintage)

  # NaNDA PRISM fill for tracts absent from precip/temp - aggregated in Arrow
  # Existing values win in the coalesce, so no gap set is needed.
  nanda_files <- list.files(nanda_dir,
                            pattern = sprintf("nanda_PRISM_daily_Tract_%s_.*\\.csv$", yr),
                            full.names = TRUE)

  nanda <- if (length(nanda_files) == 0) {
    message("No NaNDA files matched - climate fallback skipped")
    tibble(geoid = character(), mean_precip_nanda = numeric(), mean_temp_nanda = numeric())
  } else {
    open_dataset(nanda_files, format = "csv") %>%
      group_by(tract_fips20) %>%
      summarise(mean_precip_nanda = sum(ppt, na.rm = TRUE) / nanda_scale,
                mean_temp_nanda   = mean((tmax + tmin) / 2, na.rm = TRUE) / nanda_scale) %>%
      collect() %>%
      mutate(geoid = pad11(tract_fips20)) %>%
      select(geoid, mean_precip_nanda, mean_temp_nanda) %>%
      remap_ct(vintage)
  }

  biod  <- remap_ct(biod_raw, vintage)
  parks <- remap_ct(parks_raw, vintage)

  # Census tracts unmatched by each covariate
  print(sapply(list(precip = precip, temp = temp, biod = biod, parks = parks),
               function(d) length(setdiff(census_data$geoid, d$geoid))))

  # Assemble one modeling frame from a count frame
  assemble <- function(counts) {
    counts %>%
      left_join(biod, by = "geoid") %>%
      left_join(precip, by = "geoid") %>%
      left_join(temp, by = "geoid") %>%
      left_join(parks, by = "geoid") %>%
      left_join(nanda, by = "geoid") %>%
      left_join(tract_lookup, by = "geoid") %>%
      left_join(if (vintage >= 2022) {
                  ruca %>% select(-tract_fips20) %>% rename(geoid = tract_fips23)
                } else {
                  ruca %>% select(-tract_fips23) %>% rename(geoid = tract_fips20)
                }, by = "geoid") %>%
      mutate(mean_precip = coalesce(mean_precip, mean_precip_nanda),
             mean_temp   = coalesce(mean_temp, mean_temp_nanda),
             across(c(park_count, park_area),
                    ~ replace(as.numeric(.x),
                              is.na(.x) & substr(geoid, 1, 2) %in% parks_states, 0)),
             year = yr) %>%
      select(-mean_precip_nanda, -mean_temp_nanda) %>%
      filter(!is.na(aland), aland > 0, !state_fp %in% drop_states)
  }

  out_unfiltered[[as.character(yr)]] <- assemble(tract_counts(observations, census_data))
  out_filtered[[as.character(yr)]]   <- assemble(tract_counts(observations_acc, census_data))

  rm(obs_steps, observations, observations_acc, precip, temp, nanda, census_data)
  gc(verbose = FALSE)
}

# Unfiltered master is kept only for comparison checks against the filtered one
modeling_data_master          <- bind_rows(out_unfiltered)
modeling_data_master_filtered <- bind_rows(out_filtered)

filter_steps <- bind_rows(out_steps)

rm(out_unfiltered, out_filtered, out_steps)
# ==============================================================================


# Integrity checks - both masters
# ==============================================================================
check_master <- function(df) {
  df %>%
    summarise(
      rows                           = n(),
      dup_geoid_year                 = sum(duplicated(pick(geoid, year))),
      rg_needsid_matchtototal        = sum(total_obs != rg_obs + needs_id_obs, na.rm = TRUE),
      obsdays_greaterthan_totalobs   = sum(observer_days > total_obs, na.rm = TRUE),
      users_greaterthan_obsdays      = sum(unique_observers > observer_days, na.rm = TRUE),
      zero_mismatch_obsdays_totalobs = sum((observer_days == 0) != (total_obs == 0), na.rm = TRUE),
      na_disability                  = sum(is.na(disability_pct)))
}

print(bind_rows(unfiltered = check_master(modeling_data_master),
                filtered   = check_master(modeling_data_master_filtered),
                .id = "dataset"))

# Filtered counts must never exceed unfiltered counts for the same tract-year
inner_join(modeling_data_master %>% select(geoid, year, total_obs, unique_observers, observer_days),
           modeling_data_master_filtered %>% select(geoid, year, total_obs, unique_observers, observer_days),
           by = c("geoid", "year"), suffix = c("_unf", "_fil")) %>%
  summarise(across(ends_with("_fil"), ~ sum(.x > get(str_replace(cur_column(), "_fil$", "_unf"))),
                   .names = "{.col}_exceeds_unfiltered")) %>%
  print()

# Observations dropped at each filter step (labelled in the per-year loop)
# Kept records must equal the observations counted in the filtered master
stopifnot(sum(filter_steps$n[filter_steps$step == "7_kept"]) ==
            sum(modeling_data_master_filtered$total_obs))

filter_steps %>%
  summarise(n = sum(n), .by = step) %>%
  arrange(step) %>%
  mutate(pct_of_raw = round(100 * n / sum(n), 2)) %>%
  print()

# METHODS NOTE: positional accuracy filters = obscured coordinates, missing
# accuracy, and accuracy area >= accuracy_cutoff x tract land area.
filter_steps %>%
  mutate(group = case_when(
    step %in% c("1_coordinates_obscured", "3_missing_accuracy",
                "6_accuracy_area_ratio") ~ "accuracy_dropped",
    step == "7_kept"                     ~ "kept",
    TRUE                                 ~ "other_dropped")) %>%
  summarise(n = sum(n), .by = c(year, group)) %>%
  pivot_wider(names_from = group, values_from = n, values_fill = 0) %>%
  mutate(year = as.character(year)) %>%
  bind_rows(summarise(., year = "Total", across(-year, sum))) %>%
  mutate(raw_total            = accuracy_dropped + other_dropped + kept,
         pct_accuracy_dropped = round(100 * accuracy_dropped / raw_total, 2)) %>%
  print()

# Tracts per year and NA coverage by year
modeling_data_master %>%
  group_by(year) %>%
  summarise(tracts = n(),
            across(c(mean_precip, mean_temp, mean_richness_usgs,
                     park_count, ruca_num, disability_pct), ~ sum(is.na(.x)))) %>%
  print()

# Connecticut crosswalk verification
modeling_data_master %>%
  filter(state_fp == "09") %>%
  group_by(year) %>%
  summarise(tracts = n(),
            across(c(mean_precip, mean_temp, mean_richness_usgs,
                     park_count, ruca_num), ~ sum(is.na(.x)))) %>%
  print()

# Tracts lacking geospatial coverage, by state
for (v in c("mean_precip", "mean_temp", "mean_richness_usgs", "park_count", "ruca_num")) {
  cat("\nTracts missing", v, "by state:\n")
  print(table(modeling_data_master$state_fp[is.na(modeling_data_master[[v]])]))
}

# Distribution check - accuracy filter should not reshape the distribution
bind_rows(unfiltered = modeling_data_master, filtered = modeling_data_master_filtered,
          .id = "dataset") %>%
  ggplot(aes(x = total_obs)) +
  geom_histogram(bins = 100, color = "black", fill = "gray") +
  scale_x_continuous(limits = c(0, 500)) +
  facet_grid(dataset ~ year) +
  theme_clean()
# ==============================================================================


# Final cleaning (filtered master)
# ==============================================================================
inat <- modeling_data_master_filtered %>%
  rename(land_area = aland, water_area = awater) %>%
  left_join(edu, by = c("year", "geoid")) %>%
  left_join(race, by = c("year", "geoid")) %>%
  # recode Connecticut tracts to the final ACS vintage (2024)
  mutate(tract6 = substr(geoid, 6, 11)) %>%
  mutate(geoid = if_else(state_fp == "09", geoid[which.max(year)], geoid),
         .by = c(state_fp, tract6)) %>%
  left_join(imperv, by = "geoid") %>%
  mutate(county_fp = if_else(state_fp == "09", substr(geoid, 3, 5), county_fp),
         # set demographic variables in 0 population tracts to NA_real_
         across(c(medage, med_income), \(x) if_else(totpop > 0 & x > 0, x, NA_real_)),
         disability_pct = if_else(totpop > 0, disability_pct, NA_real_),
         # separate hispanic from other races
         across(c(white_nh, black_nh, amerind_nh, asian_nh, pacific_nh, other_nh, two_plus_nh, hisp),
                \(x) if_else(race_total > 0, 100 * x / race_total, NA_real_),
                .names = "{sub('_nh', '', .col)}_pct"),
         # adults with BA+ / adults over 25
         edu_ba_plus_pct = if_else(pop25 > 0, 100 * edu_ba_plus / pop25, NA_real_),
         across(c(park_area, land_area, water_area), \(x) x / 1e6, .names = "{.col}_km"),
         bipoc_pct = 100 - white_pct,
         males_pct = 100 * males / totpop)

# BIPOC as complement of white must equal the sum of the other groups
stopifnot(isTRUE(all.equal(inat$bipoc_pct,
                           with(inat, black_pct + amerind_pct + asian_pct + pacific_pct +
                                  other_pct + two_plus_pct + hisp_pct))))

# Expected: all values 0
inat %>%
  summarise(dup_geoid_year = sum(duplicated(pick(geoid, year))),
            race_join_missing = sum(is.na(race_total)),
            edu_join_missing = sum(is.na(pop25)),
            race_total_mismatch = sum(race_total != totpop, na.rm = TRUE),
            race_pct_sum_off = sum(abs(rowSums(pick(white_pct:hisp_pct)) - 100) > 1e-8, na.rm = TRUE),
            pct_out_of_range = sum(pick(ends_with("_pct")) < 0 | pick(ends_with("_pct")) > 100, na.rm = TRUE),
            area_negative = sum(pick(ends_with("_km")) < 0, na.rm = TRUE),
            land_area_zero = sum(land_area_km == 0, na.rm = TRUE))

# Tracts per year
# Expected: equal counts across years
count(inat, year)
inat %>% count(geoid) %>% filter(n < 5)

# METHODS NOTE: 29 tract-years (14 Suffolk County, NY tracts in 2023–2024;
# 1 Ulster County, NY tract in 2023) are absent from ACS data.

# Missing values per column
inat %>%
  summarise(across(everything(), \(x) sum(is.na(x)))) %>%
  pivot_longer(everything(), names_to = "column", values_to = "n_na") %>%
  filter(n_na > 0) %>%
  arrange(desc(n_na))

inat %>%
  summarise(unpopulated = sum(totpop == 0),
            income_missing_populated = sum(is.na(med_income) & totpop > 0),
            disability_missing_populated = sum(is.na(disability_pct) & totpop > 0),
            medage_missing_populated = sum(is.na(medage) & totpop > 0),
            env_missing = sum(is.na(mean_richness_usgs) | is.na(mean_temp) | is.na(mean_precip)),
            impervious_missing = sum(is.na(pct_impervious)),
            complete_case_removed = sum(!complete.cases(pick(total_obs, totpop, mean_richness_usgs, mean_precip,
                                                             mean_temp, park_area_km, water_area_km, land_area_km,
                                                             medage, med_income, edu_ba_plus_pct, disability_pct,
                                                             white_pct:hisp_pct, pct_impervious, ruca_num)))) %>%
  pivot_longer(everything(), names_to = "measure", values_to = "n") %>%
  mutate(pct = round(100 * n / nrow(inat), 2))
# ==============================================================================


# Modeling data frame
# ==============================================================================
model_data <- inat %>%
  select(
    year, geoid, county_fp, state_fp, rg_obs, needs_id_obs, total_obs,
    unique_observers, observer_days,
    medage, med_income, edu_ba_plus_pct, disability_pct, totpop, males_pct, white_pct, black_pct,
    amerind_pct, asian_pct, pacific_pct, other_pct, two_plus_pct, hisp_pct,
    bipoc_pct, mean_richness_usgs, mean_precip, mean_temp, land_area_km,
    park_area_km, water_area_km, pct_impervious, ruca_num) %>%
  drop_na()

# METHODS NOTE: dropped tract-years, recomputed each run. Tracts without median
# income are mostly group housing (see ACS methodology for median income).
n_total    <- nrow(inat)
n_dropped  <- n_total - nrow(model_data)
n_unpop    <- sum(inat$totpop == 0)
n_noincome <- sum(inat$totpop > 0 & is.na(inat$med_income))

tibble(
  measure = c("total_tract_years", "kept", "dropped",
              "dropped_unpopulated", "dropped_no_median_income", "dropped_other_covariates"),
  n       = c(n_total, nrow(model_data), n_dropped,
              n_unpop, n_noincome, n_dropped - n_unpop - n_noincome)) %>%
  mutate(pct_of_total = round(100 * n / n_total, 2)) %>%
  print()

dir.create(file.path(root, "data/modeling"), showWarnings = FALSE)
write_csv(model_data, file.path(root, "data/modeling/model_data_final.csv"))
