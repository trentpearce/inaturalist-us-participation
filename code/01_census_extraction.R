# 01_census_extraction.R
# Purpose: extract ACS 5-year tract data, 2020-2024: demographics,
# education (B15003), race/ethnicity (B03002), disability (S1810)
#
# Created: 2026-05-12
# Revised: 2026-12-22
# Authors: Sara Bombaci, Trent Pearce
# AI Statement: Claude Opus 5.5 used to clean and condense code

library(tidycensus)
library(tidyverse)

# API key: run census_api_key("<key>", install = TRUE) once
root       <- here::here()   # repository root, found from any working directory
census_dir <- file.path(root, "data/census")  # main/Census_Data_<year>.csv, edu and race files
dir.create(file.path(census_dir, "main"), recursive = TRUE, showWarnings = FALSE)

years      <- 2020:2024
# 50 states + DC
states     <- unique(fips_codes$state_code[as.integer(fips_codes$state_code) <= 56])
# disability not fetched for AK, HI (NA)
dis_states <- setdiff(states, c("02", "15"))

b_vars <- c(
  med_income = "B19013_001", TOTPOP = "B01003_001", MEDAGE = "B01002_001",
  MALES = "B01001_002", under18 = "B09001_001",
  WHITE = "B02001_002", BLACK = "B02001_003", AMERIND = "B02001_004", ASIAN = "B02001_005",
  PACIFIC = "B02001_006", OTHRACE = "B02001_007", HISPPOP = "B03003_003",
  pop25 = "B15003_001", edu_bachelors = "B15003_022", edu_masters = "B15003_023",
  edu_prof = "B15003_024", edu_doctorate = "B15003_025",
  race_total = "B03002_001", white_nh = "B03002_003", black_nh = "B03002_004",
  amerind_nh = "B03002_005", asian_nh = "B03002_006", pacific_nh = "B03002_007",
  other_nh = "B03002_008", two_plus_nh = "B03002_009", hisp = "B03002_012")

# All states for one year; stops if any state returns no tracts. Keeps estimates only.
fetch <- function(vars, sts, yr) {
  out <- map_dfr(sts, \(st) get_acs("tract", variables = vars, state = st, year = yr,
                                    survey = "acs5", output = "wide"))
  missing <- setdiff(sts, substr(out$GEOID, 1, 2))
  if (length(missing)) stop(sprintf("%d: no tracts for state(s) %s", yr, toString(missing)))
  out %>%
    select(GEOID, NAME, ends_with("E")) %>%
    rename_with(\(x) str_remove(x, "E$"), -c(GEOID, NAME))
}

edu_all <- race_all <- list()

for (yr in years) {
  message("ACS ", yr)
  acs <- fetch(b_vars, states, yr)
  dis <- fetch(c(disability_pct = "S1810_C03_001"), dis_states, yr) %>% select(GEOID, disability_pct)

  # disability_pct joined after the year suffix is added, so it keeps its name
  acs %>%
    transmute(GEOID, NAME, med_income, edu_attain = edu_bachelors, TOTPOP,
              ADULTS = TOTPOP - under18, MEDAGE, MALES, WHITE, BLACK, AMERIND,
              ASIAN, PACIFIC, OTHRACE, HISPPOP) %>%
    rename_with(\(x) paste0(x, substr(yr, 3, 4)), -c(GEOID, NAME)) %>%
    left_join(dis, by = "GEOID") %>%
    write_csv(file.path(census_dir, "main", sprintf("Census_Data_%d.csv", yr)))

  edu_all[[as.character(yr)]] <- acs %>%
    transmute(geoid = GEOID, pop25, edu_bachelors, edu_masters, edu_prof, edu_doctorate,
              edu_ba_plus = edu_bachelors + edu_masters + edu_prof + edu_doctorate,
              pct_ba_plus = if_else(pop25 > 0, 100 * edu_ba_plus / pop25, NA_real_),
              year = yr)

  race_all[[as.character(yr)]] <- acs %>%
    transmute(geoid = GEOID, year = yr, race_total, white_nh, black_nh, amerind_nh,
              asian_nh, pacific_nh, other_nh, two_plus_nh, hisp)

}

edu  <- bind_rows(edu_all)
race <- bind_rows(race_all)

stopifnot(!any(duplicated(edu[c("geoid", "year")])),
          !any(duplicated(race[c("geoid", "year")])),
          all(edu$edu_ba_plus <= edu$pop25))
count(edu, year)

write_csv(edu,  file.path(census_dir, "edu_attainment_updated.csv"))
write_csv(race, file.path(census_dir, "race_ethnicity_b03002.csv"))
