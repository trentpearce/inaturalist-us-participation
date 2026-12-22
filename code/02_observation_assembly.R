# 02_observation_assembly.R
# Purpose: join iNat needs-ID and GBIF research-grade observations to
# census tracts, unify observer IDs, licenses and taxonomy, write slim
# master_<year>.parquet, 2020-2024
#
# Created: 2026-12-16
# Revised: 2026-12-22
# Author: Trent Pearce
# AI Statement: Claude Opus 5.5 used to clean and condense code via Posit Assistant
#
# Taxonomy: iNaturalist open-data taxa table, snapshot 2026-11-27
# (https://inaturalist-open-data.s3.amazonaws.com/taxa.csv.gz)

library(tidyverse)
library(lubridate)
library(sf)
library(janitor)
library(arrow)
library(tigris)

options(tigris_use_cache = TRUE)

# Directories and configuration
# ==============================================================================
years        <- 2020:2024
root         <- here::here()   # repository root, found from any working directory
# Observation inputs, caches and masters; data/ is gitignored
parquet_dir  <- file.path(root, "data/observations")              # needs_id_/gbif_rg_b_<year>.parquet caches
needs_id_dir <- file.path(parquet_dir, "needs_id")                # <year>/ iNat needs-ID CSVs
gbif_file    <- file.path(parquet_dir, "research_grade/inat_gbif.parquet")
master_dir   <- file.path(parquet_dir, "master")                  # master_<year>.parquet outputs
taxa_file    <- file.path(root, "data/taxonomy/inat_taxa_2026-11-27.csv.gz")
dir.create(master_dir, showWarnings = FALSE)
# ==============================================================================

# Helper functions
# ==============================================================================
# Adds leading zero to geoid col (in case not read as character)
pad11 <- function(x) str_pad(as.character(x), 11, side = "left", pad = "0")

# Timestamp parser shared by iNat and GBIF fields
parse_ts <- function(x) parse_date_time(x, orders = c("YmdHMSz", "YmdHMS", "Ymd"),
                                        tz = "UTC", quiet = TRUE)

# GBIF eventDate clock time is the observation's local clock time in every
# format; a trailing Z or offset is iNat's stored zone, often wrongly UTC, so it is ignored.
# Date-only values -> NA
clock_time <- function(x) {
  t <- str_extract(x, "(?<=T)\\d{2}:\\d{2}(:\\d{2})?")
  hms::as_hms(if_else(nchar(t) == 5, paste0(t, ":00"), t))
}

# iNat (Rails) time zone names -> Olson names; covers the names in the
# 2020-2024 needs-ID caches. Source: Rails ActiveSupport::TimeZone::MAPPING
# (https://github.com/rails/rails/blob/main/activesupport/lib/active_support/values/time_zone.rb)
rails_tz <- c(
  `Eastern Time (US & Canada)`   = "America/New_York",
  `Central Time (US & Canada)`   = "America/Chicago",
  `Pacific Time (US & Canada)`   = "America/Los_Angeles",
  `Mountain Time (US & Canada)`  = "America/Denver",
  `Arizona`                      = "America/Phoenix",
  `Hawaii`                       = "Pacific/Honolulu",
  `Indiana (East)`               = "America/Indiana/Indianapolis",
  `Atlantic Time (Canada)`       = "America/Halifax",
  `Alaska`                       = "America/Juneau",
  `Bogota`                       = "America/Bogota",
  `Central America`              = "America/Guatemala",
  `London`                       = "Europe/London",
  `Brasilia`                     = "America/Sao_Paulo",
  `Edinburgh`                    = "Europe/London",
  `Beijing`                      = "Asia/Shanghai",
  `Chihuahua`                    = "America/Chihuahua",
  `Mexico City`                  = "America/Mexico_City",
  `Copenhagen`                   = "Europe/Copenhagen",
  `Hong Kong`                    = "Asia/Hong_Kong",
  `Nairobi`                      = "Africa/Nairobi",
  `Puerto Rico`                  = "America/Puerto_Rico",
  `Amsterdam`                    = "Europe/Amsterdam",
  `Baghdad`                      = "Asia/Baghdad",
  `Lima`                         = "America/Lima",
  `Pretoria`                     = "Africa/Johannesburg",
  `Samoa`                        = "Pacific/Apia",
  `Paris`                        = "Europe/Paris",
  `Tijuana`                      = "America/Tijuana",
  `Athens`                       = "Europe/Athens",
  `Brussels`                     = "Europe/Brussels",
  `Seoul`                        = "Asia/Seoul",
  `American Samoa`               = "Pacific/Pago_Pago",
  `Sydney`                       = "Australia/Sydney",
  `Zagreb`                       = "Europe/Zagreb",
  `Monterrey`                    = "America/Monterrey",
  `Bangkok`                      = "Asia/Bangkok",
  `Quito`                        = "America/Lima",
  `Chennai`                      = "Asia/Kolkata",
  `Berlin`                       = "Europe/Berlin",
  `Wellington`                   = "Pacific/Auckland",
  `Osaka`                        = "Asia/Tokyo",
  `Mid-Atlantic`                 = "Atlantic/South_Georgia",
  `Taipei`                       = "Asia/Taipei",
  `Guadalajara`                  = "America/Mexico_City",
  `Perth`                        = "Australia/Perth",
  `Auckland`                     = "Pacific/Auckland",
  `Guam`                         = "Pacific/Guam",
  `Vienna`                       = "Europe/Vienna",
  `Caracas`                      = "America/Caracas",
  `Brisbane`                     = "Australia/Brisbane",
  `Bern`                         = "Europe/Zurich",
  `Jakarta`                      = "Asia/Jakarta",
  `Newfoundland`                 = "America/St_Johns",
  `Nuku'alofa`                   = "Pacific/Tongatapu",
  `Buenos Aires`                 = "America/Argentina/Buenos_Aires",
  `Jerusalem`                    = "Asia/Jerusalem",
  `New Delhi`                    = "Asia/Kolkata",
  `Mumbai`                       = "Asia/Kolkata",
  `Georgetown`                   = "America/Guyana",
  `Stockholm`                    = "Europe/Stockholm",
  `Abu Dhabi`                    = "Asia/Muscat",
  `Novosibirsk`                  = "Asia/Novosibirsk",
  `Dhaka`                        = "Asia/Dhaka",
  `Sri Jayawardenepura`          = "Asia/Colombo",
  `Cairo`                        = "Africa/Cairo",
  `Tbilisi`                      = "Asia/Tbilisi",
  `Kabul`                        = "Asia/Kabul",
  `Rome`                         = "Europe/Rome",
  `Santiago`                     = "America/Santiago",
  `Midway Island`                = "Pacific/Midway",
  `Kuala Lumpur`                 = "Asia/Kuala_Lumpur",
  `International Date Line West` = "Etc/GMT+12",
  `Melbourne`                    = "Australia/Melbourne",
  `Mazatlan`                     = "America/Mazatlan",
  `Cape Verde Is.`               = "Atlantic/Cape_Verde",
  `Tokyo`                        = "Asia/Tokyo",
  `St. Petersburg`               = "Europe/Moscow",
  `Moscow`                       = "Europe/Moscow",
  `Port Moresby`                 = "Pacific/Port_Moresby",
  `Greenland`                    = "America/Nuuk",
  `Marshall Is.`                 = "Pacific/Majuro",
  `Kyiv`                         = "Europe/Kyiv",
  `Bucharest`                    = "Europe/Bucharest",
  `West Central Africa`          = "Africa/Algiers",
  `Bratislava`                   = "Europe/Bratislava",
  `Almaty`                       = "Asia/Almaty",
  `Helsinki`                     = "Europe/Helsinki",
  `Madrid`                       = "Europe/Madrid",
  `Lisbon`                       = "Europe/Lisbon",
  `Hanoi`                        = "Asia/Bangkok",
  `Karachi`                      = "Asia/Karachi",
  `Islamabad`                    = "Asia/Karachi",
  `Casablanca`                   = "Africa/Casablanca",
  `Adelaide`                     = "Australia/Adelaide",
  `Azores`                       = "Atlantic/Azores",
  `La Paz`                       = "America/La_Paz",
  `Tehran`                       = "Asia/Tehran",
  `Harare`                       = "Africa/Harare",
  `Riyadh`                       = "Asia/Riyadh",
  `Riga`                         = "Europe/Riga",
  `Skopje`                       = "Europe/Skopje",
  `Istanbul`                     = "Europe/Istanbul",
  `Dublin`                       = "Europe/Dublin",
  `Sofia`                        = "Europe/Sofia",
  `Warsaw`                       = "Europe/Warsaw",
  `Zurich`                       = "Europe/Zurich",
  `Ekaterinburg`                 = "Asia/Yekaterinburg",
  `Prague`                       = "Europe/Prague",
  `Magadan`                      = "Asia/Magadan",
  `Budapest`                     = "Europe/Budapest",
  `Vilnius`                      = "Europe/Vilnius",
  `Monrovia`                     = "Africa/Monrovia",
  `Saskatchewan`                 = "America/Regina",
  `Kathmandu`                    = "Asia/Kathmandu"
)

# needs-ID local clock time from the UTC instant and iNat's time zone name
# (Rails or Olson); unknown zones -> NA
local_time <- function(utc, tz) {
  olson <- coalesce(unname(rails_tz[tz]), if_else(tz %in% OlsonNames(), tz, NA_character_))
  out <- rep(NA_character_, length(utc))
  for (z in unique(na.omit(olson))) {
    i <- which(olson == z)
    out[i] <- format(with_tz(utc[i], z), "%H:%M:%S")
  }
  hms::as_hms(out)
}

# Point-in-tract join: returns id + geoid, drops points outside tracts,
# keeps the first tract per id where polygons overlap
join_tract <- function(df, id, lon, lat) {
  df %>%
    select(all_of(c(id, lon, lat))) %>%
    st_as_sf(coords = c(lon, lat), crs = 4326) %>%
    st_join(all_us_tracts, join = st_within) %>%
    st_drop_geometry() %>%
    filter(!is.na(geoid)) %>%
    filter(!duplicated(.data[[id]]))
}
# ==============================================================================


# Scope: 50 states + DC, FIPS <= 56 excludes territories
state_scope <- unique(fips_codes$state_code[as.integer(fips_codes$state_code) <= 56])
loaded_vintage <- NA


# LOOP 1: build missing needs-ID and GBIF caches, one year at a time
# ==============================================================================
for (current_year in years) {

  message(sprintf("\n=== %d: caches ===", current_year))
  inat_parquet_path <- file.path(parquet_dir, sprintf("needs_id_%d.parquet", current_year))
  gbif_parquet_path <- file.path(parquet_dir, sprintf("gbif_rg_b_%d.parquet", current_year))
  master_path       <- file.path(master_dir, sprintf("master_%d.parquet", current_year))

  # Master already built: caches (and tract shapes) aren't needed for this year
  if (file.exists(master_path)) {
    message(sprintf("master_%d exists; skipping caches", current_year))
    next
  }

  # Tract shapes are needed only to build a missing cache; loaded once per vintage
  tract_vintage <- if (current_year >= 2022) 2022 else 2020
  need_geom <- !file.exists(inat_parquet_path) || !file.exists(gbif_parquet_path)

  if (need_geom && !identical(loaded_vintage, tract_vintage)) {
    all_us_tracts <- lapply(state_scope, function(s) tracts(s, year = tract_vintage, cb = FALSE)) %>%
      bind_rows() %>%
      rename(geoid = GEOID) %>%
      mutate(geoid = pad11(geoid)) %>%
      select(geoid) %>%
      st_transform(4326) %>%
      st_make_valid()
    loaded_vintage <- tract_vintage
  }


  # Compile iNaturalist needs-ID observations from individual files OR
  # load pre-assembled parquet database to save memory
  # ==============================================================================
  if (!file.exists(inat_parquet_path)) {
    message(sprintf("No cached needs-ID data for %s; building from CSVs", current_year))

    inat_raw <- list.files(file.path(needs_id_dir, current_year),
                           pattern = "\\.csv$", full.names = TRUE, recursive = TRUE) %>%
      read_csv(show_col_types = FALSE, id = "source_file",
               col_types = cols(sound_url = col_character(),
                                image_url = col_character(),
                                description = col_character(),
                                tag_list = col_character(),
                                species_guess = col_character(),
                                common_name = col_character(),
                                private_place_guess = col_character(),
                                positioning_method = col_character(),
                                positioning_device = col_character(),
                                .default = col_guess())) %>%
      clean_names() %>%
      mutate(observed_on = as.Date(observed_on)) %>%
      filter(year(observed_on) == current_year, !is.na(longitude), !is.na(latitude)) %>%
      distinct(url, .keep_all = TRUE)

    inat_pts <- join_tract(inat_raw, "id", "longitude", "latitude")

    inat_data <- inat_raw %>%
      inner_join(inat_pts, by = "id") %>%
      rename(license_raw = license) %>%
      mutate(record_id     = url,
             source        = "inat_needs_id",
             quality_grade = "needs_id",
             observed_at   = parse_ts(time_observed_at),
             year          = as.integer(current_year)) %>%
      select(-url, -time_observed_at)

    stopifnot(!any(duplicated(inat_data$record_id)))

    message(sprintf("inat_data_%s: %d rows, %d unparsed observed_at",
                    current_year, nrow(inat_data), sum(is.na(inat_data$observed_at))))
    write_parquet(inat_data, inat_parquet_path)
    rm(inat_raw, inat_pts, inat_data); gc()
  } else {
    message(sprintf("Using cached %s", inat_parquet_path))
  }
  # ==============================================================================


  # Load GBIF research-grade observations from parquet database
  # ==============================================================================
  if (!file.exists(gbif_parquet_path)) {
    message(sprintf("No cached GBIF data for %s; building from parquet source", current_year))

    gbif_raw <- open_dataset(gbif_file) %>%
      filter(year == current_year, !is.na(decimalLatitude), !is.na(decimalLongitude)) %>%
      select(gbifID, occurrenceID, datasetKey,
             kingdom, phylum, class, order, family, genus, species,
             taxonRank, scientificName, verbatimScientificName,
             taxonKey, speciesKey, basisOfRecord,
             identifiedBy, dateIdentified, recordedBy, license, issue,
             decimalLatitude, decimalLongitude, coordinateUncertaintyInMeters,
             eventDate) %>%
      collect() %>%
      clean_names() %>%
      distinct(gbif_id, .keep_all = TRUE)

    gbif_pts <- join_tract(gbif_raw, "gbif_id", "decimal_longitude", "decimal_latitude")

    gbif_obs <- gbif_raw %>%
      inner_join(gbif_pts, by = "gbif_id") %>%
      rename(latitude                 = decimal_latitude,
             longitude                = decimal_longitude,
             positional_accuracy      = coordinate_uncertainty_in_meters,
             user_name                = recorded_by,
             license_raw              = license,
             scientific_name_verbatim = verbatim_scientific_name) %>%
      mutate(record_id       = occurrence_id,
             source          = "gbif_research",
             quality_grade   = "research",
             observed_on     = as.Date(substr(event_date, 1, 10), format = "%Y-%m-%d"),
             observed_time   = clock_time(event_date),
             date_identified = parse_ts(date_identified),
             gbif_id         = as.character(gbif_id),
             taxon_rank      = str_to_lower(taxon_rank),
             year            = as.integer(current_year),
             across(where(is.character), ~ na_if(.x, ""))) %>%
      filter(year(observed_on) == current_year) %>%
      select(-occurrence_id, -event_date)

    stopifnot(!any(duplicated(gbif_obs$record_id)))

    message(sprintf("gbif_obs_%s: %d rows, %d dropped by local-date re-filter, %d NA observed_time",
                    current_year, nrow(gbif_obs), nrow(gbif_pts) - nrow(gbif_obs),
                    sum(is.na(gbif_obs$observed_time))))
    write_parquet(gbif_obs, gbif_parquet_path)
    rm(gbif_raw, gbif_pts, gbif_obs)
  } else {
    message(sprintf("Using cached %s", gbif_parquet_path))
  }

}  # end LOOP 1
# ==============================================================================


# Observer crosswalk (single user id across sources) and taxonomy lookups;
# needed only when a master is missing
# ==============================================================================
master_paths <- file.path(master_dir, sprintf("master_%d.parquet", years))

if (!all(file.exists(master_paths))) {
  user_ref <- open_dataset(
    list.files(parquet_dir,
               pattern = "^needs_id_.*\\.parquet$", full.names = TRUE),
    unify_schemas = TRUE) %>%
    select(user_login, user_name) %>%
    distinct() %>%
    collect()

  logins <- user_ref %>%
    distinct(user_login) %>%
    mutate(k = tolower(trimws(user_login)))

  stopifnot(!any(duplicated(logins$k)))

  name_xwalk <- user_ref %>%
    filter(!is.na(user_name)) %>%
    distinct(user_login, k = tolower(trimws(user_name))) %>%
    add_count(k) %>%
    filter(n == 1)

  rm(user_ref)

  # Taxonomy lookups - one iNat taxonomy for both sources
  main_ranks  <- c("kingdom", "phylum", "class", "order", "family", "genus",
                   "species", "subspecies", "variety", "form")
  kingdom_ids <- c(`1` = "Animalia", `47126` = "Plantae", `47170` = "Fungi",
                   `48222` = "Chromista", `47686` = "Protozoa", `67333` = "Bacteria",
                   `151817` = "Archaea", `131236` = "Viruses")
  iconic_ids  <- c(kingdom_ids[c("1", "47126", "47170", "48222", "47686")],
                   `3` = "Aves", `20978` = "Amphibia", `26036` = "Reptilia",
                   `40151` = "Mammalia", `47178` = "Actinopterygii", `47115` = "Mollusca",
                   `47119` = "Arachnida", `47158` = "Insecta")

  taxa <- read_tsv(taxa_file, show_col_types = FALSE,
                   col_types = cols(taxon_id = "d", ancestry = "c", rank_level = "d",
                                    rank = "c", name = "c", active = "l")) %>%
    filter(active) %>%
    mutate(path    = paste(ancestry, taxon_id, sep = "/"),
           kingdom = unname(kingdom_ids[str_split_i(path, "/", 2)]))

  gbif_taxa <- open_dataset(file.path(parquet_dir, sprintf("gbif_rg_b_%d.parquet", years))) %>%
    distinct(scientific_name_verbatim, kingdom) %>%
    collect() %>%
    mutate(kingdom = coalesce(kingdom, "")) %>%   # Arrow joins never match NA keys
    inner_join(taxa %>% select(taxon_id, name, rank, taxon_kingdom = kingdom),
               by = c("scientific_name_verbatim" = "name"), relationship = "many-to-many") %>%
    mutate(in_k   = coalesce(taxon_kingdom == kingdom, FALSE),
           n_all  = n(),
           n_k    = sum(in_k),
           n_main = sum(rank %in% main_ranks),
           .by = c(scientific_name_verbatim, kingdom)) %>%
    filter(n_all == 1 | (n_k == 1 & in_k) | (n_k != 1 & n_main == 1 & rank %in% main_ranks)) %>%
    transmute(scientific_name_verbatim, kingdom,
              gbif_taxon_id = taxon_id,
              gbif_match    = case_when(n_all == 1 ~ "exact",
                                        n_k == 1   ~ "kingdom",
                                        TRUE       ~ "main_rank"))

  stopifnot(!anyDuplicated(gbif_taxa[c("scientific_name_verbatim", "kingdom")]))

  needs_ids <- open_dataset(file.path(parquet_dir, sprintf("needs_id_%d.parquet", years)),
                            unify_schemas = TRUE) %>%
    distinct(taxon_id) %>%
    collect()

  # Name, rank and iconic group of every taxon used by either source
  taxa_info <- taxa %>%
    filter(taxon_id %in% c(gbif_taxa$gbif_taxon_id, needs_ids$taxon_id)) %>%
    transmute(taxon_id, taxon_name = name, taxon_rank = rank,
              iconic_taxon = map_chr(str_split(path, "/"),
                                     \(p) last(iconic_ids[p[p %in% names(iconic_ids)]],
                                               default = NA_character_)))

  active_ids <- taxa_info$taxon_id   # plain vector for the Arrow %in% below

  rm(taxa, needs_ids); gc()
} else {
  message("All masters exist; skipping observer crosswalk and taxonomy lookups")
}
# ==============================================================================


# LOOP 2: write master_<year>.parquet for each year not yet written
# ==============================================================================
master_cols <- c("record_id", "source", "observed_on", "observed_time", "latitude", "longitude",
                 "positional_accuracy", "coordinates_obscured", "geoprivacy", "taxon_geoprivacy",
                 "license", "user_key", "geoid", "taxon_name_verbatim", "inat_taxon_id",
                 "taxon_name", "taxon_rank", "iconic_taxon", "taxon_match")

for (current_year in years) {

  message(sprintf("\n=== %d: master ===", current_year))
  inat_parquet_path <- file.path(parquet_dir, sprintf("needs_id_%d.parquet", current_year))
  gbif_parquet_path <- file.path(parquet_dir, sprintf("gbif_rg_b_%d.parquet", current_year))
  master_path       <- file.path(master_dir, sprintf("master_%d.parquet", current_year))

  if (file.exists(master_path)) {
    message(sprintf("Using existing %s", master_path))
    next
  }

  # Combine observations for year. Prioritize GBIF if record_id duplicates exist
  # GBIF contains only public licenses, so needs_id is filtered to match and
  # avoid spatially biasing downstream modeling.
  master_ds <- open_dataset(c(inat_parquet_path, gbif_parquet_path), unify_schemas = TRUE) %>%
    filter(source == "gbif_research" | license_raw %in% c("CC0", "CC-BY", "CC-BY-NC"))

  master_keys <- master_ds %>%
    select(record_id, source, geoid, user_login, user_name, observed_on,
           observed_at, time_zone, observed_time) %>%
    collect() %>%
    arrange(source != "gbif_research") %>%
    distinct(record_id, .keep_all = TRUE)

  print(master_keys %>% count(source))

  # Single user id; local clock time for both sources
  master_keys <- master_keys %>%
    mutate(k = tolower(trimws(coalesce(user_login, user_name))),
           user_key = coalesce(logins$user_login[match(k, logins$k)],
                               name_xwalk$user_login[match(k, name_xwalk$k)],
                               k),
           observed_time = if_else(source == "inat_needs_id",
                                   local_time(observed_at, time_zone), observed_time)) %>%
    select(-k)

  # Write master (public records only, restricted licenses dropped), unified to
  # master_cols. Streams to a temp folder (one part file), then renames it.
  master_tmp <- file.path(master_dir, sprintf("master_%d_tmp", current_year))
  unlink(master_tmp, recursive = TRUE)

  master_ds %>%
    semi_join(master_keys %>% select(record_id, source), by = c("record_id", "source")) %>%
    select(-observed_time) %>%
    left_join(master_keys %>% select(record_id, user_key, observed_time), by = "record_id") %>%
    mutate(kingdom = coalesce(kingdom, "")) %>%
    left_join(gbif_taxa, by = c("scientific_name_verbatim", "kingdom")) %>%
    mutate(needs_id            = source == "inat_needs_id",
           record_id           = as.integer(sub(".*/", "", record_id)),
           # public accuracy matches the public coordinates, as GBIF publishes
           positional_accuracy = if_else(needs_id, public_positional_accuracy, positional_accuracy),
           # CC-BY-NC / CC_BY_NC_4_0 -> cc_by_nc
           license             = gsub("_[0-9]_[0-9]$", "", gsub("-", "_", tolower(license_raw))),
           taxon_name_verbatim = if_else(needs_id, scientific_name, scientific_name_verbatim),
           inat_taxon_id       = if_else(needs_id & taxon_id %in% active_ids,
                                         taxon_id, gbif_taxon_id),
           taxon_match         = case_when(!is.na(gbif_match)             ~ gbif_match,
                                           needs_id & is.na(taxon_id)     ~ "no_id",
                                           needs_id & !is.na(inat_taxon_id) ~ "taxon_id",
                                           TRUE                           ~ "no_match")) %>%
    select(-taxon_rank) %>%   # GBIF's rank; replaced by iNat's below
    left_join(taxa_info, by = c("inat_taxon_id" = "taxon_id")) %>%
    mutate(inat_taxon_id = as.integer(inat_taxon_id)) %>%
    select(all_of(master_cols)) %>%
    write_dataset(master_tmp)

  part_files <- list.files(master_tmp, full.names = TRUE, recursive = TRUE)
  stopifnot(length(part_files) == 1, file.rename(part_files, master_path))
  unlink(master_tmp, recursive = TRUE)

  # Self-check: schema, unique ids, license and match vocabularies
  master_chk <- open_dataset(master_path) %>%
    summarise(rows        = n(),
              ids         = n_distinct(record_id),
              na_ids      = sum(is.na(record_id)),
              bad_license = sum(!license %in% c("cc0", "cc_by", "cc_by_nc")),
              bad_match   = sum(!taxon_match %in% c("taxon_id", "exact", "kingdom", "main_rank",
                                                    "no_match", "no_id"))) %>%
    collect()

  stopifnot(identical(names(open_dataset(master_path)), master_cols),
            master_chk$rows == master_chk$ids, master_chk$na_ids == 0,
            master_chk$bad_license == 0, master_chk$bad_match == 0)

  open_dataset(master_path) %>% count(source, taxon_match) %>% collect() %>% print()

  message(sprintf("master_%s written to %s", current_year, master_path))
  rm(master_ds, master_keys); gc()

}  # end LOOP 2

suppressWarnings(rm(logins, name_xwalk, gbif_taxa, taxa_info, active_ids))
stopifnot(all(file.exists(master_paths)))
# ==============================================================================


# Compare master counts to iNaturalist API totals, all years
# ==============================================================================
master_counts <- open_dataset(master_paths) %>%
  mutate(year = year(observed_on)) %>%
  count(year, source) %>%
  collect() %>%
  mutate(quality_grade = recode(source, inat_needs_id = "needs_id", gbif_research = "research"))

inat_total <- function(yr, grade) {
  Sys.sleep(1)  # iNat API asks for <= 1 request/second
  jsonlite::fromJSON(sprintf(
    paste0("https://api.inaturalist.org/v1/observations?per_page=0&place_id=1",
           "&d1=%d-01-01&d2=%d-12-31&quality_grade=%s&license=cc0,cc-by,cc-by-nc"),
    yr, yr, grade))$total_results
}

api_counts <- master_counts %>%
  distinct(year, quality_grade) %>%
  mutate(api = map2_int(year, quality_grade, inat_total))

comparison <- master_counts %>%
  rename(master = n) %>%
  left_join(api_counts, by = c("year", "quality_grade")) %>%
  mutate(diff = api - master, pct_diff = round(100 * diff / api, 2)) %>%
  arrange(quality_grade, year)

comparison

# Totals across years
comparison %>%
  group_by(quality_grade) %>%
  summarise(across(c(master, api, diff), sum)) %>%
  mutate(pct_diff = round(100 * diff / api, 2))
# ==============================================================================
