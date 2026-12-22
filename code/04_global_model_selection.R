# 04_global_model_selection.R
# Purpose: screen predictor correlations; fit global NB model to a 5% tract
# subsample, assess linearity, compare NB1, NB2, ZINB, and hurdle models by AIC
#
# Created: 2026-10-05
# Revised: 2026-12-22
# Author: Trent Pearce
# AI Statement: Claude Opus 5.5 used to clean and condense code

library(tidyverse)
library(glmmTMB)
library(DHARMa)
library(performance)
library(sf)
library(tigris)

# Directories and configuration
# ==============================================================================
root       <- here::here()   # repository root, found from any working directory
model_data <- read_csv(file.path(root, "data/modeling/model_data_final.csv"))

# Collinearity screen: Pearson correlation between candidate predictors,
# pairs with |r| > 0.7
model_data %>%
  select(-c(geoid, county_fp, state_fp, rg_obs, needs_id_obs, total_obs, unique_observers, observer_days)) %>%
  cor(method = "pearson", use = "complete.obs") %>%
  as.data.frame() %>%
  rownames_to_column("var1") %>%
  pivot_longer(-var1, names_to = "var2", values_to = "r") %>%
  filter(var1 < var2, abs(r) > 0.7) %>%
  arrange(desc(abs(r)))

# Ranks models by AIC, prints the table, returns the best model
best_by_aic <- function(...) {
  tab <- AIC(...)
  rownames(tab) <- sapply(substitute(list(...))[-1], deparse)
  tab <- tab %>%
    rownames_to_column("model") %>%
    mutate(delta_AIC = AIC - min(AIC, na.rm = TRUE)) %>%
    arrange(AIC) %>%
    print()
  get(tab$model[1])
}


# Global formula
# ==============================================================================
global_formula <- total_obs ~
  log(totpop) +
  scale(males_pct) +
  scale(bipoc_pct) +
  scale(disability_pct) +
  scale(medage) +
  scale(edu_ba_plus_pct) +
  scale(mean_richness_usgs) +
  scale(mean_temp) +
  scale(mean_precip) +
  scale(mean_temp):scale(mean_precip) +
  factor(year) +
  log1p(water_area_km) +
  log1p(park_area_km) +
  scale(pct_impervious) +
  (1 | state_fp:county_fp) +
  (1 | geoid)


# Subsample 5% of tracts, all years (geoid random effect for repeated years)
# ==============================================================================
set.seed(1)
model_data_sub <- model_data %>%
  filter(geoid %in% sample(unique(geoid), round(n_distinct(geoid) * 0.05)))

# Fit global negative binomial model
# ==============================================================================
nb2_global <- glmmTMB(global_formula, family = nbinom2, data = model_data_sub)

diagnose(nb2_global)
nb2_global_residuals <- simulateResiduals(nb2_global, n = 250)
plot(nb2_global_residuals)
testDispersion(nb2_global_residuals)
testOutliers(nb2_global_residuals, type = "bootstrap")

# Link-scale linearity assessment
par(mfrow = c(3, 4), mar = c(4, 4, 2, 1))
walk(setdiff(all.vars(global_formula), c("total_obs", "year", "state_fp", "county_fp", "geoid")),
     \(x) plotResiduals(nb2_global_residuals, form = model_data_sub[[x]], xlab = x))
par(mfrow = c(1, 1))

# Quick check to assess fit of tract-level random effect
VarCorr(nb2_global)
AIC(nb2_global, update(nb2_global, . ~ . - (1 | geoid)))
# RE supported by -10,000 AIC, lolz

# NB1 error structure test
# ==============================================================================
nb1_global <- update(nb2_global, family = nbinom1)

# Zero-inflated and hurdle NB2 models
# ==============================================================================
zinb2_global <- glmmTMB(global_formula,
                        ziformula = global_formula[-2],
                        family    = nbinom2,
                        data      = model_data_sub,
                        control   = glmmTMBControl(optCtrl = list(iter.max = 10000, eval.max = 10000)))
diagnose(zinb2_global)

hurdle_global <- glmmTMB(global_formula,
                         ziformula = global_formula[-2],
                         family    = truncated_nbinom2,
                         data      = model_data_sub,
                         control   = glmmTMBControl(optCtrl = list(iter.max = 10000, eval.max = 10000)))
diagnose(hurdle_global)

# Select model by AIC
# ==============================================================================
top_global <- best_by_aic(nb2_global, nb1_global, zinb2_global, hurdle_global)

# Collinearity and spatial autocorrelation on subsample
# ==============================================================================
check_collinearity(top_global)

tract_coords <- unique(model_data_sub$state_fp) %>%
  map(\(s) tracts(state = s, cb = TRUE, year = 2022, progress_bar = FALSE)) %>%
  do.call(rbind, .) %>%
  filter(GEOID %in% model_data_sub$geoid) %>%
  st_transform(5070) %>%
  st_centroid() %>%
  arrange(GEOID) %>%
  {bind_cols(st_drop_geometry(.), as_tibble(st_coordinates(.)))}
stopifnot(identical(tract_coords$GEOID, levels(factor(model_data_sub$geoid))))

simulateResiduals(top_global, n = 250) %>%
  recalculateResiduals(group = model_data_sub$geoid) %>%
  testSpatialAutocorrelation(x = tract_coords$X, y = tract_coords$Y, plot = FALSE)
