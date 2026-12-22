# 05_full_candidate_model_fit.R
# Purpose: fit candidate model set to full dataset, rank by AICc,
# diagnose impervious global model, plot effects
#
# Created: 2026-10-15
# Revised: 2026-12-22
# Author: Sara Bombaci
# AI Statement: Claude Opus 5.5 used to clean and condense code

library(tidyverse)
library(glmmTMB)
library(MuMIn)
library(DHARMa)
library(performance)
library(sf)
library(tigris)
library(spdep)
library(ggeffects)
library(patchwork)

# Directories and configuration
# ==============================================================================
root       <- here::here()   # repository root, found from any working directory
out_dir    <- file.path(root, "output")   # gitignored
cache_dir  <- file.path(out_dir, "fitted_models_cache")
model_data <- read_csv(file.path(root, "data/modeling/model_data_final.csv"))

dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)


# 1. FIT CANDIDATE MODEL SET (each model saved to disk to limit RAM)
# ==============================================================================

base_random <- " + (1 | state_fp:county_fp) + (1 | geoid)"

# Fits one NB2 model and saves it to the cache; skips models already cached.
# Delete fitted_models_cache/ when model_data changes, or old fits are reused.
fit_save <- function(name, rhs) {
  path <- file.path(cache_dir, paste0(name, ".rds"))
  if (file.exists(path)) return(invisible())
  message("Fitting ", name)
  fit <- glmmTMB(as.formula(paste("total_obs ~", rhs, base_random)),
                 family = nbinom2, data = model_data)
  saveRDS(fit, path)
  rm(fit)
  gc()
}

# Individual substantive/environmental predictor terms
predictors <- c(
  "males_pct", "bipoc_pct", "black_pct", "amerind_pct", "asian_pct",
  "pacific_pct", "other_pct", "two_plus_pct", "hisp_pct",
  "disability_pct", "scale(medage)", "scale(med_income)",
  "scale(mean_richness_usgs)", "scale(mean_temp)", "scale(mean_precip)",
  "scale(mean_temp):scale(mean_precip)", "log1p(water_area_km)",
  "log1p(park_area_km)", "edu_ba_plus_pct"
)

# A-D. Intercept, population and year models
fit_save("intercept",   "1")
fit_save("totpop",      "log(totpop)")
fit_save("year",        "factor(year)")
fit_save("year_totpop", "log(totpop) + factor(year)")

# E-G. Single-predictor additions (males_pct never combined with log(totpop))
for (pred in setdiff(predictors, "males_pct")) {
  fit_save(paste0("totpop_plus_", make.names(pred)), paste("log(totpop) +", pred))
  fit_save(paste0("year_totpop_plus_", make.names(pred)), paste("log(totpop) + factor(year) +", pred))
}
for (pred in predictors) {
  fit_save(paste0("year_plus_", make.names(pred)), paste("factor(year) +", pred))
}

# H. Predictor pairs: no males_pct, not medage with education, at most one race term
race_terms <- c("bipoc_pct", "black_pct", "amerind_pct", "asian_pct",
                "pacific_pct", "other_pct", "two_plus_pct", "hisp_pct")

valid_pairs <- Filter(function(pair) {
  !"males_pct" %in% pair &&
    !all(c("scale(medage)", "edu_ba_plus_pct") %in% pair) &&
    sum(pair %in% race_terms) <= 1
}, combn(predictors, 2, simplify = FALSE))

for (pair in valid_pairs) {
  fit_save(paste0("year_totpop_plus_", make.names(pair[1]), "_and_", make.names(pair[2])),
           paste("log(totpop) + factor(year) +", pair[1], "+", pair[2]))
}

# I. Global models and other hypotheses
# Education and income are highly correlated, so globals use one or the other.
# Scaling predictors does not change fit or AIC.
tp1_core <- "factor(year) + log(totpop) + scale(mean_richness_usgs) + log1p(park_area_km) + scale(mean_richness_usgs):log1p(park_area_km)"
ba2_core <- "factor(year) + log(totpop) + black_pct + edu_ba_plus_pct + log1p(park_area_km)"

hypotheses <- c(
  global_model = paste(
    "log(totpop) + males_pct + bipoc_pct + disability_pct + scale(medage) + scale(med_income) +",
    "scale(mean_richness_usgs) + scale(mean_temp) + scale(mean_precip) + factor(year) +",
    "log1p(water_area_km) + log1p(park_area_km) + scale(mean_temp):scale(mean_precip)"),
  global_edu_instead_of_income = paste(
    "log(totpop) + males_pct + bipoc_pct + disability_pct + scale(medage) + edu_ba_plus_pct +",
    "scale(mean_richness_usgs) + scale(mean_temp) + scale(mean_precip) + factor(year) +",
    "log1p(water_area_km) + log1p(park_area_km) + scale(mean_temp):scale(mean_precip)"),
  global_edu_instead_of_income_scaled = paste(
    "log(totpop) + scale(males_pct) + scale(bipoc_pct) + scale(disability_pct) + scale(medage) +",
    "scale(edu_ba_plus_pct) + scale(mean_richness_usgs) + scale(mean_temp) + scale(mean_precip) +",
    "factor(year) + log1p(water_area_km) + log1p(park_area_km) + scale(mean_temp):scale(mean_precip)"),
  global_edu_instead_of_income_scaled_Impervious = paste(
    "log(totpop) + scale(males_pct) + scale(bipoc_pct) + scale(disability_pct) + scale(medage) +",
    "scale(edu_ba_plus_pct) + scale(mean_richness_usgs) + scale(mean_temp) + scale(mean_precip) +",
    "factor(year) + log1p(water_area_km) + log1p(park_area_km) + scale(pct_impervious) +",
    "scale(mean_temp):scale(mean_precip)"),
  BA1 = paste(
    "log(totpop) + males_pct + bipoc_pct + scale(medage) + edu_ba_plus_pct +",
    "scale(mean_richness_usgs) + scale(mean_temp^2) + scale(mean_precip^2) + factor(year) +",
    "log1p(water_area_km) + log1p(park_area_km)"),
  BA2 = ba2_core,
  CA1 = "males_pct + bipoc_pct + disability_pct + scale(medage) + factor(year) + scale(med_income)",
  CA2 = "factor(year) + scale(med_income) + bipoc_pct + scale(med_income):bipoc_pct",
  CA3 = "factor(year) + log(totpop) + log1p(park_area_km) + log(totpop):log1p(park_area_km)",
  CA4 = "factor(year) + log(totpop) + log1p(water_area_km) + log(totpop):log1p(water_area_km)",
  VY1 = "factor(year) + land_area_km + log1p(park_area_km) + scale(mean_richness_usgs)",
  TP1 = tp1_core,
  impervious1 = "log(totpop) + factor(year) + scale(pct_impervious)",
  impervious2 = "log(totpop) + factor(year) + log1p(park_area_km) + scale(pct_impervious) + scale(totpop):scale(park_area_km)",
  impervious3 = "log(totpop) + factor(year) + log1p(water_area_km) + scale(pct_impervious) + scale(totpop):scale(water_area_km)",
  impervious4 = "factor(year) + log(totpop) + scale(bipoc_pct) + scale(pct_impervious) + scale(edu_ba_plus_pct) + log1p(park_area_km)"
)

for (h in names(hypotheses)) fit_save(h, hypotheses[[h]])

# TP1 and BA2 plus each single predictor
for (pred in predictors) {
  fit_save(paste0("TP1_plus_", make.names(pred)), paste(tp1_core, "+", pred))
  fit_save(paste0("BA2_plus_", make.names(pred)), paste(ba2_core, "+", pred))
}


# 2. AICc TABLE FROM DISK (one model in memory at a time)
# ==============================================================================

aic_results <- list.files(cache_dir, pattern = "\\.rds$", full.names = TRUE) %>%
  map_dfr(function(f) {
    fit <- readRDS(f)
    tibble(Model = tools::file_path_sans_ext(basename(f)),
           K     = attr(logLik(fit), "df"),
           AIC   = AIC(fit),
           AICc  = MuMIn::AICc(fit))
  }) %>%
  mutate(Delta_AICc = AICc - min(AICc, na.rm = TRUE),
         Weight     = exp(-0.5 * Delta_AICc) / sum(exp(-0.5 * Delta_AICc), na.rm = TRUE)) %>%
  arrange(AICc)

gc()
print(aic_results)
write_csv(aic_results, file.path(out_dir, "model_selection_aic_table.csv"))


# 3. DIAGNOSTICS: impervious global model
# ==============================================================================
global_imp <- readRDS(file.path(cache_dir, "global_edu_instead_of_income_scaled_Impervious.rds"))

diagnose(global_imp)
global_model_residuals <- simulateResiduals(global_imp, n = 250)
plot(global_model_residuals)
testDispersion(global_model_residuals)
testOutliers(global_model_residuals, type = "bootstrap")
testZeroInflation(global_model_residuals)

# Random effect variances and collinearity
VarCorr(global_imp)
check_collinearity(global_imp)

# Residuals against each predictor in the model
par(mfrow = c(3, 4), mar = c(4, 4, 2, 1))
walk(setdiff(all.vars(formula(global_imp)), c("total_obs", "year", "state_fp", "county_fp", "geoid")),
     \(x) plotResiduals(global_model_residuals, form = model_data[[x]], xlab = x))
par(mfrow = c(1, 1))
plotResiduals(global_model_residuals, form = factor(model_data$year))
plotResiduals(global_model_residuals, form = factor(model_data$ruca_num))

# Spatial autocorrelation checks
# Tract centroids (2022 cartographic boundaries; Connecticut planning-region codes)
tract_coords <- unique(model_data$state_fp) %>%
  map(\(s) tracts(state = s, cb = TRUE, year = 2022, progress_bar = FALSE)) %>%
  do.call(rbind, .) %>%
  filter(GEOID %in% model_data$geoid) %>%
  st_transform(5070) %>%
  st_centroid() %>%
  arrange(GEOID) %>%
  {bind_cols(st_drop_geometry(.), as_tibble(st_coordinates(.)))}
stopifnot(identical(tract_coords$GEOID, levels(factor(model_data$geoid))))

# 8-nearest-neighbour weights
tract_weights <- knearneigh(cbind(tract_coords$X, tract_coords$Y), k = 8) %>%
  knn2nb() %>%
  nb2listw(style = "W")

# Moran's I on tract-aggregated residuals
global_model_residuals %>%
  recalculateResiduals(group = model_data$geoid) %>%
  residuals(quantileFunction = qnorm, outlierValues = c(-7, 7)) %>%
  moran.test(tract_weights)

# Moran's I on tract random effects
ranef(global_imp)$cond$geoid[tract_coords$GEOID, 1] %>%
  moran.test(tract_weights)


# 4. PLOTS AND RESULTS
# ==============================================================================
# Marginal and conditional R2
r2(global_imp)

# Effects plot: rate ratios with 95% Wald CIs
term_labels <- c(
  "log(totpop)"                         = "Total Population (log)",
  "scale(males_pct)"                    = "Male Population (%)",
  "scale(bipoc_pct)"                    = "BIPOC Population (%)",
  "scale(disability_pct)"               = "Population with Disability (%)",
  "scale(medage)"                       = "Median Age",
  "scale(edu_ba_plus_pct)"              = "Higher Education (Bachelor's+ %)",
  "scale(mean_richness_usgs)"           = "Species Richness",
  "scale(mean_temp)"                    = "Mean Temperature",
  "scale(mean_precip)"                  = "Mean Precipitation",
  "scale(pct_impervious)"               = "Impervious Cover (%)",
  "factor(year)2021"                    = "Year: 2021 (vs 2020)",
  "factor(year)2022"                    = "Year: 2022 (vs 2020)",
  "factor(year)2023"                    = "Year: 2023 (vs 2020)",
  "factor(year)2024"                    = "Year: 2024 (vs 2020)",
  "log1p(water_area_km)"                = "Water Area (log km²)",
  "log1p(park_area_km)"                 = "Park Area (log km²)",
  "scale(mean_temp):scale(mean_precip)" = "Temp × Precip Interaction"
)

confint(global_imp, parm = "beta_", method = "wald") %>%
  as.data.frame() %>%
  rownames_to_column("term") %>%
  mutate(term = sub("^cond\\.", "", term)) %>%
  filter(term != "(Intercept)") %>%
  mutate(across(c(`2.5 %`, `97.5 %`, Estimate), exp),
         clean_term = fct_reorder(coalesce(unname(term_labels[term]), term), Estimate)) %>%
  ggplot(aes(x = Estimate, y = clean_term)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.8) +
  geom_pointrange(aes(xmin = `2.5 %`, xmax = `97.5 %`), linewidth = 0.9, colour = "#096f64") +
  scale_x_log10(breaks = c(0.25, 0.5, 0.75, 1, 1.5, 2, 3),
                labels = function(x) sprintf("%+.0f%%", (x - 1) * 100)) +
  labs(x = "% Change in Expected iNaturalist Observations (95% Wald CI)",
       y = NULL,
       title = "Effect Sizes of Predictors on Total Census Tract Observations") +
  theme_classic(base_size = 16) +
  theme(plot.title   = element_text(face = "bold", size = 18, hjust = 0),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.text.y  = element_text(size = 16),
        axis.text.x  = element_text(size = 16))

# Partial response curves
predictor_labels <- c(
  "totpop"              = "Total Population",
  "males_pct"           = "Male Population (%)",
  "bipoc_pct"           = "BIPOC Population (%)",
  "disability_pct"      = "Population with Disability (%)",
  "medage"              = "Median Age (Years)",
  "edu_ba_plus_pct"     = "Higher Education (Bachelor's+ %)",
  "mean_richness_usgs"  = "USGS Species Richness Index",
  "mean_temp"           = "Mean Temperature (°C)",
  "mean_precip"         = "Mean Precipitation (mm)",
  "pct_impervious"      = "Impervious Cover (%)",
  "year"                = "Observation Year",
  "water_area_km"       = "Water Area (sq km)",
  "park_area_km"        = "Park Area (sq km)"
)

continuous_predictors <- setdiff(names(predictor_labels), "year")

# Predictions at 70 grid points across each predictor's range
create_partial_plot <- function(pred_var, model, labels_map) {
  eff <- ggpredict(model, terms = paste0(pred_var, " [n=70]"))
  ggplot(eff, aes(x = x, y = predicted)) +
    geom_line(color = "#096f64", linewidth = 1) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#096f64") +
    labs(x = labels_map[[pred_var]], y = "Predicted Total Obs.") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
          axis.title = element_text(size = 10, face = "bold"),
          panel.grid.minor = element_blank())
}

plot_list <- lapply(continuous_predictors, create_partial_plot,
                    model = global_imp, labels_map = predictor_labels)
names(plot_list) <- continuous_predictors

# Discrete plot for year
plot_list[["year"]] <- ggpredict(global_imp, terms = "year") %>%
  ggplot(aes(x = factor(x), y = predicted)) +
  geom_pointrange(aes(ymin = conf.low, ymax = conf.high), color = "#096f64", size = 0.6) +
  labs(x = predictor_labels[["year"]], y = "Predicted Total Observations") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
        axis.title = element_text(size = 9),
        panel.grid.minor = element_blank())

# Temperature y-axis labels as integers
plot_list[["mean_temp"]] <- plot_list[["mean_temp"]] +
  scale_y_continuous(labels = scales::label_number(accuracy = 1))

# 13 panels: 2 columns x 7 rows, small space between plots
combined_plot <- wrap_plots(plot_list, ncol = 2, nrow = 7, byrow = TRUE) &
  theme(plot.margin = margin(5, 5, 5, 5))

print(combined_plot)

# Full-page portrait figure (TIFF) and PNG for slides or paper
ggsave(file.path(out_dir, "partial_response_curves_fullpage2.tiff"), combined_plot,
       width = 8.5, height = 11, units = "in", dpi = 600, compression = "lzw")
ggsave(file.path(out_dir, "partial_response_curves.png"), combined_plot,
       width = 8.5, height = 11, dpi = 600)

# Display and save each plot individually
lapply(plot_list, print)

dir.create(file.path(out_dir, "individual_plots"), showWarnings = FALSE)
for (term_name in names(plot_list)) {
  ggsave(file.path(out_dir, "individual_plots", paste0(gsub("[^A-Za-z0-9_]", "_", term_name), ".png")),
         plot_list[[term_name]], width = 5, height = 4, dpi = 300)
}
