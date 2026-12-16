# Compare exact-site and nearest-site-buffer summaries of housing-unit points.

rm(list = ls())
gc()

library(dplyr)
library(sf)

env <- new.env()
source(here::here(".env"), local = env)
source(here::here("src", "deterministic", "config.R"))

analysis_dir <- file.path(env$wd, "out", "analysis", "smc-site-validation-oct-2026")
comparison_dir <- file.path(analysis_dir, "smc_sites_comparison")
results_dir <- file.path(estimate_dir, "results", reference_date, "supplementary_data")
housing_unit_file <- file.path(
  results_dir,
  "housing_unit_population",
  paste0("housing_unit_population_", reference_date, ".gpkg")
)
sites_file <- file.path(comparison_dir, "12GHC_BLDA_sites.gpkg")
comparison_file <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_population_comparison_", reference_date, ".csv")
)
metrics_file <- file.path(analysis_dir, paste0("housing_unit_buffer_metrics_", reference_date, ".csv"))
site_estimates_file <- file.path(analysis_dir, paste0("housing_unit_buffer_site_estimates_", reference_date, ".csv"))

required_files <- c(housing_unit_file, sites_file, comparison_file)
if (any(!file.exists(required_files))) {
  stop("Missing SMC comparison or housing-unit inputs: ",
       paste(required_files[!file.exists(required_files)], collapse = ", "))
}

sites <- st_read(sites_file, quiet = TRUE)
comparison <- read.csv(comparison_file, stringsAsFactors = FALSE)
points <- st_read(housing_unit_file, layer = "housing_unit_population", quiet = TRUE)
if (st_crs(sites) != st_crs(points)) {
  stop("SMC polygons and housing-unit points have different CRSs.")
}
if (!all(c("site_code", "smc_population") %in% names(sites)) ||
    !all(c("site_code", "smc_population", "housing_unit_population", "model_population") %in% names(comparison))) {
  stop("SMC comparison inputs are missing required site population fields.")
}

# Summarize point estimates once per nearest site, within each distance threshold.
nearest_site <- st_nearest_feature(points, sites)
nearest_distance_m <- as.numeric(st_distance(
  points,
  sites[nearest_site, ],
  by_element = TRUE
))
point_population <- st_drop_geometry(points)$allocated_population
buffer_distances_m <- c(50, 100, 250, 500)

site_estimates <- lapply(buffer_distances_m, function(distance_m) {
  included <- nearest_distance_m <= distance_m
  totals <- tapply(point_population[included], sites$site_code[nearest_site[included]], sum)
  data.frame(
    site_code = sites$site_code,
    buffer_m = distance_m,
    housing_unit_population = unname(totals[sites$site_code]),
    stringsAsFactors = FALSE
  ) |>
    mutate(housing_unit_population = coalesce(housing_unit_population, 0))
}) |>
  bind_rows() |>
  left_join(
    comparison |> select(site_code, smc_population, model_population),
    by = "site_code"
  )

exact_estimates <- comparison |>
  transmute(
    site_code,
    buffer_m = 0,
    housing_unit_population,
    smc_population,
    model_population
  )
site_estimates <- bind_rows(exact_estimates, site_estimates) |>
  mutate(
    error = housing_unit_population - smc_population,
    absolute_error = abs(error)
  )

summarize_method <- function(data, method) {
  data |>
    summarise(
      method = method,
      site_count = n(),
      smc_total = sum(smc_population),
      estimate_total = sum(housing_unit_population),
      total_bias = estimate_total - smc_total,
      mean_site_bias = mean(error),
      median_site_bias = median(error),
      mae = mean(absolute_error),
      rmse = sqrt(mean(error^2)),
      pearson_correlation = cor(housing_unit_population, smc_population),
      spearman_correlation = cor(housing_unit_population, smc_population, method = "spearman")
    )
}

baseline <- comparison |>
  transmute(
    site_code,
    buffer_m = 0,
    housing_unit_population,
    smc_population,
    model_population
  ) |>
  mutate(error = housing_unit_population - smc_population,
         absolute_error = abs(error))
raster_baseline <- comparison |>
  transmute(
    site_code,
    housing_unit_population = model_population,
    smc_population,
    model_population,
    error = model_population - smc_population,
    absolute_error = abs(error)
  )

metrics <- bind_rows(
  summarize_method(raster_baseline, "fractional_raster"),
  summarize_method(baseline, "housing_points_exact"),
  lapply(buffer_distances_m, function(distance_m) {
    summarize_method(
      filter(site_estimates, buffer_m == distance_m),
      paste0("housing_points_nearest_buffer_", distance_m, "m")
    )
  }) |> bind_rows()
)

dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(metrics, metrics_file, row.names = FALSE)
write.csv(site_estimates, site_estimates_file, row.names = FALSE)
cat("Wrote buffer sensitivity metrics and site estimates for ", reference_date, ".\n", sep = "")
