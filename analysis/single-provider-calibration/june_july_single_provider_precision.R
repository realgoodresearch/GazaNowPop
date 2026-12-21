# Quantify P2-only raster differences relative to matched P1+P2 estimates.

library(terra)

env <- new.env()
source(here::here(".env"), local = env)

calibration_root <- file.path(
  env$wd,
  "out",
  "analysis",
  "single-provider-calibration"
)
analysis_root <- file.path(
  calibration_root,
  "old_scripts",
  "june_july_provider_mode_comparison"
)
output_dir <- file.path(calibration_root, "june_july_single_provider_precision")
dates <- c("2026-06-09", "2026-07-14")
expected_total <- 2.1e6

summarise_date <- function(date) {
  date_root <- file.path(analysis_root, date)
  two_provider_dir <- file.path(date_root, "model", date)
  single_provider_dir <- file.path(date_root, "single-p2", "model", date)
  two_file <- file.path(two_provider_dir, "population.tif")
  single_file <- file.path(single_provider_dir, "population.tif")
  two_metadata_file <- file.path(two_provider_dir, "telecom_metadata.csv")
  single_metadata_file <- file.path(single_provider_dir, "telecom_metadata.csv")
  vintages_file <- file.path(date_root, "data", "input_vintages.csv")

  required <- c(two_file, single_file, two_metadata_file,
                single_metadata_file, vintages_file)
  missing <- required[!file.exists(required)]
  if (length(missing)) {
    stop("Missing paired model input or output for ", date, ".")
  }

  two_provider <- rast(two_file)
  single_provider <- rast(single_file)
  if (!compareGeom(two_provider, single_provider, stopOnError = FALSE)) {
    stop("Provider-mode rasters do not share a grid for ", date, ".")
  }

  two_values <- values(two_provider, mat = FALSE)
  single_values <- values(single_provider, mat = FALSE)
  if (!identical(is.na(two_values), is.na(single_values))) {
    stop("Provider-mode rasters have different spatial masks for ", date, ".")
  }
  valid <- !is.na(two_values)
  reference <- two_values[valid]
  estimate <- single_values[valid]
  if (any(!is.finite(reference)) || any(!is.finite(estimate)) ||
      any(reference < 0) || any(estimate < 0)) {
    stop("Provider-mode rasters contain invalid values for ", date, ".")
  }

  two_total <- sum(reference)
  single_total <- sum(estimate)
  if (abs(two_total - expected_total) > 1 ||
      abs(single_total - expected_total) > 1) {
    stop("Provider-mode raster totals do not match model scaling for ", date, ".")
  }

  absolute_difference <- abs(estimate - reference)
  positive_reference <- reference > 0
  absolute_percent_difference <- absolute_difference[positive_reference] /
    reference[positive_reference] * 100

  two_metadata <- read.csv(two_metadata_file, colClasses = "character")
  single_metadata <- read.csv(single_metadata_file, colClasses = "character")
  vintages <- read.csv(vintages_file, colClasses = "character")
  if (nrow(two_metadata) != 1L || nrow(single_metadata) != 1L ||
      two_metadata$reference_date != date ||
      single_metadata$reference_date != date ||
      two_metadata$provider_mode != "P1+P2" ||
      single_metadata$provider_mode != "P2" ||
      two_metadata$provider2_date != single_metadata$provider2_date ||
      nrow(vintages) != 1L ||
      vintages$grid_version != "exact-100m-v1" ||
      vintages$coverage_version != "coastal-tents-v1" ||
      vintages$tent_date != "2026-07-01") {
    stop("Provider, date, or input-vintage metadata do not match for ", date, ".")
  }

  data.frame(
    reference_date = date,
    provider1_observation_date = two_metadata$provider1_date,
    provider2_observation_date = two_metadata$provider2_date,
    tent_date = vintages$tent_date,
    grid_version = vintages$grid_version,
    coverage_version = vintages$coverage_version,
    two_provider_total = two_total,
    p2_total = single_total,
    mean_absolute_cell_difference = mean(absolute_difference),
    root_mean_square_cell_difference = sqrt(mean((estimate - reference)^2)),
    raster_correlation = cor(reference, estimate),
    spatial_total_variation_percent = 50 *
      sum(absolute_difference) / expected_total,
    median_absolute_percent_difference = median(absolute_percent_difference),
    p90_absolute_percent_difference = unname(
      quantile(absolute_percent_difference, 0.90)
    ),
    p95_absolute_percent_difference = unname(
      quantile(absolute_percent_difference, 0.95)
    ),
    stringsAsFactors = FALSE
  )
}

metrics <- do.call(rbind, lapply(dates, summarise_date))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE, mode = "0700")
output_file <- file.path(output_dir, "provider_mode_precision_metrics.csv")
if (file.exists(output_file)) {
  stop("Precision metrics already exist; review before replacing: ", output_file)
}
write.csv(metrics, output_file, row.names = FALSE)
Sys.chmod(output_file, mode = "0600")

cat("Raster-level precision metrics completed for both dates.\n")
