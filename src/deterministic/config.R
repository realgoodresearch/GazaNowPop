# Shared deterministic settings. Each numbered script loads .env first.

#---- USER OPTIONS (edit these settings) ----#
reference_date <- "2026-12-08"
active_providers <- c("P1", "P2") # Set to "P1" or "P2" for single-provider mode.
grid_version <- "exact-100m-v1" # Use "historical" to reproduce the original grid.
coverage_version <- "coastal-tents-v1" # Use NULL to disable coastal expansion.
single_provider_method <- "recency_weighted_cap" # Or "uncalibrated"; ignored for P1+P2.
single_provider_calibration_half_life_days <- 90
single_provider_calibration_factor_cap <- c(0.5, 2.0)
single_provider_calibration_min_history_dates <- 4L

#---- DERIVED SETTINGS (computed from the options above) ----#
# Keep outputs for different grids and coverage versions in separate directories.
workflow_dir <- file.path(env$wd, "out", "deterministic")
if (!is.null(coverage_version)) {
  workflow_dir <- file.path(workflow_dir, coverage_version)
}
if (grid_version != "historical") {
  workflow_dir <- file.path(workflow_dir, grid_version)
}
calibration_time_series_root <- file.path(
  workflow_dir,
  "calibration",
  "calibration-time-series"
)

if (
  !length(active_providers) ||
    anyNA(active_providers) ||
    anyDuplicated(active_providers) ||
    !all(active_providers %in% c("P1", "P2"))
) {
  stop('Set active_providers to "P1", "P2", or c("P1", "P2").')
}
active_providers <- sort(active_providers)
provider_mode <- paste(active_providers, collapse = "+")
if (!single_provider_method %in% c("uncalibrated", "recency_weighted_cap")) {
  stop(
    'Set single_provider_method to "uncalibrated" or "recency_weighted_cap".'
  )
}
if (
  !is.numeric(single_provider_calibration_half_life_days) ||
    length(single_provider_calibration_half_life_days) != 1L ||
    !is.finite(single_provider_calibration_half_life_days) ||
    single_provider_calibration_half_life_days <= 0
) {
  stop("single_provider_calibration_half_life_days must be a positive number.")
}
if (
  !is.numeric(single_provider_calibration_factor_cap) ||
    length(single_provider_calibration_factor_cap) != 2L ||
    any(!is.finite(single_provider_calibration_factor_cap)) ||
    single_provider_calibration_factor_cap[1] <= 0 ||
    single_provider_calibration_factor_cap[1] >=
      single_provider_calibration_factor_cap[2]
) {
  stop(
    "single_provider_calibration_factor_cap must be two positive, increasing values."
  )
}
if (
  !is.numeric(single_provider_calibration_min_history_dates) ||
    length(single_provider_calibration_min_history_dates) != 1L ||
    is.na(single_provider_calibration_min_history_dates) ||
    single_provider_calibration_min_history_dates < 1L
) {
  stop("single_provider_calibration_min_history_dates must be at least one.")
}
# Reuse prepared data but keep single-provider estimates and validation separate.
estimate_dir <- workflow_dir
if (length(active_providers) == 1L) {
  estimate_dir <- file.path(
    workflow_dir,
    paste0("single-", tolower(active_providers))
  )
}
