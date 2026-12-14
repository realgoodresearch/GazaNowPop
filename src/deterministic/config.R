# Shared deterministic settings. Each numbered script loads .env first.

#---- USER OPTIONS (edit these settings) ----#
reference_date <- "2026-10-12"
active_providers <- c("P1", "P2") # Set to "P1" or "P2" for single-provider mode.
grid_version <- "exact-100m-v1" # Use "historical" to reproduce the original grid.
coverage_version <- "coastal-tents-v1" # Use NULL to disable coastal expansion.

#---- DERIVED SETTINGS (computed from the options above) ----#
# Keep outputs for different grids and coverage versions in separate directories.
workflow_dir <- file.path(env$wd, "out", "deterministic")
if (!is.null(coverage_version)) workflow_dir <- file.path(workflow_dir, coverage_version)
if (grid_version != "historical") workflow_dir <- file.path(workflow_dir, grid_version)

if (!length(active_providers) || anyNA(active_providers) ||
    anyDuplicated(active_providers) || !all(active_providers %in% c("P1", "P2"))) {
  stop('Set active_providers to "P1", "P2", or c("P1", "P2").')
}
active_providers <- sort(active_providers)
provider_mode <- paste(active_providers, collapse = "+")
# Reuse prepared data but keep single-provider estimates and validation separate.
estimate_dir <- workflow_dir
if (length(active_providers) == 1L) {
  estimate_dir <- file.path(workflow_dir, paste0("single-", tolower(active_providers)))
}
