# Shared deterministic settings. Each numbered script loads .env first.
reference_date <- "2026-10-12"
grid_version <- "exact-100m-v1" # Use "historical" to reproduce the original grid.
coverage_version <- "coastal-tents-v1" # Use NULL to disable coastal expansion.

# Keep outputs for different grids and coverage versions in separate directories.
workflow_dir <- file.path(env$wd, "out", "deterministic")
if (!is.null(coverage_version)) workflow_dir <- file.path(workflow_dir, coverage_version)
if (grid_version != "historical") workflow_dir <- file.path(workflow_dir, grid_version)
