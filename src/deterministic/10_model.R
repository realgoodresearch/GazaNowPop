# cleanup
rm(list = ls())
gc()

#---- USER OPTIONS ----#
max_tower_radius <- 2 # max tower radius (km)
plot_diagnostics <- TRUE
overwrite <- TRUE
#----------------------#

# load libraries
library(dplyr)
library(terra)
library(sf)
library(purrr)

# encoding for Arabic
set_utf8_locale <- function() {
  for (locale in c("en_US.UTF-8", "C.UTF-8", "UTF-8")) {
    result <- suppressWarnings(Sys.setlocale("LC_CTYPE", locale))
    if (!is.na(result) && result != "") {
      return(invisible(result))
    }
  }
  warning("Could not set a UTF-8 locale; Arabic text may not render correctly.")
  invisible(NULL)
}

set_utf8_locale()

# load environment
env <- new.env()
source(here::here(".env"), local = env)
source(here::here("src", "deterministic", "config.R"))

# directories
dir.create(env$wd, showWarnings = F, recursive = T)
setwd(env$wd)

data_dir <- file.path(workflow_dir, "data")
src_dir <- file.path(here::here(), "src", "deterministic")
out_dir <- file.path(estimate_dir, "model", reference_date)
use_calibration <- length(active_providers) == 1L &&
  identical(single_provider_method, "recency_weighted_cap")

source(here::here("src", "pipeline_logging.R"))
log_coverage <- if (is.null(coverage_version)) {
  "historical"
} else {
  coverage_version
}
log_prefix <- paste(
  "10_model",
  provider_mode,
  reference_date,
  log_coverage,
  grid_version,
  sep = "_"
)
log_prefix <- gsub("[^A-Za-z0-9_-]", "-", log_prefix)
run_log <- start_pipeline_log(
  log_dir = file.path(workflow_dir, "logs"),
  prefix = log_prefix
)

# load functions
source(here::here("src", "date_utils.R"))
source(file.path(src_dir, "00_data_fun.R"))
source(file.path(src_dir, "10_model_fun.R"))
if (use_calibration) {
  source(file.path(src_dir, "10_calibration_fun.R"))
}

# Load the products from 00_data.R that are needed for this estimate.
mastergrid <- rast(file.path(data_dir, "mastergrid.tif"))
gov_geo <- st_read(file.path(data_dir, "gov_geo.gpkg"), quiet = TRUE)
housing <- rast(file.path(data_dir, "housing.tif"))
tents <- rast(file.path(data_dir, "tent_count.tif"))
bldg_destroyed <- rast(file.path(data_dir, "bldg_destroyed.tif"))
housing_prop <- rast(file.path(data_dir, "housing_proportion_undamaged.tif"))
evac_grid <- rast(file.path(data_dir, "evac_grid.tif"))
evac <- read.csv(file.path(data_dir, "evacuation_orders.csv"))
evac_buffers <- read_evacuation_buffers(
  manifest_file = file.path(data_dir, "evacuation_buffers", "manifest.csv"),
  mastergrid = mastergrid
)

# The linked provider observation dates may differ from the estimate date.
date_link <- read.csv(file.path(data_dir, "telecoms_date_link.csv")) |>
  mutate(
    date = parse_input_date(date),
    across(
      c(provider1, provider2),
      ~ parse_input_date(.x, allow_missing = TRUE)
    )
  )
input_vintages <- read.csv(
  file.path(data_dir, "input_vintages.csv"),
  colClasses = "character"
)
if (nrow(input_vintages) != 1L) {
  stop("Expected one input-vintage record from Step 00.")
}
need_calibration_inputs <- use_calibration
if (use_calibration) {
  required_calibration_vintages <- c(
    "telecom_file",
    "tent_date",
    "tent_file",
    "grid_version",
    "coverage_version"
  )
  if (!all(required_calibration_vintages %in% names(input_vintages))) {
    stop("Re-run Step 00 to record the input vintages needed for calibration.")
  }
  expected_coverage <- if (is.null(coverage_version)) {
    "historical"
  } else {
    coverage_version
  }
  if (
    input_vintages$grid_version != grid_version ||
      input_vintages$coverage_version != expected_coverage
  ) {
    stop(
      "Prepared Step 00 inputs do not match the selected grid and coverage versions."
    )
  }
}
calibration_baseline_dates <- if (
  "telecom_baseline_dates" %in% names(input_vintages)
) {
  as.integer(input_vintages$telecom_baseline_dates)
} else {
  3L
}
calibration_drop_threshold <- if (
  "telecom_drop_threshold" %in% names(input_vintages)
) {
  as.numeric(input_vintages$telecom_drop_threshold)
} else {
  0.20
}
if (
  !is.finite(calibration_baseline_dates) ||
    calibration_baseline_dates < 1L ||
    !is.finite(calibration_drop_threshold) ||
    calibration_drop_threshold <= 0 ||
    calibration_drop_threshold >= 1
) {
  stop("Prepared telecom quality settings are invalid for calibration history.")
}
telco1 <- if ("P1" %in% active_providers || need_calibration_inputs) {
  read.csv(file.path(data_dir, "telco1.csv")) |>
    mutate(date = parse_input_date(date))
} else {
  NULL
}
telco2 <- if ("P2" %in% active_providers || need_calibration_inputs) {
  read.csv(file.path(data_dir, "telco2.csv")) |>
    mutate(date = parse_input_date(date))
} else {
  NULL
}

# Reject prepared inputs on a different grid before fitting the model.
if (
  !compareGeom(
    mastergrid,
    housing,
    tents,
    bldg_destroyed,
    housing_prop,
    evac_grid,
    stopOnError = FALSE
  )
) {
  stop(
    "Prepared inputs do not share the master grid. Re-run step 00 for this grid version."
  )
}
dir.create(path = out_dir, recursive = TRUE, showWarnings = FALSE)

# Select and validate the telecoms observations linked to the reference date.
telecom <- select_telecom_records(
  reference_date = reference_date,
  date_link = date_link,
  telco1 = telco1,
  telco2 = telco2,
  active_providers = active_providers
)

# Count missing buildings and tents as zero inside the study area.
housing <- ifel(mastergrid == 1 & is.na(housing), 0, housing)
tents <- ifel(mastergrid == 1 & is.na(tents), 0, tents)

# Adjust building housing for damage, then apply the dated evacuation mask.
housing <- adjust_building_housing(
  housing = housing,
  tents = tents,
  bldg_destroyed = bldg_destroyed,
  housing_prop = housing_prop,
  mastergrid = mastergrid
)
housing_units <- housing + tents
mask <- build_mask(
  ref_date = as.Date(reference_date),
  evac = evac,
  evac_buffers = evac_buffers,
  evac_grid = evac_grid,
  housing_units = housing_units,
  mastergrid = mastergrid,
  output_file = file.path(out_dir, "mask.tif"),
  overwrite = overwrite
)

# Build each provider's tower catchments within the same study boundary.
study_boundary <- st_union(gov_geo) |>
  st_make_valid() |>
  st_transform(crs = "EPSG: 32636")
# Build catchments and distribute the subscribers of each selected provider.
provider1 <- provider2 <- distribution1 <- distribution2 <- NULL
if ("P1" %in% active_providers) {
  provider1 <- build_tower_catchments(
    records = telecom$telco1,
    study_boundary = study_boundary,
    max_tower_radius = max_tower_radius,
    mask = mask,
    output_stem = file.path(out_dir, "towers1"),
    overwrite = overwrite
  )
  distribution1 <- distribute_subscribers(
    catchments = provider1$catchments,
    mastergrid = mastergrid,
    mask = mask,
    output_file = file.path(out_dir, "subscribers1.tif"),
    overwrite = overwrite
  )
}
if ("P2" %in% active_providers) {
  provider2 <- build_tower_catchments(
    records = telecom$telco2,
    study_boundary = study_boundary,
    max_tower_radius = max_tower_radius,
    mask = mask,
    output_stem = file.path(out_dir, "towers2"),
    overwrite = overwrite
  )
  distribution2 <- distribute_subscribers(
    catchments = provider2$catchments,
    mastergrid = mastergrid,
    mask = mask,
    output_file = file.path(out_dir, "subscribers2.tif"),
    overwrite = overwrite
  )
}

# Use only the selected network's zones when running a single provider.
coverage_mask <- if (is.null(distribution1)) {
  (!is.na(distribution2$zones)) + 0
} else if (is.null(distribution2)) {
  (!is.na(distribution1$zones)) + 0
} else {
  (!is.na(distribution1$zones) | !is.na(distribution2$zones)) + 0
}
writeRaster(
  x = coverage_mask,
  filename = file.path(out_dir, "coverage_mask.tif"),
  overwrite = overwrite
)

# Estimate gridded population, then split it between buildings and tents.
population <- estimate_population(
  subscribers1 = distribution1$subscribers,
  subscribers2 = distribution2$subscribers,
  coverage_mask = coverage_mask,
  mask = mask,
  mastergrid = mastergrid
)

calibration_series_id <- NA_character_
calibration_training_dates <- 0L
calibration_latest_date <- NA_character_
calibration_coefficients <- NULL
population_estimation_method <- if (length(active_providers) == 2L) {
  "two_provider_baseline"
} else if (use_calibration) {
  "single_provider_recency_weighted_cap"
} else {
  "single_provider_uncalibrated"
}

if (use_calibration) {
  raw_telecom_file <- file.path(
    env$in_dir,
    "telecoms",
    input_vintages$telecom_file
  )
  tent_input_file <- file.path(env$in_dir, "tents", input_vintages$tent_file)
  required_calibration_inputs <- c(
    raw_telecom_file,
    tent_input_file,
    file.path(data_dir, "nbr_grid.tif"),
    file.path(data_dir, "input_vintages.csv")
  )
  if (any(!file.exists(required_calibration_inputs))) {
    stop("A required input for the calibration-only history is missing.")
  }
  neighborhood_grid <- rast(file.path(data_dir, "nbr_grid.tif"))
  if (
    !compareGeom(
      population,
      coverage_mask,
      neighborhood_grid,
      mask,
      stopOnError = FALSE
    )
  ) {
    stop("Population, coverage, mask, and neighborhood grids do not align.")
  }
  calibration_signature <- calibration_series_signature(
    raw_telecom_file = raw_telecom_file,
    date_link_file = file.path(data_dir, "telecoms_date_link.csv"),
    tent_file = tent_input_file,
    tent_date = input_vintages$tent_date,
    reference_date = reference_date,
    grid_version = grid_version,
    coverage_version = coverage_version,
    telecom_baseline_dates = calibration_baseline_dates,
    telecom_drop_threshold = calibration_drop_threshold,
    max_tower_radius = max_tower_radius
  )
  calibration_series <- build_calibration_series(
    series_root = calibration_time_series_root,
    signature = calibration_signature,
    raw_telecom_file = raw_telecom_file,
    date_link_file = file.path(data_dir, "telecoms_date_link.csv"),
    governorate_file = file.path(data_dir, "gov_geo.gpkg"),
    telecom_baseline_dates = calibration_baseline_dates,
    telecom_drop_threshold = calibration_drop_threshold,
    reference_date = reference_date,
    tent_date = input_vintages$tent_date,
    grid_version = grid_version,
    coverage_version = coverage_version,
    mastergrid = mastergrid,
    neighborhood_grid = neighborhood_grid,
    housing_units = housing_units,
    evac_grid = evac_grid,
    evac = evac,
    evac_buffers = evac_buffers,
    telco1 = telco1,
    telco2 = telco2,
    study_boundary = study_boundary,
    max_tower_radius = max_tower_radius,
    minimum_history_dates = single_provider_calibration_min_history_dates
  )
  calibrated <- apply_recency_weighted_calibration(
    population = population,
    coverage_mask = coverage_mask,
    neighborhood_grid = neighborhood_grid,
    factors = calibration_series$factors,
    provider = active_providers[1],
    reference_date = reference_date,
    half_life_days = single_provider_calibration_half_life_days,
    factor_cap = single_provider_calibration_factor_cap,
    minimum_history_dates = single_provider_calibration_min_history_dates
  )
  population <- calibrated$population
  calibration_series_id <- calibration_series$series_id
  calibration_training_dates <- length(calibrated$training_dates)
  calibration_latest_date <- as.character(max(calibrated$training_dates))
  calibration_coefficients <- calibrated$coefficient_table
  coefficient_file <- file.path(out_dir, "calibration_coefficients.csv")
  write.csv(calibration_coefficients, coefficient_file, row.names = FALSE)
  Sys.chmod(coefficient_file, mode = "0600")
}

writeRaster(
  x = population,
  filename = file.path(out_dir, "population.tif"),
  overwrite = overwrite
)
housing_population <- derive_housing_population(
  population = population,
  building_housing = housing,
  tents = tents,
  household_size_file = file.path(out_dir, "hhsize.tif"),
  building_population_file = file.path(out_dir, "pop_bldgs.tif"),
  tent_population_file = file.path(out_dir, "pop_tents.tif"),
  overwrite = overwrite
)

# Save the housing layers used by the supplemental housing-unit analysis.
writeRaster(
  x = housing,
  filename = file.path(out_dir, "housing_units.tif"),
  overwrite = overwrite
)
writeRaster(
  x = tents,
  filename = file.path(out_dir, "tents.tif"),
  overwrite = overwrite
)

# Record the actual provider observations used by this estimate.
write.csv(
  x = data.frame(
    reference_date = reference_date,
    provider_mode = provider_mode,
    provider1_date = telecom$provider_dates$provider1,
    provider2_date = telecom$provider_dates$provider2,
    population_estimation_method = population_estimation_method,
    calibration_series_id = calibration_series_id,
    calibration_training_dates = calibration_training_dates,
    calibration_latest_date = calibration_latest_date,
    calibration_half_life_days = if (use_calibration) {
      single_provider_calibration_half_life_days
    } else {
      NA_real_
    },
    calibration_factor_cap_lower = if (use_calibration) {
      single_provider_calibration_factor_cap[1]
    } else {
      NA_real_
    },
    calibration_factor_cap_upper = if (use_calibration) {
      single_provider_calibration_factor_cap[2]
    } else {
      NA_real_
    }
  ),
  file = file.path(out_dir, "telecom_metadata.csv"),
  row.names = FALSE
)

# Review model layers when diagnostics are requested.
if (plot_diagnostics) {
  plot(housing)
  plot(housing_units)
  plot(mask)
  for (provider in Filter(Negate(is.null), list(provider1, provider2))) {
    plot(select(provider$buffer, tower_id))
    plot(select(provider$voronoi, tower_id))
    plot(select(provider$buffered_voronoi, tower_id))
  }
  for (distribution in Filter(
    Negate(is.null),
    list(distribution1, distribution2)
  )) {
    plot(distribution$weights)
    plot(distribution$subscribers)
  }
  plot(population)
}

finish_pipeline_log(run_log)
