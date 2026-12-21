# cleanup
rm(list = ls())
gc()

#---- USER OPTIONS ----#
overwrite <- TRUE
interzone_file <- NULL # Set to the interzone GeoPackage to publish this supplement.
include_agesex <- FALSE # Also requires the cleaned site masterlist from step 01.
baseline_date <- "2026-07-14" # Compare with the paired-mode July 14 baseline.
validation_file <- NULL # Set only to a validation CSV for the reference date.
#----------------------#

# load libraries
library(dplyr)
library(terra)
library(sf)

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
model_dir <- file.path(estimate_dir, "model", reference_date)
out_dir <- file.path(estimate_dir, "results", reference_date)

source(file.path(src_dir, "20_results_fun.R"))
source(here::here("src", "pipeline_logging.R"))
log_coverage <- if (is.null(coverage_version)) {
  "historical"
} else {
  coverage_version
}
log_prefix <- paste(
  "20_results",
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

# Load the total population raster for publication.
population_file <- file.path(model_dir, "population.tif")
population <- rast(population_file)

# Verify the provider mode recorded by the model and retain its linked dates.
telecom_metadata_file <- file.path(model_dir, "telecom_metadata.csv")
if (file.exists(telecom_metadata_file)) {
  telecom_metadata <- read.csv(telecom_metadata_file, colClasses = "character")
  if (
    nrow(telecom_metadata) != 1L ||
      !identical(telecom_metadata$reference_date, reference_date) ||
      !identical(telecom_metadata$provider_mode, provider_mode)
  ) {
    stop(
      "Model metadata does not match the requested reference date and provider mode."
    )
  }
  if (!"population_estimation_method" %in% names(telecom_metadata)) {
    if (length(active_providers) == 1L) {
      stop(
        "Single-provider model metadata does not identify its calibration method."
      )
    }
    telecom_metadata$population_estimation_method <- "two_provider_baseline"
  }
  expected_method <- if (length(active_providers) == 2L) {
    "two_provider_baseline"
  } else if (identical(single_provider_method, "recency_weighted_cap")) {
    "single_provider_recency_weighted_cap"
  } else {
    "single_provider_uncalibrated"
  }
  if (
    !identical(telecom_metadata$population_estimation_method, expected_method)
  ) {
    stop(
      "Model output method does not match the selected deterministic configuration."
    )
  }
  calibration_metadata_defaults <- list(
    calibration_series_id = NA_character_,
    calibration_training_dates = "0",
    calibration_latest_date = NA_character_,
    calibration_half_life_days = NA_character_,
    calibration_factor_cap_lower = NA_character_,
    calibration_factor_cap_upper = NA_character_
  )
  for (field in names(calibration_metadata_defaults)) {
    if (!field %in% names(telecom_metadata)) {
      if (length(active_providers) == 1L) {
        stop("Single-provider model metadata is missing calibration fields.")
      }
      telecom_metadata[[field]] <- calibration_metadata_defaults[[field]]
    }
  }
} else {
  if (length(active_providers) == 1L) {
    stop(
      "Missing provider metadata for this estimate. Run step 10 in the selected mode."
    )
  }
  # Archived two-provider models predate the metadata file.
  telecom_metadata <- data.frame(
    provider1_date = NA_character_,
    provider2_date = NA_character_,
    population_estimation_method = "two_provider_baseline",
    calibration_series_id = NA_character_,
    calibration_training_dates = "0",
    calibration_latest_date = NA_character_,
    calibration_half_life_days = NA_character_,
    calibration_factor_cap_lower = NA_character_,
    calibration_factor_cap_upper = NA_character_
  )
}

# Check requested supplemental inputs before writing results.
site_masterlist_file <- file.path(
  env$wd,
  "out",
  "deterministic",
  "data",
  "sites",
  "site_masterlist_clean.csv"
)
if (!is.null(interzone_file) && !file.exists(interzone_file)) {
  stop("Interzone file does not exist: ", interzone_file)
}
if (
  include_agesex &&
    (is.null(interzone_file) || !file.exists(site_masterlist_file))
) {
  stop(
    "Age-sex results require interzone_file and the cleaned site masterlist from step 01."
  )
}

if (!is.null(baseline_date)) {
  baseline_file <- file.path(
    dirname(out_dir),
    baseline_date,
    "supplementary_data",
    paste0("pop_grid_", baseline_date, ".tif")
  )
  if (!file.exists(baseline_file)) {
    stop("Baseline grid does not exist: ", baseline_file)
  }
  baseline_metadata_file <- file.path(
    dirname(baseline_file),
    paste0("grid_metadata_", baseline_date, ".csv")
  )
  baseline_mode <- "P1+P2" # Archived metadata preceded provider mode.
  baseline_method <- "two_provider_baseline"
  if (file.exists(baseline_metadata_file)) {
    baseline_metadata <- read.csv(
      baseline_metadata_file,
      colClasses = "character"
    )
    if (!is.null(baseline_metadata$provider_mode)) {
      baseline_mode <- baseline_metadata$provider_mode
    }
    if (baseline_mode != "P1+P2") {
      baseline_method <- if (
        "population_estimation_method" %in% names(baseline_metadata)
      ) {
        baseline_metadata$population_estimation_method
      } else {
        "single_provider_method_unknown"
      }
    }
  }
  if (!identical(baseline_mode, provider_mode)) {
    stop("Population change requires the same provider mode in both results.")
  }
  if (
    !identical(
      baseline_method,
      telecom_metadata$population_estimation_method
    )
  ) {
    stop(
      "Population change requires the same single-provider calibration method in both results."
    )
  }
  baseline <- rast(baseline_file)
  if (!compareGeom(population, baseline, stopOnError = FALSE)) {
    stop("Population grids differ. Use estimates on the same grid.")
  }
}
if (!is.null(validation_file) && !file.exists(validation_file)) {
  stop("Validation file does not exist: ", validation_file)
}

# Publish the original grid alongside the administrative results.
supp_dir <- file.path(out_dir, "supplementary_data")
dir.create(path = supp_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.copy(
  from = population_file,
  to = file.path(supp_dir, paste0("pop_grid_", reference_date, ".tif")),
  overwrite = overwrite
))

# Publish the unaggregated housing-unit population layer and its provenance.
housing_unit_model_dir <- file.path(model_dir, "housing_unit_population")
housing_unit_results_dir <- file.path(supp_dir, "housing_unit_population")
housing_unit_population_file <- file.path(
  housing_unit_model_dir,
  paste0("housing_unit_population_", reference_date, ".gpkg")
)
housing_unit_provenance_file <- paste0(
  tools::file_path_sans_ext(housing_unit_population_file),
  "_provenance.csv"
)
if (file.exists(housing_unit_population_file)) {
  if (!file.exists(housing_unit_provenance_file)) {
    stop(
      "Housing-unit population provenance is missing: ",
      housing_unit_provenance_file
    )
  }
  dir.create(housing_unit_results_dir, recursive = TRUE, showWarnings = FALSE)
  if (
    !file.copy(
      housing_unit_population_file,
      file.path(
        housing_unit_results_dir,
        basename(housing_unit_population_file)
      ),
      overwrite = overwrite
    ) ||
      !file.copy(
        housing_unit_provenance_file,
        file.path(
          housing_unit_results_dir,
          basename(housing_unit_provenance_file)
        ),
        overwrite = overwrite
      )
  ) {
    stop("Could not publish housing-unit population outputs.")
  }
}

# Record the grid used by these published results.
write.csv(
  x = data.frame(
    reference_date = reference_date,
    grid_version = grid_version,
    coverage_version = if (is.null(coverage_version)) {
      "historical"
    } else {
      coverage_version
    },
    provider_mode = provider_mode,
    provider1_date = telecom_metadata$provider1_date,
    provider2_date = telecom_metadata$provider2_date,
    population_estimation_method = telecom_metadata$population_estimation_method,
    calibration_series_id = telecom_metadata$calibration_series_id,
    calibration_training_dates = telecom_metadata$calibration_training_dates,
    calibration_latest_date = telecom_metadata$calibration_latest_date,
    calibration_half_life_days = telecom_metadata$calibration_half_life_days,
    calibration_factor_cap_lower = telecom_metadata$calibration_factor_cap_lower,
    calibration_factor_cap_upper = telecom_metadata$calibration_factor_cap_upper,
    epsg = st_crs(crs(population))$epsg,
    xmin = xmin(population),
    xmax = xmax(population),
    ymin = ymin(population),
    ymax = ymax(population),
    origin_x = origin(population)[1],
    origin_y = origin(population)[2],
    rows = nrow(population),
    columns = ncol(population),
    resolution_x = res(population)[1],
    resolution_y = res(population)[2]
  ),
  file = file.path(supp_dir, paste0("grid_metadata_", reference_date, ".csv")),
  row.names = FALSE
)

# Read the governorate grid and boundaries once for standard and interzone results.
gov_grid <- rast(file.path(data_dir, "gov_grid.tif"))
gov_geo <- st_read(file.path(data_dir, "gov_geo.gpkg"), quiet = TRUE)

# Summarize total population by governorate.
pop_gov <- summarise_population_by_area(
  population = population,
  boundary = gov_geo,
  zones = gov_grid,
  reference_date = reference_date,
  summarise_grid = summarise_grid_per_governorate,
  code = "ADM2_PCODE",
  output_stem = file.path(supp_dir, paste0("pop_gov_", reference_date)),
  overwrite = overwrite
)

# Summarize total population by municipality.
mun_geo <- st_read(file.path(data_dir, "mun_geo.gpkg"), quiet = TRUE)
mun_grid <- rast(file.path(data_dir, "mun_grid.tif"))
pop_mun <- summarise_population_by_area(
  population = population,
  boundary = mun_geo,
  zones = mun_grid,
  reference_date = reference_date,
  summarise_grid = summarise_grid_per_municipality,
  code = "ADM3_PCODE",
  output_stem = file.path(supp_dir, paste0("pop_mun_", reference_date)),
  overwrite = overwrite
)

# Summarize total population by neighbourhood.
nbr_geo <- st_read(file.path(data_dir, "nbr_geo.gpkg"), quiet = TRUE)
nbr_grid <- rast(file.path(data_dir, "nbr_grid.tif"))
pop_nbr <- summarise_population_by_area(
  population = population,
  boundary = nbr_geo,
  zones = nbr_grid,
  reference_date = reference_date,
  summarise_grid = summarise_grid_per_neighbourhood,
  code = "ADM4_PCODE",
  output_stem = file.path(supp_dir, paste0("pop_nbr_", reference_date)),
  overwrite = overwrite
)

# Publish modelled catchment coverage without exposing either provider's data.
coverage_file <- file.path(model_dir, "coverage_mask.tif")
if (file.exists(coverage_file)) {
  housing_coverage <- summarise_housing_coverage(
    housing_mask = rast(file.path(model_dir, "mask.tif")),
    coverage_mask = rast(coverage_file),
    neighbourhoods = nbr_geo,
    zones = nbr_grid,
    reference_date = reference_date,
    provider_mode = provider_mode,
    output_stem = file.path(
      supp_dir,
      paste0("modelled_housing_coverage_nbr_", reference_date)
    ),
    overwrite = overwrite
  )
} else {
  message(
    "Modelled housing coverage is unavailable for this model output. Run step 10 to create it."
  )
}

# Publish the interzone table before adding the optional age-sex breakdown.
if (!is.null(interzone_file)) {
  interzone_results <- summarise_interzone(
    pop_grid = population,
    pop_gov_geo = pop_gov,
    interzone_file = interzone_file,
    gov_grid = gov_grid,
    gov_geo = gov_geo,
    reference_date = reference_date,
    output_stem = file.path(
      supp_dir,
      paste0("pop_gov_orange-yellow_interzone_", reference_date)
    ),
    overwrite = overwrite
  )
}

if (include_agesex) {
  source(file.path(src_dir, "01_data_site_masterlist_fun.R"))
  gov_agesex <- summarise_site_agesex(
    input_file = site_masterlist_file,
    output_file = file.path(supp_dir, "site_masterlist_gov_agesex.csv")
  )
  agesex_results <- add_agesex_results(
    pop_gov_geo = interzone_results,
    gov_agesex = gov_agesex,
    output_stem = file.path(
      supp_dir,
      paste0("pop_gov_orange-yellow_interzone_agesex_", reference_date)
    ),
    overwrite = overwrite
  )
}

# Compare to a baseline and publish change at each administrative level.
if (!is.null(baseline_date)) {
  change_dir <- file.path(
    supp_dir,
    paste0("pop_change_", gsub("-", "", baseline_date))
  )
  dir.create(path = change_dir, recursive = TRUE, showWarnings = FALSE)
  change <- calculate_population_change(
    current = population,
    baseline = baseline,
    output_file = file.path(
      change_dir,
      paste0("pop_grid_change_", reference_date, ".tif")
    ),
    overwrite = overwrite
  )
  writeLines(
    c(
      "Estimates of population change were calculated for the reference date relative to the baseline date defined below.",
      "",
      paste("Reference date:", reference_date),
      paste("Baseline date:", baseline_date)
    ),
    file.path(change_dir, "README.txt")
  )
  change_gov <- summarise_population_change(
    change = change,
    boundary = gov_geo,
    zones = gov_grid,
    reference_date = reference_date,
    summarise_grid = summarise_grid_per_governorate,
    output_stem = file.path(
      change_dir,
      paste0("pop_change_gov_", reference_date)
    ),
    overwrite = overwrite
  )
  change_mun <- summarise_population_change(
    change = change,
    boundary = mun_geo,
    zones = mun_grid,
    reference_date = reference_date,
    summarise_grid = summarise_grid_per_municipality,
    output_stem = file.path(
      change_dir,
      paste0("pop_change_mun_", reference_date)
    ),
    overwrite = overwrite
  )
  change_nbr <- summarise_population_change(
    change = change,
    boundary = nbr_geo,
    zones = nbr_grid,
    reference_date = reference_date,
    summarise_grid = summarise_grid_per_neighbourhood,
    output_stem = file.path(
      change_dir,
      paste0("pop_change_nbr_", reference_date)
    ),
    overwrite = overwrite
  )
}

# Compare the current neighbourhood results with matching validation data.
if (!is.null(validation_file)) {
  qc_dir <- file.path(out_dir, "quality_control")
  dir.create(path = qc_dir, recursive = TRUE, showWarnings = FALSE)
  quality_control <- compare_neighbourhood_validation(
    neighbourhoods = pop_nbr,
    validation_file = validation_file,
    output_file = file.path(
      qc_dir,
      paste0("pop_val_nbr_", reference_date, ".gpkg")
    ),
    overwrite = overwrite
  )
}

finish_pipeline_log(run_log)
