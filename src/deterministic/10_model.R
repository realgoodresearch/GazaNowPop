# cleanup
rm(list = ls())
gc()

#---- USER OPTIONS ----#
reference_date <- as.Date("2026-10-12")
max_tower_radius <- 2 # max tower radius (km)
plot_diagnostics <- TRUE
overwrite <- TRUE
coverage_version <- NULL # Use "coastal-tents-v1" for the coastal candidate.
grid_version <- "historical" # Use "exact-100m-v1" for the square-grid candidate.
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

# directories
dir.create(env$wd, showWarnings = F, recursive = T)
setwd(env$wd)

workflow_dir <- file.path(env$wd, "out", "deterministic")
if (!is.null(coverage_version)) workflow_dir <- file.path(workflow_dir, coverage_version)
if (grid_version != "historical") workflow_dir <- file.path(workflow_dir, grid_version)
data_dir <- file.path(workflow_dir, "data")
src_dir <- file.path(here::here(), "src", "deterministic")
out_dir <- file.path(workflow_dir, "model", reference_date)

# load functions
source(here::here("src", "date_utils.R"))
source(file.path(src_dir, "10_model_fun.R"))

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
  mutate(across(c(date, provider1, provider2), parse_input_date))
telco1 <- read.csv(file.path(data_dir, "telco1.csv")) |>
  mutate(date = parse_input_date(date))
telco2 <- read.csv(file.path(data_dir, "telco2.csv")) |>
  mutate(date = parse_input_date(date))
# Reject prepared inputs on a different grid before fitting the model.
if (!compareGeom(mastergrid, housing, tents, bldg_destroyed, housing_prop, evac_grid,
                 stopOnError = FALSE)) {
  stop("Prepared inputs do not share the master grid. Re-run step 00 for this grid version.")
}
dir.create(path = out_dir, recursive = TRUE, showWarnings = FALSE)

# Select and validate the telecoms observations linked to the reference date.
telecom <- select_telecom_records(
  reference_date = reference_date,
  date_link = date_link,
  telco1 = telco1,
  telco2 = telco2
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
  ref_date = reference_date,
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
provider1 <- build_tower_catchments(
  records = telecom$telco1,
  study_boundary = study_boundary,
  max_tower_radius = max_tower_radius,
  mask = mask,
  output_stem = file.path(out_dir, "towers1"),
  overwrite = overwrite
)
provider2 <- build_tower_catchments(
  records = telecom$telco2,
  study_boundary = study_boundary,
  max_tower_radius = max_tower_radius,
  mask = mask,
  output_stem = file.path(out_dir, "towers2"),
  overwrite = overwrite
)

# Allocate each provider's subscribers across available housing in its zones.
distribution1 <- distribute_subscribers(
  catchments = provider1$catchments,
  mastergrid = mastergrid,
  mask = mask,
  output_file = file.path(out_dir, "subscribers1.tif"),
  overwrite = overwrite
)
distribution2 <- distribute_subscribers(
  catchments = provider2$catchments,
  mastergrid = mastergrid,
  mask = mask,
  output_file = file.path(out_dir, "subscribers2.tif"),
  overwrite = overwrite
)
coverage_mask <- (!is.na(distribution1$zones) | !is.na(distribution2$zones)) + 0

# Estimate gridded population, then split it between buildings and tents.
population <- estimate_population(
  subscribers1 = distribution1$subscribers,
  subscribers2 = distribution2$subscribers,
  coverage_mask = coverage_mask,
  mask = mask,
  mastergrid = mastergrid,
  output_file = file.path(out_dir, "population.tif"),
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
writeRaster(x = housing, filename = file.path(out_dir, "housing_units.tif"), overwrite = overwrite)
writeRaster(x = tents, filename = file.path(out_dir, "tents.tif"), overwrite = overwrite)

# Review model layers when diagnostics are requested.
if (plot_diagnostics) {
  plot(housing)
  plot(housing_units)
  plot(mask)
  for (provider in list(provider1, provider2)) {
    plot(select(provider$buffer, tower_id))
    plot(select(provider$voronoi, tower_id))
    plot(select(provider$buffered_voronoi, tower_id))
  }
  plot(distribution1$weights)
  plot(distribution2$weights)
  plot(distribution1$subscribers)
  plot(distribution2$subscribers)
  plot(population)
}
