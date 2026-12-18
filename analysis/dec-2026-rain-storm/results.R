# Publish three-day mean population estimates and before/after changes.

rm(list = ls())
gc()

set_utf8_locale <- function() {
  for (locale in c("en_US.UTF-8", "C.UTF-8", "UTF-8")) {
    result <- suppressWarnings(Sys.setlocale("LC_CTYPE", locale))
    if (!is.na(result) && result != "") return(invisible(result))
  }
  warning("Could not set a UTF-8 locale; Arabic text may not render correctly.")
  invisible(NULL)
}

set_utf8_locale()
library(dplyr)
library(sf)
library(terra)

env <- new.env()
source(here::here(".env"), local = env)
source(here::here("src", "deterministic", "config.R"))
source(here::here("src", "deterministic", "20_results_fun.R"))

before_dates <- c("2026-11-22", "2026-11-23", "2026-11-24")
after_dates <- c("2026-12-06", "2026-12-07", "2026-12-08")
all_dates <- c(before_dates, after_dates)

if (provider_mode != "P2") {
  stop("This storm release is defined for the single-P2 workflow.")
}

results_root <- file.path(estimate_dir, "results")
model_root <- file.path(estimate_dir, "model")
data_dir <- file.path(workflow_dir, "data")
release_dir <- file.path(env$wd, "out", "analysis", "dec-2026-rain-storm", "results")
if (dir.exists(release_dir)) {
  stop("Release output directory already exists; refusing to overwrite: ", release_dir)
}

supplementary_file <- function(date, filename) {
  file.path(results_root, date, "supplementary_data", filename)
}

read_metadata <- function(date) {
  path <- supplementary_file(date, paste0("grid_metadata_", date, ".csv"))
  if (!file.exists(path)) stop("Missing Step 20 grid metadata: ", path)
  metadata <- read.csv(path, colClasses = "character")
  expected_method <- if (identical(single_provider_method, "recency_weighted_cap")) {
    "single_provider_recency_weighted_cap"
  } else {
    "single_provider_uncalibrated"
  }
  if (nrow(metadata) != 1L ||
      !identical(metadata$reference_date, date) ||
      !identical(metadata$provider_mode, provider_mode) ||
      !identical(metadata$grid_version, grid_version) ||
      !identical(metadata$coverage_version, coverage_version) ||
      !identical(metadata$population_estimation_method, expected_method)) {
    stop("Step 20 grid metadata does not match the selected workflow for ", date, ".")
  }
  metadata
}

read_daily <- function(date) {
  total_file <- supplementary_file(date, paste0("pop_grid_", date, ".tif"))
  model_dir <- file.path(model_root, date)
  building_file <- file.path(model_dir, "pop_bldgs.tif")
  tent_file <- file.path(model_dir, "pop_tents.tif")
  required <- c(total_file, building_file, tent_file)
  if (any(!file.exists(required))) {
    stop("Missing population rasters for ", date, ": ",
         paste(required[!file.exists(required)], collapse = ", "))
  }
  rasters <- list(
    total = rast(total_file),
    buildings = rast(building_file),
    tents = rast(tent_file)
  )
  if (any(vapply(rasters, nlyr, numeric(1)) != 1) ||
      !all(vapply(
        rasters[-1],
        function(x) compareGeom(rasters$total, x, stopOnError = FALSE),
        logical(1)
      ))) {
    stop("Total, building, and tent rasters do not align for ", date, ".")
  }
  component_error <- global(
    abs(rasters$total - rasters$buildings - rasters$tents),
    "max",
    na.rm = TRUE
  )[1, 1]
  if (!is.finite(component_error) || component_error > 0.001) {
    stop("Building and tent components do not reproduce total population for ", date, ".")
  }
  rasters$metadata <- read_metadata(date)
  rasters
}

daily <- setNames(lapply(all_dates, read_daily), all_dates)
metadata_fields <- c(
  "provider_mode",
  "grid_version",
  "coverage_version",
  "population_estimation_method",
  "calibration_half_life_days",
  "calibration_factor_cap_lower",
  "calibration_factor_cap_upper",
  "epsg",
  "rows",
  "columns",
  "resolution_x",
  "resolution_y"
)
metadata_values <- lapply(daily, function(x) x$metadata[1, metadata_fields])
for (field in metadata_fields) {
  values <- vapply(metadata_values, function(x) x[[field]], character(1))
  if (length(unique(values)) != 1L) {
    stop("Workflow metadata differs across dates for field ", field, ".")
  }
}
for (date in all_dates[-1]) {
  if (!compareGeom(daily[[all_dates[[1]]]]$total, daily[[date]]$total,
                   stopOnError = FALSE)) {
    stop("Population grids differ across dates; cannot calculate period means.")
  }
}

check_same_missing_cells <- function(rasters, label) {
  reference <- rasters[[1]]
  for (i in seq_along(rasters)[-1]) {
    mismatch <- ifel(is.na(reference) == is.na(rasters[[i]]), 0, 1)
    mismatch_count <- global(mismatch, "sum", na.rm = TRUE)[1, 1]
    if (!is.finite(mismatch_count) || mismatch_count != 0) {
      stop("Missing-cell masks differ across dates for ", label, ".")
    }
  }
}

mean_raster <- function(dates, component, output_file) {
  rasters <- lapply(dates, function(date) daily[[date]][[component]])
  check_same_missing_cells(rasters, component)
  stacked <- rast(rasters)
  names(stacked) <- dates
  intermediate_file <- tempfile("storm_period_mean_", fileext = ".tif")
  result <- app(
    stacked,
    fun = mean,
    na.rm = FALSE,
    filename = intermediate_file,
    overwrite = FALSE,
    wopt = list(gdal = c("COMPRESS=LZW", "TILED=YES"))
  )
  names(result) <- if (identical(component, "total")) {
    "mastergrid"
  } else {
    paste0("pop_", component)
  }
  writeRaster(
    result,
    output_file,
    overwrite = FALSE,
    wopt = list(gdal = c("COMPRESS=LZW", "TILED=YES"))
  )
  rm(result)
  unlink(intermediate_file)
  rast(output_file)
}

before_start <- before_dates[[1]]
before_end <- before_dates[[length(before_dates)]]
before_reference <- before_dates[[2]]
after_start <- after_dates[[1]]
after_end <- after_dates[[length(after_dates)]]
after_reference <- after_dates[[2]]
before_label <- paste0("before_", before_start, "_to_", before_end, "_mean")
after_label <- paste0("after_", after_start, "_to_", after_end, "_mean")
before_dir <- file.path(release_dir, "before_mean", "supplementary_data")
after_dir <- file.path(release_dir, "after_mean", "supplementary_data")
change_dir <- file.path(release_dir, "pop_change_before_period", "supplementary_data")
dir.create(before_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(after_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(change_dir, recursive = TRUE, showWarnings = FALSE)

before_total <- mean_raster(before_dates, "total", file.path(before_dir, paste0("pop_grid_", before_reference, ".tif")))
after_total <- mean_raster(after_dates, "total", file.path(after_dir, paste0("pop_grid_", after_reference, ".tif")))
before_buildings <- mean_raster(before_dates, "buildings", tempfile("before_buildings_", fileext = ".tif"))
after_buildings <- mean_raster(after_dates, "buildings", tempfile("after_buildings_", fileext = ".tif"))
before_tents <- mean_raster(before_dates, "tents", tempfile("before_tents_", fileext = ".tif"))
after_tents <- mean_raster(after_dates, "tents", tempfile("after_tents_", fileext = ".tif"))

change_file <- file.path(change_dir, paste0("pop_grid_change_", after_reference, ".tif"))
population_change <- calculate_population_change(
  current = after_total,
  baseline = before_total
)
names(population_change) <- "mastergrid"
writeRaster(
  population_change,
  change_file,
  overwrite = FALSE,
  wopt = list(gdal = c("COMPRESS=LZW", "TILED=YES"))
)
percent_change <- ifel(before_total > 0, 100 * population_change / before_total, NA)
names(percent_change) <- "percent_change"
writeRaster(
  percent_change,
  file.path(change_dir, paste0("pop_grid_percent_change_", after_reference, ".tif")),
  overwrite = FALSE,
  wopt = list(gdal = c("COMPRESS=LZW", "TILED=YES"))
)

admin_levels <- list(
  governorate = list(file_prefix = "gov", code = "ADM2_PCODE", boundary = "gov_geo.gpkg", zones = "gov_grid.tif",
                     summarise = summarise_grid_per_governorate),
  municipality = list(file_prefix = "mun", code = "ADM3_PCODE", boundary = "mun_geo.gpkg", zones = "mun_grid.tif",
                      summarise = summarise_grid_per_municipality),
  neighbourhood = list(file_prefix = "nbr", code = "ADM4_PCODE", boundary = "nbr_geo.gpkg", zones = "nbr_grid.tif",
                       summarise = summarise_grid_per_neighbourhood)
)

period_admin <- list(before = list(), after = list())
make_period_admin <- function(level, spec, dates, period, total, buildings, tents, out_dir) {
  reference_date <- if (identical(period, before_label)) before_reference else after_reference
  boundary <- st_read(file.path(data_dir, spec$boundary), quiet = TRUE)
  zones <- rast(file.path(data_dir, spec$zones))
  if (!compareGeom(total, zones, stopOnError = FALSE)) {
    stop("Invalid boundary or zone grid for ", level, ".")
  }
  result <- summarise_population_by_area(
    population = total,
    pop_bldgs = buildings,
    pop_tents = tents,
    boundary = boundary,
    zones = zones,
    reference_date = reference_date,
    summarise_grid = spec$summarise,
    code = spec$code
  ) |>
    mutate(
      period = period,
      period_start = dates[[1]],
      period_end = dates[[length(dates)]],
      period_dates = paste(dates, collapse = ";"),
      period_days = length(dates),
      period_statistic = "arithmetic_mean"
    )
  if (!spec$code %in% names(result) || anyDuplicated(result[[spec$code]])) {
    stop("Invalid administrative identifiers in the ", level, " summary.")
  }

  daily_tables <- lapply(dates, function(date) {
    path <- supplementary_file(date, paste0("pop_", spec$file_prefix, "_", date, ".csv"))
    if (!file.exists(path)) stop("Missing Step 20 administrative output: ", path)
    table <- read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    if (!all(c(spec$code, "pop_raw") %in% names(table)) ||
        anyDuplicated(table[[spec$code]]) || anyNA(table$pop_raw)) {
      stop("Invalid Step 20 administrative output for ", level, " on ", date, ".")
    }
    table[c(spec$code, "pop_raw")]
  })
  codes <- daily_tables[[1]][[spec$code]]
  if (any(vapply(daily_tables[-1], function(x) !setequal(codes, x[[spec$code]]), logical(1)))) {
    stop("Administrative codes differ across dates for ", level, ".")
  }
  expected <- rowMeans(do.call(cbind, lapply(daily_tables, function(x) {
    x$pop_raw[match(codes, x[[spec$code]])]
  })))
  observed <- result$pop_raw[match(codes, result[[spec$code]])]
  if (anyNA(observed) || max(abs(expected - observed)) > 0.01) {
    stop("Period mean does not match the mean of Step 20 outputs for ", level, ".")
  }
  output_stem <- file.path(out_dir, paste0("pop_", spec$file_prefix, "_", reference_date))
  write_result_table(result, output_stem, overwrite = FALSE)
  result
}

for (level in names(admin_levels)) {
  spec <- admin_levels[[level]]
  period_admin$before[[level]] <- make_period_admin(
    level, spec, before_dates, before_label, before_total,
    before_buildings, before_tents, before_dir
  )
  period_admin$after[[level]] <- make_period_admin(
    level, spec, after_dates, after_label, after_total,
    after_buildings, after_tents, after_dir
  )
}

for (level in names(admin_levels)) {
  spec <- admin_levels[[level]]
  result <- summarise_population_change(
    change = population_change,
    boundary = st_read(file.path(data_dir, spec$boundary), quiet = TRUE),
    zones = rast(file.path(data_dir, spec$zones)),
    reference_date = after_reference,
    summarise_grid = spec$summarise
  )
  before_values <- period_admin$before[[level]] |>
    st_drop_geometry() |>
    select(all_of(spec$code), pop_raw) |>
    rename(pop_before_raw = pop_raw)
  after_values <- period_admin$after[[level]] |>
    st_drop_geometry() |>
    select(all_of(spec$code), pop_raw) |>
    rename(pop_after_raw = pop_raw)
  result <- result |>
    left_join(before_values, by = spec$code) |>
    left_join(after_values, by = spec$code) |>
    mutate(
      percent_change = if_else(pop_before_raw > 0,
                               100 * pop_change_raw / pop_before_raw,
                               NA_real_),
      period = "after_minus_before",
      before_period_start = before_start,
      before_period_end = before_end,
      after_period_start = after_start,
      after_period_end = after_end,
      before_period_days = length(before_dates),
      after_period_days = length(after_dates),
      before_period_statistic = "arithmetic_mean",
      after_period_statistic = "arithmetic_mean"
    )
  output_stem <- file.path(change_dir, paste0("pop_change_", spec$file_prefix, "_", after_reference))
  write_result_table(result, output_stem, overwrite = FALSE)
}

write_grid_metadata <- function(date, period, start, end, dates, path) {
  metadata <- daily[[date]]$metadata
  metadata$period <- period
  metadata$period_start <- start
  metadata$period_end <- end
  metadata$period_dates <- paste(dates, collapse = ";")
  metadata$period_days <- length(dates)
  metadata$period_statistic <- "arithmetic_mean"
  write.csv(metadata, path, row.names = FALSE)
}

write_grid_metadata(
  before_reference, before_label, before_start, before_end, before_dates,
  file.path(before_dir, paste0("grid_metadata_", before_reference, ".csv"))
)
write_grid_metadata(
  after_reference, after_label, after_start, after_end, after_dates,
  file.path(after_dir, paste0("grid_metadata_", after_reference, ".csv"))
)
change_metadata <- daily[[after_reference]]$metadata
change_metadata$period <- "after_minus_before"
change_metadata$before_period_start <- before_start
change_metadata$before_period_end <- before_end
change_metadata$after_period_start <- after_start
change_metadata$after_period_end <- after_end
change_metadata$change_definition <- "after_mean - before_mean"
change_metadata$percent_change_definition <-
  "100 * change / before_mean; NA where before_mean is zero"
write.csv(change_metadata, file.path(change_dir, paste0("grid_metadata_", after_reference, ".csv")), row.names = FALSE)

daily_totals <- vapply(all_dates, function(date) {
  global(daily[[date]]$total, "sum", na.rm = TRUE)[1, 1]
}, numeric(1))
period_totals <- data.frame(
  period = c(before_label, after_label),
  period_mean_total = c(
    global(before_total, "sum", na.rm = TRUE)[1, 1],
    global(after_total, "sum", na.rm = TRUE)[1, 1]
  ),
  daily_total_min = c(min(daily_totals[before_dates]), min(daily_totals[after_dates])),
  daily_total_max = c(max(daily_totals[before_dates]), max(daily_totals[after_dates]))
)
write.csv(period_totals, file.path(release_dir, "period_population_totals.csv"), row.names = FALSE)

change_total <- global(population_change, "sum", na.rm = TRUE)[1, 1]
if (abs(change_total) > 0.1) {
  stop("The sum of grid-cell change does not conserve the period population totals.")
}

writeLines(
  c(
    "December 2026 storm population release",
    "",
    "Workflow: single-P2, exact-100m-v1, coastal-tents-v1, recency-weighted calibration.",
    paste("Before mean dates:", paste(before_dates, collapse = ", ")),
    paste("After mean dates:", paste(after_dates, collapse = ", ")),
    paste("Period reference dates:", before_reference, "and", after_reference),
    "Period estimates are arithmetic means of the three daily estimates.",
    "Population change is after mean minus before mean.",
    "Percent change is 100 * change / before mean; it is NA where before mean is zero.",
    "Grid products are GeoTIFFs; administrative products are Step 20-style CSV and GeoPackage pairs.",
    "Administrative tables include pop_raw and standard rounded population fields.",
    "Change tables include pop_change_raw, standard rounded pop_change, and percent_change.",
    "Grid metadata files record the CRS, extent, grid, workflow, and period dates.",
    "See analysis/dec-2026-rain-storm/README.md for full methods and field definitions."
  ),
  file.path(release_dir, "README.txt")
)

cat("Wrote Step 20-style three-day means and after-minus-before changes to:\n",
    release_dir, "\n", sep = "")
print(period_totals)
