# Disaggregate the model population grid to tent and building housing-unit points.

# cleanup
rm(list = ls())
gc()

#---- USER OPTIONS ----#
reconstruction_tolerance <- 1e-4
allocation_tolerance <- 1e-3
total_allocation_tolerance <- 2e-2
#----------------------#

# load libraries
library(dplyr)
library(sf)
library(terra)

# load environment
env <- new.env()
source(here::here(".env"), local = env)
source(here::here("src", "deterministic", "config.R"))

# directories
if (!dir.exists(env$wd)) {
  stop("Working directory does not exist: ", env$wd)
}
if (!dir.exists(env$in_dir)) {
  stop("Input directory does not exist: ", env$in_dir)
}
setwd(env$wd)

model_dir <- file.path(estimate_dir, "model", reference_date)
out_dir <- file.path(model_dir, "housing_unit_population")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# files
population_file <- file.path(model_dir, "population.tif")
housing_units_file <- file.path(model_dir, "housing_units.tif")
tent_count_file <- file.path(model_dir, "tents.tif")
hhsize_file <- file.path(model_dir, "hhsize.tif")
boundary_file <- file.path(workflow_dir, "data", "gov_geo.gpkg")
# Reuse the tent and building sources selected by step 00.
vintages_file <- file.path(workflow_dir, "data", "input_vintages.csv")
if (!file.exists(vintages_file)) {
  stop("Missing input_vintages.csv. Run 00_data.R for the selected grid and coverage.")
}
vintages <- read.csv(vintages_file, colClasses = "character")
tent_file <- vintages$tent_file
if (length(tent_file) != 1L || is.na(tent_file) ||
    !nzchar(tent_file) || tent_file != basename(tent_file) ||
    !endsWith(tolower(tent_file), ".gpkg")) {
  stop("Expected one tent GeoPackage filename in ", vintages_file, ".")
}
tent_date <- vintages$tent_date
if (is.null(tent_date)) {
  # Older step 00 outputs recorded the date only in the filename.
  tent_date <- format(
    as.Date(sub("^gaza_tent_points_([0-9]{8})\\.gpkg$", "\\1", tent_file), format = "%Y%m%d"),
    "%Y-%m-%d"
  )
}
if (is.na(tent_date) || !grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", tent_date) ||
    is.na(as.Date(tent_date, format = "%Y-%m-%d"))) {
  stop("Expected a valid ISO tent date in ", vintages_file, ".")
}
tent_points_file <- file.path(env$in_dir, "tents", tent_file)
building_source <- vintages$building_source
building_damage_layer <- vintages$building_layer
if (length(building_source) != 1L || is.na(building_source) || !nzchar(building_source) ||
    grepl("^(/|[A-Za-z]:)|(^|/)\\.\\.(/|$)", building_source) ||
    length(building_damage_layer) != 1L || is.na(building_damage_layer) ||
    !nzchar(building_damage_layer)) {
  stop("Missing or invalid building source and layer in ", vintages_file,
       ". Run 00_data.R for the selected grid and coverage.")
}
building_damage_gdb <- file.path(env$in_dir, building_source)

output_gpkg <- file.path(
  out_dir,
  paste0("housing_unit_population_", reference_date, ".gpkg")
)
provenance_file <- paste0(tools::file_path_sans_ext(output_gpkg), "_provenance.csv")
cell_audit_csv <- file.path(
  out_dir,
  paste0("housing_unit_population_cell_audit_", reference_date, ".csv")
)
published_hhsize_file <- file.path(
  out_dir,
  paste0(
    "model_implied_people_per_housing_unit_",
    reference_date,
    ".tif"
  )
)

required_files <- c(
  population_file,
  housing_units_file,
  tent_count_file,
  hhsize_file,
  boundary_file,
  tent_points_file,
  building_damage_gdb
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "Required housing-unit allocation inputs do not exist: ",
    paste(missing_files, collapse = ", ")
  )
}

#---- model rasters ----#

population <- rast(population_file)
building_housing_units <- rast(housing_units_file)
tent_housing_units <- rast(tent_count_file)
hhsize <- rast(hhsize_file)

if (
  !compareGeom(
    population,
    building_housing_units,
    tent_housing_units,
    hhsize,
    stopOnError = FALSE
  )
) {
  stop(
    "Population, housing-unit, tent, and household-size rasters do not ",
    "share a grid."
  )
}
if (
  nlyr(population) != 1 ||
    nlyr(building_housing_units) != 1 ||
    nlyr(tent_housing_units) != 1 ||
    nlyr(hhsize) != 1
) {
  stop("Housing-unit allocation inputs must be single-layer rasters.")
}

population_values <- values(population, mat = FALSE)
building_housing_values <- values(building_housing_units, mat = FALSE)
tent_housing_values <- values(tent_housing_units, mat = FALSE)
hhsize_values <- values(hhsize, mat = FALSE)

if (
  any(population_values < 0, na.rm = TRUE) ||
    any(building_housing_values < 0, na.rm = TRUE) ||
    any(tent_housing_values < 0, na.rm = TRUE)
) {
  stop("Population and housing-unit rasters must not contain negative values.")
}

building_housing_values[is.na(building_housing_values)] <- 0
tent_housing_values[is.na(tent_housing_values)] <- 0
model_housing_values <- building_housing_values + tent_housing_values
populated_cells <- which(!is.na(population_values) & population_values > 0)

if (length(populated_cells) == 0) {
  stop("The model population raster has no positive cells.")
}
if (any(model_housing_values[populated_cells] <= 0)) {
  failed_cells <- populated_cells[
    model_housing_values[populated_cells] <= 0
  ]
  stop(
    "Model invariant failed: ",
    length(failed_cells),
    " populated cells have no building or tent housing units."
  )
}
if (
  any(!is.finite(hhsize_values[populated_cells])) ||
    any(hhsize_values[populated_cells] <= 0)
) {
  stop(
    "Model-implied people per housing unit must be finite and positive in ",
    "every populated cell."
  )
}

#---- UNOSAT building housing-unit points ----#

building_points <- st_read(
  building_damage_gdb,
  layer = building_damage_layer,
  quiet = TRUE
)
required_building_fields <- c("SiteID", "HU_tot", "HU_damaged_14")
missing_building_fields <- setdiff(
  required_building_fields,
  names(building_points)
)
if (length(missing_building_fields) > 0) {
  stop(
    "UNOSAT building points are missing required fields: ",
    paste(missing_building_fields, collapse = ", ")
  )
}
if (!all(st_geometry_type(building_points) %in% c("POINT", "POINT Z"))) {
  stop("UNOSAT housing-unit features must be points.")
}

building_points <- building_points %>%
  mutate(
    source_row = row_number(),
    source_id = as.character(SiteID),
    housing_units = as.numeric(HU_tot) - as.numeric(HU_damaged_14)
  ) %>%
  select(source_row, source_id, housing_units)

if (any(building_points$housing_units < 0, na.rm = TRUE)) {
  stop("UNOSAT data contain negative derived undamaged housing units.")
}

# sf does not recover the CRS metadata for this GDB layer, while terra does.
# Use the same terra conversion and projection used when housing.tif was made.
building_vector <- vect(building_points)
if (crs(building_vector) == "") {
  stop("The UNOSAT building points have no recoverable CRS metadata.")
}
building_vector <- project(building_vector, population)
building_points <- st_as_sf(building_vector) %>%
  st_zm(drop = TRUE, what = "ZM")
building_points$cell_id <- cellFromXY(
  population,
  st_coordinates(building_points)
)

building_points <- building_points %>%
  filter(
    !is.na(cell_id),
    !is.na(housing_units),
    housing_units > 0,
    !is.na(population_values[cell_id]),
    population_values[cell_id] > 0,
    building_housing_values[cell_id] > 0
  ) %>%
  mutate(source_type = "building")

#---- tent housing-unit points ----#

tent_points <- st_read(tent_points_file, quiet = TRUE)
if (!all(st_geometry_type(tent_points) %in% c("POINT", "POINT Z"))) {
  stop("Tent housing-unit features must be points.")
}
tent_points <- tent_points %>%
  filter(!st_is_empty(.)) %>%
  mutate(
    source_row = row_number(),
    source_id = as.character(source_row),
    housing_units = 1
  ) %>%
  select(source_row, source_id, housing_units)

tent_vector <- project(vect(tent_points), population)
tent_points <- st_as_sf(tent_vector) %>%
  st_zm(drop = TRUE, what = "ZM")
tent_points$cell_id <- cellFromXY(
  population,
  st_coordinates(tent_points)
)

tent_points <- tent_points %>%
  filter(
    !is.na(cell_id),
    !is.na(population_values[cell_id]),
    population_values[cell_id] > 0,
    tent_housing_values[cell_id] > 0
  ) %>%
  mutate(source_type = "tent")

#---- reconstruct model housing units from points ----#

housing_unit_points <- bind_rows(building_points, tent_points) %>%
  select(source_type, source_row, source_id, housing_units, cell_id)
housing_unit_points$housing_unit_point_id <- seq_len(nrow(housing_unit_points))

point_cell_summary <- housing_unit_points %>%
  st_drop_geometry() %>%
  group_by(cell_id) %>%
  summarise(
    point_housing_units = sum(housing_units),
    building_points = sum(source_type == "building"),
    tent_points = sum(source_type == "tent"),
    .groups = "drop"
  )

cell_audit <- data.frame(
  cell_id = populated_cells,
  cell_population = population_values[populated_cells],
  building_housing_units = building_housing_values[populated_cells],
  tent_housing_units = tent_housing_values[populated_cells],
  model_housing_units = model_housing_values[populated_cells],
  people_per_housing_unit = hhsize_values[populated_cells]
) %>%
  left_join(point_cell_summary, by = "cell_id")

if (anyNA(cell_audit$point_housing_units)) {
  stop(
    "Point reconstruction failed: at least one populated cell has no ",
    "eligible housing-unit point."
  )
}

cell_audit <- cell_audit %>%
  mutate(
    housing_unit_reconstruction_difference = point_housing_units -
      model_housing_units
  )

maximum_reconstruction_difference <- max(abs(
  cell_audit$housing_unit_reconstruction_difference
))
if (maximum_reconstruction_difference > reconstruction_tolerance) {
  stop(
    "Point housing units do not reproduce the model raster. Maximum cell ",
    "difference is ",
    maximum_reconstruction_difference,
    "; tolerance is ",
    reconstruction_tolerance,
    "."
  )
}

cell_audit <- cell_audit %>%
  mutate(
    hhsize_population_reconstruction_difference =
      people_per_housing_unit * model_housing_units - cell_population
  )

maximum_hhsize_reconstruction_difference <- max(abs(
  cell_audit$hhsize_population_reconstruction_difference
))
if (maximum_hhsize_reconstruction_difference > allocation_tolerance) {
  stop(
    "The household-size raster does not reproduce the population raster. ",
    "Maximum cell difference is ",
    maximum_hhsize_reconstruction_difference,
    "; tolerance is ",
    allocation_tolerance,
    "."
  )
}

# Cell-centre rasterization can include points just outside the study boundary.
# Reconstruct the original housing counts first, then limit the published points.
boundary <- st_read(dsn = boundary_file, quiet = TRUE) |>
  st_transform(crs = st_crs(housing_unit_points)) |>
  st_make_valid() |>
  st_geometry() |>
  st_union()
inside <- lengths(st_intersects(housing_unit_points, boundary)) > 0
excluded_points <- housing_unit_points[!inside, ] |>
  st_drop_geometry() |>
  group_by(cell_id) |>
  summarise(
    excluded_points = n(),
    excluded_housing_units = sum(housing_units),
    .groups = "drop"
  )
cell_audit <- cell_audit |>
  left_join(excluded_points, by = "cell_id") |>
  mutate(
    excluded_points = coalesce(excluded_points, 0L),
    excluded_housing_units = coalesce(excluded_housing_units, 0),
    eligible_housing_units = point_housing_units - excluded_housing_units
  )
if (any(cell_audit$eligible_housing_units <= 0)) {
  stop("Boundary filtering leaves at least one populated cell without in-boundary housing.")
}

# Redistribute within affected cells only. Keep the original household-size
# raster and the allocations in unaffected cells.
housing_unit_points <- housing_unit_points[inside, ] %>%
  left_join(
    cell_audit %>%
      select(
        cell_id,
        cell_population,
        point_housing_units,
        people_per_housing_unit,
        eligible_housing_units,
        excluded_points
      ),
    by = "cell_id"
  ) %>%
  mutate(
    allocated_population = housing_units * if_else(
      excluded_points > 0,
      cell_population / eligible_housing_units,
      people_per_housing_unit
    )
  ) %>%
  relocate(housing_unit_point_id)

allocated_cell_summary <- housing_unit_points %>%
  st_drop_geometry() %>%
  group_by(cell_id) %>%
  summarise(
    allocated_population = sum(allocated_population),
    building_population = sum(
      allocated_population[source_type == "building"]
    ),
    tent_population = sum(allocated_population[source_type == "tent"]),
    .groups = "drop"
  )

cell_audit <- cell_audit %>%
  left_join(allocated_cell_summary, by = "cell_id") %>%
  mutate(
    population_allocation_difference = allocated_population - cell_population
  )

maximum_allocation_difference <- max(abs(
  cell_audit$population_allocation_difference
))
if (maximum_allocation_difference > allocation_tolerance) {
  stop(
    "Point allocations do not conserve cell populations. Maximum cell ",
    "difference is ",
    maximum_allocation_difference,
    "; tolerance is ",
    allocation_tolerance,
    "."
  )
}
total_allocation_difference <- sum(housing_unit_points$allocated_population) -
  sum(cell_audit$cell_population)
if (abs(total_allocation_difference) > total_allocation_tolerance) {
  stop(
    "Point allocations do not conserve the total model population. Difference: ",
    format(total_allocation_difference, scientific = TRUE),
    "; tolerance: ", total_allocation_tolerance, "."
  )
}
if (
  anyNA(housing_unit_points$allocated_population) ||
    any(housing_unit_points$allocated_population < 0)
) {
  stop("Point population allocations must be present and non-negative.")
}
if (
  !all(st_is_valid(housing_unit_points)) ||
    any(st_is_empty(housing_unit_points))
) {
  stop("Housing-unit population output contains invalid or empty points.")
}

#---- outputs ----#

write.csv(cell_audit, cell_audit_csv, row.names = FALSE)
names(hhsize) <- "model_implied_people_per_housing_unit"
writeRaster(hhsize, published_hhsize_file, overwrite = TRUE)
st_write(
  housing_unit_points,
  output_gpkg,
  layer = "housing_unit_population",
  delete_dsn = TRUE
)

# Record the inputs needed to verify this allocation in step 31.
write.csv(
  x = data.frame(
    reference_date = reference_date,
    provider_mode = provider_mode,
    grid_version = grid_version,
    coverage_version = if (is.null(coverage_version)) "historical" else coverage_version,
    population_md5 = unname(tools::md5sum(population_file)),
    housing_points_md5 = unname(tools::md5sum(output_gpkg)),
    tent_date = tent_date,
    tent_file = basename(tent_points_file),
    building_file = basename(building_damage_gdb),
    building_layer = building_damage_layer
  ),
  file = provenance_file,
  row.names = FALSE
)

message(
  "Allocated every positive model cell to ",
  nrow(housing_unit_points),
  " in-boundary housing-unit points."
)
message(
  "Excluded ", sum(cell_audit$excluded_points), " exterior points in ",
  sum(cell_audit$excluded_points > 0), " populated cells."
)
message(
  "Maximum housing-unit reconstruction difference per cell: ",
  format(maximum_reconstruction_difference, scientific = TRUE),
  "."
)
message(
  "Maximum household-size population reconstruction difference per cell: ",
  format(maximum_hhsize_reconstruction_difference, scientific = TRUE),
  "."
)
message(
  "Maximum population allocation difference per cell: ",
  format(maximum_allocation_difference, scientific = TRUE),
  "."
)
message("Wrote housing-unit population points to: ", output_gpkg)
message("Wrote populated-cell allocation audit to: ", cell_audit_csv)
message(
  "Wrote model-implied people-per-housing-unit raster to: ",
  published_hhsize_file
)
