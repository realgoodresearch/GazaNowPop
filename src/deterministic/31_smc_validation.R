# Recover SMC BLDA site polygons and compare reported population estimates.
# Optional validation. Use a regenerated housing-unit layer from step 30.

# cleanup
rm(list = ls())
gc()

#---- USER OPTIONS ----#
reference_date <- "2026-10-12"
coverage_version <- NULL # Use "coastal-tents-v1" for the coastal candidate.
grid_version <- "historical" # Use "exact-100m-v1" for the square-grid candidate.
source_workbook <- "/data/projects/gazanowpop/data/smc/12GHC_BLDA sites.xlsx"
population_grid_file <- NULL # Override to use an explicit matching population raster.
housing_unit_population_file <- NULL # Override to use an explicit step 30 GeoPackage.
#----------------------#

# load libraries
library(dplyr)
library(readxl)
library(sf)
library(terra)

# load environment
env <- new.env()
source(here::here(".env"), local = env)

# directories
dir.create(env$wd, showWarnings = FALSE, recursive = TRUE)
setwd(env$wd)

workflow_dir <- file.path(env$wd, "out", "deterministic")
if (!is.null(coverage_version)) workflow_dir <- file.path(workflow_dir, coverage_version)
if (grid_version != "historical") workflow_dir <- file.path(workflow_dir, grid_version)
results_dir <- file.path(workflow_dir, "results", reference_date)
comparison_dir <- file.path(
  results_dir,
  "supplementary_data",
  "smc_sites_comparison"
)
dir.create(comparison_dir, showWarnings = FALSE, recursive = TRUE)

# files
sites_gpkg <- file.path(comparison_dir, "12GHC_BLDA_sites.gpkg")
if (is.null(population_grid_file)) {
  population_grid_file <- file.path(results_dir, "supplementary_data",
                                    paste0("pop_grid_", reference_date, ".tif"))
}
comparison_csv <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_population_comparison_", reference_date, ".csv")
)
comparison_gpkg <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_population_comparison_", reference_date, ".gpkg")
)
if (is.null(housing_unit_population_file)) {
  housing_unit_population_file <- file.path(
    results_dir, "supplementary_data", "housing_unit_population",
    paste0("housing_unit_population_", reference_date, ".gpkg")
  )
}
housing_unit_allocation_gpkg <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_housing_unit_population_", reference_date, ".gpkg")
)
housing_unit_site_audit_csv <- file.path(
  comparison_dir,
  paste0(
    "12GHC_BLDA_housing_unit_population_audit_",
    reference_date,
    ".csv"
  )
)

if (!file.exists(source_workbook)) {
  stop("SMC source workbook does not exist: ", source_workbook)
}
if (!file.exists(population_grid_file)) {
  stop("Population grid does not exist: ", population_grid_file)
}
if (!file.exists(housing_unit_population_file)) {
  stop(
    "Housing-unit population output does not exist. Run ",
    "30_housing_unit_population.R first: ",
    housing_unit_population_file
  )
}

# Verify the exact raster and point layer before using either for comparison.
provenance_file <- paste0(tools::file_path_sans_ext(housing_unit_population_file), "_provenance.csv")
if (!file.exists(provenance_file)) {
  stop("Housing-unit provenance is missing. Regenerate the point layer with step 30.")
}
provenance <- read.csv(provenance_file, colClasses = "character")
# Existing step 30 sidecars preceded explicit grid versioning.
if (!"grid_version" %in% names(provenance)) provenance$grid_version <- "historical"
expected_version <- if (is.null(coverage_version)) "historical" else coverage_version
if (nrow(provenance) != 1L ||
    !identical(provenance$reference_date, reference_date) ||
    !identical(provenance$coverage_version, expected_version) ||
    !identical(provenance$grid_version, grid_version) ||
    !identical(provenance$population_md5, unname(tools::md5sum(population_grid_file))) ||
    !identical(provenance$housing_points_md5, unname(tools::md5sum(housing_unit_population_file)))) {
  stop("The point layer and population raster must match the date, grid version, coverage version, and files recorded by step 30.")
}
population_grid <- rast(population_grid_file)
point_layers <- st_layers(housing_unit_population_file, do_count = FALSE)
point_layer <- match("housing_unit_population", point_layers$name)
if (is.na(point_layer) || !isTRUE(point_layers$crs[[point_layer]] == st_crs(crs(population_grid)))) {
  stop("Housing-unit points and population grid have different or missing CRSs.")
}

#---- cleaning functions ----#

parse_number <- function(x) {
  as.numeric(gsub(",", "", trimws(x), fixed = TRUE))
}

extract_site_code <- function(x) {
  vapply(
    x,
    function(value) {
      if (is.na(value)) {
        return(NA_character_)
      }

      value <- toupper(gsub("[^A-Za-z0-9 ]", " ", value))
      code_position <- regexpr("GZA[ ]*[0-9]{4}", value)
      if (code_position[[1]] < 0) {
        return(NA_character_)
      }

      gsub(" ", "", regmatches(value, code_position), fixed = TRUE)
    },
    character(1)
  )
}

normalize_site_name <- function(x) {
  x <- iconv(x, to = "ASCII//TRANSLIT")
  x <- toupper(x)
  x <- gsub("GZA[ ]*[0-9]{4}", " ", x)
  x <- gsub("[^A-Z0-9]+", " ", x)
  trimws(gsub("[ ]+", " ", x))
}

parse_wkt <- function(x) {
  if (
    is.na(x) || !grepl("^[ ]*(MULTI)?POLYGON[ ]*\\(", x, ignore.case = TRUE)
  ) {
    return(NULL)
  }

  tryCatch(
    st_as_sfc(x, crs = 4326)[[1]],
    error = function(error) NULL
  )
}

#---- reported site populations ----#

sites <- read_excel(
  source_workbook,
  sheet = "BLDA Sites",
  skip = 2,
  col_types = "text"
)

if (ncol(sites) != 10) {
  stop("Expected 10 columns in the BLDA Sites sheet; found ", ncol(sites), ".")
}

names(sites) <- c(
  "source_row",
  "partner",
  "governorate",
  "neighborhood",
  "area_name",
  "site_code",
  "site_name",
  "smc_households",
  "smc_population",
  "coordinates"
)

workbook_total <- sites %>%
  filter(is.na(site_code), trimws(site_name) == "Total")
if (nrow(workbook_total) != 1) {
  stop("Could not identify exactly one total row in the BLDA Sites sheet.")
}
workbook_total_households <- parse_number(workbook_total$smc_households)
workbook_total_population <- parse_number(workbook_total$smc_population)

sites <- sites %>%
  filter(!is.na(site_code)) %>%
  mutate(
    source_row = as.integer(source_row),
    site_code = toupper(trimws(site_code)),
    smc_households = parse_number(smc_households),
    smc_population = parse_number(smc_population)
  )

coordinate_parts <- strsplit(sites$coordinates, "[ ]*,[ ]*")
if (any(lengths(coordinate_parts) != 2)) {
  stop(
    "One or more site coordinates could not be split into latitude and longitude."
  )
}

sites <- sites %>%
  mutate(
    latitude = as.numeric(vapply(coordinate_parts, `[[`, character(1), 1)),
    longitude = as.numeric(vapply(coordinate_parts, `[[`, character(1), 2)),
    normalized_name = normalize_site_name(site_name)
  )

if (anyDuplicated(sites$site_code)) {
  stop("Duplicate site codes found in the BLDA Sites sheet.")
}
if (anyNA(sites$smc_population) || any(sites$smc_population < 0)) {
  stop("SMC population estimates must be present and non-negative.")
}

site_row_households <- sum(sites$smc_households)
site_row_population <- sum(sites$smc_population)
if (
  site_row_households != workbook_total_households ||
    site_row_population != workbook_total_population
) {
  warning(
    "Workbook total row does not equal the sum of its site rows. ",
    "Using site-row sums: ",
    site_row_households,
    " households and ",
    site_row_population,
    " people; workbook total row reports ",
    workbook_total_households,
    " households and ",
    workbook_total_population,
    " people."
  )
}

#---- site polygons ----#

polygon_table <- read_excel(
  source_workbook,
  sheet = "POLYGONS",
  col_types = "text"
)

if (ncol(polygon_table) < 2) {
  stop("Expected WKT and site-name columns in the POLYGONS sheet.")
}

polygon_table <- data.frame(
  polygon_source_row = seq_len(nrow(polygon_table)),
  wkt = polygon_table[[1]],
  polygon_label = polygon_table[[2]],
  stringsAsFactors = FALSE
)
polygon_table$geometry <- lapply(polygon_table$wkt, parse_wkt)

polygon_table <- polygon_table %>%
  filter(!vapply(geometry, is.null, logical(1))) %>%
  mutate(
    polygon_site_code = extract_site_code(polygon_label),
    normalized_name = normalize_site_name(polygon_label),
    matched_site_code = ifelse(
      polygon_site_code %in% sites$site_code,
      polygon_site_code,
      NA_character_
    ),
    match_method = ifelse(!is.na(matched_site_code), "site_code", NA_character_)
  )

# Resolve polygons whose label has no usable site code. This also handles the
# GZA5408 label typo for the GZA5409 Al Nakhla site.
unmatched_polygon_rows <- which(is.na(polygon_table$matched_site_code))
for (polygon_row in unmatched_polygon_rows) {
  unmatched_site_rows <- which(
    !sites$site_code %in% polygon_table$matched_site_code &
      sites$normalized_name == polygon_table$normalized_name[[polygon_row]]
  )

  if (length(unmatched_site_rows) != 1) {
    stop(
      "Could not uniquely match polygon source row ",
      polygon_table$polygon_source_row[[polygon_row]],
      " by normalized site name."
    )
  }

  polygon_table$matched_site_code[[polygon_row]] <-
    sites$site_code[[unmatched_site_rows]]
  polygon_table$match_method[[polygon_row]] <- "normalized_site_name"
}

if (nrow(polygon_table) != nrow(sites)) {
  stop(
    "Recovered ",
    nrow(polygon_table),
    " polygons for ",
    nrow(sites),
    " reported sites."
  )
}
if (
  anyNA(polygon_table$matched_site_code) ||
    anyDuplicated(polygon_table$matched_site_code)
) {
  stop("Recovered polygon-to-site matches are missing or duplicated.")
}
if (!setequal(polygon_table$matched_site_code, sites$site_code)) {
  stop("Recovered polygons do not match the complete set of reported sites.")
}

polygon_order <- match(sites$site_code, polygon_table$matched_site_code)
site_attributes <- bind_cols(
  sites %>% select(-normalized_name),
  data.frame(
    polygon_source_row = polygon_table$polygon_source_row[polygon_order],
    polygon_label = polygon_table$polygon_label[polygon_order],
    polygon_site_code = polygon_table$polygon_site_code[polygon_order],
    polygon_match_method = polygon_table$match_method[polygon_order]
  )
)
site_polygons <- st_sf(
  site_attributes,
  geometry = st_sfc(polygon_table$geometry[polygon_order], crs = 4326)
) %>%
  st_make_valid() %>%
  st_transform(32636)

if (any(st_is_empty(site_polygons)) || !all(st_is_valid(site_polygons))) {
  stop("Recovered site polygons include empty or invalid geometries.")
}

# Retain a diagnostic showing whether each supplied site point falls within its
# recovered polygon and, if not, how far away it lies.
site_points <- sites %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) %>%
  st_transform(st_crs(site_polygons))

site_polygons$site_point_inside <- vapply(
  seq_len(nrow(site_polygons)),
  function(row) {
    lengths(st_intersects(site_points[row, ], site_polygons[row, ])) == 1
  },
  logical(1)
)
site_polygons$site_point_distance_m <- as.numeric(
  st_distance(site_points, site_polygons, by_element = TRUE)
)

st_write(site_polygons, sites_gpkg, append = FALSE)

message(
  "Recovered ",
  nrow(site_polygons),
  " site polygons: ",
  sum(site_polygons$polygon_match_method == "site_code"),
  " matched by site code and ",
  sum(site_polygons$polygon_match_method == "normalized_site_name"),
  " matched by normalized site name."
)
message("Wrote recovered SMC site polygons to: ", sites_gpkg)

#---- population-grid comparison ----#

if (!same.crs(vect(site_polygons), population_grid)) {
  stop("Recovered site polygons and population grid have different CRSs.")
}

# Exact extraction weights each population-grid cell by the fraction of its
# area inside a site polygon. This avoids unstable cell-centre results for site
# polygons that are small relative to the approximately 100 m grid cells.
zonal_population <- extract(
  population_grid,
  vect(site_polygons),
  fun = sum,
  na.rm = TRUE,
  exact = TRUE
)

cell_details <- extract(
  population_grid,
  vect(site_polygons),
  exact = TRUE
)
names(cell_details)[2:3] <- c("cell_population", "cell_fraction")
cell_coverage <- cell_details %>%
  group_by(ID) %>%
  summarise(
    intersecting_grid_cells = n(),
    populated_grid_cells = sum(!is.na(cell_population)),
    .groups = "drop"
  )

if (!identical(zonal_population$ID, seq_len(nrow(site_polygons)))) {
  stop("Unexpected polygon IDs returned by population-grid extraction.")
}

site_comparison <- site_polygons %>%
  mutate(
    model_population = zonal_population[[2]],
    population_difference = model_population - smc_population,
    population_ratio = ifelse(
      smc_population > 0,
      model_population / smc_population,
      NA_real_
    ),
    absolute_error = abs(population_difference),
    absolute_percent_error = ifelse(
      smc_population > 0,
      absolute_error / smc_population * 100,
      NA_real_
    )
  ) %>%
  left_join(cell_coverage, by = c("source_row" = "ID"))

if (
  anyNA(site_comparison$model_population) ||
    any(site_comparison$model_population < 0)
) {
  stop("Zonal model estimates must be present and non-negative for every site.")
}

#---- housing-unit point comparison ----#

# Point populations conserve the model total within each complete grid cell.
# A site point sum need not equal its fractional-cell raster sum because the
# small site boundaries usually cut through grid cells.
site_filter <- site_polygons %>%
  st_union() %>%
  st_as_text()
housing_unit_points <- st_read(
  housing_unit_population_file,
  layer = "housing_unit_population",
  wkt_filter = site_filter,
  quiet = TRUE
)

if (st_crs(housing_unit_points) != st_crs(site_polygons)) {
  stop("Housing-unit points and SMC site polygons have different CRSs.")
}
required_point_fields <- c(
  "housing_unit_point_id",
  "source_type",
  "housing_units",
  "cell_id",
  "allocated_population"
)
missing_point_fields <- setdiff(required_point_fields, names(housing_unit_points))
if (length(missing_point_fields) > 0) {
  stop(
    "Housing-unit population points are missing required fields: ",
    paste(missing_point_fields, collapse = ", ")
  )
}

site_hits <- st_intersects(housing_unit_points, site_polygons)
if (any(lengths(site_hits) > 1)) {
  stop("One or more housing-unit points intersect multiple SMC site polygons.")
}
inside_site <- lengths(site_hits) == 1
housing_unit_points <- housing_unit_points[inside_site, ]
housing_unit_points$site_code <-
  site_polygons$site_code[unlist(site_hits[inside_site])]

if (
  anyNA(housing_unit_points$allocated_population) ||
    any(housing_unit_points$allocated_population < 0)
) {
  stop("Housing-unit point populations must be present and non-negative.")
}

point_site_summary <- housing_unit_points %>%
  st_drop_geometry() %>%
  group_by(site_code) %>%
  summarise(
    housing_unit_points = n(),
    building_points = sum(source_type == "building"),
    tent_points = sum(source_type == "tent"),
    housing_units = sum(housing_units),
    housing_unit_population = sum(allocated_population),
    building_population = sum(
      allocated_population[source_type == "building"]
    ),
    tent_population = sum(allocated_population[source_type == "tent"]),
    .groups = "drop"
  )

site_comparison <- site_comparison %>%
  left_join(point_site_summary, by = "site_code") %>%
  mutate(
    across(
      c(
        housing_unit_points,
        building_points,
        tent_points,
        housing_units,
        housing_unit_population,
        building_population,
        tent_population
      ),
      ~ ifelse(is.na(.x), 0, .x)
    ),
    housing_unit_population_difference =
      housing_unit_population - smc_population,
    housing_unit_population_ratio = ifelse(
      smc_population > 0,
      housing_unit_population / smc_population,
      NA_real_
    ),
    housing_unit_absolute_error = abs(housing_unit_population_difference),
    housing_unit_absolute_percent_error = ifelse(
      smc_population > 0,
      housing_unit_absolute_error / smc_population * 100,
      NA_real_
    ),
    housing_unit_minus_raster = housing_unit_population - model_population
  )

write.csv(
  site_comparison %>% st_drop_geometry(),
  comparison_csv,
  row.names = FALSE
)
st_write(site_comparison, comparison_gpkg, append = FALSE)
write.csv(
  site_comparison %>%
    st_drop_geometry() %>%
    select(
      site_code,
      site_name,
      smc_population,
      model_population,
      housing_unit_population,
      housing_unit_minus_raster,
      housing_unit_points,
      building_points,
      tent_points,
      housing_units,
      building_population,
      tent_population
    ),
  housing_unit_site_audit_csv,
  row.names = FALSE
)
st_write(
  housing_unit_points,
  housing_unit_allocation_gpkg,
  layer = "housing_unit_population",
  delete_dsn = TRUE
)
st_write(
  site_comparison %>%
    select(
      site_code,
      site_name,
      smc_population,
      model_population,
      housing_unit_population,
      housing_unit_minus_raster,
      housing_unit_points,
      building_points,
      tent_points,
      housing_units,
      building_population,
      tent_population
    ),
  housing_unit_allocation_gpkg,
  layer = "site_population_comparison",
  append = TRUE
)

message(
  "SMC, fractional-raster, and housing-unit point totals across site ",
  "polygons: ",
  sum(site_comparison$smc_population),
  ", ",
  round(sum(site_comparison$model_population), 1),
  ", and ",
  round(sum(site_comparison$housing_unit_population), 1),
  ", respectively."
)
message(
  "Fractional-raster MAE/correlation: ",
  round(mean(site_comparison$absolute_error), 1),
  "/",
  round(
    cor(site_comparison$smc_population, site_comparison$model_population),
    3
  ),
  "; housing-unit point MAE/correlation: ",
  round(mean(site_comparison$housing_unit_absolute_error), 1),
  "/",
  round(
    cor(
      site_comparison$smc_population,
      site_comparison$housing_unit_population
    ),
    3
  ),
  "."
)
message("Wrote SMC population comparison to: ", comparison_gpkg)
message(
  "Wrote site housing-unit point allocation to: ",
  housing_unit_allocation_gpkg
)
