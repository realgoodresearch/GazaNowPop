# Recover SMC BLDA site polygons and attach the reported population data.

# cleanup
rm(list = ls())
gc()

#---- USER OPTIONS ----#
reference_date <- "2026-10-12"
smc_input_dir <- "/data/projects/gazanowpop/data/smc"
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

data_dir <- file.path(getwd(), "out", "data")
out_dir <- file.path(data_dir, "smc")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

model_dir <- file.path(
  getwd(),
  "out",
  "deterministic",
  "model",
  reference_date
)

results_dir <- file.path(
  getwd(),
  "out",
  "deterministic",
  "results",
  reference_date
)
comparison_dir <- file.path(
  results_dir,
  "supplementary_data",
  "smc_sites_comparison"
)
dir.create(comparison_dir, showWarnings = FALSE, recursive = TRUE)

# files
source_workbook <- file.path(smc_input_dir, "12GHC_BLDA sites.xlsx")
sites_gpkg <- file.path(out_dir, "12GHC_BLDA_sites.gpkg")
tent_points_file <- file.path(
  env$in_dir,
  "tents",
  "gaza_tent_points_20261016.gpkg"
)
osm_buildings_file <- file.path(
  env$in_dir,
  "osm_buildings",
  "osm_buildings_gaza.gpkg"
)
tent_count_file <- file.path(data_dir, "tent_count.tif")
tent_population_file <- file.path(model_dir, "pop_tents.tif")
building_population_file <- file.path(model_dir, "pop_bldgs.tif")
population_grid_file <- file.path(
  results_dir,
  "supplementary_data",
  paste0("pop_grid_", reference_date, ".tif")
)
comparison_csv <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_population_comparison_", reference_date, ".csv")
)
comparison_gpkg <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_population_comparison_", reference_date, ".gpkg")
)
feature_allocation_gpkg <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_feature_population_", reference_date, ".gpkg")
)
feature_allocation_csv <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_feature_allocation_audit_", reference_date, ".csv")
)

if (!file.exists(source_workbook)) {
  stop("SMC source workbook does not exist: ", source_workbook)
}
if (!file.exists(population_grid_file)) {
  stop("Population grid does not exist: ", population_grid_file)
}
required_feature_files <- c(
  tent_points_file,
  osm_buildings_file,
  tent_count_file,
  tent_population_file,
  building_population_file
)
missing_feature_files <- required_feature_files[
  !file.exists(required_feature_files)
]
if (length(missing_feature_files) > 0) {
  stop(
    "Required feature-allocation files do not exist: ",
    paste(missing_feature_files, collapse = ", ")
  )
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

population_grid <- rast(population_grid_file)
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

write.csv(
  site_comparison %>% st_drop_geometry(),
  comparison_csv,
  row.names = FALSE
)
st_write(site_comparison, comparison_gpkg, append = FALSE)

message(
  "SMC and model totals across site polygons: ",
  sum(site_comparison$smc_population),
  " and ",
  round(sum(site_comparison$model_population), 1),
  ", respectively."
)
message(
  "Mean absolute error: ",
  round(mean(site_comparison$absolute_error), 1),
  "; correlation: ",
  round(
    cor(site_comparison$smc_population, site_comparison$model_population),
    3
  ),
  "."
)
message("Wrote SMC population comparison to: ", comparison_gpkg)

#---- exploratory feature allocation ----#

tent_population_grid <- rast(tent_population_file)
building_population_grid <- rast(building_population_file)
tent_count_grid <- rast(tent_count_file)

site_components <- data.frame(
  site_code = site_polygons$site_code,
  target_tent_population = extract(
    tent_population_grid,
    vect(site_polygons),
    fun = sum,
    na.rm = TRUE,
    exact = TRUE
  )[[2]],
  target_building_population = extract(
    building_population_grid,
    vect(site_polygons),
    fun = sum,
    na.rm = TRUE,
    exact = TRUE
  )[[2]]
)

component_total <-
  site_components$target_tent_population +
  site_components$target_building_population
if (max(abs(component_total - site_comparison$model_population)) > 1e-4) {
  stop("Tent and building population components do not reproduce zonal totals.")
}

# Read only features near the SMC sites from the large source layers.
feature_filter <- site_polygons %>%
  st_union() %>%
  st_buffer(150) %>%
  st_transform(4326) %>%
  st_as_text()

# Tents receive their site polygon's exact tent-population total in proportion
# to their cell-derived tent populations. The latter equals cell tent
# population divided by the complete tent count in that cell.
tent_features <- st_read(
  tent_points_file,
  wkt_filter = feature_filter,
  quiet = TRUE
) %>%
  st_transform(st_crs(site_polygons))
tent_features$tent_id <- seq_len(nrow(tent_features))

tent_site_hits <- st_intersects(tent_features, site_polygons)
if (any(lengths(tent_site_hits) > 1)) {
  stop("One or more tent points intersect multiple SMC site polygons.")
}
keep_tents <- lengths(tent_site_hits) == 1
tent_features <- tent_features[keep_tents, ]
tent_features$site_code <-
  site_polygons$site_code[unlist(tent_site_hits[keep_tents])]

tent_coordinates <- st_coordinates(tent_features)
tent_features$grid_cell <- cellFromXY(tent_count_grid, tent_coordinates)
tent_features$cell_tent_count <- extract(
  tent_count_grid,
  tent_coordinates
)[[1]]
tent_features$cell_tent_population <- extract(
  tent_population_grid,
  tent_coordinates
)[[1]]
tent_features$allocation_weight <-
  tent_features$cell_tent_population / tent_features$cell_tent_count

if (
  anyNA(tent_features$allocation_weight) ||
    any(tent_features$cell_tent_count <= 0)
) {
  stop("Tent allocation weights are missing or use non-positive tent counts.")
}

tent_features <- tent_features %>%
  left_join(site_components, by = "site_code") %>%
  group_by(site_code) %>%
  mutate(
    site_allocation_weight = sum(allocation_weight),
    model_population = target_tent_population *
      allocation_weight /
      site_allocation_weight,
    allocation_method = "site tent total weighted by cell population per tent"
  ) %>%
  ungroup()

# Building allocation is exploratory: the model's building component is based
# on UNOSAT housing-unit data, so OSM footprint area is used only as a spatial
# carrier for mapping that component within each site polygon.
building_features <- st_read(
  osm_buildings_file,
  wkt_filter = feature_filter,
  quiet = TRUE
) %>%
  filter(
    !building %in% c("greenhouse", "greenhouse_horticulture", "water_tower")
  ) %>%
  st_make_valid() %>%
  st_transform(st_crs(site_polygons))

building_features <- suppressWarnings(
  st_intersection(
    building_features,
    site_polygons %>% select(site_code)
  )
)
building_features$footprint_area_m2 <- as.numeric(st_area(building_features))
building_features <- building_features %>%
  filter(footprint_area_m2 > 0) %>%
  left_join(site_components, by = "site_code") %>%
  group_by(site_code) %>%
  mutate(
    site_building_area_m2 = sum(footprint_area_m2),
    allocation_weight = footprint_area_m2 / site_building_area_m2,
    model_population = target_building_population * allocation_weight,
    allocation_method = "site building total weighted by OSM footprint area"
  ) %>%
  ungroup()
building_features$building_piece_id <- seq_len(nrow(building_features))

tent_audit <- tent_features %>%
  st_drop_geometry() %>%
  group_by(site_code) %>%
  summarise(
    tent_features = n(),
    mapped_tent_population = sum(model_population),
    .groups = "drop"
  )
building_audit <- building_features %>%
  st_drop_geometry() %>%
  group_by(site_code) %>%
  summarise(
    building_features = n(),
    mapped_building_population = sum(model_population),
    .groups = "drop"
  )

feature_audit <- site_polygons %>%
  select(site_code, site_name, smc_population) %>%
  left_join(site_components, by = "site_code") %>%
  left_join(tent_audit, by = "site_code") %>%
  left_join(building_audit, by = "site_code") %>%
  mutate(
    tent_features = ifelse(is.na(tent_features), 0L, tent_features),
    building_features = ifelse(
      is.na(building_features),
      0L,
      building_features
    ),
    mapped_tent_population = ifelse(
      is.na(mapped_tent_population),
      0,
      mapped_tent_population
    ),
    mapped_building_population = ifelse(
      is.na(mapped_building_population),
      0,
      mapped_building_population
    ),
    unallocated_tent_population = pmax(
      target_tent_population - mapped_tent_population,
      0
    ),
    unallocated_building_population = pmax(
      target_building_population - mapped_building_population,
      0
    ),
    mapped_population = mapped_tent_population + mapped_building_population,
    unallocated_population = unallocated_tent_population +
      unallocated_building_population
  )

if (
  anyNA(tent_features$model_population) ||
    any(tent_features$model_population < 0) ||
    anyNA(building_features$model_population) ||
    any(building_features$model_population < 0)
) {
  stop("Feature-level model allocations must be present and non-negative.")
}
if (any(feature_audit$mapped_population - component_total > 1e-6)) {
  stop("Feature allocations exceed one or more site-level zonal totals.")
}
if (
  any(
    feature_audit$tent_features == 0 &
      feature_audit$building_features == 0
  )
) {
  stop("At least one SMC site has no mapped tents or buildings.")
}

write.csv(
  feature_audit %>% st_drop_geometry(),
  feature_allocation_csv,
  row.names = FALSE
)
st_write(
  tent_features,
  feature_allocation_gpkg,
  layer = "tents",
  delete_dsn = TRUE
)
st_write(
  building_features,
  feature_allocation_gpkg,
  layer = "buildings",
  append = TRUE
)
st_write(
  feature_audit,
  feature_allocation_gpkg,
  layer = "site_allocation_audit",
  append = TRUE
)

message(
  "Mapped ",
  nrow(tent_features),
  " tents and ",
  nrow(building_features),
  " building pieces to SMC sites."
)
message(
  "Mapped population: ",
  round(sum(feature_audit$mapped_population), 1),
  "; population without a corresponding feature type: ",
  round(sum(feature_audit$unallocated_population), 1),
  "."
)
message("Wrote exploratory feature allocation to: ", feature_allocation_gpkg)
