# Prepare deterministic inputs. Run from the repository root.
#---- USER OPTIONS ----#
overwrite <- TRUE
grid_size <- 100
telecom_filename <- "telecoms_20260714.csv"
telecom_date_link_filename <- "telecoms_date_link.csv"
telecom_baseline_dates <- 3L
telecom_drop_threshold <- 0.20 # Flag drops exceeding 20%; review before interpreting.
tent_date <- "2026-10-16"
damage_source <- file.path(
  "unosat",
  "OCHA-CBPF-OPT-031_UNOSAT_Gaza_Strip_CDA_11October2025_GDB_HU",
  "UNOSAT_GazaStrip_CDA_11October2025_HU.gdb"
)
damage_layer <- "Damage_Sites_GazaStrip_20251011_HU"
#----------------------#

library(dplyr)
library(terra)
library(sf)

src_dir <- here::here("src", "deterministic")
source(here::here("src", "date_utils.R"))
source(file.path(src_dir, "00_data_fun.R"))

env <- new.env()
source(here::here(".env"), local = env)
source(here::here("src", "deterministic", "config.R"))

data_dir <- file.path(workflow_dir, "data")

#---- raw input paths ----#
in_dir <- env$in_dir
telecom_dir <- file.path(in_dir, "telecoms")
telecom_file <- file.path(telecom_dir, telecom_filename)
date_link_file <- file.path(telecom_dir, telecom_date_link_filename)

tent_file <- file.path(
  in_dir,
  "tents",
  paste0("gaza_tent_points_", format(as.Date(tent_date), "%Y%m%d"), ".gpkg")
)
coastal_tent_file <- if (is.null(coverage_version)) NULL else tent_file
admin_dir <- file.path(in_dir, "admin_boundaries", "OCHA")
gov_file <- file.path(
  admin_dir,
  "Governorates",
  "Governorates_Population_polygons.shp"
)
mun_file <- file.path(admin_dir, "Municipalities", "GazaMunicipalities.shp")
nbr_file <- file.path(
  admin_dir,
  "Neighbourhoods",
  "Neighbourhoods_Population_polygons.shp"
)
evac_file <- file.path(in_dir, "evacuation_orders", "evacuation_orders.csv")
evac_blocks_file <- file.path(
  in_dir,
  "evacuation_orders",
  "dash_population_blocks.geojson"
)
damage_file <- file.path(in_dir, damage_source)

# This dated series is the only input selected by filename pattern.
# Replace the selection with explicit paths to pin a specific series.
buffer_files <- list.files(
  file.path(in_dir, "evacuation_buffers"),
  pattern = "_[0-9]{4}-[0-9]{2}-[0-9]{2}\\.gpkg$",
  full.names = TRUE
)
buffer_dates <- as.Date(
  sub("^.*_(.*)\\.gpkg$", "\\1", basename(buffer_files)),
  format = "%Y-%m-%d"
)
if (
  !length(buffer_files) || anyNA(buffer_dates) || anyDuplicated(buffer_dates)
) {
  stop(
    "Provide evacuation buffer files with unique ISO dates in their filenames."
  )
}
buffer_manifest <- data.frame(
  date = format(buffer_dates, "%Y-%m-%d"),
  source_file = basename(buffer_files),
  raster_file = paste0("evac_buffer_", buffer_dates, ".tif")
)

# Check every Step 00 output before writing any of them.
if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
  stop("Set overwrite to TRUE or FALSE.")
}

admin_output_files <- unlist(lapply(c("gov", "mun", "nbr"), function(level) {
  stem <- file.path(data_dir, level)
  paste0(stem, c("_grid.tif", "_geo.gpkg", "_geo.csv"))
}))
buffer_output_files <- file.path(
  data_dir,
  "evacuation_buffers",
  buffer_manifest$raster_file
)
step00_outputs <- c(
  file.path(data_dir, paste0("telecom_quality_", reference_date, ".csv")),
  file.path(data_dir, c("telco1.csv", "telco2.csv", "telecoms_date_link.csv")),
  admin_output_files,
  if (!is.null(coastal_tent_file)) {
    file.path(data_dir, "coastal_cell_assignments.csv")
  },
  file.path(data_dir, c("mastergrid.tif", "evac_grid.tif")),
  buffer_output_files,
  file.path(data_dir, "evacuation_buffers", "manifest.csv"),
  file.path(
    data_dir,
    c(
      "evacuation_orders.csv",
      "housing.tif",
      "housing_proportion_undamaged.tif",
      "bldg_destroyed.tif",
      "tent_count.tif",
      "input_vintages.csv"
    )
  )
)
if (anyDuplicated(step00_outputs)) {
  stop("Step 00 output paths are not unique.")
}
existing_outputs <- step00_outputs[file.exists(step00_outputs)]
if (!overwrite && length(existing_outputs)) {
  stop(
    "Step 00 found existing outputs and overwrite is FALSE. No outputs were written. ",
    "Set overwrite to TRUE to replace all Step 00 outputs, or move the existing ",
    "outputs before preparing this workflow. Existing paths: ",
    paste(existing_outputs, collapse = ", ")
  )
}

source(here::here("src", "pipeline_logging.R"))
log_coverage <- if (is.null(coverage_version)) {
  "historical"
} else {
  coverage_version
}
log_prefix <- paste(
  "00_data",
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

#---- prepare inputs ----#
dir.create(path = data_dir, recursive = TRUE, showWarnings = FALSE)

# Check telecom feeds before preparing any spatial model inputs.
telecom_quality <- assess_telecom_inputs(
  input_file = telecom_file,
  date_link_file = date_link_file,
  reference_date = reference_date,
  governorate_file = gov_file,
  baseline_dates = telecom_baseline_dates,
  drop_threshold = telecom_drop_threshold,
  active_providers = active_providers
)
telecom_quality_file <- file.path(
  data_dir,
  paste0("telecom_quality_", reference_date, ".csv")
)
write.csv(x = telecom_quality, file = telecom_quality_file, row.names = FALSE)
for (i in which(telecom_quality$region == "all")) {
  provider <- telecom_quality[i, ]
  flagged <- telecom_quality$provider == provider$provider &
    telecom_quality$drop_flag
  message(
    provider$provider,
    " on ",
    provider$observation_date,
    ": ",
    if (provider$checks_passed) {
      "input checks passed"
    } else {
      "input checks failed"
    },
    "; areas with a coverage warning: ",
    sum(flagged),
    "."
  )
}
if (!all(telecom_quality$checks_passed)) {
  stop("Telecom input checks failed. See the report: ", telecom_quality_file)
}

# Clean and index provider records. Retain the date links used by the model.
telecom <- prepare_telecoms(
  input_file = telecom_file,
  provider_files = file.path(data_dir, c("telco1.csv", "telco2.csv"))
)
stopifnot(file.copy(
  from = date_link_file,
  to = file.path(data_dir, "telecoms_date_link.csv"),
  overwrite = TRUE
))

# Use the same grid for all population and administrative rasters.
mastergrid <- make_master_grid(
  input_file = gov_file,
  cell_size = grid_size,
  overwrite = overwrite,
  grid_version = grid_version
)

# Rasterize each administrative level using its own identifier.
governorates <- prepare_admin_layer(
  input_file = gov_file,
  code_column = "PCODE",
  mastergrid = mastergrid,
  aoi = TRUE,
  overwrite = overwrite
)
municipalities <- prepare_admin_layer(
  input_file = mun_file,
  code_column = "PCOE_Munic",
  mastergrid = mastergrid,
  compact_ids = TRUE,
  target_crs = 32636,
  overwrite = overwrite
)
neighbourhoods <- prepare_admin_layer(
  input_file = nbr_file,
  code_column = "PCODE_Neig",
  mastergrid = mastergrid,
  compact_ids = TRUE,
  overwrite = overwrite
)

# Extend the existing grid only for the explicitly supplied coastal tent inventory.
if (!is.null(coastal_tent_file)) {
  coastal <- coastal_tent_cells(
    tent_file = coastal_tent_file,
    mastergrid = mastergrid
  )
  mastergrid <- coastal$grid
  added_cells <- coastal$cells[is.na(values(mastergrid, mat = FALSE)[
    coastal$cells
  ])]
  assignments <- assign_coastal_neighbourhoods(
    grid = mastergrid,
    cells = added_cells,
    neighbourhoods = neighbourhoods$boundary
  )
  nbr_ids <- assignments$id
  parents <- neighbourhoods$boundary[
    match(nbr_ids, neighbourhoods$boundary$id),
  ]
  mun_ids <- municipalities$boundary$id[match(
    parents$PCOE_Munic,
    municipalities$boundary$PCOE_Munic
  )]
  gov_ids <- governorates$boundary$id[match(
    parents$PCODE_Gove,
    governorates$boundary$PCODE
  )]
  if (anyNA(c(nbr_ids, mun_ids, gov_ids))) {
    stop("Every coastal cell must have a neighbourhood and both parent IDs.")
  }
  if (length(added_cells)) {
    mastergrid[added_cells] <- 1
  }

  # Include the coastal part of occupied edge cells in the analysis boundaries.
  governorates <- extend_admin_layer(
    admin = governorates,
    grid = mastergrid,
    cells = added_cells,
    ids = gov_ids,
    footprint_cells = coastal$cells,
    output_stem = file.path(data_dir, "gov"),
    overwrite = overwrite
  )
  municipalities <- extend_admin_layer(
    admin = municipalities,
    grid = mastergrid,
    cells = added_cells,
    ids = mun_ids,
    footprint_cells = coastal$cells,
    output_stem = file.path(data_dir, "mun"),
    overwrite = overwrite
  )
  neighbourhoods <- extend_admin_layer(
    admin = neighbourhoods,
    grid = mastergrid,
    cells = added_cells,
    ids = nbr_ids,
    footprint_cells = coastal$cells,
    output_stem = file.path(data_dir, "nbr"),
    overwrite = overwrite
  )
  write.csv(
    x = data.frame(
      cell_id = added_cells,
      neighbourhood_id = nbr_ids,
      municipality_id = mun_ids,
      governorate_id = gov_ids,
      distance_m = assignments$distance_m,
      tie = assignments$tie
    ),
    file = file.path(data_dir, "coastal_cell_assignments.csv"),
    row.names = FALSE
  )
} else {
  write_admin_layer(
    governorates$boundary,
    governorates$grid,
    file.path(data_dir, "gov"),
    overwrite
  )
  write_admin_layer(
    municipalities$boundary,
    municipalities$grid,
    file.path(data_dir, "mun"),
    overwrite
  )
  write_admin_layer(
    neighbourhoods$boundary,
    neighbourhoods$grid,
    file.path(data_dir, "nbr"),
    overwrite
  )
}
writeRaster(
  x = mastergrid,
  filename = file.path(data_dir, "mastergrid.tif"),
  overwrite = overwrite
)

# Put evacuation block identifiers on the model grid.
evac_blocks <- prepare_evacuation_blocks(
  input_file = evac_blocks_file,
  mastergrid = mastergrid,
  output_file = file.path(data_dir, "evac_grid.tif"),
  overwrite = overwrite
)

# Rasterize dated evacuation buffers and retain their source dates.
buffer_dir <- file.path(data_dir, "evacuation_buffers")
dir.create(path = buffer_dir, showWarnings = FALSE)
buffers <- prepare_evacuation_grids(
  input_files = setNames(buffer_files, buffer_manifest$date),
  mastergrid = mastergrid,
  output_files = setNames(
    file.path(buffer_dir, buffer_manifest$raster_file),
    buffer_manifest$date
  ),
  overwrite = overwrite
)
write.csv(
  x = buffer_manifest,
  file = file.path(buffer_dir, "manifest.csv"),
  row.names = FALSE
)

stopifnot(file.copy(
  from = evac_file,
  to = file.path(data_dir, "evacuation_orders.csv"),
  overwrite = TRUE
))

# Convert damage observations to housing availability and damage rasters.
housing <- prepare_housing_grids(
  damage_file = damage_file,
  damage_layer = damage_layer,
  mastergrid = mastergrid,
  housing_file = file.path(data_dir, "housing.tif"),
  housing_prop_file = file.path(data_dir, "housing_proportion_undamaged.tif"),
  damage_grid_file = file.path(data_dir, "bldg_destroyed.tif"),
  overwrite = overwrite
)

# Count tents in each cell of the same grid.
tents <- prepare_tent_grid(
  input_file = tent_file,
  mastergrid = mastergrid,
  output_file = file.path(data_dir, "tent_count.tif"),
  overwrite = overwrite
)

write.csv(
  x = data.frame(
    telecom_file = basename(telecom_file),
    telecom_baseline_dates = telecom_baseline_dates,
    telecom_drop_threshold = telecom_drop_threshold,
    tent_date = tent_date,
    tent_file = basename(tent_file),
    building_source = damage_source,
    building_layer = damage_layer,
    grid_size = grid_size,
    grid_version = grid_version,
    coverage_version = if (is.null(coverage_version)) {
      "historical"
    } else {
      coverage_version
    },
    coastal_tent_file = if (is.null(coastal_tent_file)) {
      NA_character_
    } else {
      basename(coastal_tent_file)
    }
  ),
  file = file.path(data_dir, "input_vintages.csv"),
  row.names = FALSE
)

finish_pipeline_log(run_log)
