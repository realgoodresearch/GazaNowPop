# Prepare deterministic inputs. Run from the repository root.
library(dplyr)
library(terra)
library(sf)

src_dir <- here::here("src", "deterministic")
source(here::here("src", "date_utils.R"))
source(file.path(src_dir, "00_data_fun.R"))

env <- new.env()
source(here::here(".env"), local = env)

overwrite <- FALSE
workflow_dir <- file.path(env$wd, "out", "deterministic")
data_dir <- file.path(workflow_dir, "data")

#---- raw input paths ----#
in_dir <- env$in_dir
telecom_file <- file.path(in_dir, "telecoms", "telecoms_20261016.csv")
date_link_file <- file.path(in_dir, "telecoms", "telecoms_date_link.csv")
tent_file <- file.path(in_dir, "tents", "gaza_tent_points_20261016.gpkg")
admin_dir <- file.path(in_dir, "admin_boundaries", "OCHA")
gov_file <- file.path(admin_dir, "Governorates", "Governorates_Population_polygons.shp")
mun_file <- file.path(admin_dir, "Municipalities", "GazaMunicipalities.shp")
nbr_file <- file.path(admin_dir, "Neighbourhoods", "Neighbourhoods_Population_polygons.shp")
evac_file <- file.path(in_dir, "evacuation_orders", "evacuation_orders.csv")
evac_blocks_file <- file.path(in_dir, "evacuation_orders", "dash_population_blocks.geojson")
damage_file <- file.path(
  in_dir, "unosat",
  "OCHA-CBPF-OPT-031_UNOSAT_Gaza_Strip_CDA_11October2025_GDB_HU",
  "UNOSAT_GazaStrip_CDA_11October2025_HU.gdb"
)
damage_layer <- "Damage_Sites_GazaStrip_20251011_HU"

# This dated series is the only input selected by filename pattern.
# Replace the selection with explicit paths to pin a specific series.
buffer_files <- list.files(
  file.path(in_dir, "evacuation_buffers"),
  pattern = "_[0-9]{4}-[0-9]{2}-[0-9]{2}\\.gpkg$", full.names = TRUE
)
buffer_dates <- as.Date(sub("^.*_(.*)\\.gpkg$", "\\1", basename(buffer_files)),
                        format = "%Y-%m-%d")
if (!length(buffer_files) || anyNA(buffer_dates) || anyDuplicated(buffer_dates)) {
  stop("Provide evacuation buffer files with unique ISO dates in their filenames.")
}
buffer_manifest <- data.frame(
  date = format(buffer_dates, "%Y-%m-%d"),
  source_file = basename(buffer_files),
  raster_file = paste0("evac_buffer_", buffer_dates, ".tif")
)


#---- prepare inputs ----#
dir.create(path = data_dir, recursive = TRUE, showWarnings = FALSE)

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
grid_size <- 100
mastergrid <- make_master_grid(
  input_file = gov_file,
  cell_size = grid_size,
  output_file = file.path(data_dir, "mastergrid.tif"),
  overwrite = overwrite
)

# Rasterize each administrative level using its own identifier.
governorates <- prepare_admin_layer(
  input_file = gov_file,
  code_column = "PCODE",
  mastergrid = mastergrid,
  output_stem = file.path(data_dir, "gov"),
  aoi = TRUE,
  overwrite = overwrite
)
municipalities <- prepare_admin_layer(
  input_file = mun_file,
  code_column = "PCOE_Munic",
  mastergrid = mastergrid,
  output_stem = file.path(data_dir, "mun"),
  compact_ids = TRUE,
  target_crs = 32636,
  overwrite = overwrite
)
neighbourhoods <- prepare_admin_layer(
  input_file = nbr_file,
  code_column = "PCODE_Neig",
  mastergrid = mastergrid,
  output_stem = file.path(data_dir, "nbr"),
  compact_ids = TRUE,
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
  output_files = setNames(file.path(buffer_dir, buffer_manifest$raster_file),
                          buffer_manifest$date),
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
  x = data.frame(telecom_file = basename(telecom_file),
                    tent_file = basename(tent_file), grid_size = grid_size),
  file = file.path(data_dir, "input_vintages.csv"),
  row.names = FALSE
)
