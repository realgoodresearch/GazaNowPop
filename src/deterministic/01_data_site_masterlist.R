# cleanup
rm(list = ls())
gc()

#---- USER OPTIONS ----#
overwrite <- FALSE
#----------------------#

# load libraries
library(dplyr)
library(sf)
library(jsonlite)

# load functions
src_dir <- here::here("src", "deterministic")
source(file.path(src_dir, "01_data_site_masterlist_fun.R"))

# encoding for Arabic
set_utf8_locale()

# load environment
env <- new.env()
source(here::here(".env"), local = env)

# directories
if (dir.exists(env$wd)) {
  setwd(env$wd)
} else {
  stop("Working directory does not exist.")
}

out_dir <- file.path(getwd(), "out", "deterministic", "data", "sites")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#---- download raw data ----#
zitemanager_base_url <- "https://app.zitemanager.org/api/v2/reports-file/"

required_env_vars <- c(
  "zitemanager_site_masterlist_report_id",
  "zitemanager_site_masterlist_key",
  "zitemanager_site_polygons_report_id",
  "zitemanager_site_polygons_key"
)

missing_env_vars <- required_env_vars[
  !nzchar(unlist(mget(
    required_env_vars,
    envir = env,
    ifnotfound = list("")
  )))
]

if (length(missing_env_vars) > 0) {
  stop(
    "Missing required .env values: ",
    paste(missing_env_vars, collapse = ", ")
  )
}

site_masterlist <- download_report_json_csv(
  url = paste0(
    zitemanager_base_url,
    "?report_id=",
    env$zitemanager_site_masterlist_report_id,
    "&key=",
    env$zitemanager_site_masterlist_key
  ),
  destfile = file.path(out_dir, "site_masterlist.csv")
)

site_polygons <- download_report_json_csv(
  url = paste0(
    zitemanager_base_url,
    "?report_id=",
    env$zitemanager_site_polygons_report_id,
    "&key=",
    env$zitemanager_site_polygons_key
  ),
  destfile = file.path(out_dir, "site_polygons.csv")
)


#---- clean active site records ----#
site_masterlist_clean <- clean_site_masterlist(
  site_masterlist = site_masterlist,
  output_file = file.path(out_dir, "site_masterlist_clean.csv")
)
site_points <- st_as_sf(
  x = site_masterlist_clean,
  coords = c("longitude", "latitude"),
  crs = 4326,
  remove = FALSE
)
st_write(
  obj = site_points,
  dsn = file.path(out_dir, "site_masterlist_clean.gpkg"),
  append = NA,
  delete_layer = overwrite
)

#---- repair site polygons ----#
site_areas <- prepare_site_polygons(
  report = site_polygons,
  output_file = file.path(out_dir, "site_polygons.gpkg"),
  overwrite = overwrite
)
write.csv(
  x = site_areas$summary,
  file = file.path(out_dir, "site_polygon_quality.csv"),
  row.names = FALSE
)

# Join active polygons to the cleaned site records by source identifier.
active_areas <- site_areas$polygons |>
  filter(Site.Information.Site.Status == "Active") |>
  select(Site.ID, geometry)
site_masterlist_with_polygons <- site_masterlist_clean |>
  left_join(active_areas, by = c("site_id" = "Site.ID"), relationship = "many-to-one") |>
  st_as_sf()
message("Active records without a polygon: ",
        sum(!site_masterlist_clean$site_id %in% active_areas$Site.ID))

st_write(
  obj = site_masterlist_with_polygons,
  dsn = file.path(out_dir, "site_masterlist_with_polygons.gpkg"),
  append = NA,
  delete_layer = overwrite
)
