# Create an exploratory QGIS project for the SMC site comparison.

rm(list = ls())
gc()

reference_date <- "2026-10-12"

library(sf)
library(terra)
library(xml2)

env <- new.env()
source(here::here(".env"), local = env)

dir.create(env$wd, showWarnings = FALSE, recursive = TRUE)
setwd(env$wd)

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

comparison_layer <- paste0(
  "12GHC_BLDA_population_comparison_",
  reference_date
)
comparison_gpkg <- file.path(
  comparison_dir,
  paste0(comparison_layer, ".gpkg")
)
comparison_csv <- file.path(
  comparison_dir,
  paste0(comparison_layer, ".csv")
)
feature_gpkg <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_feature_population_", reference_date, ".gpkg")
)
population_grid_file <- file.path(
  results_dir,
  "supplementary_data",
  paste0("pop_grid_", reference_date, ".tif")
)
project_name <- paste0("SMC_population_comparison_", reference_date)
project_qgz <- file.path(comparison_dir, paste0(project_name, ".qgz"))

required_files <- c(
  comparison_gpkg,
  comparison_csv,
  feature_gpkg,
  population_grid_file
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "Required QGIS-project inputs do not exist: ",
    paste(missing_files, collapse = ", ")
  )
}
if (Sys.which("zip") == "") {
  stop("The system zip utility is required to create a .qgz project.")
}

comparison <- st_read(
  comparison_gpkg,
  layer = comparison_layer,
  quiet = TRUE
)
tents <- st_read(feature_gpkg, layer = "tents", quiet = TRUE)
buildings <- st_read(feature_gpkg, layer = "buildings", quiet = TRUE)
population_grid <- rast(population_grid_file)

if (st_crs(comparison)$epsg != 32636 ||
    st_crs(tents)$epsg != 32636 ||
    st_crs(buildings)$epsg != 32636 ||
    crs(population_grid, describe = TRUE)$code[[1]] != "32636") {
  stop("All projected map layers must use EPSG:32636.")
}

required_comparison_fields <- c(
  "site_code",
  "site_name",
  "smc_population",
  "model_population",
  "population_difference",
  "absolute_percent_error",
  "longitude",
  "latitude",
  "site_point_inside"
)
missing_comparison_fields <- setdiff(
  required_comparison_fields,
  names(comparison)
)
if (length(missing_comparison_fields) > 0) {
  stop(
    "The comparison layer is missing required fields: ",
    paste(missing_comparison_fields, collapse = ", ")
  )
}
if (!"model_population" %in% names(tents) ||
    !"model_population" %in% names(buildings)) {
  stop("Tent and building layers must contain model_population.")
}

xml_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  gsub("'", "&apos;", x, fixed = TRUE)
}

format_number_xml <- function(x) {
  format(x, scientific = FALSE, trim = TRUE, digits = 15)
}

srs_xml <- function(epsg, description, acronym, wkt) {
  paste0(
    "<srs><spatialrefsys>",
    "<wkt>", xml_escape(wkt), "</wkt>",
    "<proj4></proj4>",
    "<srsid>0</srsid>",
    "<srid>", epsg, "</srid>",
    "<authid>EPSG:", epsg, "</authid>",
    "<description>", xml_escape(description), "</description>",
    "<projectionacronym>", acronym, "</projectionacronym>",
    "<ellipsoidacronym>EPSG:7030</ellipsoidacronym>",
    "<geographicflag>false</geographicflag>",
    "</spatialrefsys></srs>"
  )
}

extent_xml <- function(bounds) {
  paste0(
    "<extent>",
    "<xmin>", format_number_xml(bounds[["xmin"]]), "</xmin>",
    "<ymin>", format_number_xml(bounds[["ymin"]]), "</ymin>",
    "<xmax>", format_number_xml(bounds[["xmax"]]), "</xmax>",
    "<ymax>", format_number_xml(bounds[["ymax"]]), "</ymax>",
    "</extent>"
  )
}

fill_symbol_xml <- function(index, color, outline = "90,90,90,220") {
  paste0(
    '<symbol alpha="1" clip_to_extent="1" force_rhr="0" ',
    'is_animated="0" name="', index, '" type="fill">',
    '<layer class="SimpleFill" enabled="1" locked="0" pass="0">',
    '<Option type="Map">',
    '<Option name="color" type="QString" value="', color, '"/>',
    '<Option name="outline_color" type="QString" value="', outline, '"/>',
    '<Option name="outline_style" type="QString" value="solid"/>',
    '<Option name="outline_width" type="QString" value="0.25"/>',
    '<Option name="outline_width_unit" type="QString" value="MM"/>',
    '<Option name="style" type="QString" value="solid"/>',
    '</Option></layer></symbol>'
  )
}

marker_symbol_xml <- function(index, color, size, outline = "40,40,40,255") {
  paste0(
    '<symbol alpha="1" clip_to_extent="1" force_rhr="0" ',
    'is_animated="0" name="', index, '" type="marker">',
    '<layer class="SimpleMarker" enabled="1" locked="0" pass="0">',
    '<Option type="Map">',
    '<Option name="color" type="QString" value="', color, '"/>',
    '<Option name="name" type="QString" value="circle"/>',
    '<Option name="outline_color" type="QString" value="', outline, '"/>',
    '<Option name="outline_style" type="QString" value="solid"/>',
    '<Option name="outline_width" type="QString" value="0.3"/>',
    '<Option name="outline_width_unit" type="QString" value="MM"/>',
    '<Option name="size" type="QString" value="', size, '"/>',
    '<Option name="size_unit" type="QString" value="MM"/>',
    '</Option></layer></symbol>'
  )
}

single_fill_renderer <- function(
    color,
    outline = "90,90,90,220",
    opacity = 1) {
  paste0(
    '<renderer-v2 enableorderby="0" forceraster="0" ',
    'symbollevels="0" type="singleSymbol">',
    '<symbols>', fill_symbol_xml("0", color, outline), '</symbols>',
    '</renderer-v2>',
    '<layerOpacity>', opacity, '</layerOpacity>'
  )
}

single_marker_renderer <- function(color, size, outline = "40,40,40,255") {
  paste0(
    '<renderer-v2 enableorderby="0" forceraster="0" ',
    'symbollevels="0" type="singleSymbol">',
    '<symbols>', marker_symbol_xml("0", color, size, outline), '</symbols>',
    '</renderer-v2><layerOpacity>1</layerOpacity>'
  )
}

comparison_renderer <- paste0(
  '<renderer-v2 attr="population_difference" enableorderby="0" ',
  'forceraster="0" graduatedMethod="GraduatedColor" ',
  'symbollevels="0" type="graduatedSymbol">',
  '<ranges>',
  '<range label="Model lower by more than 500" lower="-1000000000" ',
  'upper="-500" symbol="0" render="true"/>',
  '<range label="Model lower by 250 to 500" lower="-500" ',
  'upper="-250" symbol="1" render="true"/>',
  '<range label="Model lower by 100 to 250" lower="-250" ',
  'upper="-100" symbol="2" render="true"/>',
  '<range label="Within 100 people" lower="-100" ',
  'upper="100" symbol="3" render="true"/>',
  '<range label="Model higher by 100 to 250" lower="100" ',
  'upper="250" symbol="4" render="true"/>',
  '<range label="Model higher by 250 to 500" lower="250" ',
  'upper="500" symbol="5" render="true"/>',
  '<range label="Model higher by more than 500" lower="500" ',
  'upper="1000000000" symbol="6" render="true"/>',
  '</ranges><symbols>',
  fill_symbol_xml("0", "178,24,43,190"),
  fill_symbol_xml("1", "214,96,77,190"),
  fill_symbol_xml("2", "244,165,130,190"),
  fill_symbol_xml("3", "245,245,245,160"),
  fill_symbol_xml("4", "146,197,222,190"),
  fill_symbol_xml("5", "67,147,195,190"),
  fill_symbol_xml("6", "33,102,172,190"),
  '</symbols></renderer-v2><layerOpacity>0.82</layerOpacity>'
)

point_renderer <- paste0(
  '<renderer-v2 attr="site_point_inside" enableorderby="0" ',
  'forceraster="0" symbollevels="0" type="categorizedSymbol">',
  '<categories>',
  '<category label="Point inside polygon" render="true" ',
  'symbol="0" value="TRUE" type="string"/>',
  '<category label="Point outside polygon" render="true" ',
  'symbol="1" value="FALSE" type="string"/>',
  '</categories><symbols>',
  marker_symbol_xml("0", "49,163,84,255", "2.4", "255,255,255,255"),
  marker_symbol_xml("1", "215,25,28,255", "3.2", "255,255,255,255"),
  '</symbols></renderer-v2><layerOpacity>1</layerOpacity>'
)

tent_renderer <- paste0(
  '<renderer-v2 attr="model_population" enableorderby="0" ',
  'forceraster="0" graduatedMethod="GraduatedSize" ',
  'symbollevels="0" type="graduatedSymbol">',
  '<ranges>',
  '<range label="Up to 10" lower="0" upper="10" symbol="0" render="true"/>',
  '<range label="10 to 25" lower="10" upper="25" symbol="1" render="true"/>',
  '<range label="More than 25" lower="25" upper="1000000000" ',
  'symbol="2" render="true"/>',
  '</ranges><symbols>',
  marker_symbol_xml("0", "44,123,182,210", "1.2", "255,255,255,255"),
  marker_symbol_xml("1", "44,123,182,220", "2", "255,255,255,255"),
  marker_symbol_xml("2", "44,123,182,235", "3", "255,255,255,255"),
  '</symbols></renderer-v2><layerOpacity>0.9</layerOpacity>'
)

building_renderer <- single_fill_renderer(
  "255,190,80,155",
  "140,90,20,220",
  0.8
)

discrepancy_renderer <- single_fill_renderer(
  "255,255,255,0",
  "20,20,20,255",
  1
)

label_expression <- paste0(
  "concat(\"site_name\", '\\nSMC ', ",
  "format_number(\"smc_population\", 0), ' | Model ', ",
  "format_number(\"model_population\", 0))"
)
labeling_xml <- paste0(
  '<labeling type="simple"><settings>',
  '<text-style fieldName="', xml_escape(label_expression), '" ',
  'fontFamily="Noto Sans" fontSize="8" fontSizeUnit="Point" ',
  'isExpression="1" namedStyle="Regular" textColor="30,30,30,255">',
  '<text-buffer bufferColor="255,255,255,230" bufferDraw="1" ',
  'bufferSize="1" bufferSizeUnits="MM"/>',
  '</text-style>',
  '<placement placement="1" dist="1.5" distUnits="MM" ',
  'overlapHandling="0" priority="8"/>',
  '<rendering drawLabels="1" obstacle="1" scaleVisibility="0"/>',
  '</settings></labeling>'
)

utm_crs <- st_crs(32636)
wgs84_crs <- st_crs(4326)
utm_srs <- srs_xml(
  32636,
  "WGS 84 / UTM zone 36N",
  "utm",
  utm_crs$wkt
)
wgs84_srs <- srs_xml(4326, "WGS 84", "longlat", wgs84_crs$wkt)

project_bounds <- st_bbox(comparison)
project_bounds[c("xmin", "ymin")] <-
  project_bounds[c("xmin", "ymin")] - 150
project_bounds[c("xmax", "ymax")] <-
  project_bounds[c("xmax", "ymax")] + 150
raster_bounds <- c(
  xmin = xmin(population_grid),
  ymin = ymin(population_grid),
  xmax = xmax(population_grid),
  ymax = ymax(population_grid)
)
point_bounds <- st_bbox(st_transform(comparison, 4326))

comparison_source <- paste0(
  comparison_gpkg,
  "|layername=",
  comparison_layer
)
tent_source <- paste0(feature_gpkg, "|layername=tents")
building_source <- paste0(feature_gpkg, "|layername=buildings")
point_source <- paste0(
  "file:///",
  sub("^/", "", comparison_csv),
  "?type=csv&delimiter=,&detectTypes=yes&xField=longitude&yField=latitude",
  "&crs=EPSG:4326&spatialIndex=no&subsetIndex=no&watchFile=no"
)

layer_ids <- c(
  discrepancy = "large_discrepancies_20261012",
  points = "reported_site_points_20261012",
  tents = "allocated_tents_20261012",
  buildings = "allocated_buildings_20261012",
  comparison = "smc_model_difference_20261012",
  raster = "population_grid_20261012"
)

vector_layer_xml <- function(
    id,
    name,
    source,
    provider,
    geometry,
    bounds,
    srs,
    renderer,
    subset = "",
    labeling = "") {
  paste0(
    '<maplayer autoRefreshEnabled="0" hasScaleBasedVisibilityFlag="0" ',
    'maxScale="0" minScale="100000000" refreshOnNotifyEnabled="0" ',
    'type="vector" geometry="', geometry, '">',
    extent_xml(bounds),
    '<id>', id, '</id>',
    '<datasource>', xml_escape(source), '</datasource>',
    '<layername>', xml_escape(name), '</layername>',
    srs,
    '<provider encoding="UTF-8">', provider, '</provider>',
    '<subsetString>', xml_escape(subset), '</subsetString>',
    renderer,
    labeling,
    '<customproperties/>',
    '<blendMode>0</blendMode><featureBlendMode>0</featureBlendMode>',
    '</maplayer>'
  )
}

raster_quantiles <- as.numeric(global(
  population_grid,
  quantile,
  probs = c(0, 0.5, 0.75, 0.9, 0.97, 0.99, 1),
  na.rm = TRUE
)[1, ])
raster_colors <- c(
  "255,255,204,0",
  "255,237,160,190",
  "254,217,118,205",
  "254,178,76,215",
  "253,141,60,225",
  "240,59,32,235",
  "128,0,38,245"
)
raster_items <- paste0(
  '<item alpha="', sub(".*,", "", raster_colors),
  '" color="#', c("ffffcc", "ffeda0", "fed976", "feb24c", "fd8d3c", "f03b20", "800026"),
  '" label="', round(raster_quantiles, 1),
  '" value="', format_number_xml(raster_quantiles), '"/>',
  collapse = ""
)
raster_layer_xml <- paste0(
  '<maplayer autoRefreshEnabled="0" hasScaleBasedVisibilityFlag="0" ',
  'maxScale="0" minScale="100000000" type="raster">',
  extent_xml(raster_bounds),
  '<id>', layer_ids[["raster"]], '</id>',
  '<datasource>', xml_escape(population_grid_file), '</datasource>',
  '<layername>Population grid ', reference_date, '</layername>',
  utm_srs,
  '<provider>gdal</provider>',
  '<pipe><provider><resampling enabled="false" maxOversampling="2" ',
  'zoomedInResamplingMethod="nearestNeighbour" ',
  'zoomedOutResamplingMethod="nearestNeighbour"/></provider>',
  '<rasterrenderer alphaBand="-1" band="1" classificationMax="',
  format_number_xml(max(raster_quantiles)),
  '" classificationMin="', format_number_xml(min(raster_quantiles)),
  '" nodataColor="" opacity="0.58" type="singlebandpseudocolor">',
  '<rastershader><colorrampshader classificationMode="1" ',
  'clip="0" colorRampType="INTERPOLATED" labelPrecision="1">',
  raster_items,
  '</colorrampshader></rastershader></rasterrenderer>',
  '<brightnesscontrast brightness="0" contrast="0" gamma="1"/>',
  '<huesaturation colorizeGreen="128" colorizeBlue="128" ',
  'colorizeOn="0" colorizeRed="255" colorizeStrength="100" ',
  'grayscaleMode="0" saturation="0"/>',
  '<rasterresampler maxOversampling="2"/>',
  '</pipe><blendMode>0</blendMode></maplayer>'
)

project_layers <- c(
  vector_layer_xml(
    layer_ids[["discrepancy"]],
    "Large discrepancies (at least 50% error)",
    comparison_source,
    "ogr",
    "Polygon",
    project_bounds,
    utm_srs,
    discrepancy_renderer,
    '"absolute_percent_error" >= 50',
    labeling_xml
  ),
  vector_layer_xml(
    layer_ids[["points"]],
    "Reported site points",
    point_source,
    "delimitedtext",
    "Point",
    point_bounds,
    wgs84_srs,
    point_renderer
  ),
  vector_layer_xml(
    layer_ids[["tents"]],
    "Tent population allocation",
    tent_source,
    "ogr",
    "Point",
    project_bounds,
    utm_srs,
    tent_renderer
  ),
  vector_layer_xml(
    layer_ids[["buildings"]],
    "Building population allocation",
    building_source,
    "ogr",
    "Polygon",
    project_bounds,
    utm_srs,
    building_renderer
  ),
  vector_layer_xml(
    layer_ids[["comparison"]],
    "Model minus SMC population",
    comparison_source,
    "ogr",
    "Polygon",
    project_bounds,
    utm_srs,
    comparison_renderer
  ),
  raster_layer_xml
)

tree_layer_xml <- function(id, name, source, provider, checked = TRUE) {
  paste0(
    '<layer-tree-layer checked="',
    ifelse(checked, "Qt::Checked", "Qt::Unchecked"),
    '" expanded="1" id="', id, '" name="', xml_escape(name),
    '" providerKey="', provider, '" source="', xml_escape(source),
    '" legend_exp="" patch_size="-1,-1"/>'
  )
}

layer_tree <- paste0(
  '<layer-tree-group checked="Qt::Checked" expanded="1" name="">',
  '<customproperties/>',
  '<layer-tree-group checked="Qt::Checked" expanded="1" ',
  'name="SMC comparison">',
  tree_layer_xml(
    layer_ids[["discrepancy"]],
    "Large discrepancies (at least 50% error)",
    comparison_source,
    "ogr"
  ),
  tree_layer_xml(
    layer_ids[["points"]],
    "Reported site points",
    point_source,
    "delimitedtext"
  ),
  tree_layer_xml(
    layer_ids[["comparison"]],
    "Model minus SMC population",
    comparison_source,
    "ogr"
  ),
  '</layer-tree-group>',
  '<layer-tree-group checked="Qt::Checked" expanded="1" ',
  'name="Exploratory feature allocation">',
  tree_layer_xml(
    layer_ids[["tents"]],
    "Tent population allocation",
    tent_source,
    "ogr"
  ),
  tree_layer_xml(
    layer_ids[["buildings"]],
    "Building population allocation",
    building_source,
    "ogr"
  ),
  '</layer-tree-group>',
  '<layer-tree-group checked="Qt::Checked" expanded="1" name="Model">',
  tree_layer_xml(
    layer_ids[["raster"]],
    paste0("Population grid ", reference_date),
    population_grid_file,
    "gdal"
  ),
  '</layer-tree-group></layer-tree-group>'
)

map_canvas <- paste0(
  '<mapcanvas annotationsVisible="1" name="theMapCanvas">',
  '<units>meters</units>',
  extent_xml(project_bounds),
  '<rotation>0</rotation>',
  '<destinationsrs>',
  gsub("^<srs>|</srs>$", "", utm_srs),
  '</destinationsrs>',
  '<rendermaptile>0</rendermaptile>',
  '</mapcanvas>'
)

project_xml <- paste0(
  '<?xml version="1.0" encoding="UTF-8"?>\n',
  '<!DOCTYPE qgis PUBLIC "http://mrcc.com/qgis.dtd" "SYSTEM">\n',
  '<qgis projectname="', project_name,
  '" version="3.28.15-Firenze" saveUserFull="" saveUser="">',
  '<homePath path="', xml_escape(comparison_dir), '"/>',
  '<title>SMC and model population comparison ', reference_date, '</title>',
  '<autotransaction active="0"/>',
  '<evaluateDefaultValues active="0"/>',
  '<trust active="0"/>',
  '<projectCrs>', gsub("^<srs>|</srs>$", "", utm_srs), '</projectCrs>',
  layer_tree,
  map_canvas,
  '<projectModels/>',
  '<legend updateDrawingOrder="true"/>',
  '<mapViewDocks/>',
  '<mapViewDocks3D/>',
  '<projectlayers>', paste(project_layers, collapse = ""), '</projectlayers>',
  '<layerorder>',
  paste0('<layer id="', unname(layer_ids), '"/>', collapse = ""),
  '</layerorder>',
  '<properties><Paths><Absolute type="bool">true</Absolute></Paths></properties>',
  '<visibility-presets/>',
  '<transformContext/>',
  '<projectMetadata><identifier></identifier><parentidentifier></parentidentifier>',
  '<language></language><type></type><title>SMC population comparison</title>',
  '<abstract>Exploratory comparison of SMC site estimates with the ',
  '2026-10-12 deterministic population grid.</abstract>',
  '<author></author><creation></creation></projectMetadata>',
  '<Annotations/>',
  '<Layouts/>',
  '</qgis>'
)

temporary_project_dir <- tempfile("smc_qgis_project_")
dir.create(temporary_project_dir)
temporary_qgs <- file.path(temporary_project_dir, paste0(project_name, ".qgs"))
writeLines(project_xml, temporary_qgs, useBytes = TRUE)

# Fail before packaging if the generated project is not well-formed XML.
invisible(read_xml(temporary_qgs))

if (file.exists(project_qgz)) {
  unlink(project_qgz)
}
zip_status <- system2(
  "zip",
  c("-j", "-q", project_qgz, temporary_qgs)
)
if (zip_status != 0 || !file.exists(project_qgz)) {
  stop("Could not create QGIS project archive: ", project_qgz)
}

archive_listing <- utils::unzip(project_qgz, list = TRUE)
if (nrow(archive_listing) != 1 ||
    archive_listing$Name[[1]] != basename(temporary_qgs)) {
  stop("The QGIS project archive has unexpected contents.")
}

message("Wrote QGIS project to: ", project_qgz)
message(
  "Project contains six layers: comparison polygons, large-discrepancy ",
  "labels, reported site points, tents, buildings, and the population grid."
)
message(
  "QGIS is not installed in this environment; open the project in QGIS ",
  "on the mapped network drive to complete the visual rendering check."
)
