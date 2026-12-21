prepare_telecoms <- function(input_file, output_file = NULL, provider_files = NULL) {
  telecoms <- read.csv(input_file)
  # cleanup telecoms data
  telecoms <- telecoms |>
    mutate(
      provider = case_when(
        provider == "P1" ~ 1,
        provider == "P2" ~ 2
      ),
      date = parse_input_date(date)
    ) %>%
    filter(latitude < 31.6 & longitude < 34.57) # select inside Gaza

  prepare_provider <- function(provider_id) {
    records <- filter(telecoms, provider == provider_id)
    towers <- records |>
      distinct(latitude, longitude, .keep_all = TRUE) |>
      arrange(site_name) |>
      transmute(tower_id = row_number(), longitude, latitude)

    records |>
      left_join(towers, by = c("longitude", "latitude")) |>
      rename(subscribers = number_of_subscriptions) |>
      arrange(date, tower_id) |>
      select(provider, tower_id, longitude, latitude, date, subscribers)
  }

  result <- bind_rows(prepare_provider(1), prepare_provider(2))
  if (!is.null(output_file)) {
    write.csv(x = result, file = output_file, row.names = FALSE)
  }
  if (!is.null(provider_files)) {
    stopifnot(length(provider_files) == 2L)
    for (id in 1:2) {
      write.csv(
        x = filter(result, provider == id),
        file = provider_files[[id]],
        row.names = FALSE
      )
    }
  }
  result
}

# Build the shared raster template from the governorate extent.
make_master_grid <- function(input_file, cell_size = 100, output_file = NULL, overwrite = FALSE,
                             grid_version = "exact-100m-v1") {
  grid_version <- match.arg(grid_version, c("historical", "exact-100m-v1"))
  boundary <- st_read(dsn = input_file, quiet = TRUE)
  if (grid_version == "exact-100m-v1") {
    if (cell_size != 100) stop("exact-100m-v1 requires 100 m cells.")
    boundary <- st_transform(boundary, 32636)
    bounds <- ext(boundary)
    template <- rast(
      xmin = floor(xmin(bounds) / cell_size) * cell_size,
      xmax = ceiling(xmax(bounds) / cell_size) * cell_size,
      ymin = floor(ymin(bounds) / cell_size) * cell_size,
      ymax = ceiling(ymax(bounds) / cell_size) * cell_size,
      resolution = cell_size,
      crs = "EPSG:32636"
    )
  } else {
    template <- rast(ext(boundary), resolution = cell_size, crs = st_crs(boundary)$wkt)
  }
  boundary$AOI <- 1
  grid <- rasterize(x = vect(boundary), y = template, field = "AOI")
  names(grid) <- "mastergrid"
  if (!is.null(output_file)) {
    writeRaster(x = grid, filename = output_file, overwrite = overwrite)
  }
  grid
}

# Return one boundary layer and the raster that indexes its features.
prepare_admin_layer <- function(input_file, code_column, mastergrid, output_stem = NULL,
                                compact_ids = FALSE, target_crs = NULL, aoi = FALSE, overwrite = FALSE) {
  boundary <- st_read(dsn = input_file, quiet = TRUE)
  if (!is.null(target_crs)) {
    boundary <- st_transform(x = boundary, crs = target_crs)
  }
  if (aoi) {
    boundary$AOI <- 1
  }
  boundary <- boundary |>
    arrange(.data[[code_column]]) |>
    mutate(id = row_number())
  grid <- rasterize(x = vect(boundary), y = mastergrid, field = "id")

  if (compact_ids) {
    represented <- boundary$id %in% values(grid)
    if (!all(represented)) {
      boundary$id_old <- boundary$id
      boundary$id <- match(boundary$id_old, boundary$id_old[represented])
      grid <- rasterize(x = vect(boundary), y = mastergrid, field = "id")
    }
  }

  if (!is.null(output_stem)) {
    writeRaster(x = grid, filename = paste0(output_stem, "_grid.tif"),
                overwrite = overwrite)
    st_write(obj = boundary, dsn = paste0(output_stem, "_geo.gpkg"), append = NA,
             delete_layer = overwrite)
    write.csv(
      x = st_drop_geometry(boundary),
      file = paste0(output_stem, "_geo.csv"),
      row.names = FALSE
    )
  }
  list(boundary = boundary, grid = grid)
}

# Rasterize evacuation blocks using the identifiers in the orders table.
prepare_evacuation_blocks <- function(input_file, mastergrid, output_file = NULL,
                                      overwrite = FALSE) {
  blocks <- vect(st_read(dsn = input_file, quiet = TRUE))
  blocks$COD_mod <- suppressWarnings(as.numeric(as.character(blocks$Name)))
  if (anyNA(blocks$COD_mod)) {
    stop("Evacuation blocks must have numeric identifiers in the Name field.")
  }
  blocks <- project(blocks, mastergrid)
  grid <- rasterize(x = blocks, y = mastergrid, field = "COD_mod")
  if (!is.null(output_file)) {
    writeRaster(x = grid, filename = output_file, overwrite = overwrite)
  }
  grid
}

prepare_evacuation_grids <- function(input_files, mastergrid, output_files = NULL, overwrite = FALSE) {
  if (!length(input_files) || is.null(names(input_files)) ||
      any(!nzchar(names(input_files))) || anyDuplicated(names(input_files))) {
    stop("Supply evacuation buffer files named by unique dates.")
  }
  if (!is.null(output_files) && !identical(names(input_files), names(output_files))) {
    stop("Evacuation output files must have the same date names as input files.")
  }
  evac_buffers <- lapply(input_files, function(path) {
    st_zm(st_read(path, quiet = TRUE), drop = TRUE, what = "ZM")
  })
  grids <- vector("list", length(evac_buffers))
  names(grids) <- names(evac_buffers)
  for (d in names(evac_buffers)) {
    evac_buffer_geo <- evac_buffers[[d]] |>
      st_transform(st_crs(mastergrid)) |>
      st_make_valid()

    if (any(st_is_empty(evac_buffer_geo))) {
      stop("Evacuation buffer contains empty geometry for date: ", d)
    }
    if (any(!st_is_valid(evac_buffer_geo))) {
      stop("Evacuation buffer contains invalid geometry for date: ", d)
    }

    evac_buffer_vect <- vect(evac_buffer_geo)

    evac_buffer_vect$id <- 1

    evac_buffer_grid <- rasterize(evac_buffer_vect, mastergrid, field = "id")
    grids[[d]] <- evac_buffer_grid
    if (!is.null(output_files)) {
      writeRaster(evac_buffer_grid, output_files[[d]], overwrite = overwrite)
    }
  }

  grids
}

prepare_housing_grids <- function(damage_file, damage_layer, mastergrid,
                                  housing_file = NULL, housing_prop_file = NULL,
                                  damage_grid_file = NULL, overwrite = FALSE) {
  bldg_damage <- st_read(damage_file, layer = damage_layer, quiet = TRUE)
  #---- building damage ----#

  # undamaged housing units
  bldg_damage <- bldg_damage %>%
    mutate(
      HU_undamaged_14 = HU_tot - HU_damaged_14,
      HU_undamaged_prop_14 = HU_undamaged_14 / HU_tot
    )

  housing <- rasterize(
    x = vect(bldg_damage) %>% project(mastergrid),
    y = mastergrid,
    field = "HU_undamaged_14",
    fun = sum,
    na.rm = TRUE
  )
  names(housing) <- "housing"

  housing_prop <- rasterize(
    x = vect(bldg_damage) %>% project(mastergrid),
    y = mastergrid,
    field = "HU_undamaged_prop_14",
    fun = mean,
    na.rm = TRUE
  )
  names(housing_prop) <- "housing_proportion_undamaged"

  # proportion destroyed or severely damaged buildings
  bldg_damage <- bldg_damage %>%
    mutate(
      destroyed_or_severely_damaged_14 = ifelse(
        Main_Damage_Site_Class_14 %in% 1:2,
        1,
        0
      )
    )

  bldg_destroyed <- rasterize(
    x = vect(bldg_damage) %>% project(mastergrid),
    y = mastergrid,
    field = "destroyed_or_severely_damaged_14",
    fun = mean,
    na.rm = TRUE
  )
  names(bldg_destroyed) <- "bldg_destroyed"

  result <- list(housing = housing, housing_prop = housing_prop,
                 bldg_destroyed = bldg_destroyed)
  if (!is.null(housing_file)) {
    writeRaster(x = housing, filename = housing_file, overwrite = overwrite)
  }
  if (!is.null(housing_prop_file)) {
    writeRaster(x = housing_prop, filename = housing_prop_file, overwrite = overwrite)
  }
  if (!is.null(damage_grid_file)) {
    writeRaster(x = bldg_destroyed, filename = damage_grid_file, overwrite = overwrite)
  }
  result
}

prepare_tent_grid <- function(input_file, mastergrid, output_file = NULL, overwrite = FALSE) {
  tent_pnts <- st_read(input_file, quiet = TRUE)
  tent_vect <- tent_pnts %>%
    filter(!sf::st_is_empty(.)) %>%
    mutate(count = 1) %>%
    vect() %>%
    project(mastergrid)

  tents <- terra::rasterize(
    x = tent_vect,
    y = mastergrid,
    field = "count",
    fun = sum
  )

  if (!is.null(output_file)) {
    writeRaster(tents, output_file, overwrite = overwrite)
  }
  tents
}

# Keep historical cell alignment and find cells that contain approved coastal tents.
coastal_tent_cells <- function(tent_file, mastergrid) {
  tents <- st_read(dsn = tent_file, quiet = TRUE)
  tents <- tents[!st_is_empty(tents), ]
  if (!nrow(tents) || !all(st_geometry_type(tents) == "POINT")) {
    stop("The coastal tent input must contain non-empty points.")
  }
  tents <- st_transform(tents, st_crs(crs(mastergrid)))
  grid <- terra::extend(mastergrid, ext(vect(tents)), snap = "out")
  cells <- sort(unique(cellFromXY(grid, st_coordinates(tents)[, 1:2])))
  if (anyNA(cells)) stop("Could not locate every coastal tent on the extended grid.")
  list(grid = grid, cells = cells)
}

# Assign added cells to the closest neighbourhood, using code order to break ties.
assign_coastal_neighbourhoods <- function(grid, cells, neighbourhoods) {
  if (!length(cells)) {
    return(data.frame(id = integer(), distance_m = numeric(), tie = logical()))
  }
  eligible <- neighbourhoods[!is.na(neighbourhoods$id), ]
  eligible <- eligible[order(eligible$PCODE_Neig), ]
  centres <- st_as_sf(as.data.frame(xyFromCell(grid, cells)),
                      coords = c("x", "y"), crs = st_crs(crs(grid)))
  eligible <- st_make_valid(st_transform(eligible, st_crs(centres)))
  distances <- as.matrix(st_distance(centres, eligible))
  closest <- max.col(-distances, ties.method = "first")
  distance <- distances[cbind(seq_along(closest), closest)]
  data.frame(
    id = eligible$id[closest],
    distance_m = distance,
    tie = rowSums(distances == distance) > 1L
  )
}

# Retain the old IDs and add a nonoverlapping extension to each area's geometry.
extend_admin_layer <- function(admin, grid, cells, ids, footprint_cells, output_stem,
                               overwrite = FALSE) {
  zones <- terra::extend(admin$grid, grid)
  if (length(cells)) zones[cells] <- ids
  boundary <- st_make_valid(st_transform(admin$boundary, st_crs(crs(grid))))
  if (length(footprint_cells)) {
    shape_grid <- rast(grid)
    shape_grid[footprint_cells] <- values(zones, mat = FALSE)[footprint_cells]
    names(shape_grid) <- "id"
    extensions <- st_as_sf(as.polygons(shape_grid, aggregate = TRUE))
    official <- st_union(st_geometry(boundary))
    for (i in seq_len(nrow(extensions))) {
      row <- match(extensions$id[i], boundary$id)
      if (is.na(row)) stop("Coastal extension has no matching administrative ID.")
      addition <- st_difference(st_geometry(extensions)[i], official)
      st_geometry(boundary)[row] <- st_union(st_geometry(boundary)[row], addition)
    }
  }
  write_admin_layer(boundary, zones, output_stem, overwrite)
  list(boundary = boundary, grid = zones)
}

write_admin_layer <- function(boundary, grid, output_stem, overwrite = FALSE) {
  boundary <- st_make_valid(st_transform(boundary, 4326))
  if (any(st_is_empty(boundary)) || any(!st_is_valid(boundary))) {
    stop("Prepared administrative boundary contains empty or invalid geometry.")
  }
  writeRaster(x = grid, filename = paste0(output_stem, "_grid.tif"), overwrite = overwrite)
  st_write(obj = boundary, dsn = paste0(output_stem, "_geo.gpkg"), append = NA,
           delete_layer = overwrite)
  write.csv(x = st_drop_geometry(boundary), file = paste0(output_stem, "_geo.csv"),
            row.names = FALSE)
}

# Compare each linked observation with prior dates from the same provider.
assess_telecom_inputs <- function(input_file, date_link_file, reference_date,
                                  governorate_file, baseline_dates = 3L,
                                  drop_threshold = 0.20,
                                  active_providers = c("P1", "P2")) {
  if (baseline_dates < 1 || drop_threshold <= 0 || drop_threshold >= 1) {
    stop("Use at least one telecom baseline date and a drop threshold between zero and one.")
  }
  raw <- read.csv(input_file)
  required <- c("provider", "date", "latitude", "longitude", "number_of_subscriptions")
  if (!all(required %in% names(raw))) stop("The telecom export is missing required columns.")
  raw$date <- parse_input_date(raw$date)
  links <- read.csv(date_link_file)
  linked <- links[parse_input_date(links$date) == as.Date(reference_date), ]
  if (nrow(linked) != 1L || !all(c("provider1", "provider2") %in% names(linked))) {
    stop("Expected one complete telecom date link for ", reference_date, ".")
  }
  boundaries <- st_transform(st_read(governorate_file, quiet = TRUE), 4326)
  summaries <- lapply(active_providers, function(provider) {
    column <- if (provider == "P1") "provider1" else "provider2"
    date <- parse_input_date(linked[[column]], allow_missing = TRUE)
    if (is.na(date)) {
      stop("No linked observation for selected provider ", provider, " on ", reference_date, ".")
    }
    feed <- raw[which(raw$provider == provider), ]
    dates <- sort(unique(feed$date[feed$date < date]), decreasing = TRUE)
    prior <- head(dates, baseline_dates)
    feed <- feed[feed$date %in% c(date, prior), ]

    # Match the model's source filter, but flag invalid coordinates before dropping rows.
    valid_xy <- is.finite(feed$latitude) & is.finite(feed$longitude) &
      abs(feed$latitude) <= 90 & abs(feed$longitude) <= 180
    eligible <- valid_xy & feed$latitude < 31.6 & feed$longitude < 34.57
    valid_count <- is.finite(feed$number_of_subscriptions) & feed$number_of_subscriptions >= 0
    duplicate <- rep(FALSE, nrow(feed))
    duplicate[eligible] <- duplicated(feed[eligible, c("date", "latitude", "longitude")])
    current <- feed$date == date
    issues <- c(
      missing_records = as.integer(!any(current & eligible)),
      invalid_coordinates = sum(current & !valid_xy),
      invalid_counts = sum(current & eligible & !valid_count),
      duplicate_locations = sum(current & duplicate),
      no_positive_subscribers = as.integer(!any(
        current & eligible & valid_count & feed$number_of_subscriptions > 0
      ))
    )

    # An invalid prior observation cannot establish a reliable baseline.
    bad_dates <- unique(feed$date[!valid_xy | (eligible & !valid_count) | duplicate])
    usable_prior <- prior[!prior %in% bad_dates]
    clean <- feed[eligible & valid_count & !duplicate, ]
    clean$tower <- paste(clean$longitude, clean$latitude)
    clean$region <- rep("unassigned", nrow(clean))
    if (nrow(clean)) {
      points <- st_as_sf(clean, coords = c("longitude", "latitude"), crs = 4326)
      hits <- st_intersects(points, boundaries)
      region <- vapply(hits, function(hit) {
        if (length(hit) == 1L) as.character(boundaries$PCODE[hit]) else "unassigned"
      }, character(1))
      clean$region <- region
    }
    count <- function(x) c(towers = length(unique(x$tower)),
                           subscribers = sum(x$number_of_subscriptions))
    regions <- c("all", sort(unique(c(as.character(boundaries$PCODE), "unassigned"))))
    bind_rows(lapply(regions, function(region) {
      rows <- if (region == "all") clean else clean[clean$region == region, ]
      now <- rows[rows$date == date, ]
      stats <- count(now)
      previous_date <- if (length(prior)) prior[1] else as.Date(NA)
      previous_ok <- length(prior) > 0L && previous_date %in% usable_prior
      previous <- rows[which(previous_ok & rows$date == previous_date), ]
      previous_stats <- if (previous_ok) count(previous) else c(towers = NA, subscribers = NA)
      baseline <- if (length(usable_prior)) {
        apply(vapply(seq_along(usable_prior), function(j) {
          count(rows[rows$date == usable_prior[j], ])
        }, numeric(2)), 1, median)
      } else c(towers = NA, subscribers = NA)
      flagged <- any(stats < (1 - drop_threshold) * previous_stats |
                       stats < (1 - drop_threshold) * baseline, na.rm = TRUE)
      matched <- intersect(now$tower, previous$tower)

      data.frame(
        provider = provider, observation_date = date, region = region,
        towers = unname(stats["towers"]), subscribers = unname(stats["subscribers"]),
        previous_date = previous_date, previous_usable = previous_ok,
        previous_towers = unname(previous_stats["towers"]),
        previous_subscribers = unname(previous_stats["subscribers"]),
        lost_towers = if (previous_ok) length(setdiff(previous$tower, now$tower)) else NA,
        new_towers = if (previous_ok) length(setdiff(now$tower, previous$tower)) else NA,
        matched_tower_subscriber_change = if (length(matched)) {
          sum(now$number_of_subscriptions[now$tower %in% matched]) -
            sum(previous$number_of_subscriptions[previous$tower %in% matched])
        } else NA_real_,
        usable_baseline_dates = paste(usable_prior, collapse = ";"),
        baseline_towers = unname(baseline["towers"]),
        baseline_subscribers = unname(baseline["subscribers"]),
        drop_threshold = drop_threshold, drop_flag = flagged,
        missing_records = issues["missing_records"],
        invalid_coordinates = issues["invalid_coordinates"],
        invalid_counts = issues["invalid_counts"],
        duplicate_locations = issues["duplicate_locations"],
        no_positive_subscribers = issues["no_positive_subscribers"],
        checks_passed = !any(issues > 0)
      )
    }))
  })
  bind_rows(summaries) |> mutate(reference_date = as.Date(reference_date), .before = 1)
}
