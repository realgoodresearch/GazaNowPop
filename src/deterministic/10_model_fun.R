# create mask
build_mask <- function(ref_date, evac, evac_grid, evac_buffers, housing_units,
                       mastergrid, output_file = NULL, overwrite = FALSE) {
  if (!compareGeom(evac_grid, mastergrid, stopOnError = FALSE)) {
    stop("The evacuation-block raster does not match the master grid.")
  }
  bldg_mask <- matrix(
    data = housing_units[],
    nrow = nrow(housing_units),
    ncol = ncol(housing_units)
  )
  blocks <- evac |>
    filter(date <= ref_date & date_end >= ref_date) |>
    select(COD_mod) |>
    pull()

  if (length(blocks) == 0) {
    evac_mat <- matrix(1, nrow = nrow(mastergrid), ncol = ncol(mastergrid))
  } else {
    evac_ras <- mastergrid
    evac_ras[mastergrid == 1 & evac_grid %in% blocks] <- 0
    evac_mat <- matrix(
      evac_ras[],
      nrow = nrow(mastergrid),
      ncol = ncol(mastergrid)
    )
  }

  if (is.null(evac_buffers)) {
    buffer_mat <- matrix(
      1,
      nrow = nrow(mastergrid),
      ncol = ncol(mastergrid)
    )
  } else {
    buffer_dates <- as.Date(names(evac_buffers))
    if (anyNA(buffer_dates)) {
      stop("Evacuation-buffer list contains invalid date names.")
    }
    eligible_buffers <- buffer_dates <= as.Date(ref_date)
    if (!any(eligible_buffers)) {
      buffer_mat <- matrix(1, nrow = nrow(mastergrid), ncol = ncol(mastergrid))
    } else {
      buffer_date <- max(buffer_dates[eligible_buffers])
      buffer_ras <- evac_buffers[[format(buffer_date, "%Y-%m-%d")]]
      buffer_ras[buffer_ras == 1] <- 0
      buffer_ras[is.na(buffer_ras) & mastergrid == 1] <- 1
      buffer_mat <- matrix(
        buffer_ras[],
        nrow = nrow(mastergrid),
        ncol = ncol(mastergrid)
      )
    }
  }

  result <- rast(mastergrid)
  values(result) <- as.vector(bldg_mask * evac_mat * buffer_mat)
  result[result == 0] <- NA

  if (!is.null(output_file)) {
    writeRaster(x = result, filename = output_file, overwrite = overwrite)
  }
  result
}


# function to join tower attributes to voronoi polygons of coverage areas
join_towers_to_voronoi <- function(towers, voronoi) {
  # list of which polygon contains each point
  contains_list <- st_within(towers, voronoi)

  # index of polygon for each point
  poly_idx_for_point <- sapply(contains_list, function(x) {
    if (length(x) > 0) x[1] else NA_integer_
  })

  # assign first point if more than one in a polygon
  mapping_df <- data.frame(
    poly_index = poly_idx_for_point,
    tower_index = seq_len(nrow(towers)),
    stringsAsFactors = FALSE
  ) %>%
    filter(!is.na(poly_index))

  # handle polygons that remain unmatched (if any)
  all_poly_idx <- seq_len(length(voronoi))
  matched_poly_idx <- unique(mapping_df$poly_index)
  unmatched_poly_idx <- setdiff(all_poly_idx, matched_poly_idx)

  if (length(unmatched_poly_idx) > 0) {
    # find nearest tower for each unmatched polygon centroid
    poly_centroids <- st_centroid(voronoi[unmatched_poly_idx])
    nearest_tower_idx <- st_nearest_feature(poly_centroids, towers)
    # add to mapping_df
    add_df <- data.frame(
      poly_index = unmatched_poly_idx,
      tower_index = nearest_tower_idx,
      stringsAsFactors = FALSE
    )
    mapping_df <- bind_rows(mapping_df, add_df)
  }

  # create final voronoi sf with tower attributes with one tower per polygon
  mapping_df <- mapping_df %>% group_by(poly_index) %>% slice(1) %>% ungroup()

  # reorder/attach attributes: create an sf of polygons with an index
  vor_sf <- st_as_sf(
    data.frame(poly_index = seq_along(voronoi)),
    geometry = st_sfc(voronoi),
    crs = st_crs(voronoi)
  )

  # join mapping to vor_sf then bring tower attributes across
  voronoi_attr <- vor_sf %>%
    left_join(mapping_df, by = "poly_index") %>%
    left_join(
      st_drop_geometry(towers) %>% mutate(tower_index = row_number()),
      by = "tower_index",
      suffix = c("", "_tower")
    )

  return(voronoi_attr)
}


# intersect tower voronoi polygons and max radius buffers
intersect_voronoi_buffer <- function(voronois, buffers) {
  # ensure same CRS
  t_vor <- st_transform(voronois, st_crs(buffers))
  t_buf <- st_transform(buffers, st_crs(t_vor))

  # make a copy of the buffer geometry as a list-column, then drop the sf geometry
  buf_tbl <- t_buf %>%
    mutate(buf_geom = geometry) %>%
    st_set_geometry(NULL) %>%
    select(tower_id, buf_geom)

  # drop geometry from voronoi to keep attributes for later join
  vor_tbl <- t_vor %>% st_set_geometry(NULL)

  # join attributes (now have buffer geometry as column buf_geom)
  joined <- left_join(vor_tbl, buf_tbl, by = "tower_id")

  # compute pairwise intersections (row-wise) using purrr::map2
  intersections <- purrr::map2(
    .x = st_geometry(t_vor),
    .y = joined$buf_geom,
    ~ {
      if (is.null(.y) || length(.y) == 0) {
        st_geometrycollection() # no match -> empty geometry
      } else {
        st_intersection(.x, .y) # polygon ∩ buffer
      }
    }
  )

  # build final sf (keep vor attributes + intersection geometry)
  result <- joined %>%
    select(-buf_geom) %>% # drop the list-column
    st_as_sf(geometry = st_sfc(intersections, crs = st_crs(t_vor)))

  # clean / validate
  result <- st_make_valid(result)
  result <- result[!st_is_empty(result), ] # drop empty geometries if desired

  return(result)
}


# merge voronoi if masked out
merge_masked_voronoi <- function(towers, voronoi, mask) {
  # towers_geo           : sf POINT with column tower_id
  # towers_buff_voronoi  : sf POLYGON with column tower_id
  # mask                 : terra SpatRaster

  #---- sum raster cells per polygon and find polygons with sum == 0 ----#

  # convert polygons to terra vect for extract
  pol_v <- terra::vect(voronoi)
  if (!terra::same.crs(pol_v, mask)) {
    pol_v <- terra::project(pol_v, terra::crs(mask))
  }
  ex <- terra::extract(mask, pol_v, fun = sum, na.rm = TRUE)
  pol_sums <- ex[, 2]

  zero_idx <- which(is.na(pol_sums) | pol_sums == 0)
  if (length(zero_idx) == 0) {
    message("No polygons have raster-cell sum == 0. Returning original object.")
    voronoi_new <- voronoi
  } else {
    # copy working sf
    # Keep the auxiliary merged ID textual as single IDs may later become joined labels.
    work_polys <- voronoi %>% st_make_valid() %>% mutate(tower_id_merged = NA_character_)
    work_points <- towers %>% st_make_valid()

    # process each zero-sum polygon, updating work_polys as we go to avoid double-merge conflicts
    for (i in seq_along(zero_idx)) {
      # index in original ordering -> get tower_id
      orig_index <- zero_idx[i]
      # find the tower_id value for that polygon (if polygons were reordered, safe to look up by matching)
      pid_zero <- voronoi$tower_id[orig_index]

      # check whether this pid_zero still exists in work_polys (it may have been removed by earlier merges)
      if (!pid_zero %in% work_polys$tower_id) {
        next
      }

      # point for the zero-sum tower
      pt_zero <- work_points %>% filter(tower_id == pid_zero)
      if (nrow(pt_zero) == 0) {
        warning(paste("No point found for tower_id", pid_zero, "- skipping"))
        next
      }

      # compute distances to all candidate points in work_points; exclude self
      dists <- as.numeric(st_distance(pt_zero, work_points)) # vector of distances
      self_idx <- which(work_points$tower_id == pid_zero)
      dists[self_idx] <- Inf
      nearest_idx <- which.min(dists)
      pid_nearest <- work_points$tower_id[nearest_idx]

      # if nearest is NA or Inf, skip
      if (!is.finite(dists[nearest_idx])) {
        warning(paste("No other towers available to merge with for", pid_zero))
        next
      }

      # get polygons for the two ids from the current working polygons
      poly_a <- work_polys %>% filter(tower_id == pid_zero)
      poly_b <- work_polys %>% filter(tower_id == pid_nearest)

      # If for some reason nearest polygon not found, skip
      if (nrow(poly_b) == 0) {
        warning(paste(
          "Nearest polygon not found for",
          pid_nearest,
          "- skipping"
        ))
        next
      }

      # 3) union the two polygons and build a merged row
      merged_geom <- st_union(poly_a$geometry, poly_b$geometry) %>%
        st_make_valid()

      # create new attributes: keep a merged id (adjust as you prefer)
      merged_row <- poly_b[1, ] # take attributes from nearest as base
      merged_row$geometry <- merged_geom
      merged_row$tower_id_merged <- if (is.na(merged_row$tower_id_merged)) {
        as.character(pid_zero)
      } else {
        paste(merged_row$tower_id_merged, as.character(pid_zero), sep = '+')
      }
      merged_row$subscribers <- poly_a$subscribers + poly_b$subscribers

      # remove original two polygons from work_polys and add merged_row
      work_polys <- work_polys %>%
        filter(!tower_id %in% c(pid_zero, pid_nearest)) %>%
        bind_rows(merged_row) %>%
        st_make_valid()
      # also remove the merged point (optional) to avoid merging it again; we keep points unchanged here
      # work_points <- work_points %>% filter(! tower_id %in% c(pid_zero, pid_nearest))
    }
    voronoi_new <- work_polys
  }
  return(voronoi_new)
}


# total population with and without mobile network coverage
pop_with_coverage <- function(H, J, T) {
  # T = total population
  # H = housing units in coverage area
  # J = housing units outside coverage area
  # N = population in coverage area
  # M = population outside coverage area
  # phi = household size

  M <- if (J == 0) 0 else T / (1 + (H / J))
  N <- T - M
  phi <- N / H

  return(list(M=M, N=N, phi=phi))
}

# Read and validate the dated evacuation rasters listed in the manifest.
read_evacuation_buffers <- function(manifest_file, mastergrid) {
  if (!file.exists(manifest_file)) {
    stop(
      "Evacuation-buffer manifest does not exist. Prepare inputs with src/deterministic/00_data.R first: ",
      manifest_file
    )
  }
  evac_buffer_manifest <- read.csv(
    manifest_file,
    colClasses = "character"
  )
  required_buffer_fields <- c("date", "source_file", "raster_file")
  missing_buffer_fields <- setdiff(
    required_buffer_fields,
    names(evac_buffer_manifest)
  )
  if (length(missing_buffer_fields) > 0) {
    stop(
      "Evacuation-buffer manifest is missing required fields: ",
      paste(missing_buffer_fields, collapse = ", ")
    )
  }
  if (nrow(evac_buffer_manifest) == 0) {
    stop("Evacuation-buffer manifest contains no records.")
  }
  buffer_dates <- as.Date(
    evac_buffer_manifest$date,
    format = "%Y-%m-%d"
  )
  if (
    anyNA(buffer_dates) ||
      any(format(buffer_dates, "%Y-%m-%d") != evac_buffer_manifest$date)
  ) {
    stop("Evacuation-buffer manifest contains invalid dates.")
  }
  if (anyDuplicated(buffer_dates)) {
    stop("Evacuation-buffer manifest contains duplicate dates.")
  }
  if (
    any(
      basename(evac_buffer_manifest$source_file) !=
        evac_buffer_manifest$source_file
    ) ||
      any(
        basename(evac_buffer_manifest$raster_file) !=
          evac_buffer_manifest$raster_file
      )
  ) {
    stop("Evacuation-buffer manifest file values must be basenames.")
  }
  evac_buffer_files <- file.path(
    dirname(manifest_file),
    evac_buffer_manifest$raster_file
  )
  missing_buffer_files <- evac_buffer_files[!file.exists(evac_buffer_files)]
  if (length(missing_buffer_files) > 0) {
    stop(
      "Evacuation-buffer rasters listed in the manifest do not exist: ",
      paste(missing_buffer_files, collapse = ", ")
    )
  }
  evac_buffer_manifest <- evac_buffer_manifest[order(buffer_dates), ]
  evac_buffer_files <- file.path(
    dirname(manifest_file),
    evac_buffer_manifest$raster_file
  )
  evac_buffers <- setNames(
    lapply(evac_buffer_files, rast),
    evac_buffer_manifest$date
  )
  if (
    !all(vapply(
      evac_buffers,
      compareGeom,
      logical(1),
      y = mastergrid,
      stopOnError = FALSE
    ))
  ) {
    stop("One or more evacuation-buffer rasters do not match the master grid.")
  }
  evac_buffers
}

# Match the reference date to each provider's observation date.
select_telecom_records <- function(reference_date, date_link, telco1 = NULL, telco2 = NULL,
                                   active_providers = c("P1", "P2")) {
  reference_date <- as.Date(reference_date)
  if (length(reference_date) != 1L || is.na(reference_date)) {
    stop("Provide one valid reference date.")
  }
  telco_dates <- date_link %>%
    filter(date == reference_date) %>%
    select(provider1, provider2)

  if (nrow(telco_dates) != 1) {
    stop(
      "Expected exactly one telecoms date-link row for reference date ",
      reference_date,
      "; found ",
      nrow(telco_dates),
      "."
    )
  }
  validate_telco_records <- function(x, provider) {
    if (nrow(x) == 0) {
      stop(
        "No telecoms records found for provider ",
        provider,
        " on its linked date for reference date ",
        reference_date,
        "."
      )
    }

    invalid_coords <- !is.finite(x$latitude) | !is.finite(x$longitude)
    if (any(invalid_coords)) {
      stop(
        "Provider ",
        provider,
        " has ",
        sum(invalid_coords),
        " record(s) with missing or non-finite coordinates."
      )
    }
    if (any(!is.finite(x$subscribers) | x$subscribers < 0) ||
        !any(x$subscribers > 0) ||
        anyDuplicated(x[c("latitude", "longitude")])) {
      stop("Provider ", provider, " has invalid subscriber counts or repeated tower locations.")
    }
  }

  select_provider <- function(records, provider, date) {
    if (is.na(date)) {
      stop("No linked observation for selected provider ", provider, " on ", reference_date, ".")
    }
    if (is.null(records)) stop("Prepared records are missing for ", provider, ".")
    selected <- filter(records, .data$date == .env$date)
    validate_telco_records(selected, provider)
    selected
  }

  if ("P1" %in% active_providers) {
    telco1 <- select_provider(telco1, "P1", telco_dates$provider1[[1]])
  } else {
    telco1 <- NULL
    telco_dates$provider1 <- as.Date(NA)
  }
  if ("P2" %in% active_providers) {
    telco2 <- select_provider(telco2, "P2", telco_dates$provider2[[1]])
  } else {
    telco2 <- NULL
    telco_dates$provider2 <- as.Date(NA)
  }
  list(telco1 = telco1, telco2 = telco2, provider_dates = telco_dates)
}

# Build one provider's catchments. Keep the intermediate layers for existing exports.
build_tower_catchments <- function(records, study_boundary, max_tower_radius, mask,
                                   output_stem = NULL, overwrite = FALSE) {
  towers <- records |>
    distinct(latitude, longitude, .keep_all = TRUE) |>
    st_as_sf(coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)

  buffer <- st_buffer(x = towers, dist = max_tower_radius * 1e3)

  # Construct Voronoi polygons in projected coordinates and clip to the study area.
  points <- st_union(towers) |>
    st_make_valid() |>
    st_transform(crs = "EPSG: 32636")
  voronoi <- st_voronoi(x = points, envelope = study_boundary) |>
    st_collection_extract("POLYGON") |>
    st_sfc() |>
    st_intersection(study_boundary) |>
    st_make_valid() |>
    st_transform(st_crs(towers))
  # Projection can collapse short edges at the stepped coastal boundary.
  if (!all(st_is_valid(voronoi) %in% TRUE)) {
    voronoi <- st_make_valid(voronoi)
  }
  voronoi <- join_towers_to_voronoi(towers = towers, voronoi = voronoi)
  buffered_voronoi <- intersect_voronoi_buffer(voronois = voronoi, buffers = buffer)

  # Reassign subscriptions from catchments with no available housing.
  catchments <- merge_masked_voronoi(
    towers = towers,
    voronoi = buffered_voronoi,
    mask = mask
  )
  if (!is.null(output_stem)) {
    layers <- list(geo = towers, buffer = buffer, voronoi = voronoi,
                   buff_voronoi = buffered_voronoi, catchment = catchments)
    for (name in names(layers)) {
      st_write(
        obj = layers[[name]],
        dsn = paste0(output_stem, "_", name, ".gpkg"),
        append = NA,
        delete_layer = overwrite
      )
    }
  }
  list(buffer = buffer, voronoi = voronoi,
       buffered_voronoi = buffered_voronoi, catchments = catchments)
}

# Allocate each tower's subscribers in proportion to cell weights within its zone.
distribute_subscribers <- function(catchments, mastergrid, mask, output_file = NULL,
                                   overwrite = FALSE) {
  polygons <- vect(st_transform(catchments, crs = crs(mastergrid)))
  zones <- terra::rasterize(
    x = polygons,
    y = rast(mastergrid),
    field = "tower_id",
    background = NA
  )
  totals <- terra::rasterize(
    x = polygons,
    y = rast(mastergrid),
    field = "subscribers",
    background = NA
  )

  weights <- rast(mastergrid)
  for (tower_id in unique(sort(catchments$tower_id))) {
    cells <- zones == tower_id
    cell_weights <- as.vector(mask[cells])
    weights[cells] <- cell_weights / sum(cell_weights, na.rm = TRUE)
  }

  subscribers <- totals * weights
  if (!is.null(output_file)) {
    writeRaster(x = subscribers, filename = output_file, overwrite = overwrite)
  }
  list(subscribers = subscribers, zones = zones, weights = weights)
}

# Split the population raster into buildings and tents using modelled household size.
derive_housing_population <- function(population, building_housing, tents,
                                      household_size_file = NULL, building_population_file = NULL,
                                      tent_population_file = NULL, overwrite = FALSE) {
  household_size <- population / (building_housing + tents)
  pop_tents <- tents * household_size
  pop_bldgs <- building_housing * household_size
  if (!is.null(household_size_file)) {
    writeRaster(x = household_size, filename = household_size_file, overwrite = overwrite)
  }
  if (!is.null(building_population_file)) {
    writeRaster(x = pop_bldgs, filename = building_population_file, overwrite = overwrite)
  }
  if (!is.null(tent_population_file)) {
    writeRaster(x = pop_tents, filename = tent_population_file, overwrite = overwrite)
  }
  list(hhsize = household_size, pop_tents = pop_tents, pop_bldgs = pop_bldgs)
}

# Exclude housing in heavily damaged cells without tents.
adjust_building_housing <- function(housing, tents, bldg_destroyed, housing_prop, mastergrid) {
  # average building destruction within 500 m focal window
  bldg_destroyed_focal <- focal(
    x = bldg_destroyed %>% project(mastergrid),
    w = focalMat(mastergrid, d = 500, type = "circle"),
    fun = mean,
    na.rm = TRUE
  )

  # average proportion of housing units remaining within 500 m focal window
  housing_prop_focal <- focal(
    x = housing_prop %>% project(mastergrid),
    w = focalMat(mastergrid, d = 500, type = "circle"),
    fun = mean,
    na.rm = TRUE
  )

  # remove housing for large areas of destroyed buildings where there are no tents
  ifel(
    (bldg_destroyed_focal > 0.9 | housing_prop_focal < 0.1) & tents == 0,
    0,
    housing
  )
}

# Estimate population from the two subscriber rasters and available housing.
estimate_population <- function(subscribers1, subscribers2, coverage_mask, mask, mastergrid,
                                output_file = NULL, overwrite = FALSE) {
  # housing with and without coverage
  hh_with_cov <- zonal(mask, coverage_mask, fun = "sum", na.rm = TRUE)
  covered_housing <- sum(hh_with_cov[[2]][hh_with_cov[[1]] == 1])
  uncovered_housing <- sum(hh_with_cov[[2]][hh_with_cov[[1]] == 0])
  if (!is.finite(covered_housing) || covered_housing <= 0) {
    stop("No available housing has usable telecom coverage.")
  }

  # population with and without coverage
  # N = population in coverage area
  # M = population outside coverage area
  # phi = average household size

  pop_with_cov <- pop_with_coverage(
    T = 2.1e6,
    H = covered_housing,
    J = uncovered_housing
  )


  # An absent provider has no subscriber raster and contributes no penetration rate.
  if (is.null(subscribers1) && is.null(subscribers2)) {
    stop("At least one provider must supply a subscriber raster.")
  }
  penetration <- function(subscribers) {
    if (is.null(subscribers)) return(NULL)
    total <- sum(values(subscribers), na.rm = TRUE)
    if (!is.finite(total) || total <= 0) {
      stop("Each selected provider must contribute a positive subscriber total.")
    }
    total / pop_with_cov$N
  }
  penetration1 <- penetration(subscribers1)
  penetration2 <- penetration(subscribers2)

  # population
  population <- mastergrid
  population[mastergrid == 1] <- NA

  # coverage: neither provider
  idx0 <- which(values(coverage_mask == 0 & mastergrid == 1, mat = FALSE))
  if (length(idx0)) {
    population[idx0] <- mask[idx0] * pop_with_cov$phi
  }

  if (is.null(subscribers1) || is.null(subscribers2)) {
    # Covered cells follow the selected provider. Uncovered cells used the housing rule above.
    subscribers <- if (is.null(subscribers1)) subscribers2 else subscribers1
    rate <- if (is.null(penetration1)) penetration2 else penetration1
    covered <- which(values(!is.na(subscribers), mat = FALSE))
    if (length(covered)) population[covered] <- subscribers[covered] / rate
  } else {
    # coverage: only provider 1
    idx1 <- which(values(!is.na(subscribers1) & is.na(subscribers2), mat = FALSE))
    if (length(idx1)) {
      population[idx1] <- subscribers1[idx1] / penetration1
    }

    # coverage: only provider 2
    idx2 <- which(values(is.na(subscribers1) & !is.na(subscribers2), mat = FALSE))
    if (length(idx2)) {
      population[idx2] <- subscribers2[idx2] / penetration2
    }

    # coverage: both providers
    idx3 <- which(values(!is.na(subscribers1) & !is.na(subscribers2), mat = FALSE))
    if (length(idx3)) {
      population[idx3] <- (subscribers1[idx3] + subscribers2[idx3]) /
        (penetration1 + penetration2)
    }
  }

  # rescale to 2.1e6 total population
  population_total <- sum(values(population), na.rm = TRUE)
  if (!is.finite(population_total) || population_total <= 0) {
    stop("Cannot scale the population raster: the estimated total must be finite and positive.")
  }
  population <- population * (2.1e6 / population_total)
  if (!is.null(output_file)) {
    writeRaster(x = population, filename = output_file, overwrite = overwrite)
  }
  population
}
