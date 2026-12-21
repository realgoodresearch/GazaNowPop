# Build and apply the shared, non-production calibration population series.

calibration_zone_sums <- function(x, zone_values, zone_ids) {
  valid <- !is.na(zone_values) & is.finite(x)
  zone_index <- match(as.integer(zone_values), zone_ids)
  valid <- valid & !is.na(zone_index)
  result <- numeric(length(zone_ids))
  if (!any(valid)) return(result)
  totals <- rowsum(x[valid], group = zone_index[valid], reorder = TRUE)
  result[as.integer(rownames(totals))] <- totals[, 1]
  result
}

derive_calibration_factors <- function(
  reference_population,
  subscribers,
  coverage_mask,
  mask,
  neighborhood_grid,
  provider,
  reference_date,
  population_total = 2.1e6
) {
  if (!compareGeom(
    reference_population,
    subscribers,
    coverage_mask,
    mask,
    neighborhood_grid,
    stopOnError = FALSE
  )) {
    stop("Calibration rasters do not share the prepared grid on ", reference_date, ".")
  }

  zone_values <- as.integer(values(neighborhood_grid, mat = FALSE))
  target <- values(reference_population, mat = FALSE)
  subscriber_values <- values(subscribers, mat = FALSE)
  coverage_values <- values(coverage_mask, mat = FALSE)
  housing_values <- values(mask, mat = FALSE)
  valid <- !is.na(zone_values) & is.finite(housing_values) & !is.na(housing_values)
  if (anyNA(coverage_values[valid]) ||
      any(!coverage_values[valid] %in% c(0, 1))) {
    stop("Coverage mask has invalid values in the calibration area on ", reference_date, ".")
  }
  covered <- coverage_values == 1 & valid
  uncovered <- coverage_values == 0 & valid
  covered_housing <- sum(housing_values[covered], na.rm = TRUE)
  uncovered_housing <- sum(housing_values[uncovered], na.rm = TRUE)
  covered_population <- if (uncovered_housing == 0) {
    population_total
  } else {
    population_total * covered_housing / (covered_housing + uncovered_housing)
  }
  if (!is.finite(covered_housing) || covered_housing <= 0 ||
      !is.finite(covered_population) || covered_population <= 0) {
    stop("Calibration provider has no usable covered housing on ", reference_date, ".")
  }

  subscriber_total <- sum(subscriber_values, na.rm = TRUE)
  if (any(!is.finite(subscriber_values[covered])) ||
      any(subscriber_values[covered] < 0)) {
    stop("Provider subscriber surface is invalid inside coverage on ", reference_date, ".")
  }
  global_rate <- subscriber_total / covered_population
  if (!is.finite(global_rate) || global_rate <= 0) {
    stop("Calibration provider has an invalid global penetration rate on ", reference_date, ".")
  }
  household_size <- covered_population / covered_housing
  fixed_uncovered <- numeric(length(housing_values))
  fixed_uncovered[uncovered] <- housing_values[uncovered] * household_size
  covered_raw <- numeric(length(housing_values))
  covered_raw[covered] <- subscriber_values[covered] / global_rate
  base_total <- sum(fixed_uncovered + covered_raw, na.rm = TRUE)
  if (!is.finite(base_total) || base_total <= 0) {
    stop("Calibration provider has an invalid base population on ", reference_date, ".")
  }
  scale <- population_total / base_total

  zone_ids <- sort(unique(zone_values[valid]))
  target_by_zone <- calibration_zone_sums(target, zone_values, zone_ids)
  fixed_by_zone <- calibration_zone_sums(fixed_uncovered, zone_values, zone_ids)
  covered_by_zone <- calibration_zone_sums(covered_raw, zone_values, zone_ids)
  desired_covered <- target_by_zone / scale - fixed_by_zone
  supported <- is.finite(desired_covered) & desired_covered > 0 &
    is.finite(covered_by_zone) & covered_by_zone > 0
  factor <- rep(NA_real_, length(zone_ids))
  factor[supported] <- covered_by_zone[supported] / desired_covered[supported]
  if (any(!is.finite(factor[supported]) | factor[supported] <= 0)) {
    stop("Calibration produced an invalid neighborhood factor on ", reference_date, ".")
  }
  data.frame(
    reference_date = as.character(reference_date),
    provider = provider,
    neighborhood_id = zone_ids,
    calibration_factor = factor,
    supported = supported,
    stringsAsFactors = FALSE
  )
}

calibration_temp_md5 <- function(x) {
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path), add = TRUE)
  write.csv(x, path, row.names = FALSE, na = "")
  Sys.chmod(path, mode = "0600")
  unname(tools::md5sum(path))
}

calibration_series_signature <- function(
  raw_telecom_file,
  date_link_file,
  tent_file,
  tent_date,
  reference_date,
  grid_version,
  coverage_version,
  telecom_baseline_dates,
  telecom_drop_threshold,
  max_tower_radius
) {
  raw <- read.csv(raw_telecom_file, stringsAsFactors = FALSE)
  required <- c("provider", "date", "latitude", "longitude", "number_of_subscriptions")
  if (!all(required %in% names(raw))) {
    stop("The telecom export lacks columns needed to fingerprint paired history.")
  }
  raw$date <- as.character(parse_input_date(raw$date))
  links <- read.csv(date_link_file, colClasses = "character")
  links$date <- as.character(parse_input_date(links$date))
  links$provider1 <- as.character(parse_input_date(links$provider1, allow_missing = TRUE))
  links$provider2 <- as.character(parse_input_date(links$provider2, allow_missing = TRUE))
  paired_links <- links[
    !is.na(links$date) & links$date >= "2025-01-01" &
      links$date < reference_date &
      !is.na(links$provider1) & !is.na(links$provider2),
    c("date", "provider1", "provider2"),
    drop = FALSE
  ]
  paired_links <- paired_links[order(paired_links$date), , drop = FALSE]
  if (!nrow(paired_links)) {
    stop("No earlier linked P1+P2 dates are available for calibration.")
  }

  observation_dates <- unique(c(paired_links$provider1, paired_links$provider2))
  paired_rows <- raw[
    raw$provider %in% c("P1", "P2") & raw$date %in% observation_dates,
    required,
    drop = FALSE
  ]
  paired_rows <- paired_rows[order(
    paired_rows$provider,
    paired_rows$date,
    paired_rows$latitude,
    paired_rows$longitude,
    paired_rows$number_of_subscriptions
  ), , drop = FALSE]
  paired_data_md5 <- calibration_temp_md5(paired_rows)
  paired_links_md5 <- calibration_temp_md5(paired_links)
  tent_md5 <- unname(tools::md5sum(tent_file))
  signature_data <- data.frame(
    paired_data_md5 = paired_data_md5,
    paired_links_md5 = paired_links_md5,
    tent_date = tent_date,
    tent_file = basename(tent_file),
    tent_md5 = tent_md5,
    grid_version = grid_version,
    coverage_version = if (is.null(coverage_version)) "historical" else coverage_version,
    telecom_baseline_dates = telecom_baseline_dates,
    telecom_drop_threshold = telecom_drop_threshold,
    max_tower_radius_km = max_tower_radius,
    calibration_series_version = "v1",
    population_total_constraint = 2.1e6,
    stringsAsFactors = FALSE
  )
  list(
    signature = calibration_temp_md5(signature_data),
    metadata = cbind(
      signature_data,
      source_telecom_snapshot = basename(raw_telecom_file),
      paired_reference_dates = paste(paired_links$date, collapse = ";")
    )
  )
}

build_calibration_series <- function(
  series_root,
  signature,
  raw_telecom_file,
  date_link_file,
  governorate_file,
  telecom_baseline_dates,
  telecom_drop_threshold,
  reference_date,
  tent_date,
  grid_version,
  coverage_version,
  mastergrid,
  neighborhood_grid,
  housing_units,
  evac_grid,
  evac,
  evac_buffers,
  telco1,
  telco2,
  study_boundary,
  max_tower_radius,
  minimum_history_dates,
  population_total = 2.1e6
) {
  dir.create(series_root, recursive = TRUE, showWarnings = FALSE, mode = "0700")
  Sys.chmod(series_root, mode = "0700")
  series_id <- paste0("tent-", gsub("-", "", tent_date), "-", signature$signature)
  output_dir <- file.path(series_root, series_id)
  manifest_file <- file.path(output_dir, "calibration_inputs.csv")
  factors_file <- file.path(output_dir, "neighborhood_calibration_factors.csv")

  if (dir.exists(output_dir)) {
    if (!file.exists(manifest_file) || !file.exists(factors_file)) {
      stop("An incomplete calibration series exists; review it before continuing.")
    }
    manifest <- read.csv(manifest_file, colClasses = "character")
    if (nrow(manifest) != 1L || manifest$signature != signature$signature ||
        manifest$tent_date != tent_date ||
        manifest$calibration_only != "TRUE" ||
        manifest$production_population_estimate != "FALSE") {
      stop("Existing calibration series metadata does not match the current inputs.")
    }
    cached_factors <- read.csv(factors_file, stringsAsFactors = FALSE)
    cached_dates <- unique(as.character(cached_factors$reference_date))
    cached_outputs <- unlist(lapply(cached_dates, function(date) {
      file.path(output_dir, date, c(
        "calibration_only_population_p1_p2_reference.tif",
        "calibration_only_population_single_p1_uncalibrated.tif",
        "calibration_only_population_single_p2_uncalibrated.tif",
        "calibration_only_metadata.csv"
      ))
    }), use.names = FALSE)
    if (!length(cached_dates) || any(!file.exists(cached_outputs))) {
      stop("The cached calibration series is incomplete; review it before continuing.")
    }
    return(list(
      series_id = series_id,
      series_dir = output_dir,
      factors = cached_factors,
      built = FALSE
    ))
  }

  links <- read.csv(date_link_file, colClasses = "character")
  links$date <- parse_input_date(links$date)
  links$provider1 <- parse_input_date(links$provider1, allow_missing = TRUE)
  links$provider2 <- parse_input_date(links$provider2, allow_missing = TRUE)
  current_date <- as.Date(reference_date)
  candidate_dates <- sort(unique(links$date[
    !is.na(links$date) & links$date >= as.Date("2025-01-01") &
      links$date < current_date &
      !is.na(links$provider1) & !is.na(links$provider2)
  ]))
  if (!length(candidate_dates)) {
    stop("No earlier paired reference dates are available for calibration.")
  }

  quality_rows <- vector("list", length(candidate_dates))
  for (i in seq_along(candidate_dates)) {
    date <- candidate_dates[i]
    quality <- tryCatch(
      assess_telecom_inputs(
        input_file = raw_telecom_file,
        date_link_file = date_link_file,
        reference_date = date,
        governorate_file = governorate_file,
        baseline_dates = telecom_baseline_dates,
        drop_threshold = telecom_drop_threshold,
        active_providers = c("P1", "P2")
      ),
      error = identity
    )
    if (inherits(quality, "error")) {
      quality_rows[[i]] <- data.frame(
        reference_date = as.character(date),
        checks_passed = FALSE,
        coverage_warning = NA,
        quality_status = "assessment_error",
        stringsAsFactors = FALSE
      )
    } else {
      quality_rows[[i]] <- data.frame(
        reference_date = as.character(date),
        checks_passed = all(quality$checks_passed),
        coverage_warning = any(quality$drop_flag),
        quality_status = if (all(quality$checks_passed)) "passed" else "failed_checks",
        stringsAsFactors = FALSE
      )
    }
  }
  quality_status <- do.call(rbind, quality_rows)
  history_dates <- as.Date(quality_status$reference_date[quality_status$checks_passed])
  if (length(history_dates) < minimum_history_dates) {
    stop(
      "Only ", length(history_dates), " QA-passing paired history dates are available; at least ",
      minimum_history_dates, " are required."
    )
  }

  staging_dir <- tempfile(pattern = ".calibration-series-", tmpdir = series_root)
  if (!dir.create(staging_dir, recursive = TRUE, showWarnings = FALSE, mode = "0700")) {
    stop("Could not create a private staging folder for the calibration series.")
  }
  Sys.chmod(staging_dir, mode = "0700")
  on.exit(
    if (!is.null(staging_dir) && dir.exists(staging_dir)) {
      unlink(staging_dir, recursive = TRUE)
    },
    add = TRUE
  )

  zone_values <- as.integer(values(neighborhood_grid, mat = FALSE))
  all_factors <- vector("list", length(history_dates) * 2L)
  factor_index <- 1L
  for (history_index in seq_along(history_dates)) {
    date <- history_dates[history_index]
    date_dir <- file.path(staging_dir, as.character(date))
    dir.create(date_dir, recursive = TRUE, showWarnings = FALSE, mode = "0700")
    historical_mask <- build_mask(
      ref_date = date,
      evac = evac,
      evac_buffers = evac_buffers,
      evac_grid = evac_grid,
      housing_units = housing_units,
      mastergrid = mastergrid
    )
    historical_telecom <- select_telecom_records(
      reference_date = date,
      date_link = links,
      telco1 = telco1,
      telco2 = telco2,
      active_providers = c("P1", "P2")
    )
    historical_p1 <- build_tower_catchments(
      records = historical_telecom$telco1,
      study_boundary = study_boundary,
      max_tower_radius = max_tower_radius,
      mask = historical_mask
    )
    historical_p2 <- build_tower_catchments(
      records = historical_telecom$telco2,
      study_boundary = study_boundary,
      max_tower_radius = max_tower_radius,
      mask = historical_mask
    )
    distribution1 <- distribute_subscribers(
      catchments = historical_p1$catchments,
      mastergrid = mastergrid,
      mask = historical_mask
    )
    distribution2 <- distribute_subscribers(
      catchments = historical_p2$catchments,
      mastergrid = mastergrid,
      mask = historical_mask
    )
    coverage1 <- (!is.na(distribution1$zones)) + 0
    coverage2 <- (!is.na(distribution2$zones)) + 0
    coverage_joint <- (!is.na(distribution1$zones) | !is.na(distribution2$zones)) + 0
    population_joint <- estimate_population(
      subscribers1 = distribution1$subscribers,
      subscribers2 = distribution2$subscribers,
      coverage_mask = coverage_joint,
      mask = historical_mask,
      mastergrid = mastergrid
    )
    population_p1 <- estimate_population(
      subscribers1 = distribution1$subscribers,
      subscribers2 = NULL,
      coverage_mask = coverage1,
      mask = historical_mask,
      mastergrid = mastergrid
    )
    population_p2 <- estimate_population(
      subscribers1 = NULL,
      subscribers2 = distribution2$subscribers,
      coverage_mask = coverage2,
      mask = historical_mask,
      mastergrid = mastergrid
    )

    surfaces <- list(
      calibration_only_population_p1_p2_reference = population_joint,
      calibration_only_population_single_p1_uncalibrated = population_p1,
      calibration_only_population_single_p2_uncalibrated = population_p2
    )
    for (filename in names(surfaces)) {
      path <- file.path(date_dir, paste0(filename, ".tif"))
      writeRaster(surfaces[[filename]], path, overwrite = FALSE)
      Sys.chmod(path, mode = "0600")
    }
    date_metadata <- data.frame(
      reference_date = as.character(date),
      provider1_observation_date = as.character(historical_telecom$provider_dates$provider1),
      provider2_observation_date = as.character(historical_telecom$provider_dates$provider2),
      tent_date = tent_date,
      population_role = "calibration_only",
      production_population_estimate = FALSE,
      provider_mode = "P1+P2;P1;P2_un-calibrated",
      stringsAsFactors = FALSE
    )
    metadata_path <- file.path(date_dir, "calibration_only_metadata.csv")
    write.csv(date_metadata, metadata_path, row.names = FALSE)
    Sys.chmod(metadata_path, mode = "0600")

    all_factors[[factor_index]] <- derive_calibration_factors(
      reference_population = population_joint,
      subscribers = distribution1$subscribers,
      coverage_mask = coverage1,
      mask = historical_mask,
      neighborhood_grid = neighborhood_grid,
      provider = "P1",
      reference_date = date,
      population_total = population_total
    )
    factor_index <- factor_index + 1L
    all_factors[[factor_index]] <- derive_calibration_factors(
      reference_population = population_joint,
      subscribers = distribution2$subscribers,
      coverage_mask = coverage2,
      mask = historical_mask,
      neighborhood_grid = neighborhood_grid,
      provider = "P2",
      reference_date = date,
      population_total = population_total
    )
    factor_index <- factor_index + 1L

    if (history_index %% 5L == 0L) gc(FALSE)
  }

  factors <- do.call(rbind, all_factors)
  factors_path <- file.path(staging_dir, "neighborhood_calibration_factors.csv")
  write.csv(factors, factors_path, row.names = FALSE, na = "")
  Sys.chmod(factors_path, mode = "0600")
  quality_path <- file.path(staging_dir, "calibration_history_date_status.csv")
  write.csv(quality_status, quality_path, row.names = FALSE)
  Sys.chmod(quality_path, mode = "0600")
  manifest <- cbind(
    signature$metadata,
    signature = signature$signature,
    calibration_only = TRUE,
    production_population_estimate = FALSE,
    calibration_history_dates = length(history_dates),
    latest_calibration_date = as.character(max(history_dates)),
    created_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
  )
  manifest_path <- file.path(staging_dir, "calibration_inputs.csv")
  write.csv(manifest, manifest_path, row.names = FALSE, na = "")
  Sys.chmod(manifest_path, mode = "0600")
  if (!file.rename(staging_dir, output_dir)) {
    stop("Could not finalize the calibration series directory.")
  }
  staging_dir <- NULL
  list(series_id = series_id, series_dir = output_dir, factors = factors, built = TRUE)
}

apply_recency_weighted_calibration <- function(
  population,
  coverage_mask,
  neighborhood_grid,
  factors,
  provider,
  reference_date,
  half_life_days = 90,
  factor_cap = c(0.5, 2.0),
  minimum_history_dates = 4L,
  population_total = 2.1e6
) {
  if (!compareGeom(population, coverage_mask, neighborhood_grid, stopOnError = FALSE)) {
    stop("Production and calibration grids do not align.")
  }
  eligible <- factors[
    factors$provider == provider &
      as.Date(factors$reference_date) < as.Date(reference_date),
    ,
    drop = FALSE
  ]
  history_dates <- sort(unique(as.Date(eligible$reference_date)))
  if (length(history_dates) < minimum_history_dates) {
    stop("Too few earlier paired dates remain for the selected provider's calibration.")
  }
  eligible$calibration_factor[!is.finite(eligible$calibration_factor)] <- 1
  eligible$calibration_factor <- pmin(
    pmax(eligible$calibration_factor, factor_cap[1]),
    factor_cap[2]
  )
  zone_ids <- sort(unique(as.integer(values(neighborhood_grid, mat = FALSE))))
  zone_ids <- zone_ids[!is.na(zone_ids)]
  target_date <- as.Date(reference_date)
  zone_factor <- rep(1, length(zone_ids))
  names(zone_factor) <- as.character(zone_ids)
  for (zone_id in zone_ids) {
    rows <- eligible[eligible$neighborhood_id == zone_id, , drop = FALSE]
    if (!nrow(rows)) next
    elapsed <- as.numeric(target_date - as.Date(rows$reference_date))
    weights <- 2^(-elapsed / half_life_days)
    if (any(elapsed < 0) || !is.finite(sum(weights)) || sum(weights) <= 0) {
      stop("Calibration history contains a date on or after the target date.")
    }
    zone_factor[as.character(zone_id)] <- sum(rows$calibration_factor * weights) / sum(weights)
  }

  population_values <- values(population, mat = FALSE)
  coverage_values <- values(coverage_mask, mat = FALSE)
  neighborhood_values <- as.integer(values(neighborhood_grid, mat = FALSE))
  valid <- is.finite(population_values) & !is.na(population_values)
  if (anyNA(coverage_values[valid]) ||
      any(!coverage_values[valid] %in% c(0, 1))) {
    stop("Production coverage mask has invalid values in the population area.")
  }
  covered <- valid & coverage_values == 1
  cell_factor <- unname(zone_factor[as.character(neighborhood_values)])
  if (any(!is.finite(cell_factor[covered]) | cell_factor[covered] <= 0)) {
    stop("A covered production cell has no valid neighborhood calibration factor.")
  }
  calibrated_values <- population_values
  calibrated_values[covered] <- population_values[covered] / cell_factor[covered]
  calibrated_total <- sum(calibrated_values[valid], na.rm = TRUE)
  if (!is.finite(calibrated_total) || calibrated_total <= 0) {
    stop("Calibrated population total is invalid.")
  }
  calibrated_values[valid] <- calibrated_values[valid] * population_total / calibrated_total
  calibrated <- population
  values(calibrated) <- calibrated_values
  if (abs(sum(values(calibrated), na.rm = TRUE) - population_total) > 1) {
    stop("Calibrated population does not conserve the population total.")
  }

  coefficient_table <- data.frame(
    provider = provider,
    reference_date = as.character(reference_date),
    neighborhood_id = zone_ids,
    calibration_factor = unname(zone_factor),
    training_dates = length(history_dates),
    latest_training_date = as.character(max(history_dates)),
    half_life_days = half_life_days,
    cap_lower = factor_cap[1],
    cap_upper = factor_cap[2],
    stringsAsFactors = FALSE
  )
  list(
    population = calibrated,
    coefficient_table = coefficient_table,
    training_dates = history_dates
  )
}
