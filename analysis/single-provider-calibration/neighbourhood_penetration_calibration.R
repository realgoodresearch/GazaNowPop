# Derive and transfer provider-specific neighbourhood penetration adjustments.

library(terra)

env <- new.env()
source(here::here(".env"), local = env)

calibration_root <- file.path(
  env$wd,
  "out",
  "analysis",
  "single-provider-calibration"
)
analysis_root <- file.path(
  calibration_root,
  "old_scripts",
  "june_july_provider_mode_comparison"
)
output_dir <- file.path(calibration_root, "neighbourhood_penetration_calibration")
dates <- c("2026-06-09", "2026-07-14")
providers <- c("P1", "P2")
population_total <- 2.1e6
hard_cap_bounds <- c(0.5, 2.0)
overwrite_outputs <- TRUE

if (dir.exists(output_dir) && !overwrite_outputs) {
  stop("Calibration output directory already exists; review before replacing: ", output_dir)
}

zone_sums <- function(x, zone_ids, all_zone_ids) {
  valid <- !is.na(zone_ids) & is.finite(x)
  zone_index <- match(as.integer(zone_ids), all_zone_ids)
  valid <- valid & !is.na(zone_index)
  result <- numeric(length(all_zone_ids))
  if (!any(valid)) return(result)

  totals <- rowsum(x[valid], group = zone_index[valid], reorder = TRUE)
  result[as.integer(rownames(totals))] <- totals[, 1]
  result
}

read_date_inputs <- function(date) {
  date_root <- file.path(analysis_root, date)
  model_dir <- file.path(date_root, "model", date)
  data_dir <- file.path(date_root, "data")
  required <- c(
    file.path(model_dir, "population.tif"),
    file.path(model_dir, "mask.tif"),
    file.path(model_dir, "subscribers1.tif"),
    file.path(model_dir, "subscribers2.tif"),
    file.path(date_root, "single-p2", "model", date, "population.tif"),
    file.path(data_dir, "nbr_grid.tif"),
    file.path(model_dir, "telecom_metadata.csv"),
    file.path(data_dir, "input_vintages.csv")
  )
  if (any(!file.exists(required))) {
    stop("Missing required paired model inputs for ", date, ".")
  }

  list(
    date = date,
    model_dir = model_dir,
    target = rast(required[1]),
    mask = rast(required[2]),
    subscribers = list(P1 = rast(required[3]), P2 = rast(required[4])),
    p2_baseline = rast(required[5]),
    neighbourhoods = rast(required[6]),
    metadata = read.csv(required[7], colClasses = "character"),
    vintages = read.csv(required[8], colClasses = "character")
  )
}

dates_input <- setNames(lapply(dates, read_date_inputs), dates)

validate_date_inputs <- function(x) {
  if (!compareGeom(x$target, x$mask, x$p2_baseline, x$neighbourhoods,
                   x$subscribers$P1, x$subscribers$P2,
                   stopOnError = FALSE)) {
    stop("Population, provider, mask, and neighbourhood rasters do not align for ", x$date, ".")
  }
  if (nrow(x$metadata) != 1L ||
      x$metadata$reference_date != x$date ||
      x$metadata$provider_mode != "P1+P2" ||
      nrow(x$vintages) != 1L ||
      x$vintages$grid_version != "exact-100m-v1" ||
      x$vintages$coverage_version != "coastal-tents-v1" ||
      x$vintages$tent_date != "2026-07-01") {
    stop("Provider mode, date, or input vintages do not match for ", x$date, ".")
  }

  target_total <- global(x$target, "sum", na.rm = TRUE)[[1]]
  if (!is.finite(target_total) || abs(target_total - population_total) > 1) {
    stop("Two-provider reference total does not match model scaling for ", x$date, ".")
  }
  if (!compareGeom(x$target, dates_input[[dates[1]]]$target,
                   stopOnError = FALSE)) {
    stop("Paired dates do not share the same grid.")
  }
}
invisible(lapply(dates_input, validate_date_inputs))

provider_surface <- function(x, provider) {
  subscribers <- values(x$subscribers[[provider]], mat = FALSE)
  mask <- values(x$mask, mat = FALSE)
  target <- values(x$target, mat = FALSE)
  zone_values <- values(x$neighbourhoods, mat = FALSE)
  coverage <- !is.na(subscribers)
  valid_model <- is.finite(mask) & !is.na(mask) & !is.na(zone_values)
  if (!any(coverage & valid_model) || !any(!coverage & valid_model)) {
    stop("Provider coverage cannot support the population allocation for ", provider, " on ", x$date, ".")
  }

  covered_housing <- sum(mask[coverage & valid_model], na.rm = TRUE)
  uncovered_housing <- sum(mask[!coverage & valid_model], na.rm = TRUE)
  if (!is.finite(covered_housing) || covered_housing <= 0) {
    stop("Provider has no positive covered housing for ", provider, " on ", x$date, ".")
  }

  uncovered_population <- if (uncovered_housing == 0) {
    0
  } else {
    population_total / (1 + covered_housing / uncovered_housing)
  }
  covered_population <- population_total - uncovered_population
  household_size <- covered_population / covered_housing
  global_rate <- sum(subscribers, na.rm = TRUE) / covered_population
  if (!is.finite(global_rate) || global_rate <= 0) {
    stop("Provider global penetration rate is invalid for ", provider, " on ", x$date, ".")
  }

  fixed_uncovered <- rep(0, length(mask))
  fixed_uncovered[!coverage & valid_model] <-
    mask[!coverage & valid_model] * household_size
  covered_raw <- rep(0, length(mask))
  covered_raw[coverage & valid_model] <-
    subscribers[coverage & valid_model] / global_rate
  base_raw <- fixed_uncovered + covered_raw
  scale <- population_total / sum(base_raw, na.rm = TRUE)
  baseline <- base_raw * scale
  baseline[!valid_model] <- NA_real_

  zone_ids <- sort(unique(as.integer(zone_values[valid_model])))
  target_by_zone <- zone_sums(target, zone_values, zone_ids)
  if (abs(sum(target_by_zone) - population_total) > 1) {
    stop("Neighbourhood zones do not account for the full reference population on ", x$date, ".")
  }
  fixed_by_zone <- zone_sums(fixed_uncovered, zone_values, zone_ids)
  covered_by_zone <- zone_sums(covered_raw, zone_values, zone_ids)
  subscribers_by_zone <- zone_sums(
    ifelse(coverage & valid_model, subscribers, 0),
    zone_values,
    zone_ids
  )
  base_by_zone <- zone_sums(baseline, zone_values, zone_ids)

  list(
    provider = provider,
    date = x$date,
    zone_ids = zone_ids,
    zone_values = zone_values,
    valid_model = valid_model,
    fixed_uncovered = fixed_uncovered,
    covered_raw = covered_raw,
    baseline = baseline,
    target = target,
    global_rate = global_rate,
    scale = scale,
    target_by_zone = target_by_zone,
    fixed_by_zone = fixed_by_zone,
    covered_by_zone = covered_by_zone,
    subscribers_by_zone = subscribers_by_zone,
    baseline_by_zone = base_by_zone
  )
}

for (date in dates) {
  surface <- provider_surface(dates_input[[date]], "P2")
  observed <- values(dates_input[[date]]$p2_baseline, mat = FALSE)
  valid <- is.finite(surface$baseline) & is.finite(observed)
  max_difference <- max(abs(surface$baseline[valid] - observed[valid]))
  if (!is.finite(max_difference) || max_difference > 0.1) {
    stop("Reconstructed P2 single-provider surface does not match saved output for ", date, ".")
  }
}

derive_adjustments <- function(train) {
  desired_raw_covered <- train$target_by_zone / train$scale - train$fixed_by_zone
  supported <- is.finite(desired_raw_covered) &
    desired_raw_covered > 0 &
    is.finite(train$covered_by_zone) &
    train$covered_by_zone > 0
  adjustment <- rep(1, length(train$zone_ids))
  adjustment[supported] <- train$covered_by_zone[supported] /
    desired_raw_covered[supported]
  if (any(!is.finite(adjustment[supported]) | adjustment[supported] <= 0)) {
    stop("A non-positive local penetration adjustment was derived.")
  }

  positive_volume <- train$subscribers_by_zone[
    train$subscribers_by_zone > 0 & is.finite(train$subscribers_by_zone)
  ]
  if (!length(positive_volume)) stop("No positive neighborhood subscriber volume is available.")
  volume_scale <- median(positive_volume)
  data_weight <- train$subscribers_by_zone /
    (train$subscribers_by_zone + volume_scale)
  data_weight[!is.finite(data_weight)] <- 0
  weighted_adjustment <- 1 + data_weight * (adjustment - 1)
  capped_adjustment <- pmin(
    pmax(adjustment, hard_cap_bounds[1]),
    hard_cap_bounds[2]
  )

  list(
    adjustment = adjustment,
    data_weight = data_weight,
    weighted_adjustment = weighted_adjustment,
    capped_adjustment = capped_adjustment,
    volume_scale = volume_scale,
    zone_ids = train$zone_ids,
    supported = supported,
    local_rate = train$global_rate * adjustment
  )
}

apply_adjustments <- function(test, adjustments) {
  adjustment_by_cell <- adjustments$adjustment[
    match(as.integer(test$zone_values), adjustments$zone_ids)
  ]
  adjustment_by_cell[!is.finite(adjustment_by_cell) | adjustment_by_cell <= 0] <- 1

  raw <- test$fixed_uncovered + test$covered_raw / adjustment_by_cell
  raw[!test$valid_model] <- NA_real_
  total <- sum(raw, na.rm = TRUE)
  if (!is.finite(total) || total <= 0) {
    stop("Calibrated population total is invalid for ", test$provider, " on ", test$date, ".")
  }
  calibrated <- raw * (population_total / total)
  calibrated
}

comparison_metrics <- function(surface, estimate, label, train_date, period) {
  ids <- surface$zone_ids
  zone_estimate <- zone_sums(estimate, surface$zone_values, ids)
  zone_target <- surface$target_by_zone
  differences <- zone_estimate - zone_target
  total_variation <- 50 * sum(abs(differences)) / population_total

  data.frame(
    provider = surface$provider,
    training_date = train_date,
    comparison_date = surface$date,
    period = period,
    estimate_type = label,
    neighbourhood_correlation = cor(zone_estimate, zone_target),
    neighbourhood_mae = mean(abs(differences)),
    neighbourhood_rmse = sqrt(mean(differences^2)),
    neighbourhood_total_variation_percent = total_variation,
    unsupported_neighbourhoods = NA_integer_,
    stringsAsFactors = FALSE
  )
}

calibration_rows <- list()
metric_rows <- list()
row_id <- 1L
for (provider in providers) {
  for (train_date in dates) {
    test_date <- setdiff(dates, train_date)
    train <- provider_surface(dates_input[[train_date]], provider)
    test <- provider_surface(dates_input[[test_date]], provider)
    adjustments <- derive_adjustments(train)
    variants <- list(
      uncalibrated = NULL,
      raw_local = adjustments$adjustment,
      subscriber_weighted = adjustments$weighted_adjustment,
      hard_cap_0_5_to_2 = adjustments$capped_adjustment
    )

    calibration_rows[[row_id]] <- data.frame(
      provider = provider,
      training_date = train_date,
      neighbourhood_id = train$zone_ids,
      global_penetration = train$global_rate,
      raw_local_penetration = train$global_rate * adjustments$adjustment,
      data_weight = adjustments$data_weight,
      weighted_local_penetration = train$global_rate * adjustments$weighted_adjustment,
      capped_local_penetration = train$global_rate * adjustments$capped_adjustment,
      raw_adjustment_multiplier = adjustments$adjustment,
      weighted_adjustment_multiplier = adjustments$weighted_adjustment,
      capped_adjustment_multiplier = adjustments$capped_adjustment,
      subscriber_volume = train$subscribers_by_zone,
      supported = adjustments$supported,
      stringsAsFactors = FALSE
    )

    comparison_rows <- lapply(names(variants), function(method) {
      adjustment <- variants[[method]]
      train_estimate <- if (is.null(adjustment)) {
        train$baseline
      } else {
        apply_adjustments(train, list(
          adjustment = adjustment,
          zone_ids = adjustments$zone_ids
        ))
      }
      test_estimate <- if (is.null(adjustment)) {
        test$baseline
      } else {
        apply_adjustments(test, list(
          adjustment = adjustment,
          zone_ids = adjustments$zone_ids
        ))
      }
      rbind(
        comparison_metrics(train, train_estimate, method, train_date, "training"),
        comparison_metrics(test, test_estimate, method, train_date, "transfer")
      )
    })
    metric_rows[[row_id]] <- do.call(rbind, comparison_rows)
    metric_rows[[row_id]]$unsupported_neighbourhoods <- sum(!adjustments$supported)
    row_id <- row_id + 1L
  }
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE, mode = "0700")
calibration_file <- file.path(output_dir, "neighbourhood_penetration_rates.csv")
metrics_file <- file.path(output_dir, "transfer_metrics.csv")
if (!overwrite_outputs && (file.exists(calibration_file) || file.exists(metrics_file))) {
  stop("Calibration outputs already exist; review before replacing them.")
}
write.csv(do.call(rbind, calibration_rows), calibration_file, row.names = FALSE)
write.csv(do.call(rbind, metric_rows), metrics_file, row.names = FALSE)
Sys.chmod(c(calibration_file, metrics_file), mode = "0600")

cat("Neighborhood penetration calibration and cross-date transfer completed.\n")
