# Compare temporal, fixed-weight, and hierarchical spatial calibration.

rm(list = ls())
gc()

library(terra)

env <- new.env()
source(here::here(".env"), local = env)

population_total <- 2.1e6
hard_cap <- c(0.5, 2.0)
alpha_grid <- seq(0, 1, by = 0.1)
spatial_grid <- c(0, 0.5, 1)
frozen_table_only <- identical(Sys.getenv("GNP_FROZEN_TABLE_ONLY"), "TRUE")
cap_sensitivity_only <- identical(Sys.getenv("GNP_CAP_SENSITIVITY_ONLY"), "TRUE")
recency_weight_only <- identical(Sys.getenv("GNP_RECENCY_WEIGHT_ONLY"), "TRUE")
focused_modes <- c(frozen_table_only, cap_sensitivity_only, recency_weight_only)
if (sum(focused_modes) > 1L) {
  stop("Select only one focused analysis mode per run.")
}
run_full_suite <- !any(focused_modes)
run_frozen_test <- !cap_sensitivity_only && !recency_weight_only
run_cap_sensitivity <- !frozen_table_only && !recency_weight_only
run_recency_test <- !frozen_table_only && !cap_sensitivity_only
source_analysis <- "neighbourhood_penetration_hardcap_all_dates"
analysis_name <- "neighbourhood_penetration_partial_pooling_tests"
calibration_root <- file.path(
  env$wd,
  "out",
  "analysis",
  "single-provider-calibration"
)
source_root <- file.path(calibration_root, source_analysis)
pipeline_root <- file.path(
  source_root,
  "pipeline",
  "coastal-tents-v1",
  "exact-100m-v1"
)
data_dir <- file.path(pipeline_root, "data")
analysis_root <- file.path(calibration_root, analysis_name)
dir.create(analysis_root, recursive = TRUE, showWarnings = FALSE, mode = "0700")
Sys.chmod(analysis_root, mode = "0700")

quality_file <- file.path(source_root, "private", "telecom_quality_date_status.csv")
run_status_file <- file.path(source_root, "private", "model_run_status.csv")
required_files <- c(
  quality_file,
  run_status_file,
  file.path(data_dir, "input_vintages.csv"),
  file.path(data_dir, "nbr_grid.tif"),
  file.path(data_dir, "mun_grid.tif"),
  file.path(data_dir, "gov_grid.tif")
)
if (any(!file.exists(required_files))) {
  stop("The previously prepared, private current-pipeline outputs are incomplete.")
}
source_manifest <- read.csv(
  file.path(source_root, "run_manifest.csv"),
  colClasses = "character"
)
pipeline_revisions <- unique(source_manifest$pipeline_revision)
if (length(pipeline_revisions) != 1L) {
  stop("The source model outputs do not identify one pipeline revision.")
}

quality <- read.csv(quality_file, stringsAsFactors = FALSE)
run_status <- read.csv(run_status_file, stringsAsFactors = FALSE)
quality$reference_date <- as.character(quality$reference_date)
run_status$reference_date <- as.character(run_status$reference_date)
provider_modes <- c("P1+P2", "P1", "P2")
successful_dates <- quality$reference_date[quality$checks_passed]
successful_dates <- successful_dates[vapply(successful_dates, function(date) {
  rows <- run_status[run_status$reference_date == date, , drop = FALSE]
  nrow(rows) == length(provider_modes) &&
    all(rows$provider_mode %in% provider_modes) &&
    all(rows$status %in% c("completed", "reused"))
}, logical(1))]
successful_dates <- sort(successful_dates)
if (length(successful_dates) < 6L) {
  stop("Fewer than six QA-passing dates have complete model outputs.")
}

nbr_grid <- rast(file.path(data_dir, "nbr_grid.tif"))
mun_grid <- rast(file.path(data_dir, "mun_grid.tif"))
gov_grid <- rast(file.path(data_dir, "gov_grid.tif"))
if (!compareGeom(nbr_grid, mun_grid, gov_grid, stopOnError = FALSE)) {
  stop("Administrative grids do not align with one another.")
}
nbr_values <- as.integer(values(nbr_grid, mat = FALSE))
mun_values <- as.integer(values(mun_grid, mat = FALSE))
gov_values <- as.integer(values(gov_grid, mat = FALSE))
zone_ids <- sort(unique(nbr_values[!is.na(nbr_values)]))
municipality_ids <- sort(unique(mun_values[!is.na(mun_values)]))
governorate_ids <- sort(unique(gov_values[!is.na(gov_values)]))

parent_for <- function(child_values, parent_values, child_ids, label) {
  result <- vapply(child_ids, function(child_id) {
    parents <- unique(parent_values[
      child_values == child_id & !is.na(parent_values)
    ])
    if (length(parents) != 1L) {
      stop("A ", label, " does not map to exactly one parent in the prepared grids.")
    }
    parents
  }, integer(1))
  unname(result)
}

municipality_for_zone <- parent_for(
  nbr_values,
  mun_values,
  zone_ids,
  "neighborhood"
)
governorate_for_municipality <- parent_for(
  mun_values,
  gov_values,
  municipality_ids,
  "municipality"
)
governorate_for_zone <- municipality_for_zone |>
  match(municipality_ids) |>
  (function(index) governorate_for_municipality[index])()
municipality_index <- match(municipality_for_zone, municipality_ids)
governorate_index <- match(governorate_for_zone, governorate_ids)
municipality_governorate_index <- match(
  governorate_for_municipality,
  governorate_ids
)
if (anyNA(c(municipality_index, governorate_index, municipality_governorate_index))) {
  stop("Administrative hierarchy contains an unmapped zone.")
}

zone_sums <- function(x, zone_values, ids) {
  valid <- !is.na(zone_values) & is.finite(x)
  index <- match(as.integer(zone_values), ids)
  valid <- valid & !is.na(index)
  result <- numeric(length(ids))
  if (any(valid)) {
    totals <- rowsum(x[valid], group = index[valid], reorder = TRUE)
    result[as.integer(rownames(totals))] <- totals[, 1]
  }
  result
}

group_means <- function(x, group_index, group_count) {
  totals <- rowsum(x, group_index, reorder = TRUE)
  counts <- tabulate(group_index, nbins = group_count)
  result <- numeric(group_count)
  result[as.integer(rownames(totals))] <- totals[, 1] /
    counts[as.integer(rownames(totals))]
  result
}

model_output_dir <- function(date, provider) {
  mode_dir <- file.path(pipeline_root, paste0("single-", tolower(provider)))
  file.path(mode_dir, "model", date)
}

read_date_surface <- function(date, provider) {
  joint_dir <- file.path(pipeline_root, "model", date)
  single_dir <- model_output_dir(date, provider)
  subscriber_name <- if (provider == "P1") "subscribers1.tif" else "subscribers2.tif"
  paths <- c(
    file.path(joint_dir, "population.tif"),
    file.path(single_dir, "population.tif"),
    file.path(single_dir, "mask.tif"),
    file.path(single_dir, "coverage_mask.tif"),
    file.path(single_dir, subscriber_name)
  )
  if (any(!file.exists(paths))) stop("A required model raster is missing for a QA-passing date.")
  rasters <- lapply(paths, rast)
  if (!compareGeom(rasters[[1]], rasters[[2]], rasters[[3]], rasters[[4]], rasters[[5]],
                   nbr_grid, mun_grid, gov_grid, stopOnError = FALSE)) {
    stop("A model raster does not align with the prepared analysis grid.")
  }
  target <- values(rasters[[1]], mat = FALSE)
  baseline <- values(rasters[[2]], mat = FALSE)
  mask <- values(rasters[[3]], mat = FALSE)
  coverage <- values(rasters[[4]], mat = FALSE)
  subscribers <- values(rasters[[5]], mat = FALSE)
  valid <- !is.na(nbr_values) & is.finite(mask) & !is.na(mask)
  covered <- coverage == 1
  uncovered <- coverage == 0
  if (anyNA(coverage[valid]) || any(!covered[valid] & !uncovered[valid])) {
    stop("Coverage mask contains invalid values inside a modeled neighborhood.")
  }
  covered_housing <- sum(mask[covered & valid], na.rm = TRUE)
  uncovered_housing <- sum(mask[uncovered & valid], na.rm = TRUE)
  if (!is.finite(covered_housing) || covered_housing <= 0) {
    stop("A provider-date has no positive covered housing.")
  }
  uncovered_population <- if (uncovered_housing == 0) 0 else
    population_total / (1 + covered_housing / uncovered_housing)
  covered_population <- population_total - uncovered_population
  global_rate <- sum(subscribers, na.rm = TRUE) / covered_population
  household_size <- covered_population / covered_housing
  fixed <- numeric(length(mask))
  fixed[uncovered & valid] <- mask[uncovered & valid] * household_size
  covered_raw <- numeric(length(mask))
  covered_raw[covered & valid] <- subscribers[covered & valid] / global_rate

  target_by_zone <- zone_sums(target, nbr_values, zone_ids)
  fixed_by_zone <- zone_sums(fixed, nbr_values, zone_ids)
  covered_by_zone <- zone_sums(covered_raw, nbr_values, zone_ids)
  baseline_by_zone <- zone_sums(baseline, nbr_values, zone_ids)
  if (abs(sum(target_by_zone) - population_total) > 1 ||
      abs(sum(baseline_by_zone) - population_total) > 1) {
    stop("A model total does not conserve the 2.1 million constraint.")
  }
  scale <- population_total / sum(fixed_by_zone + covered_by_zone)
  desired_covered <- target_by_zone / scale - fixed_by_zone
  supported <- is.finite(desired_covered) & desired_covered > 0 &
    is.finite(covered_by_zone) & covered_by_zone > 0
  factor <- rep(NA_real_, length(zone_ids))
  factor[supported] <- covered_by_zone[supported] / desired_covered[supported]
  if (any(!is.finite(factor[supported]) | factor[supported] <= 0)) {
    stop("A non-positive local penetration adjustment was derived.")
  }
  list(
    date = date,
    provider = provider,
    target = target_by_zone,
    baseline = baseline_by_zone,
    fixed = fixed_by_zone,
    covered = covered_by_zone,
    factor = factor,
    supported = supported
  )
}

surfaces <- setNames(vector("list", length(successful_dates)), successful_dates)
for (date in successful_dates) {
  surfaces[[date]] <- list(
    P1 = read_date_surface(date, "P1"),
    P2 = read_date_surface(date, "P2")
  )
}

mean_log_factor <- function(provider, dates) {
  if (!length(dates)) return(rep(0, length(zone_ids)))
  matrix_values <- do.call(rbind, lapply(dates, function(date) {
    log(surfaces[[date]][[provider]]$factor)
  }))
  result <- colMeans(matrix_values, na.rm = TRUE)
  result[!is.finite(result)] <- 0
  result
}

capped_mean_factor <- function(provider, dates, cap = hard_cap) {
  matrix_values <- do.call(rbind, lapply(dates, function(date) {
    factor <- surfaces[[date]][[provider]]$factor
    factor[!is.finite(factor)] <- 1
    pmin(pmax(factor, cap[1]), cap[2])
  }))
  result <- colMeans(matrix_values, na.rm = TRUE)
  result[!is.finite(result)] <- 1
  log(result)
}

weighted_capped_mean_factor <- function(
  provider,
  dates,
  target_date,
  half_life_days = NULL,
  cap = hard_cap
) {
  if (!length(dates)) return(rep(0, length(zone_ids)))
  matrix_values <- do.call(rbind, lapply(dates, function(date) {
    factor <- surfaces[[date]][[provider]]$factor
    factor[!is.finite(factor)] <- 1
    pmin(pmax(factor, cap[1]), cap[2])
  }))
  weights <- if (is.null(half_life_days)) {
    rep(1, length(dates))
  } else {
    elapsed_days <- as.numeric(as.Date(target_date) - as.Date(dates))
    if (any(elapsed_days < 0)) {
      stop("Recency weights cannot use calibration dates after the target date.")
    }
    2^(-elapsed_days / half_life_days)
  }
  result <- colSums(matrix_values * weights) / sum(weights)
  result[!is.finite(result)] <- 1
  log(result)
}

predict_zone <- function(surface, log_factor) {
  adjusted <- surface$fixed + surface$covered / exp(log_factor)
  adjusted * (population_total / sum(adjusted))
}

total_variation <- function(prediction, target) {
  50 * sum(abs(prediction - target)) / population_total
}

correlation <- function(prediction, target) {
  suppressWarnings(cor(prediction, target))
}

spatial_log_factor <- function(log_effect, variant, parameter) {
  municipality_effect <- group_means(
    log_effect,
    municipality_index,
    length(municipality_ids)
  )
  governorate_effect <- group_means(
    municipality_effect,
    municipality_governorate_index,
    length(governorate_ids)
  )
  if (variant == "full_hierarchy") {
    a <- parameter[1]
    b <- parameter[2]
    c <- parameter[3]
    parent_effect <- b * municipality_effect +
      (1 - b) * c * governorate_effect
    return(a * log_effect + (1 - a) * parent_effect[municipality_index])
  }
  if (variant == "via_municipality") {
    return(parameter[1] * log_effect +
      (1 - parameter[1]) * parameter[2] * municipality_effect[municipality_index])
  }
  if (variant == "via_governorate") {
    return(parameter[1] * log_effect +
      (1 - parameter[1]) * parameter[2] * governorate_effect[governorate_index])
  }
  if (variant == "direct_global") return(parameter[1] * log_effect)
  stop("Unknown spatial pooling variant.")
}

candidate_parameters <- list(
  full_hierarchy = expand.grid(
    neighbourhood_to_municipality = spatial_grid,
    municipality_to_governorate = spatial_grid,
    governorate_to_global = spatial_grid
  ),
  via_municipality = expand.grid(
    neighbourhood_to_parent = spatial_grid,
    municipality_to_global = spatial_grid
  ),
  via_governorate = expand.grid(
    neighbourhood_to_parent = spatial_grid,
    governorate_to_global = spatial_grid
  ),
  direct_global = data.frame(neighbourhood_to_global = spatial_grid)
)

fit_and_score <- function(provider, test_dates, scheme, quality_subset) {
  worker <- function(test_date) {
    test_index <- match(test_date, successful_dates)
    if (scheme == "forward") {
      training_dates <- successful_dates[seq_len(test_index - 1L)]
    } else {
      training_dates <- setdiff(successful_dates, test_date)
    }
    if (!length(training_dates)) return(NULL)

    inner_dates <- training_dates
    alpha_errors <- lapply(alpha_grid, function(x) matrix(NA_real_,
      nrow = length(inner_dates), ncol = length(zone_ids)))
    alpha_scores <- rep(NA_real_, length(alpha_grid))
    spatial_scores <- lapply(names(candidate_parameters), function(x) {
      rep(NA_real_, nrow(candidate_parameters[[x]]))
    })
    names(spatial_scores) <- names(candidate_parameters)
    spatial_errors <- lapply(names(candidate_parameters), function(x) {
      lapply(seq_len(nrow(candidate_parameters[[x]])), function(i) {
        numeric(length(inner_dates))
      })
    })
    names(spatial_errors) <- names(candidate_parameters)

    for (inner_index in seq_along(inner_dates)) {
      validation_date <- inner_dates[inner_index]
      inner_training <- setdiff(training_dates, validation_date)
      inner_surface <- surfaces[[validation_date]][[provider]]
      log_effect <- mean_log_factor(provider, inner_training)
      for (alpha_index in seq_along(alpha_grid)) {
        prediction <- predict_zone(inner_surface, alpha_grid[alpha_index] * log_effect)
        difference <- prediction - inner_surface$target
        alpha_errors[[alpha_index]][inner_index, ] <- abs(difference)
        alpha_scores[alpha_index] <- if (is.na(alpha_scores[alpha_index])) {
          total_variation(prediction, inner_surface$target)
        } else alpha_scores[alpha_index] + total_variation(prediction, inner_surface$target)
      }
      for (variant in names(candidate_parameters)) {
        params <- candidate_parameters[[variant]]
        for (candidate_index in seq_len(nrow(params))) {
          parameter <- as.numeric(params[candidate_index, , drop = TRUE])
          pooled_log <- spatial_log_factor(log_effect, variant, parameter)
          prediction <- predict_zone(inner_surface, pooled_log)
          spatial_errors[[variant]][[candidate_index]][inner_index] <-
            total_variation(prediction, inner_surface$target)
        }
      }
    }
    alpha_scores <- alpha_scores / length(inner_dates)
    selected_alpha <- alpha_grid[which.min(alpha_scores)]
    selected_local_alpha <- vapply(seq_along(zone_ids), function(zone_index) {
      local_scores <- vapply(alpha_errors, function(error_matrix) {
        mean(error_matrix[, zone_index], na.rm = TRUE)
      }, numeric(1))
      alpha_grid[which.min(local_scores)]
    }, numeric(1))

    test_surface <- surfaces[[test_date]][[provider]]
    baseline_tv <- total_variation(test_surface$baseline, test_surface$target)
    baseline_cor <- correlation(test_surface$baseline, test_surface$target)
    output <- list()
    add_result <- function(method, prediction, parameters = NA_character_) {
      output[[length(output) + 1L]] <<- data.frame(
        quality_subset = quality_subset,
        validation_scheme = scheme,
        provider = provider,
        test_date = test_date,
        training_dates = length(training_dates),
        method = method,
        baseline_total_variation_percent = baseline_tv,
        total_variation_percent = total_variation(prediction, test_surface$target),
        baseline_correlation = baseline_cor,
        correlation = correlation(prediction, test_surface$target),
        improvement_percentage_points = baseline_tv -
          total_variation(prediction, test_surface$target),
        tuned_parameters = parameters,
        stringsAsFactors = FALSE
      )
    }

    add_result("uncalibrated", test_surface$baseline)
    add_result("temporal_unpooled", predict_zone(
      test_surface,
      mean_log_factor(provider, training_dates)
    ))
    add_result("temporal_tuned_global_weight", predict_zone(
      test_surface,
      selected_alpha * mean_log_factor(provider, training_dates)
    ), paste0("alpha=", selected_alpha))
    add_result("temporal_fixed_neighbourhood_weights", predict_zone(
      test_surface,
      selected_local_alpha * mean_log_factor(provider, training_dates)
    ), paste0("alpha_range=", min(selected_local_alpha), "..", max(selected_local_alpha)))
    add_result("temporal_hard_cap", predict_zone(
      test_surface,
      capped_mean_factor(provider, training_dates)
    ))

    for (variant in names(candidate_parameters)) {
      scores <- vapply(spatial_errors[[variant]], mean, numeric(1), na.rm = TRUE)
      selected_index <- which.min(scores)
      selected_parameter <- as.numeric(
        candidate_parameters[[variant]][selected_index, , drop = TRUE]
      )
      fitted_log <- mean_log_factor(provider, training_dates)
      prediction <- predict_zone(
        test_surface,
        spatial_log_factor(fitted_log, variant, selected_parameter)
      )
      parameter_text <- paste(
        names(candidate_parameters[[variant]]),
        selected_parameter,
        sep = "=",
        collapse = ";"
      )
      add_result(paste0("temporal_spatial_", variant), prediction, parameter_text)
      if (variant == "full_hierarchy") {
        neighbourhood_weight <- selected_parameter[1]
        municipality_weight <- selected_parameter[2]
        governorate_weight <- selected_parameter[3]
        output$hierarchy_parameters <- data.frame(
          quality_subset = quality_subset,
          validation_scheme = scheme,
          provider = provider,
          test_date = test_date,
          neighbourhood_to_municipality = neighbourhood_weight,
          municipality_to_governorate = municipality_weight,
          governorate_to_global = governorate_weight,
          stringsAsFactors = FALSE
        )
      }
    }

    output$fixed_weights <- data.frame(
      quality_subset = quality_subset,
      validation_scheme = scheme,
      provider = provider,
      training_cutoff = if (scheme == "forward") max(training_dates) else "all_other_dates",
      neighbourhood_id = zone_ids,
      pooling_weight = selected_local_alpha,
      stringsAsFactors = FALSE
    )
    do.call(rbind, output[!names(output) %in% c("fixed_weights", "hierarchy_parameters")]) |>
      list(metrics = _, fixed_weights = output$fixed_weights,
           hierarchy_parameters = output$hierarchy_parameters)
  }

  n_cores <- max(1L, min(8L, parallel::detectCores() - 1L, length(test_dates)))
  parallel::mclapply(
    test_dates,
    worker,
    mc.cores = n_cores,
    mc.preschedule = FALSE
  )
}

all_dates <- successful_dates
warning_free_dates <- quality$reference_date[
  quality$checks_passed & !quality$coverage_warning &
    quality$reference_date %in% successful_dates
]
date_sets <- list(
  all_passed_inputs = all_dates,
  passed_no_coverage_warning = warning_free_dates
)
if (run_full_suite) {
  results <- list()
  fixed_weight_rows <- list()
  hierarchy_parameter_rows <- list()
  result_index <- 1L

  for (quality_subset in names(date_sets)) {
    selected_dates <- date_sets[[quality_subset]]
    if (length(selected_dates) < 6L) next
    first_test_index <- 5L
    forward_dates <- selected_dates[seq.int(first_test_index, length(selected_dates))]
    schemes <- list(
      forward = forward_dates,
      leave_one_date_out = selected_dates
    )
    for (scheme in names(schemes)) {
      test_dates <- schemes[[scheme]]
      for (provider in c("P1", "P2")) {
        cat("Running", quality_subset, scheme, provider, "with",
            min(8L, parallel::detectCores() - 1L, length(test_dates)),
            "workers and", length(test_dates), "held-out dates.\n")
        fold_results <- fit_and_score(provider, test_dates, scheme, quality_subset)
        for (fold in fold_results) {
          results[[result_index]] <- fold$metrics
          result_index <- result_index + 1L
          fixed_weight_rows[[length(fixed_weight_rows) + 1L]] <- fold$fixed_weights
          if (!is.null(fold$hierarchy_parameters)) {
            hierarchy_parameter_rows[[length(hierarchy_parameter_rows) + 1L]] <-
              fold$hierarchy_parameters
          }
        }
      }
    }
  }

  metrics <- do.call(rbind, results)
  summary <- do.call(rbind, lapply(
    split(metrics, interaction(metrics$quality_subset,
                               metrics$validation_scheme,
                               metrics$provider,
                               metrics$method,
                               drop = TRUE)),
    function(x) data.frame(
      quality_subset = x$quality_subset[1],
      validation_scheme = x$validation_scheme[1],
      provider = x$provider[1],
      method = x$method[1],
      held_out_dates = nrow(x),
      mean_total_variation_percent = mean(x$total_variation_percent),
      median_total_variation_percent = median(x$total_variation_percent),
      share_better_than_uncalibrated = mean(x$improvement_percentage_points > 0),
      mean_correlation = mean(x$correlation, na.rm = TRUE),
      mean_baseline_total_variation_percent = mean(x$baseline_total_variation_percent),
      stringsAsFactors = FALSE
    )
  ))
}

if (run_frozen_test) {
  frozen_metrics <- list()
  frozen_tables <- list()
  table_stability <- list()
  frozen_row_id <- 1L
  table_row_id <- 1L
  stability_row_id <- 1L
  cutoff_fractions <- c(0.50, 2 / 3, 0.80)
  frozen_output_dir <- analysis_root
  dir.create(frozen_output_dir, recursive = TRUE, showWarnings = FALSE, mode = "0700")
  Sys.chmod(frozen_output_dir, mode = "0700")

  for (quality_subset in names(date_sets)) {
  selected_dates <- date_sets[[quality_subset]]
  if (length(selected_dates) < 8L) next
  cutoff_counts <- unique(pmax(4L, floor(length(selected_dates) * cutoff_fractions)))
  cutoff_counts <- cutoff_counts[cutoff_counts < length(selected_dates)]
  for (provider in c("P1", "P2")) {
    provider_tables <- list()
    for (cutoff_count in cutoff_counts) {
      calibration_dates <- selected_dates[seq_len(cutoff_count)]
      test_dates <- selected_dates[seq.int(cutoff_count + 1L, length(selected_dates))]
      cutoff_date <- max(calibration_dates)
      frozen_log_factor <- capped_mean_factor(provider, calibration_dates)
      provider_tables[[as.character(cutoff_count)]] <- frozen_log_factor
      frozen_tables[[table_row_id]] <- data.frame(
        quality_subset = quality_subset,
        provider = provider,
        calibration_cutoff = cutoff_date,
        calibration_dates = cutoff_count,
        neighbourhood_id = zone_ids,
        frozen_multiplier = exp(frozen_log_factor),
        stringsAsFactors = FALSE
      )
      table_row_id <- table_row_id + 1L

      evaluate_frozen_date <- function(test_date) {
        test_surface <- surfaces[[test_date]][[provider]]
        date_index <- match(test_date, selected_dates)
        prior_dates <- selected_dates[seq_len(date_index - 1L)]
        rolling_log_factor <- capped_mean_factor(provider, prior_dates)
        predictions <- list(
          uncalibrated = test_surface$baseline,
          frozen_table = predict_zone(test_surface, frozen_log_factor),
          rolling_hard_cap = predict_zone(test_surface, rolling_log_factor)
        )
        do.call(rbind, lapply(names(predictions), function(method) {
          prediction <- predictions[[method]]
          data.frame(
            quality_subset = quality_subset,
            provider = provider,
            calibration_cutoff = cutoff_date,
            calibration_dates = cutoff_count,
            test_date = test_date,
            method = method,
            total_variation_percent = total_variation(prediction, test_surface$target),
            baseline_total_variation_percent = total_variation(
              test_surface$baseline,
              test_surface$target
            ),
            stringsAsFactors = FALSE
          )
        }))
      }

      n_cores <- max(1L, min(8L, parallel::detectCores() - 1L, length(test_dates)))
      date_results <- parallel::mclapply(
        test_dates,
        evaluate_frozen_date,
        mc.cores = n_cores,
        mc.preschedule = FALSE
      )
      frozen_metrics[[frozen_row_id]] <- do.call(rbind, date_results)
      frozen_row_id <- frozen_row_id + 1L
      cat("Evaluated frozen table for", quality_subset, provider,
          "with", cutoff_count, "calibration dates and", length(test_dates),
          "held-out dates.\n")
    }
    if (length(provider_tables) > 1L) {
      pairs <- combn(names(provider_tables), 2, simplify = FALSE)
      for (pair in pairs) {
        first_factor <- provider_tables[[pair[1]]]
        second_factor <- provider_tables[[pair[2]]]
        table_stability[[stability_row_id]] <- data.frame(
          quality_subset = quality_subset,
          provider = provider,
          first_calibration_dates = as.integer(pair[1]),
          second_calibration_dates = as.integer(pair[2]),
          multiplier_correlation = cor(first_factor, second_factor),
          median_absolute_log_difference = median(abs(first_factor - second_factor)),
          stringsAsFactors = FALSE
        )
        stability_row_id <- stability_row_id + 1L
      }
    }
  }
  }

  frozen_metrics <- do.call(rbind, frozen_metrics)
  frozen_summary <- do.call(rbind, lapply(
  split(frozen_metrics, interaction(
    frozen_metrics$quality_subset,
    frozen_metrics$provider,
    frozen_metrics$calibration_dates,
    frozen_metrics$method,
    drop = TRUE
  )),
  function(x) data.frame(
    quality_subset = x$quality_subset[1],
    provider = x$provider[1],
    calibration_cutoff = x$calibration_cutoff[1],
    calibration_dates = x$calibration_dates[1],
    method = x$method[1],
    test_dates = nrow(x),
    mean_total_variation_percent = mean(x$total_variation_percent),
    median_total_variation_percent = median(x$total_variation_percent),
    mean_improvement_vs_uncalibrated = mean(
      x$baseline_total_variation_percent - x$total_variation_percent
    ),
    stringsAsFactors = FALSE
  )
  ))
}

if (run_cap_sensitivity) {
  cap_grid <- list(
    cap_0_50_2_00 = c(0.50, 2.00),
    cap_0_67_1_50 = c(0.67, 1.50),
    cap_0_33_3_00 = c(0.33, 3.00)
  )
  cap_output_dir <- analysis_root
  dir.create(cap_output_dir, recursive = TRUE, showWarnings = FALSE, mode = "0700")
  Sys.chmod(cap_output_dir, mode = "0700")
  cap_metrics <- list()
  cap_row_id <- 1L

  for (quality_subset in names(date_sets)) {
    selected_dates <- date_sets[[quality_subset]]
    if (length(selected_dates) < 6L) next
    test_dates <- selected_dates[seq.int(5L, length(selected_dates))]
    for (cap_name in names(cap_grid)) {
      cap <- cap_grid[[cap_name]]
      worker <- function(test_date) {
        test_surface <- surfaces[[test_date]]$P2
        date_index <- match(test_date, selected_dates)
        training_dates <- selected_dates[seq_len(date_index - 1L)]
        log_factor <- capped_mean_factor("P2", training_dates, cap = cap)
        prediction <- predict_zone(test_surface, log_factor)
        data.frame(
          quality_subset = quality_subset,
          provider = "P2",
          cap_name = cap_name,
          cap_lower = cap[1],
          cap_upper = cap[2],
          training_dates = length(training_dates),
          test_date = test_date,
          baseline_total_variation_percent = total_variation(
            test_surface$baseline,
            test_surface$target
          ),
          calibrated_total_variation_percent = total_variation(
            prediction,
            test_surface$target
          ),
          stringsAsFactors = FALSE
        )
      }
      n_cores <- max(1L, min(8L, parallel::detectCores() - 1L, length(test_dates)))
      cap_metrics[[cap_row_id]] <- do.call(rbind, parallel::mclapply(
        test_dates,
        worker,
        mc.cores = n_cores,
        mc.preschedule = FALSE
      ))
      cap_row_id <- cap_row_id + 1L
      cat("Evaluated", cap_name, "for", quality_subset,
          "on", length(test_dates), "forward holdouts.\n")
    }
  }

  cap_metrics <- do.call(rbind, cap_metrics)
  cap_summary <- do.call(rbind, lapply(
    split(cap_metrics, interaction(cap_metrics$quality_subset,
                                   cap_metrics$cap_name,
                                   drop = TRUE)),
    function(x) data.frame(
      quality_subset = x$quality_subset[1],
      provider = "P2",
      cap_name = x$cap_name[1],
      cap_lower = x$cap_lower[1],
      cap_upper = x$cap_upper[1],
      held_out_dates = nrow(x),
      mean_baseline_total_variation_percent =
        mean(x$baseline_total_variation_percent),
      mean_calibrated_total_variation_percent =
        mean(x$calibrated_total_variation_percent),
      mean_improvement_percentage_points = mean(
        x$baseline_total_variation_percent -
          x$calibrated_total_variation_percent
      ),
      share_better_than_uncalibrated = mean(
        x$calibrated_total_variation_percent <
          x$baseline_total_variation_percent
      ),
      stringsAsFactors = FALSE
    )
  ))
}

if (run_recency_test) {
  half_life_days <- list(
    equal_weight = NULL,
    half_life_3_months = 90,
    half_life_6_months = 180,
    half_life_12_months = 365
  )
  recency_output_dir <- analysis_root
  dir.create(recency_output_dir, recursive = TRUE, showWarnings = FALSE, mode = "0700")
  Sys.chmod(recency_output_dir, mode = "0700")
  recency_metrics <- list()
  recency_row_id <- 1L
  selected_half_life_rows <- list()
  selected_half_life_id <- 1L

  for (quality_subset in names(date_sets)) {
    selected_dates <- date_sets[[quality_subset]]
    if (length(selected_dates) < 6L) next
    test_dates <- selected_dates[seq.int(5L, length(selected_dates))]
    for (provider in c("P1", "P2")) {

      worker <- function(test_date) {
        date_index <- match(test_date, selected_dates)
        training_dates <- selected_dates[seq_len(date_index - 1L)]
        test_surface <- surfaces[[test_date]][[provider]]
        predictions <- list(uncalibrated = test_surface$baseline)
        for (candidate in names(half_life_days)) {
          factor <- weighted_capped_mean_factor(
            provider = provider,
            dates = training_dates,
            target_date = test_date,
            half_life_days = half_life_days[[candidate]]
          )
          predictions[[candidate]] <- predict_zone(test_surface, factor)
        }

        inner_dates <- if (length(training_dates) >= 5L) {
          training_dates[seq.int(5L, length(training_dates))]
        } else {
          character()
        }
        inner_scores <- setNames(rep(0, length(half_life_days)), names(half_life_days))
        if (length(inner_dates)) {
          for (validation_date in inner_dates) {
            validation_index <- match(validation_date, training_dates)
            inner_training <- training_dates[seq_len(validation_index - 1L)]
            validation_surface <- surfaces[[validation_date]][[provider]]
            for (candidate in names(half_life_days)) {
              factor <- weighted_capped_mean_factor(
                provider = provider,
                dates = inner_training,
                target_date = validation_date,
                half_life_days = half_life_days[[candidate]]
              )
              prediction <- predict_zone(validation_surface, factor)
              inner_scores[candidate] <- inner_scores[candidate] +
                total_variation(prediction, validation_surface$target)
            }
          }
          inner_scores <- inner_scores / length(inner_dates)
          selected_candidate <- names(which.min(inner_scores))
        } else {
          selected_candidate <- "equal_weight"
        }
        predictions$tuned_recency <- predictions[[selected_candidate]]

        test_metrics <- do.call(rbind, lapply(names(predictions), function(method) {
          data.frame(
          quality_subset = quality_subset,
          provider = provider,
          method = method,
          test_date = test_date,
          training_dates = length(training_dates),
          total_variation_percent = total_variation(
            predictions[[method]],
            test_surface$target
          ),
          baseline_total_variation_percent = total_variation(
            test_surface$baseline,
            test_surface$target
          ),
          selected_half_life = if (method == "tuned_recency") selected_candidate else NA_character_,
          stringsAsFactors = FALSE
          )
        }))
        list(
          metrics = test_metrics,
          selection = data.frame(
            quality_subset = quality_subset,
            provider = provider,
            test_date = test_date,
            training_dates = length(training_dates),
            selected_half_life = selected_candidate,
            inner_validation_dates = length(inner_dates),
            stringsAsFactors = FALSE
          )
        )
      }

      n_cores <- max(1L, min(8L, parallel::detectCores() - 1L, length(test_dates)))
      folds <- parallel::mclapply(
        test_dates,
        worker,
        mc.cores = n_cores,
        mc.preschedule = FALSE
      )
      for (fold in folds) {
        recency_metrics[[recency_row_id]] <- fold$metrics
        recency_row_id <- recency_row_id + 1L
        selected_half_life_rows[[selected_half_life_id]] <- fold$selection
        selected_half_life_id <- selected_half_life_id + 1L
      }
      cat("Evaluated", provider, "recency weighting for", quality_subset,
          "on", length(test_dates), "forward holdouts.\n")
    }
  }

  recency_metrics <- do.call(rbind, recency_metrics)
  selected_half_life <- do.call(rbind, selected_half_life_rows)
  recency_summary <- do.call(rbind, lapply(
    split(recency_metrics, interaction(recency_metrics$quality_subset,
                                       recency_metrics$provider,
                                       recency_metrics$method,
                                       drop = TRUE)),
    function(x) data.frame(
      quality_subset = x$quality_subset[1],
      provider = x$provider[1],
      method = x$method[1],
      held_out_dates = nrow(x),
      mean_total_variation_percent = mean(x$total_variation_percent),
      median_total_variation_percent = median(x$total_variation_percent),
      mean_improvement_vs_uncalibrated = mean(
        x$baseline_total_variation_percent - x$total_variation_percent
      ),
      share_better_than_uncalibrated = mean(
        x$total_variation_percent < x$baseline_total_variation_percent
      ),
      stringsAsFactors = FALSE
    )
  ))
}

write_private_csv <- function(x, filename) {
  path <- file.path(analysis_root, filename)
  if (file.exists(path)) {
    stop("Private analysis output already exists; review before replacing: ", path)
  }
  write.csv(x, path, row.names = FALSE)
  Sys.chmod(path, mode = "0600")
}

manifest <- data.frame(
  analysis = analysis_name,
  source_pipeline = source_analysis,
  source_pipeline_revision = pipeline_revisions,
  telecom_file = unique(source_manifest$telecom_file)[1],
  tent_file = unique(source_manifest$tent_file)[1],
  building_source = unique(source_manifest$building_source)[1],
  building_layer = unique(source_manifest$building_layer)[1],
  successful_dates = length(successful_dates),
  warning_free_dates = length(warning_free_dates),
  grid_version = "exact-100m-v1",
  coverage_version = "coastal-tents-v1",
  tent_date = "2026-07-01",
  population_total_constraint = population_total,
  temporal_alpha_candidates = paste(alpha_grid, collapse = ";"),
  spatial_alpha_candidates = paste(spatial_grid, collapse = ";"),
  hard_cap_lower = hard_cap[1],
  hard_cap_upper = hard_cap[2],
  spatial_method = "Equal-neighborhood log-factor means, tuned against held-out two-provider population TV.",
  fixed_weight_method = "Per-neighborhood temporal shrinkage weights selected by inner held-out-date absolute population error.",
  cpu_workers_max = 8L,
  stringsAsFactors = FALSE
)

if (run_full_suite) {
  write_private_csv(manifest, "run_manifest.csv")
  write_private_csv(metrics, "heldout_calibration_metrics.csv")
  write_private_csv(summary, "heldout_calibration_summary.csv")
  write_private_csv(do.call(rbind, fixed_weight_rows), "fixed_neighbourhood_weights_by_fold.csv")
  if (length(hierarchy_parameter_rows)) {
    write_private_csv(do.call(rbind, hierarchy_parameter_rows), "hierarchy_parameters_by_fold.csv")
  }
}

frozen_output <- function(x, filename) {
  path <- file.path(frozen_output_dir, filename)
  if (file.exists(path)) {
    stop("Frozen-table output already exists; review before replacing: ", path)
  }
  write.csv(x, path, row.names = FALSE)
  Sys.chmod(path, mode = "0600")
}
if (run_frozen_test) {
  frozen_output(frozen_metrics, "frozen_table_metrics.csv")
  frozen_output(frozen_summary, "frozen_table_summary.csv")
  frozen_output(do.call(rbind, frozen_tables), "frozen_calibration_tables.csv")
  frozen_output(do.call(rbind, table_stability), "frozen_table_stability.csv")
}

if (run_cap_sensitivity) {
  cap_output <- function(x, filename) {
    path <- file.path(cap_output_dir, filename)
    if (file.exists(path)) {
      stop("Cap-sensitivity output already exists; review before replacing: ", path)
    }
    write.csv(x, path, row.names = FALSE)
    Sys.chmod(path, mode = "0600")
  }
  cap_output(cap_metrics, "cap_sensitivity_metrics.csv")
  cap_output(cap_summary, "cap_sensitivity_summary.csv")
}

if (run_recency_test) {
  recency_output <- function(x, filename) {
    path <- file.path(recency_output_dir, filename)
    if (file.exists(path)) {
      stop("Recency-weight output already exists; review before replacing: ", path)
    }
    write.csv(x, path, row.names = FALSE)
    Sys.chmod(path, mode = "0600")
  }
  recency_output(recency_metrics, "recency_weight_both_providers_metrics.csv")
  recency_output(recency_summary, "recency_weight_both_providers_summary.csv")
  recency_output(selected_half_life, "recency_weight_both_providers_selected_half_life.csv")
}

if (run_full_suite) {
  cat("Completed held-out calibration tests for", length(successful_dates),
      "QA-passing dates; outputs are private under wd/out/analysis/", analysis_name, ".\n", sep = "")
}
if (run_frozen_test) {
  cat("Completed frozen-table tests; outputs are private under wd/out/analysis/",
      "single-provider-calibration/", analysis_name, ".\n", sep = "")
}
if (run_cap_sensitivity) {
  cat("Completed cap-sensitivity tests; outputs are private under wd/out/analysis/",
      "single-provider-calibration/", analysis_name, ".\n", sep = "")
}
if (run_recency_test) {
  cat("Completed recency-weight tests; outputs are private under wd/out/analysis/",
      "single-provider-calibration/", analysis_name, ".\n", sep = "")
}
