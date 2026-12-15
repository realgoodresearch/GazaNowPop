# Re-run current deterministic models and evaluate capped local penetration rates.

library(dplyr)
library(sf)
library(terra)

env <- new.env()
source(here::here(".env"), local = env)
source(here::here("src", "date_utils.R"))
source(here::here("src", "deterministic", "00_data_fun.R"))

analysis_name <- "neighbourhood_penetration_hardcap_all_dates"
analysis_root <- file.path(
  env$wd,
  "out",
  "analysis",
  "single-provider-calibration",
  analysis_name
)
pipeline_root <- file.path(
  analysis_root,
  "pipeline",
  "coastal-tents-v1",
  "exact-100m-v1"
)
data_dir <- file.path(pipeline_root, "data")
private_dir <- file.path(analysis_root, "private")
log_dir <- file.path(private_dir, "logs")
telecom_file <- file.path(env$in_dir, "telecoms", "telecoms_20261214.csv")
date_link_file <- file.path(data_dir, "telecoms_date_link.csv")
governorate_file <- file.path(
  env$in_dir,
  "admin_boundaries",
  "OCHA",
  "Governorates",
  "Governorates_Population_polygons.shp"
)
model_script <- here::here("src", "deterministic", "10_model.R")
population_total <- 2.1e6
hard_cap <- c(0.5, 2.0)
overwrite_summaries <- TRUE

required_inputs <- c(telecom_file, date_link_file, governorate_file, model_script)
if (any(!file.exists(required_inputs))) {
  stop("A required telecom input, date link, boundary, or model script is missing.")
}
if (!file.exists(file.path(data_dir, "nbr_grid.tif")) ||
    !file.exists(file.path(data_dir, "input_vintages.csv"))) {
  stop("Prepare the isolated analysis inputs with current Step 00 before continuing.")
}

dir.create(private_dir, recursive = TRUE, showWarnings = FALSE, mode = "0700")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE, mode = "0700")
Sys.chmod(c(analysis_root, private_dir, log_dir), mode = "0700")

date_links <- read.csv(date_link_file, colClasses = "character")
date_links[] <- lapply(date_links, trimws)
date_links$date <- parse_input_date(date_links$date)
date_links$provider1 <- parse_input_date(date_links$provider1, allow_missing = TRUE)
date_links$provider2 <- parse_input_date(date_links$provider2, allow_missing = TRUE)
valid_links <- !is.na(date_links$date) &
  date_links$date >= as.Date("2025-01-01") &
  !is.na(date_links$provider1) & !is.na(date_links$provider2)
date_links <- date_links[valid_links, , drop = FALSE]
date_links <- date_links[order(date_links$date), , drop = FALSE]
if (!nrow(date_links) || anyDuplicated(date_links$date)) {
  stop("The date-link file must contain unique paired reference dates.")
}
dates <- format(date_links$date, "%Y-%m-%d")

# Retain the detailed QA output privately; use only date-level status in summaries.
quality_detail <- list()
quality_summary <- vector("list", length(dates))
for (i in seq_along(dates)) {
  date <- dates[i]
  result <- tryCatch(
    assess_telecom_inputs(
      input_file = telecom_file,
      date_link_file = date_link_file,
      reference_date = date,
      governorate_file = governorate_file,
      baseline_dates = 3L,
      drop_threshold = 0.20,
      active_providers = c("P1", "P2")
    ),
    error = identity
  )

  if (inherits(result, "error")) {
    quality_summary[[i]] <- data.frame(
      reference_date = date,
      checks_passed = FALSE,
      coverage_warning = NA,
      quality_status = "assessment_error",
      stringsAsFactors = FALSE
    )
  } else {
    quality_detail[[date]] <- result
    quality_summary[[i]] <- data.frame(
      reference_date = date,
      checks_passed = all(result$checks_passed),
      coverage_warning = any(result$drop_flag),
      quality_status = if (all(result$checks_passed)) "pass" else "failed_checks",
      stringsAsFactors = FALSE
    )
  }
}
quality_summary <- do.call(rbind, quality_summary)
quality_file <- file.path(private_dir, "telecom_quality_all_dates.csv")
quality_summary_file <- file.path(private_dir, "telecom_quality_date_status.csv")
if (length(quality_detail)) {
  write.csv(do.call(rbind, quality_detail), quality_file, row.names = FALSE)
  Sys.chmod(quality_file, mode = "0600")
}
write.csv(quality_summary, quality_summary_file, row.names = FALSE)
Sys.chmod(quality_summary_file, mode = "0600")

run_status <- list()
run_index <- 0L
provider_modes <- c("P1+P2", "P1", "P2")
eligible_dates <- quality_summary$reference_date[quality_summary$checks_passed]
total_jobs <- length(eligible_dates) * length(provider_modes)
completed_jobs <- 0L

model_output_dir <- function(date, provider_mode) {
  estimate_root <- if (provider_mode == "P1+P2") {
    pipeline_root
  } else {
    file.path(pipeline_root, paste0("single-", tolower(provider_mode)))
  }
  file.path(estimate_root, "model", date)
}

record_run_status <- function() {
  path <- file.path(private_dir, "model_run_status.csv")
  if (run_index) {
    write.csv(do.call(rbind, run_status[seq_len(run_index)]), path, row.names = FALSE)
    Sys.chmod(path, mode = "0600")
  }
}

for (date in eligible_dates) {
  for (provider_mode in provider_modes) {
    output_dir <- model_output_dir(date, provider_mode)
    required_outputs <- c(
      file.path(output_dir, "population.tif"),
      file.path(output_dir, "mask.tif"),
      file.path(output_dir, "coverage_mask.tif"),
      file.path(output_dir, "telecom_metadata.csv")
    )
    if (provider_mode %in% c("P1", "P1+P2")) {
      required_outputs <- c(required_outputs, file.path(output_dir, "subscribers1.tif"))
    }
    if (provider_mode %in% c("P2", "P1+P2")) {
      required_outputs <- c(required_outputs, file.path(output_dir, "subscribers2.tif"))
    }

    existing_complete <- all(file.exists(required_outputs))
    status <- "completed"
    elapsed_seconds <- 0
    if (existing_complete) {
      metadata <- read.csv(
        file.path(output_dir, "telecom_metadata.csv"),
        colClasses = "character"
      )
      if (nrow(metadata) != 1L || metadata$reference_date != date ||
          metadata$provider_mode != provider_mode) {
        status <- "metadata_mismatch"
      } else {
        status <- "reused"
      }
    } else {
      log_file <- file.path(
        log_dir,
        paste0("model_", date, "_", gsub("\\+", "_", provider_mode), ".log")
      )
      error_file <- file.path(
        log_dir,
        paste0("model_", date, "_", gsub("\\+", "_", provider_mode), ".err")
      )
      start_time <- proc.time()[["elapsed"]]
      exit_status <- suppressWarnings(system2(
        command = "Rscript",
        args = model_script,
        env = c(
          paste0("GNP_REFERENCE_DATE=", date),
          paste0("GNP_ACTIVE_PROVIDERS=", provider_mode)
        ),
        stdout = log_file,
        stderr = error_file
      ))
      elapsed_seconds <- proc.time()[["elapsed"]] - start_time
      Sys.chmod(c(log_file, error_file)[file.exists(c(log_file, error_file))], mode = "0600")
      if (!identical(as.integer(exit_status), 0L)) {
        status <- "model_failed"
      } else if (!all(file.exists(required_outputs))) {
        status <- "missing_outputs"
      } else {
        metadata <- read.csv(
          file.path(output_dir, "telecom_metadata.csv"),
          colClasses = "character"
        )
        if (nrow(metadata) != 1L || metadata$reference_date != date ||
            metadata$provider_mode != provider_mode) {
          status <- "metadata_mismatch"
        }
      }
    }

    run_index <- run_index + 1L
    run_status[[run_index]] <- data.frame(
      reference_date = date,
      provider_mode = provider_mode,
      status = status,
      elapsed_seconds = elapsed_seconds,
      stringsAsFactors = FALSE
    )
    completed_jobs <- completed_jobs + 1L
    record_run_status()
    if (completed_jobs %% 3L == 0L || completed_jobs == total_jobs) {
      cat("Completed model jobs:", completed_jobs, "of", total_jobs, "\n")
    }
  }
}

run_status <- if (length(run_status)) do.call(rbind, run_status) else data.frame()
successful_status <- c("completed", "reused")
successful_dates <- vapply(eligible_dates, function(date) {
  rows <- run_status[run_status$reference_date == date, , drop = FALSE]
  nrow(rows) == length(provider_modes) && all(rows$status %in% successful_status)
}, logical(1))
successful_dates <- eligible_dates[successful_dates]
if (length(successful_dates) < 2L) {
  stop("Fewer than two dates have complete paired-provider model outputs.")
}

zone_sums <- function(x, zone_values, zone_ids) {
  valid <- !is.na(zone_values) & is.finite(x)
  zone_index <- match(as.integer(zone_values), zone_ids)
  valid <- valid & !is.na(zone_index)
  result <- numeric(length(zone_ids))
  if (!any(valid)) return(result)
  totals <- rowsum(x[valid], group = zone_index[valid], reorder = TRUE)
  result[as.integer(rownames(totals))] <- totals[, 1]
  result
}

read_date_surface <- function(date, provider) {
  joint_dir <- file.path(pipeline_root, "model", date)
  single_dir <- model_output_dir(date, provider)
  required <- c(
    file.path(joint_dir, "population.tif"),
    file.path(joint_dir, "telecom_metadata.csv"),
    file.path(single_dir, "population.tif"),
    file.path(single_dir, "mask.tif"),
    file.path(single_dir, "coverage_mask.tif"),
    file.path(single_dir, paste0("subscribers", if (provider == "P1") "1" else "2", ".tif")),
    file.path(single_dir, "telecom_metadata.csv")
  )
  if (any(!file.exists(required))) stop("A required model output is missing for ", date, ".")

  target_raster <- rast(required[1])
  target_metadata <- read.csv(required[2], colClasses = "character")
  population_raster <- rast(required[3])
  mask_raster <- rast(required[4])
  coverage_raster <- rast(required[5])
  subscribers_raster <- rast(required[6])
  single_metadata <- read.csv(required[7], colClasses = "character")
  if (!compareGeom(
    target_raster,
    population_raster,
    mask_raster,
    coverage_raster,
    subscribers_raster,
    neighbourhood_grid,
    stopOnError = FALSE
  )) stop("Model rasters do not share the prepared grid for ", date, ".")
  if (nrow(target_metadata) != 1L || target_metadata$provider_mode != "P1+P2" ||
      target_metadata$reference_date != date ||
      nrow(single_metadata) != 1L || single_metadata$provider_mode != provider ||
      single_metadata$reference_date != date) {
    stop("Provider or reference-date metadata do not match for ", date, ".")
  }

  target <- values(target_raster, mat = FALSE)
  estimate <- values(population_raster, mat = FALSE)
  mask <- values(mask_raster, mat = FALSE)
  coverage_values <- values(coverage_raster, mat = FALSE)
  subscribers <- values(subscribers_raster, mat = FALSE)
  zone_values <- values(neighbourhood_grid, mat = FALSE)
  valid_model <- is.finite(mask) & !is.na(mask) & !is.na(zone_values)
  covered <- coverage_values == 1
  uncovered <- coverage_values == 0
  if (anyNA(coverage_values[valid_model]) ||
      any(!covered[valid_model] & !uncovered[valid_model])) {
    stop("Coverage mask has invalid values within modelled neighborhoods for ", date, ".")
  }

  model_total <- global(target_raster, "sum", na.rm = TRUE)[[1]]
  estimate_total <- global(population_raster, "sum", na.rm = TRUE)[[1]]
  if (abs(model_total - population_total) > 1 ||
      abs(estimate_total - population_total) > 1) {
    stop("A model total does not match the 2.1 million constraint for ", date, ".")
  }

  covered_housing <- sum(mask[covered & valid_model], na.rm = TRUE)
  uncovered_housing <- sum(mask[uncovered & valid_model], na.rm = TRUE)
  if (!is.finite(covered_housing) || covered_housing <= 0) {
    stop("No positive covered housing is available for ", provider, " on ", date, ".")
  }
  uncovered_population <- if (uncovered_housing == 0) {
    0
  } else {
    population_total / (1 + covered_housing / uncovered_housing)
  }
  covered_population <- population_total - uncovered_population
  global_rate <- sum(subscribers, na.rm = TRUE) / covered_population
  if (!is.finite(global_rate) || global_rate <= 0) {
    stop("Invalid global penetration rate for ", provider, " on ", date, ".")
  }
  household_size <- covered_population / covered_housing

  fixed_uncovered <- rep(0, length(mask))
  fixed_uncovered[uncovered & valid_model] <-
    mask[uncovered & valid_model] * household_size
  covered_raw <- rep(0, length(mask))
  covered_raw[covered & valid_model] <-
    subscribers[covered & valid_model] / global_rate
  raw_total <- sum(fixed_uncovered + covered_raw, na.rm = TRUE)
  scale <- population_total / raw_total
  reconstructed <- (fixed_uncovered + covered_raw) * scale
  reconstructed[!valid_model] <- NA_real_
  valid <- is.finite(reconstructed) & is.finite(estimate)
  if (!any(valid) || max(abs(reconstructed[valid] - estimate[valid])) > 0.1) {
    stop("Single-provider output does not match its penetration reconstruction for ", date, ".")
  }

  zone_ids <- sort(unique(as.integer(zone_values[!is.na(zone_values)])))
  target_by_zone <- zone_sums(target, zone_values, zone_ids)
  if (abs(sum(target_by_zone) - population_total) > 1) {
    stop("Neighbourhood grid does not cover the two-provider population for ", date, ".")
  }

  list(
    date = date,
    provider = provider,
    zone_ids = zone_ids,
    target_by_zone = target_by_zone,
    fixed_by_zone = zone_sums(fixed_uncovered, zone_values, zone_ids),
    covered_by_zone = zone_sums(covered_raw, zone_values, zone_ids),
    subscribers_by_zone = zone_sums(
      ifelse(covered & valid_model, subscribers, 0),
      zone_values,
      zone_ids
    ),
    baseline_by_zone = zone_sums(estimate, zone_values, zone_ids),
    global_rate = global_rate,
    provider1_date = target_metadata$provider1_date,
    provider2_date = target_metadata$provider2_date
  )
}

input_vintages <- read.csv(file.path(data_dir, "input_vintages.csv"), colClasses = "character")
if (nrow(input_vintages) != 1L ||
    input_vintages$grid_version != "exact-100m-v1" ||
    input_vintages$coverage_version != "coastal-tents-v1" ||
    input_vintages$tent_date != "2026-07-01") {
  stop("The isolated workflow did not use the intended grid, coverage, and tent vintage.")
}
neighbourhood_grid <- rast(file.path(data_dir, "nbr_grid.tif"))

surfaces <- setNames(vector("list", length(successful_dates)), successful_dates)
manifest_rows <- list()
for (date in successful_dates) {
  surfaces[[date]] <- list(
    P1 = read_date_surface(date, "P1"),
    P2 = read_date_surface(date, "P2")
  )
  manifest_rows[[date]] <- data.frame(
    reference_date = date,
    provider1_observation_date = surfaces[[date]]$P1$provider1_date,
    provider2_observation_date = surfaces[[date]]$P1$provider2_date,
    telecom_file = input_vintages$telecom_file,
    input_preparation_reference_date = "2026-06-09",
    tent_file = input_vintages$tent_file,
    tent_date = input_vintages$tent_date,
    building_source = input_vintages$building_source,
    building_layer = input_vintages$building_layer,
    grid_size_m = 100,
    grid_version = input_vintages$grid_version,
    coverage_version = input_vintages$coverage_version,
    provider_modes = paste(provider_modes, collapse = ";"),
    max_tower_radius_km = 2,
    population_total_constraint = population_total,
    telecom_baseline_dates = 3,
    telecom_drop_threshold = 0.20,
    hard_cap_lower = hard_cap[1],
    hard_cap_upper = hard_cap[2],
    pipeline_revision = "e6dd7dc",
    temporary_type_fix = "tower_id_merged stored as character in isolated run worktree",
    stringsAsFactors = FALSE
  )
}

metrics <- list()
rate_rows <- list()
row_id <- 1L
for (provider in c("P1", "P2")) {
  provider_surfaces <- lapply(surfaces, `[[`, provider)
  for (train_date in successful_dates) {
    train <- provider_surfaces[[train_date]]
    base_total <- sum(train$fixed_by_zone + train$covered_by_zone, na.rm = TRUE)
    base_scale <- population_total / base_total
    desired_covered <- train$target_by_zone / base_scale - train$fixed_by_zone
    supported <- is.finite(desired_covered) & desired_covered > 0 &
      is.finite(train$covered_by_zone) & train$covered_by_zone > 0
    raw_adjustment <- rep(1, length(train$zone_ids))
    raw_adjustment[supported] <- train$covered_by_zone[supported] /
      desired_covered[supported]
    if (any(!is.finite(raw_adjustment[supported]) | raw_adjustment[supported] <= 0)) {
      stop("A non-positive local penetration adjustment was derived.")
    }
    capped_adjustment <- pmin(pmax(raw_adjustment, hard_cap[1]), hard_cap[2])
    rate_rows[[row_id]] <- data.frame(
      provider = provider,
      training_date = train_date,
      neighbourhood_id = train$zone_ids,
      global_penetration = train$global_rate,
      raw_adjustment_multiplier = raw_adjustment,
      capped_adjustment_multiplier = capped_adjustment,
      capped_local_penetration = train$global_rate * capped_adjustment,
      supported = supported,
      stringsAsFactors = FALSE
    )

    train_capped <- train$fixed_by_zone + train$covered_by_zone / capped_adjustment
    train_capped <- train_capped * (population_total / sum(train_capped))
    target_train <- train$target_by_zone
    train_difference <- train_capped - target_train
    metrics[[row_id]] <- data.frame(
      provider = provider,
      training_date = train_date,
      comparison_date = train_date,
      period = "training",
      baseline_correlation = cor(train$baseline_by_zone, target_train),
      hard_cap_correlation = cor(train_capped, target_train),
      baseline_total_variation_percent =
        50 * sum(abs(train$baseline_by_zone - target_train)) / population_total,
      hard_cap_total_variation_percent =
        50 * sum(abs(train_difference)) / population_total,
      improvement_percentage_points =
        50 * (sum(abs(train$baseline_by_zone - target_train)) - sum(abs(train_difference))) /
        population_total,
      supported_neighbourhoods = sum(supported),
      unsupported_neighbourhoods = sum(!supported),
      stringsAsFactors = FALSE
    )
    row_id <- row_id + 1L

    for (test_date in setdiff(successful_dates, train_date)) {
      test <- provider_surfaces[[test_date]]
      if (!identical(train$zone_ids, test$zone_ids)) {
        stop("Neighbourhood IDs differ across dates; transfer cannot be aligned safely.")
      }
      adjusted_raw <- test$fixed_by_zone + test$covered_by_zone / capped_adjustment
      adjusted <- adjusted_raw * (population_total / sum(adjusted_raw))
      target <- test$target_by_zone
      baseline_difference <- test$baseline_by_zone - target
      adjusted_difference <- adjusted - target
      metrics[[row_id]] <- data.frame(
        provider = provider,
        training_date = train_date,
        comparison_date = test_date,
        period = "transfer",
        baseline_correlation = cor(test$baseline_by_zone, target),
        hard_cap_correlation = cor(adjusted, target),
        baseline_total_variation_percent =
          50 * sum(abs(baseline_difference)) / population_total,
        hard_cap_total_variation_percent =
          50 * sum(abs(adjusted_difference)) / population_total,
        improvement_percentage_points =
          50 * (sum(abs(baseline_difference)) - sum(abs(adjusted_difference))) /
          population_total,
        supported_neighbourhoods = sum(supported),
        unsupported_neighbourhoods = sum(!supported),
        stringsAsFactors = FALSE
      )
      row_id <- row_id + 1L
    }
  }
}

summary_metrics <- do.call(rbind, metrics)
transfer_metrics <- summary_metrics[summary_metrics$period == "transfer", , drop = FALSE]
summarise_transfer_set <- function(x, quality_subset) {
  do.call(rbind, lapply(split(x, x$provider), function(provider_metrics) {
    data.frame(
      quality_subset = quality_subset,
      provider = provider_metrics$provider[1],
      transfer_pairs = nrow(provider_metrics),
      mean_baseline_total_variation_percent =
        mean(provider_metrics$baseline_total_variation_percent),
      mean_hard_cap_total_variation_percent =
        mean(provider_metrics$hard_cap_total_variation_percent),
      median_baseline_total_variation_percent =
        median(provider_metrics$baseline_total_variation_percent),
      median_hard_cap_total_variation_percent =
        median(provider_metrics$hard_cap_total_variation_percent),
      share_of_transfers_improved =
        mean(provider_metrics$improvement_percentage_points > 0),
      mean_baseline_correlation = mean(provider_metrics$baseline_correlation),
      mean_hard_cap_correlation = mean(provider_metrics$hard_cap_correlation),
      stringsAsFactors = FALSE
    )
  }))
}

summary_all_dates <- summarise_transfer_set(transfer_metrics, "all_passed_inputs")
clean_dates <- quality_summary$reference_date[
  quality_summary$checks_passed & !quality_summary$coverage_warning &
    quality_summary$reference_date %in% successful_dates
]
clean_transfer_metrics <- transfer_metrics[
  transfer_metrics$training_date %in% clean_dates &
    transfer_metrics$comparison_date %in% clean_dates,
  ,
  drop = FALSE
]
if (length(clean_dates) > 1L) {
  summary_clean_dates <- summarise_transfer_set(
    clean_transfer_metrics,
    "passed_no_coverage_warning"
  )
} else {
  summary_clean_dates <- data.frame()
}

write_private_csv <- function(x, filename) {
  path <- file.path(analysis_root, filename)
  if (!overwrite_summaries && file.exists(path)) {
    stop("Analysis summary exists; review before replacing: ", path)
  }
  write.csv(x, path, row.names = FALSE)
  Sys.chmod(path, mode = "0600")
}

write_private_csv(do.call(rbind, manifest_rows), "run_manifest.csv")
write_private_csv(run_status, "model_run_status.csv")
write_private_csv(summary_metrics, "hardcap_transfer_metrics.csv")
write_private_csv(summary_all_dates, "hardcap_transfer_summary.csv")
if (nrow(summary_clean_dates)) {
  write_private_csv(summary_clean_dates, "hardcap_transfer_summary_clean_dates.csv")
}
write_private_csv(do.call(rbind, rate_rows), "local_penetration_adjustments.csv")

cat(
  "Completed date-level QA for", length(dates), "linked pairs;",
  sum(quality_summary$checks_passed), "passed input checks.\n"
)
cat(
  "Completed current-pipeline model runs for", length(successful_dates),
  "dates and", nrow(run_status), "provider modes.\n"
)
cat("Wrote private hard-cap transfer summaries.\n")
