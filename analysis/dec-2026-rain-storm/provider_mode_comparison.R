# Compare the primary single-P2 storm change with paired-mode sensitivity.

rm(list = ls())
gc()

set_utf8_locale <- function() {
  for (locale in c("en_US.UTF-8", "C.UTF-8", "UTF-8")) {
    result <- suppressWarnings(Sys.setlocale("LC_CTYPE", locale))
    if (!is.na(result) && result != "") return(invisible(result))
  }
  warning("Could not set a UTF-8 locale; Arabic text may not render correctly.")
  invisible(NULL)
}

set_utf8_locale()
library(dplyr)
library(terra)

env <- new.env()
source(here::here(".env"), local = env)

before_dates <- c("2026-11-22", "2026-11-23", "2026-11-24")
after_dates <- c("2026-12-06", "2026-12-07", "2026-12-08")
all_dates <- c(before_dates, after_dates)
before_reference <- "2026-11-23"
after_reference <- "2026-12-07"

workflow_root <- file.path(
  env$wd,
  "out",
  "deterministic",
  "coastal-tents-v1",
  "exact-100m-v1"
)
mode_roots <- list(
  single_p2 = file.path(workflow_root, "single-p2"),
  paired = workflow_root
)
output_dir <- file.path(
  env$wd,
  "out",
  "analysis",
  "dec-2026-rain-storm",
  "single-p2-primary_p1-p2-sensitivity"
)
expected_outputs <- c(
  "grid_metrics.csv",
  "grid_spatial_pattern.csv",
  "administrative_metrics.csv",
  "effect_magnitude_comparison.csv",
  "daily_population_totals.csv",
  "governorate_comparison.csv",
  "municipality_comparison.csv",
  "neighbourhood_comparison.csv",
  "analysis_metadata.csv"
)
if (file.exists(output_dir) && !dir.exists(output_dir)) {
  stop("Analysis output path exists but is not a directory: ", output_dir)
}
if (dir.exists(output_dir)) {
  unexpected <- setdiff(list.files(output_dir), expected_outputs)
  if (length(unexpected)) {
    stop("Refusing to replace unrecognized files in the analysis output directory: ",
         paste(unexpected, collapse = ", "))
  }
}

admin_levels <- list(
  governorate = list(prefix = "gov", code = "ADM2_PCODE"),
  municipality = list(prefix = "mun", code = "ADM3_PCODE"),
  neighbourhood = list(prefix = "nbr", code = "ADM4_PCODE")
)

result_file <- function(mode, date, filename) {
  file.path(
    mode_roots[[mode]],
    "results",
    date,
    "supplementary_data",
    filename
  )
}

read_metadata <- function(mode, date) {
  path <- result_file(mode, date, paste0("grid_metadata_", date, ".csv"))
  if (!file.exists(path)) stop("Missing grid metadata: ", path)
  metadata <- read.csv(path, colClasses = "character")
  expected_mode <- if (identical(mode, "single_p2")) "P2" else "P1+P2"
  expected_method <- if (identical(mode, "single_p2")) {
    "single_provider_recency_weighted_cap"
  } else {
    "two_provider_baseline"
  }
  if (nrow(metadata) != 1L ||
      !identical(metadata$reference_date, date) ||
      !identical(metadata$provider_mode, expected_mode) ||
      !identical(metadata$grid_version, "exact-100m-v1") ||
      !identical(metadata$coverage_version, "coastal-tents-v1") ||
      !identical(metadata$population_estimation_method, expected_method)) {
    stop("Grid metadata does not match the selected mode and date: ", mode, ", ", date)
  }
  metadata
}

read_grid <- function(mode, date) {
  path <- result_file(mode, date, paste0("pop_grid_", date, ".tif"))
  if (!file.exists(path)) stop("Missing population grid: ", path)
  raster <- rast(path)
  if (nlyr(raster) != 1L) stop("Expected one population layer: ", path)
  metadata <- read_metadata(mode, date)
  list(raster = raster, metadata = metadata)
}

read_admin <- function(mode, date, level, spec) {
  path <- result_file(
    mode,
    date,
    paste0("pop_", spec$prefix, "_", date, ".csv")
  )
  if (!file.exists(path)) stop("Missing administrative output: ", path)
  table <- read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  required <- c(spec$code, "pop_raw")
  if (!all(required %in% names(table)) || nrow(table) == 0L ||
      anyDuplicated(table[[spec$code]]) || anyNA(table$pop_raw) ||
      any(!is.finite(table$pop_raw)) || any(table$pop_raw < 0)) {
    stop("Invalid administrative output for ", level, " on ", date, ".")
  }
  table
}

single_p2 <- setNames(lapply(all_dates, function(date) {
  read_grid("single_p2", date)
}), all_dates)
paired_after <- setNames(lapply(after_dates, function(date) {
  read_grid("paired", date)
}), after_dates)

all_rasters <- c(
  lapply(single_p2, `[[`, "raster"),
  lapply(paired_after, `[[`, "raster")
)
reference_grid <- single_p2[[1]]$raster
for (i in seq_along(all_rasters)) {
  if (!compareGeom(reference_grid, all_rasters[[i]], stopOnError = FALSE)) {
    stop("Population grids differ in geometry; the comparison is not valid.")
  }
}

check_same_missing_cells <- function(rasters, label) {
  reference <- rasters[[1]]
  for (i in seq_along(rasters)[-1]) {
    mismatch <- ifel(is.na(reference) == is.na(rasters[[i]]), 0, 1)
    mismatch_count <- global(mismatch, "sum", na.rm = TRUE)[1, 1]
    if (!is.finite(mismatch_count) || mismatch_count != 0) {
      stop("Missing-cell masks differ across dates for ", label, ".")
    }
  }
}

period_mean <- function(rasters, label) {
  check_same_missing_cells(rasters, label)
  stack <- rast(rasters)
  mean(stack, na.rm = FALSE)
}

p2_before <- period_mean(
  lapply(before_dates, function(date) single_p2[[date]]$raster),
  "single-P2 before period"
)
p2_after <- period_mean(
  lapply(after_dates, function(date) single_p2[[date]]$raster),
  "single-P2 after period"
)
paired_after_mean <- period_mean(
  lapply(after_dates, function(date) paired_after[[date]]$raster),
  "P1+P2 after period"
)
p2_change <- p2_after - p2_before
paired_after_difference <- paired_after_mean - p2_after
paired_change <- paired_after_mean - p2_before
change_delta <- paired_change - p2_change

sum_population <- function(raster) {
  global(raster, "sum", na.rm = TRUE)[1, 1]
}

grid_total_variation <- function(a, b) {
  total_a <- sum_population(a)
  total_b <- sum_population(b)
  if (total_a <= 0 || total_b <= 0) return(NA_real_)
  0.5 * sum_population(abs(a / total_a - b / total_b))
}

grid_primary_l1 <- sum_population(abs(p2_change))
grid_mode_effect_l1 <- sum_population(abs(paired_after_difference))
grid_primary_tvd <- grid_total_variation(p2_before, p2_after)
grid_mode_effect_tvd <- grid_total_variation(p2_after, paired_after_mean)

grid_metrics <- data.frame(
  comparison = c(
    "primary_before_single_p2",
    "primary_after_single_p2",
    "primary_change_after_minus_before",
    "sensitivity_after_p1_plus_p2",
    "sensitivity_after_mode_difference_p1_plus_p2_minus_single_p2",
    "sensitivity_alternate_change_p1_plus_p2_after_minus_single_p2_before",
    "sensitivity_change_delta_alternate_minus_primary"
  ),
  total_population = c(
    sum_population(p2_before),
    sum_population(p2_after),
    sum_population(p2_change),
    sum_population(paired_after_mean),
    sum_population(paired_after_difference),
    sum_population(paired_change),
    sum_population(change_delta)
  ),
  stringsAsFactors = FALSE
)
grid_metrics$allocation_total_variation_vs_single_p2_after <- c(
  NA_real_, NA_real_, NA_real_,
  grid_total_variation(paired_after_mean, p2_after),
  NA_real_, NA_real_, NA_real_
)
grid_metrics$absolute_difference_population <- c(
  NA_real_, NA_real_, NA_real_,
  sum_population(abs(paired_after_difference)),
  sum_population(abs(paired_after_difference)),
  sum_population(abs(paired_change)),
  sum_population(abs(change_delta))
)

count_cells <- function(condition) {
  global(ifel(condition, 1, 0), "sum", na.rm = TRUE)[1, 1]
}

grid_spatial_pattern <- data.frame(
  measure = c(
    "primary_change_after_minus_before",
    "paired_after_minus_single_p2_after"
  ),
  net_population_difference = c(
    sum_population(p2_change),
    sum_population(paired_after_difference)
  ),
  sum_absolute_cell_difference = c(
    sum_population(abs(p2_change)),
    sum_population(abs(paired_after_difference))
  ),
  cells_increase_by_more_than_one_person = c(
    count_cells(p2_change > 1),
    count_cells(paired_after_difference > 1)
  ),
  cells_decrease_by_more_than_one_person = c(
    count_cells(p2_change < -1),
    count_cells(paired_after_difference < -1)
  ),
  maximum_absolute_cell_difference = c(
    global(abs(p2_change), "max", na.rm = TRUE)[1, 1],
    global(abs(paired_after_difference), "max", na.rm = TRUE)[1, 1]
  ),
  stringsAsFactors = FALSE
)
daily_totals <- data.frame(
  provider_mode = c(rep("P2", length(all_dates)), rep("P1+P2", length(after_dates))),
  date = c(all_dates, after_dates),
  population_total = c(
    vapply(single_p2, function(x) sum_population(x$raster), numeric(1)),
    vapply(paired_after, function(x) sum_population(x$raster), numeric(1))
  ),
  stringsAsFactors = FALSE
)
if (any(abs(daily_totals$population_total - 2100000) > 0.1)) {
  stop("A daily grid total differs from the expected 2.1 million; inspect inputs.")
}
if (abs(sum_population(p2_change)) > 0.1 ||
    abs(sum_population(paired_change) - sum_population(change_delta) -
          sum_population(p2_change)) > 0.1) {
  stop("Population change totals do not conserve period totals.")
}

admin_details <- list()
admin_metrics <- list()
for (level in names(admin_levels)) {
  spec <- admin_levels[[level]]
  p2_daily <- setNames(lapply(all_dates, function(date) {
    read_admin("single_p2", date, level, spec)
  }), all_dates)
  paired_daily <- setNames(lapply(after_dates, function(date) {
    read_admin("paired", date, level, spec)
  }), after_dates)
  p2_codes <- p2_daily[[1]][[spec$code]]
  for (table in c(p2_daily[-1], paired_daily)) {
    if (!setequal(p2_codes, table[[spec$code]])) {
      stop("Administrative codes differ across dates or provider modes at ", level, ".")
    }
  }

  align_values <- function(tables, dates) {
    do.call(cbind, lapply(dates, function(date) {
      table <- tables[[date]]
      table$pop_raw[match(p2_codes, table[[spec$code]])]
    }))
  }
  p2_values <- align_values(p2_daily, all_dates)
  colnames(p2_values) <- all_dates
  paired_values <- align_values(paired_daily, after_dates)
  colnames(paired_values) <- after_dates

  p2_before_mean <- rowMeans(p2_values[, before_dates, drop = FALSE])
  p2_after_mean <- rowMeans(p2_values[, after_dates, drop = FALSE])
  paired_after_entity_mean <- rowMeans(paired_values)
  primary_change <- p2_after_mean - p2_before_mean
  paired_mode_difference <- paired_after_entity_mean - p2_after_mean
  alternate_change <- paired_after_entity_mean - p2_before_mean
  sensitivity_change_delta <- alternate_change - primary_change

  name_col <- intersect(
    c("ADM4_EN", "ADM3_EN", "ADM2_EN"),
    names(p2_daily[[1]])
  )
  names_table <- p2_daily[[1]][match(p2_codes, p2_daily[[1]][[spec$code]]),
                               c(spec$code, name_col), drop = FALSE]
  detail <- data.frame(
    names_table,
    before_mean_single_p2 = p2_before_mean,
    after_mean_single_p2 = p2_after_mean,
    primary_change = primary_change,
    primary_percent_change = ifelse(
      p2_before_mean > 0,
      100 * primary_change / p2_before_mean,
      NA_real_
    ),
    after_mean_p1_plus_p2 = paired_after_entity_mean,
    after_mode_difference = paired_mode_difference,
    after_mode_difference_percent_of_single_p2 = ifelse(
      p2_after_mean > 0,
      100 * paired_mode_difference / p2_after_mean,
      NA_real_
    ),
    alternate_change_p1_plus_p2_after = alternate_change,
    alternate_percent_change = ifelse(
      p2_before_mean > 0,
      100 * alternate_change / p2_before_mean,
      NA_real_
    ),
    sensitivity_change_delta = sensitivity_change_delta,
    percent_change_delta_percentage_points = ifelse(
      p2_before_mean > 0,
      100 * sensitivity_change_delta / p2_before_mean,
      NA_real_
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  detail <- detail[order(-abs(detail$primary_change)), ]
  admin_details[[level]] <- detail

  total_before <- sum(p2_before_mean)
  total_p2_after <- sum(p2_after_mean)
  total_paired_after <- sum(paired_after_entity_mean)
  total_variation <- if (total_p2_after > 0 && total_paired_after > 0) {
    0.5 * sum(abs(
      paired_after_entity_mean / total_paired_after -
        p2_after_mean / total_p2_after
    ))
  } else {
    NA_real_
  }
  primary_total_variation <- if (total_before > 0 && total_p2_after > 0) {
    0.5 * sum(abs(
      p2_after_mean / total_p2_after - p2_before_mean / total_before
    ))
  } else {
    NA_real_
  }
  admin_metrics[[level]] <- data.frame(
    level = level,
    entities = length(p2_codes),
    before_mean_total_single_p2 = total_before,
    after_mean_total_single_p2 = total_p2_after,
    after_mean_total_p1_plus_p2 = total_paired_after,
    after_total_difference_p1_plus_p2_minus_single_p2 = total_paired_after - total_p2_after,
    after_sum_absolute_mode_difference = sum(abs(paired_mode_difference)),
    primary_change_total = sum(primary_change),
    primary_change_sum_absolute = sum(abs(primary_change)),
    alternate_change_total = sum(alternate_change),
    alternate_change_sum_absolute = sum(abs(alternate_change)),
    primary_change_allocation_total_variation = primary_total_variation,
    sensitivity_change_delta_total = sum(sensitivity_change_delta),
    sensitivity_change_delta_sum_absolute = sum(abs(sensitivity_change_delta)),
    after_allocation_total_variation = total_variation,
    entities_with_positive_primary_change = sum(primary_change > 0),
    entities_with_negative_primary_change = sum(primary_change < 0),
    entities_with_positive_mode_difference = sum(paired_mode_difference > 0),
    entities_with_negative_mode_difference = sum(paired_mode_difference < 0),
    stringsAsFactors = FALSE
  )
}

admin_metrics <- bind_rows(admin_metrics)
if (any(abs(admin_metrics$before_mean_total_single_p2 - 2100000) > 0.1) ||
    any(abs(admin_metrics$after_mean_total_single_p2 - 2100000) > 0.1) ||
    any(abs(admin_metrics$after_mean_total_p1_plus_p2 - 2100000) > 0.1)) {
  stop("Administrative totals do not conserve the expected 2.1 million population.")
}

effect_magnitude_comparison <- data.frame(
  level = "100m_grid",
  before_population_total = sum_population(p2_before),
  after_population_total_single_p2 = sum_population(p2_after),
  after_population_total_p1_plus_p2 = sum_population(paired_after_mean),
  net_single_p2_change = sum_population(p2_change),
  net_provider_mode_difference = sum_population(paired_after_difference),
  primary_change_sum_absolute = grid_primary_l1,
  provider_mode_effect_sum_absolute = grid_mode_effect_l1,
  primary_change_total_variation = grid_primary_tvd,
  provider_mode_effect_total_variation = grid_mode_effect_tvd,
  provider_mode_to_primary_effect_ratio = grid_mode_effect_tvd / grid_primary_tvd,
  primary_change_equivalent_reallocation = grid_primary_l1 / 2,
  provider_mode_equivalent_reallocation = grid_mode_effect_l1 / 2,
  stringsAsFactors = FALSE
)
effect_magnitude_comparison <- bind_rows(
  effect_magnitude_comparison,
  admin_metrics |>
    transmute(
      level,
      before_population_total = before_mean_total_single_p2,
      after_population_total_single_p2 = after_mean_total_single_p2,
      after_population_total_p1_plus_p2 = after_mean_total_p1_plus_p2,
      net_single_p2_change = primary_change_total,
      net_provider_mode_difference = after_total_difference_p1_plus_p2_minus_single_p2,
      primary_change_sum_absolute = primary_change_sum_absolute,
      provider_mode_effect_sum_absolute = after_sum_absolute_mode_difference,
      primary_change_total_variation = primary_change_allocation_total_variation,
      provider_mode_effect_total_variation = after_allocation_total_variation,
      provider_mode_to_primary_effect_ratio =
        after_allocation_total_variation / primary_change_allocation_total_variation,
      primary_change_equivalent_reallocation = primary_change_sum_absolute / 2,
      provider_mode_equivalent_reallocation = after_sum_absolute_mode_difference / 2
    )
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(grid_metrics, file.path(output_dir, "grid_metrics.csv"), row.names = FALSE)
write.csv(
  grid_spatial_pattern,
  file.path(output_dir, "grid_spatial_pattern.csv"),
  row.names = FALSE
)
write.csv(admin_metrics, file.path(output_dir, "administrative_metrics.csv"), row.names = FALSE)
write.csv(
  effect_magnitude_comparison,
  file.path(output_dir, "effect_magnitude_comparison.csv"),
  row.names = FALSE
)
write.csv(daily_totals, file.path(output_dir, "daily_population_totals.csv"), row.names = FALSE)
for (level in names(admin_details)) {
  write.csv(
    admin_details[[level]],
    file.path(output_dir, paste0(level, "_comparison.csv")),
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
}

metadata <- data.frame(
  analysis = "December 2026 rain-storm population comparison",
  primary_provider_mode = "P2",
  sensitivity_provider_mode = "P1+P2",
  grid_version = "exact-100m-v1",
  coverage_version = "coastal-tents-v1",
  before_reference_date = before_reference,
  before_period_dates = paste(before_dates, collapse = ";"),
  before_period_statistic = "arithmetic_mean",
  after_reference_date = after_reference,
  after_period_dates = paste(after_dates, collapse = ";"),
  after_period_statistic = "arithmetic_mean",
  primary_change_definition = "single-P2 after mean minus single-P2 before mean",
  sensitivity_definition = "P1+P2 after mean compared with single-P2 after mean; alternate change uses single-P2 before mean",
  stringsAsFactors = FALSE
)
write.csv(metadata, file.path(output_dir, "analysis_metadata.csv"), row.names = FALSE)

cat("Wrote provider-mode comparison summaries to:\n", output_dir, "\n", sep = "")
print(grid_metrics)
print(admin_metrics)
