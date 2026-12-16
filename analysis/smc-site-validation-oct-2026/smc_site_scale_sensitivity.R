# Test site-level SMC correlation sensitivity to individual sites and grouping.

rm(list = ls())
gc()

library(dplyr)
library(sf)

env <- new.env()
source(here::here(".env"), local = env)
source(here::here("src", "deterministic", "config.R"))

analysis_dir <- file.path(env$wd, "out", "analysis", "smc-site-validation-oct-2026")
comparison_dir <- file.path(analysis_dir, "smc_sites_comparison")
sites_file <- file.path(comparison_dir, "12GHC_BLDA_sites.gpkg")
comparison_file <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_population_comparison_", reference_date, ".csv")
)

if (!file.exists(sites_file) || !file.exists(comparison_file)) {
  stop("SMC site polygons or the site comparison table are missing.")
}

sites <- st_read(sites_file, quiet = TRUE)
comparison <- read.csv(comparison_file, stringsAsFactors = FALSE)
required_comparison_fields <- c(
  "site_code",
  "smc_population",
  "model_population",
  "housing_unit_population",
  "building_population",
  "tent_population"
)
if (!all(c("site_code", "smc_population") %in% names(sites)) ||
    !all(required_comparison_fields %in% names(comparison))) {
  stop("Site polygons or comparison table are missing required fields.")
}
if (anyDuplicated(sites$site_code) || anyDuplicated(comparison$site_code) ||
    nrow(sites) != nrow(comparison) ||
    !setequal(sites$site_code, comparison$site_code)) {
  stop("Site codes must be unique and match between the polygons and table.")
}

site_data <- sites |>
  st_drop_geometry() |>
  select(site_code) |>
  left_join(
    comparison |>
      select(all_of(required_comparison_fields)),
    by = "site_code"
  )
if (anyNA(site_data[required_comparison_fields[-1]])) {
  stop("One or more sites have missing population values.")
}
if (any(abs(
  site_data$housing_unit_population -
    site_data$building_population -
    site_data$tent_population
) > 0.01)) {
  stop("Building and tent population components do not sum to total housing-unit population.")
}

measures <- c(
  housing_unit_population = "housing_unit_total",
  building_population = "building_component",
  tent_population = "tent_component",
  model_population = "fractional_raster_total"
)

safe_correlation <- function(x, y, method = "pearson") {
  if (length(x) < 3L || length(unique(x)) < 2L || length(unique(y)) < 2L) {
    return(NA_real_)
  }
  cor(x, y, method = method)
}

# Leave one site out in turn to assess single-site influence.
leave_one_out <- bind_rows(lapply(names(measures), function(column) {
  bind_rows(lapply(seq_len(nrow(site_data)), function(omitted_index) {
    retained <- site_data[-omitted_index, ]
    estimate <- retained[[column]]
    data.frame(
      measure = unname(measures[[column]]),
      omitted_site_index = omitted_index,
      pearson = safe_correlation(estimate, retained$smc_population),
      spearman = safe_correlation(
        estimate,
        retained$smc_population,
        "spearman"
      )
    )
  }))
}))

leave_one_out_summary <- leave_one_out |>
  group_by(measure) |>
  summarise(
    omitted_site_runs = n(),
    pearson_min = min(pearson, na.rm = TRUE),
    pearson_median = median(pearson, na.rm = TRUE),
    pearson_max = max(pearson, na.rm = TRUE),
    spearman_min = min(spearman, na.rm = TRUE),
    spearman_median = median(spearman, na.rm = TRUE),
    spearman_max = max(spearman, na.rm = TRUE),
    .groups = "drop"
  )

# Group polygons by connected components at each edge-to-edge distance.
if (st_is_longlat(sites)) {
  sites <- st_transform(sites, 32636)
}
distance_m <- units::drop_units(st_distance(sites))
thresholds_m <- c(0, 50, 100, 250)

connected_components <- function(adjacency) {
  group_id <- integer(nrow(adjacency))
  next_group <- 0L
  for (start in seq_len(nrow(adjacency))) {
    if (group_id[[start]] != 0L) next
    next_group <- next_group + 1L
    group_id[[start]] <- next_group
    queue <- start
    while (length(queue) > 0L) {
      current <- queue[[1]]
      queue <- queue[-1]
      neighbors <- which(adjacency[current, ] & group_id == 0L)
      if (length(neighbors) > 0L) {
        group_id[neighbors] <- next_group
        queue <- c(queue, neighbors)
      }
    }
  }
  group_id
}

grouping_results <- bind_rows(lapply(thresholds_m, function(threshold_m) {
  groups <- connected_components(distance_m <= threshold_m)
  grouped <- site_data |>
    mutate(group_id = groups) |>
    group_by(group_id) |>
    summarise(
      site_count = n(),
      smc_population = sum(smc_population),
      across(all_of(names(measures)), sum),
      .groups = "drop"
    )

  bind_rows(lapply(names(measures), function(column) {
    data.frame(
      threshold_m = threshold_m,
      measure = unname(measures[[column]]),
      group_count = nrow(grouped),
      singleton_groups = sum(grouped$site_count == 1L),
      largest_group_sites = max(grouped$site_count),
      pearson = safe_correlation(
        grouped[[column]],
        grouped$smc_population
      ),
      spearman = safe_correlation(
        grouped[[column]],
        grouped$smc_population,
        "spearman"
      )
    )
  }))
}))

dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(
  leave_one_out,
  file.path(analysis_dir, paste0("smc_leave_one_site_out_", reference_date, ".csv")),
  row.names = FALSE
)
write.csv(
  leave_one_out_summary,
  file.path(analysis_dir, paste0("smc_leave_one_site_out_summary_", reference_date, ".csv")),
  row.names = FALSE
)
write.csv(
  grouping_results,
  file.path(analysis_dir, paste0("smc_site_grouping_metrics_", reference_date, ".csv")),
  row.names = FALSE
)

cat("Wrote leave-one-site-out and site-grouping metrics for ",
    reference_date, ".\n", sep = "")
