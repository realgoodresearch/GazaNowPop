# Compare building-only and tent-only housing-unit estimates with SMC sites.

rm(list = ls())
gc()

library(dplyr)
library(ggplot2)
library(sf)
library(tidyr)

env <- new.env()
source(here::here(".env"), local = env)
source(here::here("src", "deterministic", "config.R"))

analysis_dir <- file.path(env$wd, "out", "analysis", "smc-site-validation-oct-2026")
comparison_dir <- file.path(analysis_dir, "smc_sites_comparison")
housing_unit_file <- file.path(
  estimate_dir,
  "results",
  reference_date,
  "supplementary_data",
  "housing_unit_population",
  paste0("housing_unit_population_", reference_date, ".gpkg")
)
sites_file <- file.path(comparison_dir, "12GHC_BLDA_sites.gpkg")
comparison_file <- file.path(
  comparison_dir,
  paste0("12GHC_BLDA_population_comparison_", reference_date, ".csv")
)

required_files <- c(housing_unit_file, sites_file, comparison_file)
if (any(!file.exists(required_files))) {
  stop("Required SMC comparison inputs are missing: ",
       paste(required_files[!file.exists(required_files)], collapse = ", "))
}

sites <- st_read(sites_file, quiet = TRUE)
comparison <- read.csv(comparison_file, stringsAsFactors = FALSE)
if (!all(c("site_code", "smc_population") %in% names(sites)) ||
    !all(c("site_code", "smc_population") %in% names(comparison))) {
  stop("SMC site inputs are missing site_code or smc_population.")
}

site_filter <- sites |> st_union() |> st_as_text()
points <- st_read(
  housing_unit_file,
  layer = "housing_unit_population",
  wkt_filter = site_filter,
  quiet = TRUE
)
required_point_fields <- c("source_type", "allocated_population")
if (!all(required_point_fields %in% names(points))) {
  stop("Housing-unit point layer is missing source_type or allocated_population.")
}
if (st_crs(points) != st_crs(sites)) {
  stop("SMC sites and housing-unit points have different CRSs.")
}

site_hits <- st_intersects(points, sites)
if (any(lengths(site_hits) > 1)) {
  stop("A housing-unit point intersects multiple SMC site polygons.")
}
inside_site <- lengths(site_hits) == 1
points <- points[inside_site, ]
points$site_code <- sites$site_code[unlist(site_hits[inside_site])]

point_totals <- points |>
  st_drop_geometry() |>
  group_by(site_code, source_type) |>
  summarise(estimate = sum(allocated_population), .groups = "drop")

site_estimates <- expand_grid(
  site_code = sites$site_code,
  source_type = c("building", "tent")
) |>
  left_join(point_totals, by = c("site_code", "source_type")) |>
  mutate(estimate = coalesce(estimate, 0)) |>
  left_join(comparison |> select(site_code, smc_population), by = "site_code") |>
  mutate(error = estimate - smc_population)

metrics <- site_estimates |>
  group_by(source_type) |>
  summarise(
    site_count = n(),
    smc_total = sum(smc_population),
    estimate_total = sum(estimate),
    total_bias = estimate_total - smc_total,
    mae = mean(abs(error)),
    rmse = sqrt(mean(error^2)),
    pearson_correlation = cor(estimate, smc_population),
    spearman_correlation = cor(estimate, smc_population, method = "spearman"),
    .groups = "drop"
  )

dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(
  metrics,
  file.path(analysis_dir, paste0("smc_source_type_metrics_", reference_date, ".csv")),
  row.names = FALSE
)
write.csv(
  site_estimates,
  file.path(analysis_dir, paste0("smc_source_type_site_estimates_", reference_date, ".csv")),
  row.names = FALSE
)

for (source in c("building", "tent")) {
  data <- filter(site_estimates, source_type == source)
  source_metrics <- filter(metrics, source_type == source)
  plot <- ggplot(data, aes(x = smc_population, y = estimate)) +
    geom_abline(
      slope = 1,
      intercept = 0,
      colour = "grey55",
      linetype = "dashed",
      linewidth = 0.8
    ) +
    geom_smooth(method = "lm", se = FALSE, colour = "#C44E52", linewidth = 0.8) +
    geom_point(shape = 21, size = 2.8, fill = "#4C78A8", colour = "white", stroke = 0.35) +
    labs(
      title = paste("SMC site population vs", source, "estimates"),
      subtitle = sprintf(
        "%s · %d sites · Pearson r = %.2f · Spearman rho = %.2f",
        reference_date,
        source_metrics$site_count,
        source_metrics$pearson_correlation,
        source_metrics$spearman_correlation
      ),
      x = "SMC-reported population per site",
      y = paste(tools::toTitleCase(source), "estimate per site"),
      caption = "Dashed line: equal estimates. Red line: fitted linear trend."
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      panel.grid.minor = element_blank()
    )

  ggsave(
    file.path(
      analysis_dir,
      paste0("smc_", source, "_scatter_", reference_date, ".png")
    ),
    plot,
    width = 8,
    height = 6,
    dpi = 180
  )
}

cat("Wrote building and tent comparison metrics and scatterplots for ",
    reference_date, ".\n", sep = "")
