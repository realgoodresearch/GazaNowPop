# Compare neighbourhood population estimates before and after the December 2026
# rain storm, using within-period variation as an ANOVA-style benchmark.

set_utf8_locale <- function() {
  for (locale in c("en_US.UTF-8", "C.UTF-8", "UTF-8")) {
    result <- suppressWarnings(Sys.setlocale("LC_CTYPE", locale))
    if (!is.na(result) && result != "") return(invisible(result))
  }
  warning("Could not set a UTF-8 locale; Arabic text may not render correctly.")
  invisible(NULL)
}

set_utf8_locale()

env <- new.env()
source(here::here(".env"), local = env)

workflow_dir <- file.path(
  env$wd,
  "out",
  "deterministic",
  "coastal-tents-v1",
  "exact-100m-v1",
  "single-p2"
)
results_dir <- file.path(workflow_dir, "results")
output_dir <- file.path(
  env$wd,
  "out",
  "analysis",
  "dec_2026_rain_storm_neighbourhood_change"
)

pre_dates <- c("2026-11-22", "2026-11-23", "2026-11-24")
post_dates <- c("2026-12-06", "2026-12-07", "2026-12-08")
dates <- c(pre_dates, post_dates)

read_neighbourhood_results <- function(date) {
  input_file <- file.path(
    results_dir,
    date,
    "supplementary_data",
    paste0("pop_nbr_", date, ".csv")
  )
  if (!file.exists(input_file)) {
    stop("Missing neighbourhood summary for ", date, ": ", input_file)
  }

  result <- read.csv(
    input_file,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8",
    check.names = FALSE
  )
  required <- c("ADM4_PCODE", "ADM4_EN", "date", "pop_raw")
  missing <- setdiff(required, names(result))
  if (length(missing)) {
    stop(
      "Neighbourhood summary is missing required columns: ",
      paste(missing, collapse = ", ")
    )
  }
  if (nrow(result) == 0L || anyDuplicated(result$ADM4_PCODE)) {
    stop("Neighbourhood codes are empty or duplicated for ", date, ".")
  }
  if (!all(result$date == date) || anyNA(result$pop_raw) ||
      any(!is.finite(result$pop_raw)) || any(result$pop_raw < 0)) {
    stop("Invalid date or population values in neighbourhood summary for ", date, ".")
  }
  result[c("ADM4_PCODE", "ADM4_EN", "pop_raw")]
}

daily <- setNames(lapply(dates, read_neighbourhood_results), dates)
codes <- daily[[1]]$ADM4_PCODE
names_by_code <- daily[[1]]$ADM4_EN
for (date in dates[-1]) {
  if (!setequal(codes, daily[[date]]$ADM4_PCODE)) {
    stop("Neighbourhood codes differ across dates; summaries are not comparable.")
  }
  daily[[date]] <- daily[[date]][match(codes, daily[[date]]$ADM4_PCODE), ]
}

population <- vapply(daily, function(x) x$pop_raw, numeric(length(codes)))
rownames(population) <- codes

pre <- population[, pre_dates, drop = FALSE]
post <- population[, post_dates, drop = FALSE]
pre_mean <- rowMeans(pre)
post_mean <- rowMeans(post)
delta <- post_mean - pre_mean
within_ss <- rowSums((pre - pre_mean)^2) + rowSums((post - post_mean)^2)
pooled_within_variance <- within_ss / 4
pooled_within_sd <- sqrt(pooled_within_variance)
grand_mean <- (pre_mean + post_mean) / 2
between_ss <- 3 * ((pre_mean - grand_mean)^2 + (post_mean - grand_mean)^2)
anova_style_ratio <- ifelse(
  pooled_within_variance > 0,
  between_ss / pooled_within_variance,
  ifelse(delta == 0, 0, Inf)
)
within_range <- pmax(
  apply(pre, 1, max) - apply(pre, 1, min),
  apply(post, 1, max) - apply(post, 1, min)
)

comparison <- data.frame(
  ADM4_PCODE = codes,
  ADM4_EN = names_by_code,
  pre_2026_11_22 = pre[, 1],
  pre_2026_11_23 = pre[, 2],
  pre_2026_11_24 = pre[, 3],
  post_2026_12_06 = post[, 1],
  post_2026_12_07 = post[, 2],
  post_2026_12_08 = post[, 3],
  pre_mean = pre_mean,
  post_mean = post_mean,
  change = delta,
  percent_change = ifelse(pre_mean > 0, 100 * delta / pre_mean, NA_real_),
  pooled_within_variance = pooled_within_variance,
  pooled_within_sd = pooled_within_sd,
  max_within_period_range = within_range,
  anova_style_between_within_ratio = anova_style_ratio,
  stringsAsFactors = FALSE
)
comparison$rank_absolute_change <- rank(-abs(comparison$change), ties.method = "min")
comparison$rank_between_within_ratio <- rank(
  -comparison$anova_style_between_within_ratio,
  ties.method = "min"
)
comparison <- comparison[order(comparison$rank_absolute_change), ]

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE, mode = "0700")
output_file <- file.path(output_dir, "neighbourhood_change.csv")
if (file.exists(output_file)) {
  stop("Analysis output already exists; choose a reviewed new output path: ", output_file)
}
write.csv(comparison, output_file, row.names = FALSE, fileEncoding = "UTF-8")
Sys.chmod(output_file, mode = "0600")

cat("Wrote private neighbourhood comparison for six dates.\n")
