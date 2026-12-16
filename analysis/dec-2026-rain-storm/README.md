# December 2026 rain storm analysis

## Purpose

Compare neighbourhood population estimates across three dates before the storm
and three dates after it, then identify neighbourhoods with the largest mean
population changes.

## Run order and inputs

Run `neighbourhood_change.R` after Step 20 has produced neighbourhood results
for all six dates:

- Before: 2026-11-22, 2026-11-23, and 2026-11-24
- After: 2026-12-06, 2026-12-07, and 2026-12-08

The script reads the P2 results from the configured `coastal-tents-v1` and
`exact-100m-v1` workflow. It checks that every date has the same neighbourhood
codes and valid population values. The output is written to
`wd/out/analysis/dec-2026-rain-storm/neighbourhood_change.csv`.

For the one-off Site Management Cluster comparison, run `smc_validation.R`
after Step 11 has produced housing-unit point estimates and Step 20 has copied
the matching point layer and population grid to results. Its outputs are under
`wd/out/analysis/dec-2026-rain-storm/smc_sites_comparison/`.

## Measures and interpretation

The output includes each period's mean population, the absolute and percentage
change between means, and within-period variation. The
`anova_style_between_within_ratio` compares between-period separation with
within-period variation. It is a descriptive stability measure, not an ANOVA
test: it does not provide an F statistic, p-value, or confidence interval.
Use it alongside the change measures when ranking neighbourhoods.
