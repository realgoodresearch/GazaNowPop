# Single-provider calibration analyses

This folder contains the June–July exploratory comparisons and the all-date
calibration suite. Generated results remain under their existing
`wd/out/analysis/<script_name>/` directories outside the repository.

This README currently documents the scripts and run sequence. Expand it into a
technical report after the analysis is complete, preserving the methods,
validation design, key findings, caveats, and follow-up decisions before
preparing public-facing documentation.

## Scripts

- `june_july_single_provider_precision.R` compares P2-only and P1+P2 rasters
  for 2026-06-09 and 2026-07-14.
- `neighbourhood_penetration_calibration.R` derives and transfers
  neighborhood-level penetration adjustments for those two dates.
- `neighbourhood_penetration_hardcap_all_dates.R` assesses telecom input
  quality, reuses or runs the current deterministic model outputs for linked
  dates, and evaluates historical capped adjustments. It requires the
  isolated current-pipeline data preparation already described in the issue.
- `neighbourhood_penetration_partial_pooling_tests.R` reads the prepared
  all-date rasters from the hard-cap analysis output and compares forward and
  leave-one-date-out calibration methods, frozen tables, and cap bounds. It
  does not prepare inputs or rerun the population model.

## Current test sequence

For the all-date study, prepare the isolated current-pipeline inputs, run
`neighbourhood_penetration_hardcap_all_dates.R`, then run
`neighbourhood_penetration_partial_pooling_tests.R`. The latter has focused
modes for the frozen-table and cap-sensitivity sections:

- `GNP_FROZEN_TABLE_ONLY=TRUE`
- `GNP_CAP_SENSITIVITY_ONLY=TRUE`

Each mode writes to its own private output subdirectory and stops if those
results already exist. Do not put population rasters or fine-scale results in
the repository.
