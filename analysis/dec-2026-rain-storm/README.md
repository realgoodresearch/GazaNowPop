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

Run `results.R` after Step 20 has produced all six dates' population grids,
building and tent component rasters, grid metadata, and administrative tables.
It writes the data release under
`wd/out/analysis/dec-2026-rain-storm/results/` and refuses to overwrite an
existing release directory.

## Period data release

The release uses the arithmetic mean of each three-day period:

- Before: 2026-11-22 through 2026-11-24
- After: 2026-12-06 through 2026-12-08

The Step 20-style `date` fields and filenames use the central dates
2026-11-23 and 2026-12-07 as the period reference dates. Each output also
records its full three-day period so the central date is not mistaken for a
single-day estimate.

It contains 100 m GeoTIFFs for each period mean, after-minus-before population
change, and percent change. Percent change is `100 * change / before_mean`;
cells with a zero before-period value have `NA` percent change.

For governorates, municipalities, and neighbourhoods, the release contains
Step 20-style CSV and GeoPackage tables for both period means and the change.
The period tables retain the standard administrative identifiers, `date`,
`pop_raw`, rounded `population`, `prop_in_bldgs`, and `prop_in_tents` fields,
with additional fields identifying the three dates and arithmetic-mean
summary. The change tables retain `pop_change_raw` and Step 20-rounded
`pop_change`, and add before/after raw totals and `percent_change`.

The administrative period means are calculated from the mean rasters with the
same prepared zone grids and summary functions used by Step 20. The script
checks them against the means of the six existing Step 20 administrative
tables. Percent changes use the unrounded raw period means. The raster and
administrative outputs use the same 100 m grid, CRS, boundaries, codes, and
rounding conventions as the daily results.

## Measures and interpretation

The output includes each period's mean population, the absolute and percentage
change between means, and within-period variation. The
`anova_style_between_within_ratio` compares between-period separation with
within-period variation. It is a descriptive stability measure, not an ANOVA
test: it does not provide an F statistic, p-value, or confidence interval.
Use it alongside the change measures when ranking neighbourhoods.
