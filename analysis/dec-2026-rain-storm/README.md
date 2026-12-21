# December 2026 rain-storm analysis

## Purpose and comparison design

The primary before/after comparison uses the established single-P2
deterministic estimates for all six dates. Each period is the arithmetic mean
of its three daily estimates:

- Before: 2026-11-22, 2026-11-23, and 2026-11-24; reference date
  2026-11-23.
- After: 2026-12-06, 2026-12-07, and 2026-12-08; reference date
  2026-12-07.

The three dates in each period are recorded in output metadata. P1+P2 estimates
for Dec 6–8 are a sensitivity comparison for the after-period mean only. The
primary storm change is single-P2 after mean minus single-P2 before mean. The
sensitivity also calculates P1+P2 after mean minus single-P2 before mean to
show how the change map would differ if the paired after-period estimate were
used. Single-P2 before estimates are not compared directly with P1+P2 after
estimates as the primary result.

## Inputs and workflow

These scripts consume existing Step 20 results; they do not run or modify the
deterministic workflow or model outputs.

- Single-P2 primary inputs for all six dates:
  `wd/out/deterministic/coastal-tents-v1/exact-100m-v1/single-p2/results/`.
- P1+P2 sensitivity inputs for Dec 6–8:
  `wd/out/deterministic/coastal-tents-v1/exact-100m-v1/results/`.
- Shared boundaries and zone grids:
  `wd/out/deterministic/coastal-tents-v1/exact-100m-v1/data/`.

All estimates use the `exact-100m-v1` grid and `coastal-tents-v1` coverage.
The scripts validate result metadata, grid geometry, missing-cell alignment,
administrative identifiers, population values, and conservation of the
2.1-million total before writing summaries.

Run from the repository root after the required existing outputs are present:

1. `Rscript analysis/dec-2026-rain-storm/neighbourhood_change.R` calculates
   daily and period summaries for single-P2 neighbourhood results, including
   within-period variation.
2. `Rscript analysis/dec-2026-rain-storm/results.R` creates the existing
   single-P2 period release. It refuses to overwrite its output directory.
3. `Rscript analysis/dec-2026-rain-storm/provider_mode_comparison.R` compares
   the primary single-P2 result with the P1+P2 after-period sensitivity at the
   grid and governorate, municipality, and neighbourhood levels.

The P2 period release remains at
`wd/out/analysis/dec-2026-rain-storm/results/`. The comparison summaries are
written separately to
`wd/out/analysis/dec-2026-rain-storm/single-p2-primary_p1-p2-sensitivity/`.
Both locations resolve beneath `wd` from the repository's local `.env`.
Population outputs remain outside the repository.

## Outputs and measures

`results.R` produces 100 m GeoTIFFs for the two single-P2 period means,
after-minus-before population change, and percent change. It also produces
Step 20-style CSV and GeoPackage period and change tables for governorates,
municipalities, and neighbourhoods. Tables retain the standard identifiers,
raw and rounded population fields, and period metadata. They do not include
building/tent proportions. Percent change is `100 * change / before_mean`; zero
before-period values have `NA` percent change.

`provider_mode_comparison.R` writes metadata, daily total checks, grid metrics,
grid spatial-pattern counts, administrative metrics, an effect-magnitude
comparison, and per-area comparison tables. The effect-magnitude table places
the mode effect (paired versus single-P2 after mean) beside the primary
single-P2 before/after effect at grid and administrative levels. It reports
net population differences, sums of absolute spatial differences, total
variation, and their ratio. The sensitivity metrics include the paired-mode after-period
difference, an alternative after-minus-before change, and the difference
between that alternative and the primary change. At grid and administrative
levels, absolute differences describe the size of redistribution even when
the net total change is close to zero. Allocation total variation is
`0.5 * sum(abs(a / sum(a) - b / sum(b)))`; it measures spatial redistribution
between normalized estimates. Absolute population differences are also
reported. Governorate, municipality, and neighbourhood tables include the
primary and alternative changes for each administrative unit, allowing the
spatial pattern and direction of changes to be reviewed. Grid pattern counts
use a one-person threshold to avoid counting floating-point noise as a change.

`neighbourhood_change.R` reports within-period daily variability. Its
`anova_style_between_within_ratio` is descriptive only; it is not an ANOVA
test and provides no F statistic, p-value, or confidence interval. Provider
mode differences are allocation differences and should not be interpreted as
observed telecommunications coverage loss.

Step 20 and this period-release script leave the model's building and tent
component rasters unchanged. The previously generated period release remains
as originally written; rerunning `results.R` requires a new release directory
because it refuses to overwrite an existing release.
