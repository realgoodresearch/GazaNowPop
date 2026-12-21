# Single-provider calibration: technical report

## Purpose and scope

This report documents deterministic tests of whether a single-provider
population estimate can be adjusted to better match a two-provider estimate.
The two-provider estimate is treated as the reference for validation. The
report covers provider-specific neighborhood calibration, temporal pooling,
cap sensitivity, frozen calibration tables, and spatial pooling. It does not
report the December storm-period population analysis.

All results were generated outside the repository under
`wd/out/analysis/single-provider-calibration/<script_name>/`. The corresponding
scripts live in this directory. Fine-scale result files remain private and
are not tracked in Git.

## Calibration interpretation

The adjustment can be interpreted as a local penetration-rate multiplier.
For each date, provider, and neighborhood, the script compares the number of
subscribers implied by the single-provider model with the covered population
needed to reproduce the two-provider neighborhood total. Their ratio gives a
provider-specific adjustment factor. Factors above one indicate that the
provider's global penetration rate is too high for that neighborhood relative
to the two-provider reference; factors below one indicate it is too low.

Uncovered population is held to the model's housing-based allocation. Covered
population is adjusted by the local factor, then the complete surface is
rescaled to preserve the 2.1 million total. Thus these are inferred local
penetration adjustments under the model's assumptions, not independent
measurements of subscriber penetration.

## Data and model setup

- Telecom inputs came from currently linked dates with both providers.
- The all-date model outputs were regenerated or reused using the then-current
  deterministic pipeline, 100 m `exact-100m-v1` grid, `coastal-tents-v1`
  coverage, the 2026-07-01 tent inventory, and the 2.1 million population
  constraint.
- The all-date suite recorded 41 dates passing its input checks. Seventeen
  passed without a coverage warning. The first four usable dates provide
  training only in forward tests, leaving 37 eligible forward holdouts, or 13
  holdouts in the warning-free subset.
- The hard-cap preparation recorded 123 completed or reused provider-mode
  model jobs (P1+P2, P1-only, P2-only across 41 dates). The partial-pooling
  script reads these prepared model rasters and does not rerun the model.

## Validation design and metric

The primary test is chronological: for each held-out date, calibration uses
only earlier paired dates. This represents use on a new current date. A
secondary leave-one-date-out comparison and nested tuning tests were also run.
The warning-free subset is reported separately to show results on dates that
passed input checks without the coverage warning.

The spatial total-variation metric is

`TV (%) = 50 × sum(abs(single-provider neighborhood estimate − reference)) / 2,100,000`.

It is the percentage of the fixed total that would need to be reassigned across
neighborhoods to make the two distributions equal. Lower is closer. It is not
a count of people whose locations are known to be wrong. All candidate
surfaces are normalized to the same 2.1 million total before comparison.

## Methods tested

1. **Uncalibrated baseline:** the single-provider population estimate from the
   standard pipeline.
2. **Temporal hard cap:** derive provider-by-neighborhood factors on earlier
   dates, cap each date's factor to `[0.5, 2.0]`, then average factors equally
   over the training dates.
3. **Recency-weighted hard cap:** apply the same per-date cap, then average
   factors with calendar-day exponential weights. Candidate half-lives were
   90, 180, and 365 days; equal weights were also tested. Weight for a training
   date `d` at target date `t` is `2^(-(t-d)/half_life)`.
4. **Nested tuned recency:** choose among equal, 90-, 180-, and 365-day
   half-lives using only earlier inner validation dates, then evaluate that
   choice on the outer held-out date.
5. **Spatial pooling:** test shrinkage from neighborhood effects toward
   municipality, governorate, and global effects, including a full hierarchy.
   Pooling weights are chosen using held-out two-provider population error.
6. **Fixed and frozen alternatives:** test learned per-neighborhood temporal
   weights, cap bounds `[0.33, 3.0]` and `[0.67, 1.5]`, and calibration tables
   frozen at earlier cutoffs.

## Results

### Initial two-date precision and transfer tests

The initial P2-only versus P1+P2 raster comparison found TV of 20.71% on
2026-06-09 and 20.46% on 2026-07-14, with raster correlations of 0.818 and
0.816. The distributions share broad structure but differ substantially
within neighborhoods.

The first neighborhood-factor experiment derived factors on one date and
transferred them to the other (two directions per provider). Mean neighborhood
TV was:

| Provider | Method | Factor-fit dates | Opposite-date transfer |
|---|---|---:|---:|
| P1 | Uncalibrated | 6.68% | 6.68% |
| P1 | Raw local factor | 0.0001% | 30.79% |
| P1 | Subscriber-weighted factor | 1.26% | 1.94% |
| P1 | Per-date factor capped to `[0.5, 2.0]` | 0.17% | 1.96% |
| P2 | Uncalibrated | 13.87% | 13.87% |
| P2 | Raw local factor | 0.11% | 3.31% |
| P2 | Subscriber-weighted factor | 2.70% | 4.09% |
| P2 | Per-date factor capped to `[0.5, 2.0]` | 0.25% | 3.29% |

The near-zero raw-factor fit error is expected because the factors were derived
from that date's two-provider reference. Transfer is the relevant check: raw
factors were unstable for P1, while capping limited that failure. Two dates
are too few to select a method, motivating the larger chronological tests.

### Temporal and spatial pooling comparison

Mean TV and share of improved holdouts for the 37 all-pass forward dates:

| Approach | P1 TV | P1 improved | P2 TV | P2 improved |
|---|---:|---:|---:|---:|
| Uncalibrated | 5.49% | 0% | 10.92% | 0% |
| Unpooled neighborhood calibration | 5.64% | 70.3% | 7.34% | 89.2% |
| Temporal hard cap, equal date weights | 3.90% | 89.2% | 7.07% | 89.2% |
| Learned fixed neighborhood weights | 3.79% | 100% | 7.09% | 100% |
| Tuned global temporal weight | 4.76% | 89.2% | 7.34% | 89.2% |
| Spatial pooling directly to global | 4.85% | 97.3% | 7.34% | 89.2% |
| Spatial pooling via municipality | 4.93% | 91.9% | 7.34% | 89.2% |
| Spatial pooling via governorate | 4.85% | 97.3% | 7.34% | 89.2% |
| Full neighborhood–municipality–governorate hierarchy | 4.90% | 91.9% | 7.34% | 89.2% |

Pooling weights were selected using held-out two-provider population TV. The
temporal methods improved both providers. A global or administrative spatial
hierarchy did not improve on the simpler temporal approaches. Learned fixed
neighborhood weights were marginally best for P1 but gave no gain over the
temporal hard cap for P2, while requiring another set of neighborhood
parameters.

### Recency weighting

Mean forward-holdout TV (%), by provider and quality subset:

| Provider and subset | Uncalibrated | Equal weight | 90-day half-life | 180-day half-life | 365-day half-life |
|---|---:|---:|---:|---:|---:|
| P1, all 37 holdouts | 5.49 | 3.90 | **3.50** | 3.69 | 3.79 |
| P1, 13 warning-free | 5.95 | 4.10 | **3.68** | 3.82 | 3.94 |
| P2, all 37 holdouts | 10.92 | 7.07 | **6.22** | 6.64 | 6.86 |
| P2, 13 warning-free | 11.35 | 6.71 | **5.47** | 5.98 | 6.32 |

The 90-day half-life reduced mean TV relative to equal weighting by 0.41 points
for P1 and 0.85 points for P2 in the all-pass set; warning-free gains were
0.41 and 1.24 points. It beat the uncalibrated baseline on 36 of 37 forward
dates for each provider and on all 13 warning-free dates. Nested tuning
selected the 90-day candidate in 36 of 37 all-pass folds and 12 of 13
warning-free folds for each provider; the remaining folds selected equal
weighting.

### Cap-bound sensitivity and frozen calibration tables

P2 cap sensitivity in the 37 all-pass forward holdouts was:

| Lower and upper factor cap | Mean TV | Mean improvement over baseline | Holdouts improved |
|---|---:|---:|---:|
| `[0.33, 3.0]` | 7.14% | 3.77 points | 89.2% |
| `[0.5, 2.0]` | **7.07%** | **3.85 points** | 89.2% |
| `[0.67, 1.5]` | 7.20% | 3.71 points | 89.2% |

The warning-free comparison also favored `[0.5, 2.0]`: mean TV was 6.71%,
versus 6.73% for the wider cap and 6.97% for the narrower cap. Differences
between cap bounds are modest.

Frozen calibration tables were trained once and transferred to later dates,
then compared with recalculating the temporal hard cap from a rolling history.
Mean TV (%) was:

| Training dates | Later test dates | Frozen P1 | Rolling P1 | Frozen P2 | Rolling P2 |
|---:|---:|---:|---:|---:|---:|
| 20 | 21 | 5.21 | 4.49 | 9.31 | 7.93 |
| 27 | 14 | 5.17 | 4.68 | 8.55 | 7.64 |
| 32 | 9 | 4.33 | 4.04 | 8.23 | 7.75 |

Rolling calibration outperformed the corresponding frozen table in all six
provider/history comparisons. Warning-free folds showed the same direction,
though with fewer test dates. The evidence favors refreshing factors as paired
dates accumulate rather than adopting a permanently fixed table.

An earlier all-pairs transfer summary showed provider asymmetry: the standard
cap reduced P2 mean TV from 10.93% to 9.85%, but P1 mean TV increased from
5.53% to 6.05%, across 1,640 directed date-pair transfers per provider. This
is a different design from the later chronological holdout and is secondary
evidence. It reinforces why the forward test, not all-pairs transfer
performance, is the primary selection result.

## Interpretation and limitations

- The reference is the two-provider population estimate by design; the test establishes
  agreement with that reference, not agreement with independently observed
  neighborhood populations.
- The calibration is provider-specific and neighborhood-specific. It assumes
  that recent paired-date spatial differences are informative about a new
  date, while recency weighting allows those patterns to change over time.
- The TV score measures redistribution needed between spatial distributions;
  it does not identify which neighborhood estimates are accurate in an
  absolute sense.
- Results depend on paired-date availability, input quality, the fixed grid,
  tent inventory, housing allocation, and the two-provider reference.
- The warning-free subset is small (13 forward holdouts). The all-pass test
  includes dates with coverage warnings, so both summaries should inform use.
- Calibration factors are derived data products. They may be useful as local
  penetration-rate estimates, but their absolute interpretation depends on
  the model's allocation and normalization assumptions.

## Current recommendation and next step

Use the provider-specific neighborhood factors, capped to `[0.5, 2.0]`, and
averaged with a 90-day calendar-time half-life as the leading candidate for
single-provider estimates. Preserve the two-provider pathway unchanged. The
next operational validation is to apply this method to the six designated
storm-period P2 dates and compare the calibrated P2 outputs with the paired
two-provider reference where available. That storm-period analysis is outside
this report's scope.

## Scripts and outputs

- `june_july_single_provider_precision.R` compares P2-only and P1+P2 rasters
  for 2026-06-09 and 2026-07-14.
- `neighbourhood_penetration_calibration.R` derives and transfers local
  adjustments for those two dates.
- `neighbourhood_penetration_hardcap_all_dates.R` validates inputs, prepares
  current-pipeline model outputs for paired dates, and evaluates hard-cap
  transfers.
- `neighbourhood_penetration_partial_pooling_tests.R` tests temporal and
  spatial pooling, frozen tables, cap bounds, and recency weighting. It reads
  prepared outputs and does not rerun the population model.

Results for each script are under
`wd/out/analysis/single-provider-calibration/<script_name>/`. The partial-
pooling outputs are flat under that script's folder with method-specific
filenames. Focused reruns use `GNP_FROZEN_TABLE_ONLY=TRUE`,
`GNP_CAP_SENSITIVITY_ONLY=TRUE`, or `GNP_RECENCY_WEIGHT_ONLY=TRUE`; existing
output files are protected from accidental replacement.
