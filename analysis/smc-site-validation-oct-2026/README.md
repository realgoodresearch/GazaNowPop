# SMC site validation

## Purpose and scope

This one-off analysis compares Site Management Cluster (SMC) site-level
population reports with the deterministic gridded population raster and
housing-unit point estimates. The current exploratory assessment uses the
2026-10-12 P2 model output (exact-100m-v1 grid, coastal-tents-v1 coverage)
and 45 SMC sites. The point-layer provenance records the 2026-10-16 tent
inventory and the UNOSAT 2025-10-11 building layer. This analysis is separate
from the December 2026 storm neighbourhood-change analysis.

The SMC workbook contains site-level household and population totals and site
coordinates. It has no building-versus-tent population breakdown. Therefore,
the building and tent estimates below are each compared with the full SMC site
population and must be treated as exploratory component comparisons; they do
not show which shelter type SMC counted.

## Inputs and outputs

Run `smc_validation.R` after Steps 11 and 20 have produced the matching
housing-unit points and population grid. Set `reference_date` in
`src/deterministic/config.R` to the date being assessed. It reads the SMC
workbook configured at the top of the script and writes comparison data under
`wd/out/analysis/smc-site-validation-oct-2026/smc_sites_comparison/`.

The follow-on scripts use those comparison outputs:

- `smc_source_type_comparison.R` calculates building-only and tent-only site
  estimates and writes their scatterplots.
- `housing_unit_buffer_sensitivity.R` compares exact-site point totals with
  nearest-site summaries at 50, 100, 250, and 500 m. Each point is assigned to
  its nearest site polygon once, avoiding duplicate assignment to overlapping
  buffers.
- `smc_site_scale_sensitivity.R` runs leave-one-site-out correlations and
  groups sites whose polygons touch or are within 50, 100, or 250 m.

All generated products are written under
`wd/out/analysis/smc-site-validation-oct-2026/`, outside the repository. The reported
metrics below use aggregate site data only.

## SMC totals and exact-site comparison

The 45 SMC site rows sum to **14,667 people**, while the workbook's separate
total row reports **13,817**, a difference of **850**. Comparisons use the sum
of the site rows. The discrepancy should be resolved with the workbook owner
before treating the SMC total as a definitive benchmark.

For 2026-10-12, estimated totals within the SMC site polygons were 9,231.1
from the fractional raster and 10,824.5 from housing-unit points (1,400.9
building and 9,423.6 tent). Both total estimates are below the SMC site-row
sum. Site-level agreement is weak for the combined point estimate and raster;
the building component has a stronger positive association, while the tent
component has almost no linear association.

| Estimate compared with full SMC site total | Estimate total | Total bias | MAE per site | RMSE per site | Pearson | Spearman |
|---|---:|---:|---:|---:|---:|---:|
| Fractional raster total | 9,231.1 | −5,435.9 | 217.9 | 306.0 | 0.147 | 0.310 |
| Housing-unit total | 10,824.5 | −3,842.5 | 263.5 | 393.0 | 0.095 | 0.290 |
| Building component | 1,400.9 | −13,266.1 | 294.8 | 342.0 | 0.463 | 0.331 |
| Tent component | 9,423.6 | −5,243.4 | 281.6 | 401.2 | −0.007 | 0.205 |

The building/tent rows compare each component separately with all SMC
population, because SMC does not report those components separately. The
housing-unit points are a disaggregation of the 100 m model population, not
independent building-level or tent-level population observations. The small
site polygons therefore provide a finer spatial support than the underlying
population model can reliably resolve.

Scatterplots are in the external analysis output directory:

- `smc_housing_unit_scatter_2026-10-12.png`
- `smc_building_scatter_2026-10-12.png`
- `smc_tent_scatter_2026-10-12.png`

## Buffer sensitivity

The buffer calculation assigns each point to its nearest site polygon and
includes it if its distance to that polygon is within the listed threshold.
This avoids counting a point for multiple nearby sites. It still includes
housing points outside the reported site boundary, which may belong to nearby
residents rather than the displacement site.

| Point summary | Estimate total | Total bias | MAE per site | Pearson | Spearman |
|---|---:|---:|---:|---:|---:|
| Inside site polygons | 10,824.5 | −3,842.5 | 263.5 | 0.095 | 0.290 |
| Nearest site, within 50 m | 56,369.5 | +41,702.5 | 960.3 | 0.057 | 0.086 |
| Nearest site, within 100 m | 103,052.4 | +88,385.4 | 1,986.6 | 0.122 | −0.004 |
| Nearest site, within 250 m | 174,631.8 | +159,964.8 | 3,577.2 | 0.164 | −0.005 |
| Nearest site, within 500 m | 281,850.9 | +267,183.9 | 5,959.9 | 0.097 | −0.040 |

Buffers substantially overstate site totals and worsen absolute error. The
slight Pearson increase at 250 m comes with essentially no rank agreement and
does not indicate a useful improvement.

## Sensitivity to individual sites and spatial aggregation

Leave-one-site-out correlations were recalculated after omitting each of the
45 sites in turn. The ranges show that no single site changes the overall
diagnosis: building estimates retain the strongest Pearson association;
tent Pearson correlation remains near zero; total housing-unit and raster
correlations remain weak.

| Estimate | Pearson range | Spearman range |
|---|---:|---:|
| Housing-unit total | 0.053–0.180 | 0.248–0.346 |
| Building component | 0.348–0.534 | 0.283–0.404 |
| Tent component | −0.027–0.063 | 0.156–0.260 |
| Fractional raster total | 0.067–0.280 | 0.272–0.345 |

For spatial aggregation, polygons were connected when their edge-to-edge gap
was within the threshold. Connected components are transitive: if A is near B
and B is near C, all three become one group even if A and C are farther apart.
The table gives Pearson/Spearman correlations across the resulting groups.

| Maximum polygon gap | Group count | Largest group | Housing total | Building | Tent | Raster total |
|---:|---:|---:|---:|---:|---:|---:|
| Touching (0 m) | 40 | 2 sites | 0.251 / 0.381 | 0.490 / 0.509 | 0.160 / 0.320 | 0.265 / 0.459 |
| 50 m | 27 | 6 sites | 0.358 / 0.452 | 0.403 / 0.408 | 0.300 / 0.420 | 0.335 / 0.508 |
| 100 m | 14 | 11 sites | 0.735 / 0.862 | 0.701 / 0.661 | 0.679 / 0.857 | 0.648 / 0.950 |
| 250 m | 2 | 44 sites | Not meaningful | Not meaningful | Not meaningful | Not meaningful |

Grouping improves correlations, particularly at 100 m, but reduces the sample
to 14 groups, including a group of 11 sites. At 250 m, 44 sites collapse into
one group, leaving too few groups for a meaningful correlation. Grouping does
not alter the overall totals or remove their bias. The 100 m result is
suggestive that individual sites are too small a spatial support, but it is
sensitive to how groups are defined and should be checked with a non-transitive
clustering rule before drawing a substantive conclusion.

## Current interpretation

The analysis supports three conclusions:

1. The exact-site housing-unit and raster estimates have weak site-level
   correlation with SMC totals, and rank agreement is only weak to moderate.
2. A wider site buffer is not a good correction: nearby housing estimates
   quickly overwhelm the SMC site totals.
3. Correlation improves when nearby sites are combined, consistent with a
   spatial-support mismatch, but aggressive/transitive grouping can produce
   too few groups and does not fix total-population bias.

The workbook's 850-person difference between its site-row sum and total row,
the unknown building/tent composition of its population counts, and the
estimated nature of the point allocations limit interpretation. The next
useful checks are to confirm the SMC population definition and assess
non-transitive site groupings while preserving enough independent groups.
