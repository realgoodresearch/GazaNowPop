# GazaNowPop
> Population nowcasting for Gaza neighbourhoods using aggregated and anonymised telecommunications data

This repository contains source code developed to estimate populations inside Gaza in near real-time to support international humanitarian response led by the United Nations Office for the Coordination of Humanitarian Affairs.  

## Setup

Run scripts from the repository root. Use [example_env](example_env) to set up a local `.env` with project paths and any credentials needed for downloads. Keep `.env` out of Git. The core workflow uses R with packages including `dplyr`, `terra`, `sf`, `purrr`, and `here`. See [requirements.R](requirements.R) for package setup.

The deterministic workflow needs approved telecoms snapshots and date links, administrative boundaries, building footprints and damage data, tents, and evacuation inputs. The repository includes reference evacuation orders and blocks. Review the input filenames, vintages, and write options in each script’s **USER OPTIONS** before running it.

## Deterministic workflow

In [config.R](src/deterministic/config.R), set the reference date in `YYYY-MM-DD` format and choose the active providers. The defaults are both providers, the exact 100 m grid (`exact-100m-v1`), and coastal extensions for tents (`coastal-tents-v1`). To use the original grid and boundary, set `grid_version <- "historical"` and `coverage_version <- NULL`.

| Step | What it does |
| --- | --- |
| [000_telco_import.R](src/deterministic/000_telco_import.R) | Optional. Prepare a new telecoms snapshot and date links from provider exports. |
| [00_data.R](src/deterministic/00_data.R) | Check telecoms inputs for the selected date and providers. Prepare the model grid, administrative boundaries, building and tent layers, and evacuation inputs. Record source vintages in `input_vintages.csv`. |
| [01_data_site_masterlist.R](src/deterministic/01_data_site_masterlist.R) | Optional. Download and clean displacement-site records and polygons. Run before step 20 when using its age-sex supplement. |
| [10_model.R](src/deterministic/10_model.R) | Build tower catchments, distribute subscribers across available housing, estimate population on the grid, and split estimates between buildings and tents. |
| [11_housing_unit_population.R](src/deterministic/11_housing_unit_population.R) | Optional. Redistribute gridded estimates to building and tent points, check conservation by cell, and record provenance before step 20. |
| [20_results.R](src/deterministic/20_results.R) | Produce gridded and administrative summaries and neighbourhood housing coverage. Script options enable change estimates, validation, interzone summaries, and age-sex estimates. |
| [smc_validation.R](analysis/smc-site-validation-oct-2026/smc_validation.R) | One-off analysis. Compare estimates with the configured Site Management Cluster workbook using matching grid and housing-unit point estimates. |

For a standard estimate, run these commands after setting the options.

```sh
Rscript src/deterministic/00_data.R
Rscript src/deterministic/10_model.R
Rscript src/deterministic/20_results.R
```

With default grid and boundary settings, the workflow root is `<wd>/out/deterministic/coastal-tents-v1/exact-100m-v1/`. Each grid and coverage version has its own workflow root. Step 00 writes shared prepared inputs and its telecom quality report to that root's `data/` directory; these inputs are shared across provider modes. Steps 10 and 20 write provider-specific outputs under `model/<date>/` and `results/<date>/supplementary_data/`, with single-provider outputs nested under `single-p1/` or `single-p2/`. A missing feed for a selected provider stops the run.

Steps 00, 10, and 20 write timestamped run logs to `<workflow root>/logs/`. Filenames identify the step, provider mode, reference date, grid, coverage version, and run time. The importer writes its log to `<wd>/out/deterministic/telco_import/`, alongside its audit. Logs are retained across reruns.

Step 00 checks all of its output paths before writing. With `overwrite <- FALSE`, it stops before any writes if one or more outputs already exist. With `overwrite <- TRUE`, it replaces the Step 00 outputs for the selected workflow root.

### Single-provider calibration

`single_provider_method` in `config.R` selects `"recency_weighted_cap"` (the default) or `"uncalibrated"`. The calibrated method derives provider-specific neighborhood factors from earlier QA-passing dates with both providers. It caps each date's factors to `[0.5, 2.0]`, combines them with a 90-day half-life, adjusts covered population, and preserves the 2.1 million total. P1+P2 runs continue to use the existing two-provider estimate.

There is no separate history-build command currently. On the first single-provider `10_model.R` run for a set of calibration inputs, the script builds a shared calibration-only history under `<workflow root>/calibration/calibration-time-series/<series_id>/`. It uses the tent map prepared by Step 00 for the current estimate and creates clearly labeled P1+P2 reference, uncalibrated P1, and uncalibrated P2 population rasters. These are calibration inputs, not production estimates. A matching history is shared by `single-p1` and `single-p2` runs.

`10_model.R` checks the history fingerprint before use. New paired-provider observations, a different tent map, or changed calibration settings produce a new history; adding only a P2-only date does not. If the inputs match an existing complete history, it is reused. The first run that builds a history also runs those historical models, so it takes longer than a standard single-date estimate. The target-date model metadata records the method and calibration series, and `model/<date>/calibration_coefficients.csv` records that date's provider-specific coefficients.

### Telecoms import and coverage

In step 000, specify the exports, observation dates, existing snapshot and date-link filenames, and any new date links. Use `NA_character_` in the date links for a provider with no observation. Set `output_filename <- NULL` to preview, or choose a new filename to write a curated snapshot without editing source exports or replacing previous snapshots. Point step 00 to the approved snapshot and matching date-link file.

The importer can fill missing coordinates from consistent reports for the same site on earlier dates. It records detected co-locations in `data/telecoms/colocation_register.csv`, including during preview. Each row applies to a provider, observation date, and group of site names separated by semicolons. `review` blocks the affected import until resolved. Use `sum` to add subscriber counts, `max` to use the highest count, `keep:SITE_NAME` to retain the named tower, or `delete` to exclude the group.

Import checks also compare each prepared export with complete historical date-level row sets from both P1 and P2. An exact match to a different historical date is flagged with the matching date and provider and blocks snapshot writing. This catches reused exports and possible provider or observation-date mis-specification; the check runs after coordinate recovery and does not print telecom records.

Step 00 writes telecoms quality checks, including changes in tower and subscriber counts against earlier comparable dates, in the selected workflow's `data/` directory. Step 000 import audits are written under `out/deterministic/telco_import/`. Review flagged drops before interpreting changes in population. The neighbourhood housing coverage output from step 20 reports the share of available housing inside modelled catchments for the selected network or networks. It describes modelled coverage and contains no tower or subscriber counts.

### Multiple dates and external analyses

Use the same grid, boundary version, and provider mode for comparisons. Confirm the input vintages and linked telecoms dates for each estimate and rebuild prepared inputs when they change. For built-in change summaries, produce step 20 results for the baseline first, then set `baseline_date` in step 20 for the later estimate.

For a stand-alone analysis, reuse the dated gridded estimates or source the relevant `_fun.R` files. [10_model.R](src/deterministic/10_model.R) shows how to load prepared inputs once and call the model functions in order. To estimate several dates in one R session, keep common inputs outside the date loop and repeat telecoms selection, masking, catchment construction, subscriber distribution, and population estimation for each date. Use [20_results_fun.R](src/deterministic/20_results_fun.R) for downstream summaries.

## Bayesian workflow

The separate [Bayesian workflow](src/bayesian) starts with [its own data preparation script](src/bayesian/00_data.R) and keeps its prepared data under `<wd>/out/bayesian/data`.

# License
Copyright (c) 2026 Real Good Research Global CIC.  
This project is licensed under the [GNU GPL v3](LICENSE).  

# Acknowledgements
This work was funded through the UN humanitarian fund for Gaza via [Acted](https://www.acted.org/) and the Site Management Cluster.

# Author
Douglas R. Leasure, PhD.  
Director and Research Data Scientist  
Real Good Research Global CIC  
[https://realgoodresearch.com](https://realgoodresearch.com)  
