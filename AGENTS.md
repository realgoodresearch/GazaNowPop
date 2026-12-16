# Repository guidance for agents

## Purpose and repository identity

- The canonical GitHub repository for this working tree is
  `realgoodresearch/GazaNowPop`, represented by the `origin` remote.
- This repository contains reproducible R workflows for near-real-time Gaza
  population estimation from aggregated, anonymised telecommunications data,
  geospatial covariates, and displacement-site information.
- The main workflows are:
  - Run the deterministic workflow in order: `src/deterministic/00_data.R`
    prepares inputs, `src/deterministic/10_model.R` estimates population, and
    `src/deterministic/20_results.R` generates standard administrative results.
  - `src/bayesian/00_data.R`: prepare the legacy Bayesian inputs in `out/bayesian/data`,
    including flood and storm-vulnerability covariates.
  - `src/deterministic/01_data_site_masterlist.R`: prepare site records and
    polygons in `out/deterministic/data/sites`. Run before requesting
    age-sex results in `20_results.R`.
  - `src/deterministic/`: fit the deterministic nowcast and produce summaries,
    change estimates, quality-control outputs, and demographic products.
  - `src/bayesian/`: fit and evaluate versioned Stan models, run
    cross-validation, map estimates, and prepare results.
- Source datasets and generated outputs normally live outside tracked source
  files. Local paths and API credentials are supplied through `.env`.
- Put standalone population analysis scripts in `analysis/`. Write generated
  analysis products under `wd/out/analysis/<script_name>/`; keep sensitive
  population results out of the repository.

## Communication and authorization

- Keep explanations and status reports concise unless the user requests detail.
- A question authorizes the read-only checks needed to answer it. Make edits
  or start a workflow only when the user requests that work.
- Do not expand a review or diagnostic request into an implementation or a
  model run without authorization.
- Before a new data or model run, establish the intended reference date, input
  vintages, model type and version, parameters, output location, overwrite
  behavior, and expected runtime. Ask before choosing any of these when the
  choice would affect the scientific or humanitarian interpretation.
- If an unresolved question or choice affects the task's scope, inputs,
  methods, interpretation, or outputs, stop the dependent work and discuss it
  with the user before deciding. Do not treat silence or an unanswered
  question as approval to choose and proceed. State what is unclear, why it
  matters, and the decision needed; continue only work that does not depend on
  that decision. Once the user has resolved the choice, proceed without asking
  them to approve it again.
- Report assumptions, warnings, failed checks, and blockers plainly. Do not
  describe a run as successful merely because a script completed.

## Data, credential, and output safety

- Treat `.env` as local and potentially sensitive. Do not print, quote,
  commit, or expose its contents. Use `example_env` for safe configuration
  documentation, with placeholders only.
- Treat telecommunications records, site-management data, population
  estimates, and fine-scale spatial outputs as sensitive humanitarian data.
  Show only the minimum record-level detail needed for the task.
- For telecom questions, run calculations locally and inspect only the
  minimum aggregate results needed to answer. Do not open, preview, or print
  raw records or record-level outputs. If direct inspection is necessary,
  ask the user first, explain why, and propose an alternative that avoids
  viewing the records.
- Do not commit external inputs, GeoPackages, shapefiles, rasters, fitted model
  objects, logs, or generated outputs unless the user explicitly requests a
  reviewed exception. The tracked files under `data/evacuation_orders/` are
  repository reference inputs, not a precedent for committing other data.
- Never overwrite or delete source datasets. Before a script that writes with
  `overwrite = TRUE` or `append = FALSE`, resolve and report its input and
  output paths and confirm that replacing generated output is intended.
- Treat raw telecom exports, existing input snapshots, and the existing date
  links as read-only during import. Write reviewed imports to new files and
  keep coordinate repairs out of the source exports.
- Keep the co-location register at `data/telecoms/colocation_register.csv` in the external project data directory
  and import audits under `out/deterministic/telco_import/`.
  Register decisions apply to a specific provider and observation date.
  When given a register path, previews append newly detected groups as
  `review`. Pending review entries do not authorize combining subscriber counts.
- Preserve CRS metadata, geometry validity, Arabic text encoding, and existing
  administrative identifiers. Use an appropriate projected CRS for distance,
  buffer, and area operations.
- Do not disclose credentials, private data, or sensitive outputs in GitHub
  issues, commits, pull requests, logs, or chat summaries.

## Issue-driven Git workflow

1. Start substantial development with a concise issue stating the problem,
   desired outcome, scope, acceptance criteria, and important non-goals.
2. Create an issue-scoped branch from `main`, named
   `issue-<number>-<short-description>`.
3. Keep the issue current with concise comments at every major planning,
   execution, analysis, and verified implementation milestone. Record what was
   completed, validation performed, new findings or decisions, blockers, and
   actionable TODOs so another contributor can resume. Keep sensitive inputs
   and outputs out of issue comments. Use real Markdown line breaks, not
   literal `\n`, and verify comments after posting.
4. Keep each change focused. Do not mix a dated operational update, model
   change, refactor, dependency change, or unrelated cleanup in one commit.
5. Commit at meaningful, verified milestones with concise imperative subjects.
   Before committing, summarize the proposed commit, current diff, and checks
   performed. An instruction to commit the work is explicit approval. Do not
   ask again unless the proposed scope has changed.
6. The upstream for an issue branch is the branch of the same name in
   `realgoodresearch/GazaNowPop`. Before pushing an approved commit, verify that
   `origin` points to that repository. Set the upstream on the first push if it
   is not configured. Confirm the destination if the remote or configured
   upstream differs from this convention or cannot be verified.
7. When ready, open a pull request to `main`, link the issue, and report the
   behavior and validation. Do not merge, close issues, delete branches,
   force-push, or rewrite shared history without explicit authorization.

## Working practices

- Keep this file current when user feedback establishes a material workflow or
  repository rule. Agents are responsible for preserving those preferences.
- Check `git status --short --branch` before editing, committing, switching
  branches, or running tools that can modify tracked files. Preserve unrelated
  and pre-existing user changes; never stage, alter, or discard them without
  explicit authorization.
- Run scripts from the repository root unless an existing wrapper explicitly
  requires another location. Respect the scripts' `.env`, `here::here()`, and
  working-directory conventions rather than introducing machine-specific
  paths.
- Follow numbered scripts in dependency order. Shared data preparation must
  precede deterministic or Bayesian modelling; model fitting must precede
  evaluation, cross-validation summaries, maps, or final results that consume
  its artifacts.
- Keep reference dates and, for Bayesian runs, model names consistent across
  all stages of a run. Confirm that a requested date exists in the prepared
  telecoms data and that downstream paths resolve to the intended model output.
- Keep code simple and easy to read. A workflow script should read top to
  bottom as an outline. Use short comments to explain what each step does
  and put named arguments on separate lines in multiline calls.
- Prefer a few reusable functions that take explicit inputs and return a
  useful data product. Call a function more than once when that is clearer
  than passing a complex list. Write reproducible outputs directly to their
  configured paths. Use explicit `overwrite` arguments where replacement needs
  control. Generated CSVs that can quickly be recreated may be replaced
  directly. Add staging or orchestration only when the workflow needs it.
- Prefer small, reviewable changes. Keep run-specific dates, input filenames,
  thresholds, radii, model versions, and assumptions visible and explain why
  they changed.
- Do not silently install or upgrade R packages, CmdStan, compilers, or system
  libraries. Explain the need and obtain approval before changing the
  environment. `requirements.R` installs software and is not a read-only check.
- Size parallel work conservatively. Ensure core and chain counts are positive
  and feasible, and do not assume all detected cores are available.
- For a long-running process, report that it is running and stop polling unless
  the user explicitly asks for monitoring. If monitoring is requested, poll at
  a low and progressively decreasing frequency and report only completion,
  failure, or a condition requiring attention.

## New-run checklist

Before a dated nowcast, record and validate:

1. The reference date and whether the deterministic workflow, a Bayesian model,
   or both are in scope.
2. Exact telecoms, tent, displacement-site, building, damage, evacuation,
   flood, storm, boundary, and age-sex input versions used by the run.
3. The resolved working, input, and output directories, plus overwrite
   expectations. Do not expose credentials while checking configuration.
4. Deterministic parameters such as grid size, tower radius, total-population
   scaling, coverage assumptions, and masks; or Bayesian model version, Stan
   configuration, chains, cores, seeds, iterations, and cross-validation plan.
5. Required files, columns, date coverage, provider codes, administrative IDs,
   CRS, geometry types, invalid or empty geometries, missing values, duplicate
   towers or sites, and implausible or negative counts.
6. Which supplemental results are required. Configure them in `20_results.R`,
   which computes the interzone table before adding age-sex estimates and
   writes separately named supplemental products. Run
   `11_housing_unit_population.R` with the boundary used to build the model
   grid. It writes point estimates under `model/<date>/housing_unit_population/`;
   Step 20 copies the point layer and provenance into results without aggregating
   the points. Use only regenerated outputs that passed boundary and
   cell-allocation checks. The one-off SMC comparison lives in
   `analysis/dec-2026-rain-storm/`.

Shared deterministic settings are in `src/deterministic/config.R`. The scripts
default to the exact 100 m grid
(`grid_version <- "exact-100m-v1"`) and coastal expansion
(`coverage_version <- "coastal-tents-v1"`). They read and write under
`out/deterministic/coastal-tents-v1/exact-100m-v1`. Step `00` uses the selected
tent inventory to extend the AOI and records the tent filename, building source,
and building layer in `input_vintages.csv`. Step `30` reads those values to
reconstruct the model's housing inputs. Use `grid_version <- "historical"` and
`coverage_version <- NULL` throughout to reproduce the original workflow.
Keep both dates on the same grid and coverage version for population change.
Step `20` publishes grid metadata alongside results.

Use one workflow root per grid and coverage version. Shared inputs prepared by
Step `00`, including its telecom quality report, belong in that root's `data/`
directory and are shared across provider modes. Provider-specific model and
results products belong under `single-p1/`, `single-p2/`, or the default
provider-mode paths beneath the same root. Other step-specific audits use a
folder named for the step under `out/deterministic/`, such as `telco_import/`.

Step `00` writes telecom quality checks in the shared workflow `data/`
directory. Keep provider-level counts and warnings internal. Step
`20` can publish the neighbourhood share of model-available
housing covered by either provider's modelled catchments. This does not
measure observed signal coverage.

The default provider mode is `c("P1", "P2")`. Set `active_providers` to
`"P1"` or `"P2"` in `src/deterministic/config.R` to run one provider.
Single-provider model, result, and validation outputs live under `single-p1`
or `single-p2` within the grid and coverage version. They share the prepared
inputs. Run comparisons only within the same provider mode.

To import new telecom observations, run `src/deterministic/000_telco_import.R`.
Set the source paths, providers, observation dates and any new date links in its
USER OPTIONS. Preview first, then set `output_filename` to write a new snapshot.
Select that snapshot and its date-link file in `00_data.R`.

After a run, report the exact parameters and inputs, elapsed time, warnings or
failures, output paths, and checks appropriate to the workflow. At minimum,
check population totals and conservation, raster/admin agreement, spatial
coverage, missing outputs, invalid geometries, and plausibility relative to the
previous accepted run. For Bayesian models also report convergence and sampling
diagnostics, posterior predictive or in-sample fit, and cross-validation results
when available.

## R, spatial, and model conventions

- Follow the style of the surrounding script. Use clear object names,
  `file.path()` for paths, and recursive directory creation where needed.
- Standalone scripts normally begin by clearing the R session and running
  garbage collection. Reusable helper files must not clear the caller's state.
- Put inexpensive validation at data boundaries and fail with actionable
  messages when required files, dates, columns, CRS, geometry, or numeric
  constraints are missing.
- Make spatial transformations deliberate. Use projected coordinates for
  metric operations, retain the intended geometry column when joining data,
  and check results after rasterization, projection, intersection, buffering,
  Voronoi construction, and geometry repair.
- Keep scientific changes separate from portability or execution fixes. Do not
  change population scaling, masks, penetration assumptions, priors,
  likelihoods, covariates, or post-processing semantics without documenting
  the rationale and validating the effect.
- Preserve reproducibility for Bayesian work: record model configuration,
  reference date, seeds, chain settings, CmdStan version, diagnostics, and
  saved artifacts. Never infer convergence from completion alone.

## Validation

- Run the narrowest meaningful check while editing, then broaden verification
  in proportion to risk.
- Syntax-parse edited R files when possible. Exercise helper functions with
  small deterministic fixtures before a full geospatial or Bayesian run.
- Do not execute expensive data preparation, Stan sampling, cross-validation,
  mapping downloads, or full result production unless the user explicitly
  requests the run.
- For data changes, check schema, dates, row and feature counts, provider and
  administrative coverage, CRS, geometry validity, and representative output
  summaries.
- For deterministic changes, check tower catchments and coverage, mask values,
  subscriber redistribution, population totals, household-size plausibility,
  and agreement between gridded and administrative summaries.
- For Bayesian changes, report compilation and sampling settings, divergences,
  treedepth and energy warnings, R-hat, effective sample size, trace behavior,
  predictive fit, and out-of-sample metrics as relevant.
- Report exact commands and results, including checks that were skipped and
  why. Do not claim validation that was not performed.
