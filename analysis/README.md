# Population analyses

Put standalone analyses in this directory. Group related multi-step analysis
scripts in a named subdirectory with a README that explains their run order
and dependencies. The single-provider calibration suite is in
`single-provider-calibration/`. Keep unrelated analyses, such as the
storm-change analysis, separate.

Write generated products under `wd/out/analysis/<script_name>/`, keeping
population estimates and fine-scale derived results outside the repository.
