# Import telecom exports before running 00_data.R.
#---- USER OPTIONS ----#
history_filename <- "telecoms_20261016.csv"
date_link_filename <- "telecoms_date_link.csv"

# Storm dates from the manually reviewed date-link file. Paths are relative to
# the project data/telecoms directory.
imports <- data.frame(
  input_file = file.path(
    c(rep("P2", 6), rep("P1", 3)),
    c(
      "22 Nov 26.csv",
      "23 Nov 26.csv",
      "24 Nov 26.csv",
      "06 Dec 26.csv",
      "07 Dec 26.csv",
      "08 Dec 26.csv",
      "Gaza sites and counts 6 DEC 26.xlsx",
      "Gaza sites and counts 7 DEC 26.xlsx",
      "Gaza sites and counts 8 DEC 26.xlsx"
    )
  ),
  provider = c(rep("P2", 6), rep("P1", 3)),
  observation_date = c(
    "2026-11-22",
    "2026-11-23",
    "2026-11-24",
    "2026-12-06",
    "2026-12-07",
    "2026-12-08",
    "2026-12-06",
    "2026-12-07",
    "2026-12-08"
  )
)

# The manually reviewed date-link file already contains these links.
new_date_links <- NULL

# Leave NULL to preview. Set to a new dated CSV filename to write an import.
output_filename <- "telecoms_20261218.csv"
#----------------------#

if (!nrow(imports)) {
  stop("Add the exports to import in USER OPTIONS.")
}

src_dir <- here::here("src", "deterministic")
source(here::here("src", "date_utils.R"))
source(file.path(src_dir, "000_telco_import_fun.R"))

env <- new.env()
source(here::here(".env"), local = env)

telecom_dir <- file.path(env$in_dir, "telecoms")
source_dir <- file.path(dirname(env$in_dir), "data", "telecoms")
imports$input_file <- file.path(source_dir, imports$input_file)
audit_dir <- file.path(env$wd, "out", "deterministic", "telco_import")
dir.create(path = audit_dir, recursive = TRUE, showWarnings = FALSE)

# A preview can add pending reviews to the register, but writes no snapshot.
output_file <- output_date_link_file <- output_audit_file <- NULL
if (!is.null(output_filename)) {
  if (
    length(output_filename) != 1L ||
      is.na(output_filename) ||
      output_filename != basename(output_filename) ||
      !endsWith(output_filename, ".csv")
  ) {
    stop("Use a new CSV filename for output_filename.")
  }
  output_file <- file.path(telecom_dir, output_filename)
  if (!is.null(new_date_links)) {
    output_date_link_file <- file.path(
      telecom_dir,
      paste0(tools::file_path_sans_ext(output_filename), "_date_link.csv")
    )
  }
  output_audit_file <- file.path(audit_dir, output_filename)
}

source(here::here("src", "pipeline_logging.R"))
log_prefix <- paste(
  "000_telco_import",
  paste(sort(unique(imports$provider)), collapse = "-"),
  min(imports$observation_date),
  "to",
  max(imports$observation_date),
  sep = "_"
)
log_prefix <- gsub("[^A-Za-z0-9_-]", "-", log_prefix)
run_log <- start_pipeline_log(log_dir = audit_dir, prefix = log_prefix)

result <- telco_import(
  imports = imports,
  history_file = file.path(telecom_dir, history_filename),
  date_link_file = file.path(telecom_dir, date_link_filename),
  new_date_links = new_date_links,
  output_file = output_file,
  output_date_link_file = output_date_link_file,
  colocation_register_file = file.path(source_dir, "colocation_register.csv"),
  output_audit_file = output_audit_file
)
print(result$checks, row.names = FALSE)
finish_pipeline_log(run_log)
