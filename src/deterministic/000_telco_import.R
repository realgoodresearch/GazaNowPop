# Import telecom exports before running 00_data.R.
#---- USER OPTIONS ----#
history_filename <- "telecoms_20261016.csv"
date_link_filename <- "telecoms_date_link.csv"

# Pending P2 exports. Paths are relative to the project data/telecoms directory.
imports <- data.frame(
  input_file = file.path(
    "P2",
    c(
      "22 Nov 26.csv",
      "23 Nov 26.csv",
      "24 Nov 26.csv",
      "06 Dec 26.csv",
      "07 Dec 26.csv",
      "08 Dec 26.csv"
    )
  ),
  provider = "P2",
  observation_date = c(
    "2026-11-22",
    "2026-11-23",
    "2026-11-24",
    "2026-12-06",
    "2026-12-07",
    "2026-12-08"
  )
)

# Link each P2 observation to its own date. P1 has no matching observation.
new_date_links <- data.frame(
  date = imports$observation_date,
  provider1 = NA_character_,
  provider2 = imports$observation_date
)

# Leave NULL to preview. Set to a new dated CSV filename to write an import.
output_filename <- "telecoms_20261214.csv"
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
  audit_dir <- file.path(
    env$wd,
    "out",
    "deterministic",
    "private",
    "telecom_import"
  )
  dir.create(
    path = audit_dir,
    recursive = TRUE,
    showWarnings = FALSE,
    mode = "0700"
  )
  output_audit_file <- file.path(audit_dir, output_filename)
}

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
