# Write script output and R warnings to a unique log file.
start_pipeline_log <- function(log_dir, prefix) {
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  timestamp <- format(Sys.time(), "%Y%m%dT%H%M%OS3", tz = "UTC")
  timestamp <- gsub("[^0-9A-Za-z]", "", timestamp)
  log_file <- file.path(
    log_dir,
    paste0(prefix, "_", timestamp, "_", Sys.getpid(), ".log")
  )
  connection <- file(log_file, open = "wt", encoding = "UTF-8")
  sink(connection, split = TRUE)
  sink(connection, type = "message")

  cat("Log file:", log_file, "\n")
  cat("Started:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
  cat("R version:", R.version.string, "\n")
  cat("Working directory:", getwd(), "\n\n")

  list(file = log_file, connection = connection)
}

finish_pipeline_log <- function(log) {
  captured_warnings <- warnings()
  if (length(captured_warnings)) {
    cat("\nR warning summary:\n")
    cat(paste(capture.output(print(captured_warnings)), collapse = "\n"), "\n")
  }
  cat("\nFinished:", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n")
  flush(log$connection)
  sink(type = "message")
  sink()
  close(log$connection)
  invisible(log$file)
}
