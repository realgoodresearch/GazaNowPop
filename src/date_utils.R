# Parse date strings from external data without relying on locale defaults.
parse_input_date <- function(x, allow_missing = FALSE) {
  x <- trimws(as.character(x))
  result <- as.Date(rep(NA_character_, length(x)))

  is_ymd <- grepl("^\\d{4}[-/]\\d{1,2}[-/]\\d{1,2}$", x)
  is_mdy <- grepl("^\\d{1,2}/\\d{1,2}/\\d{4}$", x)

  result[is_ymd] <- as.Date(
    gsub("/", "-", x[is_ymd]),
    format = "%Y-%m-%d"
  )
  result[is_mdy] <- as.Date(x[is_mdy], format = "%m/%d/%Y")

  invalid <- (!is_ymd & !is_mdy) | is.na(result)
  if (allow_missing) invalid[is.na(x) | x == ""] <- FALSE
  if (any(invalid)) {
    stop(
      "Failed to parse ",
      sum(invalid),
      " date value(s). Examples: ",
      paste(head(unique(x[invalid]), 5), collapse = ", "),
      call. = FALSE
    )
  }

  result
}
