# Source src/date_utils.R before using these import functions.
read_telco_export <- function(input_file, provider, observation_date) {
  if (!provider %in% c("P1", "P2")) stop("Provider must be P1 or P2.")
  raw <- switch(
    tolower(tools::file_ext(input_file)),
    csv = read.csv(input_file, colClasses = "character", check.names = FALSE),
    xlsx = readxl::read_excel(input_file, col_types = "text"),
    stop("Expected a CSV or XLSX export: ", basename(input_file))
  )
  if (!nrow(raw)) stop("The export has no observations: ", basename(input_file))
  names(raw) <- tolower(trimws(names(raw)))
  field <- function(choices) {
    column <- intersect(choices, names(raw))
    if (length(column) != 1L) {
      stop("Expected one ", paste(choices, collapse = " / "), " column in ",
           basename(input_file), ".")
    }
    raw[[column]]
  }
  if ("date_" %in% names(raw) &&
      any(parse_input_date(raw$date_) != observation_date)) {
    stop("Observation date does not match the export: ", basename(input_file))
  }

  number <- function(x) suppressWarnings(as.numeric(gsub("[,[:space:]]", "", x)))
  data.frame(
    provider = provider,
    date = observation_date,
    site_name = trimws(field(c("site address", "site_name"))),
    latitude = number(field("latitude")),
    longitude = number(field("longitude")),
    number_of_subscriptions = number(field(c("count", "counts", "idlesubs", "active subs")))
  )
}

valid_telco_coordinates <- function(records) {
  is.finite(records$latitude) & abs(records$latitude) <= 90 &
    is.finite(records$longitude) & abs(records$longitude) <= 180
}

# Find exact row-set matches to historical observations from either provider.
# Sort the fields so export row order does not affect the comparison.
find_historical_telco_matches <- function(records, history) {
  fields <- c("site_name", "latitude", "longitude", "number_of_subscriptions")
  historical_dates <- sort(unique(history$date[!is.na(history$date)]))
  matched <- historical_dates[vapply(historical_dates, function(date) {
    candidate <- history[history$date == date, fields, drop = FALSE]
    current <- records[fields]
    if (nrow(candidate) != nrow(current)) return(FALSE)
    candidate <- candidate[do.call(order, candidate), , drop = FALSE]
    current <- current[do.call(order, current), , drop = FALSE]
    rownames(candidate) <- rownames(current) <- NULL
    isTRUE(all.equal(candidate, current, check.attributes = FALSE))
  }, logical(1))]
  matched <- matched[matched != records$date[1]]
  list(
    dates = matched,
    providers = sort(unique(history$provider[history$date %in% matched]))
  )
}

# Use the latest prior location only if the recent observations agree.
recover_telco_coordinates <- function(records, history) {
  earlier <- history[history$provider == records$provider[1] &
                     history$date < records$date[1] & valid_telco_coordinates(history), ]
  site_key <- function(x) toupper(trimws(x))
  source_dates <- as.Date(rep(NA_character_, nrow(records)))
  for (i in which(is.na(records$latitude) | is.na(records$longitude))) {
    name <- site_key(records$site_name[i])
    if (is.na(name) || !nzchar(name)) next
    matches <- earlier[which(site_key(earlier$site_name) == name), ]
    recent <- head(sort(unique(matches$date), decreasing = TRUE), 3L)
    candidates <- unique(matches[matches$date %in% recent, c("latitude", "longitude")])
    if (nrow(candidates) != 1L) next
    if (any(vapply(c("latitude", "longitude"), function(axis) {
      !is.na(records[[axis]][i]) && records[[axis]][i] != candidates[[axis]]
    }, logical(1)))) next
    records[i, c("latitude", "longitude")] <- candidates
    source_dates[i] <- recent[1]
  }
  list(records = records, source_dates = source_dates)
}

split_telco_site_names <- function(site_names) {
  lapply(strsplit(toupper(site_names), ";", fixed = TRUE), trimws)
}

# Apply approved rules only to groups observed at one location on this date.
apply_telco_colocation_rules <- function(records, rules) {
  rules$status <- rep("pending_review", nrow(rules))
  rules$retained_site <- rep(NA_character_, nrow(rules))
  rules$retained_subscribers <- rep(NA_real_, nrow(rules))
  rules$removed_site_count <- integer(nrow(rules))
  for (i in which(rules$action != "review")) {
    key <- toupper(trimws(records$site_name))
    sites <- split_telco_site_names(rules$site_names[i])[[1]]
    rows <- lapply(sites, function(site) which(key == site))
    if (any(lengths(rows) == 0L)) {
      rules$status[i] <- "site_not_present"
      next
    }
    if (any(lengths(rows) != 1L)) {
      rules$status[i] <- "site_repeated"
      next
    }
    rows <- unlist(rows)
    pair <- records[rows, , drop = FALSE]
    if (!all(valid_telco_coordinates(pair)) ||
        nrow(unique(pair[c("latitude", "longitude")])) != 1L) {
      rules$status[i] <- "locations_do_not_match"
      next
    }
    action <- rules$action[i]
    if (action == "delete") {
      records <- records[-rows, , drop = FALSE]
      rules$status[i] <- "applied"
      rules$removed_site_count[i] <- length(rows)
      next
    }
    counts <- pair$number_of_subscriptions
    if (any(!is.finite(counts) | counts < 0)) {
      rules$status[i] <- "invalid_counts"
      next
    }
    if (action == "sum") {
      retained <- rows[1]
      subscribers <- sum(counts)
    } else if (action == "max") {
      # In a tie, use the first site listed in the register.
      retained <- rows[which.max(counts)]
      subscribers <- max(counts)
    } else {
      keep <- toupper(trimws(substring(action, 6L)))
      retained <- rows[match(keep, sites)]
      subscribers <- records$number_of_subscriptions[retained]
    }
    if (!is.finite(subscribers)) {
      rules$status[i] <- "invalid_counts"
      next
    }
    records$number_of_subscriptions[retained] <- subscribers
    rules$retained_site[i] <- records$site_name[retained]
    rules$retained_subscribers[i] <- subscribers
    rules$removed_site_count[i] <- length(rows) - 1L
    rules$status[i] <- "applied"
    records <- records[-setdiff(rows, retained), , drop = FALSE]
  }
  list(records = records, audit = rules)
}

# Group valid records at exactly the same location without exposing coordinates.
find_telco_colocation_reviews <- function(records, rules) {
  records <- records[valid_telco_coordinates(records), ]
  coords <- records[c("latitude", "longitude")]
  sites <- toupper(trimws(records$site_name))
  groups <- split_telco_site_names(rules$site_names)
  rows <- list()
  overlapping <- 0L
  for (i in which(duplicated(coords, fromLast = TRUE) & !duplicated(coords))) {
    at_location <- coords$latitude == coords$latitude[i] &
      coords$longitude == coords$longitude[i]
    names <- sort(unique(sites[at_location & !is.na(sites) & nzchar(sites)]))
    if (length(names) < 2L) next
    if (any(vapply(groups, setequal, logical(1), names))) next
    if (any(grepl(";", names, fixed = TRUE)) || any(names %in% unlist(groups))) {
      overlapping <- overlapping + 1L
      next
    }
    rows[[length(rows) + 1L]] <- data.frame(
      provider = records$provider[i],
      observation_date = records$date[i],
      site_names = paste(names, collapse = "; "),
      action = "review",
      reason = "Shared coordinates detected during import. Verify location and subscriber overlap."
    )
    groups <- c(groups, list(names))
  }
  list(rows = do.call(rbind, rows), overlapping = overlapping)
}

# Supply a register path to record newly detected co-locations, even during preview.
# Supply explicit output paths to write a new consolidated snapshot or date links.
# imports columns: input_file, provider, observation_date (YYYY-MM-DD).
# new_date_links columns: date, provider1, provider2 (YYYY-MM-DD, or NA for one provider).
# Private register columns: provider, observation_date, site_names, action, reason.
# Separate names with semicolons. Actions: review, sum, max, keep:SITE_NAME, delete.
telco_import <- function(imports, history_file, date_link_file,
                         new_date_links = NULL, output_file = NULL,
                         output_date_link_file = NULL, colocation_register_file = NULL,
                         output_audit_file = NULL) {
  if (!nrow(imports) || !all(c("input_file", "provider", "observation_date") %in% names(imports))) {
    stop("Supply at least one import with input_file, provider and observation_date.")
  }
  iso_date <- function(x, field, allow_missing = FALSE) {
    x <- as.character(x)
    valid <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", x)
    if (allow_missing) valid[is.na(x)] <- TRUE
    if (!all(valid)) {
      stop(field, " must use YYYY-MM-DD.", call. = FALSE)
    }
    parse_input_date(x, allow_missing = allow_missing)
  }
  imports$observation_date <- iso_date(imports$observation_date, "Import observation dates")
  imports <- imports[order(imports$observation_date, imports$provider), ]
  if (anyDuplicated(imports[c("provider", "observation_date")])) {
    stop("Supply only one export per provider observation date.")
  }

  register <- NULL
  if (!is.null(colocation_register_file)) {
    fields <- c("provider", "observation_date", "site_names", "action", "reason")
    register_exists <- file.exists(colocation_register_file)
    register <- if (register_exists) {
      read.csv(colocation_register_file, colClasses = "character")
    } else as.data.frame(setNames(rep(list(character()), length(fields)), fields))
    register_columns <- names(register)
    if (!identical(sort(fields), sort(register_columns))) {
      stop("The co-location register must contain provider, observation_date, site_names, action and reason.")
    }
    register_path <- normalizePath(colocation_register_file, mustWork = FALSE)
    other_paths <- c(imports$input_file, history_file, date_link_file, output_file,
                     output_date_link_file, output_audit_file)
    if (register_path %in% normalizePath(other_paths, mustWork = FALSE)) {
      stop("The co-location register must be separate from source and output files.")
    }
    register <- register[fields]
    register[] <- lapply(register, trimws)
    if (anyNA(register) || any(!nzchar(as.matrix(register))) ||
        any(!register$provider %in% c("P1", "P2"))) {
      stop("Register rows require a valid provider, date, site names, action, and reason.")
    }
    # Spreadsheet exports can replace ISO hyphens with unambiguous year-first slashes.
    slash_date <- grepl("^[0-9]{4}/[0-9]{2}/[0-9]{2}$", register$observation_date)
    register$observation_date[slash_date] <- chartr("/", "-", register$observation_date[slash_date])
    register$observation_date <- iso_date(register$observation_date, "Co-location register dates")
    groups <- split_telco_site_names(register$site_names)
    if (any(lengths(groups) < 2L) || any(!nzchar(unlist(groups)))) {
      stop("List at least two site names per register row, separated by semicolons.")
    }
    keep <- startsWith(register$action, "keep:")
    if (any(!keep & !register$action %in% c("review", "sum", "max", "delete"))) {
      stop("Use review, sum, max, keep:SITE_NAME, or delete as the register action.")
    }
    for (i in which(keep)) {
      if (!toupper(trimws(substring(register$action[i], 6L))) %in% groups[[i]]) {
        stop("The site named in keep:SITE_NAME must appear in that row's site_names.")
      }
    }
    site_keys <- unlist(Map(function(provider, date, sites) {
      paste(provider, date, sites, sep = "|")
    }, register$provider, register$observation_date, groups))
    if (anyDuplicated(site_keys)) stop("A site can appear only once per provider and date in the register.")
  }

  history <- read.csv(history_file, colClasses = c(site_name = "character"))
  history$date <- parse_input_date(history$date)
  links <- read.csv(date_link_file, colClasses = "character")
  link_columns <- c("date", "provider1", "provider2")
  if (!all(link_columns %in% names(links))) stop("The date-link file is missing required columns.")
  links <- links[link_columns]
  for (column in link_columns) {
    links[[column]] <- parse_input_date(links[[column]], allow_missing = column != "date")
  }

  checks <- vector("list", nrow(imports))
  audit <- vector("list", nrow(imports))
  reviews <- vector("list", nrow(imports))
  for (i in seq_len(nrow(imports))) {
    input <- imports[i, ]
    rows <- read_telco_export(input$input_file, input$provider, input$observation_date)
    if (!nrow(rows)) stop("The export has no observations: ", basename(input$input_file))
    applied <- 0L
    deleted_sites <- character()
    if (!is.null(register)) {
      rules <- register[register$provider == input$provider &
                        register$observation_date == input$observation_date, ]
      resolved <- apply_telco_colocation_rules(rows, rules)
      rows <- resolved$records
      audit[[i]] <- resolved$audit
      applied <- sum(resolved$audit$status == "applied")
      deleted <- resolved$audit$action == "delete" & resolved$audit$status == "applied"
      deleted_sites <- unlist(split_telco_site_names(resolved$audit$site_names[deleted]))
    }
    repair <- recover_telco_coordinates(rows, history)
    rows <- unique(repair$records)
    historical_matches <- find_historical_telco_matches(rows, history)
    historical_exact_match <- length(historical_matches$dates) > 0L
    previous <- history[history$provider == input$provider &
                        history$date == input$observation_date, ]
    # The importer appends observations. Require a pre-import snapshot to replace
    # a date that already contains a site now marked for deletion.
    delete_requires_earlier_snapshot <- any(toupper(trimws(previous$site_name)) %in% deleted_sites)
    combined <- unique(rbind(previous, rows))
    valid_xy <- valid_telco_coordinates(combined)
    invalid_coordinates <- sum(!valid_xy)
    invalid_counts <- sum(!is.finite(combined$number_of_subscriptions) |
                           combined$number_of_subscriptions < 0)
    repeated_sites <- sum(duplicated(toupper(trimws(combined$site_name))))
    repeated_locations <- sum(duplicated(combined[valid_xy, c("latitude", "longitude")]))
    missing_site_names <- sum(is.na(combined$site_name) | !nzchar(combined$site_name))
    no_records <- nrow(combined) == 0L
    overlapping <- 0L
    if (!is.null(register)) {
      detected <- find_telco_colocation_reviews(combined, rules)
      reviews[i] <- list(detected$rows)
      overlapping <- detected$overlapping
    }
    checks[[i]] <- data.frame(
      source_file = basename(input$input_file), provider = input$provider,
      observation_date = input$observation_date,
      recovered_coordinates = sum(!is.na(repair$source_dates)),
      coordinate_source_dates = paste(sort(unique(na.omit(repair$source_dates))), collapse = ";"),
      historical_exact_match = historical_exact_match,
      historical_match_dates = paste(historical_matches$dates, collapse = ";"),
      historical_match_providers = paste(historical_matches$providers, collapse = ";"),
      identical_rows_removed = nrow(repair$records) - nrow(rows),
      invalid_coordinates = invalid_coordinates, invalid_counts = invalid_counts,
      missing_site_names = missing_site_names,
      no_records = no_records,
      delete_requires_earlier_snapshot = delete_requires_earlier_snapshot,
      repeated_sites = repeated_sites, repeated_locations = repeated_locations,
      colocation_rules_applied = applied,
      new_review_entries = if (is.null(reviews[[i]])) 0L else nrow(reviews[[i]]),
      overlapping_register_groups = overlapping,
      passed = !any(c(no_records, delete_requires_earlier_snapshot, invalid_coordinates,
                      invalid_counts, missing_site_names, historical_exact_match,
                      repeated_sites, repeated_locations) > 0)
    )
    if (checks[[i]]$passed) {
      append_rows <- !tail(duplicated(rbind(previous, rows)), nrow(rows))
      history <- rbind(history, rows[append_rows, ])
    }
  }
  checks <- do.call(rbind, checks)
  audit <- do.call(rbind, audit)
  reviews <- do.call(rbind, reviews)
  if (!is.null(reviews)) {
    old_umask <- Sys.umask("0077")
    on.exit(Sys.umask(old_umask), add = TRUE)
    write.table(
      x = reviews[register_columns],
      file = colocation_register_file,
      append = register_exists,
      col.names = !register_exists,
      row.names = FALSE,
      sep = ","
    )
    stopifnot(Sys.chmod(colocation_register_file, mode = "0600"))
  }

  if (!is.null(new_date_links)) {
    if (!identical(sort(names(new_date_links)), sort(link_columns))) {
      stop("New date links must contain date, provider1 and provider2.")
    }
    new_date_links <- new_date_links[link_columns]
    for (column in link_columns) {
      new_date_links[[column]] <- iso_date(
        new_date_links[[column]], paste("New date-link", column),
        allow_missing = column != "date"
      )
    }
    if (any(is.na(new_date_links$provider1) & is.na(new_date_links$provider2))) {
      stop("Every new date link must include at least one provider observation.")
    }
    if (anyDuplicated(new_date_links$date) || any(new_date_links$date %in% links$date)) {
      stop("New reference dates must be unique and absent from the existing date links.")
    }
    for (i in 1:2) {
      available <- history$date[history$provider == paste0("P", i)]
      requested <- new_date_links[[paste0("provider", i)]]
      if (any(!requested[!is.na(requested)] %in% available)) {
        stop("A proposed date link has no matching P", i, " observation.")
      }
    }
    links <- rbind(links, new_date_links)
  }

  if (!is.null(output_file) && any(checks$colocation_rules_applied > 0) && is.null(output_audit_file)) {
    stop("Supply output_audit_file when writing a snapshot with applied co-location rules.")
  }
  if (!is.null(output_audit_file) && is.null(register)) {
    stop("An audit output requires a co-location register.")
  }
  outputs <- c(output_file, output_date_link_file, output_audit_file)
  if (length(outputs)) {
    if (!all(checks$passed)) stop("Import checks failed. Preview without output paths to inspect the issues.")
    if (!is.null(output_date_link_file) && (is.null(output_file) || is.null(new_date_links))) {
      stop("To publish new date links, supply new_date_links and both output paths.")
    }
    destinations <- file.path(normalizePath(dirname(outputs), mustWork = TRUE), basename(outputs))
    if (any(file.exists(outputs)) || anyDuplicated(destinations)) {
      stop("Choose distinct new output files. Import does not overwrite existing files.")
    }
    old_umask <- Sys.umask("0077")
    on.exit(Sys.umask(old_umask), add = TRUE)
    if (!is.null(output_file)) write.csv(history, output_file, row.names = FALSE)
    if (!is.null(output_date_link_file)) write.csv(links, output_date_link_file, row.names = FALSE)
    if (!is.null(output_audit_file)) write.csv(audit, output_audit_file, row.names = FALSE)
  }

  list(checks = checks, data = history, date_links = links,
       colocation_audit = audit, new_register_entries = reviews)
}
