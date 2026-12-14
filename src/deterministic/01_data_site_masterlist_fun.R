set_utf8_locale <- function() {
  for (locale in c("en_US.UTF-8", "C.UTF-8", "UTF-8")) {
    result <- suppressWarnings(Sys.setlocale("LC_CTYPE", locale))
    if (!is.na(result) && result != "") {
      return(invisible(result))
    }
  }

  warning("Could not set a UTF-8 locale; Arabic text may not render correctly.")
  invisible(NULL)
}

download_report_json_csv <- function(url, destfile = NULL) {
  tmpfile <- tempfile(fileext = ".json")
  on.exit(unlink(tmpfile), add = TRUE)

  report_name <- if (is.null(destfile)) "site report" else basename(destfile)
  # Download errors can contain the request URL, which includes the report key.
  status <- tryCatch(
    suppressWarnings(utils::download.file(url = url, destfile = tmpfile, mode = "wb", quiet = TRUE)),
    error = function(e) 1L
  )
  if (!isTRUE(status == 0L)) {
    stop("Download failed for ", report_name, ". Check the connection and report access.",
         call. = FALSE)
  }

  report_dat <- tryCatch(
    jsonlite::fromJSON(tmpfile, flatten = TRUE),
    error = function(e) stop("Invalid JSON returned for ", report_name, ".", call. = FALSE)
  )

  names(report_dat) <- make.names(names(report_dat), unique = TRUE)

  if (!is.null(destfile)) {
    dir.create(dirname(destfile), showWarnings = FALSE, recursive = TRUE)
    write.csv(report_dat, destfile, row.names = FALSE)
  }

  report_dat
}

# The report's point sequences list latitude before longitude.
site_polygon_from_points <- function(raw_points) {
  if (is.na(raw_points) || !nzchar(trimws(raw_points))) {
    return(NULL)
  }
  points <- trimws(strsplit(raw_points, ";", fixed = TRUE)[[1]])
  points <- points[nzchar(points)]
  coords <- lapply(points, function(point) {
    values <- regmatches(point, gregexpr("-?\\d+(?:\\.\\d+)?", point, perl = TRUE))[[1]]
    if (length(values) < 2L) return(c(NA_real_, NA_real_))
    as.numeric(values[c(2, 1)])
  })
  coords <- do.call(rbind, coords)
  if (is.null(coords) || any(!is.finite(coords)) || nrow(unique(coords)) < 3L ||
      any(abs(coords[, 1]) > 180) || any(abs(coords[, 2]) > 90)) {
    return(NULL)
  }
  if (!all(coords[1, ] == coords[nrow(coords), ])) {
    coords <- rbind(coords, coords[1, ])
  }
  st_polygon(list(coords))
}

# Reject unclosed or malformed rings before passing WKT to GDAL.
site_polygon_from_wkt <- function(wkt) {
  if (is.na(wkt) || !grepl("^\\s*(MULTI)?POLYGON\\s*\\(", wkt, ignore.case = TRUE)) {
    return(NULL)
  }
  body <- sub("^\\s*(MULTI)?POLYGON\\s*", "", wkt, ignore.case = TRUE)
  rings <- regmatches(body, gregexpr("\\([^()]+\\)", body))[[1]]
  if (!length(rings) ||
      !grepl("^[(),[:space:]]+$", gsub("\\([^()]+\\)", "", body))) {
    return(NULL)
  }
  for (ring in rings) {
    pairs <- strsplit(substr(ring, 2L, nchar(ring) - 1L), ",", fixed = TRUE)[[1]]
    coords <- lapply(strsplit(trimws(pairs), "[[:space:]]+"), function(x) {
      suppressWarnings(as.numeric(x))
    })
    if (length(coords) < 4L ||
        any(lengths(coords) != 2L) ||
        any(!is.finite(unlist(coords))) ||
        !identical(coords[[1]], coords[[length(coords)]])) {
      return(NULL)
    }
  }
  tryCatch(suppressMessages(suppressWarnings(st_as_sfc(wkt, crs = 4326)[[1]])),
           error = function(e) NULL)
}

# Use projected geometry for repair and comparison. Retain polygon parts only.
repair_site_polygon <- function(geometry) {
  if (is.null(geometry)) return(NULL)
  projected <- st_transform(st_sfc(geometry, crs = 4326), 32636)
  repaired <- !isTRUE(st_is_valid(projected))
  if (repaired) projected <- st_make_valid(projected)
  if (any(st_geometry_type(projected) == "GEOMETRYCOLLECTION")) {
    projected <- suppressWarnings(st_collection_extract(projected, "POLYGON"))
  }
  if (length(projected) != 1L || st_is_empty(projected) ||
      !st_geometry_type(projected) %in% c("POLYGON", "MULTIPOLYGON") ||
      !isTRUE(st_is_valid(projected))) {
    return(NULL)
  }
  list(geometry = projected, repaired = repaired)
}

# Prefer recoverable WKT, which can preserve holes and multipart boundaries.
# Flag differences above both 10 square metres and 1% of the larger footprint.
prepare_site_polygons <- function(report, output_file = NULL, overwrite = FALSE) {
  wkt_col <- grep("Site\\.Extent\\.WKT", names(report), value = TRUE)
  points_col <- grep("Please\\.walk\\.along\\.the\\.limit", names(report), value = TRUE)
  if (length(wkt_col) != 1L || length(points_col) != 1L || !"Site.ID" %in% names(report)) {
    stop("The polygon report must contain a site ID, WKT, and a point sequence.")
  }

  geometry <- vector("list", nrow(report))
  source <- rep("unrecoverable", nrow(report))
  repaired <- compared <- differs <- logical(nrow(report))

  for (i in seq_len(nrow(report))) {
    wkt <- report[[wkt_col]][i]
    points <- report[[points_col]][i]
    from_wkt <- repair_site_polygon(site_polygon_from_wkt(wkt))
    from_points <- repair_site_polygon(site_polygon_from_points(points))

    if (!is.null(from_wkt) && !is.null(from_points)) {
      compared[i] <- TRUE
      w <- from_wkt$geometry
      p <- from_points$geometry
      difference <- sum(as.numeric(st_area(st_sym_difference(w, p))))
      differs[i] <- difference > max(10, 0.01 * max(as.numeric(st_area(w)), as.numeric(st_area(p))))
    }

    chosen <- from_wkt
    if (!is.null(from_wkt)) {
      source[i] <- "wkt"
    } else if (!is.null(from_points)) {
      chosen <- from_points
      source[i] <- "raw_points"
    } else if (all(is.na(c(wkt, points)) | !nzchar(trimws(c(wkt, points))))) {
      source[i] <- "missing_geometry"
    }
    if (!is.null(chosen)) {
      geometry[[i]] <- st_transform(chosen$geometry, 4326)[[1]]
      repaired[i] <- chosen$repaired
    }
  }

  keep <- source %in% c("wkt", "raw_points")
  ids <- report$Site.ID[keep]
  if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
    stop("Recoverable polygons must have unique, non-missing site IDs.")
  }
  polygons <- st_sf(report[keep, , drop = FALSE],
                   geometry = st_sfc(geometry[keep], crs = 4326))
  summary <- data.frame(
    input_records = nrow(report),
    output_polygons = sum(keep),
    valid_wkt = sum(source == "wkt" & !repaired),
    wkt_selected = sum(source == "wkt"),
    raw_points_recovered = sum(source == "raw_points"),
    missing_geometry = sum(source == "missing_geometry"),
    unrecoverable_geometry = sum(source == "unrecoverable"),
    repaired = sum(repaired),
    representations_compared = sum(compared),
    representations_differing = sum(differs)
  )
  if (!is.null(output_file)) {
    st_write(obj = polygons, dsn = output_file, append = NA, delete_layer = overwrite)
  }
  list(polygons = polygons, summary = summary)
}

standardize_open_value <- function(x) {
  x <- trimws(x)
  x[x == ""] <- NA_character_
  x <- tolower(x)
  x <- gsub("&", "and", x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_|_$", "", x)
  x[x == ""] <- NA_character_
  x
}

standardize_site_type <- function(x) {
  x <- trimws(x)
  case_when(
    is.na(x) | x == "" ~ NA_character_,
    x %in%
      c(
        "Collective Centre (UNRWA)",
        "UNRWA Collective centre"
      ) ~ "collective_centre_unrwa",
    x %in%
      c(
        "Collective Centre (non-UNRWA)",
        "Non-UNRWA Collective Center"
      ) ~ "collective_centre_non_unrwa",
    x == "Makeshift site" ~ "makeshift_site",
    x == "Scattered site" ~ "scattered_site",
    x == "Scattered site (less than 10 households)" ~ "scattered_site",
    x == "Planned Sites" ~ "planned_site",
    x == "Unknown" ~ "unknown",
    TRUE ~ standardize_open_value(x)
  )
}

standardize_interview_type <- function(x) {
  x <- trimws(x)
  case_when(
    is.na(x) | x == "" ~ NA_character_,
    x == "In person visit" ~ "in_person_visit",
    x == "Phone interview" ~ "phone_interview",
    TRUE ~ standardize_open_value(x)
  )
}

standardize_site_status_assessed <- function(x) {
  x <- trimws(x)
  case_when(
    is.na(x) | x == "" ~ NA_character_,
    x == "Active (people are living there)" ~ "active",
    x == "Inactive (site no longer has people)" ~ "inactive",
    x == "Site could not be found" ~ "site_not_found",
    TRUE ~ standardize_open_value(x)
  )
}

standardize_mobile_connectivity <- function(x) {
  x <- trimws(x)
  case_when(
    is.na(x) | x == "" ~ NA_character_,
    x ==
      "Yes, stable and usable with internet connectivity" ~ "stable_internet",
    x == "Yes, stable but only for calling and SMS" ~ "stable_calls_sms",
    x ==
      "Yes but intermittent / unstable even for calling and SMS" ~ "unstable_calls_sms",
    x == "Very limited / rarely available" ~ "very_limited",
    x == "No network coverage" ~ "no_network",
    TRUE ~ standardize_open_value(x)
  )
}

standardize_recent_movement_households <- function(x) {
  x <- trimws(x)
  has_arrivals <- grepl("arrived", x, ignore.case = TRUE)
  has_departures <- grepl("left", x, ignore.case = TRUE)

  case_when(
    is.na(x) | x == "" ~ NA_character_,
    x == "No changes" ~ "no_change",
    has_arrivals & has_departures ~ "arrivals_and_departures",
    has_arrivals ~ "arrivals",
    has_departures ~ "departures",
    TRUE ~ standardize_open_value(x)
  )
}

# Standardize the active site records while preserving their identifiers.
clean_site_masterlist <- function(site_masterlist, output_file = NULL) {
  site_column_map <- c(
    site_id = "Site.ID",
    site_name = "Site.Name",
    site_status = "Site.Status",
    site_type = "Displacement.Type",
    ADM2_EN = "Governorate",
    ADM2_PCODE = "Region.Information.First.Level.Region.ID",
    ADM4_EN = "Neighborhood",
    ADM4_PCODE = "Region.Information.Second.Level.Region.ID",
    managing_agency = "Managing.Agency",
    implementing_partner = "Implementing.Partner",
    assessing_agency = "Assessing.Agency",
    interview_date = "Interview.Date",
    interview_type = "Interview.Type",
    site_type_assessed = "Displacement.Type..Ass.",
    site_status_assessed = "Site.Status..Ass.",
    site_mobile_connectivity = "Site.Management.Is.there.stable.network.coverage.at.the.site..mobile.or.internet..",
    T_TOT = "Site.demographics.Estimated.number.of.individuals.currently.accommodated.in.the.site",
    M_00_05 = "Site.demographics.Number.of.MALES.of.age.between.0...5.years",
    M_06_17 = "Site.demographics.Number.of.MALES.of.age.between.6...17.years",
    M_18_60 = "Site.demographics.Number.of.MALES.of.age.between.18...60.years",
    M_61_plus = "Site.demographics.Number.of.MALES.of.age.above.60.years",
    F_00_05 = "Site.demographics.Number.of.FEMALES.of.age.between.0...5.years",
    F_06_17 = "Site.demographics.Number.of.FEMALES.of.age.between.6...17.years",
    F_18_60 = "Site.demographics.Number.of.FEMALES.of.age.between.18...60.years",
    F_61_plus = "Site.demographics.Number.of.FEMALES.of.age.above.60.years",
    households = "Site.demographics.Please.review.the.below.information.Estimated.number.of.households.currently.accommodated.in.the.site..total.population.divided.by.5.is...est_hh_existing..",
    recent_movement_households = "Site.demographics.Recent.movements.at.the.site.What.have.been.the.main.population.changes.at.the.site.in.the.past.month.",
    households_out = "Site.demographics.Recent.movements.at.the.site.How.many.households.do.you.estimate.have.left.the.site.in.the.last.30.days.",
    individuals_out = "Site.demographics.Recent.movements.at.the.site.How.many.individuals.do.you.estimate.have.left.the.site.in.the.last.30.days.",
    households_in = "Site.demographics.Recent.movements.at.the.site.How.many.households.do.you.estimate.have.arrived.at.the.site.in.the.last.30.days.",
    individuals_in = "Site.demographics.Recent.movements.at.the.site.How.many.individuals.do.you.estimate.have.arrived.at.the.site.in.the.last.30.days.",
    households_female_headed = "Vulnerable.Demographics.Approx..How.many.familes.are.female.headed..18.59.years..",
    households_female_headed_proportion = "Vulnerable.Demographics.fhh_proportion",
    households_child_headed = "Vulnerable.Demographics.Approx..How.many.families.are.child.headed..0.17..",
    households_child_headed_proportion = "Vulnerable.Demographics.chh_proportion",
    unattended_children = "Vulnerable.Demographics.Approx..How.many.persons.under.the.age.of.18.are.living.with.no.mother..no.father.or.any.other.adult.relative.in.the.site.",
    unattended_children_proportion = "Vulnerable.Demographics.sepc_proportion",
    individuals_disabled = "Vulnerable.Demographics.Approx..How.many.individuals.living.in.the.site.have.a.physical.disability.",
    individuals_chronic_illness = "Vulnerable.Demographics.Approx..How.many.individuals.living.in.the.site.suffer.from.a.chronic.illness.",
    individuals_pregnant_lactating = "Vulnerable.Demographics.Approx..Number.of.women.living.in.the.site.are.pregnant.or.lactating"
  )

  site_output_columns <- names(site_column_map)
  site_output_columns <- append(
    site_output_columns,
    c("latitude", "longitude"),
    after = match("site_type", site_output_columns)
  )
  site_output_columns <- append(
    site_output_columns,
    c("M_TOT", "F_TOT", "T_00_05", "T_06_17", "T_18_60", "T_61_plus"),
    after = match("F_61_plus", site_output_columns)
  )

  male_age_columns <- c("M_00_05", "M_06_17", "M_18_60", "M_61_plus")
  female_age_columns <- c("F_00_05", "F_06_17", "F_18_60", "F_61_plus")

  site_masterlist_active <- site_masterlist %>%
    filter(Site.Status == "Active")

  site_location_coords <- st_as_sfc(
    site_masterlist_active$Site.Information.Location,
    crs = 4326
  ) %>%
    st_coordinates()

  result <- site_masterlist_active %>%
    rename(all_of(site_column_map)) %>%
    mutate(
      across(
        all_of(c("T_TOT", male_age_columns, female_age_columns)),
        ~ as.integer(.)
      )
    ) %>%
    mutate(
      site_type = standardize_site_type(site_type),
      latitude = site_location_coords[, "Y"],
      longitude = site_location_coords[, "X"],
      interview_date = as.Date(interview_date, format = "%Y-%m-%d"),
      interview_type = standardize_interview_type(interview_type),
      site_type_assessed = standardize_site_type(site_type_assessed),
      site_status_assessed = standardize_site_status_assessed(
        site_status_assessed
      ),
      site_mobile_connectivity = standardize_mobile_connectivity(
        site_mobile_connectivity
      ),
      M_TOT = as.integer(rowSums(across(all_of(male_age_columns)))),
      F_TOT = as.integer(rowSums(across(all_of(female_age_columns)))),
      T_TOT = ifelse(
        is.na(T_TOT),
        as.integer(rowSums(across(all_of(c("M_TOT", "F_TOT"))))),
        T_TOT
      ),
      T_00_05 = M_00_05 + F_00_05,
      T_06_17 = M_06_17 + F_06_17,
      T_18_60 = M_18_60 + F_18_60,
      T_61_plus = M_61_plus + F_61_plus,
      recent_movement_households = standardize_recent_movement_households(
        recent_movement_households
      )
    ) %>%
    select(any_of(site_output_columns))
  if (!is.null(output_file)) {
    write.csv(x = result, file = output_file, row.names = FALSE)
  }
  result
}

# Summarize the site masterlist for the supplemental demographic results.
summarise_site_agesex <- function(input_file, output_file = NULL) {
  site_masterlist <- read.csv(file = input_file)
  gov_agesex <- site_masterlist %>%
    filter(
      if_all(
        c(
          T_TOT,
          M_TOT,
          F_TOT,
          T_00_05,
          T_06_17,
          T_18_60,
          T_61_plus,
          M_00_05,
          M_06_17,
          M_18_60,
          M_61_plus,
          F_00_05,
          F_06_17,
          F_18_60,
          F_61_plus
        ),
        ~ !is.na(.)
      )
    ) %>%
    group_by(ADM2_PCODE) %>%
    summarise(
      across(c(ADM2_EN), first),
      T_TOT = sum(T_TOT),
      F_TOT = sum(F_TOT),
      M_TOT = sum(M_TOT),
      F_TOTp = mean(F_TOT / T_TOT),
      M_TOTp = mean(M_TOT / T_TOT),
      T_00_05 = sum(T_00_05),
      T_00_05p = mean(T_00_05 / T_TOT),
      T_06_17 = sum(T_06_17),
      T_06_17p = mean(T_06_17 / T_TOT),
      T_18_60 = sum(T_18_60),
      T_18_60p = mean(T_18_60 / T_TOT),
      T_61_plus = sum(T_61_plus),
      T_61_plusp = mean(T_61_plus / T_TOT),
      T_00_17 = sum(T_00_05, T_06_17),
      T_00_17p = mean((T_00_05 + T_06_17) / T_TOT),
      T_18_plus = sum(T_18_60, T_61_plus),
      T_18_plusp = mean((T_18_60 + T_61_plus) / T_TOT),
      F_00_05 = sum(F_00_05),
      M_00_05 = sum(M_00_05),
      F_00_05p = mean(F_00_05 / T_TOT),
      M_00_05p = mean(M_00_05 / T_TOT),
      F_06_17 = sum(F_06_17),
      M_06_17 = sum(M_06_17),
      F_06_17p = mean(F_06_17 / T_TOT),
      M_06_17p = mean(M_06_17 / T_TOT),
      F_18_60 = sum(F_18_60),
      M_18_60 = sum(M_18_60),
      F_18_60p = mean(F_18_60 / T_TOT),
      M_18_60p = mean(M_18_60 / T_TOT),
      F_61_plus = sum(F_61_plus),
      M_61_plus = sum(M_61_plus),
      F_61_plusp = mean(F_61_plus / T_TOT),
      M_61_plusp = mean(M_61_plus / T_TOT),
      F_00_17 = sum(F_00_05, F_06_17),
      M_00_17 = sum(M_00_05, M_06_17),
      F_00_17p = mean((F_00_05 + F_06_17) / T_TOT),
      M_00_17p = mean((M_00_05 + M_06_17) / T_TOT),
      F_18_plus = sum(F_18_60, F_61_plus),
      M_18_plus = sum(M_18_60, M_61_plus),
      F_18_plusp = mean((F_18_60 + F_61_plus) / T_TOT),
      M_18_plusp = mean((M_18_60 + M_61_plus) / T_TOT)
    )
  if (!is.null(output_file)) {
    write.csv(x = gov_agesex, file = output_file, row.names = FALSE)
  }
  gov_agesex
}
