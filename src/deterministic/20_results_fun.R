summarise_grid_per_governorate <- function(
  pop_ras,
  gov_poly,
  gov_ras,
  ref_date
) {
  result <- gov_poly |>
    rename(
      ADM2_EN = Name,
      ADM2_PCODE = PCODE
    ) |>
    select(id, ADM2_EN, ADM2_PCODE) |>
    mutate(
      population = NA,
      date = ref_date
    )

  for (i in 1:nrow(result)) {
    result$population[i] <- sum(
      pop_ras[gov_ras == result$id[i]],
      na.rm = T
    )
  }

  result <- result |>
    select(ADM2_PCODE, ADM2_EN, date, population) |>
    arrange(ADM2_PCODE)

  return(result)
}

summarise_grid_per_municipality <- function(
  pop_ras,
  mun_poly,
  mun_ras,
  ref_date
) {
  pop_mun <- mun_poly |>
    rename(
      ADM2_EN = Governorat,
      ADM3_EN = Name,
      ADM3_PCODE = PCOE_Munic,
    ) |>
    mutate(ADM2_PCODE = substr(ADM3_PCODE, 1, 3)) |>
    select(id, ADM2_EN, ADM2_PCODE, ADM3_EN, ADM3_PCODE) |>
    mutate(
      population = NA,
      date = ref_date
    )

  for (i in 1:nrow(pop_mun)) {
    pop_mun$population[i] <- sum(
      pop_ras[mun_ras == pop_mun$id[i]],
      na.rm = T
    )
  }

  pop_mun <- pop_mun |>
    select(ADM2_EN, ADM2_PCODE, ADM3_EN, ADM3_PCODE, date, population) |>
    arrange(ADM3_PCODE)

  return(pop_mun)
}

summarise_grid_per_neighbourhood <- function(
  pop_ras,
  nbr_poly,
  nbr_ras,
  ref_date
) {
  pop_nbr <- nbr_poly |>
    rename(
      ADM2_EN = Governorat,
      ADM2_PCODE = PCODE_Gove,
      ADM3_EN = Name_Munic,
      ADM3_PCODE = PCOE_Munic,
      ADM4_EN = Neighbourh,
      ADM4_PCODE = PCODE_Neig
    ) |>
    select(id, ADM2_EN, ADM2_PCODE, ADM3_EN, ADM3_PCODE, ADM4_EN, ADM4_PCODE) |>
    mutate(
      population = NA,
      date = ref_date
    )

  for (i in 1:nrow(pop_nbr)) {
    pop_nbr$population[i] <- sum(
      pop_ras[nbr_ras == pop_nbr$id[i]],
      na.rm = T
    )
  }

  pop_nbr <- pop_nbr |>
    select(
      ADM2_EN,
      ADM2_PCODE,
      ADM3_EN,
      ADM3_PCODE,
      ADM4_EN,
      ADM4_PCODE,
      date,
      population
    ) |>
    arrange(ADM4_PCODE)
}

# Return the standard administrative products for any compatible estimate.

# Build the standard population table for one administrative layer.
summarise_population_by_area <- function(population, pop_bldgs, pop_tents, boundary,
                                         zones, reference_date, summarise_grid, code,
                                         output_stem = NULL, overwrite = FALSE) {
  summarise_layer <- function(layer) {
    if (!terra::compareGeom(layer, zones, stopOnError = FALSE)) {
      stop("Population and administrative grids do not align.")
    }
    summarise_grid(layer, boundary, zones, reference_date)
  }

  total <- summarise_layer(population)
  buildings <- summarise_layer(pop_bldgs)
  tents <- summarise_layer(pop_tents)
  result <- total |>
    rename(pop_raw = population) |>
    mutate(
      population = ifelse(pop_raw < 1000,
                          round(pop_raw / 100) * 100,
                          round(pop_raw / 1000) * 1000),
      prop_in_bldgs = round(buildings$population[match(.data[[code]], buildings[[code]])] / pop_raw, 2),
      prop_in_tents = round(tents$population[match(.data[[code]], tents[[code]])] / pop_raw, 2)
    ) |>
    relocate(geom, .after = last_col())

  if (!is.null(output_stem)) {
    write_result_table(result, output_stem, overwrite = overwrite)
  }
  result
}

# Write one result table in the formats used by publication scripts.
write_result_table <- function(result, output_stem, overwrite = FALSE) {
  sf::st_write(
    obj = result,
    dsn = paste0(output_stem, ".gpkg"),
    append = NA,
    delete_layer = overwrite
  )
  write.csv(
    x = sf::st_drop_geometry(result),
    file = paste0(output_stem, ".csv"),
    row.names = FALSE
  )
}

# Add the interzone population to the standard governorate table.
summarise_interzone <- function(pop_grid, pop_gov_geo, interzone_file, gov_grid, gov_geo,
                                reference_date, output_stem = NULL, overwrite = FALSE) {
  if (!terra::compareGeom(pop_grid, gov_grid, stopOnError = FALSE)) {
    stop("Population and governorate grids do not align.")
  }
  interzone <- st_read(interzone_file, quiet = TRUE) |>
    st_zm(drop = TRUE) |>
    vect()

  #--- process data ----#

  # interzone to raster
  interzone <- project(interzone, crs(pop_grid))
  interzone$value <- 1
  interzone_ras <- rasterize(interzone, pop_grid, field = "value")
  interzone_ras[is.na(interzone_ras)] <- 0

  # interzone population
  pop_interzone <- pop_grid
  pop_interzone[interzone_ras != 1] <- NA

  # governorate level
  pop_gov_interzone <- summarise_grid_per_governorate(
    pop_ras = pop_interzone,
    gov_poly = gov_geo,
    gov_ras = gov_grid,
    ref_date = reference_date
  ) %>%
    rename(pop_raw = population) %>%
    mutate(
      population = ifelse(
        pop_raw < 1000,
        round(pop_raw / 100) * 100,
        round(pop_raw / 1000) * 1000
      )
    ) %>%
    rename(pop_orange_yellow = population) %>%
    relocate(geom, .after = last_col())

  pop_gov_geo_result <- pop_gov_geo %>%
    left_join(
      pop_gov_interzone %>%
        st_drop_geometry() %>%
        select(ADM2_PCODE, pop_orange_yellow),
      by = "ADM2_PCODE"
    ) %>%
    select(
      ADM2_PCODE,
      ADM2_EN,
      date,
      pop_raw,
      population,
      pop_orange_yellow,
      everything()
    )

  if (!is.null(output_stem)) {
    write_result_table(pop_gov_geo_result, output_stem, overwrite = overwrite)
  }
  pop_gov_geo_result
}

# Add the site-based demographic estimates to one governorate result table.
add_agesex_results <- function(pop_gov_geo, gov_agesex, output_stem = NULL, overwrite = FALSE) {
  cols_pop_gov_geo <- names(pop_gov_geo)

  gov_agesex <- gov_agesex %>%
    mutate(ADM2_PCODE = as.character(ADM2_PCODE))

  missing_agesex <- setdiff(pop_gov_geo$ADM2_PCODE, gov_agesex$ADM2_PCODE)
  if (length(missing_agesex) > 0) {
    message(
      "No age-sex breakdown available for ADM2_PCODE: ",
      paste(missing_agesex, collapse = ", "),
      ". Total population estimates will be retained."
    )
  }

  pop_gov_geo_agesex <- pop_gov_geo %>%
    mutate(ADM2_PCODE = as.character(ADM2_PCODE)) %>%
    left_join(gov_agesex %>% select(-ADM2_EN), by = "ADM2_PCODE") %>%
    mutate(
      girls = pop_raw * F_00_17p,
      boys = pop_raw * M_00_17p,
      children = pop_raw * T_00_17p,
      women = pop_raw * F_18_plusp,
      men = pop_raw * M_18_plusp,
      adults = pop_raw * T_18_plusp
    ) %>%
    mutate(
      girls = ifelse(
        girls < 1000,
        round(girls / 100) * 100,
        round(girls / 1000) * 1000
      ),
      boys = ifelse(
        boys < 1000,
        round(boys / 100) * 100,
        round(boys / 1000) * 1000
      ),
      children = ifelse(
        children < 1000,
        round(children / 100) * 100,
        round(children / 1000) * 1000
      ),
      women = ifelse(
        women < 1000,
        round(women / 100) * 100,
        round(women / 1000) * 1000
      ),
      men = ifelse(men < 1000, round(men / 100) * 100, round(men / 1000) * 1000),
      adults = ifelse(
        adults < 1000,
        round(adults / 100) * 100,
        round(adults / 1000) * 1000
      )
    ) %>%
    select(
      any_of(cols_pop_gov_geo),
      girls,
      boys,
      children,
      women,
      men,
      adults
    ) %>%
    relocate(geom, .after = last_col())

  if (!is.null(output_stem)) {
    write_result_table(pop_gov_geo_agesex, output_stem, overwrite = overwrite)
  }
  pop_gov_geo_agesex
}

# Compare aligned estimates using the existing one-sided missing-cell rule.
calculate_population_change <- function(current, baseline, output_file = NULL,
                                        overwrite = FALSE) {
  if (!terra::compareGeom(current, baseline, stopOnError = FALSE)) {
    stop("Population grids differ. Use estimates on the same grid.")
  }
  current[is.na(current) & !is.na(baseline)] <- 0
  baseline[is.na(baseline) & !is.na(current)] <- 0
  change <- current - baseline
  if (!is.null(output_file)) {
    terra::writeRaster(change, output_file, overwrite = overwrite)
  }
  change
}

# Apply the existing publication rounding to change in one administrative layer.
summarise_population_change <- function(change, boundary, zones, reference_date,
                                        summarise_grid, output_stem = NULL,
                                        overwrite = FALSE) {
  if (!terra::compareGeom(change, zones, stopOnError = FALSE)) {
    stop("Population change and administrative grids do not align.")
  }
  result <- summarise_grid(change, boundary, zones, reference_date) |>
    rename(pop_change_raw = population) |>
    mutate(
      pop_change = ifelse(abs(pop_change_raw) < 1000,
                          round(pop_change_raw / 100) * 100,
                          round(pop_change_raw / 1000) * 1000)
    ) |>
    relocate(geom, .after = last_col())
  if (!is.null(output_stem)) {
    write_result_table(result, output_stem, overwrite = overwrite)
  }
  result
}

# Compare neighbourhood results with a validation table for the same date.
compare_neighbourhood_validation <- function(neighbourhoods, validation_file,
                                              output_file = NULL, overwrite = FALSE) {
  validation <- read.csv(validation_file, colClasses = c(ADM4_PCODE = "character")) |>
    select(ADM4_PCODE, population_validation) |>
    mutate(population_validation = as.numeric(population_validation))
  if (anyDuplicated(validation$ADM4_PCODE)) {
    stop("Validation data must have one row per neighbourhood code.")
  }
  result <- neighbourhoods |>
    left_join(validation, by = "ADM4_PCODE")
  if (any(!is.finite(result$population_validation))) {
    stop("Validation data must supply a finite population for every result neighbourhood.")
  }

  # Leave equal rounded counts unchanged and rescale the remaining counts.
  equal <- round(result$population) == round(result$population_validation)
  result$population_validation_scaled <- result$population_validation
  if (any(!equal)) {
    target <- sum(result$population) - sum(result$population_validation[equal])
    subtotal <- sum(result$population_validation[!equal])
    if (subtotal == 0) stop("Cannot rescale a zero validation subtotal.")
    result$population_validation_scaled[!equal] <-
      result$population_validation[!equal] * (target / subtotal)
  }
  result <- result |>
    mutate(
      population_diff = population - population_validation,
      population_perc_diff = population_diff / population_validation,
      population_diff_scaled = population - population_validation_scaled,
      population_perc_diff_scaled = population_diff_scaled / population_validation_scaled
    )

  if (!is.null(output_file)) {
    sf::st_write(result, output_file, append = NA, delete_layer = overwrite)
  }
  result
}

# Report the share of model-available housing inside either provider's catchments.
summarise_housing_coverage <- function(housing_mask, coverage_mask, neighbourhoods,
                                       zones, reference_date, output_stem = NULL,
                                       overwrite = FALSE, provider_mode = "P1+P2") {
  if (!terra::compareGeom(housing_mask, coverage_mask, zones, stopOnError = FALSE)) {
    stop("Housing, coverage and neighbourhood grids must align.")
  }
  covered_housing <- housing_mask * coverage_mask
  total <- summarise_grid_per_neighbourhood(housing_mask, neighbourhoods, zones,
                                           reference_date)
  covered <- summarise_grid_per_neighbourhood(covered_housing, neighbourhoods, zones,
                                             reference_date)
  result <- total |>
    mutate(
      share_available_housing_covered = if_else(
        population > 0,
        covered$population[match(ADM4_PCODE, covered$ADM4_PCODE)] / population,
        NA_real_
      ),
      coverage_basis = if (provider_mode == "P1+P2") "either modelled network" else "one modelled network"
    ) |>
    select(-population)
  if (!is.null(output_stem)) {
    write_result_table(result, output_stem, overwrite = overwrite)
  }
  result
}
