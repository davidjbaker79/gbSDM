#' Prepare environmental predictors for a focal species
#'
#' Prepares habitat, watercourse, hedgerow, climate, coordinate, and spatial
#' block data for a focal species. Habitat variables are selected according to
#' the species' habitat associations, reshaped to wide format, and merged with
#' the remaining environmental predictors.
#'
#' @param focal_species Character scalar giving the scientific name of the
#'   focal species. Must match values in the `SPECIES_BINOMIAL` column of
#'   `species_hab_lkup`.
#'
#' @param env_data A list containing the environmental datasets in the
#'   following order:
#'   \describe{
#'     \item{1}{Habitat data containing `id`, `lc`, and habitat-value columns.}
#'     \item{2}{River data containing `id` and `river_length_total`.}
#'     \item{3}{Hedgerow or woody linear-feature data containing `id` and
#'       `hedgerow_length_total`.}
#'     \item{4}{Climate predictor data containing `id`.}
#'     \item{5}{Spatial block data containing `id` and `blk`.}
#'     \item{6}{Coordinate data containing `id`, `os_gridref`, and coordinate
#'       variables.}
#'   }
#'
#' @param species_hab_lkup A `data.table` containing species habitat
#'   associations. Must include the columns `SPECIES_BINOMIAL` and
#'   `HABITAT_ASSOC`.
#'
#' @param new_hab_coding A `data.table` defining the relationship between
#'   habitat classes and land-cover codes. Must include the columns
#'   `new_class` and `new_code`.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{`sp_hab`}{A `data.table` containing one row per spatial grid cell
#'       and the selected habitat, environmental, coordinate, and block
#'       predictors.}
#'     \item{`hab_names`}{A character vector containing the names of the
#'       selected habitat predictor columns before the additional environmental
#'       variables are merged.}
#'   }
#'
#' @details
#' Habitat classes associated with the focal species are identified by matching
#' `HABITAT_ASSOC` against `new_hab_coding$new_class`. Land-cover classes 1, 2,
#' 3, and 18 are always retained in addition to the species-specific classes.
#'
#' Habitat data are reshaped from long to wide format using combinations of
#' land-cover code and habitat-variable name. Missing hedgerow and river
#' lengths are replaced with zero. Rows without a spatial block assignment are
#' removed.
#'
#' @importFrom data.table dcast melt setcolorder
#'
#' @export
prepare_enviro_species_data <- function(focal_species,
                                        env_data,
                                        species_hab_lkup,
                                        new_hab_coding) {
  
  # - Environmental data
  hab <- env_data[[1]]
  riv <- env_data[[2]]
  wlf <- env_data[[3]]
  clim <- env_data[[4]]
  blks <- env_data[[5]]
  coords <- env_data[[6]] 
  
  # Vector of LC codes to keep based on species hab requirements
  sp_lc <- paste0(
    "LC_",
    unique(c(
      new_hab_coding[
        grepl(species_hab_lkup[SPECIES_BINOMIAL == focal_species, HABITAT_ASSOC], new_class),
        new_code
      ],
      1, 2, 3, 18
    ))
  )
  
  # Pivot wide
  sp_hab <- hab[
    , grep(names(hab), pattern = "lc|id|tothab_l|mpa_f"), with = FALSE
  ][
    , melt(.SD, id.vars = c("id", "lc"))
  ][
    , lc_type := paste(lc, variable, sep = "_")
  ][
    , dcast(.SD, id ~ lc_type, value.var = "value", fill = 0, fun.aggregate = sum)
  ]
  
  # Subset the species_habData to only os_gridref and columns matching LC pattern
  sp_hab <- sp_hab[, .SD, .SDcols = c("id", grep(paste0("^", sp_lc, collapse = "|"), names(sp_hab), value = TRUE))]
  
  # Habitat names
  hab_names <- names(sp_hab)[-1]
  
  # merge in hedgerow and river
  sp_hab <- merge(sp_hab, wlf, by = "id", all.x = TRUE)
  sp_hab$hedgerow_length_total[is.na(sp_hab$hedgerow_length_total)] <- 0
  sp_hab <- merge(sp_hab, riv, by = "id", all.x = TRUE)
  sp_hab$river_length_total[is.na(sp_hab$river_length_total)] <- 0
  
  # merge in climate variables
  sp_hab <- merge(sp_hab, clim, by = "id", all.x = TRUE)
  
  # Add in easting and northing
  sp_hab <- merge(sp_hab, coords, by = "id", all.x = TRUE)
  
  # Add in blocks
  sp_hab <- merge(sp_hab, blks, by = "id", all.x = TRUE)
  
  # Remove NAs associated with estuarine areas
  sp_hab <- sp_hab[!is.na(sp_hab$blk)]
  names(sp_hab)
  
  # Arrange 
  data.table::setcolorder(
    sp_hab,
    c("id", "os_gridref", setdiff(names(sp_hab), c("id", "os_gridref")))
  )
  
  return(list(sp_hab, hab_names))
  
}
