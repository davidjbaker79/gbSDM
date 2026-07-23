#' Extract and zero-fill eBird checklist data
#'
#' Extracts eBird observation and sampling-event data from DuckDB databases,
#' zero-fills nondetections for a focal species, applies effort filters, assigns
#' checklist records to a spatial grid, and derives temporal and effort
#' covariates for modelling.
#'
#' @param scientificName Character scalar giving the scientific name of the
#'   focal species. The value must match the `SCIENTIFIC NAME` field in the
#'   eBird observation database.
#'
#' @param ebd_obs_path Character scalar giving the path to the DuckDB database
#'   containing the eBird observation table. The database must contain a table
#'   named `ebd_dt`.
#'
#' @param ebd_eff_path Character scalar giving the path to the DuckDB database
#'   containing the eBird sampling-event or effort table. The database must
#'   contain a table named `ebd_smp_dt`.
#'
#' @param focal_area An `sf` polygon object defining the spatial extent of the
#'   analysis and the grid used to assign checklist locations. It must contain
#'   the columns `os_gridref`, `easting`, and `northing`, and must have a
#'   defined coordinate reference system.
#'
#' @param start_month Character or integer scalar giving the first month to
#'   include. Values should be supplied in two-digit form, such as `"04"`.
#'
#' @param end_month Character or integer scalar giving the final month to
#'   include. Values should be supplied in two-digit form, such as `"07"`.
#'
#' @param start_year Integer scalar giving the first year to include.
#'
#' @param end_year Integer scalar giving the final year to include.
#'
#' @param thin Logical. If `TRUE`, records are thinned to retain at most one
#'   checklist for each unique combination of grid cell, coordinates, year,
#'   week, and presence-absence state. Defaults to `FALSE`.
#'
#' @return A `data.table` with one row per retained eBird checklist and the
#'   following columns:
#'   \describe{
#'     \item{`os_gridref`}{Identifier of the spatial grid cell containing the
#'       checklist location.}
#'     \item{`observation_count`}{Reported observation count. Nondetections are
#'       assigned `"0"` and non-numeric `"X"` counts are assigned `"1"`.}
#'     \item{`pa`}{Integer presence-absence indicator, where `1` denotes a
#'       detection and `0` denotes a nondetection.}
#'     \item{`hour`}{Checklist start time expressed as decimal hours. Missing
#'       start times are assigned 8.}
#'     \item{`week`}{Week of the year derived from `observation_date`.}
#'     \item{`year`}{Calendar year derived from `observation_date`.}
#'     \item{`protocol_type`}{Numeric protocol code, where stationary
#'       checklists are coded as `1` and all other protocols as `2`.}
#'     \item{`duration_minutes`}{Checklist duration in minutes. Missing values
#'       are replaced with zero.}
#'     \item{`effort_distance_km`}{Checklist travel distance in kilometres.
#'       Missing values are replaced with zero.}
#'   }
#'
#' @details
#' Observation records are extracted for the focal species, spatial bounding
#' box, year range, and month range. Sampling-event data are extracted over the
#' same spatial and temporal domain and left-joined to the observation records
#' using `SAMPLING EVENT IDENTIFIER`.
#'
#' Sampling events without a matching observation are treated as
#' nondetections. When multiple observation rows occur for the same sampling
#' event, a single row is retained, prioritising records indicating presence.
#'
#' Checklists longer than 120 minutes or covering more than 5 km are removed.
#' Checklist coordinates are transformed to the coordinate reference system of
#' `focal_area` and spatially intersected with its grid polygons.
#'
#' When `thin = TRUE`, the data are thinned within combinations of
#' `os_gridref`, coordinates, year, week, and presence-absence state. This can
#' reduce the influence of repeated sampling in heavily surveyed locations.
#'
#' DuckDB connections are opened internally for the observation and effort
#' databases.
#'
#' @seealso
#' [DBI::dbConnect()], [DBI::dbGetQuery()], [sf::st_intersection()]
#'
#' @importFrom data.table setDT setnames fifelse
#' @importFrom DBI dbConnect dbGetQuery dbDisconnect
#' @importFrom duckdb duckdb
#' @importFrom sf st_as_sf st_bbox st_coordinates st_crs st_intersection
#'   st_transform
#' @importFrom lubridate week year yday
#'
#' @export

ebd_zero_fill <-
  function(scientificName,
           ebd_obs_path,
           ebd_eff_path,
           focal_area,
           start_month,
           end_month,
           start_year,
           end_year,
           thin = FALSE) {
    
    # Make sure bbox information is in latlon
    bbox_27700 <- st_bbox(focal_area)
    bbox_4326 <- st_bbox(st_transform(focal_area, "EPSG:4326"))
    
    # Get ebird observation data
    con_ebd <- dbConnect(duckdb(), ebd_obs_path)
    on.exit(DBI::dbDisconnect(con_ebd, shutdown = TRUE), add = TRUE)
    ebd_obs <- dbGetQuery(
      con_ebd,
      sprintf(
        "SELECT \"SAMPLING EVENT IDENTIFIER\", \"OBSERVATION COUNT\" FROM ebd_dt
        WHERE \"SCIENTIFIC NAME\" IN (%s)
        AND \"LONGITUDE\" BETWEEN %f AND %f
        AND \"LATITUDE\" BETWEEN %f AND %f
        AND strftime('%%Y', \"OBSERVATION DATE\") BETWEEN '%d' AND '%d'
        AND strftime('%%m', \"OBSERVATION DATE\") BETWEEN '%s' AND '%s'",
        paste(sprintf("'%s'", scientificName), collapse = ", "),
        bbox_4326['xmin'],
        bbox_4326['xmax'],
        bbox_4326['ymin'],
        bbox_4326['ymax'],
        start_year,
        end_year,
        start_month,
        end_month
      )
    )
    
    # Get ebird sampling data
    con_smp <- dbConnect(duckdb(), ebd_eff_path)
    on.exit(DBI::dbDisconnect(con_smp, shutdown = TRUE), add = TRUE)
    ebd_smp <- dbGetQuery(
      con_smp,
      sprintf(
        "SELECT * FROM ebd_smp_dt
                     WHERE \"LONGITUDE\" BETWEEN %f AND %f
                     AND \"LATITUDE\" BETWEEN %f AND %f
        AND strftime('%%Y', \"OBSERVATION DATE\") BETWEEN '%d' AND '%d'
        AND strftime('%%m', \"OBSERVATION DATE\") BETWEEN '%s' AND '%s'",
        bbox_4326['xmin'],
        bbox_4326['xmax'],
        bbox_4326['ymin'],
        bbox_4326['ymax'],
        start_year,
        end_year,
        start_month,
        end_month
      )
    )
    
    # Zero-fill sampling event data
    data.table::setDT(ebd_smp)
    data.table::setDT(ebd_obs)
    ebd_zf <- merge(ebd_smp, ebd_obs, by = "SAMPLING EVENT IDENTIFIER", all.x = TRUE)
    ebd_zf[is.na(`OBSERVATION COUNT`),`OBSERVATION COUNT` := "0"]
    ebd_zf[`OBSERVATION COUNT` == "X", `OBSERVATION COUNT` := "1"]
    ebd_zf[,PA := as.integer(as.numeric(`OBSERVATION COUNT`) > 0)]
    # Retain one complete row per sampling event, prioritising PA = 1
    ebd_zf <- ebd_zf[order(-PA), .SD[1L], by = `SAMPLING EVENT IDENTIFIER`]
    
    # Effort data
    ebd_zf[
      is.na(`DURATION MINUTES`),
      `DURATION MINUTES` := 0
    ][
      is.na(`EFFORT DISTANCE KM`),
      `EFFORT DISTANCE KM` := 0
    ]
    
    ebd_zf <- ebd_zf[
      `DURATION MINUTES` <= 120 &
        `EFFORT DISTANCE KM` <= 5
    ][
      ,
      `SCIENTIFIC NAME` := scientificName
    ]
    
    # Remove spaces from column names
    data.table::setnames(
      ebd_zf,
      old = names(ebd_zf),
      new = tolower(gsub("\\s+", "_", trimws(names(ebd_zf))))
    )
    
    
    # Recode protocol type
    ebd_zf[
      ,
      protocol_type := data.table::fifelse(
        protocol_type == "STATIONARY",
        1L,
        2L
      )
    ]
    
    # Convert to sf
    ebd_zf <-
      st_as_sf(ebd_zf,
               coords = c("longitude", "latitude"),
               crs = "epsg:4326")
    ebd_zf <- st_transform(ebd_zf, crs = st_crs(focal_area))
    ebd_zf$easting <- st_coordinates(ebd_zf)[, 1]
    ebd_zf$northing <- st_coordinates(ebd_zf)[, 2]
    
    # Intersect with grid
    focal_grid <-  focal_area[,c("os_gridref", "easting", "northing")]
    ebd_zf <- suppressWarnings(st_intersection(ebd_zf, focal_grid))
    data.table::setDT(ebd_zf)
    
    # Dates
    ebd_zf[
      ,
      hour := data.table::fifelse(
        is.na(time_observations_started),
        8,
        as.numeric(substr(time_observations_started, 1L, 2L)) +
          as.numeric(substr(time_observations_started, 4L, 5L)) / 60
      )
    ]
    
    ebd_zf[
      ,
      `:=`(
        year_day = lubridate::yday(observation_date),
        week = lubridate::week(observation_date),
        year = lubridate::year(observation_date)
      )
    ]
    
    # Sample presence-absence to even out effort in spatially biased sample
    if (thin) {
      ebd_zf <-
        ebd_zf[, .SD[sample(.N, min(1, .N), replace = FALSE)], 
               by = .(os_gridref, easting, northing, year, week, pa)]
    }
    
    # Order columns
    ebd_zf <- ebd_zf[, c(
      "os_gridref", 
      "observation_count", 
      "pa",
      "hour",
      "week",
      "year",
      "protocol_type",
      "duration_minutes",
      "effort_distance_km"
    ), with = FALSE]
    
    # Return
    ebd_zf
    
  }
