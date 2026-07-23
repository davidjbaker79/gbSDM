#' Smooth 10-km BTO Atlas occurrence data onto a finer spatial grid
#'
#' Aggregates species occurrence values by OS grid reference, assigns these
#' values to the centroids of the supplied grid, and estimates a
#' kernel-smoothed occurrence surface. The resulting raster surface is then
#' summarised within each polygon of the supplied grid using area-weighted
#' extraction.
#'
#' @param spDat A data frame or `data.table` containing species occurrence
#'   data. Must include:
#'   \describe{
#'     \item{`os_gridref`}{OS grid-reference identifier corresponding to the
#'       `os_gridref` column in `grd`.}
#'     \item{`N`}{Numeric occurrence count or weight. Values are summed where
#'       multiple rows share the same grid reference.}
#'   }
#' @param grd An `sf` polygon object defining the spatial grid used for
#'   smoothing and extraction. Must contain:
#'   \describe{
#'     \item{`os_gridref`}{A unique OS grid-reference identifier.}
#'     \item{`id`}{The identifier returned in the output.}
#'   }
#'   The object must use a projected coordinate reference system because
#'   kernel bandwidths and distances are interpreted in its coordinate units.
#' @param adjust Numeric multiplier applied to the bandwidth estimated by
#'   [spatstat.explore::bw.diggle()]. Values below one produce a less-smoothed
#'   surface and values above one produce a more-smoothed surface. Defaults to
#'   `0.2`.
#'
#' @return A `data.table` with one row per polygon in `grd` and columns:
#'   \describe{
#'     \item{`id`}{Grid-cell identifier taken from `grd$id`.}
#'     \item{`BTO`}{Area-weighted mean value of the kernel-smoothed occurrence
#'       surface within the polygon.}
#'   }
#'
#' @details
#' Occurrence values are first summed within each `os_gridref`. Grid cells
#' without observations are assigned a weight of zero. Polygon centroids are
#' then used to construct a weighted spatial point pattern.
#'
#' The smoothing bandwidth is estimated using Diggle's cross-validation
#' criterion via [spatstat.explore::bw.diggle()] and multiplied by `adjust`.
#' A Gaussian kernel is fitted using [spatstat.explore::density.ppp()] with
#' edge correction enabled.
#'
#' The resulting density surface is converted to a raster and summarised over
#' each polygon using fractional raster-cell coverage. Polygons with no finite
#' extracted value are returned with `BTO = 0`.
#'
#' @importFrom data.table as.data.table data.table rbindlist
#' @importFrom sf st_as_sfc st_bbox st_centroid st_crs st_drop_geometry
#'   st_geometry
#' @importFrom spatstat.geom as.ppp
#' @importFrom spatstat.explore bw.diggle density.ppp
#' @importFrom stars st_as_stars
#' @importFrom terra rast
#' @importFrom exactextractr exact_extract
#'
#' @export
bto_atlas_smooth <- function(
    spDat,
    grd,
    adjust = 0.2
) {
 
  # Aggregate occurrence values and join them to the grid
  sp_dt <- data.table::as.data.table(spDat)
  
  occurrence <- sp_dt[
    ,
    .(N = sum(N, na.rm = TRUE)),
    by = "os_gridref"
  ][
    N > 0
  ]
  
  grid_dt <- data.table::as.data.table(
    sf::st_drop_geometry(grd)
  )
  
  occurrence <- merge(
    grid_dt[, .(os_gridref)],
    occurrence,
    by = "os_gridref",
    all.x = TRUE,
    sort = FALSE
  )
  
  occurrence[is.na(N), N := 0]
  
  point_grid <- sf::st_centroid(grd)
  point_grid$N <- occurrence$N[
    match(point_grid$os_gridref, occurrence$os_gridref)
  ]
  
  # Construct the point pattern and estimate the smoothed surface
  
  observation_window <- sf::st_as_sfc(sf::st_bbox(grd))
  
  point_pattern <- spatstat.geom::as.ppp(
    c(
      observation_window,
      sf::st_geometry(point_grid)
    )
  )
  
  sigma_i <- spatstat.explore::bw.diggle(
    point_pattern,
    weights = point_grid$N
  )
  
  density_surface <- spatstat.explore::density.ppp(
    point_pattern,
    sigma = sigma_i * adjust,
    weights = point_grid$N,
    edge = TRUE,
    kernel = "gaussian"
  )
  
  density_stars <- stars::st_as_stars(density_surface)
  sf::st_crs(density_stars) <- sf::st_crs(grd)
  
  density_raster <- terra::rast(density_stars)
  
  # Summarise the density surface within each output grid cell
  
  extracted <- exactextractr::exact_extract(
    density_raster,
    grd,
    progress = FALSE
  )
  
  grid_density <- data.table::rbindlist(
    extracted,
    idcol = "row_id"
  )[
    ,
    .(
      BTO = sum(value * coverage_fraction, na.rm = TRUE) /
        sum(coverage_fraction, na.rm = TRUE)
    ),
    by = row_id
  ]
  
  result <- data.table::data.table(
    id = grd$id,
    row_id = seq_len(nrow(grd))
  )[
    grid_density,
    on = "row_id"
  ][
    ,
    row_id := NULL
  ]
  
  result[!is.finite(BTO), BTO := 0]
  
  result[]
}
