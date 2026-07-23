#' Fit a calibrated random-forest species distribution model
#'
#' Extracts and zero-fills eBird checklist data for a focal species, joins the
#' resulting occurrence data to environmental predictors, removes spatial
#' blocks with insufficient presence records, and fits a calibrated
#' random-forest species distribution model.
#'
#' @param scientificName Character scalar giving the scientific name of the
#'   focal species. The value must match the scientific-name field in the eBird
#'   observation database.
#'
#' @param envDat A `data.table` or data frame containing environmental
#'   predictors for the modelling and projection region. It must include
#'   `os_gridref`, `blk`, and all variables listed in `pred_var`.
#'
#' @param grdkm An `sf` polygon object defining the focal modelling region and
#'   spatial grid. It is passed to [ebd_zero_fill()] as `focal_area` and must
#'   contain the grid-cell identifier `os_gridref`.
#'
#' @param ebd_obs_path Character scalar giving the path to the DuckDB database
#'   containing the eBird observation table.
#'
#' @param ebd_eff_path Character scalar giving the path to the DuckDB database
#'   containing the eBird sampling-event or effort table.
#'
#' @param pred_var Character vector naming the predictor variables to use when
#'   fitting the species distribution model. All named variables must be
#'   available after joining the zero-filled eBird records to `envDat`.
#'
#' @param start_year Integer scalar giving the first year of eBird records to
#'   include. Defaults to `2000`.
#'
#' @param end_year Integer scalar giving the final year of eBird records to
#'   include. Defaults to `2022`.
#'
#' @param nthreads Integer scalar giving the number of processing threads used
#'   when fitting the random-forest models. Defaults to `2`.
#'
#' @return If model fitting is successful, a list returned by
#'   [sdm_fit_calibrated()] containing calibrated model projections,
#'   cross-validation performance statistics, thresholds, variable importance,
#'   and model-type information.
#'
#'   If both eBird database paths are `NULL`, the function returns the character
#'   string `"Supply sources for ebird data"`.
#'
#'   The current implementation otherwise returns `NULL` when zero-filling
#'   fails, when fewer than two spatial blocks contain at least five presences,
#'   or when fewer than 25 presences remain after filtering.
#'
#' @details
#' eBird records are extracted for March through July over the requested year
#' range. The records are zero-filled and spatially and temporally thinned using
#' [ebd_zero_fill()] with `thin = TRUE`.
#'
#' The checklist data are then joined to `envDat` using `os_gridref`, and rows
#' containing missing values are removed. Spatial blocks containing fewer than
#' five presence records are excluded from cross-validation by assigning their
#' block identifier to `NA`.
#'
#' Remaining eligible blocks are renumbered sequentially. Model fitting
#' proceeds only when at least two eligible blocks and at least 25 presence
#' records remain. The calibrated model is fitted with
#' [sdm_fit_calibrated()] using 200 trees.
#'
#' Errors raised during eBird extraction and zero-filling are caught internally.
#' In the current implementation, these errors are not rethrown or returned.
#'
#' @seealso
#' [ebd_zero_fill()], [sdm_fit_calibrated()]
#'
#' @importFrom data.table data.table as.data.table setDT
#' @importFrom stats complete.cases na.omit
#'
#' @export
fit_sdm_wrapper <- function(
      scientificName,
      envDat,
      grdkm,
      ebd_obs_path,
      ebd_eff_path,
      pred_var,
      start_year = 2000,
      end_year = 2022,
      nthreads = 2) 
  {
    
    if (is.null(ebd_obs_path) & is.null(ebd_eff_path)) {
      return("Supply sources for ebird data")
    }

    # Extract zero-filled data with Spatial and temporal thinning
    possibleError <- tryCatch(
      wt_zf <-
        ebd_zero_fill(
          scientificName = scientificName,
          ebd_obs_path = ebd_obs_path,
          ebd_eff_path = ebd_eff_path,
          focal_area = grdkm,
          start_month = "03",
          end_month = "07",
          start_year = start_year,
          end_year = end_year,
          thin = TRUE
        ),
      error = function(e) {
        e
      }
    )

    if (!inherits(possibleError, "error")) {
      
      # Join with environmental data
      spEnv <- merge(wt_zf, envDat, by = "os_gridref")
      spEnv <- spEnv[complete.cases(spEnv), ]

      # Remove blocks with too few presences
      blkPres <- spEnv[, .(N = sum(pa)), by = .(blk)]
      blkSet <- as.data.frame(blkPres[N >= 5])
      
      if (nrow(blkSet) > 1) {
        
        blkSet$blkNew <- 1:nrow(blkSet)
        spEnv$blk[!(spEnv$blk %in% blkSet$blk)] <- NA
        spEnv <- left_join(spEnv, blkSet[, c(1, 3)], by = "blk")
        spEnv$blk <- spEnv$blkNew

        # Fit models
        nBlks <- length(na.omit(unique(spEnv$blk)))
        nPres <- sum(spEnv$pa)
        if (nBlks > 1 & nPres >= 25) {
          
          mod_cal <- sdm_fit_calibrated(
            spEnv = spEnv,
            envDat = envDat,
            pred_var = pred_var,
            nThreads = nthreads,
            nTrOpt = 200
          )
          
          return(mod_cal)
          
        } # Fit SDM
        
      } # Subset blocks
      
    } # Possible error from zero fill
    
  } # Wrapper
