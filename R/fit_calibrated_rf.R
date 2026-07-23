#' Fit, calibrate, and evaluate blocked random-forest species models
#'
#' Fits probability random-forest models across spatial cross-validation blocks,
#' selects the number of trees using cross-validated log loss, calibrates the
#' selected models using monotonic shape-constrained additive models, and
#' predicts calibrated occurrence probabilities across a focal environmental
#' domain.
#'
#' @param spEnv A data frame or `data.table` containing species occurrence and
#'   environmental predictor data. It must include:
#'   \describe{
#'     \item{`pa`}{Binary presence-absence response coded as `0` and `1`.}
#'     \item{`blk`}{Spatial cross-validation block identifier.}
#'     \item{`os_gridref`}{Spatial grid-cell identifier used to associate
#'       occurrence records with model projections.}
#'   }
#'   It must also contain all variables listed in `pred_var`.
#'
#' @param envDat A `data.table` containing environmental predictor values for
#'   the projection region. It must include `os_gridref` and all non-effort
#'   variables listed in `pred_var`.
#'
#' @param pred_var Character vector naming the predictor variables used to fit
#'   the random-forest models. Predictor names must occur in `spEnv`. Variables
#'   representing observation effort may be omitted from `envDat`, as fixed
#'   values are assigned internally during projection.
#'
#' @param nThreads Integer scalar giving the number of threads used when fitting
#'   the random-forest models. Defaults to `1`.
#'
#' @param nTrOpt Integer vector giving the candidate numbers of trees to
#'   evaluate. The option with the lowest mean spatial cross-validation log
#'   loss is selected. Defaults to `c(100, 500, 1000)`.
#'
#' @return A list containing:
#'   \describe{
#'     \item{`[[1]]`}{A data frame containing `os_gridref` and one calibrated
#'       occurrence-probability projection per spatial fold, named `fit.1`,
#'       `fit.2`, and so on.}
#'     \item{`ll_rf`}{Cross-validation log-loss values for the selected
#'       random-forest configuration.}
#'     \item{`auc_rf`}{Cross-validation area-under-the-curve values for the
#'       selected random-forest configuration.}
#'     \item{`rs_rf`}{Cross-validation Spearman correlations between observed
#'       presence-absence values and predicted probabilities.}
#'     \item{`thresholds`}{A data frame containing occurrence thresholds for
#'       each fold. Threshold types include maximum kappa, maximum sensitivity
#'       plus specificity, no omission, prevalence matching, equal sensitivity
#'       and specificity, 90-percent sensitivity, and 80-percent sensitivity.}
#'     \item{`varImp`}{A data frame containing random-forest variable importance
#'       values for each fold.}
#'     \item{`modType`}{Character string identifying the fitted model type as
#'       `"RF+SCAM"`.}
#'   }
#'
#' @details
#' Spatial block cross-validation is performed using the `blk` column of
#' `spEnv`. For each candidate number of trees, the model is trained on all
#' records outside the focal block and evaluated on records inside the focal
#' block.
#'
#' Random forests are fitted using the extra-trees splitting rule and
#' class weights that increase the contribution of presence records relative
#' to absence records. The candidate number of trees with the lowest mean
#' cross-validated log loss is retained.
#'
#' Each selected fold-specific random forest is calibrated using a monotonic
#' increasing shape-constrained additive model fitted to the training data.
#' Raw random-forest probabilities are constrained to the interval
#' `[1e-6, 1 - 1e-6]` before calibration.
#'
#' Predictions for `envDat` are generated using fixed observation conditions:
#' stationary protocol, 60 minutes duration, 1 km effort distance, year 2021,
#' week 150, and hour 8. These settings represent standardised observation
#' effort rather than observed checklist conditions.
#'
#' Thresholds are calculated by comparing calibrated grid-cell predictions
#' with distinct presence-absence values associated with each `os_gridref`.
#'
#' @seealso
#' [ranger::ranger()], [scam::scam()], [dismo::evaluate()],
#' [dismo::threshold()]
#'
#' @importFrom ranger ranger importance
#' @importFrom scam scam
#' @importFrom data.table data.table as.data.table setDT
#' @importFrom Metrics auc logLoss
#' @importFrom dismo evaluate threshold
#' @importFrom stats binomial cor na.omit predict
#' @importFrom dplyr distinct
#'
#' @export
sdm_fit_calibrated <-
  function(spEnv,
           envDat,
           pred_var,
           nThreads = 1,
           nTrOpt = c(100, 500, 1000)) {
    # Convert to df
    spEnv <- as.data.frame(spEnv)
    # Number of blocks
    nfolds <- length(na.omit(unique(spEnv$blk)))
    # Number of trees
    ntrees <- nTrOpt 
    ntune <- length(ntrees)
    ll_rf_cv <-
      as.data.frame(matrix(rep(NA, nfolds * ntune), nrow = ntune))
    auc_rf_cv <-
      rs_rf_cv <- ll_cal_cv <- auc_cal_cv <- rs_cal_cv <- ll_rf_cv
    # List to save models
    mL <- vector(mode = 'list', length = nfolds * ntune)
    itn <- 1
    
    #m = 1; b = 1
    for (m in 1:ntune) {
      for (b in 1:nfolds) {
        print(b)
        fb <- spEnv[spEnv$blk != b | is.na(spEnv$blk),]
        tb <- spEnv[spEnv$blk == b & !is.na(spEnv$blk),]
        fb <- fb[, c("pa", pred_var)]
        tb <- tb[, c("pa", pred_var)]
        
        # Ensure factor response with explicit levels
        fb$pa <- factor(fb$pa, levels = c(0, 1))
        tb$pa <- factor(tb$pa, levels = c(0, 1))
        
        # Class weights
        n_pos <- sum(fb$pa == 1)
        n_neg <- sum(fb$pa == 0)
        wts <- c("0" = 1, "1" = n_neg / n_pos)
        
        # Fit rf using extratrees method
        m_i <- ranger(
          formula = pa ~ .,
          data = fb,
          num.trees = ntrees[m],
          mtry = (0.5 * length(pred_var)),
          class.weights = wts,
          min.node.size = 50,
          max.depth = 16,
          num.random.splits = 1,
          splitrule = "extratrees",
          replace = FALSE,
          sample.fraction = 1,
          importance = "impurity",
          probability = TRUE,
          num.threads = nThreads,
          write.forest = TRUE
        )
        
        # Evaluate model
        fit_rf <- cbind(tb, fit = predict(m_i, data = tb, type = "response")$predictions[, 2])
        fit_rf$pa <- as.numeric(as.character(fit_rf$pa))
        ll_rf_cv[m, b] <- Metrics::logLoss(fit_rf$pa, fit_rf$fit)[1]
        auc_rf_cv[m, b] <- Metrics::auc(fit_rf$pa, fit_rf$fit)
        rs_rf_cv[m, b] <- cor(fit_rf$pa,  fit_rf$fit, method = "spearman")
        
        # List to save models
        mL[[itn]] <- m_i
        itn <- itn + 1
      }
    }
    
    # Identify best models
    ll_rf_cv <- as.data.frame(ll_rf_cv)
    ll_rf_cv[sapply(ll_rf_cv, is.infinite)] <- NA
    ll_rf_cv_m <- rowMeans(ll_rf_cv, na.rm = TRUE)
    ntrees_b <- which(ll_rf_cv_m == min(ll_rf_cv_m, na.rm = TRUE))
    ll_rf_best <- ll_rf_cv[ntrees_b,]
    auc_rf_best <- auc_rf_cv[ntrees_b,]
    rs_rf_best <- rs_rf_cv[ntrees_b,]
    
    # Best models
    b_i <- (ntrees_b - 1L) * nfolds + seq_len(nfolds)
    rf_i <- mL[b_i]
    
    # VarImp
    rf_varImp <- rep(NA, nfolds)
    
    # Threshold results
    thesTypes <-
      c("mxKap",
        "specSen",
        "noOmi",
        "prvMtch",
        "eqSenSpec",
        "sen90",
        "sen80")
    thesh <- data.frame(matrix(ncol = nfolds, nrow = length(thesTypes)))
    thesh <- cbind(thesTypes, thesh)
    
    for (b in 1:nfolds) {
      fb <- spEnv[spEnv$blk != b | is.na(spEnv$blk), ]
      tb <- spEnv[spEnv$blk == b & !is.na(spEnv$blk), ]
      rf_b <- rf_i[[b]]
      
      # Calibrate using SCAM (monotone increasing spline on the raw probability)
      fb$pa <- factor(fb$pa, levels = c(0,1))
      pred_mat <- predict(rf_b, data = fb, type = "response")$predictions
      pos_lab  <- levels(fb$pa)[2]        # "1"
      fb$fit   <- pred_mat[, pos_lab]
      eps <- 1e-6
      fb$fit <- pmin(pmax(fb$fit, eps), 1 - eps)
      m_i_cal <- scam(
        pa ~ s(fit, bs = "mpi", k = 4),
        data   = fb,
        family = binomial(link = "logit"),
        gamma  = 1.4                       
      )
      
      # Calibrate best RF models
      col_names <-
        c("os_gridref",
          pred_var[!(
            pred_var %in% c(
              "hour",
              "year",
              "week",
              "protocol_type",
              "duration_minutes",
              "effort_distance_km"
            )
          )])
      
      # Select columns using quoted names
      x_i <- envDat[, .SD, .SDcols = col_names]
      x_i$protocol_type <- 1
      x_i$duration_minutes <- 60
      x_i$effort_distance_km <- 1
      x_i$year <- 2021
      x_i$week <- 16
      x_i$hour <- 8
      
      # Predict RF
      rf.fit <-
        cbind(x_i,
              fit = predict(
                rf_b,
                data = x_i,
                type = "response",
                num.threads = 1
              )$predictions[, 2])
      
      # Calibrate SCAM
      rf.fit$fit <- pmin(pmax(rf.fit$fit, 1e-6), 1 - 1e-6)
      sc.fit <-
        cbind(x_i,
              fit = predict(m_i_cal,
                            newdata = rf.fit,
                            type = 'response'))
      
      # --- Calculate threshold values
      PA <- distinct(spEnv[, c("os_gridref", "pa")])
      fitPA <- merge(sc.fit, PA, by = "os_gridref")
      eval <- evaluate(p = as.numeric(fitPA$fit[fitPA$pa == 1]),
                       a = as.numeric(fitPA$fit[fitPA$pa == 0]))
      thesh[1, (b + 1)] <- threshold(eval, stat = "kappa")
      thesh[2, (b + 1)] <- threshold(eval, stat = "spec_sens")
      thesh[3, (b + 1)] <- threshold(eval, stat = "no_omission")
      thesh[4, (b + 1)] <- threshold(eval, stat = "prevalence")
      thesh[5, (b + 1)] <- threshold(eval, stat = "equal_sens_spec")
      thesh[6, (b + 1)] <- threshold(eval, stat = "sensitivity", sensitivity = 0.9)
      thesh[7, (b + 1)] <- threshold(eval, stat = "sensitivity", sensitivity = 0.8)
      
      # RF variable importance
      rf_varImp[[b]] <- data.frame(importance(rf_b))
      
      # Output models
      rf_i[[b]] <- as.numeric(sc.fit$fit)
      
    }
    
    # Collect fits
    rf <- as.data.frame(do.call(cbind, rf_i))
    names(rf)[1:ncol(rf)] <- paste0("fit.", 1:(ncol(rf)))
    rf <- cbind.data.frame(os_gridref = x_i$os_gridref, rf)
 
    # Collect Variable Importance
    rfVI <- do.call(cbind, rf_varImp)
    names(rfVI) <- paste0("VI.", 1:(ncol(rfVI)))
    
    # Outputs
    bm <-
      list(
        rf,
        ll_rf = ll_rf_best,
        auc_rf = auc_rf_best,
        rs_rf = rs_rf_best,
        thresholds = thesh,
        varImp = rfVI,
        modType = "RF+SCAM"
      )
    
  }
