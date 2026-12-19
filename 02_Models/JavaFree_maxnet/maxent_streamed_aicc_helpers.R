# =============================================================================
# Full-landscape Maxent AICc WITHOUT generating a prediction raster.
# Shared by main Maxent script and independent spatial-fold Rscript workers.
# Requires: terra, maxnet, ENMeval.  Does NOT use raster, dismo, or Java.
# =============================================================================

# The method follows ENMeval's AICc definition: exponential occurrence predictions are
# normalized by SUM(raw predictions across ALL valid environmental raster
# cells). K comes directly from ENMeval's nonzero-lambda coefficient count.
# The AICc supplied by SWD ENMeval is OVERWRITTEN by this full-landscape result.
# There is no approximation to the landscape denominator.
# ENMeval defaults to doClamp=TRUE. To reproduce its raster-mode AICc, apply
# the same continuous-variable min/max clamping to each input block, based on
# the occurrence + background environmental values used for model fitting.

maxent_full_landscape_aicc <- function(model, env, occ_swd, bg_swd,
                                      ncoef, categorical_variables = character(0),
                                      chunk_cells = 100000L,
                                      clamp_to_samples = TRUE,
                                      progress_every = 100L,
                                      msg = message) {
  stopifnot(inherits(env, "SpatRaster"), inherits(occ_swd, "data.frame"),
            inherits(bg_swd, "data.frame"))
  variables <- names(env)
  if (!all(variables %in% names(occ_swd)) ||
      !all(variables %in% names(bg_swd))) {
    stop("SWD inputs are missing environmental predictors expected by raster.")
  }
  if (length(setdiff(categorical_variables, variables))) {
    stop("Unrecognized categorical variable(s) in streamed AICc")
  }
  if (length(chunk_cells) != 1L || !is.finite(chunk_cells) ||
      chunk_cells < 1 || chunk_cells != floor(chunk_cells)) {
    stop("aicc_chunk_cells must be a positive integer")
  }
  n <- nrow(occ_swd)
  k <- as.numeric(ncoef)
  if (length(k) != 1L || !is.finite(k) || k < 0) {
    stop("Invalid ENMeval nonzero-coefficient count")
  }
  if (n <= k + 1) {
    return(list(AICc = NA_real_, ncoef = k, occurrences = n,
                normalization_sum = NA_real_, valid_cells = NA_real_,
                reason = "n <= K + 1: corrected AICc undefined"))
  }

  occ_data <- occ_swd[, variables, drop = FALSE]
  train_data <- rbind(occ_data, bg_swd[, variables, drop = FALSE])
  continuous <- setdiff(variables, categorical_variables)
  if (length(continuous)) {
    for (v in continuous) {
      if (is.factor(train_data[[v]])) stop("Factor predictor must be declared categorical: ", v)
    }
  }
  limits <- lapply(continuous, function(v) {
    z <- as.numeric(train_data[[v]])
    if (!all(is.finite(z))) stop("Invalid training predictor values: ", v)
    range(z)
  })
  names(limits) <- continuous
  cat_levels <- lapply(categorical_variables, function(v) {
    vals <- as.character(train_data[[v]])
    if (anyNA(vals)) stop("Missing categorical training values: ", v)
    # Training support uses ACTUALLY OBSERVED categories, not unused levels.
    lvls <- unique(vals)
    if (length(lvls) < 2) stop("Categorical predictor '", v,
                              "' has fewer than two fitted levels.")
    as.character(lvls)
  })
  names(cat_levels) <- categorical_variables

  prepare_block <- function(x, block_description) {
    x <- as.data.frame(x)
    if (!all(variables %in% names(x))) stop("Missing raster columns in ", block_description)
    x <- x[, variables, drop = FALSE]
    for (v in continuous) {
      z <- suppressWarnings(as.numeric(x[[v]]))
      if (isTRUE(clamp_to_samples)) {
        z <- pmax(limits[[v]][1], pmin(limits[[v]][2], z))
      }
      x[[v]] <- z
    }
    for (v in categorical_variables) {
      # terra::readValues(dataframe=TRUE) retains raster category labels.
      chars <- as.character(x[[v]])
      unknown <- !is.na(chars) & !(chars %in% cat_levels[[v]])
      chars[unknown] <- NA_character_
      x[[v]] <- factor(chars, levels = cat_levels[[v]])
    }
    x
  }
  raw_predict <- function(d) {
    # Direct maxnet exponential response from small data frames; no raster allocated.
    # Recovered maxnet fits can have repeated active hinge-feature names.
    # Their native predict.maxnet matrix multiplication fails in that case;
    # use the identical fitted coefficients with the stored training knots.
    if (isTRUE(model$maxnet_recovered_matrix_fit)) {
      if (!exists("maxnet_predict_points", mode = "function"))
        stop("Matrix-recovered AICc prediction requires maxnet_engine_helpers.R")
      out <- maxnet_predict_points(model, d, type = "exponential", clamp = FALSE)
    } else {
      out <- tryCatch(
        stats::predict(model, d, type = "exponential", clamp = FALSE),
        error = function(e) {
          if (!grepl("non-conformable arguments", conditionMessage(e), fixed = TRUE) ||
              !exists("maxnet_predict_points", mode = "function")) stop(e)
          maxnet_predict_points(model, d, type = "exponential", clamp = FALSE)
        }
      )
    }
    out <- as.numeric(out)
    if (length(out) != nrow(d) || any(!is.finite(out)) || any(out < 0)) {
      stop("Invalid exponential maxnet prediction in streamed AICc")
    }
    out
  }

  # The actual occurrence predictions should be evaluated with the exact
  # SWD covariates used by ENMeval. Since they are the training values, the
  # full-data clamping boundaries have no effect on these values.
  p_occ <- raw_predict(prepare_block(occ_data, "occurrences"))
  if (any(p_occ <= 0)) {
    return(list(AICc = NA_real_, ncoef = k, occurrences = n,
                normalization_sum = NA_real_, valid_cells = NA_real_,
                reason = "zero raw probability at at least one occurrence"))
  }

  # Avoid allocating even one entire output prediction raster. Limit rows
  # so each block reads approximately chunk_cells environmental cells.
  row_step <- max(1L, as.integer(floor(chunk_cells / terra::ncol(env))))
  number_rows <- terra::nrow(env)
  block_count <- 0L
  cells_count <- 0
  unsupported_cells <- 0
  total <- 0
  compensation <- 0  # compensated summation across blocks
  terra::readStart(env)
  on.exit(terra::readStop(env), add = TRUE)
  for (first_row in seq.int(1L, number_rows, by = row_step)) {
    nr <- min(row_step, number_rows - first_row + 1L)
    dat <- terra::readValues(env, row = first_row, nrows = nr,
                             dataframe = TRUE)
    names(dat) <- variables
    eligible <- stats::complete.cases(dat)
    if (any(eligible)) {
      valid_dat <- dat[eligible, , drop = FALSE]
      for (v in continuous) {
        eligible_finite <- is.finite(suppressWarnings(as.numeric(valid_dat[[v]])))
        if (!all(eligible_finite)) {
          valid_dat <- valid_dat[eligible_finite, , drop = FALSE]
        }
      }
      if (nrow(valid_dat)) {
        valid_dat <- prepare_block(valid_dat, "raster block")
        # Unseen training categories are out of the model's estimable domain.
        # Do NOT impute a numerical response or call them zero suitability.
        supported <- stats::complete.cases(valid_dat)
        unsupported_cells <- unsupported_cells + sum(!supported)
        valid_dat <- valid_dat[supported, , drop = FALSE]
        if (!nrow(valid_dat)) next
        pp <- raw_predict(valid_dat)
        sum_block <- sum(pp)
        # Kahan addition: more stable over many blocks.
        y <- sum_block - compensation
        t <- total + y
        compensation <- (t - total) - y
        total <- t
        cells_count <- cells_count + length(pp)
      }
    }
    rm(dat)
    block_count <- block_count + 1L
    if (progress_every > 0 && block_count %% progress_every == 0L) {
      msg("  Streamed AICc: ", first_row + nr - 1L, "/", number_rows,
          " rows; ", format(cells_count, scientific = FALSE), " cells")
    }
  }
  if (!is.finite(total) || total <= 0 || !cells_count) {
    stop("No positive finite full-landscape raw prediction sum")
  }
  loglik <- sum(log(p_occ)) - n * log(total)
  result <- (2 * k - 2 * loglik) + (2 * k * (k + 1)) / (n - k - 1)
  list(AICc = result, ncoef = k, occurrences = n,
       normalization_sum = total, valid_cells = cells_count,
       unsupported_category_cells = unsupported_cells,
       reason = if (unsupported_cells) "AICc_normalized_over_supported_categorical_domain_only"
                else "OK")
}

# ENMeval performs model fitting, cross-validation and coefficient counting
# using the occurrence/background SWD tables. It calculates a preliminary
# SWD AICc, which is REPLACED here with the streamed full-landscape AICc.
# This wrapper returns ENMeval's OTHER statistics unchanged.
evaluate_candidate_streamed <- function(occ_swd, bg_swd, env, fc, rm,
                                        partitions, partition.settings,
                                        categoricals, path,
                                        chunk_cells, clamp_to_samples,
                                        progress_every, validation_bg,
                                        msg = message) {
  # Prefer the ordinary ENMeval implementation. Some versions of maxnet
  # crash during active hinge-feature matrix multiplication in a candidate
  # fitted to one CV training subset ("non-conformable arguments"). The same
  # numerical error is already recovered by maxnet_fit() for the FINAL fits.
  # Retry ONLY that known fit error, and ONLY for partitions="none" (the
  # per-fold training-data AICc candidate). Do not silently skip candidates or
  # change feature classes, penalties, backgrounds, or training occurrences.
  enm_error <- NULL
  ev <- tryCatch(ENMeval::ENMevaluate(
    occs = occ_swd, envs = NULL, bg = bg_swd,
    tune.args = list(fc = fc, rm = rm),
    partitions = partitions,
    partition.settings = partition.settings,
    algorithm = "maxnet", categoricals = categoricals,
    doClamp = clamp_to_samples,
    other.settings = list(pred.type = "cloglog",
                          validation.bg = validation_bg),
    raster.preds = FALSE, parallel = FALSE, quiet = TRUE
  ), error = function(e) { enm_error <<- e; NULL })
  if (is.null(ev)) {
    reason <- conditionMessage(enm_error)
    if (!identical(partitions, "none") ||
        !grepl("non-conformable arguments", reason, fixed = TRUE)) stop(enm_error)
    if (!exists("maxnet_fit", mode = "function"))
      stop("ENMeval candidate matrix recovery requires maxnet_engine_helpers.R: ", reason)
    msg("  ENMeval maxnet matrix error; recovering SAME candidate FC=", fc,
        " RM=", rm, " with fitted-matrix-safe maxnet (no changes to data).")
    variables <- names(env)
    xx <- rbind(occ_swd[,variables,drop=FALSE],
                bg_swd[,variables,drop=FALSE])
    yy <- c(rep(1,nrow(occ_swd)),rep(0,nrow(bg_swd)))
    model <- maxnet_fit(xx, yy, fc, rm)
    row <- data.frame(fc=as.character(fc), rm=as.numeric(rm),
                      ncoef=length(model$betas), AICc=NA_real_,
                      delta.AICc=NA_real_, stringsAsFactors=FALSE)
    rm(xx,yy)
  } else {
    row <- as.data.frame(ENMeval::eval.results(ev))
    models <- ENMeval::eval.models(ev)
    if (nrow(row) != 1L || length(models) != 1L ||
        !"ncoef" %in% names(row)) stop("Unexpected ENMeval output for candidate")
    model <- models[[1L]]
  }
  streamed <- maxent_full_landscape_aicc(
    model = model, env = env,
    occ_swd = occ_swd, bg_swd = bg_swd,
    ncoef = row$ncoef[[1L]], categorical_variables = categoricals,
    chunk_cells = chunk_cells,
    clamp_to_samples = clamp_to_samples,
    progress_every = progress_every, msg = msg
  )
  row$AICc <- streamed$AICc
  row$delta.AICc <- NA_real_  # derived ACROSS candidates later
  if ("w.AIC" %in% names(row)) row$w.AIC <- NA_real_
  if ("w.AICc" %in% names(row)) row$w.AICc <- NA_real_
  row$landscape_raw_sum <- streamed$normalization_sum
  row$landscape_valid_cells <- streamed$valid_cells
  row$landscape_unrepresented_category_cells <-
    if (!is.null(streamed$unsupported_category_cells)) streamed$unsupported_category_cells else 0
  row$AICc_method <- "streamed_full_landscape"
  row$AICc_note <- streamed$reason
  # Retain small model until caller has optionally run a reference check.
  list(row = row, evaluation = ev, model = model)
}

# OPTIONAL reference check for small study areas. Since it DOES generate
# ENMeval's ordinary raster normalization, it must NEVER run automatically
# for a statewide analysis. Compare and STOP on differences, rather than
# silently selecting a different model.
compare_aicc_reference <- function(streamed_result, env, occ_swd, bg_swd,
                                   fc, rm, partitions, partition.settings,
                                   categoricals, path, tolerance,
                                   max_cells = 200000) {
  if (terra::ncell(env) > max_cells) stop(
    "AICc reference check would generate a raster over ", terra::ncell(env),
    " cells. Test first on a smaller landscape, or disable the reference check.")
  coords_to_raster <- function(df) {
    p <- sf::st_as_sf(df, coords = c("longitude", "latitude"),
                      crs = "EPSG:4326")
    xy <- sf::st_coordinates(sf::st_transform(p, terra::crs(env)))
    data.frame(x = xy[,1], y = xy[,2])
  }
  set.seed(12345L)
  ref <- ENMeval::ENMevaluate(
    occs = coords_to_raster(occ_swd),
    envs = env,
    bg = coords_to_raster(bg_swd),
    tune.args = list(fc = fc, rm = rm),
    partitions = partitions,
    partition.settings = partition.settings,
    algorithm = "maxnet", categoricals = categoricals,
    other.settings = list(pred.type = "cloglog",
                          validation.bg = if (partitions == "block") "partition" else "full"),
    raster.preds = FALSE, parallel = FALSE, quiet = TRUE
  )
  ref_row <- as.data.frame(ENMeval::eval.results(ref))
  if (nrow(ref_row) != 1L) stop("Reference ENMeval returned unexpected number of rows")
  diff <- abs(as.numeric(ref_row$AICc[[1L]]) -
                as.numeric(streamed_result$AICc[[1L]]))
  if (!is.finite(diff) || diff > tolerance) stop(
    "Streamed AICc differs from raster ENMeval by ", signif(diff, 6),
    " (tolerance ", tolerance, "). Do not use this optimization until resolved.")
  diff
}
