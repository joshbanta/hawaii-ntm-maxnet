# Java-free model and diagnostics helpers for the maxnet workflow.
# Predictions are on the Maxent cloglog scale unless otherwise specified.

# maxnet's native fitting implementation has single-predictor edge cases:
# several operations assume a multicolumn data.frame, and the default
# regularization helper drops the matrix dimensions if there is just one
# feature. This regularization wrapper reproduces the stock function for
# ordinary models, and pads a one-column FEATURE matrix only for the penalty
# calculation. The duplicate is discarded; it is never a fitted feature.
maxnet_dimension_safe_regfun <- function(p, m) {
  if (ncol(m) != 1) return(maxnet::maxnet.default.regularization(p, m))
  doubled <- cbind(m, m)
  colnames(doubled) <- rep(colnames(m), 2)
  as.numeric(maxnet::maxnet.default.regularization(p, doubled)[1])
}

# maxnet::maxnet() occasionally raises a matrix-dimension error in its own
# prediction normalization step for a single-predictor jackknife model,
# especially with hinge/threshold feature sets and/or no active coefficients.
# Recover ONLY this precise failure by reproducing its underlying glmnet path
# with the same formula, classes, penalties, RM, data, background augmentation
# and final lambda. The training formula (not reconstructed feature names) is
# used for subsequent predictions, with strict coefficient-name alignment.
# No alternative feature class, regularization, or replacement data are used.
maxnet_recover_feature_matrix_fit <- function(p, data, f, rm) {
  p <- as.numeric(p)
  data <- as.data.frame(data)
  if (!length(p) || nrow(data) != length(p))
    stop("Invalid training rows in maxnet matrix recovery")
  add <- dplyr::setdiff(data[p == 1, , drop = FALSE],
                        data[p == 0, , drop = FALSE])
  d <- rbind(data, add)
  p <- c(p, rep(0, nrow(add)))
  mm <- stats::model.matrix(f, d)
  if (ncol(mm) < 1L)
    stop("No estimable features in the single-predictor formula")
  reg <- maxnet_dimension_safe_regfun(p, mm) * as.numeric(rm)
  if (length(reg) != ncol(mm) || any(!is.finite(reg)) || any(reg < 0))
    stop("Invalid feature penalties in maxnet matrix recovery")

  # glmnet has an explicit input check requiring >=2 feature columns. With
  # FC=L, a one-variable jackknife fit has exactly ONE scientific feature,
  # even though maxnet_fit() already pads the predictor data.frame for
  # maxnet's internal summaries. Add a structurally zero feature ONLY to the
  # internal glmnet matrix (never to the Maxent formula or the fitted betas).
  # Using the original penalty for both columns preserves glmnet's internal
  # penalty.factor rescaling and the original single-feature lambda sequence.
  one_feature <- ncol(mm) == 1L
  x_glmnet <- mm
  penalty_glmnet <- reg
  pad_name <- NULL
  if (one_feature) {
    pad_name <- ".maxnet_glmnet_zero_padding"
    while (pad_name %in% colnames(mm)) pad_name <- paste0(pad_name, "_")
    x_glmnet <- cbind(mm, rep(0, nrow(mm)))
    colnames(x_glmnet) <- c(colnames(mm), pad_name)
    penalty_glmnet <- c(reg, reg[[1L]])
  }

  weights <- p + (1 - p) * 100
  glmnet::glmnet.control(pmin = 1.0e-8, fdev = 0)
  m <- glmnet::glmnet(
    x = x_glmnet, y = as.factor(p), family = "binomial", standardize = FALSE,
    penalty.factor = penalty_glmnet,
    lambda = 10^(seq(4, 0, length.out = 200)) * mean(reg) *
             sum(p) / sum(weights),
    weights = weights
  )
  if (length(m$lambda) < 200L)
    stop("Could not finish the standard maxnet regularization path")
  if (one_feature && any(as.numeric(m$beta[pad_name, , drop = FALSE]) != 0))
    stop("Internal zero-padding acquired a nonzero fitted coefficient")
  bb <- as.numeric(m$beta[seq_len(ncol(mm)), 200L])
  names(bb) <- colnames(mm)
  betas <- bb[bb != 0]
  if (any(!is.finite(betas))) stop("Non-finite recovered coefficients")
  # glmnet's coefficient rows MUST refer to columns produced by the exact
  # same model.matrix formula. Refuse the recovery if they do not line up.
  pos <- match(names(betas), colnames(mm))
  if (anyNA(pos))
    stop("Cannot align recovered coefficients to original feature columns")
  n_bg <- sum(p == 0)
  if (n_bg < 1L) stop("No training background for Maxent normalization")
  if (length(betas)) {
    eta <- as.numeric(mm[p == 0, pos, drop = FALSE] %*% as.numeric(betas))
    if (any(!is.finite(eta))) stop("Non-finite recovered background predictors")
    shift <- max(eta)
    scaled <- exp(eta - shift)
    logZ <- shift + log(sum(scaled))
    raw <- scaled / sum(scaled)
    m$entropy <- -sum(raw[raw > 0] * log(raw[raw > 0]))
    m$alpha <- -logZ
  } else {
    # No nonzero coefficients is a legitimate, exactly constant Maxent model.
    # raw = 1/n_bg, entropy = log(n_bg), normalized alpha = -log(n_bg).
    m$alpha <- -log(n_bg)
    m$entropy <- log(n_bg)
  }
  class(m) <- c("maxnet", class(m))
  m$betas <- betas
  m$penalty.factor <- reg
  m$featuremins <- apply(mm, 2, min)
  m$featuremaxs <- apply(mm, 2, max)
  continuous <- vapply(d, function(x) !is.factor(x), logical(1))
  if (any(continuous)) {
    dcon <- d[, continuous, drop = FALSE]
    m$varmin <- vapply(dcon, min, numeric(1))
    m$varmax <- vapply(dcon, max, numeric(1))
    m$samplemeans <- vapply(dcon[p == 1, , drop = FALSE], mean, numeric(1))
  } else {
    m$varmin <- m$varmax <- m$samplemeans <- numeric(0)
  }
  if (any(!continuous)) {
    cn <- names(d)[!continuous]
    majorities <- vapply(cn, function(nm) {
      counts <- table(d[p == 1, nm, drop = TRUE])
      as.numeric(which.max(counts))
    }, numeric(1))
    m$samplemeans <- c(m$samplemeans, majorities)
  }
  m$levels <- lapply(d, levels)
  m$maxnet_recovered_matrix_fit <- TRUE
  m$maxnet_glmnet_single_feature_padding <- isTRUE(one_feature)
  m$maxnet_zero_beta_fit <- !length(betas)
  m$maxnet_training_formula <- f
  m
}

# Predict from the EXACT fitted coefficient features. In particular, do NOT
# re-run the training maxnet.formula on prediction data: hinge()/thresholds()
# recompute knots from the supplied data, which may have a different range.
# Instead, use maxnet's own coefficient-name -> fixed-feature transformations,
# then align the model matrix by exact fitted feature identity. This preserves
# the training hinge knots, threshold cutoffs, and categorical levels.
#
# Kept under its old function name for compatibility with existing call sites.
maxnet_predict_from_training_formula <- function(model, newdata,
                                                 type = "cloglog", clamp = TRUE) {
  n <- nrow(newdata)
  if (is.null(model$maxnet_training_formula))
    stop("Training feature formula unavailable for matrix-safe prediction")
  betas <- model$betas
  if (!length(betas)) {
    eta <- rep(as.numeric(model$alpha), n)
  } else {
    d <- as.data.frame(newdata)
    if (isTRUE(clamp)) {
      for (v in intersect(names(model$varmax), names(d)))
        d[[v]] <- pmin(pmax(d[[v]], model$varmin[[v]]), model$varmax[[v]])
    }

    # Exact transformations from maxnet::predict.maxnet. Fixed knots come from
    # coefficient names, not the min/max of the withheld test records.
    fitted_terms <- names(betas)
    if (is.null(fitted_terms) || anyNA(fitted_terms) || any(!nzchar(fitted_terms)))
      stop("Recovered maxnet coefficients lack valid feature names")
    evaluation_terms <- sub("hinge\\((.*)\\):(.*):(.*)$",
                            "hingeval(\\1,\\2,\\3)", fitted_terms)
    evaluation_terms <- sub("categorical\\((.*)\\):(.*)$",
                            "categoricalval(\\1,\"\\2\")", evaluation_terms)
    evaluation_terms <- sub("thresholds\\((.*)\\):(.*)$",
                            "thresholdval(\\1,\\2)", evaluation_terms)

    # maxnet's namespace contains hingeval, categoricalval, and thresholdval.
    # Supplying it explicitly also works when the package was not attached.
    #
    # IMPORTANT: distinct glmnet columns can have IDENTICAL feature names.
    # For example, hinge(bio12):0:7682 appears twice in maxnet::hinge():
    # once in each direction's feature family. glmnet can give both columns
    # nonzero coefficients. A formula containing repeated evaluation terms
    # silently eliminates the duplicates, so model.matrix produces only 8
    # columns for 9 coefficients. Evaluate unique expressions, then EXPAND
    # them back to the fitted coefficient positions (including duplicates).
    normalise <- function(z) gsub("[[:space:]]+", "", z)
    expected <- normalise(evaluation_terms)
    unique_terms <- evaluation_terms[!duplicated(expected)]
    f <- stats::as.formula(paste("~", paste(unique_terms, collapse = " + "),
                                 "- 1"), env = asNamespace("maxnet"))
    mm_unique <- stats::model.matrix(f, d)

    # R may reorder columns; match by full expression rather than position.
    # Replicated positions are EXPECTED when the fitted coefficient names
    # contain duplicates: they are independent coefficients for identical
    # feature values, not an instruction to discard one coefficient.
    actual <- normalise(colnames(mm_unique))
    pos <- match(expected, actual)
    if (anyNA(pos) || anyDuplicated(actual) ||
        ncol(mm_unique) != length(unique(expected)) ||
        !setequal(unique(expected), actual)) {
      missing <- fitted_terms[is.na(pos)]
      stop("Could not reconstruct fitted maxnet feature columns from fixed ",
           "coefficient terms. Missing: ",
           if (length(missing)) paste(missing, collapse = ", ") else "none",
           "; expected ", length(unique(expected)),
           " unique columns (", length(betas), " coefficient positions), got ",
           ncol(mm_unique))
    }
    mm <- mm_unique[, pos, drop = FALSE]
    colnames(mm) <- fitted_terms
    if (any(!is.finite(mm))) stop("Nonfinite reconstructed Maxent features")
    if (isTRUE(clamp)) {
      mins <- model$featuremins[fitted_terms]
      maxs <- model$featuremaxs[fitted_terms]
      if (any(!is.finite(mins)) || any(!is.finite(maxs)))
        stop("Fitted feature bounds missing during prediction")
      mm <- sweep(mm, 2, mins, pmax)
      mm <- sweep(mm, 2, maxs, pmin)
    }
    eta <- as.numeric(mm %*% as.numeric(betas)) + as.numeric(model$alpha)
  }
  switch(as.character(type)[1],
    link = eta,
    exponential = exp(eta),
    exponent = exp(eta),
    cloglog = -expm1(-exp(as.numeric(model$entropy) + eta)),
    logistic = stats::plogis(as.numeric(model$entropy) + eta),
    stop("Unsupported maxnet prediction type: ", type))
}

maxnet_fit <- function(data, labels, fc, rm) {
  data <- as.data.frame(data)
  labels <- as.numeric(labels)
  stopifnot(nrow(data) == length(labels), all(labels %in% c(0, 1)), ncol(data) > 0)
  # Drop unused factor levels before fitting. Merely retaining a raster's
  # category as an unused R factor level does NOT mean the model estimated it.
  # A predictor with just one observed class has no categorical contrast; omit
  # that predictor and record its training support for prediction masking.
  category_support <- list()
  for (nm in names(data)) if (is.factor(data[[nm]])) {
    observed <- unique(as.character(data[[nm]]))
    observed <- observed[!is.na(observed)]
    category_support[[nm]] <- observed
    if (length(observed) < 2L) {
      data[[nm]] <- NULL
      warning("Categorical predictor '", nm, "' has only ", length(observed),
              " observed training category/categories; omitting this predictor ",
              "from this model. Other environmental predictors remain active.",
              call. = FALSE)
    } else {
      data[[nm]] <- factor(as.character(data[[nm]]), levels = observed)
    }
  }
  if (!ncol(data)) stop("No estimable predictors remain after removing categorical predictors with fewer than two observed classes")
  # Generate the formula BEFORE adding any bookkeeping column. The extra
  # deterministic numeric column is not part of the Maxent feature formula,
  # coefficients, penalties, or predictions. It merely prevents maxnet's
  # internal summary calculations from failing on a one-column data.frame.
  f <- maxnet::maxnet.formula(labels, data, classes = tolower(as.character(fc)))
  support_name <- NULL
  if (ncol(data) == 1) {
    support_name <- ".maxnet_internal_single_variable_support"
    while (support_name %in% names(data)) support_name <- paste0(support_name, "_")
    x <- data[[1]]
    data[[support_name]] <- if (is.factor(x)) as.numeric(x) else as.numeric(x)
  }
  model <- tryCatch(
    maxnet::maxnet(p = labels, data = data, f = f,
                   regmult = as.numeric(rm),
                   regfun = maxnet_dimension_safe_regfun),
    error = function(e) {
      # Maxnet's internal prediction normalization can fail when its active
      # feature-name formula collapses identical hinge terms. This can occur
      # for MULTI-predictor jackknife "without" fits as well as a one-column
      # "only" fit. Recover only the known shape mismatch using the same
      # training feature matrix, original formula, penalties and glmnet path.
      # Other maxnet errors must propagate unchanged.
      error_message <- conditionMessage(e)
      if (!grepl("non-conformable arguments", error_message, fixed = TRUE) &&
          !grepl("x should be a matrix with 2 or more columns",
                 error_message, fixed = TRUE))
        stop(e)
      recovered <- tryCatch(
        maxnet_recover_feature_matrix_fit(labels, data, f, rm),
        error = function(recovery_error) stop(
          "Maxnet feature-matrix fit failed: ", conditionMessage(e),
          "; exact-formula recovery also failed: ",
          conditionMessage(recovery_error), call. = FALSE))
      warning("Recovered a maxnet feature-matrix error using the ",
              "original Maxent formula, penalties, and lambda path; ",
              "any one-column glmnet padding is internal and zero-valued. ",
              "FC, RM and training data are unchanged. Active coefficients: ",
              length(recovered$betas), ".", call. = FALSE)
      recovered
    })
  model$categorical_training_support <- category_support
  model$maxnet_training_formula <- f
  if (!is.null(support_name)) {
    # Remove bookkeeping entries from fitted-model metadata, retaining the
    # original fitted formula and every scientific predictor unchanged.
    if (!is.null(model$levels)) model$levels[[support_name]] <- NULL
    for (nm in c("varmin", "varmax", "samplemeans")) {
      if (!is.null(model[[nm]]))
        model[[nm]] <- model[[nm]][setdiff(names(model[[nm]]), support_name)]
    }
  }
  model
}

# Preserve the original TRAINING types in every prediction, including the small
# raster blocks passed by terra. maxnet stores model$levels for EVERY predictor:
# continuous predictors have NULL entries. Converting those NULL entries into
# factors would create zero-level factors, causing model.matrix's contrasts
# error even when the model has NO categorical predictors.
maxnet_prepare_prediction_data <- function(model, data) {
  dat <- as.data.frame(data)
  # The actual observed training classes, not merely levels carried in a
  # factor object, determine which categories are estimable.
  support <- model$categorical_training_support
  if (is.null(support)) support <- list()
  if (!is.null(model$levels)) {
    for (nm in names(model$levels)) {
      if (!nm %in% names(dat)) next
      lev <- model$levels[[nm]]
      if (is.null(lev) || !length(lev)) {
        if (is.factor(dat[[nm]])) dat[[nm]] <- as.numeric(as.character(dat[[nm]]))
      } else {
        observed <- if (nm %in% names(support)) support[[nm]] else lev
        vals <- as.character(dat[[nm]])
        vals[!(vals %in% observed)] <- NA_character_
        dat[[nm]] <- factor(vals, levels = lev)
      }
    }
  }
  # Mask unrepresented classes even if a one-level categorical predictor was
  # omitted entirely from the fitted model.
  for (nm in intersect(names(support), names(dat))) {
    if (is.null(model$levels[[nm]]) || !length(model$levels[[nm]])) {
      vals <- as.character(dat[[nm]])
      vals[!(vals %in% support[[nm]])] <- NA_character_
      dat[[nm]] <- factor(vals, levels = support[[nm]])
    }
  }
  dat
}

maxnet_predict_points <- function(model, data, type = "cloglog", clamp = TRUE) {
  dat <- maxnet_prepare_prediction_data(model, data)
  n <- nrow(dat)
  out <- rep(NA_real_, n)
  relevant <- unique(c(names(model$levels), names(model$categorical_training_support)))
  relevant <- intersect(relevant, names(dat))
  valid <- if (length(relevant)) stats::complete.cases(dat[, relevant, drop = FALSE]) else
    rep(TRUE, n)
  if (any(valid)) {
    present <- dat[valid, , drop = FALSE]
    if (isTRUE(model$maxnet_recovered_matrix_fit)) {
      z <- maxnet_predict_from_training_formula(model, present,
                                                type = type, clamp = clamp)
    } else {
      z <- tryCatch(
        as.numeric(stats::predict(model, present, type = type, clamp = clamp)),
        error = function(e) {
          if (!grepl("non-conformable arguments", conditionMessage(e), fixed = TRUE))
            stop(e)
          maxnet_predict_from_training_formula(model, present,
                                                type = type, clamp = clamp)
        })
    }
    z <- as.numeric(z)
    if (length(z) != sum(valid)) stop("Unexpected number of maxnet predictions")
    out[valid] <- z
  }
  out
}

# Called by terra::predict with a small matrix/data.frame for each file-backed block.
# Uses the SAME safe type handling as predictions at occurrence/background points.
maxnet_predict_terra <- function(model, data, type = "cloglog", clamp = TRUE) {
  maxnet_predict_points(model, data, type = type, clamp = clamp)
}

maxnet_predict_file <- function(model, predictors, filename, type = "cloglog",
                                clamp = TRUE) {
  # Passing the SpatRaster FIRST ensures block-wise, on-disk prediction.
  terra::predict(predictors, model = model, fun = maxnet_predict_terra,
    type = type, clamp = clamp, na.rm = TRUE,
    filename = filename, overwrite = TRUE,
    wopt = list(datatype = "FLT4S", gdal = c("COMPRESS=LZW")))
}

maxnet_auc_background <- function(pres, back) {
  pres <- as.numeric(pres); back <- as.numeric(back)
  pres <- pres[is.finite(pres)]; back <- back[is.finite(back)]
  if (!length(pres) || !length(back)) return(NA_real_)
  n <- length(pres); m <- length(back)
  z <- rank(c(pres, back), ties.method = "average")
  (sum(z[seq_len(n)]) - n*(n+1)/2) / (n*m)
}

# Permuting predictor values across held-out presences AND backgrounds after
# fitting avoids optimistic training-set importance. Normalization is optional:
# raw AUC decrease is always retained, including negative changes.
maxnet_fold_permutation <- function(model, occ_test, bg_test, fold_id,
                                    output_dir, seed = 123) {
  vars <- intersect(names(occ_test), names(bg_test))
  vars <- setdiff(vars, c("longitude", "latitude"))
  a <- occ_test[, vars, drop = FALSE]
  b <- bg_test[, vars, drop = FALSE]
  combined <- rbind(a, b)
  nocc <- nrow(a)
  basep <- maxnet_predict_points(model, a)
  baseb <- maxnet_predict_points(model, b)
  baseauc <- maxnet_auc_background(basep, baseb)
  rows <- lapply(seq_along(vars), function(j) {
    v <- vars[j]
    changed <- combined
    set.seed(seed + as.integer(fold_id)*1000 + j)
    changed[[v]] <- changed[[v]][sample.int(nrow(changed))]
    z <- maxnet_predict_points(model, changed)
    auc <- maxnet_auc_background(z[seq_len(nocc)], z[-seq_len(nocc)])
    data.frame(fold_id = fold_id, predictor = v,
      measure = "permutation_auc_decrease", value = baseauc - auc,
      baseline_test_auc = baseauc, permuted_test_auc = auc)
  })
  out <- do.call(rbind, rows)
  write.csv(out, file.path(output_dir, "fold_variable_importance.csv"), row.names = FALSE)
  invisible(out)
}

maxnet_full_permutation <- function(model, occ, bg, output_dir, seed = 123) {
  maxnet_fold_permutation(model, occ, bg, fold_id = 0,
    output_dir = output_dir, seed = seed)
  from <- file.path(output_dir, "fold_variable_importance.csv")
  if (file.exists(from)) file.rename(from, file.path(output_dir, "full_data_variable_importance.csv"))
  invisible(TRUE)
}

# Evaluate gain with a FIXED training-background normalization. In this
# presence-background setting, gain is the mean log relative prediction at
# occurrences, using the expectation of exp(link) at TRAINING backgrounds.
# For withheld-test gain the normalization is unchanged: the withheld test
# locations are never used to normalize a model or select model settings.
maxnet_logmeanexp <- function(x) {
  x <- as.numeric(x)
  if (!length(x) || any(!is.finite(x))) return(NA_real_)
  m <- max(x)
  m + log(mean(exp(x - m)))
}

maxnet_jackknife_table <- function(training, labels, fc, rm, output_dir,
                                   test_occ = NULL, test_bg = NULL,
                                   fold_id = 0,
                                   response_occ = NULL, response_bg = NULL,
                                   response_grid_points = 101L) {
  training <- as.data.frame(training)
  labels <- as.numeric(labels)
  variables <- names(training)
  if (!length(variables) || !all(labels %in% c(0, 1)) ||
      length(labels) != nrow(training)) stop("Invalid jackknife training input")
  if (sum(labels == 1) < 2 || sum(labels == 0) < 2)
    stop("Jackknife requires both training occurrences and background")
  has_test <- !is.null(test_occ) && !is.null(test_bg)
  if (xor(is.null(test_occ), is.null(test_bg)))
    stop("Provide both withheld test occurrences and background, or neither")
  if (has_test) {
    test_occ <- as.data.frame(test_occ)
    test_bg <- as.data.frame(test_bg)
    if (nrow(test_occ) < 1 || nrow(test_bg) < 1)
      warning("Jackknife has no evaluable test records; test scores will be NA",call.=FALSE)
  }
  write_univariate <- !is.null(response_occ) && !is.null(response_bg)
  if (xor(is.null(response_occ), is.null(response_bg)))
    stop('Both response_occ and response_bg are required for univariate curves')
  if (write_univariate &&
      !exists('maxent_univariate_response_points', mode = 'function'))
    stop('Source maxent_publication_helpers.R before requesting univariate curves')
  univariate_rows <- list()
  tasks <- c(list(list(variant = "all", variable = "(all)", columns = variables)),
    lapply(variables, function(x) list(variant = "only", variable = x, columns = x)),
    if (length(variables) > 1) lapply(variables, function(x) {
      list(variant = "without", variable = x, columns = setdiff(variables, x))
    }) else list())
  result <- lapply(tasks, function(task) {
    cols <- task$columns
    base <- data.frame(fold_id = as.integer(fold_id), variant = task$variant,
      variable = task$variable, n_predictors = length(cols),
      training_gain = NA_real_, test_gain = NA_real_,
      training_auc = NA_real_, test_auc = NA_real_,
      n_train_occ = sum(labels == 1), n_train_bg = sum(labels == 0),
      n_test_occ = if (has_test) nrow(test_occ) else NA_integer_,
      n_test_bg = if (has_test) nrow(test_bg) else NA_integer_,
      ncoef = NA_integer_, error = "", status="fitted",stringsAsFactors = FALSE)
    if (length(cols) == 1L && is.factor(training[[cols]]) &&
        length(unique(as.character(training[[cols]]))) < 2L) {
      base$status <- "unestimable_single_categorical_training_class"
      return(base)
    }
    tryCatch({
      model <- maxnet_fit(training[, cols, drop = FALSE], labels, fc, rm)
      link_train <- maxnet_predict_points(model, training[, cols, drop = FALSE], type = "link")
      normalization <- maxnet_logmeanexp(link_train[labels == 0])
      base$training_gain <- mean(link_train[labels == 1]) - normalization
      train_cloglog <- maxnet_predict_points(model, training[, cols, drop = FALSE], type = "cloglog")
      base$training_auc <- maxnet_auc_background(train_cloglog[labels == 1],
                                                 train_cloglog[labels == 0])
      if (has_test) {
        link_test_occ <- maxnet_predict_points(model, test_occ[, cols, drop = FALSE], type = "link")
        base$test_gain <- if (any(is.finite(link_test_occ)))
          mean(link_test_occ[is.finite(link_test_occ)]) - normalization else NA_real_
        p_test <- maxnet_predict_points(model, test_occ[, cols, drop = FALSE], type = "cloglog")
        b_test <- maxnet_predict_points(model, test_bg[, cols, drop = FALSE], type = "cloglog")
        base$test_auc <- maxnet_auc_background(p_test, b_test)
      }
      if (write_univariate && identical(task$variant, 'only')) {
        # Reuse this just-fitted jackknife model instead of fitting it again.
        response <- tryCatch(maxent_univariate_response_points(
          model, task$variable, fold_id,
          response_occ, response_bg, fc, rm, response_grid_points),
          error = function(e) {
            warning('Cannot calculate univariate response for ', task$variable,
                    ' fold ', fold_id, ': ', conditionMessage(e), call. = FALSE)
            NULL
          })
        if (!is.null(response)) univariate_rows[[task$variable]] <<- response
      }
      base$ncoef <- length(model$betas)
      if (isTRUE(model$maxnet_zero_beta_fit))
        base$status <- "fitted_null_zero_coefficients"
      else if (isTRUE(model$maxnet_recovered_matrix_fit))
        base$status <- "fitted_verified_matrix_recovery"
      base
    }, error = function(e) {
      base$error <- conditionMessage(e)
      base$status <- "fit_error"
      warning("Jackknife ", task$variant, " ", task$variable, " fold ", fold_id,
              " failed: ", base$error, call. = FALSE)
      base
    })
  })
  tab <- do.call(rbind, result)
  # A diagnostic with missing variable-only fits must not be presented as a
  # complete jackknife. Do not overwrite the output CSV in that case.
  only_rows <- tab$variant == "only"
  required_scores <- c("training_gain", "training_auc")
  # Independent test statistics may be NA when a biome category was unseen.
  # Only actual model fitting errors or absent training scores invalidate a fit.
  not_estimable <- tab$status == "unestimable_single_categorical_training_class"
  bad_rows <- which(only_rows & !not_estimable & (
    nzchar(tab$error) | !apply(is.finite(as.matrix(tab[, required_scores, drop = FALSE])), 1, all)))
  if (length(bad_rows)) {
    bad <- paste0(tab$variable[bad_rows], " [", tab$error[bad_rows], "]")
    stop("Jackknife variable-only fits failed: ", paste(bad, collapse = "; "),
         ". No incomplete jackknife CSV was written.")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (write_univariate && length(univariate_rows)) {
    write.csv(do.call(rbind, univariate_rows),
      file.path(output_dir, 'univariate_response_curve_prediction_points.csv'),
      row.names = FALSE)
  }
  write.csv(tab, file.path(output_dir, "maxnet_jackknife_results.csv"), row.names = FALSE)
  # Preserve the historical training-only file for backwards compatibility.
  write.csv(tab[, c("fold_id","variant","variable","n_predictors",
                    "training_gain","ncoef"), drop = FALSE],
            file.path(output_dir, "maxnet_jackknife_training_gain.csv"), row.names = FALSE)
  invisible(tab)
}

maxnet_html_report <- function(directory, title, model, fc, rm, nocc, nbg,
                               note = "Training model; independent validation is reported separately.") {
  esc <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
  }
  fold_ider <- basename(directory) == "maxnet_fold_model"
  link_prefix <- if (fold_ider) "../" else ""
  imp_file <- if (fold_ider) "fold_variable_importance.csv" else "full_data_variable_importance.csv"
  lines <- c('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">',
    paste0('<title>',esc(title),'</title>'),
    '<style>body{font-family:Arial,sans-serif;max-width:1000px;margin:30px auto;line-height:1.5}table{border-collapse:collapse}th,td{border:1px solid #aaa;padding:6px 12px}th{background:#eee}</style></head><body>',
    paste0('<h1>',esc(title),'</h1>'),
    paste0('<p>Model engine: <strong>maxnet (R; no Java)</strong>.<br>Feature classes: ',esc(fc),
           '; regularization multiplier: ',esc(rm),
           '; training occurrences: ',nocc, '; background samples: ',nbg,
           '; nonzero coefficients: ',length(model$betas),'.</p>'),
    paste0('<p>',esc(note),'</p>'),
    '<p>See the companion CSV files for prediction values, variable importance, and jackknife analysis. Response curves and model-performance tables are assembled in <code>publication_outputs/index.html</code>.</p>',
    paste0('<ul><li><a href="',link_prefix,imp_file,'">Permutation AUC decrease</a></li>'),
    paste0('<li><a href="',link_prefix,'maxnet_jackknife_results.csv">Jackknife training gain, test gain, and AUC</a></li>'),
    paste0('<li><a href="',link_prefix,'response_curve_prediction_points.csv">Response-curve prediction points</a></li></ul>'),
    '<p>Unlike a native Maxent.jar report, this HTML is constructed from R results and does not contain Java-specific diagnostics.</p>',
    '</body></html>')
  writeLines(lines, file.path(directory, "maxent.html"))
  invisible(file.path(directory, "maxent.html"))
}
