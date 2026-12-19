# =============================================================================
# REPRODUCIBLE MAXENT PUBLICATION OUTPUTS
# Shared helpers for the spatial-fold workers and the main R controller.
# All performance statistics are clearly labeled by their validation source.
# =============================================================================

maxent_fold_response_data <- function(model, fold_id, occ_swd, bg_swd,
                                      predictor_names, categorical_variables,
                                      output_dir, selected_fc, selected_rm,
                                      grid_points = 101) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  pooled <- rbind(occ_swd[, predictor_names, drop = FALSE],
                  bg_swd[, predictor_names, drop = FALSE])
  ref <- bg_swd[1, predictor_names, drop = FALSE]
  metadata <- vector("list", length(predictor_names))
  all_curves <- vector("list", length(predictor_names))
  for (j in seq_along(predictor_names)) {
    v <- predictor_names[j]
    categorical <- v %in% categorical_variables || is.factor(pooled[[v]])
    if (categorical) {
      possible <- levels(pooled[[v]])
      if (is.null(possible)) possible <- sort(unique(as.character(pooled[[v]])))
      possible <- possible[!is.na(possible)]
      vals <- as.character(bg_swd[[v]])
      vals <- vals[!is.na(vals)]
      common <- if (length(vals)) names(sort(table(vals), decreasing = TRUE))[1] else possible[1]
      # Reference biome must exist in this fold's fitted model; otherwise
      # every continuous response would become unestimable.
      support <- model$categorical_training_support[[v]]
      if (!is.null(support) && length(support) && !(common %in% support))
        common <- support[1L]
      ref[[v]] <- factor(common, levels = possible)
      domain <- possible
      kind <- "categorical"
      lo <- NA_real_; hi <- NA_real_
    } else {
      vals <- as.numeric(pooled[[v]])
      vals <- vals[is.finite(vals)]
      if (!length(vals)) stop("No finite values for response predictor ", v)
      lo <- min(vals); hi <- max(vals)
      domain <- if (lo == hi) lo else seq(lo, hi, length.out = max(2, as.integer(grid_points)))
      bvals <- as.numeric(bg_swd[[v]])
      ref[[v]] <- stats::median(bvals[is.finite(bvals)])
      kind <- "continuous"
    }
    metadata[[j]] <- data.frame(predictor = v, predictor_type = kind,
       reference_value = as.character(ref[[v]][1]),
       observed_min = lo, observed_max = hi, stringsAsFactors = FALSE)
  }
  # All folds use exactly the same reference values, domains and grid.
  # The reference values come from the common sampled background, for
  # interpretation only; withheld observations never change the fitted model.
  for (j in seq_along(predictor_names)) {
    v <- predictor_names[j]
    is_cat <- identical(metadata[[j]]$predictor_type, "categorical")
    if (is_cat) {
      domain <- levels(pooled[[v]])
      if (is.null(domain)) domain <- sort(unique(as.character(pooled[[v]])))
      domain <- domain[!is.na(domain)]
    } else {
      lo <- metadata[[j]]$observed_min
      hi <- metadata[[j]]$observed_max
      domain <- if (lo == hi) lo else seq(lo, hi, length.out = max(2, as.integer(grid_points)))
    }
    newdata <- ref[rep(1, length(domain)), predictor_names, drop = FALSE]
    if (is_cat) {
      if (is.factor(pooled[[v]])) newdata[[v]] <- factor(domain, levels = levels(pooled[[v]]))
      else newdata[[v]] <- domain
    } else {
      newdata[[v]] <- as.numeric(domain)
    }
    pred <- tryCatch({
      z <- maxnet_predict_points(model, newdata, type = "cloglog")
      if (length(z) != nrow(newdata)) stop("Unexpected number of response predictions")
      z
    }, error = function(e) {
      if (is_cat) {
        # A single unseen factor category can cause a whole-table prediction
        # to fail. Retry each category independently. Missing categories stay
        # NA, NEVER 0, so no bogus zero-height suitability bars are created.
        warning("Categorical responses for '", v, "' in fold ", fold_id,
                " need individual evaluation: ", conditionMessage(e),
                call. = FALSE)
        return(vapply(seq_len(nrow(newdata)), function(k) {
          tryCatch({
            z <- maxnet_predict_points(model, newdata[k, , drop = FALSE], type = "cloglog")
            if (length(z) == 1L && is.finite(z)) z else NA_real_
          }, error = function(ex) NA_real_)
        }, numeric(1)))
      }
      warning("Could not calculate response curve for predictor '", v,
              "' in validation fold ", fold_id, ": ", conditionMessage(e),
              call. = FALSE)
      rep(NA_real_, nrow(newdata))
    })
    # Do not draw a categorical response for a predictor that was omitted
    # from this model because only one training category existed.
    if (is_cat && v %in% names(model$categorical_training_support) &&
        (is.null(model$levels[[v]]) || !length(model$levels[[v]])))
      pred[] <- NA_real_
    # A predictor excluded for zero variation in this training fold has
    # no fitted marginal effect. Do not draw a misleading flat curve.
    if (v %in% (if (is.null(model$fold_omitted_predictors)) character(0)
                else model$fold_omitted_predictors)) pred[] <- NA_real_
    all_curves[[j]] <- data.frame(
      fold_id = fold_id, predictor = v,
      predictor_type = metadata[[j]]$predictor_type,
      predictor_value = as.character(domain),
      predicted_cloglog = pred,
      selected_fc = selected_fc, selected_rm = selected_rm,
      stringsAsFactors = FALSE
    )
  }
  write.csv(do.call(rbind, all_curves),
     file.path(output_dir, "response_curve_prediction_points.csv"), row.names = FALSE)
  write.csv(do.call(rbind, metadata),
     file.path(output_dir, "response_curve_reference_values.csv"), row.names = FALSE)
  invisible(TRUE)
}

# Predictions from a genuinely UNIVARIATE maxnet fit: the model was trained
# with exactly one variable. This is NOT a conditional slice of the full model.
# Called while a jackknife "only" model is already in memory, so no second fit
# is needed. The reference grid matches the multivariable response figures.
maxent_univariate_response_points <- function(model, predictor, fold_id,
                                               reference_occ, reference_bg,
                                               selected_fc, selected_rm,
                                               grid_points = 101L) {
  v <- as.character(predictor)[1L]
  if (!v %in% names(reference_occ) || !v %in% names(reference_bg))
    stop("Univariate response reference data are missing predictor: ", v)
  occ <- reference_occ[[v]]
  bg <- reference_bg[[v]]
  categorical <- is.factor(occ) || is.factor(bg) ||
    (!is.null(model$levels[[v]]) && length(model$levels[[v]]) > 0L)
  if (categorical) {
    if (is.factor(occ)) domain <- levels(occ)
    else if (is.factor(bg)) domain <- levels(bg)
    else domain <- sort(unique(c(as.character(occ), as.character(bg))))
    domain <- as.character(domain[!is.na(domain)])
    values <- factor(domain, levels = domain)
    kind <- 'categorical'
  } else {
    values_obs <- suppressWarnings(as.numeric(c(occ, bg)))
    values_obs <- values_obs[is.finite(values_obs)]
    if (!length(values_obs)) stop("No finite reference data for predictor: ", v)
    lim <- range(values_obs)
    values <- if (lim[1L] == lim[2L]) lim[1L] else
      seq(lim[1L], lim[2L], length.out = max(2L, as.integer(grid_points)))
    domain <- as.character(values)
    kind <- 'continuous'
  }
  input <- stats::setNames(data.frame(values), v)
  predictions <- tryCatch(maxnet_predict_points(model, input, type = 'cloglog'),
    error = function(e) {
      if (categorical) {
        # A factor level absent from a particular training subset must stay NA.
        return(vapply(seq_len(nrow(input)), function(i) tryCatch(
          as.numeric(maxnet_predict_points(model, input[i, , drop = FALSE],
                                           type = 'cloglog'))[1L],
          error = function(ex) NA_real_), numeric(1)))
      }
      stop(e)
    })
  if (length(predictions) != length(domain))
    stop('Univariate prediction returned an unexpected number of values: ', v)
  data.frame(fold_id = as.integer(fold_id), predictor = v,
             predictor_type = kind, predictor_value = as.character(domain),
             predicted_cloglog = as.numeric(predictions),
             selected_fc = selected_fc, selected_rm = selected_rm,
             stringsAsFactors = FALSE)
}

# Optional fallback only when the user has disabled jackknife fitting. When
# jackknife is enabled the "only" fits are reused by maxnet_jackknife_table().
maxent_fit_univariate_response_data <- function(training, labels, fold_id,
                                                reference_occ, reference_bg,
                                                output_dir, selected_fc,
                                                selected_rm,
                                                grid_points = 101L) {
  training <- as.data.frame(training)
  labels <- as.numeric(labels)
  rows <- lapply(names(training), function(v) {
    if (is.factor(training[[v]]) &&
        length(unique(as.character(training[[v]]))) < 2L) return(NULL)
    tryCatch({
      one <- maxnet_fit(training[, v, drop = FALSE], labels,
                        selected_fc, selected_rm)
      z <- maxent_univariate_response_points(
        one, v, fold_id, reference_occ, reference_bg,
        selected_fc, selected_rm, grid_points)
      rm(one)
      z
    }, error = function(e) {
      warning('Univariate response model failed for ', v, ' fold ', fold_id,
              ': ', conditionMessage(e), call. = FALSE)
      NULL
    })
  })
  rows <- Filter(Negate(is.null), rows)
  if (length(rows)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    write.csv(do.call(rbind, rows),
              file.path(output_dir, 'univariate_response_curve_prediction_points.csv'),
              row.names = FALSE)
  }
  invisible(length(rows))
}

maxent_safe_stats <- function(values) {
  z <- suppressWarnings(as.numeric(values))
  z <- z[is.finite(z)]
  c(mean = if (length(z)) mean(z) else NA_real_,
    sd = if (length(z) > 1) stats::sd(z) else NA_real_,
    n_folds = length(z))
}

maxent_escape_html <- function(z) {
  z <- gsub("&", "&amp;", as.character(z), fixed = TRUE)
  z <- gsub("<", "&lt;", z, fixed = TRUE)
  z <- gsub(">", "&gt;", z, fixed = TRUE)
  gsub('"', "&quot;", z, fixed = TRUE)
}

maxent_html_table <- function(d) {
  if (is.null(d) || !nrow(d)) return("<p>Not available.</p>")
  h <- paste0("<tr>", paste0("<th>", maxent_escape_html(names(d)), "</th>", collapse = ""), "</tr>")
  lines <- vapply(seq_len(nrow(d)), function(i) {
    row <- vapply(d[i, , drop = FALSE], function(x) {
      z <- x[[1]]
      if (is.numeric(z) && is.finite(z)) format(signif(z, 5), trim = TRUE)
      else if (is.na(z)) "" else as.character(z)
    }, character(1))
    paste0("<tr>", paste0("<td>", maxent_escape_html(row), "</td>", collapse = ""), "</tr>")
  }, character(1))
  paste0('<table>', paste(c(h, lines), collapse = "\n"), '</table>')
}

maxent_response_summary <- function(spatial_directory, publication_directory,
                                    source_filename = 'response_curve_prediction_points.csv',
                                    output_prefix = '') {
  fold_dirs <- list.dirs(spatial_directory, recursive = FALSE, full.names = TRUE)
  fold_dirs <- fold_dirs[grepl("^fold_[0-9]+$", basename(fold_dirs))]
  files <- file.path(fold_dirs, source_filename)
  files <- files[file.exists(files)]
  if (!length(files)) return(NULL)
  raw <- do.call(rbind, lapply(files, function(f) read.csv(f, stringsAsFactors = FALSE)))
  if (!nrow(raw)) return(NULL)
  raw <- raw[order(raw$predictor, raw$fold_id, raw$predictor_value), , drop = FALSE]
  write.csv(raw, file.path(publication_directory,
                           paste0(output_prefix, 'response_curve_prediction_points.csv')),
            row.names = FALSE)
  reference_files <- file.path(fold_dirs, paste0(output_prefix, 'response_curve_reference_values.csv'))
  reference_files <- reference_files[file.exists(reference_files)]
  if (length(reference_files)) {
    refs <- read.csv(reference_files[1], stringsAsFactors = FALSE)
    write.csv(refs, file.path(publication_directory,
                              paste0(output_prefix, 'response_curve_reference_values.csv')),
              row.names = FALSE)
  }
  # Aggregate only matching predictor values. Different folds may have
  # different selected feature-class and regularization settings.
  grouping <- unique(raw[c("predictor", "predictor_type", "predictor_value")])
  rows <- lapply(seq_len(nrow(grouping)), function(i) {
    u <- grouping[i, , drop = FALSE]
    matches <- raw$predictor == u$predictor &
      raw$predictor_type == u$predictor_type &
      raw$predictor_value == u$predictor_value
    st <- maxent_safe_stats(raw$predicted_cloglog[matches])
    data.frame(u, mean_cloglog = st[["mean"]], sd_cloglog = st[["sd"]],
               n_folds = as.integer(st[["n_folds"]]), stringsAsFactors = FALSE)
  })
  summary <- do.call(rbind, rows)
  write.csv(summary, file.path(publication_directory,
                               paste0(output_prefix, 'response_curve_summary.csv')),
            row.names = FALSE)
  list(raw = raw, summary = summary)
}

maxent_draw_response_curves <- function(curves, publication_directory,
                                        output_subdirectory = 'response_curve_figures',
                                        univariate = FALSE) {
  if (is.null(curves)) return(invisible(NULL))
  outdir <- file.path(publication_directory, output_subdirectory)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  s <- curves$summary
  if (is.null(s) || !nrow(s)) return(invisible(NULL))
  vars <- unique(as.character(s$predictor))
  manifest <- character(0)
  for (v in vars) {
    ss <- s[s$predictor == v, , drop = FALSE]
    rr <- curves$raw[curves$raw$predictor == v, , drop = FALSE]
    if (!nrow(ss) || !any(is.finite(ss$mean_cloglog))) {
      warning("No finite response predictions for ", v, "; skipping figure.",
              call. = FALSE)
      next
    }
    catv <- identical(as.character(ss$predictor_type[1]), "categorical")
    if (catv) {
      # A category never seen by a trained model has no estimable response;
      # it must NOT be displayed as a zero-suitability bar.
      missing <- !is.finite(ss$mean_cloglog)
      missing_biome_classes <- as.character(ss$predictor_value[missing])
      if (any(missing)) warning("Omitting ", sum(missing),
                               " unevaluable category/categories for ", v,
                               " from the bar figure; see the response CSV.",
                               call. = FALSE)
      ss <- ss[!missing, , drop = FALSE]
      # Numeric biome codes should sort as 1, 2, 10 instead of 1, 10, 2.
      category_number <- suppressWarnings(as.numeric(as.character(ss$predictor_value)))
      if (length(category_number) && all(is.finite(category_number)))
        ss <- ss[order(category_number), , drop = FALSE]
      else ss <- ss[order(as.character(ss$predictor_value)), , drop = FALSE]
    } else {
      ss <- ss[order(suppressWarnings(as.numeric(ss$predictor_value))), , drop = FALSE]
    }
    xx <- if (catv) seq_len(nrow(ss)) else suppressWarnings(as.numeric(ss$predictor_value))
    sd_available <- is.finite(ss$sd_cloglog) &
      if ("n_folds" %in% names(ss)) (ss$n_folds >= 2) else TRUE
    lo <- pmax(0, ss$mean_cloglog - ifelse(sd_available, ss$sd_cloglog, 0))
    hi <- pmin(1, ss$mean_cloglog + ifelse(sd_available, ss$sd_cloglog, 0))
    safe_v <- gsub("[^A-Za-z0-9_-]", "_", v)
    draw <- function() {
      if (catv) {
        category_n <- nrow(ss)
        labels <- as.character(ss$predictor_value)
        # Report when a category's SD is based on fewer folds than the others.
        if ("n_folds" %in% names(ss) &&
            any(ss$n_folds != max(ss$n_folds, na.rm = TRUE)))
          labels <- paste0(labels, " (n=", ss$n_folds, ")")
        max_width <- max(nchar(labels), na.rm = TRUE)
        bottom <- min(12, max(5.5, 3 + max_width * 0.29))
        op <- par(mar = c(bottom, 5, 3, 1.3), xpd = FALSE)
        on.exit(par(op), add = TRUE)
        positions <- barplot(height = ss$mean_cloglog, names.arg = labels,
                    beside = TRUE, col = "steelblue3", border = "gray35",
                    ylim = c(0, 1), las = 2,
                    cex.names = if (category_n > 20) 0.52 else if (category_n > 12) 0.65 else 0.80,
                    ylab = "Mean Maxent cloglog prediction", xlab = "",
                    main = paste(if (univariate) 'Univariate response:' else
                                 'Categorical response:', v))
        if (any(sd_available)) {
          segments(positions[sd_available], lo[sd_available],
                   positions[sd_available], hi[sd_available],
                   col = "black", lwd = 1.6)
          arm <- 0.12 * (if (length(positions) > 1) min(diff(positions)) else 1)
          segments(positions[sd_available] - arm, lo[sd_available],
                   positions[sd_available] + arm, lo[sd_available], lwd = 1.6)
          segments(positions[sd_available] - arm, hi[sd_available],
                   positions[sd_available] + arm, hi[sd_available], lwd = 1.6)
        }
        legend("topright", legend = c("Mean across folds", "+/- 1 SD (when n >= 2)"),
               fill = c("steelblue3", NA), border = c("gray35", NA),
               lty = c(NA, 1), col = c(NA, "black"), bty = "n", cex = 0.78)
        mtext(if (univariate) 'Model fitted using this predictor alone' else
              'Other predictors held at reference values', side = 1,
              line = bottom - 1, cex = 0.75)
        if (length(missing_biome_classes))
          mtext(paste0("Not estimable (no training support): ",
                       paste(utils::head(missing_biome_classes, 12),collapse=", "),
                       if (length(missing_biome_classes) > 12) " ..." else ""),
                side=3, line=-0.7, cex=0.65, col="firebrick")
      } else {
        op <- par(mar = c(5, 4.8, 3, 1.2))
        on.exit(par(op), add = TRUE)
        plot(xx, ss$mean_cloglog, type = "n", ylim = c(0, 1),
             xlab = v, ylab = "Maxent cloglog prediction",
             main = paste(if (univariate) 'Univariate response:' else
                          'Cross-validation response:', v))
        polygon(c(xx, rev(xx)), c(lo, rev(hi)), border = NA, col = "gray85")
        fold_ids <- sort(unique(rr$fold_id))
        for (f in fold_ids) {
          fr <- rr[rr$fold_id == f, , drop = FALSE]
          fr <- fr[order(suppressWarnings(as.numeric(fr$predictor_value))), , drop = FALSE]
          lines(suppressWarnings(as.numeric(fr$predictor_value)), fr$predicted_cloglog,
                col = "gray65", lty = 3, lwd = 0.8)
        }
        lines(xx, ss$mean_cloglog, lwd = 2)
        legend("topright", legend = c("Fold mean", "+/- 1 SD", "Individual folds"),
               col = c("black", "gray45", "gray65"), lwd = c(2, 2, 1),
               lty = c(1, 1, 3), bty = "n", cex = 0.8)
      }
    }
    # Both native 600-dpi TIFF and browser-displayable PNG are generated
    # directly by the main workflow (no repair/rebuild helper is needed).
    figure <- file.path(outdir, paste0("response_", safe_v, ".tiff"))
    tiff_args <- list(filename = figure, width = 8, height = 5.5,
                      units = "in", res = 600)
    if (!identical(Sys.info()[["sysname"]], "Darwin"))
      tiff_args$compression <- "lzw"
    do.call(grDevices::tiff, tiff_args)
    tryCatch(draw(), finally = grDevices::dev.off())
    png <- file.path(outdir, paste0("response_", safe_v, ".png"))
    grDevices::png(png, width = 1000, height = 690, res = 125)
    tryCatch(draw(), finally = grDevices::dev.off())
    manifest <- c(manifest, figure)
  }
  invisible(manifest)
}

maxent_importance_summary <- function(spatial_directory, publication_directory) {
  fold_dirs <- list.dirs(spatial_directory, recursive = FALSE, full.names = TRUE)
  files <- file.path(fold_dirs[grepl("^fold_[0-9]+$", basename(fold_dirs))],
                     "fold_variable_importance.csv")
  files <- files[file.exists(files)]
  if (!length(files)) return(invisible(NULL))
  raw <- do.call(rbind, lapply(files, function(f) read.csv(f, stringsAsFactors = FALSE)))
  write.csv(raw, file.path(publication_directory, "variable_importance_by_fold.csv"), row.names = FALSE)
  unique_pairs <- unique(raw[c("predictor", "measure")])
  agg <- do.call(rbind, lapply(seq_len(nrow(unique_pairs)), function(i) {
    z <- unique_pairs[i, , drop = FALSE]
    sel <- raw$predictor == z$predictor & raw$measure == z$measure
    st <- maxent_safe_stats(raw$value[sel])
    data.frame(z, mean = st[["mean"]], sd = st[["sd"]],
               n_folds = as.integer(st[["n_folds"]]))
  }))
  write.csv(agg, file.path(publication_directory, "variable_importance_summary.csv"), row.names = FALSE)
  invisible(agg)
}

# =============================================================================
# CURATED PUBLICATION OUTPUTS
# Only ONE preferred model/prediction family is selected per run. Native model
# reports, replicate maps and alternative model products remain in results/.
# =============================================================================
maxent_publication_outputs <- function(results_directory = "results",
                                       validation_method = "spatial_cv",
                                       include_geotiffs = TRUE,
                                       make_curves = TRUE,
                                       make_current_maps = TRUE,
                                       make_future_maps = TRUE,
                                       spatial_ensemble_enabled = TRUE,
                                       full_data_maps_enabled = TRUE,
                                       conventional_maps_enabled = TRUE,
                                       include_figure_tiffs = TRUE,
                                       future_predictors_available = TRUE,
                                       verbose = TRUE) {
  results_directory <- normalizePath(results_directory, winslash = "/", mustWork = TRUE)
  dest <- file.path(results_directory, "publication_outputs")
  # Always remove a PREVIOUS curated folder, so old, differently configured
  # outputs cannot be mistaken for current recommendations.
  if (dir.exists(dest)) unlink(dest, recursive = TRUE, force = TRUE)
  if (!dir.create(dest, recursive = TRUE, showWarnings = FALSE) && !dir.exists(dest))
    stop("Cannot create curated publication folder: ", dest)
  say <- function(...) if (isTRUE(verbose)) message(...)
  spatial_dir <- file.path(results_directory, "spatial_cv")
  is_spatial <- identical(validation_method, "spatial_cv")
  engine <- if (file.exists("maxnet_engine_helpers.R")) "maxnet" else "Maxent.jar"
  source_label <- if (is_spatial) "spatial_CV_parameter_selection_performance" else
    paste0("conventional_", if (engine == "maxnet") "maxnet" else "java", "_cross_validation")
  if (!validation_method %in% c("auto", "spatial_cv"))
    stop("Unknown validation method: ", validation_method)

  # 1. Primary validation metrics: NEVER substitute nonspatial CV statistics
  # for spatial-block validation, and NEVER optimize a threshold on test cases.
  if (is_spatial) {
    source_file <- file.path(spatial_dir, "fold_metrics.csv")
    if (!file.exists(source_file)) stop("Missing spatial-fold CV-selection metrics: ", source_file)
    byfold <- read.csv(source_file, stringsAsFactors = FALSE)
    if (nrow(byfold) != 4 || anyDuplicated(byfold$fold_id))
      stop("Four unique completed spatial blocks are needed for publication outputs")
    required <- c("auc_train", "auc_test", "auc_diff", "CORR", "Kappa", "TSS",
                  "threshold_training_max_sensitivity_specificity", "omission_test_10pct")
    if (!all(required %in% names(byfold))) {
      stop("The saved spatial metrics predate CORR/Kappa/TSS or the training-only threshold. ",
           "Rerun spatial validation with the updated worker rather than silently using older metrics. ",
           "Missing: ", paste(setdiff(required, names(byfold)), collapse = ", "))
    }
  } else {
    source_file <- file.path(results_directory, "metrics_table.csv")
    if (!file.exists(source_file)) stop("Missing conventional CV metrics: ", source_file)
    byfold <- read.csv(source_file, stringsAsFactors = FALSE)
    if ("fold" %in% names(byfold)) byfold <- byfold[as.character(byfold$fold) != "mean", , drop = FALSE]
    for (j in c("train", "test", "diff")) {
      old <- paste0("auc.", j)
      new <- paste0("auc_", j)
      if (old %in% names(byfold) && !new %in% names(byfold)) byfold[[new]] <- as.numeric(byfold[[old]])
    }
    if (!"CORR" %in% names(byfold) && "COR" %in% names(byfold)) byfold$CORR <- byfold$COR
    if (!"fold_id" %in% names(byfold)) byfold$fold_id <- byfold$fold
  }
  if (!nrow(byfold)) stop("No validation fold metrics were available")
  byfold$AUCdiff <- as.numeric(byfold$auc_train) - as.numeric(byfold$auc_test)
  byfold$validation_source <- source_label
  write.csv(byfold, file.path(dest, "model_metrics_by_fold.csv"), row.names = FALSE)
  # Keep distinct names for the primary columns. CORR is the point-biserial
  # Pearson r of 0/1 observation class versus continuous cloglog predictions.
  key_metrics <- c("auc_train", "auc_test", "AUCdiff", "CORR", "Kappa", "TSS",
                   "omission_test_10pct", "sensitivity_test", "specificity_background_test",
                   "median_habitat_suitability", "suitable_area_10pct_km2", "suitable_area_max_sens_spec_km2", "current_prediction_footprint_km2", "n_current_prediction_cells")
  key_metrics <- intersect(key_metrics, names(byfold))
  metrics <- do.call(rbind, lapply(key_metrics, function(nm) {
    st <- maxent_safe_stats(byfold[[nm]])
    data.frame(metric = nm, mean = unname(st["mean"]), sd = unname(st["sd"]),
               n_folds = as.integer(st["n_folds"]), validation_source = source_label,
               stringsAsFactors = FALSE)
  }))
  write.csv(metrics, file.path(dest, "metrics_summary.csv"), row.names = FALSE)
  write.csv(metrics, file.path(results_directory, "metrics_summary.csv"), row.names = FALSE)

  # Familiar compact model metrics table: same variables as the original
  # (AUC train/test, AUCdiff, CORR, Kappa, TSS), PLUS the threshold, with
  # aggregate rows. The full fold table above holds ancillary diagnostics.
  show_cols <- intersect(c("fold_id", "selected_fc", "selected_rm", "auc_train", "auc_test",
                           "AUCdiff", "CORR", "Kappa", "TSS", "omission_test_10pct",
                           "threshold_training_max_sensitivity_specificity",
                           "median_habitat_suitability", "suitable_area_10pct_km2", "suitable_area_max_sens_spec_km2", "current_prediction_footprint_km2", "n_current_prediction_cells"), names(byfold))
  compact <- byfold[, show_cols, drop = FALSE]
  compact$statistic <- paste0("fold_", compact$fold_id)
  for (stat_name in c("mean", "sd")) {
    newrow <- compact[1, , drop = FALSE]
    for (nm in names(newrow)) {
      if (nm == "statistic") newrow[[nm]] <- stat_name
      else if (nm == "fold_id") newrow[[nm]] <- NA
      else if (is.numeric(compact[[nm]])) {
        vals <- compact[[nm]]
        vals <- vals[is.finite(vals)]
        newrow[[nm]] <- if (length(vals) && stat_name == "mean") mean(vals) else
                         if (length(vals) > 1 && stat_name == "sd") stats::sd(vals) else NA_real_
      } else newrow[[nm]] <- NA_character_
    }
    compact <- rbind(compact, newrow)
  }
  compact <- compact[, c("statistic", setdiff(names(compact), "statistic")), drop = FALSE]
  write.csv(compact, file.path(dest, "metrics_table.csv"), row.names = FALSE)

  if (is_spatial) {
    for (name in c('candidate_cv_summary.csv', 'candidate_cv_fold_scores.csv',
                   'selected_cv_parameters.csv')) {
      from <- file.path(spatial_dir,name)
      if (!file.exists(from)) stop('Missing pooled spatial-CV output: ',from)
      if (!file.copy(from,file.path(dest,name),overwrite=TRUE))
        stop('Cannot copy pooled CV model-selection output: ',name)
    }
  }
  for (name in c('selected_model.csv', 'full_data_AICc_tuning_status.txt',
                 'full_data_AICc_optimal_model.csv')) {
    original <- file.path(results_directory, name)
    target <- file.path(dest, name)
    if (file.exists(original)) {
      if (!file.copy(original, target, overwrite=TRUE))
        stop('Cannot copy model-selection output: ', name)
    } else if (name == 'full_data_AICc_optimal_model.csv' && file.exists(target)) {
      # Prevent stale full-data AICc diagnostics from appearing after a skip run.
      if (!file.remove(target))
        stop('Cannot remove obsolete full-data AICc publication file: ', target)
    }
  }
  selected_file <- file.path(results_directory, "selected_model.csv")
  selected <- if (file.exists(selected_file)) read.csv(selected_file, stringsAsFactors = FALSE) else NULL
  summary <- data.frame(
    model_engine = engine,
    validation_method = validation_method,
    validation_source = source_label,
    validation_interpretation = if (is_spatial)
      "spatial_CV_tuning_scores_not_independent_post_selection_test" else
      "conventional_CV",
    n_folds = nrow(byfold),
    full_data_selected_fc = if (!is.null(selected) && nrow(selected) && "fc" %in% names(selected)) as.character(selected$fc[1]) else NA_character_,
    full_data_selected_rm = if (!is.null(selected) && nrow(selected) && "rm" %in% names(selected)) as.numeric(selected$rm[1]) else NA_real_,
    full_data_training_AICc = if (!is.null(selected) && nrow(selected) && "AICc" %in% names(selected)) as.numeric(selected$AICc[1]) else NA_real_,
    stringsAsFactors = FALSE)
  for (j in seq_len(nrow(metrics))) {
    nm <- metrics$metric[j]
    summary[[paste0(nm, "_mean")]] <- metrics$mean[j]
    summary[[paste0(nm, "_sd")]] <- metrics$sd[j]
  }

  # 2. Curated response curves: spatial spatial folds if requested; otherwise
  # the conventional validation fold models (NOT full-data curves).
  curve_root <- if (is_spatial) spatial_dir else file.path(results_directory, "conventional_cv_response_curves")
  curves <- NULL
  if (isTRUE(make_curves)) {
    curves <- maxent_response_summary(curve_root, dest)
    if (!is.null(curves)) {
      maxent_draw_response_curves(curves, dest)
      # Keep browser-friendly PNG previews alongside the high-resolution TIFFs.
      # TIFF is for publication; PNG is for embedding in local HTML reports.
    } else warning("No cross-validation response curves found for the chosen method; ",
                   "no full-data curves were silently substituted.", call. = FALSE)
  }
  # Univariate ("variable only") models, separately fitted with the SAME
  # selected FC/RM and training sets as the validation-fold jackknife.
  # The usual multivariable curves above remain completely unchanged.
  if (isTRUE(make_curves) && identical(engine, 'maxnet')) {
    univariate_root <- if (is_spatial) spatial_dir else
      file.path(results_directory, 'maxnet_cv')
    univariate <- maxent_response_summary(
      univariate_root, dest,
      source_filename = 'univariate_response_curve_prediction_points.csv',
      output_prefix = 'univariate_')
    if (!is.null(univariate))
      maxent_draw_response_curves(univariate, dest,
        output_subdirectory = 'univariate_response_curve_figures',
        univariate = TRUE)
    else warning('No univariate validation-fold response data available; ',
                 'no multivariable curves substituted.', call. = FALSE)
  }
  if (is_spatial) {
    # Primary spatial variable importance is across spatial models.
    maxent_importance_summary(spatial_dir, dest)
    unlink(file.path(dest, "variable_importance_by_fold.csv"))
  }

  # 3. Exactly one map MODEL FAMILY. When the spatial ensemble was not requested
  # or could not be generated, prefer the full-data map as a clearly marked
  # reference; never mislabel a conventional CV mean as a spatial ensemble.
  spatial_maps <- file.path(spatial_dir, "ensemble_maps")
  map_choices <- if (is_spatial) {
    c(if (isTRUE(spatial_ensemble_enabled)) "spatial",
      if (isTRUE(full_data_maps_enabled)) "full_data")
  } else {
    c(if (isTRUE(conventional_maps_enabled)) "conventional",
      if (isTRUE(full_data_maps_enabled)) "full_data")
  }
  map_prefix <- function(choice, scenario, property = "mean") {
    if (choice == "spatial") {
      base <- if (scenario == "current") "spatialblock_predmax" else "spatialblock_predmaxfuture"
      paste0(base, if (property == "sd") "sd" else "avg")
    } else if (choice == "conventional") {
      if (scenario == "current") "predmaxavg" else "predmaxfutureavg"
    } else if (scenario == "current") "fullmodel_predmax" else "fullmodel_predmaxfuture"
  }
  map_root <- function(choice) switch(choice, spatial = spatial_maps,
                                        conventional = results_directory,
                                        full_data = file.path(results_directory, "maxent_final_model"))
  picked_maps <- list()
  dir.create(file.path(dest, "maps"), recursive = TRUE, showWarnings = FALSE)
  requested_scenarios <- c(if (isTRUE(make_current_maps)) "current",
                           if (isTRUE(make_future_maps) && isTRUE(future_predictors_available)) "future")
  source_has_map <- function(choice, scenario) {
    stem <- map_prefix(choice, scenario)
    root <- map_root(choice)
    file.exists(file.path(root, paste0(stem, ".tif"))) ||
      file.exists(file.path(root, paste0(stem, ".tiff")))
  }
  # Choose ONE model family for BOTH scenarios. Prefer a family with a complete
  # set of requested maps, so current/future comparisons never mix engines.
  selected_choice <- NULL
  for (choice in map_choices) {
    if (length(requested_scenarios) &&
        all(vapply(requested_scenarios, function(x) source_has_map(choice, x), logical(1)))) {
      selected_choice <- choice
      break
    }
  }
  if (is.null(selected_choice) && length(requested_scenarios)) {
    for (choice in map_choices) {
      if (any(vapply(requested_scenarios, function(x) source_has_map(choice, x), logical(1)))) {
        selected_choice <- choice
        warning("Not every requested map exists for model family '", choice,
                "'; including only available scenarios without mixing model types.", call. = FALSE)
        break
      }
    }
  }
  for (scenario in requested_scenarios) {
    if (is.null(selected_choice) || !source_has_map(selected_choice, scenario)) next
    main_stem <- map_prefix(selected_choice, scenario)
    main_root <- map_root(selected_choice)
    entries <- list(list(stem = main_stem, name = paste0(scenario, "_suitability"),
                         description = paste0(scenario, "_suitability")))
    if (selected_choice == "spatial") {
      entries[[length(entries)+1]] <- list(stem = map_prefix("spatial", scenario, "sd"),
        name = paste0(scenario, "_model_disagreement_sd"),
        description = paste0(scenario, "_model_disagreement_sd"))
    }
    for (entry in entries) for (ext in c("tiff", "tif")) {
      if (ext == "tif" && !isTRUE(include_geotiffs)) next
      if (ext == "tiff" && !isTRUE(include_figure_tiffs)) next
      original <- file.path(main_root, paste0(entry$stem, ".", ext))
      if (!file.exists(original)) next
      target <- file.path(dest, "maps", paste0(entry$name, ".", ext))
      if (ext == "tif" && .Platform$OS.type != "windows") {
        linked <- suppressWarnings(tryCatch(isTRUE(file.link(original, target)), error = function(e) FALSE))
      } else linked <- FALSE
      if (!linked && !file.copy(original, target, overwrite = TRUE))
        warning("Unable to include map: ", original, call. = FALSE)
      if (file.exists(target)) picked_maps[[length(picked_maps)+1]] <- data.frame(
        scenario = scenario, model_source = selected_choice,
        product = entry$name, file = file.path("maps", basename(target)),
        stringsAsFactors = FALSE)
    }
  }
  # In addition to the curated suitability and uncertainty maps, expose the
  # four original-style map FIGURES by their requested canonical names. Their
  # source is the SAME chosen map family as the curated main suitability maps.
  if (!is.null(selected_choice) && selected_choice %in% c("spatial", "conventional")) {
    for (scenario in requested_scenarios) {
      if (!source_has_map(selected_choice, scenario)) next
      src_prefix <- map_prefix(selected_choice, scenario)
      root_dir <- map_root(selected_choice)
      canonical <- if (scenario == "current") "predmaxavg" else "predmaxfutureavg"
      for (suffix in c(".tiff", "_fewer_legend_labels.tiff")) {
        source <- file.path(root_dir, paste0(src_prefix, suffix))
        target <- file.path(dest, "maps", paste0(canonical, suffix))
        if (!file.exists(source)) next
        if (normalizePath(source, mustWork = FALSE) ==
            normalizePath(target, mustWork = FALSE)) next
        if (file.exists(target)) unlink(target)
        linked <- if (.Platform$OS.type != "windows")
          suppressWarnings(tryCatch(isTRUE(file.link(source, target)),
                                     error = function(e) FALSE)) else FALSE
        if (!linked && !file.copy(source, target, overwrite = TRUE))
          warning("Could not include original-style figure: ", basename(target), call. = FALSE)
      }
      # Produce browser PNGs from the same scientific source raster even if
      # users choose not to include the (potentially large) GeoTIFF in the
      # publication folder. Both legend-label variants remain visible.
      png_source <- file.path(root_dir, paste0(src_prefix, ".tif"))
      if (file.exists(png_source) && requireNamespace("terra", quietly = TRUE) &&
          requireNamespace("fields", quietly = TRUE)) {
        figure_colors <- c("#0131FF", "#0362FF", "#0092FF", "#03C3FF", "#02F3FF",
          "#03FFDA", "#03FFAA", "#03FF79", "#03FF47", "#03FF17",
          "#18FF00", "#47FF01", "#7AFF02", "#ABFF03", "#DBFF00",
          "#FFF204", "#FFC201", "#FF9103", "#FF6101", "#FF2F01", "#FF0000")
        figure_breaks <- c(0,.05,.10,.14,.19,.24,.29,.33,.38,.43,.48,
          .52,.57,.62,.67,.71,.76,.81,.86,.90,.95,1)
        for (fewer in c(FALSE, TRUE)) {
          fname <- paste0(canonical, if (fewer) "_fewer_legend_labels" else "", ".png")
          png_dest <- file.path(dest, "maps", fname)
          tryCatch({
            grDevices::png(png_dest, width = 1200, height = 1200, res = 130)
            tryCatch({
              raster <- terra::rast(png_source)
              terra::plot(raster, col = figure_colors, breaks = figure_breaks,
                type = "interval", legend = FALSE, axes = TRUE, box = TRUE,
                main = "", smooth = FALSE, mar = c(5.1,4.1,4.1,7.1),
                maxcell = 400000)
              labs <- figure_breaks
              if (fewer) labs[seq.int(1, length(labs), by = 2)] <- NA_real_
              fields::image.plot(legend.only = TRUE, col = figure_colors,
                zlim = range(figure_breaks), breaks = figure_breaks,
                lab.breaks = labs, horizontal = FALSE,
                axis.args = list(cex.axis = 1))
              rm(raster)
            }, finally = grDevices::dev.off())
          }, error = function(e) {
            warning("Cannot create browser preview ", fname, ": ",
                    conditionMessage(e), call. = FALSE)
            if (file.exists(png_dest)) unlink(png_dest)
          })
        }
      }
      # Copy/link the source raster for accurate browser PNG previews. It can
      # be omitted if scientific GeoTIFFs were disabled for publication.
      if (isTRUE(include_geotiffs)) {
        source <- file.path(root_dir, paste0(src_prefix, ".tif"))
        target <- file.path(dest, "maps", paste0(canonical, ".tif"))
        if (file.exists(source) && !file.exists(target)) {
          linked <- if (.Platform$OS.type != "windows")
            suppressWarnings(tryCatch(isTRUE(file.link(source, target)),
                                       error = function(e) FALSE)) else FALSE
          if (!linked && !file.copy(source, target, overwrite = TRUE))
            warning("Could not include canonical GeoTIFF: ", basename(target), call. = FALSE)
        }
      }
    }
    writeLines(c(
      paste("Canonical map source:", selected_choice),
      "With spatial_cv, canonical predmaxavg figures are means of four spatial-fold models.",
      "Every fold uses the SAME pooled spatial-CV-selected FC/RM; fitted coefficients differ by training subset.",
      "With auto CV, canonical figures are conventional CV replicate means.",
      "When spatial ensembles are disabled, full-data maps may be selected instead."
    ), file.path(dest, "maps", "predmaxavg_MODEL_SOURCE.txt"))
  }
  map_table <- if (length(picked_maps)) do.call(rbind, picked_maps) else NULL
  summary$primary_map_source <- if (!is.null(map_table)) paste(unique(map_table$model_source), collapse = ",") else "no_maps_requested_or_available"
  summary$response_curve_source <- if (is_spatial) "spatial_fold_training_models" else "conventional_CV_training_models"
  write.csv(summary, file.path(dest, "maxentsummary.csv"), row.names = FALSE)
  write.csv(summary, file.path(results_directory, "maxentsummary.csv"), row.names = FALSE)
  write.csv(byfold, file.path(results_directory, "model_metrics_by_fold.csv"), row.names = FALSE)

  # The engine writes the FULL per-fold maxentResults.csv at results root.
  # Copy it unchanged into publication_outputs instead of replacing its
  # fold rows with a single curated summary. The one-row statistical summary
  # remains available separately as maxentsummary.csv.
  complete_result_file <- file.path(results_directory, "maxentResults.csv")
  if (!file.exists(complete_result_file))
    stop("Missing fold-by-fold maxentResults.csv: ", complete_result_file)
  if (!file.copy(complete_result_file, file.path(dest, "maxentResults.csv"),
                 overwrite = TRUE))
    stop("Could not copy fold-by-fold maxentResults.csv to publication outputs")
  writeLines(c(
    "Recommended publication files (only one model-map family selected).",
    paste("Model engine:", engine),
    paste("Validation source:", source_label),
    "AUCdiff = training AUC - spatially withheld AUC within each fold.",
    "FC/RM was selected using mean TRAINING delta AICc; test AUC never selected FC/RM.",
    "so mean CV test AUC and other fold metrics are NOT unbiased independent",
    "post-selection test-set performance of the final full-data model.",
    "CORR = Pearson correlation of 1 (occurrence) or 0 (sampled background) with withheld cloglog predictions.",
    "TSS = test sensitivity + sampled-background specificity - 1.",
    "Kappa = chance-corrected agreement classifying sampled backgrounds as nonpresence.",
    "Spatial-block thresholds maximize sensitivity plus background specificity in SPATIAL TRAINING data,",
    "then classify the withheld block with predicted cloglog > training threshold.",
    "The original script optimized the threshold on test data; this update avoids that leakage.",
    "Background points are NOT confirmed absences. Kappa and TSS depend on that sampling design.",
    "maxentResults.csv contains one row per validation fold plus a final mean row; maxentsummary.csv is the compact summary.",
    "In spatial_cv, settings are selected by lowest mean TRAINING delta AICc across folds;",
    "full-data AICc is an OPTIONAL supplementary diagnostic (off by default), NOT the final tuning criterion.",
    "The ensemble SD measures sensitivity to training data, not a confidence interval."
  ), file.path(dest, "METRIC_DEFINITIONS.txt"))

  # 4. Exactly one HTML summary and no duplicates of native model reports.
  links <- function(files) {
    files <- files[file.exists(file.path(dest, files))]
    if (!length(files)) return("<p>No files were generated for this category.</p>")
    paste0("<ul>", paste(vapply(files, function(f)
      paste0('<li><a href="', maxent_escape_html(utils::URLencode(f, reserved = FALSE)),
             '">', maxent_escape_html(f), '</a></li>'), character(1)), collapse = "\n"), "</ul>")
  }
  files <- list.files(dest, recursive = TRUE, full.names = FALSE, all.files = FALSE)
  files <- files[!dir.exists(file.path(dest, files))]
  figures <- files[grepl('^response_curve_figures/.*\\.tiff$', files)]
  map_files <- files[grepl('^maps/.*\\.(tiff|tif)$', files)]
  response_csv <- intersect(c("response_curve_prediction_points.csv", "response_curve_summary.csv",
                               "response_curve_reference_values.csv"), files)
  report <- c(
    '<!DOCTYPE html><html lang="en"><head><meta charset="UTF-8">',
    '<title>Maxent publication results</title>',
    '<style>body{font-family:Arial,Helvetica,sans-serif;line-height:1.45;max-width:1100px;margin:25px auto;padding:0 18px;color:#222}table{border-collapse:collapse;margin:10px 0 24px}td,th{border:1px solid #bbb;padding:7px 10px}th{background:#eee}code{background:#f0f0f0;padding:2px 4px}</style>',
    '</head><body><h1>Maxent: recommended publication results</h1>',
    paste0('<p><strong>Engine:</strong> ', maxent_escape_html(engine),
           ' &nbsp; <strong>Validation:</strong> ', maxent_escape_html(source_label), '</p>'),
    '<p>This folder contains only the selected outputs for the current settings. The conventional alternative maps, full-data model products, native model reports, and diagnostics remain in the parent results directory.</p>',
    '<h2>Validated performance</h2>', maxent_html_table(metrics),
    '<p>For spatial spatial validation, the threshold is selected by maximizing sensitivity plus background specificity using spatial TRAINING data, then applied unchanged to withheld locations. Kappa/TSS are presence-background analogues, not verified-absence statistics.</p>',
    '<h2>Analysis summary</h2>', maxent_html_table(summary),
    '<h2>Metrics and reproducibility data</h2>',
    links(c("metrics_table.csv", "metrics_summary.csv", "model_metrics_by_fold.csv",
            "maxentsummary.csv", "maxentResults.csv", "METRIC_DEFINITIONS.txt",
            "variable_importance_summary.csv")),
    '<h2>Recommended response curves</h2>',
    links(c(response_csv, figures)),
    '<p>Curve CSVs retain individual fold predictions on a shared predictor grid, mean/SD, and fixed covariate reference values. The tables retain the fold-level predictions and reference predictor values for independently recreating these figures.</p>',
    '<h2>Selected maps</h2>',
    if (!is.null(map_table)) maxent_html_table(map_table) else '<p>Maps disabled or not available.</p>',
    links(map_files),
    '<p><small>GeoTIFF (.tif) is georeferenced; publication TIFF (.tiff) is a plotted 600-dpi figure. Ensemble SD maps, if present, show cross-fold model disagreement rather than another prediction method.</small></p>',
    '</body></html>')
  writeLines(report, file.path(dest, "index.html"), useBytes = TRUE)
  # Replace the legacy download-list index with a browsable report. The
  # scientific CSV/TIFF outputs are unchanged; browser previews are PNG/HTML.
  source("maxent_publication_browser.R", local = TRUE)
  maxent_render_publication_browser(dest)
  say("Curated publication results: ", file.path(dest, "index.html"))
  invisible(dest)
}
