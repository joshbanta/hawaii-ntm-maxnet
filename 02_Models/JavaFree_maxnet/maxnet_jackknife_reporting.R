# =============================================================================
# Publication-ready maxnet jackknife results (R only; no Java required).
# Fold models have been trained exclusively on each fold's training records.
# Training gain and test gain use the SAME training-background normalizer.
# Test AUC compares withheld presences with withheld sampled backgrounds.
# =============================================================================

# Attach jackknife values to the COMPLETE fold-level Maxent-compatible table.
# Rows species_<fold_id> contain that fold's measured value; the existing
# Species=mean row contains pooled mean/SD/n. Never collapse the validation
# folds or replace their metrics with repeated grand means.
maxnet_attach_jackknife_fold_rows <- function(complete, wide_fold, wide_mean) {
  if (!"Species" %in% names(complete))
    stop("maxentResults.csv is missing its Species column", call. = FALSE)
  labels <- as.character(complete$Species)
  mean_row <- which(labels == "mean")
  fold_rows <- grep("^species_[0-9]+$", labels)
  ids <- suppressWarnings(as.integer(sub("^species_", "", labels[fold_rows])))
  expected <- suppressWarnings(as.integer(wide_fold$fold_id))
  if (length(mean_row) != 1L ||
      length(fold_rows) != length(expected) ||
      length(c(fold_rows, mean_row)) != nrow(complete) ||
      anyNA(ids) || anyNA(expected) ||
      anyDuplicated(ids) || anyDuplicated(expected) ||
      !setequal(ids, expected)) {
    stop("maxentResults.csv rows do not match the jackknife fold IDs. ",
         "Expected one species_<fold_id> row per jackknife fold plus one ",
         "Species=mean row; refusing to overwrite validation results.",
         call. = FALSE)
  }
  # Rerunning this postprocessing step must not duplicate old columns.
  complete <- complete[, !grepl("^Jackknife ", names(complete)), drop = FALSE]
  index <- match(ids, expected)
  metrics <- grep("^Jackknife ", names(wide_fold), value = TRUE)
  if (!length(metrics)) stop("No per-fold jackknife metrics to export")
  for (nm in metrics) {
    avg <- paste0(nm, " mean")
    sd <- paste0(nm, " SD")
    n <- paste0(nm, " n folds")
    if (!all(c(avg, sd, n) %in% names(wide_mean)))
      stop("Missing jackknife summary columns for ", nm)
    # Bare metric: individual score on fold rows; average on mean row.
    complete[[nm]] <- rep(NA_real_, nrow(complete))
    complete[[nm]][fold_rows] <- as.numeric(wide_fold[[nm]][index])
    complete[[nm]][mean_row] <- as.numeric(wide_mean[[avg]][1])
    # Explicit summary columns appear only on the final mean row.
    complete[[avg]] <- rep(NA_real_, nrow(complete))
    complete[[avg]][mean_row] <- as.numeric(wide_mean[[avg]][1])
    complete[[sd]] <- rep(NA_real_, nrow(complete))
    complete[[sd]][mean_row] <- as.numeric(wide_mean[[sd]][1])
    complete[[n]] <- rep(NA_integer_, nrow(complete))
    complete[[n]][mean_row] <- as.integer(wide_mean[[n]][1])
  }
  complete
}

maxnet_export_jackknife_results <- function(results_directory,
                                           validation_method = "spatial_cv",
                                           update_publication = TRUE) {
  results_directory <- normalizePath(results_directory, winslash = "/", mustWork = TRUE)
  spatial <- identical(validation_method, "spatial_cv")
  if (!spatial && !identical(validation_method, "auto"))
    stop("Unknown validation method for maxnet jackknife: ", validation_method)
  source_directory <- file.path(results_directory,
                                if (spatial) "spatial_cv" else "maxnet_cv")
  directories <- list.dirs(source_directory, recursive = FALSE, full.names = TRUE)
  directories <- directories[grepl("^fold_[0-9]+$", basename(directories))]
  if (!length(directories)) stop("No jackknife folds found in ", source_directory)
  directories <- directories[order(as.integer(sub("^fold_", "", basename(directories))))]
  paths <- file.path(directories, "maxnet_jackknife_results.csv")
  # Never publish an incomplete jackknife figure or table.
  is_incomplete <- function(path) {
    if (!file.exists(path)) return(TRUE)
    d <- tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
    required <- c("variant", "variable", "training_gain", "test_gain",
                  "training_auc", "test_auc", "error")
    if (is.null(d) || !all(required %in% names(d))) return(TRUE)
    only <- d[d$variant == "only" & !is.na(d$variant), , drop = FALSE]
    if (!nrow(only)) return(TRUE)
    # An all-blank `error` CSV column can be parsed by read.csv() as NA.
    # NA does NOT mean a failed fit: trust the numeric completeness checks
    # below, and consider only non-empty, non-missing messages real errors.
    errors <- trimws(as.character(only$error))
    if (any(!is.na(errors) & nzchar(errors))) return(TRUE)
    needed <- c("training_gain", "training_auc")
    # Missing withheld-test values and scientifically unestimable categories
    # are allowed, but genuine model-fitting failures are never concealed.
    invalid <- !apply(is.finite(as.matrix(only[, needed,drop=FALSE])),1,all)
    if ("status" %in% names(only))
      invalid <- invalid & only$status != "unestimable_single_categorical_training_class"
    any(invalid)
  }
  stale <- vapply(paths, is_incomplete, logical(1))
  if (any(stale)) stop(
    "Incomplete jackknife data in ",
    paste(basename(directories[stale]), collapse = ", "),
    ". Check that the fold completed successfully before publication; ",
    "the main workflow will not silently publish missing jackknife values.",
    call. = FALSE)
  pieces <- lapply(paths, function(z) read.csv(z, stringsAsFactors = FALSE))
  raw <- do.call(rbind, pieces)
  required <- c("fold_id", "variant", "variable", "n_predictors",
                "training_gain", "test_gain", "training_auc", "test_auc")
  if (!all(required %in% names(raw)))
    stop("Jackknife tables are missing required columns: ",
         paste(setdiff(required, names(raw)), collapse = ", "))
  if (anyDuplicated(raw[,c("fold_id","variant","variable")]))
    stop("Duplicate jackknife fold/model combinations")
  if (nrow(raw) == 0) stop("No jackknife results found")
  # Verify the spatial-fold jackknife is COMPLETE before publishing summary rows.
  only_rows <- raw$variant == "only"
  if (!any(only_rows)) stop("No variable-only jackknife fits were found")
  required_jk <- c("training_gain","training_auc")
  not_estimable <- if ("status" %in% names(raw))
    raw$status == "unestimable_single_categorical_training_class" else rep(FALSE,nrow(raw))
  bad_rows <- which(only_rows & !not_estimable &
    !apply(is.finite(as.matrix(raw[,required_jk,drop=FALSE])),1,all))
  if (length(bad_rows)) stop(
    "Variable-only jackknife TRAINING scores are incomplete in folds: ",
    paste(unique(raw$fold_id[bad_rows]), collapse=", "),
    ". This is a model-fitting issue, not merely an unevaluable test category.")
  # Every fold must contain the same full-variable reference model; an
  # omitted full-model reference must never be hidden as a dashed-line chart.
  folds <- sort(unique(raw$fold_id))
  for (fold in folds) {
    present <- which(raw$fold_id == fold & raw$variant == "all" &
                     raw$variable == "(all)")
    if (length(present) != 1 ||
        any(!is.finite(as.numeric(unlist(raw[present, required_jk, drop = FALSE], use.names = FALSE))))) {
      stop("Full-model jackknife reference missing or incomplete in fold ", fold,
           ". Cannot publish training gain, test gain, and AUC charts.")
    }
  }
  # read.csv() can turn a column of entirely empty quoted strings into NA.
  # nzchar(NA) is TRUE by default, which previously produced a FALSE FAILURE
  # even after every jackknife fit and every score were successful.
  if ("error" %in% names(raw)) {
    errors <- trimws(as.character(raw$error[only_rows]))
    bad_messages <- !is.na(errors) & nzchar(errors)
    if (any(bad_messages)) {
      only_data <- raw[only_rows, , drop = FALSE]
      stop("Variable-only jackknife failures: ",
           paste(paste0("fold ", only_data$fold_id[bad_messages], ", ",
                        only_data$variable[bad_messages], ": ", errors[bad_messages]),
                 collapse = "; "))
    }
  }
  raw$fold_id <- as.integer(raw$fold_id)
  raw$variant <- as.character(raw$variant)
  raw$variable <- as.character(raw$variable)
  metrics <- c("training_gain", "test_gain", "training_auc", "test_auc")
  keys <- unique(raw[c("variant","variable")])
  # Keep the familiar native Maxent ordering: all predictors, individual-only,
  # and predictors omitted. No test scores are imputed if a model fails.
  keys$sort_order <- match(keys$variant, c("all","only","without"))
  keys <- keys[order(keys$sort_order, keys$variable), c("variant","variable"), drop = FALSE]
  stats <- function(x) {
    x <- as.numeric(x)
    x <- x[is.finite(x)]
    c(mean = if (length(x)) mean(x) else NA_real_,
      sd = if (length(x) > 1) stats::sd(x) else NA_real_,
      n = length(x))
  }
  summary_rows <- list()
  for (i in seq_len(nrow(keys))) {
    sel <- raw$variant == keys$variant[i] & raw$variable == keys$variable[i]
    for (metric in metrics) {
      st <- stats(raw[[metric]][sel])
      summary_rows[[length(summary_rows)+1]] <- data.frame(
        variant = keys$variant[i], variable = keys$variable[i],
        metric = metric, mean = unname(st["mean"]),
        sd = unname(st["sd"]), n_folds = as.integer(st["n"]),
        validation_method = validation_method, stringsAsFactors = FALSE)
    }
  }
  summarized <- do.call(rbind, summary_rows)
  write.csv(raw, file.path(results_directory, "maxnet_jackknife_by_fold.csv"), row.names = FALSE)
  write.csv(summarized, file.path(results_directory, "maxnet_jackknife_summary.csv"), row.names = FALSE)

  # Keep BOTH the original replicate rows and the final mean row in
  # maxentResults.csv. The complete jackknife-by-fold data and summary are
  # additionally exported as separate audit-friendly tables.
  stem <- function(variant, variable, metric) {
    name <- if (identical(variant, "all")) "all predictors" else
      paste(if (variant == "only") "variable only" else "variable omitted", variable)
    paste("Jackknife", metric, "-", name)
  }
  spread <- function(d, aggregate = FALSE) {
    if (aggregate) {
      wide <- data.frame(Species = "species", check.names = FALSE)
      for (i in seq_len(nrow(summarized))) {
        r <- summarized[i,]
        key <- stem(r$variant, r$variable, r$metric)
        wide[[paste0(key, " mean")]] <- r$mean
        wide[[paste0(key, " SD")]] <- r$sd
        wide[[paste0(key, " n folds")]] <- r$n_folds
      }
      wide
    } else {
      fold_ids <- sort(unique(raw$fold_id))
      wide <- data.frame(Species = rep("species", length(fold_ids)),
                         fold_id = fold_ids, stringsAsFactors = FALSE)
      for (i in seq_len(nrow(keys))) for (metric in metrics) {
        col <- stem(keys$variant[i], keys$variable[i], metric)
        wide[[col]] <- vapply(fold_ids, function(f) {
          sel <- raw$fold_id == f & raw$variant == keys$variant[i] &
                 raw$variable == keys$variable[i]
          if (sum(sel) == 1) as.numeric(raw[[metric]][sel]) else NA_real_
        }, numeric(1))
      }
      wide
    }
  }
  wide_mean <- spread(raw, aggregate = TRUE)
  wide_fold <- spread(raw, aggregate = FALSE)
  fold_metrics_file <- file.path(results_directory, "model_metrics_by_fold.csv")
  if (file.exists(fold_metrics_file)) {
    fold_metrics <- read.csv(fold_metrics_file, stringsAsFactors = FALSE,
                             check.names = FALSE)
    if ("fold_id" %in% names(fold_metrics)) {
      i <- match(wide_fold$fold_id, as.integer(fold_metrics$fold_id))
      additional <- setdiff(names(fold_metrics), c("fold_id", "Species"))
      if (length(additional)) wide_fold <- cbind(wide_fold,
                                                fold_metrics[i, additional, drop = FALSE])
    }
  }
  write.csv(wide_fold, file.path(results_directory, "maxentResults_by_fold.csv"), row.names = FALSE, na = "")
  native_path <- file.path(results_directory, "maxentResults.csv")
  if (!file.exists(native_path))
    stop("Missing fold-level maxentResults.csv: ", native_path,
         ". Generate the fold results before adding jackknife columns.")
  complete <- read.csv(native_path, stringsAsFactors = FALSE, check.names = FALSE)
  complete <- maxnet_attach_jackknife_fold_rows(complete, wide_fold, wide_mean)
  write.csv(complete, native_path, row.names = FALSE, na = "")

  definition_file <- file.path(results_directory, "maxentResults_column_definitions.csv")
  if (file.exists(definition_file)) {
    defs <- read.csv(definition_file, stringsAsFactors = FALSE)
    defs <- defs[!grepl("^Jackknife ", defs$column), , drop = FALSE]
    added <- grep("^Jackknife ", names(complete), value = TRUE)
    extra <- data.frame(
      column = added,
      definition = vapply(added, function(nm) {
        if (grepl(" n folds$", nm))
          "Number of folds with a finite jackknife score; populated in the final mean row only."
        else if (grepl(" SD$", nm))
          "Standard deviation across validation folds; populated in the final mean row only."
        else if (grepl(" mean$", nm))
          "Mean jackknife score across validation folds; populated in the final mean row only."
        else
          "Jackknife score from this fold's fitted training model; the final mean row contains its across-fold mean. Test scores use withheld occurrences and configured evaluation backgrounds."
      }, character(1)),
      stringsAsFactors = FALSE)
    write.csv(rbind(defs, extra), definition_file, row.names = FALSE)
  }

  if (isTRUE(update_publication)) {
    dest <- file.path(results_directory, "publication_outputs")
    if (!dir.exists(dest)) stop("Publication folder missing: ", dest)
    write.csv(raw, file.path(dest, "jackknife_results_by_fold.csv"), row.names = FALSE)
    write.csv(summarized, file.path(dest, "jackknife_summary.csv"), row.names = FALSE)
    write.csv(wide_fold, file.path(dest, "maxentResults_by_fold.csv"), row.names = FALSE, na = "")
    # Copy the exact ROOT table, including its fold rows, into publication.
    # Never independently reconstruct or collapse publication maxentResults.
    publication_results <- file.path(dest, "maxentResults.csv")
    if (!file.copy(native_path, publication_results, overwrite = TRUE))
      stop("Could not update publication maxentResults.csv: ", publication_results)
    figures <- maxnet_plot_jackknife_summary(summarized, dest)
    # Render updated figures AND statistics directly into the browser index.
    # Never link users to the TIFF as a viewable image: browsers download TIFF.
    source("maxent_publication_browser.R", local = TRUE)
    maxent_render_publication_browser(dest)
    definitions <- file.path(dest, "METRIC_DEFINITIONS.txt")
    write(c("", "maxnet jackknife: all/variable-only/variable-omitted refits within each validation fold.",
      "Training gain = mean(link on training presences) - logmeanexp(link on training background).",
      "Test gain = mean(link on withheld presences) - SAME training-background logmeanexp.",
      "Test AUC is withheld presence-versus-background discrimination (not true-absence AUC).",
      "maxentResults.csv retains one row per validation fold plus a final mean row.",
      "Jackknife scores are per fold; mean, SD and n-fold summary columns are present",
      "on the final mean row. maxentResults_by_fold.csv is an additional detailed audit table."),
      file = definitions, append = TRUE)
  }
  invisible(native_path)
}

# Traditional-style horizontal jackknife figures: fold-averaged bars
# without SD whiskers. The companion CSV retains mean, SD and n_folds.
# Each panel presents model subsets trained on the SPATIAL TRAINING records;
# test statistics are evaluated on the corresponding withheld spatial block.
maxnet_plot_jackknife_summary <- function(summarized, dest) {
  variables <- sort(unique(as.character(
    summarized$variable[summarized$variant == "only"])))
  if (!length(variables)) return(character(0))
  outputs <- character(0)
  for (metric in c("training_gain", "test_gain", "test_auc")) {
    slice <- summarized[summarized$metric == metric, , drop = FALSE]
    lookup <- function(variant, variable, column = "mean") {
      sel <- !is.na(slice$variant) & !is.na(slice$variable) &
        slice$variant == variant & slice$variable == variable
      if (sum(sel) != 1) return(NA_real_)
      as.numeric(slice[[column]][which(sel)])
    }
    full_mean <- lookup("all", "(all)")
    full_n <- lookup("all", "(all)", "n_folds")
    if (!is.finite(full_mean) || !is.finite(full_n) || full_n < 1)
      stop("Cannot make jackknife ", metric,
           " figure: missing 'all predictors' reference model. Check ",
           "maxnet_jackknife_summary.csv. No substitute value is used.")

    only <- vapply(variables, function(v) lookup("only", v), numeric(1))
    without <- vapply(variables, function(v) lookup("without", v), numeric(1))
    # With a single available predictor, a zero-predictor "without" fit is
    # undefined; the only and full-model comparisons are still meaningful.
    bad <- which(!is.finite(only) | (length(variables) > 1 & !is.finite(without)))
    # Some categories have no withheld observations in a fold. Such scores
    # remain NA and are simply not drawn; CSV includes their valid n_folds.
    if (length(bad)) warning("Jackknife ", metric, ": unavailable results for ",
                              paste(variables[bad],collapse=", "),call.=FALSE)
    n <- length(variables)
    values <- c(only, without, full_mean)
    finite <- c(0, values)
    xr <- range(finite[is.finite(finite)])
    pad <- max(diff(xr) * 0.08, if (identical(metric, "test_auc")) 0.02 else 0.01)
    xr <- xr + c(-pad, pad)
    if (diff(xr) == 0) xr <- xr + c(-0.05, 0.05)
    metric_label <- switch(metric,
      training_gain = "Training gain",
      test_gain = "Independently withheld test gain",
      test_auc = "Independently withheld test AUC")
    draw <- function() {
      op <- par(mar = c(5, max(8, min(13, max(nchar(variables)) * 0.67 + 3)),
                         4, 2), xpd = FALSE)
      on.exit(par(op), add = TRUE)
      plot(NA_real_, NA_real_, xlim = xr, ylim = c(n + 1.7, 0.3),
           xlab = metric_label, ylab = "", yaxt = "n", type = "n",
           main = paste("Spatial-fold jackknife:", metric_label))
      axis(2, at = c(seq_len(n), n + 1), labels = c(variables, "ALL PREDICTORS"),
           las = 1, cex.axis = 0.85, tick = FALSE)
      abline(v = 0, col = "gray60")
      if (metric == "test_auc") abline(v = 0.5, lty = 3, col = "gray70")
      # Each bar is the across-fold MEAN only. There are deliberately no
      # uncertainty whiskers, to match the familiar Java Maxent presentation.
      # Fold-level values and SD remain available in jackknife_summary.csv.
      plot_bar <- function(y, value, fill) {
        rect(min(0, value), y - 0.17, max(0, value), y + 0.17,
             col = fill, border = "gray30")
      }
      for (i in seq_len(n)) {
        if (is.finite(only[i])) plot_bar(i - 0.19, only[i], "#4B8DC5")
        if (is.finite(without[i]))
          plot_bar(i + 0.19, without[i], "#77AA79")
      }
      abline(h = n + 0.5, col = "gray70")
      if (is.finite(full_mean)) plot_bar(n + 1, full_mean, "#D66B66")
      # Do not cover the full-model bar with a legend (as the earlier plot did).
      mtext("Blue: variable only     Green: variable omitted     Red: ALL PREDICTORS     Bars: fold means",
            side = 3, line = 0.25, cex = 0.72)
      # Print the full-model mean explicitly for easy identification.
      usr <- par("usr")
      if (is.finite(full_mean)) text(x = full_mean, y = n + 1 - 0.29,
           labels = paste0("Full model: ", formatC(full_mean, format = "f", digits = 4),
                           " (n=", as.integer(full_n), ")"),
           pos = if (full_mean > mean(xr)) 2 else 4, cex = 0.78, xpd = NA)
    }
    tiff_file <- file.path(dest, paste0("jackknife_", metric, ".tiff"))
    png_file <- file.path(dest, paste0("jackknife_", metric, ".png"))
    tiff_args <- list(filename = tiff_file, width = 12, height = 8,
                      units = "in", res = 600)
    if (!identical(Sys.info()[["sysname"]], "Darwin"))
      tiff_args$compression <- "lzw"
    draw_on_device <- function(device, filename) {
      ok <- tryCatch({
        device()
        tryCatch(draw(), finally = grDevices::dev.off())
        TRUE
      }, error = function(e) {
        warning("Jackknife figure could not be drawn: ", filename, ": ",
                conditionMessage(e), call. = FALSE)
        FALSE
      })
      if (!ok && file.exists(filename)) unlink(filename)
      ok
    }
    ok_tiff <- draw_on_device(function() do.call(grDevices::tiff, tiff_args), tiff_file)
    ok_png <- draw_on_device(function() grDevices::png(
      filename = png_file, width = 1500, height = 1000, res = 125), png_file)
    if (ok_tiff) outputs <- c(outputs, tiff_file)
    if (ok_png) outputs <- c(outputs, png_file)
  }
  outputs
}
