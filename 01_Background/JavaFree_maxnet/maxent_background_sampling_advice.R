# Final background-sampling status and actionable advice for both engines.
# Reads results on disk after model fitting, so R memory cleanup and restarting
# the publication-reporting scripts do not change the recorded sample counts.
maxent_background_sampling_end_report <- function(
    results_directory, validation_method = "auto",
    spatial_training_bg_target = NULL, spatial_test_bg_target = 2500,
    spatial_test_bg_method = "uniform") {
  summary_csv <- file.path(results_directory, "background_sampling_summary.csv")
  if (!file.exists(summary_csv)) {
    warning("Background sampling advice unavailable: missing ", summary_csv,
            call. = FALSE, immediate. = TRUE)
    return(invisible(NULL))
  }
  tab <- utils::read.csv(summary_csv, stringsAsFactors = FALSE)
  if (!all(c("parameter", "value") %in% names(tab))) {
    warning("Background sampling advice unavailable: invalid summary format.",
            call. = FALSE, immediate. = TRUE)
    return(invisible(NULL))
  }
  setting <- function(name, fallback = NA_character_) {
    i <- match(name, tab$parameter)
    if (is.na(i)) return(fallback)
    out <- as.character(tab$value[i])
    if (is.na(out) || !nzchar(out) || out == "NA") fallback else out
  }
  setting_number <- function(name) suppressWarnings(as.numeric(setting(name)))
  fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  expected <- setting_number("requested_background")
  obtained <- setting_number("sampled_background")
  method <- setting("sampling_method", "unknown")
  effective <- setting("effective_sampling_method", method)
  proposed <- setting_number("sampling_proposals")
  limit <- setting_number("proposal_limit")
  eligible <- setting_number("eligible_cells_excluding_occurrences")
  census <- identical(toupper(setting("eligible_cell_census_performed", "FALSE")), "TRUE")
  added <- setting_number("categorical_coverage_added")

  items <- character(0)
  advice <- character(0)
  if (is.finite(expected) && is.finite(obtained) && obtained < expected) {
    items <- c(items, paste0(
      "Main background sample: obtained ", fmt(obtained), " of ",
      fmt(expected), " requested unique cells (shortfall: ",
      fmt(expected - obtained), ")."))
    if (is.finite(added) && added > 0) {
      items <- c(items, paste0(fmt(added),
        " deliberately selected cells were added for categorical coverage; ",
        "the total above includes those additions."))
    }
    if (census && is.finite(eligible) && eligible < expected) {
      advice <- c(advice,
        paste0("The exact eligible-cell census found only ", fmt(eligible),
               " cells. The target cannot be reached without increasing the ",
               "valid raster/study-area domain or lowering background_target."))
    } else {
      if (is.finite(proposed) && is.finite(limit)) {
        advice <- c(advice,
          paste0("The sampler evaluated ", fmt(proposed), " proposals ",
                 "(maximum_sampling_proposals = ", fmt(limit), "). ",
                 "Try increasing maximum_sampling_proposals, though this ",
                 "cannot guarantee additional unique eligible cells."))
      } else {
        advice <- c(advice,
          "Consider increasing maximum_sampling_proposals if eligible cells ",
          "are still available; this is not guaranteed to fill the target.")
      }
      advice <- c(advice,
        "For an exact count of eligible cells, set ",
        "count_all_eligible_cells <- TRUE (slow raster scan).")
    }
    if (effective == "kde") {
      advice <- c(advice,
        "With KDE sampling, inspect whether the Gaussian bandwidth places ",
        "many proposals outside valid predictor cells or repeatedly selects ",
        "the same cells. If scientifically appropriate, adjust ",
        "kde_bandwidth_m (smaller OR larger, depending on why proposals fail).")
      advice <- c(advice,
        "Alternatively, background_sampling_method <- \"uniform\" can ",
        "sample more broadly, but this CHANGES the sampling-bias design; ",
        "do not switch methods solely to make the count reach its target.")
    } else if (effective == "uniform") {
      advice <- c(advice,
        "With uniform sampling, check extensive NA/masked predictor areas ",
        "and restrictions from study_area_file. Increasing the proposal ",
        "limit may help when valid cells are sparse.")
    } else if (effective == "fixed") {
      advice <- c(advice,
        "FIXED mode must retain exactly the supplied background cells. ",
        "Choose a separately prepared input file to change that sample.")
    }
    advice <- c(advice,
      "You may lower background_target if a smaller sample is scientifically ",
      "acceptable. Always report the actual sample size; a shortfall does ",
      "not by itself prove the predictor landscape is exhausted.")
  }

  # In spatial mode, compare ONLY separately targeted samples. In "full" mode,
  # the training backgrounds are geographic SUBSETS of the existing pooled
  # sample, not a fresh per-fold target; evaluation uses the entire pool.
  # Other modes may draw fresh fold-specific KDE and/or uniform test samples.
  folds_csv <- file.path(results_directory, "spatial_cv",
                         "fold_metrics.csv")
  if (identical(validation_method, "spatial_cv") && file.exists(folds_csv)) {
    folds <- utils::read.csv(folds_csv, stringsAsFactors = FALSE)
    if (all(c("fold_id", "n_train_bg", "n_test_bg") %in% names(folds))) {
      if (identical(effective, "kde") &&
          !identical(spatial_test_bg_method, "full")) {
        fold_target <- if (is.null(spatial_training_bg_target)) expected else
          suppressWarnings(as.numeric(spatial_training_bg_target))
        if (is.finite(fold_target)) {
          bad <- which(is.finite(folds$n_train_bg) & folds$n_train_bg < fold_target)
          if (length(bad)) {
            items <- c(items, paste0("Spatial-fold KDE TRAINING background shortfalls: ",
              paste(paste0("fold ", folds$fold_id[bad], " ",
                           folds$n_train_bg[bad], "/", fold_target), collapse = "; "), "."))
            advice <- c(advice,
              "For spatial spatial-fold KDE shortfalls, try increasing ",
              "spatial_bg_max_proposals; check training-only KDE bandwidths ",
              "and geographic exclusions. Do NOT use withheld occurrence ",
              "locations to improve the training KDE.")
          }
        }
      }
      if (identical(spatial_test_bg_method, "uniform")) {
        test_target <- suppressWarnings(as.numeric(spatial_test_bg_target))
        if (length(test_target) == 1 && is.finite(test_target)) {
          bad <- which(is.finite(folds$n_test_bg) & folds$n_test_bg < test_target)
          if (length(bad)) {
            items <- c(items, paste0("Spatial-fold UNIFORM TEST background shortfalls: ",
              paste(paste0("fold ", folds$fold_id[bad], " ",
                           folds$n_test_bg[bad], "/", test_target), collapse = "; "), "."))
            advice <- c(advice,
              "For spatial spatial-fold uniform test-background shortfalls, ",
              "try increasing spatial_test_bg_max_proposals and inspect ",
              "the valid cells inside each withheld geographic block. ",
              "Do not move test backgrounds outside their withheld block.")
          }
        }
      }
    }
  }
  report_file <- file.path(results_directory, "background_sampling_advice.txt")
  if (length(items)) {
    content <- c("BACKGROUND SAMPLING WARNING", "",
                 items, "", "Suggested checks and options:",
                 paste0(seq_along(advice), ". ", advice), "",
                 paste0("Sampling summary: ", summary_csv),
                 "This warning does not by itself invalidate completed models.")
    writeLines(content, report_file)
    warning(paste(content, collapse = "\n"), call. = FALSE,
            immediate. = TRUE)
  } else {
    content <- c("BACKGROUND SAMPLING CHECK: no target shortfall detected.",
      paste0("Main sample: ", fmt(obtained), " / ", fmt(expected),
             " (", method, ")."),
      "For spatial validation, separately targeted folds were checked when present.")
    writeLines(content, report_file)
    message(paste(content, collapse = "\n"))
  }
  invisible(list(file = report_file, shortfall_detected = length(items) > 0,
                 details = items))
}
