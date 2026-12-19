# =============================================================================
# FULL-DATA HABITAT METRICS ONLY (independent of univariate-curve fitting)
# =============================================================================
# This module does NOT fit any models and does NOT run cross-validation.
# It reuses the previously saved full-data maxnet model, its current raster,
# and the ORIGINAL retained occurrence / fixed-background SWD tables.
# A separate stage ensures range-size figures can be made even if the optional
# univariate-only curve generation stage cannot finish.
# =============================================================================

engine_dir <- Sys.getenv("MEGA_ENGINE_DIR", unset = getwd())
engine_dir <- normalizePath(engine_dir, winslash = "/", mustWork = TRUE)
results_dir <- file.path(engine_dir, "results")
full_dir <- file.path(results_dir, "maxent_final_model")

if (!requireNamespace("terra", quietly = TRUE))
  stop("Package 'terra' is needed for full-data habitat metrics")
if (!requireNamespace("maxnet", quietly = TRUE))
  stop("Package 'maxnet' is needed to predict from the saved full-data model")

helper_files <- c("maxnet_engine_helpers.R",
                  "maxent_spatial_classification_metrics.R",
                  "maxent_fold_range_metrics.R")
for (helper in helper_files) {
  source_path <- file.path(engine_dir, helper)
  if (!file.exists(source_path)) stop("Missing existing Maxent helper: ", source_path)
  source(source_path, local = FALSE)
}

sources <- c(
  model = file.path(full_dir, "maxent_full_data_model.rds"),
  raster = file.path(full_dir, "fullmodel_predmax.tif"),
  occurrence = file.path(results_dir, "occurrence_swd.csv"),
  background = file.path(results_dir, "background_swd.csv"),
  selected = file.path(results_dir, "selected_model.csv")
)
missing <- sources[!file.exists(sources)]
if (length(missing))
  stop("Cannot compute FULL-DATA habitat metrics. Missing saved input(s):\n",
       paste(missing, collapse = "\n"),
       "\nThe main model will NOT be rerun.")

metric_file <- file.path(full_dir, "full_data_range_size_metrics.csv")
threshold_file <- file.path(full_dir, "full_data_training_thresholds.csv")
cache_file <- file.path(full_dir, "megascript_habitat_input_signature.txt")
source_info <- file.info(sources)
signature <- c("full-data-habitat-metrics-v1",
               paste(normalizePath(sources, winslash = "/", mustWork = TRUE),
                     source_info$size, as.numeric(source_info$mtime), sep = "|"))
required_metric_names <- c("median_habitat_suitability",
                           "suitable_area_10pct_km2",
                           "suitable_area_max_sens_spec_km2")

valid_existing_metrics <- function() {
  if (!all(file.exists(c(metric_file, threshold_file, cache_file)))) return(FALSE)
  if (!identical(readLines(cache_file, warn = FALSE), signature)) return(FALSE)
  existing <- tryCatch(read.csv(metric_file, check.names = FALSE),
                       error = function(e) NULL)
  !is.null(existing) && nrow(existing) == 1L &&
    all(required_metric_names %in% names(existing)) &&
    all(is.finite(as.numeric(unlist(existing[1L, required_metric_names], use.names = FALSE))))
}

if (valid_existing_metrics() &&
    !identical(Sys.getenv("MEGA_FORCE_RECALC"), "1")) {
  message("Reusing completed FULL-DATA habitat metrics: ", metric_file)
} else {
  message("Computing FULL-DATA habitat metrics using saved model and raster: ", full_dir)
  model <- readRDS(sources[["model"]])
  occ <- read.csv(sources[["occurrence"]], check.names = FALSE,
                  stringsAsFactors = FALSE)
  bg <- read.csv(sources[["background"]], check.names = FALSE,
                 stringsAsFactors = FALSE)
  if (nrow(occ) < 1L || nrow(bg) < 1L)
    stop("Saved retained occurrence/background data are empty")
  predictors <- setdiff(intersect(names(occ), names(bg)),
                        c("longitude", "latitude"))
  if (!length(predictors)) stop("No common saved environmental predictors")
  for (v in intersect(names(model$levels), predictors)) {
    lev <- unique(c(as.character(occ[[v]]), as.character(bg[[v]])))
    occ[[v]] <- factor(as.character(occ[[v]]), levels = lev)
    bg[[v]] <- factor(as.character(bg[[v]]), levels = lev)
  }
  p_occ <- maxnet_predict_points(model, occ[, predictors, drop = FALSE],
                                 type = "cloglog")
  p_bg <- maxnet_predict_points(model, bg[, predictors, drop = FALSE],
                                type = "cloglog")
  if (!all(is.finite(p_occ)) || !all(is.finite(p_bg)))
    stop("Saved full-data model generated nonfinite training predictions")

  threshold_10 <- as.numeric(stats::quantile(p_occ, probs = 0.1,
                                            na.rm = FALSE, names = FALSE))
  threshold_max <- maxent_pb_threshold_training(p_occ, p_bg)
  selection <- read.csv(sources[["selected"]], stringsAsFactors = FALSE,
                        check.names = FALSE)
  if (nrow(selection) != 1L || !all(c("fc", "rm") %in% names(selection)))
    stop("Could not read selected feature class and regularization")
  fc <- as.character(selection$fc[1L])
  rm <- as.numeric(selection$rm[1L])

  thresholds <- data.frame(
    threshold_training_10pct = threshold_10,
    threshold_training_max_sensitivity_specificity = threshold_max$threshold,
    training_TSS_at_maxSSS = threshold_max$training_tss,
    rule_10pct = "predicted_cloglog >= threshold",
    rule_max_sensitivity_specificity = "predicted_cloglog > threshold",
    n_training_occurrences = nrow(occ),
    n_training_background = nrow(bg),
    selected_fc = fc, selected_rm = rm,
    stringsAsFactors = FALSE)

  metrics <- maxent_fold_range_metrics(
    prediction_raster = sources[["raster"]],
    training_10pct_threshold = threshold_10,
    training_max_sens_spec_threshold = threshold_max$threshold)
  metrics$selected_fc <- fc
  metrics$selected_rm <- rm
  metrics$model_source <- "full_data_refit_all_retained_occurrences"
  metrics$threshold_10pct <- threshold_10
  metrics$threshold_max_sens_spec <- threshold_max$threshold
  if (!all(is.finite(unlist(metrics[1L, required_metric_names]))))
    stop("Full-data habitat statistics were not all finite")

  write.csv(thresholds, threshold_file, row.names = FALSE)
  write.csv(metrics, metric_file, row.names = FALSE)
  writeLines(signature, cache_file)
  message("Created full-data range metrics: ", metric_file)
}
