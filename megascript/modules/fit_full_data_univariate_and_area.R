# =============================================================================
# ADD FULL-DATA PREDICTOR-ONLY RESPONSES AND FULL-DATA SUITABLE HABITAT METRICS
# This script fits ONE-PREDICTOR maxnet models with ALL retained occurrences and
# the SAME full-data fixed background pool. It DOES NOT average validation folds.
# Uses the original maxnet_fit()/maxnet_predict_points() and area-metric helpers.
# It does NOT change or refit the saved multivariable full-data model.
# =============================================================================

engine_dir <- Sys.getenv("MEGA_ENGINE_DIR", unset = getwd())
engine_dir <- normalizePath(engine_dir, winslash = "/", mustWork = TRUE)
results_dir <- file.path(engine_dir, "results")
full_dir <- file.path(results_dir, "maxent_final_model")

for (pkg in c("terra", "maxnet")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Required R package is missing: ", pkg)
}
for (helper in c("maxnet_engine_helpers.R", "maxent_publication_helpers.R",
                 "maxent_spatial_classification_metrics.R",
                 "maxent_fold_range_metrics.R")) {
  src <- file.path(engine_dir, helper)
  if (!file.exists(src)) stop("Missing workflow helper: ", src)
  source(src, local = FALSE)
}

required <- c(file.path(full_dir, "maxent_full_data_model.rds"),
              file.path(full_dir, "fullmodel_predmax.tif"),
              file.path(results_dir, "selected_model.csv"),
              file.path(results_dir, "occurrence_swd.csv"),
              file.path(results_dir, "background_swd.csv"))
not_found <- required[!file.exists(required)]
if (length(not_found)) stop("Missing final FULL-DATA model inputs:\n",
                             paste(not_found, collapse = "\n"))

selection <- utils::read.csv(file.path(results_dir, "selected_model.csv"),
                            stringsAsFactors = FALSE, check.names = FALSE)
if (!nrow(selection) || !all(c("fc", "rm") %in% names(selection)))
  stop("Selected FC/RM settings not found in selected_model.csv")
selected_fc <- as.character(selection$fc[1L])
selected_rm <- as.numeric(selection$rm[1L])
if (!nzchar(selected_fc) || !is.finite(selected_rm))
  stop("Selected model FC or RM is invalid")

occ <- utils::read.csv(file.path(results_dir, "occurrence_swd.csv"),
                       stringsAsFactors = FALSE, check.names = FALSE)
bg <- utils::read.csv(file.path(results_dir, "background_swd.csv"),
                      stringsAsFactors = FALSE, check.names = FALSE)
if (!nrow(occ) || !nrow(bg)) stop("No retained presences/backgrounds")
vars <- setdiff(intersect(names(occ), names(bg)), c("longitude", "latitude"))
if (!length(vars)) stop("Cannot identify the original raster predictor columns")
if (anyNA(occ[, vars, drop = FALSE]) || anyNA(bg[, vars, drop = FALSE]))
  stop("The saved SWD predictor tables contain missing values")

# Hawaii example has zero categorical variables. To support a later categorical
# run without silently reinterpreting numeric codes as continuous, recover the
# categorical names from the saved full model's fitted factor levels, if any.
full_model <- readRDS(file.path(full_dir, "maxent_full_data_model.rds"))
factor_variables <- names(Filter(function(z) !is.null(z) && length(z) > 0L,
                                 full_model$levels))
for (v in intersect(factor_variables, vars)) {
  lev <- unique(c(as.character(occ[[v]]), as.character(bg[[v]])))
  occ[[v]] <- factor(as.character(occ[[v]]), levels = lev)
  bg[[v]] <- factor(as.character(bg[[v]]), levels = lev)
}

# -----------------------------------------------------------------------------
# Avoid repeating new single-predictor fits on every paper-figure rebuild.
# Cache invalidates if an existing final model/raster/input changes.
cache_marker <- file.path(full_dir, 'megascript_derived_input_signature.txt')
derived_files <- file.path(full_dir, c(
  'univariate_response_curve_prediction_points.csv',
  'univariate_full_data_model_manifest.csv',
  'full_data_training_thresholds.csv',
  'full_data_range_size_metrics.csv'))
source_info <- file.info(required)
source_signature <- c('megascript-derivatives-v2',
  paste(normalizePath(required, winslash='/', mustWork=TRUE),
        source_info$size, as.numeric(source_info$mtime), sep='|'))
force_recalc <- identical(Sys.getenv('MEGA_FORCE_RECALC'), '1')
if (!force_recalc && file.exists(cache_marker) &&
    all(file.exists(derived_files)) &&
    identical(readLines(cache_marker, warn=FALSE), source_signature)) {
  message('Reusing existing full-data univariate curves and habitat metrics (inputs unchanged).')
  quit(save='no', status=0)
}

# A. FIT FULL-DATA UNIVARIATE (predictor-only) MODELS
# -----------------------------------------------------------------------------
# The helper fits individual single-predictor models with the SAME selected FC
# and RM as the multivariable full-data model. These are NOT slices of that fit.
univ_file <- file.path(full_dir, "univariate_response_curve_prediction_points.csv")
cat("Fitting full-data UNIVARIATE models for ", length(vars), " predictors ...\n", sep = "")
training <- rbind(occ[, vars, drop = FALSE], bg[, vars, drop = FALSE])
labels <- c(rep(1, nrow(occ)), rep(0, nrow(bg)))
n_fitted <- maxent_fit_univariate_response_data(
  training = training, labels = labels, fold_id = 0L,
  reference_occ = occ[, vars, drop = FALSE],
  reference_bg = bg[, vars, drop = FALSE],
  output_dir = full_dir, selected_fc = selected_fc,
  selected_rm = selected_rm, grid_points = 101L
)
if (!file.exists(univ_file) || n_fitted < 1L)
  stop("No full-data univariate response curves were produced: ", univ_file)
curves <- utils::read.csv(univ_file, stringsAsFactors = FALSE)
if (!all(c("predictor", "predictor_value", "predicted_cloglog") %in% names(curves)))
  stop("Unexpected format for full-data predictor-only curves: ", univ_file)
if (!identical(sort(unique(curves$predictor)), sort(vars))) {
  missing <- setdiff(vars, curves$predictor)
  warning("These predictors have no successfully fitted univariate curve: ",
          paste(missing, collapse = ", "), call. = FALSE)
}
metadata <- data.frame(
  predictor = unique(curves$predictor),
  fit = "one_predictor_full_data_model",
  background = "saved_full_data_background_swd",
  validation = "not_cv_fold_average",
  selected_fc = selected_fc, selected_rm = selected_rm,
  n_occ = nrow(occ), n_bg = nrow(bg), stringsAsFactors = FALSE
)
utils::write.csv(metadata, file.path(full_dir, "univariate_full_data_model_manifest.csv"),
                 row.names = FALSE)

# -----------------------------------------------------------------------------
# B. CALCULATE FULL-DATA 10TH-PERCENTILE AND MAXSSS THRESHOLDS
# -----------------------------------------------------------------------------
# Exactly match original fold threshold conventions:
#   10% presence: score >= training occurrence 10th percentile;
#   maxSSS: score > the full-data training optimum threshold.
# Background is presence-background, not verified absence.
# Pass all saved predictors so categorical fields are also available if needed.
# The fitted model selects the features it uses internally.
occ_predictions <- maxnet_predict_points(full_model, occ[, vars, drop = FALSE],
                                        type = 'cloglog')
bg_predictions <- maxnet_predict_points(full_model, bg[, vars, drop = FALSE],
                                       type = 'cloglog')
if (any(!is.finite(occ_predictions)) || any(!is.finite(bg_predictions)))
  stop("Nonfinite full-data training predictions; refusing to calculate thresholds")
threshold_10pct <- as.numeric(stats::quantile(occ_predictions, probs = 0.1,
                                            na.rm = FALSE, names = FALSE))
threshold_msss <- maxent_pb_threshold_training(occ_predictions, bg_predictions)
threshold_record <- data.frame(
  threshold_training_10pct = threshold_10pct,
  threshold_training_max_sensitivity_specificity = threshold_msss$threshold,
  training_TSS_at_maxSSS = threshold_msss$training_tss,
  rule_10pct = "predicted_cloglog >= threshold",
  rule_max_sensitivity_specificity = "predicted_cloglog > threshold",
  n_training_occurrences = nrow(occ),
  n_training_background = nrow(bg),
  selected_fc = selected_fc, selected_rm = selected_rm,
  stringsAsFactors = FALSE
)
utils::write.csv(threshold_record,
                 file.path(full_dir, "full_data_training_thresholds.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# C. SUM FULL-DATA GEOGRAPHIC AREA AND THE EXACT RASTER MEDIAN
# -----------------------------------------------------------------------------
metric_record <- maxent_fold_range_metrics(
  prediction_raster = file.path(full_dir, "fullmodel_predmax.tif"),
  training_10pct_threshold = threshold_10pct,
  training_max_sens_spec_threshold = threshold_msss$threshold
)
metric_record$selected_fc <- selected_fc
metric_record$selected_rm <- selected_rm
metric_record$model_source <- "full_data_refit_all_retained_occurrences"
metric_record$threshold_10pct <- threshold_10pct
metric_record$threshold_max_sens_spec <- threshold_msss$threshold
utils::write.csv(metric_record, file.path(full_dir, "full_data_range_size_metrics.csv"),
                 row.names = FALSE)
cat("Saved:\n  ", univ_file,
    "\n  ", file.path(full_dir, "full_data_training_thresholds.csv"),
    "\n  ", file.path(full_dir, "full_data_range_size_metrics.csv"), "\n", sep = "")

# Cache only fully successful derived results, never partial outputs.
writeLines(source_signature, cache_marker)
