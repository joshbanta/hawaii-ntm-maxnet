# Identify non-estimable predictors using TRAINING observations only.
# Applies to both continuous (constant/zero-range) and categorical (one-class)
# variables. No records or background points are removed or resampled.
maxent_screen_fold_predictors <- function(occ_train, bg_train,
                                           predictor_names,
                                           categorical_variables = character(0),
                                           fold_label = "training fold",
                                           audit_file = NULL) {
  predictor_names <- as.character(predictor_names)
  if (!length(predictor_names) || anyDuplicated(predictor_names))
    stop("Invalid fold predictor names")
  if (!all(predictor_names %in% names(occ_train)) ||
      !all(predictor_names %in% names(bg_train)))
    stop("Fold training tables do not have the same requested predictors")
  if (!all(categorical_variables %in% predictor_names))
    stop("Categorical predictor missing from fold predictor names")
  audit <- lapply(predictor_names, function(v) {
    categorical <- v %in% categorical_variables
    a <- occ_train[[v]]
    b <- bg_train[[v]]
    if (categorical) {
      # Factor levels not represented in training do not create a contrast.
      values <- unique(c(as.character(a), as.character(b)))
      values <- values[!is.na(values)]
      distinct <- length(values)
      if (!distinct) stop("No valid training categories for ", v,
                          " in ", fold_label)
    } else {
      if (!is.numeric(a) || !is.numeric(b))
        stop("Continuous predictor ", v, " must be numeric in ", fold_label)
      values <- c(a, b)
      if (!length(values) || any(!is.finite(values)))
        stop("Missing/nonfinite training values in predictor ", v,
             " in ", fold_label, "; investigate raster extraction")
      # Constant predictors have zero range; do not construct hinge features.
      distinct <- if (min(values) == max(values)) 1L else 2L
    }
    data.frame(predictor=v,
               type=if (categorical) "categorical" else "continuous",
               training_values_distinct=as.integer(distinct),
               status=if (distinct < 2L) "omitted_constant_training" else "included",
               stringsAsFactors=FALSE)
  })
  audit <- do.call(rbind, audit)
  excluded <- audit$predictor[audit$status != "included"]
  retained <- predictor_names[!predictor_names %in% excluded]
  if (!length(retained))
    stop("No estimable predictors remain in ", fold_label,
         "; all predictors are constant in the training data")
  if (!is.null(audit_file)) {
    dir.create(dirname(audit_file), recursive=TRUE, showWarnings=FALSE)
    utils::write.csv(audit, audit_file, row.names=FALSE)
  }
  if (length(excluded))
    warning(fold_label, ": omitting predictor(s) constant in TRAINING data: ",
            paste(excluded, collapse=", "), ". Other folds and full-data fits ",
            "retain these predictors when they vary.", call.=FALSE)
  list(predictors=retained,
       categoricals=intersect(categorical_variables, retained),
       omitted=excluded,
       omitted_categorical=intersect(excluded,categorical_variables),
       omitted_continuous=setdiff(excluded,categorical_variables),
       audit=audit)
}
