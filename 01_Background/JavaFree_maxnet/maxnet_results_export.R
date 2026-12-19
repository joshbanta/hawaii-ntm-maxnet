# Results table in a recognizable Maxent layout, produced by maxnet (no Java).
# Where a native Maxent.jar statistic is not mathematically equivalent, retain
# the heading with NA rather than inventing a value. Extra columns identify the
# fitting engine and independently withheld validation source.

maxnet_write_results <- function(results_directory, selected_fc, selected_rm,
                                 training_aicc, column_template = NULL,
                                 validation_method = "spatial_cv") {
  nest_file <- file.path(results_directory,"spatial_cv","fold_metrics.csv")
  conventional_file <- file.path(results_directory,"metrics_table.csv")
  spatial <- identical(validation_method,"spatial_cv")
  if (spatial && !file.exists(nest_file)) stop("Spatial metrics missing: ", nest_file)
  if (spatial) {
    d <- read.csv(nest_file, stringsAsFactors=FALSE)
    auc_tr <- d$auc_train; auc_te <- d$auc_test
    om <- d$omission_test_10pct
    k <- nrow(d)
    n_train <- d$n_train_occ; n_test <- d$n_test_occ
    source <- "spatial_spatial_block_independent_fold_test"
  } else {
    d <- read.csv(conventional_file, stringsAsFactors=FALSE)
    d <- d[as.character(d$fold)!="mean",,drop=FALSE]
    auc_tr <- d$auc.train; auc_te <- d$auc.test
    om <- rep(NA_real_,nrow(d))
    n_train <- n_test <- rep(NA_real_,nrow(d))
    k <- nrow(d)
    source <- "conventional_maxnet_cv_nonspatial"
  }
  mean_safe <- function(z) if(any(is.finite(z))) mean(z[is.finite(z)]) else NA_real_
  sd_safe <- function(z) if(sum(is.finite(z))>1) stats::sd(z[is.finite(z)]) else NA_real_
  tab <- data.frame(
    Species = "species",
    `# Training samples` = mean_safe(n_train),
    `# Test samples` = mean_safe(n_test),
    `Training AUC` = mean_safe(auc_tr),
    `Test AUC` = mean_safe(auc_te),
    `AUC Standard Deviation` = sd_safe(auc_tr),
    `Test AUC Standard Deviation` = sd_safe(auc_te),
    `10 percentile training presence test omission` = mean_safe(om),
    `Regularized training gain` = NA_real_,
    `Unregularized training gain` = NA_real_,
    `Test gain` = NA_real_,
    `Entropy` = NA_real_,
    `Iterations` = NA_real_,
    `Training omission rate` = NA_real_,
    `Test omission rate` = mean_safe(om),
    `Fractional predicted area` = NA_real_,
    `Minimum training presence cloglog threshold` = NA_real_,
    `10 percentile training presence cloglog threshold` = NA_real_,
    `Equal training sensitivity and specificity cloglog threshold` = NA_real_,
    `Maximum training sensitivity plus specificity cloglog threshold` = NA_real_,
    `Equal test sensitivity and specificity cloglog threshold` = NA_real_,
    `Maximum test sensitivity plus specificity cloglog threshold` = NA_real_,
    `Validation source` = source,
    `Model engine` = "maxnet",
    `Number of validation folds` = k,
    `Selected feature classes` = selected_fc,
    `Selected regularization multiplier` = selected_rm,
    `Full landscape AICc (all data; not validation)` = training_aicc,
    check.names = FALSE)
  if (spatial) {
    spatial_dir <- file.path(results_directory,"spatial_cv")
    importance_paths <- file.path(spatial_dir,paste0("fold_",d$fold_id),"fold_variable_importance.csv")
    importance_paths <- importance_paths[file.exists(importance_paths)]
    if (length(importance_paths)) {
      raw <- do.call(rbind,lapply(importance_paths,function(z) read.csv(z,stringsAsFactors=FALSE)))
      raw <- raw[raw$measure=="permutation_auc_decrease",,drop=FALSE]
      for (v in unique(raw$predictor)) {
        z <- as.numeric(raw$value[raw$predictor==v])
        tab[[paste0(v," permutation AUC decrease")]] <- mean_safe(z)
        tab[[paste0(v," contribution")]] <- NA_real_
      }
    }
  }
  full_model_path <- file.path(results_directory,"maxent_final_model","maxent_full_data_model.rds")
  if (file.exists(full_model_path)) {
    model <- readRDS(full_model_path)
    if (!is.null(model$entropy)) tab[["Entropy"]] <- as.numeric(model$entropy)
    rm(model)
  }
  if (spatial && "training_10pct_threshold" %in% names(d)) {
    tab[["10 percentile training presence cloglog threshold"]] <-
      mean_safe(as.numeric(d$training_10pct_threshold))
  }
  if (!is.null(column_template)) {
    if (!file.exists(column_template)) stop("maxnet_results_header_file not found: ",column_template)
    template <- names(read.csv(column_template,nrows=0,check.names=FALSE))
    # Put native headings first, then available calculated fields. Extra native
    # fields not available through maxnet are NA with an explicit definition.
    for (nm in setdiff(template,names(tab))) tab[[nm]] <- NA
    tab <- tab[,c(template,setdiff(names(tab),template)),drop=FALSE]
  }
  dest <- file.path(results_directory,"maxentResults.csv")
  write.csv(tab,dest,row.names=FALSE,na="")
  meanings <- vapply(names(tab),function(nm) {
    if (nm %in% c("Training AUC","Test AUC","AUC Standard Deviation",
                  "Test AUC Standard Deviation","Test omission rate",
                  "10 percentile training presence test omission")) {
      paste("Calculated from",source,"using presence-vs-background discrimination;",
            "test omission uses training 10th-percentile threshold")
    } else if (nm=="Model engine") "maxnet (R implementation); no Java"
    else if (grepl("permutation AUC decrease",nm,fixed=TRUE)) "Held-out AUC before minus after predictor permutation; may be negative"
    else if (nm=="Entropy") "maxnet fitted background-model entropy; not native Java model entropy"
    else if (nm=="Full landscape AICc (all data; not validation)") "Training AICc using all valid environmental cells"
    else if (all(is.na(tab[[nm]]))) "Unavailable or not equivalent to a native Maxent.jar diagnostic; blank"
    else "Derived from model inputs/settings or validation fold outputs"
  },character(1))
  write.csv(data.frame(column=names(tab),definition=meanings),
    file.path(results_directory,"maxentResults_column_definitions.csv"),row.names=FALSE)
  invisible(dest)
}
