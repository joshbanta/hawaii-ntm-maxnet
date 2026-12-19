# Pooled parameter selection for four geographic cross-validation blocks.
# Source from the controller (NOT the fold worker). No fitting or rasters here.
# Every candidate must be evaluated on all four geographic folds.
maxent_select_pooled_spatial_cv <- function(cvdir, fold_ids) {
  fold_files <- file.path(cvdir, paste0('fold_',fold_ids), 'candidate_cv_scores.csv')
  if (!all(file.exists(fold_files)))
    stop('Cannot pool CV candidates: missing per-fold candidate_cv_scores.csv')
  by_fold <- lapply(seq_along(fold_ids), function(i) {
    d <- read.csv(fold_files[i],stringsAsFactors=FALSE)
    required <- c('fold_id','fc','rm','auc_test','auc_train',
                  'omission_test_10pct','training_ncoef','training_AICc')
    if (!all(required %in% names(d))) stop('Invalid candidate CSV: ',fold_files[i])
    if (!nrow(d) || any(d$fold_id!=fold_ids[i]) ||
        anyDuplicated(paste(d$fc,as.numeric(d$rm),sep='|')))
      stop('Duplicate/mismatched/missing candidate entries in ',fold_files[i])
    d
  })
  keys <- lapply(by_fold,function(d) paste(d$fc,as.numeric(d$rm),sep='|'))
  if (!all(vapply(keys,function(k) setequal(k,keys[[1]]),logical(1))))
    stop('Candidate FC/RM grids differ between folds')
  # Fold-normalized delta AICc is comparable across training subsets even
  # though their absolute likelihoods / sample sizes differ.
  by_fold <- lapply(by_fold, function(d) {
    d$training_AICc <- as.numeric(d$training_AICc)
    good <- is.finite(d$training_AICc)
    d$delta.AICc <- if (any(good)) d$training_AICc - min(d$training_AICc[good])
                    else rep(NA_real_, nrow(d))
    d
  })
  scores <- do.call(rbind,by_fold)
  write.csv(scores,file.path(cvdir,'candidate_cv_fold_scores.csv'),row.names=FALSE)
  candidates <- by_fold[[1]][,c('fc','rm'),drop=FALSE]
  summarize <- function(fc,rm) {
    d <- scores[scores$fc==fc & as.numeric(scores$rm)==as.numeric(rm),,drop=FALSE]
    d <- d[match(fold_ids,d$fold_id),,drop=FALSE]
    test_aucs <- as.numeric(d$auc_test)
    train_aucs <- as.numeric(d$auc_train)
    omissions <- as.numeric(d$omission_test_10pct)
    complexities <- as.numeric(d$training_ncoef)
    deltas <- as.numeric(d$delta.AICc)
    data.frame(fc=fc,rm=as.numeric(rm),n_folds=nrow(d),
      valid_auc_folds=sum(is.finite(test_aucs)),
      valid_AICc_folds=sum(is.finite(deltas)),
      mean_delta_AICc=if(all(is.finite(deltas))) mean(deltas) else NA_real_,
      sd_delta_AICc=if(all(is.finite(deltas))) stats::sd(deltas) else NA_real_,
      valid_omission_folds=sum(is.finite(omissions)),
      mean_auc_test=if(all(is.finite(test_aucs))) mean(test_aucs) else NA_real_,
      sd_auc_test=if(all(is.finite(test_aucs))) sd(test_aucs) else NA_real_,
      mean_auc_train=if(all(is.finite(train_aucs))) mean(train_aucs) else NA_real_,
      mean_auc_diff=if(all(is.finite(train_aucs)) && all(is.finite(test_aucs)))
        mean(train_aucs-test_aucs) else NA_real_,
      mean_omission_test_10pct=if(all(is.finite(omissions))) mean(omissions) else NA_real_,
      mean_training_ncoef=if(all(is.finite(complexities))) mean(complexities) else NA_real_,
      stringsAsFactors=FALSE)
  }
  summary <- do.call(rbind,lapply(seq_len(nrow(candidates)),function(i)
    summarize(as.character(candidates$fc[i]),as.numeric(candidates$rm[i]))))
  # Only candidate configurations with defined training AICc in every fold
  # may win. Withheld/test AUC NEVER enters parameter selection.
  summary$eligible <- summary$n_folds==length(fold_ids) &
                      summary$valid_AICc_folds==length(fold_ids)
  valid <- which(summary$eligible)
  if (!length(valid)) stop('No FC/RM combination has finite training AICc in EVERY spatial fold. ',
                           'Inspect candidate_cv_fold_scores.csv (n_train_occ > ncoef + 1 required).')
  # Ties: fewer active coefficients, smaller RM, alphabetically first FC.
  rank_na <- function(x) { x[!is.finite(x)] <- Inf; x }
  ix <- valid[order(summary$mean_delta_AICc[valid],
                    rank_na(summary$mean_training_ncoef[valid]),
                    summary$rm[valid],summary$fc[valid])]
  summary$rank <- NA_integer_
  summary$rank[ix] <- seq_along(ix)
  summary$selected <- FALSE
  summary$selected[ix[1]] <- TRUE
  summary$selection_metric <- 'lowest_mean_training_delta_AICc'
  summary$interpretation <- 'cross_validation_model_selection_not_unbiased_post_selection_validation'
  summary <- summary[order(!summary$eligible,summary$rank,summary$fc,summary$rm,
                           na.last=TRUE),,drop=FALSE]
  write.csv(summary,file.path(cvdir,'candidate_cv_summary.csv'),row.names=FALSE)
  selected <- summary[summary$selected,,drop=FALSE]
  oldfile <- file.path(cvdir,'selected_cv_parameters.csv')
  if (file.exists(oldfile)) {
    old <- read.csv(oldfile,stringsAsFactors=FALSE)
    if (nrow(old)!=1L || !identical(as.character(old$fc),as.character(selected$fc)) ||
        !isTRUE(all.equal(as.numeric(old$rm),as.numeric(selected$rm)))) {
      completed <- list.files(cvdir,pattern='^DONE[.]rds$',recursive=TRUE,full.names=TRUE)
      if (length(completed)) stop('Pooled CV selection changed but completed fit checkpoints exist; ',
                                  'archive/restart the spatial_cv directory')
    }
  }
  write.csv(selected,oldfile,row.names=FALSE)
  selected
}
