# Conventional k-fold / leave-one-out parameter tuning by fold TRAINING AICc.
# Source in main controller independently of optional full-data AICc tuning.
maxent_tune_auto_mean_delta_aicc <- function(
  results_directory,current_directory,multiband_band_names,missing_predictor_crs,
  occ_swd,bg_swd,categorical_variables,feature_classes,
  regularization_multipliers,number_replicates,partitions,random_seed,
  aicc_chunk_cells,aicc_clamp_to_samples,aicc_progress_every_blocks,
  terra_memfrac,terra_memmax_gb,msg=message) {
  if (!partitions %in% c('randomkfold','jackknife')) stop('Invalid auto CV partition type')
  if (number_replicates < 2L) stop('Need at least two conventional validation folds')
  cvdir <- file.path(results_directory,'auto_cv')
  dir.create(cvdir,recursive=TRUE,showWarnings=FALSE)
  # Preserve EXACTLY the conventional maxnet training-fold assignment.
  # Java's built-in crossvalidate draws its own partitions; see README.
  if (partitions == 'jackknife') {
    occ_folds <- seq_len(nrow(occ_swd))
  } else {
    set.seed(random_seed+333)
    occ_folds <- sample(rep(seq_len(number_replicates),length.out=nrow(occ_swd)))
  }
  write.csv(data.frame(occurrence_id=seq_len(nrow(occ_swd)),
                       longitude=occ_swd$longitude, latitude=occ_swd$latitude,
                       fold_id=occ_folds),file.path(cvdir,'occurrence_folds.csv'),row.names=FALSE)
  # State contains SWD TABLES, not raster data or models. Reopen rasters in each
  # short-lived worker to release Java heap and intermediate R memory per fold.
  parent_lib_paths <- .libPaths()
  state <- list(parent_lib_paths=parent_lib_paths,
    current_directory=current_directory,multiband_band_names=multiband_band_names,
    missing_predictor_crs=missing_predictor_crs,
    occ_swd=occ_swd,bg_swd=bg_swd,categorical_variables=categorical_variables,
    feature_classes=feature_classes,regularization_multipliers=regularization_multipliers,
    occ_folds=occ_folds,number_replicates=number_replicates,
    aicc_chunk_cells=aicc_chunk_cells,aicc_clamp_to_samples=aicc_clamp_to_samples,
    aicc_progress_every_blocks=aicc_progress_every_blocks,
    terra_memfrac=terra_memfrac,terra_memmax_gb=terra_memmax_gb,cvdir=cvdir)
  state_file <- file.path(cvdir,'auto_worker_state.rds')
  saveRDS(state,state_file,compress='xz')
  worker <- normalizePath('maxent_auto_fold_worker.R',mustWork=TRUE)
  rscript <- file.path(R.home('bin'),if(.Platform$OS.type=='windows')
                              'Rscript.exe' else 'Rscript')
  if (!file.exists(rscript)) stop('Rscript binary missing: ',rscript)
  logdir <- file.path(cvdir,'worker_logs')
  dir.create(logdir,recursive=TRUE,showWarnings=FALSE)
  # Always recompute fold candidates. Avoid stale partial results silently reused
  # across different datasets, code or feature grids.
  for (i in seq_len(number_replicates)) {
    logfile <- file.path(logdir,paste0('tune_fold_',i,'.log'))
    msg('Auto ',partitions,' AICc tuning fold ',i,'/',number_replicates,
        '; log: ',logfile)
    status <- system2(rscript,
      args=c('--vanilla',shQuote(worker),shQuote(state_file),as.character(i)),
      stdout=logfile,stderr=logfile,wait=TRUE)
    if (length(status)!=1L || is.na(status) || status!=0L)
      stop('Auto CV AICc worker failed for fold ',i,'. See ',logfile,
           '\n',paste(utils::tail(readLines(logfile,warn=FALSE),20),collapse='\n'))
    if (!file.exists(file.path(cvdir,paste0('fold_',i),'training_AICc.csv')))
      stop('Auto CV fold ',i,' did not write training_AICc.csv')
  }
  maxent_select_auto_cv_delta_aicc(cvdir,seq_len(number_replicates))
}

maxent_select_auto_cv_delta_aicc <- function(cvdir,fold_ids) {
  files <- file.path(cvdir,paste0('fold_',fold_ids),'training_AICc.csv')
  if (!all(file.exists(files))) stop('Missing auto CV per-fold training_AICc.csv')
  dat <- lapply(seq_along(files),function(i) {
    d <- read.csv(files[i],stringsAsFactors=FALSE,check.names=FALSE)
    if (!all(c('fc','rm','ncoef','AICc') %in% names(d)))
      stop('Invalid AICc candidate results in ',files[i])
    d$fold_id <- fold_ids[i]
    d$rm <- as.numeric(d$rm)
    d$AICc <- as.numeric(d$AICc)
    keys <- paste(d$fc,d$rm,sep='|')
    if (anyDuplicated(keys)) stop('Duplicate FC/RM candidate in ',files[i])
    good <- is.finite(d$AICc)
    d$delta.AICc <- if(any(good)) d$AICc-min(d$AICc[good]) else rep(NA_real_,nrow(d))
    d
  })
  keys <- lapply(dat,function(d) paste(d$fc,d$rm,sep='|'))
  if (!all(vapply(keys,function(k) setequal(k,keys[[1]]),logical(1))))
    stop('Candidate FC/RM grids differ between auto CV folds')
  scores <- do.call(rbind,dat)
  write.csv(scores,file.path(cvdir,'candidate_cv_fold_scores.csv'),row.names=FALSE)
  candidates <- dat[[1]][,c('fc','rm'),drop=FALSE]
  by_candidate <- lapply(seq_len(nrow(candidates)),function(i) {
    fc <- as.character(candidates$fc[i]); rm <- as.numeric(candidates$rm[i])
    d <- scores[as.character(scores$fc)==fc & scores$rm==rm,,drop=FALSE]
    d <- d[match(fold_ids,d$fold_id),,drop=FALSE]
    deltas <- as.numeric(d$delta.AICc)
    k <- as.numeric(d$ncoef)
    data.frame(fc=fc,rm=rm,n_folds=nrow(d),
      valid_AICc_folds=sum(is.finite(deltas)),
      mean_delta_AICc=if(all(is.finite(deltas))) mean(deltas) else NA_real_,
      sd_delta_AICc=if(all(is.finite(deltas))) stats::sd(deltas) else NA_real_,
      mean_training_ncoef=if(all(is.finite(k))) mean(k) else NA_real_)
  })
  summary <- do.call(rbind,by_candidate)
  summary$eligible <- summary$valid_AICc_folds==length(fold_ids)
  valid <- which(summary$eligible)
  if (!length(valid)) stop('No FC/RM candidate has finite training AICc in every auto CV fold. ',
                           'AICc is undefined if training occurrences <= ncoef + 1.')
  k <- summary$mean_training_ncoef
  k[!is.finite(k)] <- Inf
  order_valid <- valid[order(summary$mean_delta_AICc[valid],k[valid],
                             summary$rm[valid],summary$fc[valid])]
  summary$rank <- NA_integer_
  summary$rank[order_valid] <- seq_along(order_valid)
  summary$selected <- FALSE
  summary$selected[order_valid[1L]] <- TRUE
  summary$selection_metric <- 'lowest_mean_training_delta_AICc'
  summary <- summary[order(!summary$eligible,summary$rank,summary$fc,summary$rm,
                           na.last=TRUE),,drop=FALSE]
  write.csv(summary,file.path(cvdir,'candidate_cv_summary.csv'),row.names=FALSE)
  best <- summary[summary$selected,,drop=FALSE]
  write.csv(best,file.path(cvdir,'selected_cv_parameters.csv'),row.names=FALSE)
  best
}
