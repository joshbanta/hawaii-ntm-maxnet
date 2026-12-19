# One conventional CV training-fold AICc grid, in an isolated R subprocess.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L) stop('Usage: Rscript maxent_auto_fold_worker.R state.rds fold_index')
st <- readRDS(args[1]); list2env(st,envir=.GlobalEnv)
.libPaths(unique(c(parent_lib_paths,.libPaths())))
options(scipen=9999)
suppressPackageStartupMessages(library(terra))
suppressPackageStartupMessages(library(ENMeval))
suppressPackageStartupMessages(library(maxnet))
source('maxent_predictor_input_helpers.R',local=FALSE)
source('maxent_streamed_aicc_helpers.R',local=FALSE)
source('maxent_fold_predictor_screen.R',local=FALSE)
source('maxnet_engine_helpers.R',local=FALSE)
fold_id <- as.integer(args[2])
if(!is.finite(fold_id) || fold_id<1L || fold_id>number_replicates)
  stop('Invalid fold index')
msg <- function(...) message(format(Sys.time(),'%H:%M:%S'),'  ',...)
fd <- file.path(cvdir,paste0('fold_',fold_id))
dir.create(fd,recursive=TRUE,showWarnings=FALSE)
terra::terraOptions(tempdir=fd,memfrac=terra_memfrac,memmax=terra_memmax_gb,progress=1)
env <- read_predictor_directory(current_directory,band_names=multiband_band_names)
if (!all(names(occ_swd)[-(1:2)] %in% names(env)))
  stop('Missing predictors in auto AICc worker')
fit_vars <- names(occ_swd)[-(1:2)]
occ_train <- occ_swd[occ_folds!=fold_id,,drop=FALSE]
bg_train <- bg_swd # FULL pooled background, not split by folds
if(nrow(occ_train)<2L || nrow(bg_train)<1L) stop('Insufficient training data')
# Screen ALL predictors for zero training variation (continuous or
# categorical). This training-only screen is shared with spatial_cv workers.
screen <- maxent_screen_fold_predictors(
  occ_train, bg_train, fit_vars, categorical_variables,
  fold_label=paste0('Auto CV training fold ',fold_id),
  audit_file=file.path(fd,'training_predictor_screen.csv'))
fit_vars <- screen$predictors
fcateg <- screen$categoricals
dropped <- screen$omitted_categorical
occ_train <- occ_train[,c('longitude','latitude',fit_vars),drop=FALSE]
bg_train <- bg_train[,c('longitude','latitude',fit_vars),drop=FALSE]
for (v in fcateg) {
  lv <- sort(unique(c(as.character(occ_train[[v]]),as.character(bg_train[[v]]))))
  occ_train[[v]] <- factor(as.character(occ_train[[v]]),levels=lv)
  bg_train[[v]] <- factor(as.character(bg_train[[v]]),levels=lv)
}
env <- env[[fit_vars]]
candidates <- expand.grid(fc=feature_classes,rm=regularization_multipliers,
                          stringsAsFactors=FALSE)
rows <- vector('list',nrow(candidates))
for (j in seq_len(nrow(candidates))) {
  fc <- as.character(candidates$fc[j]); rm_val <- as.numeric(candidates$rm[j])
  msg('Auto fold ',fold_id,' candidate ',j,'/',nrow(candidates),
      ' FC=',fc,' RM=',rm_val)
  cp <- file.path(fd,paste0('candidate_',j))
  dir.create(cp,recursive=TRUE,showWarnings=FALSE)
  trial <- evaluate_candidate_streamed(occ_swd=occ_train,bg_swd=bg_train,
    env=env,fc=fc,rm=rm_val,partitions='none',partition.settings=NULL,
    categoricals=fcateg,path=cp,chunk_cells=aicc_chunk_cells,
    clamp_to_samples=aicc_clamp_to_samples,
    progress_every=aicc_progress_every_blocks,validation_bg='full',msg=msg)
  z <- trial$row
  if(nrow(z)!=1L || !('AICc' %in% names(z))) stop('Missing candidate AICc')
  rows[[j]] <- data.frame(fc=fc,rm=rm_val,ncoef=as.numeric(z$ncoef[1]),
                          AICc=as.numeric(z$AICc[1]),n_train_occ=nrow(occ_train),
                          n_train_bg=nrow(bg_train),
                          omitted_categorical=paste(dropped,collapse=';'),
                          omitted_continuous=paste(screen$omitted_continuous,collapse=';'))
  cur <- do.call(rbind,rows[seq_len(j)])
  good <- is.finite(cur$AICc)
  cur$delta.AICc <- if(any(good)) cur$AICc-min(cur$AICc[good])
                    else rep(NA_real_,nrow(cur))
  write.csv(cur,file.path(fd,'training_AICc.csv'),row.names=FALSE)
  rm(trial,z,cur)
  invisible(gc(verbose=FALSE))
  if(dir.exists(cp)) unlink(cp,recursive=TRUE,force=TRUE)
}
msg('Auto fold ',fold_id,' training AICc grid complete')
