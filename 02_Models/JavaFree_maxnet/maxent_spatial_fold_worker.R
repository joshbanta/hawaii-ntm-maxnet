# =============================================================================
# MAXENT SPATIAL VALIDATION: ONE SPATIAL FOLD IN A FRESH R PROCESS
# Launched automatically by maxent_modern_low_ram_subprocess.R.
# Do not run this directly from RStudio; the parent supplies state and fold ID.
# =============================================================================
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L || !(args[3] %in% c("tune", "fit")))
  stop("Usage: Rscript worker.R <worker_state.RData> <fold_id> <tune|fit>")
worker_phase <- args[3]
state_path <- normalizePath(args[1],winslash="/",mustWork=TRUE)
requested_fold <- as.integer(args[2])
if (!is.finite(requested_fold)) stop("Invalid requested fold ID")
options(error = function() { traceback(2); quit(save="no", status=1L) })
# `load()` creates the small source-coordinate data and helper functions but
# NEVER reloads any in-memory raster values, SpatRaster external pointers,
# maxnet models, or full-landscape predictions from the parent process.
load(state_path, envir=.GlobalEnv)
# Preserve RStudio's user/package-library paths even with Rscript --vanilla.
.libPaths(unique(c(parent_lib_paths,.libPaths())))
options(scipen=9999)
suppressPackageStartupMessages(library(terra))
suppressPackageStartupMessages(library(maxnet))
source("maxent_predictor_input_helpers.R", local = FALSE)
source("maxent_streamed_aicc_helpers.R", local = FALSE)
source("maxent_fold_predictor_screen.R", local = FALSE)
source("maxnet_engine_helpers.R", local = FALSE)
source("maxent_publication_helpers.R", local = FALSE)
source("maxent_spatial_classification_metrics.R", local = FALSE)
source("maxent_fold_range_metrics.R", local = FALSE)
source("maxent_candidate_row_bind.R", local = FALSE)

if (!requireNamespace("sf",quietly=TRUE) || !requireNamespace("ENMeval",quietly=TRUE) ||
    !requireNamespace("maxnet",quietly=TRUE)) stop("Missing worker dependencies")
msg <- function(...) message(format(Sys.time(),"%H:%M:%S"),"  ",...)
if (!(requested_fold %in% fold_ids)) stop("Requested fold does not exist")
tmp_worker <- file.path(cvdir,paste0("terra_temporary_fold_",requested_fold))
dir.create(tmp_worker,recursive=TRUE,showWarnings=FALSE)
terra::terraOptions(tempdir=tmp_worker,memfrac=terra_memfrac,
                    memmax=terra_memmax_gb,progress=1)
msg("Worker ",requested_fold,": opening raster file references (no raster values loaded)")
env_current <- read_predictor_directory(current_directory,
                                        band_names = multiband_band_names)
ref <- env_current[[1]]
env_future <- NULL
if (!is.null(future_directory) && dir.exists(future_directory)) {
  env_future <- read_predictor_directory(future_directory,
                                           band_names = multiband_band_names)
}
if (!identical(names(env_current),names(occ_swd)[-(1:2)]))
  stop("Current raster variables differ from worker-state predictor columns")
if (!is.null(env_future)) {
  if (!setequal(names(env_current), names(env_future)))
    stop("Future predictor band names differ from current raster variables in this worker")
  env_future <- env_future[[names(env_current)]]
}
if (!requireNamespace("maxnet", quietly=TRUE))
  stop("maxnet is unavailable in this worker")
msg("Worker ",requested_fold,": phase=", worker_phase, "; candidate FC/RM combinations=",
    length(feature_classes)*length(regularization_multipliers))
cvdir <- normalizePath(cvdir,winslash="/",mustWork=TRUE)
  # Independent-fold AUC: Mann-Whitney U, with exact handling of tied scores.
  # Test AUC measures discrimination between withheld occurrences and the
  # configured evaluation backgrounds (full pool by default), not true absences.
  auc_background <- function(pres, back) {
    pres <- as.numeric(pres); back <- as.numeric(back)
    pres <- pres[is.finite(pres)]; back <- back[is.finite(back)]
    if (!length(pres) || !length(back)) return(NA_real_)
    z <- c(pres, back)
    rr <- rank(z, ties.method = "average")
    (sum(rr[seq_along(pres)]) - length(pres)*(length(pres)+1)/2) /
      (length(pres)*length(back))
  }
  predict_samples <- function(model, samples) {
    vals <- maxnet_predict_points(model, samples, type = "cloglog")
    v <- as.numeric(vals)
    if (length(v) != nrow(samples)) {
      stop("MaxEnt predictions for test points have an unexpected length.")
    }
    v
  }
  factorize_fold_background <- function(z) {
    for (nm in categorical_variables) {
      z[[nm]] <- factor(as.character(z[[nm]]),
                        levels = levels(occ_swd[[nm]]))
      if (anyNA(z[[nm]])) {
        stop("Spatial training background contains categorical codes not present ",
             "in original occurrence/background SWD levels: ", nm)
      }
    }
    z
  }
  # NEW KDE: training occurrences ONLY. SAVED KDE: fixed externally
  # estimated bias distribution; source must be independent of held-out data.
  sample_fold_train_kde <- function(train_ids, withheld_block, fold_id) {
    if (isTRUE(is_saved_sampling)) {
      coord <- occ_kde_xy
      h <- kde_bandwidth_sd_xy
    } else {
      train_centers <- sf::st_transform(occ_center_sf[train_ids, ], kde_metric_crs)
      coord <- sf::st_coordinates(train_centers)[, 1:2, drop = FALSE]
      if (is.null(kde_bandwidth_m)) {
        h <- vapply(1:2, function(dim_i) {
          z <- coord[, dim_i]
          1.06 * min(stats::sd(z), stats::IQR(z)/1.34) * length(z)^(-1/5)
        }, numeric(1))
      } else {
        h <- rep(kde_bandwidth_m, length.out = 2L)
      }
    }
    if (any(!is.finite(h) | h <= 0)) {
      stop("No usable training-only KDE bandwidth for spatial block ", fold_id)
    }
    target <- if (is.null(spatial_training_bg_target)) background_target else
      as.integer(spatial_training_bg_target)
    if (!is.finite(target) || target < 1) stop("Invalid spatial_training_bg_target")
    chosen <- numeric(target)
    n_chosen <- 0L
    proposed <- 0
    seen <- new.env(parent = emptyenv(), hash = TRUE)
    # Only training occurrence cells are used in this exclusion test. Withheld
    # test cells do not influence which training cells are eligible.
    train_cells <- new.env(parent = emptyenv(), hash = TRUE)
    for (id in occ_cells[train_ids]) assign(as.character(id), TRUE, envir = train_cells)
    while (n_chosen < target && proposed < spatial_bg_max_proposals) {
      m <- as.integer(min(sampling_batch_size, spatial_bg_max_proposals-proposed))
      centers <- sample.int(nrow(coord), m, replace = TRUE)
      x <- stats::rnorm(m, coord[centers, 1], h[1])
      y <- stats::rnorm(m, coord[centers, 2], h[2])
      p <- sf::st_as_sf(data.frame(x = x, y = y),
                        coords = c("x", "y"), crs = kde_metric_crs)
      p <- sf::st_transform(p, terra::crs(ref))
      ids <- terra::cellFromXY(ref, sf::st_coordinates(p)[, 1:2, drop = FALSE])
      proposed <- proposed + m
      ids <- unique(ids[!is.na(ids)])
      if (!length(ids)) next
      ids <- ids[!vapply(ids, function(z) exists(as.character(z), envir=train_cells,
                                                   inherits=FALSE) ||
                                    exists(as.character(z), envir=seen,
                                                   inherits=FALSE), logical(1))]
      if (!length(ids)) next
      xy <- terra::xyFromCell(ref, ids)
      ids <- ids[inside_area(xy)]
      if (!length(ids)) next
      xy <- terra::xyFromCell(ref, ids)
      # Reuse ENMeval's exact SAME spatial split rules for the candidates. Fold
      # boundaries are recomputed from the UNCHANGED spatial occurrence set.
      geo <- sf::st_as_sf(data.frame(x=xy[,1], y=xy[,2]),
                          coords=c("x","y"), crs=terra::crs(ref))
      geo <- sf::st_transform(geo, "EPSG:4326")
      ll <- sf::st_coordinates(geo)[, 1:2, drop=FALSE]
      groups <- ENMeval::get.block(
        occ_swd[, c("longitude", "latitude"), drop=FALSE],
        as.data.frame(ll), orientation=spatial_block_orientation)$bg.grp
      ids <- ids[groups != withheld_block]
      if (!length(ids)) next
      ok <- valid_values(get_values(ids))
      ids <- ids[ok]
      if (!length(ids)) next
      for (cell_id in ids) {
        if (n_chosen == target) break
        n_chosen <- n_chosen + 1L
        chosen[n_chosen] <- cell_id
        assign(as.character(cell_id), TRUE, envir=seen)
      }
      if (n_chosen && proposed %% (20L*sampling_batch_size) == 0L) {
        msg("    Spatial block ", fold_id, " TRAINING KDE: ", n_chosen,
            "/", target, " background points; ", proposed, " proposals")
      }
    }
    if (n_chosen == 0L) stop("No KDE background for spatial fold ", fold_id)
    if (n_chosen < target) warning("Spatial fold ", fold_id, " has ", n_chosen,
      " training background cells (target ", target, "); target not guaranteed.")
    chosen <- chosen[seq_len(n_chosen)]
    geo_xy <- terra::xyFromCell(ref, chosen)
    geo <- sf::st_as_sf(data.frame(x=geo_xy[,1],y=geo_xy[,2]),
                        coords=c("x","y"),crs=terra::crs(ref))
    geo <- sf::st_transform(geo,"EPSG:4326")
    ll <- sf::st_coordinates(geo)[,1:2,drop=FALSE]
    dat <- data.frame(longitude=ll[,1],latitude=ll[,2],get_values(chosen))
    dat <- factorize_fold_background(dat)
    write.csv(data.frame(cell=chosen, x=ll[,1], y=ll[,2]),
              file.path(cvdir, paste0("training_background_fold_",fold_id,".csv")),
              row.names=FALSE)
    list(data=dat, bandwidth=h, proposals=proposed)
  }

  # Uniform test background is generated independently from occurrence KDE.
  # Selection is by uniformly sampled raster CELL ID, restricted to the spatial
  # test block, with valid predictors and no occurrence cells. Its only use is
  # evaluation after fitting. This avoids background-sampling leakage from
  # withheld occurrence locations into the test comparison distribution.
  sample_fold_test_uniform <- function(withheld_block) {
    target <- as.integer(spatial_test_bg_target)
    if (!is.finite(target) || target < 2L)
      stop("spatial_test_bg_target must be an integer >=2.")
    seen <- new.env(parent=emptyenv(),hash=TRUE)
    presence_cells <- new.env(parent=emptyenv(),hash=TRUE)
    for (id in occ_cells) assign(as.character(id),TRUE,envir=presence_cells)
    chosen <- numeric(target); n_chosen <- 0L; proposed <- 0
    while (n_chosen < target && proposed < spatial_test_bg_max_proposals) {
      m <- as.integer(min(sampling_batch_size,
                          spatial_test_bg_max_proposals-proposed))
      ids <- unique(floor(stats::runif(m,0,terra::ncell(ref)))+1)
      proposed <- proposed + m
      ids <- ids[!vapply(ids,function(z) exists(as.character(z),envir=seen,
                                                inherits=FALSE) ||
                            exists(as.character(z),envir=presence_cells,
                                   inherits=FALSE),logical(1))]
      if (!length(ids)) next
      xy <- terra::xyFromCell(ref,ids)
      ids <- ids[inside_area(xy)]
      if (!length(ids)) next
      xy <- terra::xyFromCell(ref,ids)
      point_sf <- sf::st_as_sf(data.frame(x=xy[,1],y=xy[,2]),
                               coords=c("x","y"),crs=terra::crs(ref))
      ll <- sf::st_coordinates(sf::st_transform(point_sf,"EPSG:4326"))[,1:2,drop=FALSE]
      grps <- ENMeval::get.block(
        occ_swd[,c("longitude","latitude"),drop=FALSE],
        as.data.frame(ll),orientation=spatial_block_orientation)$bg.grp
      ids <- ids[grps == withheld_block]
      if (!length(ids)) next
      ids <- ids[valid_values(get_values(ids))]
      if (!length(ids)) next
      for (cell in ids) {
        if (n_chosen >= target) break
        n_chosen <- n_chosen+1L
        chosen[n_chosen] <- cell
        assign(as.character(cell),TRUE,envir=seen)
      }
    }
    if (n_chosen < 2L) stop("Could not generate independent TEST background ",
                             "for spatial block ",withheld_block,
                             ". Check raster footprint and proposed limits.")
    if (n_chosen < target) warning("Only ",n_chosen," independent test background ",
                                   "cells in block ",withheld_block,
                                   "; proposal cap reached, not necessarily exhausted.")
    chosen <- chosen[seq_len(n_chosen)]
    xy <- terra::xyFromCell(ref,chosen)
    point_sf <- sf::st_as_sf(data.frame(x=xy[,1],y=xy[,2]),
                             coords=c("x","y"),crs=terra::crs(ref))
    ll <- sf::st_coordinates(sf::st_transform(point_sf,"EPSG:4326"))[,1:2,drop=FALSE]
    dat <- data.frame(longitude=ll[,1],latitude=ll[,2],get_values(chosen))
    dat <- factorize_fold_background(dat)
    write.csv(data.frame(cell=chosen,longitude=ll[,1],latitude=ll[,2]),
              file.path(cvdir,paste0("uniform_test_background_fold_",
                                     withheld_block,".csv")),row.names=FALSE)
    dat
  }


for (findex in match(requested_fold,fold_ids)) {
    fold_id <- fold_ids[findex]
    train_ids <- which(spatial_groups$occs.grp != fold_id)
    test_ids <- which(spatial_groups$occs.grp == fold_id)
    train_bg_ids <- which(spatial_groups$bg.grp != fold_id)
    test_bg_ids <- which(spatial_groups$bg.grp == fold_id)
    if (length(train_ids) < 12L || length(test_ids) < 2L ||
        (spatial_test_bg_method == "shared" && length(test_bg_ids) < 2L)) {
      stop("Spatial fold ", fold_id, " lacks sufficient occurrence or test ",
           "background points; inspect spatial_cv fold CSVs. ",
           "Do not silently fall back to random CV.")
    }
    msg("SPATIAL spatial ", fold_id, "/4: ", length(train_ids),
        " training occurrences; ", length(test_ids), " held-out occurrences")
    occ_train <- occ_swd[train_ids,,drop=FALSE]
    occ_test  <- occ_swd[test_ids,,drop=FALSE]
    if (spatial_test_bg_method == "full") {
      # ENMeval validation.bg="full" convention: use one original pooled BG
      # sample; train on BG assigned to three blocks but evaluate withheld
      # occurrences against ALL BG in four blocks. Do not generate new BG here.
      bg_test <- bg_swd
      bg_train <- bg_swd[train_bg_ids,,drop=FALSE]
      train_draw <- list(
        bandwidth=if (effective_sampling_method == "kde")
          kde_bandwidth_sd_xy else c(NA_real_,NA_real_),
        proposals=NA_real_ # original pool sampled once, no per-fold draws
      )
    } else {
      if (spatial_test_bg_method == "uniform") {
        set.seed(random_seed + 20000L + as.integer(fold_id))
        bg_test <- sample_fold_test_uniform(fold_id)
      } else {
        bg_test <- bg_swd[test_bg_ids,,drop=FALSE]
      }
      if (effective_sampling_method == "kde") {
        # Alternative methods preserve fold-training-only KDE sampling.
        set.seed(random_seed + 10000L + as.integer(fold_id))
        train_draw <- sample_fold_train_kde(train_ids,fold_id,fold_id)
        bg_train <- train_draw$data
      } else {
        bg_train <- bg_swd[train_bg_ids,,drop=FALSE]
        train_draw <- list(bandwidth=c(NA_real_,NA_real_),proposals=NA_real_)
      }
    }
    if (nrow(bg_train) < 12L) stop("Too few training background points in spatial fold ",fold_id)
    fold_dir <- file.path(cvdir,paste0("fold_",fold_id))
    dir.create(fold_dir,recursive=TRUE,showWarnings=FALSE)
    # Determine category support using this fold's TRAINING observations only.
    # Completely unseen classes cannot receive a suitability prediction. A
    # categorical predictor having fewer than two observed classes supplies
    # no estimable contrast; omit it from this fold's feature set.
    fold_category_support <- lapply(categorical_variables, function(v)
      sort(unique(c(as.character(occ_train[[v]]), as.character(bg_train[[v]])))))
    names(fold_category_support) <- categorical_variables
    fold_category_support <- lapply(fold_category_support, function(z) z[!is.na(z)])
    screen <- maxent_screen_fold_predictors(
      occ_train, bg_train, names(env_current), categorical_variables,
      fold_label=paste0("Spatial CV training fold ", fold_id),
      audit_file=file.path(fold_dir,"training_predictor_screen.csv"))
    fold_dropped_categories <- screen$omitted_categorical
    fold_dropped_continuous <- screen$omitted_continuous
    fold_predictors <- screen$predictors
    fold_categoricals <- screen$categoricals
    env_fit_raster <- env_current[[fold_predictors]]
    for (v in fold_categoricals) {
      lev <- fold_category_support[[v]]
      occ_train[[v]] <- factor(as.character(occ_train[[v]]), levels = lev)
      bg_train[[v]] <- factor(as.character(bg_train[[v]]), levels = lev)
    }
    occ_train_tuning <- occ_train[, c("longitude", "latitude", fold_predictors), drop = FALSE]
    bg_train_tuning <- bg_train[, c("longitude", "latitude", fold_predictors), drop = FALSE]

    category_rows <- lapply(categorical_variables, function(v) {
      inventory_path <- file.path(results_directory, "categorical_raster_inventory.csv")
      inventory <- if (file.exists(inventory_path))
        utils::read.csv(inventory_path, stringsAsFactors = FALSE) else NULL
      codes <- if (!is.null(inventory)) as.character(inventory$category[inventory$predictor == v]) else
        sort(unique(c(as.character(occ_swd[[v]]), as.character(bg_swd[[v]]))))
      codes <- unique(c(codes, fold_category_support[[v]]))
      rows <- lapply(codes, function(code) {
        np <- sum(as.character(occ_train[[v]]) == code)
        nb <- sum(as.character(bg_train[[v]]) == code)
        data.frame(fold_id=fold_id, predictor=v, category=code,
          training_occurrences=np, training_background=nb,
          observed_in_training=(np+nb > 0L),
          variable_in_model=!(v %in% fold_dropped_categories),
          result=if (!(np+nb>0L)) "unrepresented_NO_PREDICTION" else
            if (v %in% fold_dropped_categories) "predictor_omitted_insufficient_categories" else
              if (np+nb < 20) "estimable_low_representation" else "estimable",
          stringsAsFactors=FALSE)
      })
      if (length(rows)) do.call(rbind,rows) else NULL
    })
    category_rows <- Filter(Negate(is.null), category_rows)
    if (length(category_rows)) write.csv(do.call(rbind,category_rows),
      file.path(fold_dir,"categorical_training_support.csv"),row.names=FALSE)
    if (identical(worker_phase,"tune")) {
    # PHASE 1: Compare ALL configurations on this exact spatial fold.
    # Candidate selection uses TRAINING AICc only; held-out metrics are
    # retained for reporting and NEVER used for parameter tuning.
    cand <- expand.grid(fc=feature_classes,rm=regularization_multipliers,
                        stringsAsFactors=FALSE)
    cand_rows <- vector("list",nrow(cand))
    candidate_scores <- vector("list",nrow(cand))
    tuning_folder <- file.path(fold_dir,"training_tuning_work")
    dir.create(tuning_folder,recursive=TRUE,showWarnings=FALSE)
    for (j in seq_len(nrow(cand))) {
      fc_j <- as.character(cand$fc[j]); rm_j <- as.numeric(cand$rm[j])
      msg("  Fold-training AICc candidate ",j,"/",nrow(cand),": FC=",fc_j," RM=",rm_j)
      candidate_path <- file.path(tuning_folder,paste0("fc_",fc_j,"_rm_",rm_j))
      dir.create(candidate_path,recursive=TRUE,showWarnings=FALSE)
      trial <- evaluate_candidate_streamed(
        occ_swd = occ_train_tuning, bg_swd = bg_train_tuning, env = env_fit_raster,
        fc = fc_j, rm = rm_j,
        partitions = "none",
        partition.settings = NULL,
        categoricals = fold_categoricals,
        path = candidate_path,
        chunk_cells = aicc_chunk_cells,
        clamp_to_samples = aicc_clamp_to_samples,
        progress_every = aicc_progress_every_blocks,
        validation_bg = "full", msg = msg
      )
      z <- trial$row
      if (nrow(z) != 1L || !("AICc" %in% names(z))) {
        stop("Training ENMeval did not report one AICc for spatial fold ", fold_id)
      }
      if (j == 1L && isTRUE(aicc_reference_check)) {
        ref_path <- file.path(candidate_path, "reference_check")
        dir.create(ref_path, recursive = TRUE, showWarnings = FALSE)
        check_delta <- compare_aicc_reference(
          streamed_result = z, env = env_fit_raster,
          occ_swd = occ_train_tuning, bg_swd = bg_train_tuning,
          fc = fc_j, rm = rm_j,
          partitions = "none",
          partition.settings = NULL,
          categoricals = fold_categoricals, path = ref_path,
          tolerance = aicc_reference_tolerance,
          max_cells = aicc_reference_max_cells
        )
        msg("    Fold ", fold_id, " reference AICc difference: ",
            signif(check_delta, 7))
        rm(check_delta)
      }
      cand_rows[[j]] <- z
      # Reuse the model already fitted by ENMeval; no additional candidate fit.
      # Training/test geographic partitions and sampled background are held
      # constant across all configurations within this fold.
      # evaluate_candidate_streamed may return a matrix-recovered maxnet
      # candidate when ENMeval's own fit hits its known hinge-feature bug.
      model_j <- trial$model
      p_train_j <- predict_samples(model_j, occ_train)
      b_train_j <- predict_samples(model_j, bg_train)
      p_test_j  <- predict_samples(model_j, occ_test)
      b_test_j  <- predict_samples(model_j, bg_test)
      threshold10_j <- if (any(is.finite(p_train_j)))
        as.numeric(stats::quantile(p_train_j[is.finite(p_train_j)], 0.1,
                                   names=FALSE)) else NA_real_
      candidate_scores[[j]] <- data.frame(
        fold_id=fold_id, fc=fc_j, rm=rm_j,
        auc_train=auc_background(p_train_j,b_train_j),
        auc_test=auc_background(p_test_j,b_test_j),
        omission_test_10pct=if (is.finite(threshold10_j) && any(is.finite(p_test_j)))
          mean(p_test_j[is.finite(p_test_j)] < threshold10_j) else NA_real_,
        n_test_occ_evaluable=sum(is.finite(p_test_j)),
        n_test_bg_evaluable=sum(is.finite(b_test_j)),
        n_train_occ=length(train_ids), n_test_occ=length(test_ids),
        n_train_bg=nrow(bg_train), n_test_bg=nrow(bg_test),
        training_AICc=as.numeric(z$AICc[[1L]]),
        training_ncoef=as.numeric(z$ncoef[[1L]]),
        stringsAsFactors=FALSE
      )
      rm(model_j,p_train_j,b_train_j,p_test_j,b_test_j,threshold10_j)
      # Each ENMevaluate() call contains just ONE setting: recalculate
      # delta-AICc over the full spatial-training candidate grid.
      cur <- maxent_bind_candidate_aicc_rows(cand_rows[seq_len(j)])
      finite_aic <- which(is.finite(cur$AICc))
      cur$delta.AICc <- if (length(finite_aic))
        cur$AICc - min(cur$AICc[finite_aic]) else NA_real_
      write.csv(cur,file.path(fold_dir,"training_AICc.csv"),row.names=FALSE)
      write.csv(do.call(rbind,candidate_scores[seq_len(j)]),
                file.path(fold_dir,"candidate_cv_scores.csv"), row.names=FALSE)
      # Release fitted ENMeval models and their model references before any
      # candidate files are deleted. Keep only the tiny saved AICc row.
      rm(trial, z, cur)
      release_candidate(candidate_path)
    }
    unlink(tuning_folder,recursive=TRUE,force=TRUE)
    tab_training <- maxent_bind_candidate_aicc_rows(cand_rows)
    good <- which(is.finite(tab_training$AICc))
    # AICc is the selection criterion. Candidates whose AICc is undefined
    # cannot win; the pooled selector requires finite AICc in every fold.
    delta <- if (length(good)) tab_training$AICc - min(tab_training$AICc[good])
             else rep(NA_real_,nrow(tab_training))
    tab_training$delta.AICc <- delta
    iw <- exp(-0.5 * delta)
    iw[!is.finite(iw)] <- 0
    tab_training$w.AICc <- if (sum(iw)>0) iw / sum(iw) else rep(NA_real_,length(iw))
    if ("w.AIC" %in% names(tab_training)) tab_training$w.AIC <- tab_training$w.AICc
    write.csv(tab_training,file.path(fold_dir,"training_AICc.csv"),row.names=FALSE)
    # Save the complete candidate scores only after all settings finished.
    write.csv(do.call(rbind,candidate_scores),
              file.path(fold_dir,"candidate_cv_scores.csv"),row.names=FALSE)
    required_tuning <- file.path(fold_dir,c("training_AICc.csv","candidate_cv_scores.csv"))
    if (!all(file.exists(required_tuning)))
      stop("Tuning checkpoint refused: missing candidate results")
    tmp_tuned <- tempfile("TUNED_",tmpdir=fold_dir,fileext=".rds")
    saveRDS(list(signature=checkpoint_signature,fold=fold_id,phase="tune",
                 completed=Sys.time()),tmp_tuned)
    if (!file.rename(tmp_tuned,file.path(fold_dir,"TUNED.rds")))
      stop("Could not save tuning checkpoint for fold ",fold_id)
    msg("Fold ",fold_id,": finished training AICc candidates and evaluation diagnostics")
    rm(tab_training,train_draw,bg_train,bg_test,occ_train,occ_test,
       cand,cand_rows,candidate_scores,delta,good)
    collect_model_memory()
    clean_orphaned_terra_files()
  } else {
    # PHASE 2: Fit every geographic fold with the SAME pooled-CV settings.
    # Verify that phase 1 has completed for this exact data/code signature.
    tuned_marker <- file.path(fold_dir,"TUNED.rds")
    if (!file.exists(tuned_marker)) stop("Missing fold tuning checkpoint: ",tuned_marker)
    marker <- readRDS(tuned_marker)
    if (!identical(marker$signature,checkpoint_signature) ||
        !identical(as.integer(marker$fold),as.integer(fold_id)))
      stop("Tuning checkpoint is stale for fold ",fold_id)
    selection_path <- file.path(cvdir,"selected_cv_parameters.csv")
    if (!file.exists(selection_path)) stop("Missing pooled CV selection: ",selection_path)
    selection <- read.csv(selection_path,stringsAsFactors=FALSE)
    if (nrow(selection)!=1L) stop("Expected one globally selected FC/RM")
    fc_selected <- as.character(selection$fc[[1L]])
    rm_selected <- as.numeric(selection$rm[[1L]])
    if (!any(as.character(feature_classes)==fc_selected) ||
        !any(as.numeric(regularization_multipliers)==rm_selected))
      stop("Pooled selection does not belong to candidate grid")
    tab_training <- read.csv(file.path(fold_dir,"training_AICc.csv"),
                             stringsAsFactors=FALSE)
    which_selected <- which(as.character(tab_training$fc)==fc_selected &
      as.numeric(tab_training$rm)==rm_selected)
    if (length(which_selected)!=1L) stop("Selected candidate missing from fold AICc")
    pick <- tab_training[which_selected,,drop=FALSE]
    write.csv(pick,file.path(fold_dir,"training_selected_model.csv"),row.names=FALSE)
    msg("  Global four-fold CV-selected FC=",fc_selected," RM=",rm_selected,
        " (identical settings in every fold)")
    fit_cols <- fold_predictors
    env_fit <- rbind(occ_train[,fit_cols,drop=FALSE],
                     bg_train[,fit_cols,drop=FALSE])
    train_label <- c(rep(1,nrow(occ_train)),rep(0,nrow(bg_train)))
    fit_path <- file.path(fold_dir,"maxnet_fold_model")
    dir.create(fit_path,recursive=TRUE,showWarnings=FALSE)
    fitted <- maxnet_fit(env_fit, train_label, fc_selected, rm_selected)
    fitted$fold_omitted_predictors <- screen$omitted
    fitted$categorical_training_support <-
      c(fitted$categorical_training_support, fold_category_support[
        setdiff(names(fold_category_support), names(fitted$categorical_training_support))])
    saveRDS(fitted,file.path(fit_path,"maxnet_fold_model.rds"))
    maxnet_html_report(fit_path, paste("Spatial block",fold_id,"maxnet fit"),
      fitted,fc_selected,rm_selected,nrow(occ_train),nrow(bg_train))
    p_train <- predict_samples(fitted,occ_train)
    p_test <- predict_samples(fitted,occ_test)
    b_train <- predict_samples(fitted,bg_train)
    b_test <- predict_samples(fitted,bg_test)
    t10 <- as.numeric(stats::quantile(p_train,probs=0.1,na.rm=TRUE,names=FALSE))
    fold_row <- data.frame(
      fold_id=fold_id, selected_fc=fc_selected,selected_rm=rm_selected,
      training_aicc=as.numeric(pick$AICc[[1]]),
      n_train_occ=nrow(occ_train),n_test_occ=nrow(occ_test),
      n_train_bg=nrow(bg_train),n_test_bg=nrow(bg_test),
      auc_train=auc_background(p_train,b_train),
      auc_test=auc_background(p_test,b_test),
      omission_test_10pct=if (any(is.finite(p_test)))
        mean(p_test[is.finite(p_test)] < t10) else NA_real_,
      n_test_occ_evaluable=sum(is.finite(p_test)),
      n_test_bg_evaluable=sum(is.finite(b_test)),
      n_test_occ_unrepresented=sum(!is.finite(p_test)),
      n_test_bg_unrepresented=sum(!is.finite(b_test)),
      train_kde_sd_x_m=train_draw$bandwidth[1],
      train_kde_sd_y_m=train_draw$bandwidth[2],
      train_bg_proposals=train_draw$proposals
    )
    fold_row$auc_diff <- fold_row$auc_train-fold_row$auc_test
    # Original-script Kappa, TSS and CORR semantics, but threshold chosen
    # without access to the withheld test block.
    fold_row <- cbind(fold_row,
      maxent_pb_fold_metrics(p_train, b_train, p_test, b_test))
    if (!any(is.finite(p_test)) || !any(is.finite(b_test)))
      warning("Spatial fold ",fold_id,": no evaluable withheld predictions ",
              "for at least one test class; independent test metrics are NA ",
              "rather than extrapolated to unseen categories.",call.=FALSE)
    # Fold-specific landscape metrics are based on THIS model's full
    # current-condition prediction, never the across-fold ensemble raster.
    # Do not require users to save individual fold GeoTIFFs to get metrics.
    keep_current_fold_map <- isTRUE(make_current_maps) &&
      (isTRUE(spatial_save_fold_tifs) || isTRUE(spatial_make_ensemble_maps))
    current_area_file <- if (keep_current_fold_map)
      file.path(fold_dir, "fold_training_model.tif") else
      file.path(tmp_worker, "fold_current_for_area_metrics.tif")
    current_area_raster <- maxnet_predict_file(
      fitted, env_current[[fit_cols]], current_area_file)
    fold_row <- cbind(fold_row, maxent_fold_range_metrics(
      current_area_raster, t10,
      fold_row$threshold_training_max_sensitivity_specificity[1L]))
    rm(current_area_raster)
    if (!keep_current_fold_map) unlink(current_area_file)
    fold_row$training_10pct_threshold <- t10
    write.csv(data.frame(
      occurrence_id=test_ids, longitude=occ_test$longitude,
      latitude=occ_test$latitude, prediction=p_test, fold_id=fold_id
    ),file.path(fold_dir,"heldout_occurrence_predictions.csv"),row.names=FALSE)
    write.csv(data.frame(
      longitude=bg_test$longitude, latitude=bg_test$latitude,
      prediction=b_test, fold_id=fold_id,
      background_block=if (spatial_test_bg_method == "full")
        spatial_groups$bg.grp else if (spatial_test_bg_method == "shared")
        spatial_groups$bg.grp[test_bg_ids] else rep(fold_id,nrow(bg_test)),
      evaluation_scope=if (spatial_test_bg_method == "full")
        "full_background_pool" else "withheld_block"
    ),file.path(fold_dir,"heldout_background_predictions.csv"),row.names=FALSE)
    # Write only this fold. The controller merges completed checkpoints.
    write.csv(fold_row, file.path(fold_dir,"fold_metrics.csv"),
              row.names = FALSE)
    # The model is fitted and tested. For interpretation, evaluate every
    # spatial-fold model on the same common predictor grid and reference values.
    # Save every raw x/y point so the curves can be reproduced from CSV alone.
    if (isTRUE(spatial_make_response_curves)) {
      maxent_fold_response_data(
        model = fitted, fold_id = fold_id, occ_swd = occ_swd,
        bg_swd = bg_swd, predictor_names = names(env_current),
        categorical_variables = categorical_variables,
        output_dir = fold_dir, selected_fc = fc_selected,
        selected_rm = rm_selected,
        grid_points = spatial_response_grid_points
      )
    }
    # Omit unsupportable withheld categories from derived permutation and
    # jackknife test metrics. Never treat their missing predictions as zeros.
    supported_test_occ <- occ_test[is.finite(p_test),fit_cols,drop=FALSE]
    supported_test_bg <- bg_test[is.finite(b_test),fit_cols,drop=FALSE]
    if (nrow(supported_test_occ) && nrow(supported_test_bg))
      maxnet_fold_permutation(fitted, supported_test_occ,
        supported_test_bg, fold_id, fold_dir, seed=random_seed)
    if (isTRUE(maxnet_make_jackknife)) {
      maxnet_jackknife_table(env_fit, train_label, fc_selected, rm_selected,
        output_dir = fold_dir, fold_id = fold_id,
        test_occ = supported_test_occ,
        test_bg = supported_test_bg,
        response_occ = if (isTRUE(spatial_make_response_curves)) occ_swd else NULL,
        response_bg = if (isTRUE(spatial_make_response_curves)) bg_swd else NULL,
        response_grid_points = spatial_response_grid_points)
    }
    if (isTRUE(spatial_make_response_curves) && !isTRUE(maxnet_make_jackknife)) {
      maxent_fit_univariate_response_data(
        env_fit, train_label, fold_id = fold_id,
        reference_occ = occ_swd, reference_bg = bg_swd,
        output_dir = fold_dir, selected_fc = fc_selected,
        selected_rm = rm_selected,
        grid_points = spatial_response_grid_points)
    }
    if (isTRUE(spatial_save_fold_tifs) || isTRUE(spatial_make_ensemble_maps)) {
      if (isTRUE(make_current_maps)) {
        current_dest <- file.path(fold_dir, "fold_training_model.tif")
        if (!file.exists(current_dest)) {
          fold_prediction <- maxnet_predict_file(
            fitted, env_current[[fit_cols]], current_dest)
          rm(fold_prediction)
        }
      }
      if (!is.null(env_future) && isTRUE(make_future_maps)) {
        fold_prediction_future <- maxnet_predict_file(
          fitted, env_future[[fit_cols]], file.path(fold_dir, "fold_training_model_future.tif"))
        rm(fold_prediction_future)
      }
    }
    # Remove objects for current spatial fold. Model results / held-out
    # predictions / training-only AICc are saved before proceeding.
    rm(fitted, env_fit, train_label, tab_training, train_draw,
       bg_train, bg_test, occ_train, occ_test,
       p_train, p_test, b_train, b_test)
    # The fold's results are already written; drop its other intermediates.
    rm(fold_row, pick, fit_cols)
    collect_model_memory()
    clean_orphaned_terra_files()
  }
}

if (identical(worker_phase,"fit")) {
# All requested outputs must exist BEFORE writing a completion checkpoint.
fold_dir <- file.path(cvdir,paste0("fold_",requested_fold))
required_outputs <- file.path(fold_dir,c(
  "training_AICc.csv","candidate_cv_scores.csv","training_selected_model.csv",
  "fold_metrics.csv","heldout_occurrence_predictions.csv",
  "heldout_background_predictions.csv"))
if (isTRUE(maxnet_make_jackknife))
  required_outputs <- c(required_outputs, file.path(fold_dir, "maxnet_jackknife_results.csv"))
if (!all(file.exists(required_outputs)))
  stop("Cannot mark fold complete: expected fold outputs missing")
# Write checkpoint atomically, only AFTER successful evaluation and data export.
checkpoint <- list(signature=checkpoint_signature,fold=requested_fold,
                   completed=Sys.time(),exit_status="success")
temp_done <- tempfile("DONE_",tmpdir=fold_dir,fileext=".rds")
saveRDS(checkpoint,temp_done)
if (!file.rename(temp_done,file.path(fold_dir,"DONE.rds")))
  stop("Could not finalize fold checkpoint: ",fold_dir)
msg("Fold ",requested_fold," complete; terminating this R process.")

}
