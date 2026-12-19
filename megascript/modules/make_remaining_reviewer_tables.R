# =============================================================================
# HAWAI'I MEGASCRIPT: OUTSTANDING REVIEWER-REQUESTED TABLES (READ-ONLY)
# =============================================================================
# This is a REPORTING stage. It does NOT refit models, resample backgrounds,
# change model settings, alter the manuscript, or recompute spatial folds.
# Run via run_hawaii_megascript.R (working directory: megascript/paper_outputs/
# reviewer_required_tables). Outputs are under publication_tables/.
# Requirements: base R. Optional: pdflatex, pdfcrop, pdftoppm for PDF/PNG.
# Existing Jenks area, univariate test gain, and Pearson/VIF supplements are
# produced by other UNMODIFIED megascript stages; do not duplicate them here.
# =============================================================================
options(stringsAsFactors=FALSE)
stage_dir <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
mega_dir <- dirname(dirname(stage_dir))
manifest_path <- file.path(mega_dir,"paper_outputs","model_run_directory_manifest.csv")
if (!file.exists(manifest_path)) stop("Missing run manifest: ", manifest_path,
                                      ". Run run_hawaii_megascript.R first.")
out_dir <- file.path(stage_dir,"publication_tables")
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
manifest <- utils::read.csv(manifest_path,stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(all(c("species","scenario","results_dir") %in% names(manifest)))
manifest$species <- tolower(as.character(manifest$species))
manifest$scenario <- tolower(as.character(manifest$scenario))
manifest$key <- paste(manifest$species,manifest$scenario,sep="|")
expected <- as.vector(outer(c("abscessus","chelonae","chimaera","gordonae"),
                            c("climate","all"),paste,sep="|"))
if (nrow(manifest)!=8L || anyDuplicated(manifest$key) || !setequal(expected,manifest$key))
  stop("Expected exactly eight unique species/scenario runs, found: ",
       paste(manifest$key,collapse=", "))
manifest <- manifest[match(expected,manifest$key),,drop=FALSE]

# Audit flags explicitly distinguish unavailable evidence from recorded values.
audit <- data.frame(model=character(),evidence=character(),status=character(),
                    detail=character(),source=character(),stringsAsFactors=FALSE)
flag <- function(model, evidence, status, detail="", source="") {
  audit[nrow(audit)+1L,] <<- list(model,evidence,status,detail,source)
}
read_saved <- function(path,required=FALSE) {
  if (!file.exists(path)) {
    if (required) stop("Missing required spatial validation file: ",path)
    return(NULL)
  }
  tryCatch(utils::read.csv(path,check.names=FALSE,stringsAsFactors=FALSE,
                           na.strings=c("", "NA", "NaN")),
           error=function(e) stop("Cannot parse ",path,": ",conditionMessage(e)))
}
match_column <- function(dat, aliases) {
  if (is.null(dat)) return(NULL)
  # IMPORTANT: case-fold BEFORE stripping punctuation. Otherwise uppercase
  # identifiers (e.g. CORR and TSS) BOTH normalize to the empty string,
  # silently causing the TSS column to be read as CORR.
  normalize <- function(z) gsub("[^a-z0-9]", "", tolower(as.character(z)))
  existing <- normalize(names(dat))
  for (alias in normalize(aliases)) {
    matched <- which(existing == alias)
    if (length(matched) > 1L)
      stop("Ambiguous source columns for '", alias, "': ",
           paste(names(dat)[matched], collapse=", "),
           ". Refusing to guess a metric column.")
    if (length(matched) == 1L) return(dat[[matched]])
  }
  NULL
}
first_value <- function(dat, aliases, default=NA_character_) {
  z <- match_column(dat, aliases)
  if (is.null(z) || !length(z) || is.na(z[1L])) default else as.character(z[1L])
}
num_one <- function(x) {
  z <- suppressWarnings(as.numeric(x))
  if (length(z) && is.finite(z[1L])) z[1L] else NA_real_
}
first_num <- function(dat, aliases) num_one(first_value(dat,aliases))
stat <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  if (!length(y) || any(!is.finite(y))) return(c(mean=NA_real_,sd=NA_real_))
  c(mean=mean(y),sd=if (length(y)>1L) stats::sd(y) else NA_real_)
}
fmt <- function(x, digits=4L) {
  ifelse(is.finite(x),sprintf(paste0("%.",digits,"f"),x),"NA")
}
mean_sd <- function(x, digits=4L) {
  s <- stat(x)
  if (anyNA(s)) return("Not available")
  paste0(fmt(s[1L],digits)," +/- ",fmt(s[2L],digits))
}
get_saved_setting <- function(dat, key, default=NA_character_) {
  p <- match_column(dat,c("parameter","setting","name"))
  v <- match_column(dat,c("value","setting_value"))
  if (is.null(p)||is.null(v)) return(default)
  z <- which(tolower(trimws(as.character(p)))==tolower(key))
  if (!length(z) || is.na(v[z[1L]])) return(default)
  as.character(v[z[1L]])
}
run_summary_value <- function(lines, name) {
  if (is.null(lines)) return(NA_character_)
  hit <- grep(paste0("^",name,":"), lines,ignore.case=TRUE)
  if (!length(hit)) return(NA_character_)
  trimws(sub("^[^:]*:","",lines[hit[1L]]))
}
count_status <- function(x, status) {
  if (is.null(x)) return(NA_integer_)
  sum(as.character(x)==status, na.rm=TRUE)
}
scenario_label <- function(x) ifelse(x=="climate","Climate only","Climate + SPECTRE")

# Human-readable predictor labels for publication Table S6. These are explicit,
# previously documented WorldClim/SPECTRE layer-to-name mappings. Never infer
# an unknown layer name from its numeric identifier.
predictor_name_lookup <- c(
  bio1="Annual mean temperature",
  bio2="Mean diurnal range",
  bio3="Isothermality",
  bio4="Temperature seasonality",
  bio5="Maximum temperature of warmest month",
  bio6="Minimum temperature of coldest month",
  bio7="Temperature annual range",
  bio8="Mean temperature of wettest quarter",
  bio9="Mean temperature of driest quarter",
  bio10="Mean temperature of warmest quarter",
  bio11="Mean temperature of coldest quarter",
  bio12="Annual precipitation",
  bio13="Precipitation of wettest month",
  bio14="Precipitation of driest month",
  bio15="Precipitation seasonality",
  bio16="Precipitation of wettest quarter",
  bio17="Precipitation of driest quarter",
  bio18="Precipitation of warmest quarter",
  bio19="Precipitation of coldest quarter",
  spectre_layer_1_matched="Mining area",
  spectre_layer_2_matched="Hazard potential",
  spectre_layer_3_matched="Human population density",
  spectre_layer_4_matched="Built area",
  spectre_layer_5_matched="Road density",
  spectre_layer_6_matched="Human footprint",
  spectre_layer_7_matched="Impact area",
  spectre_layer_8_matched="Human modification",
  spectre_layer_9_matched="Human biomes",
  spectre_layer_10_matched="Fire occurrence",
  spectre_layer_11_matched="Cropland cover",
  spectre_layer_12_matched="Cropland cover (IIASA)",
  spectre_layer_13_matched="Livestock biomass",
  spectre_layer_14_matched="Forest loss",
  spectre_layer_15_matched="Forest trend",
  spectre_layer_16_matched="NPP carbon",
  spectre_layer_17_matched="NPP carbon percentage",
  spectre_layer_18_matched="Nighttime lights",
  spectre_layer_19_matched="Fertilizer application",
  spectre_layer_20_matched="Temperature trend",
  spectre_layer_21_matched="Temperature trend significance",
  spectre_layer_22_matched="Climate extremes",
  spectre_layer_23_matched="Climate velocity",
  spectre_layer_24_matched="Aridity trend"
)
# Normalize capitalization/optional underscore: bio_1 -> bio1, but do not
# strip arbitrary layer suffixes or silently map unknown variables.
lookup_predictor <- function(id) {
  key <- tolower(trimws(as.character(id)))
  key <- sub("^bio_([0-9]+)$", "bio\\1", key)
  val <- unname(predictor_name_lookup[key])
  if (is.na(val)) return(NA_character_)
  val
}
# A transparent crosswalk (all raster IDs plus printed labels) accompanies S6.
make_published_S6 <- function(raw, audit_flag) {
  ids <- lapply(raw$predictors, function(z) {
    if (is.na(z) || grepl("^UNVERIFIED", z)) character() else trimws(strsplit(z, ",", fixed=TRUE)[[1L]])
  })
  names(ids) <- paste(raw$species,raw$scenario,sep="|")
  all_ids <- unique(unlist(ids, use.names=FALSE))
  lookup <- vapply(all_ids,lookup_predictor,character(1L))
  missing_ids <- all_ids[is.na(lookup)]
  if (length(missing_ids)) {
    audit_flag("S6","predictor_name_crosswalk","UNMAPPED",
               paste("No approved publication label for:",paste(missing_ids,collapse=", ")))
  }
  crosswalk <- data.frame(raster_identifier=all_ids,
                          predictor_name=ifelse(is.na(lookup),paste0("UNMAPPED: ",all_ids),lookup),
                          stringsAsFactors=FALSE)
  # Do not collapse separate species if a saved inventory differs. Missing
  # input is not treated as evidence that predictors were shared.
  complete <- all(nzchar(raw$predictors)) &&
    !any(grepl("^UNVERIFIED",raw$predictors)) &&
    all(is.finite(raw$n_predictors)) &&
    all(vapply(ids,length,integer(1L))==raw$n_predictors)
  by_scenario <- split(seq_len(nrow(raw)),raw$scenario)
  shared <- complete && length(by_scenario)==2L &&
    all(vapply(by_scenario,function(ii) {
      identical_size <- length(ii)==4L
      unique_species <- length(unique(raw$species[ii]))==4L
      same_set <- length(unique(vapply(ids[ii],function(x) paste(sort(x),collapse="|"),character(1L))))==1L
      identical_size && unique_species && same_set
    },logical(1L)))
  if (!shared) {
    audit_flag("S6","shared_predictor_sets","NOT_IDENTICAL",
               "Predictor sets differ or records are missing: S6 retains per-model rows rather than claiming a shared set")
  }
  indices <- if (shared) vapply(by_scenario,function(ii) ii[1L],integer(1L)) else seq_len(nrow(raw))
  # Preserve the order of first appearance in the save-file inventories.
  # Climate before combined scenario in the published table.
  if (shared) indices <- indices[order(match(raw$scenario[indices],c("Climate only","Climate + SPECTRE")))]
  publ <- lapply(indices,function(i) {
    these <- ids[[i]]
    labels <- vapply(these,lookup_predictor,character(1L))
    labels[is.na(labels)] <- paste0("UNMAPPED: ",these[is.na(labels)])
    data.frame(Species=if (shared) "All four species" else raw$species[i],
               Scenario=if (raw$scenario[i]=="Climate only") "Climate" else raw$scenario[i],
               `Predictors n`=raw$n_predictors[i],
               `Predictor names`=if (length(labels)) paste(labels,collapse="; ") else "UNVERIFIED",
               check.names=FALSE,stringsAsFactors=FALSE)
  })
  list(table=do.call(rbind,publ),crosswalk=crosswalk,shared=shared)
}

occ_rows <- list(); tune_rows <- list(); fold_rows <- list()
performance_rows <- list(); predictors_rows <- list(); area_rows <- list()
metric_by_fold_rows <- list(); metric_numeric_rows <- list(); uncertainty_map_rows <- list()
tss_audit_rows <- list()
for (i in seq_len(nrow(manifest))) {
  rec <- manifest[i,,drop=FALSE]
  model <- as.character(rec$key)
  rd <- as.character(rec$results_dir)
  sp <- file.path(rd,"spatial_cv")
  # Inventory existing spatial-fold ensemble uncertainty rasters, without
  # reading/resampling/altering them. Raster contribution counts matter.
  ens <- file.path(sp,"ensemble_maps")
  uncertainty_map_rows[[i]] <- data.frame(
    species=paste("M.",rec$species),scenario=scenario_label(rec$scenario),
    mean_map=file.path(ens,"spatialblock_predmaxavg.tif"),
    SD_map=file.path(ens,"spatialblock_predmaxsd.tif"),
    per_cell_nfolds=file.path(ens,"spatialblock_predmaxn_folds.tif"),
    mean_exists=file.exists(file.path(ens,"spatialblock_predmaxavg.tif")),
    SD_exists=file.exists(file.path(ens,"spatialblock_predmaxsd.tif")),
    nfold_exists=file.exists(file.path(ens,"spatialblock_predmaxn_folds.tif")),
    stringsAsFactors=FALSE)
  if (!file.exists(file.path(ens,"spatialblock_predmaxsd.tif")))
    flag(model,"spatial_SD_map","NOT_FOUND",
         "An SD map was not found in the standard spatial ensemble output directory; not regenerated.",ens)
  src <- file.path(rd,"occurrence_record_validation.csv")
  validation <- read_saved(src)
  count_file <- file.path(rd,"occurrence_validation_summary.csv")
  validation_counts <- read_saved(count_file)
  occ_swd_file <- file.path(rd,"occurrence_swd.csv")
  bg_swd_file <- file.path(rd,"background_swd.csv")
  occ_swd <- read_saved(occ_swd_file)
  bg_swd <- read_saved(bg_swd_file)
  if (is.null(validation)) flag(model,"original_occurrence_record_audit","MISSING",
    "Raw and coordinate counts cannot be recovered from the retained SWD alone.",src)
  if (is.null(occ_swd)) flag(model,"retained_occurrences","MISSING",
    "Missing occurrence_swd.csv",occ_swd_file)
  if (is.null(bg_swd)) flag(model,"background_points","MISSING",
    "Missing background_swd.csv",bg_swd_file)
  statuses <- match_column(validation,c("status"))
  if (is.null(statuses)) statuses <- match_column(validation_counts,c("status"))
  raw_n <- if (is.null(validation)) NA_integer_ else nrow(validation)
  retained_n <- if (is.null(occ_swd)) NA_integer_ else nrow(occ_swd)
  retained_by_audit <- if (!is.null(validation)) count_status(statuses,"retained") else NA_integer_
  excluded_same_cell <- if (!is.null(validation))
    count_status(statuses,"duplicate_raster_cell") else NA_integer_
  excluded_other <- if (is.null(validation)) NA_integer_ else
    sum(!is.na(statuses) & !statuses %in% c("retained","duplicate_raster_cell"))
  # Distinct valid numeric input coordinates, BEFORE raster-cell deduplication.
  distinct_coords <- NA_integer_
  if (!is.null(validation)) {
    xx <- match_column(validation,c("original_x"))
    yy <- match_column(validation,c("original_y"))
    if (!is.null(xx) && !is.null(yy)) {
      xnum <- suppressWarnings(as.numeric(xx)); ynum <- suppressWarnings(as.numeric(yy))
      good <- is.finite(xnum) & is.finite(ynum) &
        as.character(statuses)!="invalid_input_coordinates"
      distinct_coords <- nrow(unique(data.frame(x=xnum[good],y=ynum[good])))
    } else flag(model,"unique_original_coordinates","MISSING_COLUMNS",
                "Original X/Y columns absent in occurrence audit",src)
  }
  if (is.finite(retained_n) && is.finite(retained_by_audit) && retained_n!=retained_by_audit)
    flag(model,"occurrence_counts","CONFLICT",
         paste("SWD rows",retained_n,"but audit retained",retained_by_audit),src)
  if (is.finite(raw_n) && is.finite(excluded_same_cell) && is.finite(excluded_other) &&
      is.finite(retained_by_audit) &&
      raw_n != excluded_same_cell+excluded_other+retained_by_audit)
    flag(model,"occurrence_counts","CONFLICT","Exclusion counts do not sum to raw input",src)
  bg_summary_path <- file.path(rd,"background_sampling_summary.csv")
  bg_summary <- read_saved(bg_summary_path)
  if (is.null(bg_summary)) flag(model,"background_sampling_metadata","MISSING",
                                "Cannot confirm background strategy",bg_summary_path)
  bg_count <- if (!is.null(bg_swd)) nrow(bg_swd) else NA_integer_
  bg_method <- get_saved_setting(bg_summary,"sampling_method")
  bg_effective <- get_saved_setting(bg_summary,"effective_sampling_method")
  if (is.na(bg_method) && !is.na(bg_effective)) bg_method <- bg_effective
  if (!is.na(bg_method) && !is.na(bg_effective) && bg_method!=bg_effective)
    bg_method <- paste(bg_method,bg_effective,sep=" / ")
  if (is.na(bg_method)) flag(model,"background_method","UNVERIFIED",
                                "Missing method in background sampling summary",bg_summary_path)
  if (!is.na(get_saved_setting(bg_summary,"sampled_background"))) {
    bmeta <- num_one(get_saved_setting(bg_summary,"sampled_background"))
    if (is.finite(bg_count) && is.finite(bmeta) && bg_count!=bmeta)
      flag(model,"background_count","CONFLICT","SWD and sampling summary disagree",bg_summary_path)
  }

  selected_path <- file.path(rd,"selected_model.csv")
  selected <- read_saved(selected_path)
  pooled_path <- file.path(sp,"selected_cv_parameters.csv")
  pooled <- read_saved(pooled_path)
  fc <- first_value(pooled,c("fc","selected_fc"))
  rm <- first_num(pooled,c("rm","selected_rm"))
  if (is.na(fc)) fc <- first_value(selected,c("fc","selected_fc"))
  if (!is.finite(rm)) rm <- first_num(selected,c("rm","selected_rm"))
  fc2 <- first_value(selected,c("fc","selected_fc"))
  rm2 <- first_num(selected,c("rm","selected_rm"))
  if (!is.na(fc) && !is.na(fc2) && fc!=fc2) flag(model,"FC_selection","CONFLICT",
          paste("spatial selection",fc,"but final model",fc2),selected_path)
  if (is.finite(rm) && is.finite(rm2) && !isTRUE(all.equal(rm,rm2)))
    flag(model,"RM_selection","CONFLICT",
         paste("spatial selection",rm,"but final model",rm2),selected_path)
  selection_method <- first_value(selected,c("selection_method"))
  if (is.na(selection_method)) selection_method <- first_value(pooled,c("selection_metric"))
  if (is.na(fc)||!is.finite(rm)) flag(model,"FC_RM_selection","MISSING",
                                     "Selected model FC/RM not verified",pooled_path)
  # Verify that the selected model truly minimizes the saved mean training
  # delta AICc across *eligible* spatial-fold candidates. No test AUC selection.
  candidate_path <- file.path(sp,"candidate_cv_summary.csv")
  candidates <- read_saved(candidate_path)
  if (is.null(candidates)) {
    flag(model,"candidate_tuning_audit","MISSING",
         "Cannot independently verify minimum mean training delta AICc",candidate_path)
  } else {
    cx <- match_column(candidates,c("fc"))
    rx <- match_column(candidates,c("rm"))
    dx <- match_column(candidates,c("mean_delta_AICc","mean_delta_aicc"))
    eligible <- match_column(candidates,c("eligible"))
    if (is.null(cx)||is.null(rx)||is.null(dx)||is.null(eligible)) {
      flag(model,"candidate_tuning_audit","MISSING_COLUMNS",
           "Need FC, RM, eligible and mean training delta AICc",candidate_path)
    } else {
      e <- tolower(as.character(eligible)) %in% c("true","t","1")
      valid <- which(e & is.finite(suppressWarnings(as.numeric(dx))))
      chosen <- which(as.character(cx)==fc &
                      abs(suppressWarnings(as.numeric(rx))-rm) < 1e-8)
      if (!length(valid) || length(chosen)!=1L || !chosen %in% valid ||
          as.numeric(dx[chosen]) > min(as.numeric(dx[valid]))+1e-7)
        flag(model,"candidate_tuning_audit","CONFLICT",
             "Selected FC/RM is not the eligible lowest mean training delta AICc candidate",
             candidate_path)
    }
  }
  if (!is.na(selection_method) && !grepl("training.*aicc|training.*aic|mean.*train",selection_method,ignore.case=TRUE))
    flag(model,"selection_criterion","CHECK",
         paste("Unexpected selection method:",selection_method),selected_path)

  # Critical: only use saved SPATIAL folds, never substitute random-CV or
  # full-data training metrics. Four completed unique blocks are mandatory.
  fold_file <- file.path(sp,"fold_metrics.csv")
  byfold <- read_saved(fold_file)
  good_folds <- !is.null(byfold) && nrow(byfold)==4L &&
    "fold_id" %in% names(byfold) && !anyNA(byfold$fold_id) &&
    !anyDuplicated(as.character(byfold$fold_id))
  if (!good_folds) {
    flag(model,"spatial_fold_metrics","MISSING_OR_INCOMPLETE",
         "Four unique completed spatial-block rows required; never use auto CV",fold_file)
  } else {
    if (!is.na(fc) && "selected_fc" %in% names(byfold) &&
        any(as.character(byfold$selected_fc)!=fc,na.rm=TRUE))
      flag(model,"fold_FC","CONFLICT","Fold and chosen FC differ",fold_file)
    if (is.finite(rm) && "selected_rm" %in% names(byfold) &&
        any(abs(as.numeric(byfold$selected_rm)-rm)>1e-8,na.rm=TRUE))
      flag(model,"fold_RM","CONFLICT","Fold and chosen RM differ",fold_file)
    ntr <- match_column(byfold,c("n_train_occ"))
    nte <- match_column(byfold,c("n_test_occ"))
    if (is.null(ntr)||is.null(nte))
      flag(model,"spatial_fold_counts","MISSING_COLUMNS",
           "Training/test occurrence counts absent from saved fold metrics",fold_file)
    if (!is.null(ntr)&&!is.null(nte) && is.finite(retained_n) &&
        any(as.numeric(ntr)+as.numeric(nte)!=retained_n,na.rm=TRUE))
      flag(model,"fold_occurrence_partition","CONFLICT",
           "Train + test occurrence counts do not equal final occurrence count",fold_file)
    for (j in seq_len(nrow(byfold))) {
      fold_rows[[length(fold_rows)+1L]] <- data.frame(
        species=paste("M.",rec$species),scenario=scenario_label(rec$scenario),
        fold=as.character(byfold$fold_id[j]),
        train_occ=if (is.null(ntr)) NA_integer_ else as.integer(ntr[j]),
        withheld_occ=if (is.null(nte)) NA_integer_ else as.integer(nte[j]),
        train_background=if (is.null(match_column(byfold,c("n_train_bg")))) NA_integer_
                         else as.integer(match_column(byfold,c("n_train_bg"))[j]),
        evaluation_background=if (is.null(match_column(byfold,c("n_test_bg")))) NA_integer_
                         else as.integer(match_column(byfold,c("n_test_bg"))[j]),
        evaluable_test_occ=if (is.null(match_column(byfold,c("n_test_occ_evaluable")))) NA_integer_
                         else as.integer(match_column(byfold,c("n_test_occ_evaluable"))[j]),
        stringsAsFactors=FALSE)
    }
  }
  n_folds <- if (good_folds) nrow(byfold) else NA_integer_
  occ_rows[[i]] <- data.frame(species=paste("M.",rec$species),scenario=scenario_label(rec$scenario),
     raw_input=raw_n, unique_input_coordinates=distinct_coords,
     excluded_duplicate_raster_cells=excluded_same_cell,
     other_exclusions=excluded_other, retained_raster_cells=retained_n,
     spatial_blocks=n_folds, background_locations=bg_count,
     stringsAsFactors=FALSE)

  summary_file <- file.path(rd,"run_summary.txt")
  run_lines <- if (file.exists(summary_file)) readLines(summary_file,warn=FALSE) else NULL
  aicc_clamp <- run_summary_value(run_lines,"AICc clamping to sampled predictor ranges")
  if (is.na(aicc_clamp)) flag(model,"AICc_clamping","UNVERIFIED",
                             "Could not verify AICc-clamping setting",summary_file)
  # Do NOT mistake AICc training clamping for extrapolation/clamping of maps.
  tune_rows[[i]] <- data.frame(species=paste("M.",rec$species),scenario=scenario_label(rec$scenario),
    selected_fc=fc,selected_rm=rm,
    mean_training_delta_AICc=first_num(pooled,c("mean_delta_AICc","mean_delta_aicc")),
    selection_rule=selection_method,
    background_count=bg_count,background_method=bg_method,
    AICc_clamping=aicc_clamp,prediction_clamping="Not recorded",
    prediction_extrapolation="Not recorded",prevalence="Not recorded",
    output_transform="cloglog (pipeline)",validation="4 spatial blocks",
    stringsAsFactors=FALSE)
  if (!is.null(run_lines)) {
    method_saved <- run_summary_value(run_lines,"Validation method")
    if (!is.na(method_saved) && method_saved!="spatial_cv")
      flag(model,"validation_method","CONFLICT",
           paste("run summary reports",method_saved,"rather than spatial_cv"),summary_file)
  }
  flag(model,"prevalence_and_map_extrapolation","NEEDS_SOURCE_CONFIRMATION",
       "Not evidenced by saved run_summary; inspect archived exact fitting/prediction configuration before manuscript claims.",
       summary_file)
  # 2026-11-08: Reconcile the saved TSS against independently recalculated
  # scores; NEVER silently use a corrupt parent/publication TSS column.
  # Individual fold checkpoints are inspected to locate the first divergence.
  # This function does not change ANY source model or publication CSV.
  reconcile_fold_tss <- function(byfold, rd, model) {
    near <- function(a,b,tol=1e-8) is.finite(a) && is.finite(b) && abs(a-b)<=tol
    scalar <- function(dat, keys, row=1L) {
      z <- match_column(dat, keys)
      if (is.null(z) || length(z)<row) return(NA_real_)
      num_one(z[row])
    }
    modification <- function(path) {
      if (!file.exists(path)) return(NA_character_)
      format(file.info(path)$mtime, '%Y-%m-%d %H:%M:%S %Z')
    }
    pub_path <- file.path(rd,"publication_outputs","metrics_table.csv")
    pub <- read_saved(pub_path)
    parent_file <- file.path(rd,"spatial_cv","fold_metrics.csv")
    checked <- rep(NA_real_,nrow(byfold))
    for (ii in seq_len(nrow(byfold))) {
      fold_id <- as.character(byfold$fold_id[ii])
      folder <- file.path(rd,"spatial_cv",paste0("fold_",fold_id))
      checkpoint_path <- file.path(folder,"fold_metrics.csv")
      occ_file <- file.path(folder,"heldout_occurrence_predictions.csv")
      bg_file <- file.path(folder,"heldout_background_predictions.csv")
      child <- read_saved(checkpoint_path)
      po <- read_saved(occ_file)
      pb <- read_saved(bg_file)
      occ_p <- match_column(po,c("prediction"))
      bg_p <- match_column(pb,c("prediction"))
      if (!is.null(occ_p)) occ_p <- suppressWarnings(as.numeric(occ_p))
      if (!is.null(bg_p)) bg_p <- suppressWarnings(as.numeric(bg_p))
      if (!is.null(occ_p)) occ_p <- occ_p[is.finite(occ_p)]
      if (!is.null(bg_p)) bg_p <- bg_p[is.finite(bg_p)]
      thr <- scalar(byfold,c("threshold_training_max_sensitivity_specificity"),ii)
      child_thr <- scalar(child,c("threshold_training_max_sensitivity_specificity"))
      parent_tss <- scalar(byfold,c("TSS"),ii)
      parent_cor <- scalar(byfold,c("CORR","COR"),ii)
      child_tss <- scalar(child,c("TSS"))
      child_cor <- scalar(child,c("CORR","COR"))
      pub_idx <- integer()
      if (!is.null(pub) && "statistic" %in% names(pub))
        pub_idx <- which(tolower(trimws(as.character(pub$statistic))) ==
          tolower(paste0("fold_",fold_id)))
      pub_tss <- if (length(pub_idx)==1L) scalar(pub,c("TSS"),pub_idx) else NA_real_
      pub_cor <- if (length(pub_idx)==1L) scalar(pub,c("CORR","COR"),pub_idx) else NA_real_
      n_occ <- if (is.null(occ_p)) 0L else length(occ_p)
      n_bg <- if (is.null(bg_p)) 0L else length(bg_p)
      n_occ_saved <- scalar(byfold,c("n_test_occ_evaluable"),ii)
      n_bg_saved <- scalar(byfold,c("n_test_bg_evaluable"),ii)
      count_match <- (!is.finite(n_occ_saved) || n_occ_saved==n_occ) &&
                     (!is.finite(n_bg_saved) || n_bg_saved==n_bg)
      threshold_match <- !is.finite(child_thr) || near(child_thr,thr,1e-10)
      can_recalculate <- n_occ>0L && n_bg>0L && is.finite(thr) &&
                         count_match && threshold_match
      sensitivity <- specificity <- independent <- independent_cor <-
        independent_kappa <- NA_real_
      if (can_recalculate) {
        # EXACT class boundaries used by maxent_pb_apply_threshold():
        # predicted presence if > training threshold; background otherwise.
        sensitivity <- mean(occ_p > thr)
        specificity <- mean(bg_p <= thr)
        independent <- sensitivity + specificity - 1
        scores <- c(occ_p,bg_p)
        labels <- c(rep(1,n_occ),rep(0,n_bg))
        independent_cor <- if (length(unique(scores))>1L)
          stats::cor(labels,scores) else NA_real_
        tp <- sum(occ_p>thr); fn <- n_occ-tp
        fp <- sum(bg_p>thr); tn <- n_bg-fp
        nn <- tp+fn+fp+tn
        observed <- (tp+tn)/nn
        expected <- ((tp+fp)*(tp+fn)+(fn+tn)*(fp+tn))/(nn*nn)
        independent_kappa <- if ((1-expected)>1e-12)
          (observed-expected)/(1-expected) else NA_real_
        checked[ii] <- independent
      }
      saved_sens <- scalar(byfold,c("sensitivity_test"),ii)
      saved_spec <- scalar(byfold,c("specificity_background_test"),ii)
      saved_kappa <- scalar(byfold,c("Kappa"),ii)
      parent_matches <- near(parent_tss,independent)
      pub_matches <- near(pub_tss,independent)
      child_matches <- near(child_tss,independent)
      parent_equals_cor <- near(parent_tss,parent_cor,1e-12)
      child_equals_cor <- near(child_tss,child_cor,1e-12)
      saved_component_matches <- (!is.finite(saved_sens) || near(saved_sens,sensitivity)) &&
        (!is.finite(saved_spec) || near(saved_spec,specificity))
      kappa_matches <- !is.finite(saved_kappa) || near(saved_kappa,independent_kappa)
      cor_matches <- !is.finite(parent_cor) || near(parent_cor,independent_cor)
      diagnosis <- if (!can_recalculate) "UNVERIFIED_MISSING_OR_CONFLICTING_INPUT" else
        if (parent_matches && child_matches && pub_matches) "CONSISTENT_ALL_SOURCES" else
        if (child_matches && !parent_matches) "PARENT_AGGREGATION_OR_STALE_PARENT" else
        if (child_matches && parent_matches && !pub_matches) "PUBLICATION_EXPORT_OR_STALE_COPY" else
        if (!child_matches && parent_matches) "INDIVIDUAL_CHECKPOINT_STALE_OR_CHANGED" else
        if (parent_equals_cor || child_equals_cor) "TSS_COR_COLUMN_SUBSTITUTION_POSSIBLE" else
        if (!saved_component_matches || !kappa_matches || !cor_matches)
           "SAVED_PREDICTIONS_AND_METRICS_MAY_BE_FROM_DIFFERENT_RUNS" else
           "TSS_FIELD_DISAGREES_WITH_COMPONENTS"
      status <- if (!can_recalculate) "UNVERIFIED" else
        if (!saved_component_matches || !kappa_matches || !cor_matches)
          "SAVED_DIAGNOSTICS_CONFLICT" else
        if (parent_matches && pub_matches && (is.null(child) || child_matches))
          "VERIFIED" else "RECALCULATED_SOURCE_MISMATCH"
      if (status=="UNVERIFIED")
        flag(model,"TSS_heldout_recalculation","UNVERIFIED",
             paste("fold",fold_id,diagnosis,
               "count match",count_match,"threshold match",threshold_match),
             paste(occ_file,bg_file,sep="; "))
      else if (status!="VERIFIED")
        flag(model,"TSS_heldout_recalculation",status,
             paste("fold",fold_id,"parent",parent_tss,"publication",pub_tss,
                   "checkpoint",child_tss,"independent",independent,diagnosis),
             parent_file)
      tss_audit_rows[[length(tss_audit_rows)+1L]] <<- data.frame(
        model=model,fold_id=fold_id,status=status,diagnosis=diagnosis,
        parent_TSS=parent_tss,publication_TSS=pub_tss,
        individual_checkpoint_TSS=child_tss,
        parent_COR=parent_cor,publication_COR=pub_cor,
        individual_checkpoint_COR=child_cor,
        independently_recalculated_TSS=independent,
        independently_recalculated_COR=independent_cor,
        independently_recalculated_Kappa=independent_kappa,
        recalculated_sensitivity=sensitivity,recalculated_specificity=specificity,
        parent_sensitivity=saved_sens,parent_specificity=saved_spec,
        parent_Kappa=saved_kappa,
        parent_TSS_equals_COR=parent_equals_cor,
        checkpoint_TSS_equals_COR=child_equals_cor,
        parent_TSS_matches_independent=parent_matches,
        publication_TSS_matches_independent=pub_matches,
        checkpoint_TSS_matches_independent=child_matches,
        parent_sensitivity_specificity_match=saved_component_matches,
        parent_Kappa_matches=kappa_matches,parent_COR_matches=cor_matches,
        n_evaluable_heldout_occ=n_occ,n_evaluable_background=n_bg,
        saved_n_occ=n_occ_saved,saved_n_bg=n_bg_saved,
        counts_consistent=count_match,
        parent_training_threshold=thr,checkpoint_training_threshold=child_thr,
        thresholds_consistent=threshold_match,
        parent_modified=modification(parent_file),
        checkpoint_modified=modification(checkpoint_path),
        publication_modified=modification(pub_path),
        heldout_occ_modified=modification(occ_file),
        heldout_bg_modified=modification(bg_file),
        stringsAsFactors=FALSE)
    }
    checked
  }
  if (good_folds) {
    # Use independently recovered TSS only in this reporting run. Original
    # source files remain untouched and all differences remain in the audit.
    byfold$TSS <- reconcile_fold_tss(byfold, rd, model)
    # Internal guard: table-export lookups must retrieve the replaced TSS
    # column, never CORR or any other metric. No numerical result is fixed.
    selected_tss <- match_column(byfold, c("TSS"))
    if (is.null(selected_tss) ||
        !identical(as.numeric(selected_tss), as.numeric(byfold[["TSS"]])))
      stop("TSS column-selection failed for ", model,
           ": column matcher does not return the actual TSS field.")
    if (all(is.finite(byfold$TSS)))
      flag(model,"TSS_independent_source","RECALCULATED",
           "All four fold TSS scores recomputed from saved withheld predictions and training thresholds; see TSS audit.",
           fold_file)
    else
      flag(model,"TSS_independent_source","UNVERIFIED",
           "At least one fold could not be independently recalculated; do not report TSS mean/SD.",
           fold_file)
    need <- list(AUC_train=c("auc_train"),AUC_test=c("auc_test"),
      AUC_diff=c("auc_diff","AUCdiff"),COR=c("CORR","COR"),
      Kappa=c("Kappa"),TSS=c("TSS"))
    mr <- data.frame(species=paste("M.",rec$species),scenario=scenario_label(rec$scenario),
                     folds=n_folds,stringsAsFactors=FALSE)
    for (nm in names(need)) {
      v <- match_column(byfold,need[[nm]])
      mr[[nm]] <- if (is.null(v)) "Not available" else mean_sd(v)
      if (is.null(v)||mr[[nm]]=="Not available")
        flag(model,paste0("metric_",nm),"MISSING_OR_PARTIAL",
             "Metric must be finite in all four folds for mean +/- SD",fold_file)
    }
    performance_rows[[length(performance_rows)+1L]] <- mr
    # Machine-readable unrounded per-fold metrics and mean/SD (no inference).
    for (metric_name in names(need)) {
      values <- match_column(byfold,need[[metric_name]])
      if (is.null(values)) next
      values <- suppressWarnings(as.numeric(values))
      for (j in seq_along(values))
        metric_by_fold_rows[[length(metric_by_fold_rows)+1L]] <- data.frame(
          species=paste("M.",rec$species),scenario=scenario_label(rec$scenario),
          fold=as.character(byfold$fold_id[j]),metric=metric_name,
          value=values[j],stringsAsFactors=FALSE)
      ss <- stat(values)
      metric_numeric_rows[[length(metric_numeric_rows)+1L]] <- data.frame(
        species=paste("M.",rec$species),scenario=scenario_label(rec$scenario),
        metric=metric_name,n_valid_folds=sum(is.finite(values)),
        mean=ss[1L],sd=ss[2L],stringsAsFactors=FALSE)
    }
    area_alias <- list(Median_suitability=c("median_habitat_suitability"),
                       Area_10pct_km2=c("suitable_area_10pct_km2"),
                       Area_max_sens_spec_km2=c("suitable_area_max_sens_spec_km2"))
    ar <- data.frame(species=paste("M.",rec$species),scenario=scenario_label(rec$scenario),
                     folds=n_folds,stringsAsFactors=FALSE)
    available <- FALSE
    for (nm in names(area_alias)) {
      v <- match_column(byfold,area_alias[[nm]])
      ar[[nm]] <- if (is.null(v)) "Not available" else mean_sd(v,digits=3L)
      available <- available || ar[[nm]]!="Not available"
    }
    if (available) area_rows[[length(area_rows)+1L]] <- ar
    else flag(model,"fold_suitability_area","MISSING_OR_PARTIAL",
              "Saved spatial fold metrics lack complete fold area/median fields; no area variability claimed.",fold_file)
  }

  # Exact predictor membership from the saved fitted SWD columns, not the
  # author's initial 19/18 candidate raster lists or screening rationales.
  if (!is.null(occ_swd) && !is.null(bg_swd)) {
    ignore <- c("longitude","latitude","lon","lat","x","y","presence",
                "occurrence","species","id","fold","occurrence_id")
    occ_vars <- names(occ_swd)[!tolower(names(occ_swd)) %in% ignore]
    bg_vars  <- names(bg_swd)[!tolower(names(bg_swd)) %in% ignore]
    if (!setequal(occ_vars,bg_vars)) flag(model,"predictor_header_parity","CONFLICT",
      "Occurrence and background SWD predictors differ; inventory is their intersection",
      paste(occ_swd_file,bg_swd_file,sep="; "))
    use_vars <- occ_vars[occ_vars %in% bg_vars]
    predictors_rows[[i]] <- data.frame(species=paste("M.",rec$species),
       scenario=scenario_label(rec$scenario),n_predictors=length(use_vars),
       predictors=paste(use_vars,collapse=", "),stringsAsFactors=FALSE)
  } else predictors_rows[[i]] <- data.frame(species=paste("M.",rec$species),
       scenario=scenario_label(rec$scenario),n_predictors=NA_integer_,
       predictors="UNVERIFIED: saved SWD missing",stringsAsFactors=FALSE)
}

occ <- do.call(rbind,occ_rows)
tuning <- do.call(rbind,tune_rows)
folds <- if (length(fold_rows)) do.call(rbind,fold_rows) else data.frame()
performance <- if (length(performance_rows)) do.call(rbind,performance_rows) else data.frame()
predictors <- do.call(rbind,predictors_rows)
areas <- if (length(area_rows)) do.call(rbind,area_rows) else data.frame()
metric_by_fold <- if (length(metric_by_fold_rows)) do.call(rbind,metric_by_fold_rows) else data.frame()
metric_numeric <- if (length(metric_numeric_rows)) do.call(rbind,metric_numeric_rows) else data.frame()
uncertainty_map_inventory <- do.call(rbind,uncertainty_map_rows)
# Generate the manuscript-ready, readable Table S6 while retaining
# a separate untouched per-model inventory of the original raster identifiers.
predictors_raw <- predictors
S6 <- make_published_S6(predictors_raw,flag)
predictors_published <- S6$table

# Save a full per-fold forensic record, including all raw and calculated values.
# This is the principal diagnostic for locating COR/TSS substitutions or stale files.
tss_forensic <- if (length(tss_audit_rows)) do.call(rbind,tss_audit_rows) else data.frame()
utils::write.csv(tss_forensic,file.path(out_dir,"TSS_forensic_sources_by_fold.csv"),
                 row.names=FALSE,na="")
tss_model_rows <- list()
if (nrow(tss_forensic)) {
  for (key in unique(tss_forensic$model)) {
    dd <- tss_forensic[tss_forensic$model==key,,drop=FALSE]
    ss <- stat(dd$independently_recalculated_TSS)
    valid <- sum(is.finite(dd$independently_recalculated_TSS))
    tss_model_rows[[length(tss_model_rows)+1L]] <- data.frame(
      model=key,verified_folds=valid,total_expected_folds=4L,
      TSS_mean=if(valid==4L) unname(ss["mean"]) else NA_real_,
      TSS_SD=if(valid==4L) unname(ss["sd"]) else NA_real_,
      original_parent_TSS_mean=mean(dd$parent_TSS,na.rm=TRUE),
      original_publication_TSS_mean=mean(dd$publication_TSS,na.rm=TRUE),
      n_source_mismatches=sum(dd$status=="RECALCULATED_SOURCE_MISMATCH"),
      n_unverified=sum(dd$status=="UNVERIFIED"),
      stringsAsFactors=FALSE)
  }
}
tss_models <- if(length(tss_model_rows)) do.call(rbind,tss_model_rows) else data.frame()
utils::write.csv(tss_models,file.path(out_dir,"TSS_corrected_model_means_and_SD.csv"),
                 row.names=FALSE,na="")
# Compare these independently calculated TSS means with the already compiled
# main-manuscript Table 1. Any differences require a new Table 1, not just S5.
main_tss_rows <- list()
for (scenario in c("climate","all")) {
  folder <- if(scenario=="climate") "evaluation_climate_only" else "evaluation_all"
  main_csv <- file.path(mega_dir,"paper_outputs",folder,"evaluation_metrics_outputs",
                        "compiled_metrics_table.csv")
  main <- read_saved(main_csv)
  if (is.null(main) || !"Metric" %in% names(main)) next
  idx <- which(toupper(trimws(as.character(main$Metric)))=="TSS")
  if (length(idx)!=1L) next
  for (sp_name in c("abscessus","chelonae","chimaera","gordonae")) {
    model_key <- paste(sp_name,scenario,sep="|")
    existing_col <- paste("M.",sp_name)
    model_idx <- which(tss_models$model==model_key)
    old <- if (existing_col %in% names(main)) num_one(main[[existing_col]][idx]) else NA_real_
    recomputed <- if(length(model_idx)==1L) tss_models$TSS_mean[model_idx] else NA_real_
    main_tss_rows[[length(main_tss_rows)+1L]] <- data.frame(
      model=model_key,compiled_Table1_TSS=old,independent_TSS_mean=recomputed,
      difference=if(is.finite(old)&&is.finite(recomputed)) recomputed-old else NA_real_,
      matches_to_four_decimals=is.finite(old)&&is.finite(recomputed)&&
        abs(old-recomputed)<0.000051,
      stringsAsFactors=FALSE)
  }
}
main_tss <- if(length(main_tss_rows)) do.call(rbind,main_tss_rows) else data.frame()
utils::write.csv(main_tss,file.path(out_dir,"TSS_main_Table1_crosscheck.csv"),
                 row.names=FALSE,na="")
if(nrow(main_tss) && any(!main_tss$matches_to_four_decimals))
  flag("ALL","TSS_main_manuscript_table1","REVIEW_REQUIRED",
       "One or more compiled main Table 1 TSS values disagree with independently recovered fold scores; inspect TSS_main_Table1_crosscheck.csv.",
       file.path(mega_dir,"paper_outputs"))

# Fixed, descriptive names; source-backed values never replaced with guesses.
utils::write.csv(occ,file.path(out_dir,"Table_S2_occurrence_counts.csv"),row.names=FALSE,na="")
utils::write.csv(tuning,file.path(out_dir,"Table_S3_selected_model_settings.csv"),row.names=FALSE,na="")
utils::write.csv(folds,file.path(out_dir,"Table_S4_spatial_block_sample_sizes.csv"),row.names=FALSE,na="")
utils::write.csv(performance,file.path(out_dir,"Table_S5_spatial_validation_mean_sd.csv"),row.names=FALSE,na="")
utils::write.csv(predictors_published,file.path(out_dir,"Table_S6_final_predictors_by_model.csv"),row.names=FALSE,na="")
utils::write.csv(predictors_raw,file.path(out_dir,"Table_S6_original_raster_identifiers_audit.csv"),row.names=FALSE,na="")
utils::write.csv(S6$crosswalk,file.path(out_dir,"Table_S6_predictor_name_crosswalk.csv"),row.names=FALSE,na="")
utils::write.csv(areas,file.path(out_dir,"Table_S7_spatial_fold_area_mean_sd.csv"),row.names=FALSE,na="")
utils::write.csv(audit,file.path(out_dir,"source_audit_and_remaining_gaps.csv"),row.names=FALSE)
utils::write.csv(metric_by_fold,file.path(out_dir,"spatial_metrics_by_fold_numeric.csv"),row.names=FALSE,na="")
utils::write.csv(metric_numeric,file.path(out_dir,"spatial_metrics_mean_sd_numeric.csv"),row.names=FALSE,na="")
utils::write.csv(uncertainty_map_inventory,file.path(out_dir,"spatial_uncertainty_map_inventory.csv"),row.names=FALSE)
utils::write.csv(data.frame(model=manifest$key,model_results=manifest$results_dir),
                 file.path(out_dir,"source_model_manifest.csv"),row.names=FALSE)

# Table rendering is optional; CSVs remain authoritative.
# LaTeX is deliberately conservative: fixed escaped text and no invented data.
latex_escape <- function(x) {
  if (length(x)!=1L || is.na(x)) return("--")
  x <- iconv(as.character(x),to="ASCII//TRANSLIT",sub="?")
  chars <- strsplit(x,"",fixed=TRUE)[[1L]]
  map <- c("\\"="\\textbackslash{}","&"="\\&","%"="\\%","#"="\\#",
           "$"="\\$","_"="\\_","{"="\\{","}"="\\}",
           "~"="\\textasciitilde{}","^"="\\textasciicircum{}")
  paste(vapply(chars,function(z) if(z %in% names(map)) map[[z]] else z,character(1)),collapse="")
}
tex_table <- function(df,basename,title,widths,notes="") {
  if (!nrow(df)) return(invisible(FALSE))
  if (length(widths)!=ncol(df)) stop("Table width definitions wrong for ",basename)
  tab_spec <- paste(paste0(">{\\raggedright\\arraybackslash}p{",widths,"cm}"),collapse="")
  path <- file.path(out_dir,paste0(basename,".tex"))
  lines <- c("\\documentclass[9pt,a4paper,landscape]{article}",
    "\\usepackage[T1]{fontenc}","\\usepackage[utf8]{inputenc}",
    "\\usepackage[margin=0.65cm]{geometry}",
    "\\usepackage{array,booktabs,longtable}",
    "\\setlength{\\tabcolsep}{3pt}","\\renewcommand{\\arraystretch}{1.17}",
    "\\begin{document}","\\small\\noindent\\textbf{",
    paste0(latex_escape(title),"}"),"\\par\\smallskip",
    paste0("\\begin{longtable}{",tab_spec,"}"),"\\toprule")
  header <- paste(vapply(gsub("_"," ",names(df),fixed=TRUE),latex_escape,character(1)),collapse=" & ")
  lines <- c(lines,paste0(header," \\\\"),"\\midrule","\\endfirsthead",
    "\\toprule",paste0(header," \\\\"),"\\midrule","\\endhead")
  for (j in seq_len(nrow(df))) {
    vals <- vapply(df[j,,drop=FALSE],function(z)latex_escape(as.character(z[[1L]])),character(1))
    lines <- c(lines,paste0(paste(vals,collapse=" & ")," \\\\"))
  }
  lines <- c(lines,"\\bottomrule","\\end{longtable}")
  if (nzchar(notes)) lines <- c(lines,"\\vspace{2mm}\\noindent\\footnotesize",
                                  latex_escape(notes))
  lines <- c(lines,"\\end{document}")
  writeLines(lines,path,useBytes=TRUE)
  pdflatex <- Sys.which("pdflatex")
  if (!nzchar(pdflatex)) {
    warning("pdflatex unavailable: CSV and TeX produced, PDF/PNG skipped for ",basename)
    return(invisible(TRUE))
  }
  prev <- getwd(); on.exit(setwd(prev),add=TRUE)
  setwd(out_dir)
  code <- suppressWarnings(system2(pdflatex,
    args=c("-interaction=nonstopmode","-halt-on-error",basename),
    stdout=paste0(basename,"_latex.log"),stderr=paste0(basename,"_latex.log")))
  if (is.null(code)||is.na(code)||code!=0L) {
    warning("LaTeX table render failed: ",basename,
            " (see publication_tables/",basename,"_latex.log)")
    return(invisible(FALSE))
  }
  cropped <- paste0(basename,".pdf")
  # Cropping is optional and errors must not destroy the uncropped PDF.
  crop <- Sys.which("pdfcrop")
  if (nzchar(crop)) {
    crop_path <- paste0(basename,"_cropped.pdf")
    crop_code <- suppressWarnings(system2(crop,args=c(cropped,crop_path),
                      stdout=FALSE,stderr=FALSE))
    if (!is.na(crop_code) && crop_code==0L && file.exists(crop_path)) {
      if (file.copy(crop_path,cropped,overwrite=TRUE)) unlink(crop_path)
    }
  }
  ppm <- Sys.which("pdftoppm")
  if (nzchar(ppm)) suppressWarnings(system2(ppm,
    args=c("-f","1","-singlefile","-r","600","-png",cropped,basename),
    stdout=FALSE,stderr=FALSE))
  invisible(TRUE)
}

# Keep narrow columns in landscape; detailed trace remains in accompanying CSV.
tex_table(occ,"Table_S2_occurrence_counts",
 "Supplementary Table S2. Input records, raster-cell deduplication, analyzed occurrences and background counts.",
 c(2.05,3.2,2.1,2.25,2.65,2.15,2.2,1.55,2.25),
 "Unique coordinates refer to valid numeric input coordinates before raster screening. Other exclusions include invalid/out-of-area/missing-predictor cases. All values come from saved occurrence validation and SWD files; missing information is blank, not imputed.")
tex_table(tuning[,c("species","scenario","selected_fc","selected_rm","mean_training_delta_AICc","background_count","background_method","AICc_clamping","prediction_clamping","prediction_extrapolation","prevalence")],
 "Table_S3_selected_model_settings",
 "Supplementary Table S3. Selected feature classes and regularization; recorded model settings.",
 c(1.6,2.55,1.25,1.25,2.3,1.9,3.0,1.75,2.25,2.25,2.25),
 "Selected FC/RM are read from the saved model-selection CSVs. AICc clamping is not prediction-map clamping. Prediction clamping/extrapolation and prevalence remain 'Not recorded' unless explicitly verified from an archived run configuration. Four spatial blocks and cloglog output are documented in the pipeline.")
if (nrow(folds)) tex_table(folds,"Table_S4_spatial_block_sample_sizes",
 "Supplementary Table S4. Training and withheld occurrence/background counts by spatial block.",
 c(2.1,3.5,1.5,2.15,2.15,2.3,2.5,2.5),
 "The evaluation background may be the full background pool in each fold. Withheld occurrence counts and evaluable withheld occurrence counts are distinct when a category is absent from training.")
if (nrow(performance)) tex_table(performance,"Table_S5_spatial_validation_mean_sd",
 "Supplementary Table S5. Spatial-block validation metrics (mean +/- SD across four blocks).",
 c(2.0,2.9,1.0,3.1,3.1,3.1,3.1,2.6,2.6),
 "TSS is independently recomputed from saved withheld-occurrence/background predictions using each fold's training-derived threshold. Raw fold, checkpoint, and publication TSS disagreements are documented in TSS_forensic_sources_by_fold.csv. AUC and related statistics measure discrimination against sampled background; no independent clinical validation is claimed. Missing TSS folds are marked Not available.")
# Predictor lists may be long, so place them in a separate wide longtable.
tex_table(predictors_published,"Table_S6_final_predictors_by_model",
 "Supplementary Table S6. Environmental predictors used in ecological niche models under the two scenarios.",
 c(2.3,3.5,2.2,14.9),
 paste0("Names replace the saved raster identifiers according to the accompanying source-based crosswalk. ",
        if (S6$shared) "All four species used the same predictor set within each scenario; model coefficients and feature settings can differ by species. " else "Some species had different or unverified predictor sets, so separate model inventories are shown. ",
        "The Pearson/VIF rationale is reported separately in Supplementary Table 1."))
if (nrow(areas)) tex_table(areas,"Table_S7_spatial_fold_area_mean_sd",
 "Supplementary Table S7. Foldwise median suitability and thresholded area (mean +/- SD).",
 c(2.0,3.3,1.5,4.5,4.5,4.5),
 "Thresholded area is not the same as median suitability. These values are calculated from spatial-fold models and may not equal the area of the final model refitted using all occurrences. Thresholds were determined from training data; missing fields are not inferred.")

# ============================================================================
# MAIN TEXT TABLE 1: source-consistent independent spatial-fold metrics
# ============================================================================
# Exactly the same per-fold values used in corrected Table S5 are the source
# for the main-model evaluation table. In particular, TSS does NOT come from
# the invalid original TSS field in spatial_cv/fold_metrics.csv.
metric_for <- function(sp, sc, key, column) {
  ix <- which(metric_numeric$species==sp & metric_numeric$scenario==sc &
                metric_numeric$metric==key)
  if (length(ix)!=1L) return(NA_real_)
  if (metric_numeric$n_valid_folds[ix]!=4L) return(NA_real_)
  num_one(metric_numeric[[column]][ix])
}
main_model_rows <- lapply(seq_len(nrow(performance)),function(i) {
  spname <- as.character(performance$species[i]); scen <- as.character(performance$scenario[i])
  data.frame(Species=spname,Scenario=scen,
    AUC_TRAIN=metric_for(spname,scen,"AUC_train","mean"),
    AUC_TEST=metric_for(spname,scen,"AUC_test","mean"),
    AUC_DIFF=metric_for(spname,scen,"AUC_diff","mean"),
    COR=metric_for(spname,scen,"COR","mean"),
    Kappa=metric_for(spname,scen,"Kappa","mean"),
    TSS=metric_for(spname,scen,"TSS","mean"),
    stringsAsFactors=FALSE)
})
verified_main <- if(length(main_model_rows)) do.call(rbind,main_model_rows) else data.frame()
utils::write.csv(verified_main,file.path(out_dir,"Table_1_main_metrics_TSS_verified.csv"),row.names=FALSE,na="")
if(nrow(verified_main)==8L) {
  main_print <- verified_main
  for (col in c("AUC_TRAIN","AUC_TEST","AUC_DIFF","COR","Kappa","TSS"))
    main_print[[col]] <- ifelse(is.finite(main_print[[col]]),
                         sprintf("%.4f",main_print[[col]]),"Not available")
  tex_table(main_print,"Table_1_main_metrics_TSS_verified",
     "Table 1. Mean spatial-block model evaluation metrics, with TSS independently calculated from the held-out predictions.",
     c(2.2,3.3,2.0,2.0,2.0,1.8,1.8,1.8),
     "Four geographic folds per species and scenario. TSS is not copied from erroneous saved TSS fields; unrounded values and original-versus-corrected audit are provided separately. Background points are not verified absences. These are post-selection CV evaluations, not an independent test set.")
} else {
  flag("ALL","verified_main_Table1","MISSING_OR_INCOMPLETE",
       "Expected 8 complete model rows for source-consistent main Table 1")
}

ncritical <- sum(audit$status %in%
  c("CONFLICT","MISSING","MISSING_OR_INCOMPLETE","MISSING_COLUMNS",
    "MISSING_OR_PARTIAL","UNVERIFIED","UNMAPPED","NOT_IDENTICAL",
    "SAVED_DIAGNOSTICS_CONFLICT","REVIEW_REQUIRED"))
ndifferences <- sum(audit$status=="RECALCULATED_SOURCE_MISMATCH")
all_tss_verified <- nrow(tss_forensic)==32L &&
  all(is.finite(tss_forensic$independently_recalculated_TSS))
report_complete <- nrow(performance)==8L && nrow(folds)==32L &&
  ncritical==0L && all_tss_verified
writeLines(c(
  "HAWAI'I REMAINING REVIEWER TABLES: SOURCE-BASED AUDIT",
  "---------------------------------------------------",
  "All eight saved JavaFree_maxnet/results model folders are read ONLY.",
  "No original analysis scripts, model files, rasters or manuscript files are modified.",
  "",
  "Outputs: reviewer Tables S2-S7, machine-readable spatial metrics,",
  "TSS_forensic_sources_by_fold.csv (all raw source and recalculated values),",
  "TSS_corrected_model_means_and_SD.csv, and TSS_main_Table1_crosscheck.csv.",
  "",
  paste("Per-fold TSS independently verified:",
        sum(is.finite(tss_forensic$independently_recalculated_TSS)),"of 32"),
  paste("TSS discrepancies in stored source files:",ndifferences),
  paste("Critical/missing evidence flags:",ncritical),
  paste("REPORT STATUS:",if(report_complete) "COMPLETE; REVIEW TSS AUDIT BEFORE CITING" else
          "INCOMPLETE; DO NOT CITE MISSING OR UNVERIFIED VALUES"),
  "",
  "TSS values in reporting tables are independently recomputed (not copied",
  "from suspect fold_metrics.csv or publication_outputs/metrics_table.csv).",
  "TSS_source disagreements remain visible in the audit; source files are unchanged.",
  "If parent TSS equals COR but recomputed TSS differs, investigate incorrect",
  "column assignment/older saved results or a mixed set of checkpoints.",
  "If checkpoint TSS is correct but aggregated TSS is wrong, focus on the",
  "spatial_cv/fold_metrics.csv aggregation or a stale parent CSV.",
  "If checkpoint and parent are both wrong, check the executed worker version,",
  "checkpoint/projection file timestamps, and classification metric inputs.",
  "The compiled main Table 1 TSS must match the independently recomputed means.",
  "",
  "Other megascript stages are NOT rerun or changed by this reporting script.",
  "Kappa/TSS treat sampled background points as comparators, not true absences.",
  "The four spatial folds were used for parameter tuning, so these are",
  "not post-selection external or nested independent validation scores."
),file.path(out_dir,"README_REVIEWER_TABLES_AND_REMAINING_ACTIONS.txt"))
message("Saved reviewer tables and TSS forensic audit: ",out_dir)
message("Recalculated TSS folds: ",
  sum(is.finite(tss_forensic$independently_recalculated_TSS)),"/32; mismatches: ",
  ndifferences,"; other critical gaps: ",ncritical)
if (!report_complete) {
  warning("Reviewer tables generated, but some source evidence is incomplete. ",
          "Do not cite incomplete TSS or metrics. Inspect ",out_dir,
          "/source_audit_and_remaining_gaps.csv and TSS_forensic_sources_by_fold.csv. ",
          "Original source files have NOT been changed.",call.=FALSE)
}
