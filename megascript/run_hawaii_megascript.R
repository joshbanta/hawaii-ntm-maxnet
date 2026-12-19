# =============================================================================
# HAWAIʻI PAPER: POSTPROCESSING MEGASCRIPT (MINIMAL-CHANGE VERSION)
# =============================================================================
# Place this entire megascript folder alongside "maxent models", "jenks breaks",
# "raster medians", "tiling hawaii maps", etc. Set working directory to
# megascript, then: source("run_hawaii_megascript.R")
#
# The Jenks table script differs only in publication class labels/caption.
# The supplied tiler and test-gain scripts are otherwise unchanged.
# Evaluation table scripts retain their previous working implementations.
# Full-data metrics graph is changed ONLY to read full-data metrics and update
# the three requested Y-axis TITLES. Every axis/tick/plot setting is unchanged.
# There are NO cross-run matching-fold/signature checks in this script.
# This script NEVER runs the eight original multivariable Maxent workflows.
# =============================================================================

# USER SETTINGS: optionally turn stages on/off
fit_missing_full_data_univariate_curves_and_metrics <- TRUE
make_jenks_table <- TRUE
make_hawaii_maps <- TRUE
calculate_full_data_habitat_metrics <- TRUE
make_full_data_habitat_figures <- TRUE
make_univariate_response_figures <- TRUE
make_cv_test_gain_tables <- TRUE
make_cv_evaluation_tables <- TRUE
make_full_data_training_gain_supplement <- TRUE
make_predictor_screening_supplement <- FALSE  # DISABLED: legacy screen can include predictors excluded before rerun
make_final_predictor_vif_tables <- TRUE      # fresh VIF calculated from the eight saved fitted predictor sets
make_supplementary_table_S1 <- TRUE  # 19 WorldClim + 14 considered SPECTRE variables; 10 retained in new combined models
make_remaining_reviewer_tables <- TRUE  # reviewer-required counts, tuning, spatial-fold SD, final predictors
# Failed optional stage does not suppress other tables/figures.
continue_if_a_stage_fails <- TRUE
# No inference about matching spatial fold IDs across different runs.

mega_dir <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
modules_dir <- file.path(mega_dir,"modules")
if (!file.exists(file.path(modules_dir,"make_jenks_area_tables.R")))
  stop("Set working directory to the unpacked megascript folder: ", mega_dir)
project_dir <- dirname(mega_dir)
runs_root <- file.path(project_dir,"maxent models","hawaii to hawaii","with replication")
if (!dir.exists(runs_root)) stop("Expected model runs at: ",runs_root)

# Same run discovery used in the WORKING uploaded scripts, not a new algorithm.
run_dirs <- list.dirs(runs_root,recursive=FALSE,full.names=TRUE)
run_dirs <- run_dirs[grepl("^running maxent using r ",basename(run_dirs),ignore.case=TRUE)]
raw_names <- sub("^running maxent using r ","",basename(run_dirs),ignore.case=TRUE)
scenario <- ifelse(grepl(" climate only$",raw_names,ignore.case=TRUE),"climate","all")
species <- tolower(trimws(sub(" climate only$","",raw_names,ignore.case=TRUE)))
species[species=="cheloneae"] <- "chelonae"
species[species=="gordoneae"] <- "gordonae"
index <- data.frame(species=species,scenario=scenario,run_dir=run_dirs,
                    stringsAsFactors=FALSE)
index <- index[index$species %in% c("abscessus","chelonae","chimaera","gordonae"),,drop=FALSE]
index$key <- paste(index$species,index$scenario,sep="|")
expected <- as.vector(outer(c("abscessus","chelonae","chimaera","gordonae"),
                            c("climate","all"),paste,sep="|"))
if (anyDuplicated(index$key) || !setequal(index$key,expected))
  stop("Expected exactly eight model folders; found: ",paste(index$key,collapse=", "))
index <- index[match(expected,index$key),,drop=FALSE]
index$engine_dir <- file.path(index$run_dir,"JavaFree_maxnet")
index$results_dir <- file.path(index$engine_dir,"results")
if (any(!dir.exists(index$results_dir)))
  stop("One or more completed model results directories are absent. This does not rerun them.")

# Never generate the obsolete screening/VIF tables. Archive old *postprocessing*
# outputs outside paper_outputs, without touching original raster/models/CSVs.
if (isTRUE(make_predictor_screening_supplement))
  stop("The legacy screening tables are disabled: they include predictors not fitted in the revised models. Use make_final_predictor_vif_tables.")
legacy_outputs <- file.path(mega_dir,"paper_outputs","predictor_screening_supplement")
if (dir.exists(legacy_outputs)) {
  archive_root <- file.path(mega_dir,"archived_legacy_screening_outputs")
  dir.create(archive_root,recursive=TRUE,showWarnings=FALSE)
  archived <- file.path(archive_root,paste0("predictor_screening_supplement_",
                                            format(Sys.time(),"%Y%m%d_%H%M%S")))
  suffix <- 0L
  while (file.exists(archived)) {
    suffix <- suffix+1L
    archived <- file.path(archive_root,paste0("predictor_screening_supplement_",
                  format(Sys.time(),"%Y%m%d_%H%M%S"),"_",suffix))
  }
  if (!file.rename(legacy_outputs,archived))
    stop("Cannot archive obsolete VIF output directory: ",legacy_outputs,
         ". Move it away before running; stale VIF tables must not remain in paper_outputs.")
  message("Archived superseded screening/VIF postprocessing outputs: ",archived)
}

# Fail early if old fitted model folders are still present, or if the
# newly rerun predictor set differs from the intended, documented screen.
# This prevents publication tables and plots from mixing old and new runs.
source(file.path(modules_dir,"check_hawaii_predictor_inventory.R"),local=TRUE)
preflight <- check_hawaii_predictor_inventory(index,mega_dir)


out <- file.path(mega_dir,"paper_outputs")
logdir <- file.path(out,"logs")
dir.create(logdir,recursive=TRUE,showWarnings=FALSE)
write.csv(index,file.path(out,"model_run_directory_manifest.csv"),row.names=FALSE)
write.csv(preflight,file.path(out,"predictor_inventory_preflight.csv"),row.names=FALSE)
rscript <- file.path(R.home("bin"),"Rscript")
if (!file.exists(rscript)) stop("Rscript binary not found: ",rscript)
status_list <- list()
run_stage <- function(name,script,wd,engine_dir=NULL) {
  dir.create(wd,recursive=TRUE,showWarnings=FALSE)
  logfile <- file.path(logdir,paste0(name,".log"))
  env <- if (is.null(engine_dir)) character(0) else
    paste0("MEGA_ENGINE_DIR=",shQuote(engine_dir))
  # Process isolation avoids global variable collisions in the original scripts.
  # A separate R process has the correct getwd() for the WORKING code.
  oldwd <- getwd()
  on.exit(setwd(oldwd),add=TRUE)
  setwd(wd)
  message("Running: ",name)
  exit_code <- tryCatch(system2(rscript,
                               args=c("--vanilla",shQuote(script)),
                               stdout=logfile,stderr=logfile,env=env),
                        error=function(e) {
                          writeLines(conditionMessage(e),logfile)
                          1L
                        })
  exit_code <- as.integer(exit_code)[1L]
  if (is.na(exit_code)) exit_code <- 1L
  success <- exit_code==0L
  status_list[[name]] <<- data.frame(stage=name,success=success,
                                    exit_code=exit_code,logfile=logfile,
                                    stringsAsFactors=FALSE)
  message(if (success) "  OK" else paste0("  FAILED; see ",logfile))
  if (!success && identical(name,"reviewer_tables_validation")) {
    if (file.exists(logfile)) {
      message("--- VALIDATION LOG (LAST 60 LINES) ---")
      message(paste(tail(readLines(logfile,warn=FALSE),60L),collapse="\n"))
    }
    report <- file.path(out,"reviewer_required_tables","publication_tables","TABLE_OUTPUT_VALIDATION.csv")
    if (file.exists(report)) {
      checks <- tryCatch(utils::read.csv(report,stringsAsFactors=FALSE),error=function(e)NULL)
      if (!is.null(checks) && all(c("test","ok","detail") %in% names(checks))) {
        failed <- checks[is.na(checks$ok) | !checks$ok,,drop=FALSE]
        if (nrow(failed)) print(failed,row.names=FALSE)
      }
    }
  }
  # Publication-critical reconciliation checks must never be bypassed,
  # even if optional figure/table stages are configured to continue.
  critical <- name %in% c("jenks_labels_validation", "occurrence_count_audit")
  if (!success && (critical || !isTRUE(continue_if_a_stage_fails)))
    stop("Stage failed: ",name,"; see ",logfile)
  invisible(success)
}

# Range/habitat measurements are calculated INDEPENDENTLY of the
# predictor-only response fits. The original plotting code stays untouched.
if (isTRUE(calculate_full_data_habitat_metrics)) {
  for (i in seq_len(nrow(index))) {
    run_stage(paste0("habitat_metrics_",index$species[i],"_",index$scenario[i]),
              file.path(modules_dir,"calculate_full_data_habitat_metrics.R"),
              wd=index$engine_dir[i],engine_dir=index$engine_dir[i])
  }
}

stages <- list(
  list(doit=make_full_data_habitat_figures,name="habitat_graphs",script="plot_three_full_data_habitat_metrics.R"),
  list(doit=make_jenks_table,name="jenks_area",script="make_jenks_area_tables.R"),
  list(doit=make_jenks_table,name="jenks_labels_validation",script="verify_jenks_publication_labels.R"),
  list(doit=make_hawaii_maps,name="hawaii_maps",script="tile_hawaii_maxent_maps.R"),
  list(doit=make_univariate_response_figures,name="response_curves",script="make_four_full_model_univariate_response_curves_and_tile.R"),
  list(doit=make_cv_test_gain_tables,name="test_gain_all",script="compile_test_gain_all.R"),
  list(doit=make_cv_test_gain_tables,name="test_gain_climate_only",script="compile_test_gain_climate_only.R"),
  list(doit=make_cv_evaluation_tables,name="evaluation_all",script="compile_metrics_all.R"),
  list(doit=make_cv_evaluation_tables,name="evaluation_climate_only",script="compile_metrics_climate_only.R"),
  list(doit=make_full_data_training_gain_supplement,name="training_gain_supplement",script="compile_full_data_training_gain.R"),
  list(doit=make_final_predictor_vif_tables,name="final_predictor_vif",script="make_final_predictor_vif_tables.R"),
  list(doit=make_supplementary_table_S1,name="supplementary_table_S1",script="make_supplementary_table_S1.R"),
  list(doit=make_remaining_reviewer_tables,name="reviewer_required_tables",script="make_remaining_reviewer_tables.R"),
  list(doit=make_remaining_reviewer_tables,name="occurrence_count_audit",script="audit_occurrence_counts.R"),
  list(doit=make_supplementary_table_S1,name="supplementary_table_S1_validation",script="verify_supplementary_table_S1_outputs.R"),
  list(doit=make_remaining_reviewer_tables,name="reviewer_tables_validation",script="verify_hawaii_reviewer_table_outputs.R"),
  list(doit=make_final_predictor_vif_tables,name="final_predictor_vif_validation",script="verify_final_predictor_vif_tables.R")
)
for (stage in stages) {
  # Do the full-data predictor-only fits only AFTER habitat figures are made;
  # the figures must never depend on the success of these optional fits.
  if (identical(stage$name, "response_curves") &&
      isTRUE(fit_missing_full_data_univariate_curves_and_metrics)) {
    for (i in seq_len(nrow(index))) {
      run_stage(paste0("full_data_",index$species[i],"_",index$scenario[i]),
                file.path(modules_dir,"fit_full_data_univariate_and_area.R"),
                wd=index$engine_dir[i],engine_dir=index$engine_dir[i])
    }
  }
  if (!isTRUE(stage$doit)) next
  stage_success <- run_stage(stage$name,file.path(modules_dir,stage$script),
                             wd=file.path(out,stage$name))
  if (identical(stage$name, "habitat_graphs")) {
    expected_graphs <- as.vector(outer(
      c("range_size_median_habitat_suitability",
        "range_size_10pct_training_presence_km2",
        "range_size_max_sens_spec_km2"),
      c(".tif", ".png", ".pdf"), paste0))
    graph_dir <- file.path(out, "habitat_graphs", "raster_medians_outputs")
    missing_graphs <- expected_graphs[!file.exists(file.path(graph_dir, expected_graphs))]
    if (length(missing_graphs)) {
      message("RANGE-SIZE FIGURES MISSING from ", graph_dir, ":
  ",
              paste(missing_graphs, collapse = "
  "))
      status_list[[stage$name]]$success <- FALSE
      status_list[[stage$name]]$exit_code <- if (isTRUE(stage_success)) 2L else
        status_list[[stage$name]]$exit_code
      if (!isTRUE(continue_if_a_stage_fails))
        stop("Habitat/range-size graphs incomplete; see ",
             file.path(logdir, "habitat_graphs.log"))
    } else {
      # Keep the original plotting script's files in their usual subfolder,
      # AND put easy-to-find copies at paper_outputs/range_size_graphs/.
      easy_dir <- file.path(out, "range_size_graphs")
      dir.create(easy_dir, recursive = TRUE, showWarnings = FALSE)
      copy_names <- c(expected_graphs,
                      "range_size_metrics_by_model.csv",
                      "range_size_metrics_long.csv", "input_sources.csv")
      copy_sources <- file.path(graph_dir, copy_names)
      copy_sources <- copy_sources[file.exists(copy_sources)]
      copies_ok <- file.copy(copy_sources, easy_dir, overwrite = TRUE)
      if (!all(copies_ok)) {
        warning("Some range-size output copies failed. The originals are in ",
                graph_dir, call. = FALSE)
      }
      message("Verified all 3 habitat graphs in TIFF, PNG and PDF: ", graph_dir)
      message("Easy-to-find figure copies: ", easy_dir)
    }
  }
}

if (length(status_list)) {
  stat <- do.call(rbind,status_list)
  write.csv(stat,file.path(out,"pipeline_stage_status.csv"),row.names=FALSE)
  print(stat[c("stage","success","exit_code")],row.names=FALSE)
  if (any(!stat$success)) warning("Some stages failed; see paper_outputs/logs/ for details.",
                                 call.=FALSE)
}
message("Publication files: ",out)
