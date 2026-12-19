# =============================================================================
# MODERN LOW-RAM MAXENT WORKFLOW: sf + terra + maxnet + ENMeval
# =============================================================================
# Replaces the user's older dismo/raster-based full Maxent script.
# INPUTS (shared PARENT directory of this script folder):
#   occ.csv (default)       first two columns: x (longitude), y (latitude)
#   occ.gpkg (optional)     POINT vector layer with embedded CRS
#   current/   .asc, .tif or .tiff; individual or MULTIBAND raster inputs
#   future/    OPTIONAL equivalent predictors; names must match current bands
#   study_area.gpkg         OPTIONAL polygon restricting available backgrounds
# OUTPUTS: results/ (see README)
#
# CATEGORICAL DEFAULT FOR THIS RUN: none (the supplied Hawaii rasters have no biome band).
# See Option A/B/C examples in USER SETTINGS.
#
# KEY RAM DESIGN:
# - Individual ASCII, GeoTIFF, or mixed multiband predictor SpatRasters refer
#   to source files directly; no raster-to-raster conversion.
# - No KDE/bias raster, no environmental mask raster, no random raster layer.
# - KDE coordinates use automatic, locally centered meter-based LAEA projection;
#   predictors remain in their original CRS and are NEVER reprojected here.
# - Choose continuous Gaussian KDE proposals OR uniform eligible-cell sampling.
# - Uniform mode does not construct a KDE or transform points into its CRS.
# - Background points occupy distinct, valid predictor cells (not occurrence
#   cells); neighboring cells are allowed, even when their centers are close.
# - One feature-class / regularization candidate is evaluated at a time.
# - Spatial block validation: each SPATIAL fold runs in a new R process.
# - R garbage collection after each candidate and spatial fold.
# - terra temporary-file deletion is strictly orphan-only, not all current files.
# - Optional final release of large intermediate data/model objects from R.
# - ENMeval fits/cross-validates with SWD data; custom AICc accumulator reads
#   file-backed predictor cells in small blocks: NO intermediate AICc raster.
# - maxnet::maxnet fits the final model from a predictor data.frame;
#   terra processes geographic predictions in disk-backed blocks and
#   creates final GeoTIFFs, one fold at a time.
# - Figure TIFFs use the original raster::plot, Hawaii border, and bitmap device and create
#   all four original 600-dpi outputs (full + fewer labels; current + future).
# - Request is a TARGET, not a guarantee of the maximum feasible count.
# - Run summary reads saved sampling metadata, so it works after recovery.
#
# IMPORTANT METHODS NOTE:
# AICc is computed using the FULL valid environmental raster landscape, as in
# the original workflow. Biased background points are still used for model
# fitting, not as substitutes for all raster cells when normalizing AICc.
# The optional vector study-area polygon restricts the sampling domain only.
# For AICc to normalize over exactly that polygon, the CURRENT INPUT RASTERS
# must already have NA outside that polygon (no new masks created here).
# KDE sampling is discretized by assigning each proposal to a predictor cell.
# Uniform sampling draws predictor-cell IDs with equal probability; environmental
# invalidity and optional polygon restrictions are rejection filters.
# Each eligible cell can be selected no more than once.
# =============================================================================

# ------------------------------ USER SETTINGS -------------------------------
# Select ONE occurrence input. CSV remains the DEFAULT (backward compatible).
occurrence_input_format     <- "csv"  # "csv" or "gpkg"
occurrence_csv              <- "occ.csv"  # used only for occurrence_input_format="csv"
occurrence_gpkg             <- "occ.gpkg" # used only for occurrence_input_format="gpkg"
occurrence_gpkg_layer       <- NULL       # NULL: only layer; specify name for multiple layers
occ_x_column                <- NULL  # CSV only; NULL = first column
occ_y_column                <- NULL  # CSV only; NULL = second column
occurrence_csv_crs          <- "EPSG:4326" # CSV only: TRUE input CRS, never inferred
# GeoPackage POINT inputs automatically use the selected layer's embedded CRS.
# NULL = automatically select a meter-based Lambert Azimuthal Equal-Area CRS
# centered on the occurrence coordinates. For a user-chosen CRS, enter an
# appropriate regional projected CRS with METERS as its units.
kde_metric_crs              <- NULL
# If predictor files do not declare a CRS, STOP by default rather than guessing.
# For known WGS84 longitude/latitude source rasters, set "EPSG:4326" manually.
# Do NOT set this to the KDE CRS; predictor rasters retain their original CRS.
missing_predictor_crs       <- NULL
# A current/future CRS mismatch is potentially dangerous for comparing maps.
# Stop by default; enable ONLY if you have intentionally verified the two grids.
allow_future_crs_mismatch   <- FALSE
current_directory          <- "current"  # .asc/.tif/.tiff; single or multiband files
future_directory           <- "future"   # optional; same predictor names and band meaning
# For ONE multiband GeoTIFF per folder that lacks descriptive band labels,
# leave NULL to auto-name generic bands as band1, band2, ... (same BAND ORDER
# is essential in current and future). To use descriptive names, supply the
# band names in order, e.g. c("bio1", "bio12", "biome").
# This also works when current uses separate files and future uses one stack.
# With MULTIPLE multiband files, use embedded GeoTIFF band descriptions.
multiband_band_names        <- NULL
# multiband_band_names      <- c("bio1", "bio12", "biome")
study_area_file             <- NULL       # No separate polygon; use valid raster cells
# Example, if you want a polygon restriction for background sampling:
# study_area_file           <- "study_area.gpkg"
results_directory          <- "results"  # works for auto and spatial_cv
# CATEGORICAL PREDICTOR OPTIONS (use the resolved predictor names printed
# at input and recorded in results/input_predictors_current.csv):
# OPTION A: NONE (ACTIVE) -- treat every predictor as continuous.
# categorical_variables <- character(0)
# OPTION B: ONE categorical predictor, e.g. biome.asc (enable only if present):
categorical_variables    <- character(0) # Current Hawaii predictors have no "biome" band
# OPTION C: MULTIPLE categorical predictors, e.g. biome.asc and soiltype.tif:
# categorical_variables    <- c("biome", "soiltype")
# To use Option B or C, comment out Option A and uncomment your choice.
# The names must match the corresponding predictor filenames (minus extension).

# BACKGROUND SAMPLING OPTIONS (CHOOSE ONE):
# OPTION A: "kde" (DEFAULT): NEW KDE from this run's occurrence cell centers.
# OPTION B: "uniform": Equal probability among eligible predictor CELLS.
# OPTION C: "saved": reuse a PREVIOUS KDE probability distribution, then draw
#                    NEW background points. Requires an existing .rds file.
# OPTION D: "fixed": reuse saved background POINT coordinates from CSV or GPKG.
#                    A companion .rds file is NOT required, and an old raster's
#                    cell IDs/extent/resolution are NOT used for validation.
background_sampling_method   <- "fixed"    # DEFAULT: sample new KDE backgrounds; alternatives: "uniform", "saved", "fixed"
saved_bias_scheme_file       <- NULL     # Only used for method="saved"
saved_background_points_file <- "background_points.csv"    # Set to CSV or GPKG only when background_sampling_method="fixed"
background_csv_crs           <- NULL     # NULL = current predictor CRS; or e.g. "EPSG:4326" for lon/lat CSV
background_csv_x_column      <- "x"
background_csv_y_column      <- "y"
background_gpkg_layer        <- NULL     # NULL = only layer; specify a name for multilayer GPKG

# EXAMPLE C: reuse a saved KDE scheme from an earlier baseline model:
# background_sampling_method   <- "saved"
# saved_bias_scheme_file       <- "baseline_results/background_bias_scheme.rds"
# Output directory stays "results" for this mode as well.

# EXAMPLE D: reuse the exact background points from that baseline model:
# background_sampling_method   <- "fixed"
# saved_background_points_file <- "baseline_results/background_points.csv"
# Output directory stays "results" for this mode as well.
# No .rds companion is required for fixed CSV or GPKG inputs.
# Do not use a source background file that the chosen results folder will overwrite.
# For examples, uncomment the chosen lines ABOVE and comment out the default
# background_sampling_method assignment (and any duplicate variable assignments).
# The script does NOT verify sampling provenance for imported fixed points.
# In spatial CV, an occurrence-derived KDE could have used withheld presences.
fixed_spatial_kde_independent_source <- FALSE  # legacy metadata; no input-provenance enforcement
# NEVER reuse an input file in the SAME results_directory: outputs are overwritten.
# EVERY run exports background_points.csv and background_bias_scheme.rds.
# "saved" reproduces a probability distribution; "fixed" reproduces a point set.
# Requested NUMBER of background cells; if not reached, retain those accepted.
background_target           <- 10000
# Only used for method = "kde"; ignored for "uniform".
kde_bandwidth_m             <- NULL        # NULL = original automatic normal-reference bandwidth
# Set one numeric value in meters for equal X/Y Gaussian SDs, or c(x_sd, y_sd).
# Automatic uses separate SDs for X and Y, computed from unique occupied cell
# centers in kde_metric_crs. The automatic formula reproduces MASS::kde2d's
# effective default kernel SDs (MASS's h is internally divided by four).
sampling_batch_size         <- 5000
maximum_sampling_proposals  <- 10000000    # Applies to either sampling method.
sampling_progress_batches   <- 20
random_seed                 <- 123

# Optional EXACT inventory of valid, non-occurrence environmental cells.
# Slow on large rasters; gives a count of environmentally eligible non-occurrence cells.
count_all_eligible_cells    <- FALSE
census_max_cells_per_block  <- 25000

# Maxent tuning (same feature combinations and multipliers as original)
feature_classes             <- c("L", "LQ", "H", "LQH", "LQHP", "LQHPT")
regularization_multipliers  <- 1:5
crossvalidation_folds       <- 10
leave_one_out_below         <- 50
parallel_tuning             <- FALSE       # retained as documentation; tuning is forced serial
# TRUE (DEFAULT): skip the redundant 30-candidate FULL-DATA AICc tuning pass.
# Parameter selection ALWAYS uses lowest MEAN TRAINING delta AICc across
# the validation folds (auto 10-fold / LOO or spatial 4-block).
# This does NOT suppress fitting the FINAL full-data model with selected FC/RM.
# FALSE: additionally evaluate all candidate FC/RM settings on the full dataset
# and export full_data_AICc_optimal_model.csv as an optional diagnostic only.
skip_full_data_aicc_tuning <- TRUE

# STREAMED FULL-LANDSCAPE AICc (no intermediate Maxent prediction raster)
# Fit and cross-validate using SWD data, then accumulate RAW Maxent predictions
# across ALL valid predictor cells, reading a small chunk at a time.
aicc_chunk_cells            <- 100000   # approximate max raster cells per chunk
aicc_progress_every_blocks  <- 100      # progress message frequency
aicc_clamp_to_samples       <- TRUE      # match ENMeval's default doClamp=TRUE
# Validation option for a SMALL test study area only (will build a raster):
aicc_reference_check        <- FALSE
aicc_reference_max_cells    <- 200000
aicc_reference_tolerance    <- 0.001
# Ensure that every raster category is represented by sampled background.
# The added cells are sampled uniformly within rare categories and separately
# recorded; they are NOT KDE draws. This alters the sample composition slightly
# to make categorical prediction/AICc possible over the full landscape.
# Default FALSE keeps the requested KDE or uniform background distribution.
# Unrepresented categories are reported and mapped as NoData (NA), not zero.
ensure_categorical_coverage <- FALSE
categorical_background_min_per_class <- 20  # helps keep levels represented in random CV


# SPATIAL CROSS-VALIDATION PARAMETER SELECTION
# "auto"       = retain existing random kfold / small-sample jackknife.
# "spatial_cv" = evaluate EVERY FC/RM on FOUR geographic test blocks, then
#                select ONE combination by lowest mean training delta AICc.
#                Refit this FC/RM in each fold and with all data. Fold-specific
#                TRAINING AICc determines selection; held-out test AUC is
#                reported only for performance evaluation.
validation_method           <- "spatial_cv"  # DEFAULT: 10-fold random CV (LOO below 50); optional: "spatial_cv"
spatial_block_orientation     <- "lat_lon" # lat_lon, lon_lat, lon_lon, lat_lat
# For paired SPECTRE-vs-baseline comparisons, save/reuse the same occurrence
# folds. After the first run, specify its occurrence_folds.csv here.
# The script checks that every usable occurrence and fold matches exactly.
spatial_fold_reference_csv    <- NULL # Not needed unless matching folds between models
# Example: ensure the SPECTRE model uses the same spatial folds as the baseline:
# spatial_fold_reference_csv  <- "baseline_results/spatial_cv/occurrence_folds.csv"
# SPATIAL "full" BACKGROUND VALIDATION (DEFAULT when spatial_cv selected):
# Generate the master KDE/background sample ONCE, assign each background cell
# to an ENMeval geographic block, and use the THREE other blocks for fitting.
# Validation uses ALL background cells in ALL FOUR blocks (ENMeval's
# validation.bg="full" behavior), but only held-out occurrences.
# IMPORTANT: a master KDE calculated from ALL occurrences reflects held-out
# presence locations; these influence where training background was sampled.
# Thus this scheme reproduces the requested ENMeval background comparison but
# does not yield fully independent spatial tuning when KDE uses all presences.
# Alternative "uniform" and "shared" modes retain the prior fold-specific
# TRAINING-only KDE for background sampling (and withheld-block testing).
# Spatial outputs: results/spatial_cv/*.csv and model folders.
spatial_training_bg_target   <- NULL # applies to fold-specific KDE modes only
spatial_bg_max_proposals     <- 10000000 # applies to fold-specific KDE modes only
spatial_save_fold_tifs      <- FALSE # keep individual spatial-fold current maps on disk after ensemble building
spatial_make_ensemble_maps   <- TRUE  # build current/future spatial-fold ensemble mean/SD maps from spatial folds
spatial_make_response_curves <- TRUE  # common-grid spatial-fold response prediction data and figures
spatial_response_grid_points <- 101   # number of x-axis values per continuous predictor
# "full" (DEFAULT WHEN spatial_cv selected): train on the master background
# pool's THREE training blocks, test against the FULL pool (four blocks).
# "uniform": fold-specific training-only KDE; uniformly sampled TEST block.
# "shared": fold-specific training-only KDE; original pooled TEST block only.
spatial_test_bg_method       <- "full"    # "full", "uniform", or "shared"
spatial_test_bg_target       <- 2500      # used only for "uniform" mode
spatial_test_bg_max_proposals <- 5000000

# Prediction outputs. Set FALSE to avoid producing very large ASCII files.
make_current_maps           <- TRUE
make_future_maps            <- TRUE
save_each_replicate_tif     <- FALSE        # FALSE: remove temporary folds at end
save_ascii_maps             <- FALSE       # TRUE also exports EVERY individual replicate/fold as .asc (large)
save_summary_ascii_maps     <- TRUE        # Summary CV-mean, SD and full-data maps as .asc (alongside GeoTIFF)
make_600dpi_map_figures    <- TRUE  # original 4 TIFF figure variants (not GeoTIFFs)
# Also generate current/future prediction maps from the additional full-data model.
make_full_data_model_maps   <- TRUE
# Gather HTML, graphical TIFF, GeoTIFF, metrics and raw response data in one place.
make_publication_outputs     <- TRUE
include_geotiffs_in_publication <- TRUE  # hard-link if possible; otherwise copy (can be large)
# ALSO fit one final Maxent model with ALL usable occurrences/backgrounds,
# using the selected FC/RM, and save its HTML, response curves and jackknife.
fit_full_data_final_model    <- TRUE
maxnet_make_jackknife       <- TRUE  # spatial-fold training gain, withheld-test gain/AUC, and full-data training jackknife
maxnet_results_header_file  <- NULL  # optional path to an original maxentResults.csv header template

# Memory cleanup (does not alter models or statistical calculations)
# Maxnet uses R garbage collection after each candidate/fold.
# No Java GC setting is needed for the maxnet engine.
# TRUE: after ALL files/metrics are written, release final maxnet model objects.
release_final_model_at_end  <- TRUE
# TRUE: remove large intermediate tables and raster references upon completion.
# Set FALSE if you want to inspect these objects in your current R session.
release_working_data_at_end <- TRUE

# Installation and resources
install_missing_packages    <- TRUE
# No Java heap needs to be configured.
terra_memfrac               <- 0.10
terra_memmax_gb             <- 2

# ----------------------- RESOLVE THE SHARED INPUT TREE ----------------------
# Run this controller with the working directory set to its engine folder.
# Inputs live in ../occ.csv, ../current/, ../future/, and optionally
# ../study_area.gpkg. All output files remain INSIDE this engine folder.
script_directory <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
shared_input_directory <- normalizePath(file.path(script_directory, ".."),
                                        winslash = "/", mustWork = TRUE)
resolve_shared_input <- function(path) {
  if (is.null(path) || !length(path) || is.na(path) || !nzchar(path)) return(path)
  path <- path.expand(path)
  # An absolute pathname is never moved. Relative input paths are interpreted
  # relative to the shared parent, not the selected engine's code directory.
  absolute <- startsWith(path, "/") || grepl("^[A-Za-z]:", path) || startsWith(path, "\\\\")
  if (absolute) return(path)
  file.path(shared_input_directory, path)
}
if (!is.character(occurrence_input_format) || length(occurrence_input_format)!=1L ||
    is.na(occurrence_input_format) ||
    !(occurrence_input_format %in% c("csv","gpkg")))
  stop('occurrence_input_format must be "csv" (default) or "gpkg".')
occurrence_csv <- resolve_shared_input(occurrence_csv)
occurrence_gpkg <- resolve_shared_input(occurrence_gpkg)
occurrence_source_file <- if (occurrence_input_format == "csv") occurrence_csv else occurrence_gpkg
current_directory <- resolve_shared_input(current_directory)
future_directory <- resolve_shared_input(future_directory)
study_area_file <- resolve_shared_input(study_area_file)
saved_bias_scheme_file <- resolve_shared_input(saved_bias_scheme_file)
saved_background_points_file <- resolve_shared_input(saved_background_points_file)
spatial_fold_reference_csv <- resolve_shared_input(spatial_fold_reference_csv)
if (!file.exists(occurrence_source_file))
  stop('Missing selected ',toupper(occurrence_input_format),
       ' occurrence file in parent input directory: ',occurrence_source_file)
if (!dir.exists(current_directory)) stop("Missing predictor folder in parent input directory: ", current_directory)
# The optional future directory may be absent. Its path remains well defined.
message("Shared input directory: ", shared_input_directory)
message("Engine output directory: ", file.path(script_directory, results_directory))

# On macOS, prefer Cairo where available; Quartz does not support
# compression in the TIFF device used for publication figures.
if (identical(Sys.info()[["sysname"]], "Darwin") &&
    isTRUE(capabilities("cairo"))) options(bitmapType = "cairo")

# ------------------------------ DEPENDENCIES --------------------------------
options(scipen = 9999)
required <- c("sf", "terra", "maxnet", "ENMeval", "fields", "raster")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) && install_missing_packages) install.packages(missing)
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install these required packages: ", paste(missing, collapse = ", "))
# Use maxnet for fitting; terra for file-backed spatial predictions.
# No Java, raster, or dismo package is loaded.
suppressPackageStartupMessages(library(terra))
suppressPackageStartupMessages(library(maxnet))
# Shared streaming AICc calculation must be in the working directory.
aicc_helper_path <- normalizePath("maxent_streamed_aicc_helpers.R",
                                  winslash = "/", mustWork = TRUE)
source(aicc_helper_path, local = FALSE)
source("maxnet_engine_helpers.R", local = FALSE)
source("maxent_fold_predictor_screen.R", local = FALSE)
source("maxnet_categorical_coverage.R", local = FALSE)


# Keep terra file-backed and use a separate folder for its temporary files.
dir.create(results_directory, recursive = TRUE, showWarnings = FALSE)
results_directory <- normalizePath(results_directory, winslash = "/", mustWork = TRUE)
temp_rasters <- file.path(results_directory, "terra_temporary")
dir.create(temp_rasters, recursive = TRUE, showWarnings = FALSE)
terra::terraOptions(tempdir = temp_rasters, memfrac = terra_memfrac,
                    memmax = terra_memmax_gb, progress = 1)
set.seed(random_seed)
msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

# Collect ordinary R memory; no Java VM is initialized.
collect_model_memory <- function() {
  invisible(gc(verbose = FALSE))
  invisible(NULL)
}

# CRITICAL: current=TRUE selects ALL current terra temporary raster files,
# including files in use. Never do that in a live workflow.
# With current=FALSE, orphan=TRUE, terra considers only orphaned temporary
# files. Input rasters, final GeoTIFFs, and files referenced by live rasters
# are never intentionally deleted here. Don't clean old-session files.
clean_orphaned_terra_files <- function() {
  # terra::tmpFiles(remove=TRUE) can call file.remove(NULL) when there are
  # NO orphan files. On some terra versions this raises:
  #   Error in file.remove(f) : invalid first filename
  # Enumerate first; only attempt to delete genuine, existing orphan paths.
  orphan_paths <- tryCatch(
    terra::tmpFiles(
      current = FALSE, orphan = TRUE, old = FALSE, remove = FALSE
    ),
    error = function(e) {
      warning("Could not list terra orphan files: ",
              conditionMessage(e), call. = FALSE)
      character(0)
    }
  )
  orphan_paths <- unique(as.character(orphan_paths))
  orphan_paths <- orphan_paths[
    !is.na(orphan_paths) & nzchar(orphan_paths)
  ]
  # Never delete arbitrary paths. terra's own temporary raster names
  # begin with spat_, and the paths must exist and be ordinary files.
  orphan_paths <- orphan_paths[
    grepl("^spat_", basename(orphan_paths)) &
    file.exists(orphan_paths) & !dir.exists(orphan_paths)
  ]
  if (length(orphan_paths) == 0) return(invisible(NULL))

  tryCatch({
    removed <- file.remove(orphan_paths)
    if (any(!removed)) {
      warning(sum(!removed), " orphaned terra file(s) could not be removed; ",
              "continuing normally.", call. = FALSE)
    }
  }, error = function(e) {
    warning("Orphaned terra cleanup skipped: ", conditionMessage(e),
            call. = FALSE)
  })
  invisible(NULL)
}

# Delete candidate-specific ENMeval output only AFTER the candidate
# model has been removed and R garbage collection has run. These are intermediate
# model tuning folders, never the final result/Maxent folders.
release_candidate <- function(candidate_path) {
  collect_model_memory()
  clean_orphaned_terra_files()
  if (dir.exists(candidate_path)) {
    unlink(candidate_path, recursive = TRUE, force = TRUE)
  }
  invisible(NULL)
}

# maxnet runs entirely in R; there is no Java runtime or model-jar setup.

if (!is.character(background_sampling_method) ||
    length(background_sampling_method) != 1L ||
    is.na(background_sampling_method) ||
    !(background_sampling_method %in% c("kde", "uniform", "saved", "fixed"))) {
  stop('background_sampling_method must be "kde", "uniform", "saved", or "fixed".')
}
is_saved_sampling <- identical(background_sampling_method, "saved")
is_fixed_sampling <- identical(background_sampling_method, "fixed")
fixed_points_file_resolved <- NA_character_
fixed_points_file_md5 <- NA_character_
fixed_grid_sidecar_resolved <- NA_character_  # unused; retained for legacy summary compatibility
fixed_grid_sidecar_md5 <- NA_character_
if (is_fixed_sampling) {
  if (!is.character(saved_background_points_file) ||
      length(saved_background_points_file) != 1L ||
      is.na(saved_background_points_file) || !nzchar(saved_background_points_file))
    stop('With background_sampling_method="fixed", supply saved_background_points_file.')
  fixed_points_file_resolved <- normalizePath(saved_background_points_file,
                                               winslash="/", mustWork=TRUE)
  fixed_points_file_md5 <- unname(tools::md5sum(fixed_points_file_resolved))
  if (!tolower(tools::file_ext(fixed_points_file_resolved)) %in% c("csv", "gpkg"))
    stop('Fixed background points must be supplied as CSV or GPKG.')
  # Avoid overwriting the user's source file when exporting this run's points.
  output_paths <- file.path(results_directory,
                            c("background_points.csv", "background_points.gpkg"))
  source_norm <- normalizePath(fixed_points_file_resolved, winslash="/", mustWork=TRUE)
  if (source_norm %in% normalizePath(output_paths, winslash="/", mustWork=FALSE))
    stop('Fixed background input would be overwritten by results output. ',
         'Move the input file outside results/ or choose a different results_directory.')

} else if (!is.null(saved_background_points_file)) {
  message("saved_background_points_file is ignored unless background_sampling_method='fixed'.")
}
saved_bias_scheme_file_resolved <- NA_character_
saved_scheme_md5 <- NA_character_
saved_scheme <- NULL
if (is_saved_sampling) {
  if (!is.character(saved_bias_scheme_file) ||
      length(saved_bias_scheme_file) != 1L ||
      is.na(saved_bias_scheme_file) || !nzchar(saved_bias_scheme_file)) {
    stop('With background_sampling_method="saved", supply saved_bias_scheme_file.')
  }
  saved_bias_scheme_file_resolved <- normalizePath(saved_bias_scheme_file,
                                                 winslash="/", mustWork=TRUE)
  saved_scheme_md5 <- unname(tools::md5sum(saved_bias_scheme_file_resolved))
  destination_scheme <- normalizePath(file.path(results_directory,
                            "background_bias_scheme.rds"), winslash="/",
                            mustWork=FALSE)
  if (identical(saved_bias_scheme_file_resolved, destination_scheme)) {
    stop("The saved bias source file is also this run's output file. ",
         "Choose a new results_directory so the source remains unchanged.")
  }
} else if (!is.null(saved_bias_scheme_file)) {
  message("saved_bias_scheme_file is ignored unless background_sampling_method='saved'.")
}
effective_sampling_method <- background_sampling_method
if (!is.numeric(background_target) || length(background_target) != 1L ||
    !is.finite(background_target) || background_target < 1 ||
    background_target != floor(background_target) ||
    background_target > .Machine$integer.max ||
    !is.numeric(sampling_batch_size) || length(sampling_batch_size) != 1L ||
    !is.finite(sampling_batch_size) || sampling_batch_size < 1 ||
    sampling_batch_size != floor(sampling_batch_size) ||
    !is.numeric(maximum_sampling_proposals) ||
    length(maximum_sampling_proposals) != 1L ||
    !is.finite(maximum_sampling_proposals) ||
    maximum_sampling_proposals < 1 ||
    maximum_sampling_proposals != floor(maximum_sampling_proposals)) {
  stop("Invalid background sample size, batch size, or proposal settings.")
}
if (background_sampling_method == "kde" && !is.null(kde_bandwidth_m)) {
  if (!is.numeric(kde_bandwidth_m) ||
      !(length(kde_bandwidth_m) %in% c(1L, 2L)) ||
      any(!is.finite(kde_bandwidth_m)) ||
      any(kde_bandwidth_m <= 0)) {
    stop("kde_bandwidth_m must be NULL or one/two positive numeric values in meters.")
  }
}
background_target <- as.integer(background_target)
msg("Background sampling method: ", background_sampling_method)

# --------------------------- FILE-BACKED PREDICTORS --------------------------
# Shared reader detects individual ASCII/GeoTIFF layers, multiple bands per
# GeoTIFF, and mixtures, without loading or converting full raster arrays.
source("maxent_predictor_input_helpers.R", local = FALSE)

msg("Opening current predictor files as disk-backed references ...")
env_current <- read_predictor_directory(
  current_directory, band_names = multiband_band_names,
  manifest_file = file.path(results_directory, "input_predictors_current.csv"))
ref <- env_current[[1]]

# A saved bias scheme consists ONLY of a compact Gaussian mixture definition
# (or a uniform-cell flag), not a KDE raster, background points, or Maxent fit.
# Validate geographic compatibility BEFORE sampling or fitting anything.
source_grid_metadata <- function(r) {
  list(crs_wkt = terra::crs(r),
       extent = c(terra::xmin(r), terra::xmax(r),
                  terra::ymin(r), terra::ymax(r)),
       resolution = as.numeric(terra::res(r)),
       dimensions = c(terra::nrow(r), terra::ncol(r)))
}
current_grid_metadata <- source_grid_metadata(ref)
if (is_saved_sampling) {
  saved_scheme <- readRDS(saved_bias_scheme_file_resolved)
  if (!is.list(saved_scheme) ||
      !identical(saved_scheme$format, "maxent_background_bias_scheme") ||
      !identical(as.integer(saved_scheme$version), 1L) ||
      !is.character(saved_scheme$type) ||
      length(saved_scheme$type) != 1L ||
      !(saved_scheme$type %in% c("gaussian_kde", "uniform_cells"))) {
    stop("Saved bias file is not a compatible version-1 bias scheme: ",
         saved_bias_scheme_file_resolved)
  }
  source_grid <- saved_scheme$grid
  if (!is.list(source_grid) || length(source_grid$extent) != 4L ||
      !is.numeric(source_grid$extent) ||
      !all(is.finite(source_grid$extent)) ||
      !is.character(source_grid$crs_wkt) ||
      length(source_grid$crs_wkt) != 1L ||
      is.na(sf::st_crs(source_grid$crs_wkt)) ||
      !(sf::st_crs(source_grid$crs_wkt) ==
          sf::st_crs(current_grid_metadata$crs_wkt))) {
    stop("Saved bias scheme uses a different or invalid predictor-grid CRS. ",
         "This version requires the SAME grid CRS and geographic extent.")
  }
  tolerance <- max(1e-10, 1e-4 * min(current_grid_metadata$resolution))
  if (any(abs(as.numeric(source_grid$extent) -
              current_grid_metadata$extent) > tolerance)) {
    stop("Saved bias scheme raster extent differs from the current raster. ",
         "Source extent: ", paste(source_grid$extent, collapse=", "),
         "; current extent: ", paste(current_grid_metadata$extent, collapse=", "))
  }
  if (!isTRUE(all.equal(source_grid$resolution,
                        current_grid_metadata$resolution))) {
    warning("Saved bias scheme has a different raster cell resolution. ",
            "The continuous KDE is reusable, but sampled cells will differ.")
  }
  effective_sampling_method <- if (saved_scheme$type == "gaussian_kde")
    "kde" else "uniform"
  if (effective_sampling_method == "kde") {
    coord <- saved_scheme$centers_xy
    widths <- saved_scheme$bandwidth_sd_xy
    if (!is.matrix(coord) || ncol(coord) != 2L || nrow(coord) < 1L ||
        !is.numeric(coord) || any(!is.finite(coord)) ||
        !is.numeric(widths) || length(widths) != 2L ||
        any(!is.finite(widths)) || any(widths <= 0) ||
        !is.character(saved_scheme$kde_crs_wkt) ||
        length(saved_scheme$kde_crs_wkt) != 1L ||
        is.na(sf::st_crs(saved_scheme$kde_crs_wkt))) {
      stop("Saved KDE definition has invalid centers, bandwidths, or CRS.")
    }
  }
  msg("Using SAVED bias scheme from ", saved_bias_scheme_file_resolved,
      " (", saved_scheme$type, ")")
  # Same raster extent != same NA/valid-data footprint. The ordinary
  # environmental-data and occurrence-cell filters remain active.
  if (identical(validation_method, "spatial_cv") &&
      identical(effective_sampling_method, "kde")) {
    warning("Spatial validation with SAVED KDE: confirm its source occurrences ",
            "are independent of all withheld target-species records. ",
            "Otherwise the saved KDE can leak information into training.")
  }
}
# FIXED POINTS: use supplied CSV/GPKG coordinates on the CURRENT raster grid.
# No old grid, sidecar RDS, or prior KDE provenance validation is imposed.
# CSV coordinates have a user-selected CRS; GPKG supplies its embedded CRS.
fixed_source_points <- NULL
fixed_source_bias_type <- "user_supplied_unverified"
if (is_fixed_sampling) {
  source("maxent_fixed_background_import.R", local=FALSE)
  fixed_source_points <- maxent_read_fixed_background_points(
    fixed_points_file_resolved, ref,
    csv_crs=background_csv_crs,
    csv_x_column=background_csv_x_column,
    csv_y_column=background_csv_y_column,
    gpkg_layer=background_gpkg_layer
  )
  effective_sampling_method <- "fixed"
  if (background_target != nrow(fixed_source_points)) {
    msg("FIXED mode: ignoring background_target=", background_target,
        "; using ALL ", nrow(fixed_source_points), " supplied cells without resampling.")
    background_target <- as.integer(nrow(fixed_source_points))
  }
  msg("Mapped ", nrow(fixed_source_points),
      " supplied background locations to unique cells on CURRENT predictor grid.")
  if (identical(validation_method,"spatial_cv"))
    message("Fixed background provenance accepted as supplied. If the original KDE ",
            "used withheld occurrences, spatial evaluation is not strictly independent.")
}

if (terra::nlyr(env_current) == 0L) stop("No current predictor layers")
if (terra::is.lonlat(ref)) {
  msg("Current predictors are geographic; a meter-based projection will be ",
      "used for KDE coordinates only (not for raster reprojection).")
}

env_future <- read_predictor_directory(
  future_directory, required = FALSE, band_names = multiband_band_names,
  manifest_file = file.path(results_directory, "input_predictors_future.csv"))
if (!is.null(env_future)) {
  if (!setequal(names(env_current), names(env_future))) {
    stop("Current and future predictor BAND names do not match. ",
         "Current: ", paste(names(env_current), collapse = ", "),
         "; future: ", paste(names(env_future), collapse = ", "),
           ". For unnamed multiband TIFFs, use identical band order and ",
           "multiband_band_names, or embed descriptive band names in both ",
           "GeoTIFFs. See input_predictors_current.csv and ",
           "input_predictors_future.csv in results/ for the actual mapping.")
  }
  env_future <- env_future[[names(env_current)]]
  current_crs <- sf::st_crs(terra::crs(env_current))
  future_crs <- sf::st_crs(terra::crs(env_future))
  if (!isTRUE(current_crs == future_crs)) {
    mismatch_msg <- paste0('CURRENT/FUTURE CRS MISMATCH: current=',
      terra::crs(env_current,proj=TRUE),'; future=',
      terra::crs(env_future,proj=TRUE),'. These are different coordinate systems. ',
      'Verify both datasets and regional interpretation before proceeding.')
    if (!isTRUE(allow_future_crs_mismatch))
      stop(mismatch_msg,' To intentionally permit this, set ',
           'allow_future_crs_mismatch <- TRUE.')
    warning('EXPLICITLY ALLOWED ',mismatch_msg,call.=FALSE)
  }
}
# Normalize categorical settings. character(0) means NONE. Reject unknown
# filenames instead of silently treating a requested variable as continuous.
if (!is.character(categorical_variables)) {
  stop("categorical_variables must be character(0) or a character vector of predictor names.")
}
categorical_variables <- trimws(categorical_variables)
categorical_variables <- categorical_variables[nzchar(categorical_variables)]
if (length(categorical_variables)) {
  categorical_variables <- unique(make.names(categorical_variables))
  unknown_categorical <- setdiff(categorical_variables, names(env_current))
  if (length(unknown_categorical)) {
    stop("Categorical predictor(s) not found in current rasters: ",
         paste(unknown_categorical, collapse = ", "),
         ". Available predictor names: ", paste(names(env_current), collapse = ", "))
  }
} else {
  categorical_variables <- character(0)
}
msg("Predictors: ", paste(names(env_current), collapse = ", "))
if (length(categorical_variables)) {
  msg("Categorical predictors: ", paste(categorical_variables, collapse = ", "))
} else {
  msg("Categorical predictors: NONE (all predictors treated as continuous)")
}

# ---------------------------- OCCURRENCES -----------------------------------
source("maxent_occurrence_crs_helpers.R", local = FALSE)
msg("Reading ", toupper(occurrence_input_format), " occurrences: ", occurrence_source_file)
occurrence_input <- maxent_read_occurrence_input(
  occurrence_input_format, occurrence_csv, occurrence_gpkg,
  occurrence_gpkg_layer, occurrence_csv_crs, occ_x_column, occ_y_column)
occ_table <- occurrence_input$table
occ_raw_sf <- occurrence_input$points
occ_crs_info <- maxent_crs_info(occurrence_input$crs$wkt)
current_crs_info <- maxent_crs_info(terra::crs(env_current))
future_crs_info <- if (is.null(env_future)) NULL else maxent_crs_info(terra::crs(env_future))
msg('Occurrence CRS: ',occ_crs_info$label,' (',occurrence_input$crs_origin,')')
msg('Current predictors CRS: ',current_crs_info$label)
msg('Future predictors CRS: ',if (is.null(future_crs_info)) 'NOT PROVIDED' else future_crs_info$label)

# Only KDE sampling needs a projected coordinate system in meters.
# Uniform and fixed sampling use existing raster cells, without KDE projection.
if (effective_sampling_method == "kde") {
  # Reuse the saved kernel's CRS; do NOT recenter the saved distribution on
  # the new species. New KDEs retain the original auto-projection behavior.
  if (is_saved_sampling) kde_metric_crs <- saved_scheme$kde_crs_wkt
  # Choose a regional metric CRS based on ACTUAL occurrence geography.
  # LAEA works well for broad regional extents that cross several UTM zones.
  # Unlike EPSG:3083, this makes no assumption that observations are in Texas.
  # The environmental raster is NEVER reprojected for the KDE calculation.
  if (is.null(kde_metric_crs)) {
    ll <- sf::st_coordinates(sf::st_transform(occ_raw_sf, "EPSG:4326"))
    # Circular longitude mean also handles occurrences straddling the dateline.
    lon_rad <- ll[, 1] * pi / 180
    lon_center <- atan2(mean(sin(lon_rad)), mean(cos(lon_rad))) * 180 / pi
    lat_center <- mean(ll[, 2])
    kde_metric_crs <- sprintf(
      "+proj=laea +lat_0=%.8f +lon_0=%.8f +datum=WGS84 +units=m +no_defs +type=crs",
      lat_center, lon_center
    )
    msg("AUTO KDE CRS: Lambert Azimuthal Equal Area centered at ",
        round(lon_center, 4), " longitude, ", round(lat_center, 4),
        " latitude (meters).")
  } else {
    msg("User-selected KDE metric CRS: ", kde_metric_crs)
  }
  
  # Verify that the coordinate reference system is a valid, projected,
  # meter-based CRS. Do not silently interpret degrees or feet as meters.
  kde_crs_check <- sf::st_crs(kde_metric_crs)
  if (is.na(kde_crs_check)) stop("Invalid kde_metric_crs. Set NULL for automatic selection.")
  if (isTRUE(sf::st_is_longlat(sf::st_sfc(sf::st_point(c(0, 0)),
                                          crs = kde_crs_check)))) {
    stop("kde_metric_crs must be PROJECTED in METERS; EPSG:4326 uses degrees.")
  }
  unit_name <- tolower(kde_crs_check$units_gdal)
  if (length(unit_name) != 1L || is.na(unit_name) ||
      !unit_name %in% c("metre", "meter", "metres", "meters", "m")) {
    stop("kde_metric_crs units must be METERS; detected: ", unit_name)
  }
} else {
  msg("Non-KDE background sampling: KDE CRS and bandwidth are not used.")
}
occ_ref_sf <- sf::st_transform(occ_raw_sf, terra::crs(ref))
occ_ref_xy <- sf::st_coordinates(occ_ref_sf)[, 1:2, drop = FALSE]
occ_cell_all <- terra::cellFromXY(ref, occ_ref_xy)
# Each input record is tracked until excluded or retained; no duplicate removal
# is hidden from the reporting summary.
occurrence_status <- rep('invalid_input_coordinates',occurrence_input$input_count)
occurrence_status[occurrence_input$record_ids] <- 'outside_current_raster_extent'
occurrence_source_ids <- occurrence_input$record_ids

# Study area optional: if omitted, the current raster footprint determines
# membership, without creating any polygon, raster mask, or buffer.
study_geom <- NULL
if (!is.null(study_area_file) && nzchar(study_area_file)) {
  area <- sf::st_read(study_area_file, quiet = TRUE)
  if (!nrow(area)) stop("Study area has no features.")
  if (!all(sf::st_geometry_type(area) %in% c("POLYGON", "MULTIPOLYGON"))) {
    stop("study_area_file must contain polygon features.")
  }
  area <- sf::st_make_valid(sf::st_transform(area, terra::crs(ref)))
  study_geom <- sf::st_union(sf::st_geometry(area))
}

inside_area <- function(xy) {
  if (!nrow(xy)) return(logical(0))
  if (is.null(study_geom)) return(rep(TRUE, nrow(xy)))
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]),
                      coords = c("x", "y"), crs = terra::crs(ref))
  lengths(sf::st_intersects(pts, study_geom)) > 0L
}

# Numeric cell extraction reads only requested cells from file-backed rasters.
get_values <- function(cells) {
  if (!length(cells)) return(data.frame())
  dat <- terra::extract(env_current, as.numeric(cells))
  dat <- as.data.frame(dat)
  if (ncol(dat) == terra::nlyr(env_current) + 1L &&
      names(dat)[1] %in% c("ID", "cell")) {
    dat <- dat[, -1, drop = FALSE]
  }
  if (nrow(dat) != length(cells) || ncol(dat) != terra::nlyr(env_current)) {
    stop("Unexpected terra::extract result; inspect raster cell extraction.")
  }
  names(dat) <- names(env_current)
  dat
}
valid_values <- function(dat) {
  if (nrow(dat) == 0L) return(logical(0))
  rowSums(vapply(dat, function(z) is.finite(as.numeric(z)), logical(nrow(dat)))) == ncol(dat)
}

# Drop occurrence duplicates by environmental cell, and all cells with any
# missing predictor values or outside the optional vector study polygon.
msg("Checking occurrence cells and extracting only their predictor values ...")
keep <- !is.na(occ_cell_all)
occurrence_source_ids <- occurrence_source_ids[keep]
occurrence_status[occurrence_source_ids] <- 'duplicate_raster_cell'
occ_cell_all <- occ_cell_all[keep]
occ_ref_xy <- occ_ref_xy[keep, , drop = FALSE]
if (!length(occ_cell_all)) stop("No occurrences fall within the predictor grid.")
unique_ok <- !duplicated(occ_cell_all)
occurrence_source_ids <- occurrence_source_ids[unique_ok]
occurrence_status[occurrence_source_ids] <- 'outside_study_area'
occ_cells <- occ_cell_all[unique_ok]
occ_xy_ref <- occ_ref_xy[unique_ok, , drop = FALSE]
area_ok <- inside_area(occ_xy_ref)
occurrence_source_ids <- occurrence_source_ids[area_ok]
occurrence_status[occurrence_source_ids] <- 'missing_predictor_values'
occ_cells <- occ_cells[area_ok]
occ_xy_ref <- occ_xy_ref[area_ok, , drop = FALSE]
if (!length(occ_cells)) stop("No occurrences remain inside study area.")
occ_env <- get_values(occ_cells)
valid <- valid_values(occ_env)
occurrence_status[occurrence_source_ids[valid]] <- 'retained'
occ_cells <- occ_cells[valid]
occ_xy_ref <- occ_xy_ref[valid, , drop = FALSE]
occ_env <- occ_env[valid, , drop = FALSE]
if (length(occ_cells) < 3) stop("Fewer than 3 unique, valid occurrence cells remain.")
occ_sf <- sf::st_as_sf(data.frame(x = occ_xy_ref[, 1], y = occ_xy_ref[, 2]),
                        coords = c("x", "y"), crs = terra::crs(ref))
# Distribution is defined by occupied CELL CENTERS, as in the original.
occ_center_ref <- terra::xyFromCell(ref, occ_cells)
occ_center_sf <- sf::st_as_sf(
  data.frame(x = occ_center_ref[, 1], y = occ_center_ref[, 2]),
  coords = c("x", "y"), crs = terra::crs(ref)
)
msg("Retained ", length(occ_cells), " unique occurrence cells (original records: ",
    occurrence_input$input_count, ").")
# Audit saved BEFORE fitting models, including any discarded original features.
maxent_write_input_crs_report(
  results_directory, occurrence_input, occurrence_input_format,
  current_directory, future_directory, env_current, env_future,
  missing_predictor_crs, allow_future_crs_mismatch, occurrence_status)
msg('Occurrence records outside current raster extent: ',
    sum(occurrence_status == 'outside_current_raster_extent'))
msg('Occurrence records with missing/nonfinite predictor values: ',
    sum(occurrence_status == 'missing_predictor_values'))

kde_bandwidth_sd_xy <- c(NA_real_, NA_real_)
kde_bandwidth_method <- "not_applicable_non_kde"
occ_kde_xy <- NULL
if (effective_sampling_method == "kde") {
  if (is_saved_sampling) {
    # The entire mixture (centers + X/Y Gaussian SDs + original KDE CRS)
    # comes from the external run. Do NOT re-estimate from this species.
    occ_kde_xy <- saved_scheme$centers_xy
    kde_bandwidth_sd_xy <- as.numeric(saved_scheme$bandwidth_sd_xy)
    kde_bandwidth_method <- paste0("reused_", saved_scheme$bandwidth_method)
  } else {
    occ_kde_xy <- sf::st_coordinates(
      sf::st_transform(occ_center_sf, kde_metric_crs))[, 1:2, drop = FALSE]
  }

  # -------------------------- KDE BANDWIDTH SELECTION --------------------------
  # MASS::kde2d() defaults to bandwidth.nrd(x) and bandwidth.nrd(y), then
  # divides those values by 4 before evaluating Gaussian kernels. The effective
  # Gaussian SD in each direction is therefore:
  #   1.06 * min(sd(z), IQR(z)/1.34) * length(z)^(-1/5)
  # This formula uses the unique occurrence-occupied cell centers as in the
  # original script, expressed in projected metric coordinates. No raster KDE.
  if (is_saved_sampling) {
    # Saved width already loaded; user kde_bandwidth_m is not applied.
  } else if (is.null(kde_bandwidth_m)) {
    kde_bandwidth_sd_xy <- vapply(1:2, function(j) {
      z <- occ_kde_xy[, j]
      spread <- min(stats::sd(z), stats::IQR(z) / 1.34)
      1.06 * spread * length(z)^(-1/5)
    }, numeric(1))
    kde_bandwidth_method <- "automatic_MASS_kde2d_normal_reference"
  } else {
    kde_bandwidth_sd_xy <- rep(kde_bandwidth_m, length.out = 2L)
    kde_bandwidth_method <- "manual_Gaussian_SD_meters"
  }
  if (any(!is.finite(kde_bandwidth_sd_xy)) || any(kde_bandwidth_sd_xy <= 0)) {
    stop("KDE bandwidth calculated as nonpositive/nonfinite, perhaps because ",
         "occurrences have no X or Y spread. Set kde_bandwidth_m manually.")
  }
  msg("KDE Gaussian SD X = ", signif(kde_bandwidth_sd_xy[1], 6),
      " meters, Y = ", signif(kde_bandwidth_sd_xy[2], 6),
      " meters (", kde_bandwidth_method, ").")
}
# ----------------- OPTIONAL LOW-RAM ELIGIBLE CELL CENSUS ---------------------
count_eligible_cells <- function() {
  nr <- terra::nrow(ref)
  nc <- terra::ncol(ref)
  # At least one full raster row must be read; bounded by raster width.
  rows_per_block <- max(1L, floor(census_max_cells_per_block / nc))
  occupied <- new.env(hash = TRUE, parent = emptyenv())
  for (id in occ_cells) assign(as.character(id), TRUE, envir = occupied)
  nvalid <- 0
  terra::readStart(env_current)
  on.exit(terra::readStop(env_current), add = TRUE)
  for (r in seq.int(1L, nr, by = rows_per_block)) {
    nr_this <- min(rows_per_block, nr - r + 1)
    v <- terra::readValues(env_current, row = r, nrows = nr_this, mat = TRUE)
    if (!is.matrix(v)) v <- as.matrix(v)
    ok <- which(rowSums(is.finite(v)) == ncol(v))
    rm(v)
    if (!length(ok)) next
    ids <- (as.double(r) - 1) * nc + ok
    ids <- ids[inside_area(terra::xyFromCell(ref, ids))]
    if (!length(ids)) next
    present <- vapply(ids, function(i) exists(as.character(i), envir = occupied,
                                                inherits = FALSE), logical(1))
    nvalid <- nvalid + sum(!present)
  }
  nvalid
}
exact_eligible_count <- NA_real_
if (isTRUE(count_all_eligible_cells)) {
  msg("Counting all environmentally eligible, non-occurrence cells (slow I/O) ...")
  exact_eligible_count <- count_eligible_cells()
  msg("Eligible cells: ", format(exact_eligible_count, big.mark = ","))
  if (exact_eligible_count == 0) stop("No background cells are eligible.")
}

# ---------------------- BACKGROUND POINT SAMPLER -----------------------------
# "kde" proposes coordinates from Gaussian mixtures centered on occurrence
# cells. "fixed" reuses previously selected valid cell IDs exactly, with no
# proposal generation. "uniform" proposes predictor-cell IDs from a discrete uniform
# distribution across ALL raster cells. After environmental, occupancy and
# optional study polygon rejection, the uniform proposals are equally likely
# across valid background cells. Neither mode reads all cells into R memory.
if (is_fixed_sampling) {
  msg("Reusing EXACT ",nrow(fixed_source_points),
      " saved background cells; no KDE or uniform proposals generated.")
  selected_cells <- as.numeric(fixed_source_points$raster_cell)
  if (any(selected_cells %in% occ_cells)) {
    stop("Cannot reuse exact background points: ",
         sum(selected_cells %in% occ_cells),
         " saved background cell(s) are occupied by this run's occurrences. ",
         "Exact reuse requires NO overlap; use KDE/uniform instead or correct ",
         "the source data.")
  }
  inside <- inside_area(terra::xyFromCell(ref, selected_cells))
  if (!all(inside)) stop("Cannot reuse fixed backgrounds: ",sum(!inside),
                          " points outside the current study-area polygon.")
  # Extract only selected cells, in modest chunks. Stops rather than silently
  # reducing/changing the background sample if any predictor value is invalid.
  invalid_count <- 0L
  for (idx0 in seq.int(1L, length(selected_cells), by=as.integer(sampling_batch_size))) {
    idx <- idx0:min(length(selected_cells), idx0+as.integer(sampling_batch_size)-1L)
    invalid_count <- invalid_count + sum(!valid_values(get_values(selected_cells[idx])))
  }
  if (invalid_count) {
    stop("Cannot reuse fixed backgrounds: ", invalid_count,
         " saved cell(s) have NA/nonfinite predictor values in the new run. ",
         "A strict identical background sample is impossible with these ",
         "predictors. The script did NOT substitute other locations.")
  }
  selected_n <- length(selected_cells)
  proposed_total <- 0L
} else {
  msg("Sampling up to ", background_target, " unique ", effective_sampling_method,
      " background cells (setting: ", background_sampling_method, ") ...")
  max_keep <- background_target
  if (is.finite(exact_eligible_count)) max_keep <- as.integer(min(max_keep, exact_eligible_count))

  selected_cells <- numeric(max_keep)
  selected_n <- 0L
  proposed_total <- 0
  selected_ids <- new.env(parent = emptyenv(), hash = TRUE)
  occ_ids <- new.env(parent = emptyenv(), hash = TRUE)
  for (id in occ_cells) assign(as.character(id), TRUE, envir = occ_ids)

  # A cell ID is a sufficient uniqueness check: no pairwise distance calculations.
  accept_background <- function(cell) {
    cell_key <- as.character(cell)
    if (exists(cell_key, envir = selected_ids, inherits = FALSE)) return(FALSE)
    selected_n <<- selected_n + 1L
    selected_cells[selected_n] <<- cell
    assign(cell_key, TRUE, envir = selected_ids)
    TRUE
  }

  batch <- 0L
  while (selected_n < max_keep && proposed_total < maximum_sampling_proposals) {
    batch <- batch + 1L
    m <- as.integer(min(sampling_batch_size,
                        maximum_sampling_proposals - proposed_total))

    if (effective_sampling_method == "kde") {
      centers <- sample.int(nrow(occ_kde_xy), size = m, replace = TRUE)
      proposal_xy <- cbind(
        rnorm(m, mean = occ_kde_xy[centers, 1], sd = kde_bandwidth_sd_xy[1]),
        rnorm(m, mean = occ_kde_xy[centers, 2], sd = kde_bandwidth_sd_xy[2])
      )
      # Transform candidate points, not environmental rasters.
      candidates_metric <- sf::st_as_sf(
        data.frame(x = proposal_xy[, 1], y = proposal_xy[, 2]),
        coords = c("x", "y"), crs = kde_metric_crs
      )
      candidates_ref <- sf::st_transform(candidates_metric, terra::crs(ref))
      cells <- terra::cellFromXY(ref,
        sf::st_coordinates(candidates_ref)[, 1:2, drop = FALSE])
      rm(centers, proposal_xy, candidates_metric, candidates_ref)
    } else {
      # Uniform among raster CELL IDs (not uniform lon/lat, nor uniform metric
      # area). This matches Maxent's usual uniform-by-background-cell design.
      # The numeric method also supports grids with > 2^31-1 cells.
      cells <- floor(stats::runif(m, min = 0, max = terra::ncell(ref))) + 1
    }
    proposed_total <- proposed_total + m
    cells <- unique(cells[!is.na(cells)])
    if (!length(cells)) next
    cells <- cells[!vapply(cells, function(i) exists(as.character(i), envir = occ_ids,
                                                   inherits = FALSE), logical(1))]
    if (!length(cells)) next
    cells <- cells[!vapply(cells, function(i) exists(as.character(i), envir = selected_ids,
                                                   inherits = FALSE), logical(1))]
    if (!length(cells)) next
    center_xy_ref <- terra::xyFromCell(ref, cells)
    keep <- inside_area(center_xy_ref)
    cells <- cells[keep]
    if (!length(cells)) next
    extracted <- get_values(cells)
    good <- valid_values(extracted)
    cells <- cells[good]
    rm(extracted)
    if (!length(cells)) next
    for (i in seq_along(cells)) {
      if (selected_n >= max_keep) break
      accept_background(cells[i])
    }
    if (batch %% sampling_progress_batches == 0L) {
      msg("Accepted ", selected_n, "/", background_target,
          " | proposals ", proposed_total, "/", maximum_sampling_proposals)
    }
  }
  if (selected_n == 0L) {
    stop("No background cells accepted. Check predictor coverage, study area, ",
         "sampling settings, or KDE bandwidth (if applicable).")
  }
  selected_cells <- selected_cells[seq_len(selected_n)]

 }
# Ensure the full valid raster domain is representable by the categorical
# training data. Biased KDE points can miss spatially rare biome values even
# when those values occur in valid environmental cells. Never invent an effect
# for an unobserved biome by silently mapping it onto another category.
background_before_categorical_coverage <- length(selected_cells)
if (length(categorical_variables)) {
  if (!isTRUE(ensure_categorical_coverage)) {
    message("Categorical supplementation OFF: classes absent from training ",
            "will be documented and assigned NoData (NA), never zero suitability.")
  } else {
    old_n <- length(selected_cells)
    selected_cells <- maxnet_ensure_categorical_coverage(
      env = env_current, categorical_variables = categorical_variables,
      selected_cells = selected_cells, occ_cells = occ_cells,
      valid_values = valid_values, inside_area = inside_area,
      get_values = get_values, results_directory = results_directory,
      random_seed = random_seed,
      minimum_background_per_class = categorical_background_min_per_class,
      sampling_method = background_sampling_method,
      chunk_cells = aicc_chunk_cells)
    selected_n <- length(selected_cells)
    if (selected_n > background_target) {
      warning("Categorical coverage requires ", selected_n,
              " backgrounds, exceeding the requested target ", background_target,
              ". Added categories are recorded separately.", call. = FALSE)
    }
    if (selected_n != old_n) msg("Categorical coverage: ", old_n,
                                " original and ", selected_n - old_n,
                                " supplementary backgrounds.")
  }
}
# Output background vectors and environmental data (only accepted/verified cells).
bg_center_xy <- terra::xyFromCell(ref, selected_cells)
bg_sf <- sf::st_as_sf(data.frame(
  bg_id = seq_len(selected_n),
  raster_cell = selected_cells,
  x = bg_center_xy[, 1], y = bg_center_xy[, 2]),
  coords = c("x", "y"), crs = terra::crs(ref), remove = FALSE
)
bg_env <- get_values(selected_cells)
if (!all(valid_values(bg_env))) stop("Unexpected NA in accepted background data.")
sf::st_write(bg_sf, file.path(results_directory, "background_points.gpkg"),
             delete_dsn = TRUE, quiet = TRUE)
write.csv(cbind(sf::st_drop_geometry(bg_sf), bg_env),
          file.path(results_directory, "background_points.csv"), row.names = FALSE)
sf::st_write(occ_sf, file.path(results_directory, "retained_occurrences.gpkg"),
             delete_dsn = TRUE, quiet = TRUE)

# Write portable source grid and background distribution metadata in EVERY run.
# KDE/uniform schemes may be reused for NEW draws, whereas exact locations for
# FIXED mode are exported as background_points.csv and .gpkg. The RDS
# is OUTPUT metadata only; it is never required to IMPORT fixed backgrounds.
bias_scheme_output <- file.path(results_directory, "background_bias_scheme.rds")
bias_scheme <- list(
  format = "maxent_background_bias_scheme", version = 1L,
  type = if (effective_sampling_method == "kde") "gaussian_kde" else
    if (effective_sampling_method == "fixed") "fixed_points" else "uniform_cells",
  grid = current_grid_metadata,
  kde_crs_wkt = if (effective_sampling_method == "kde")
    sf::st_crs(kde_metric_crs)$wkt else NULL,
  centers_xy = if (effective_sampling_method == "kde")
    unname(occ_kde_xy) else NULL,
  bandwidth_sd_xy = if (effective_sampling_method == "kde")
    as.numeric(kde_bandwidth_sd_xy) else NULL,
  bandwidth_method = kde_bandwidth_method,
  categorical_coverage_added = selected_n - background_before_categorical_coverage,
  categorical_coverage_enabled = isTRUE(ensure_categorical_coverage),
  fixed_cell_ids = if (is_fixed_sampling) as.numeric(selected_cells) else NULL,
  fixed_points_source = if (is_fixed_sampling) fixed_points_file_resolved else NULL,
  fixed_points_source_md5 = if (is_fixed_sampling) fixed_points_file_md5 else NULL,
  original_bias_type = if (is_fixed_sampling) fixed_source_bias_type else
    if (effective_sampling_method == "kde") "gaussian_kde" else "uniform_cells",
  created_at = as.character(Sys.time()),
  source_occurrence_csv = if (is_saved_sampling)
    saved_scheme$source_occurrence_csv else
    if (occurrence_input_format == 'csv') occurrence_source_file else NULL,
  source_occurrence_file = if (is_saved_sampling)
    saved_scheme$source_occurrence_file else occurrence_source_file,
  source_occurrence_format = occurrence_input_format,
  source_occurrence_layer = occurrence_input$source_layer,
  inherited_from = if (is_saved_sampling)
    saved_bias_scheme_file_resolved else NULL,
  notes = if (is_fixed_sampling)
    "Imported background coordinates mapped to current predictor grid; no KDE estimated or provenance checked."
  else paste0("Continuous KDE or uniform distribution; not necessarily the same points when reused. ",
              "Categorical coverage supplemental cells (non-KDE): ",
              selected_n - background_before_categorical_coverage, ".")
)
saveRDS(bias_scheme, bias_scheme_output, compress="xz", version=3)
rm(bias_scheme)
msg("Saved background scheme metadata: ", bias_scheme_output)

shortfall <- max(0, background_target - selected_n)
sampling_status <- if (is_fixed_sampling) "Imported coordinates mapped to unique current-grid background cells" else
  if (selected_n > background_target) "Target exceeded to ensure categorical coverage" else
  if (shortfall == 0) "Requested sample achieved" else
  "Fewer points accepted than requested; not necessarily the maximum feasible"
summary_bg <- data.frame(
  parameter = c("sampling_method", "requested_background", "sampled_background", "shortfall",
                "kde_bandwidth_x_m", "kde_bandwidth_y_m", "kde_bandwidth_method",
                "effective_sampling_method", "saved_bias_scheme_file",
                "saved_bias_scheme_md5", "fixed_background_points_file",
                "fixed_background_points_md5", "fixed_background_grid_sidecar_md5",
                "bias_scheme_export",
                "sampling_proposals", "proposal_limit", "eligible_cell_census_performed",
                "eligible_cells_excluding_occurrences", "retained_occurrence_cells",
                "categorical_coverage_added", "categorical_coverage_enabled", "status"),
  value = as.character(c(background_sampling_method, background_target, selected_n, shortfall,
                         kde_bandwidth_sd_xy[1], kde_bandwidth_sd_xy[2],
                         kde_bandwidth_method, effective_sampling_method,
                         saved_bias_scheme_file_resolved, saved_scheme_md5,
                         fixed_points_file_resolved, fixed_points_file_md5,
                         fixed_grid_sidecar_md5, bias_scheme_output, proposed_total,
                         maximum_sampling_proposals, isTRUE(count_all_eligible_cells),
                         exact_eligible_count, length(occ_cells),
                         selected_n - background_before_categorical_coverage,
                         isTRUE(ensure_categorical_coverage), sampling_status))
)
write.csv(summary_bg, file.path(results_directory, "background_sampling_summary.csv"),
          row.names = FALSE)
if (shortfall > 0) {
  warning("Only ", selected_n, " of ", background_target, " requested background points ",
          "were found before reaching the proposal limit. Additional eligible ",
          "cells may exist; this is not proof that the landscape is exhausted.")
}
msg("Generated ", selected_n, " background cells; target ", background_target,
    "; shortfall ", shortfall, ".")

# --------------------------- CONSTRUCT SWD TABLES ----------------------------
# ENMeval expects first 2 columns to be longitude and latitude even when
# predictor data are supplied directly. These lon/lat coordinates are used only
# for partitioning/plotting; predictor values come from file-backed extraction.
occ_ll <- sf::st_coordinates(sf::st_transform(occ_sf, "EPSG:4326"))[, 1:2, drop = FALSE]
bg_ll <- sf::st_coordinates(sf::st_transform(bg_sf, "EPSG:4326"))[, 1:2, drop = FALSE]
occ_swd <- data.frame(longitude = occ_ll[, 1], latitude = occ_ll[, 2], occ_env)
bg_swd <- data.frame(longitude = bg_ll[, 1], latitude = bg_ll[, 2], bg_env)

# All sampled categories must have consistent factor levels. The raster-block
# predictor converts categories using model$levels before calling maxnet.
for (v in categorical_variables) {
  codes <- c(as.character(occ_swd[[v]]),as.character(bg_swd[[v]]))
  if (anyNA(codes)) stop("Missing categorical predictor value: ",v)
  lvls <- sort(unique(codes))
  occ_swd[[v]] <- factor(as.character(occ_swd[[v]]),levels=lvls)
  bg_swd[[v]] <- factor(as.character(bg_swd[[v]]),levels=lvls)
}
write.csv(occ_swd, file.path(results_directory, "occurrence_swd.csv"), row.names = FALSE)
write.csv(bg_swd, file.path(results_directory, "background_swd.csv"), row.names = FALSE)

# Inventory the categorical classes on the full valid raster footprint.
# When supplementation is disabled, this documents classes not represented
# in the actual sampled training records. Nothing is imputed or resampled.
categorical_inventory <- NULL
if (length(categorical_variables) && !isTRUE(ensure_categorical_coverage)) {
  source("maxnet_categorical_coverage.R", local=FALSE)
  categorical_inventory <- maxnet_inventory_categories(
    env_current, categorical_variables, results_directory, aicc_chunk_cells)
  maxnet_report_training_category_support(
    categorical_inventory, occ_swd, bg_swd, categorical_variables,
    file.path(results_directory,"categorical_training_support_full_data.csv"))
}

# If a categorical variable has only one distinct training category in the
# complete occurrence+background sample, it has no estimable contrast.
# The variable is retained in the raster and audit, but is excluded from the
# all-data model; other predictors remain usable. Individual spatial folds
# perform their own independent version of this check in the worker.
full_categorical_support <- lapply(categorical_variables, function(v)
  sort(unique(c(as.character(occ_swd[[v]]),as.character(bg_swd[[v]])))))
names(full_categorical_support) <- categorical_variables
full_categorical_support <- lapply(full_categorical_support,function(z) z[!is.na(z)])
full_dropped_categorical <- names(full_categorical_support)[
  lengths(full_categorical_support) < 2L]
full_screen <- maxent_screen_fold_predictors(
  occ_swd, bg_swd, names(env_current), categorical_variables,
  fold_label="Full-data training", audit_file=file.path(
    results_directory,"full_data_predictor_screen.csv"))
full_dropped_categorical <- full_screen$omitted_categorical
full_fit_vars <- full_screen$predictors
full_fit_categorical <- intersect(categorical_variables, full_fit_vars)
full_fit_env_raster <- env_current[[full_fit_vars]]
full_tune_occ_swd <- occ_swd[, c("longitude","latitude",full_fit_vars),drop=FALSE]
full_tune_bg_swd <- bg_swd[, c("longitude","latitude",full_fit_vars),drop=FALSE]
for (v in full_fit_categorical) {
  lev <- full_categorical_support[[v]]
  full_tune_occ_swd[[v]] <- factor(as.character(full_tune_occ_swd[[v]]),levels=lev)
  full_tune_bg_swd[[v]] <- factor(as.character(full_tune_bg_swd[[v]]),levels=lev)
}
if (length(full_dropped_categorical))
  warning("Categorical predictor(s) with fewer than two observed training ",
    "classes will be OMITTED from all-data modeling: ",
    paste(full_dropped_categorical,collapse=", "),
    ". Unrepresented classes remain NoData in maps.",call.=FALSE)

# ------------------------- SPATIAL BLOCK CV --------------------------
# ENMeval-style model selection: EVERY candidate FC/RM is evaluated with
# identical outer geographic folds. A pooled table chooses ONE setting using
# minimum mean training delta AICc (ties: complexity, RM, FC).
# The selected combination is used in EVERY fold and in the final full-data
# model. As the folds are also used to choose parameters, these withheld-fold
# results describe cross-validation TUNING performance, NOT fully independent
# post-selection validation of the single fitted final model. To obtain an
# independent final evaluation, retain separate untouched test data.
# Sequential subprocesses keep fitting memory bounded; signed tune and fit
# checkpoints allow resumption without silently mixing old results.

publication_helper_file <- normalizePath("maxent_publication_helpers.R", winslash = "/", mustWork = FALSE)
if (!file.exists(publication_helper_file))
  stop("Missing maxent_publication_helpers.R in the working directory.")
source(publication_helper_file, local = FALSE)
source("maxent_spatial_classification_metrics.R", local = FALSE)
source("maxent_fold_range_metrics.R", local = FALSE)
source("maxent_spatial_cv_selection.R", local = FALSE)

if (!is.logical(skip_full_data_aicc_tuning) ||
    length(skip_full_data_aicc_tuning) != 1L ||
    is.na(skip_full_data_aicc_tuning))
  stop("skip_full_data_aicc_tuning must be TRUE or FALSE.")
if (!validation_method %in% c("auto", "spatial_cv")) {
  stop('validation_method must be "auto" or "spatial_cv".')
}
if (identical(validation_method, "spatial_cv")) {
  # The RStudio session acts as a CONTROLLER only. Each spatial block runs in a
  # sequential, fresh `Rscript --vanilla` child process; exiting the child
  # releases its R memory, native allocations and file handles.
  if (!spatial_test_bg_method %in% c("full", "uniform", "shared"))
    stop('spatial_test_bg_method must be "full", "uniform", or "shared".')
  if (!spatial_block_orientation %in% c("lat_lon","lon_lat","lon_lon","lat_lat"))
    stop("Block orientation must be lat_lon, lon_lat, lon_lon or lat_lat.")

  cvdir <- file.path(results_directory, "spatial_cv")
  dir.create(cvdir, recursive=TRUE, showWarnings=FALSE)
  if (nrow(occ_swd) < 12L) stop("Spatial 4-block CV needs at least 12 usable occurrences.")
  spatial_groups <- ENMeval::get.block(
    occ_swd[, c("longitude","latitude"), drop=FALSE],
    bg_swd[, c("longitude","latitude"), drop=FALSE],
    orientation=spatial_block_orientation
  )
  if (length(spatial_groups$occs.grp)!=nrow(occ_swd) ||
      length(spatial_groups$bg.grp)!=nrow(bg_swd) ||
      anyNA(spatial_groups$occs.grp) || anyNA(spatial_groups$bg.grp))
    stop("ENMeval::get.block did not assign every occurrence/background point.")

  if (!is.null(spatial_fold_reference_csv)) {
    specified <- read.csv(spatial_fold_reference_csv, stringsAsFactors=FALSE)
    if (!all(c("x","y","fold_block") %in% names(specified)) ||
        nrow(specified)!=nrow(occ_swd) ||
        !isTRUE(all.equal(as.numeric(specified$x),occ_swd$longitude,tolerance=1e-9)) ||
        !isTRUE(all.equal(as.numeric(specified$y),occ_swd$latitude,tolerance=1e-9)) ||
        !identical(as.integer(specified$fold_block),as.integer(spatial_groups$occs.grp)))
      stop("Spatial fold reference does not match occurrences and ENMeval blocks.")
    msg("Verified paired-reference spatial folds: ",spatial_fold_reference_csv)
  }
  fold_ids <- sort(unique(as.integer(spatial_groups$occs.grp)))
  if (length(fold_ids)!=4L) stop("Expected exactly four spatial occurrence blocks.")
  if (identical(spatial_test_bg_method, "full")) {
    msg("Spatial background scheme: ENMeval-style FULL validation: training BG ",
        "= 3/4 pooled geographic blocks; evaluation BG = the ENTIRE pooled sample.")
    if (identical(effective_sampling_method, "kde") && !is_saved_sampling) {
      msg("Sampling-bias caveat: the pooled KDE came from all occurrences, ",
          "including those later withheld for testing. Background allocation ",
          "is therefore not independent of withheld presence locations.")
    }
  }


  # Launch from the engine working directory. Shared inputs are in its parent.
  worker_script <- normalizePath("maxent_spatial_fold_worker.R",
                                 winslash="/", mustWork=FALSE)
  if (!file.exists(worker_script)) stop(
    "Missing maxent_spatial_fold_worker.R in the working directory. ",
    "Keep the worker script alongside the controller inside its engine folder."
  )
  worker_script <- normalizePath(worker_script,winslash="/",mustWork=TRUE)

  # A resume safety signature. Uses lightweight input file metadata, settings,
  # current occurrence/background cells, and worker program checksum; does NOT
  # read all raster cells to hash the inputs. Changes to the files in place
  # that preserve size and modification time would not be detected.
  files_in <- c(
    occurrence_source_file,
    if (!is.null(study_area_file)) study_area_file,
    if (!is.null(spatial_fold_reference_csv)) spatial_fold_reference_csv,
    if (is_fixed_sampling) fixed_points_file_resolved,
    if (is_saved_sampling) saved_bias_scheme_file_resolved,
    list.files(current_directory, pattern="\\.(asc|tif|tiff)$",
               full.names=TRUE, ignore.case=TRUE),
    if (dir.exists(future_directory))
      list.files(future_directory, pattern="\\.(asc|tif|tiff)$",
                 full.names=TRUE,ignore.case=TRUE)
  )
  files_in <- sort(unique(normalizePath(files_in,winslash="/",mustWork=TRUE)))
  meta <- file.info(files_in)
  file_metadata <- data.frame(path=files_in, size=meta$size,
                              modified=as.numeric(meta$mtime))
  signature_inputs <- list(
    worker_md5=unname(tools::md5sum(worker_script)),
    fold_predictor_screen_md5=unname(tools::md5sum("maxent_fold_predictor_screen.R")),
    pooled_selector_md5=unname(tools::md5sum("maxent_spatial_cv_selection.R")),
    aicc_helper_md5=unname(tools::md5sum(aicc_helper_path)),
    publication_helper_md5=unname(tools::md5sum(publication_helper_file)),
    maxnet_helpers_md5=unname(tools::md5sum("maxnet_engine_helpers.R")),
    predictor_input_helper_md5=unname(tools::md5sum("maxent_predictor_input_helpers.R")),
    occurrence_input_helper_md5=unname(tools::md5sum("maxent_occurrence_crs_helpers.R")),
    maxnet_make_jackknife=maxnet_make_jackknife,
    aicc_settings=list(chunk_cells=aicc_chunk_cells,
       clamp=aicc_clamp_to_samples,progress=aicc_progress_every_blocks,
       reference=aicc_reference_check,max_cells=aicc_reference_max_cells,
       tolerance=aicc_reference_tolerance),
    files=file_metadata, reference=spatial_fold_reference_csv,
    categorical_variables=categorical_variables,
    ensure_categorical_coverage=ensure_categorical_coverage,
    multiband_band_names=multiband_band_names,
    occurrence_input_format=occurrence_input_format,
    occurrence_layer=occurrence_input$source_layer,
    occurrence_csv_crs=if (occurrence_input_format=='csv') occurrence_csv_crs else NULL,
    missing_predictor_crs=missing_predictor_crs,
    allow_future_crs_mismatch=allow_future_crs_mismatch,
    features=feature_classes,rm=regularization_multipliers,
    orientation=spatial_block_orientation,
    sampling_method=background_sampling_method,
    saved_bias_scheme_md5=saved_scheme_md5,
    fixed_background_points_md5=fixed_points_file_md5,
    fixed_background_sidecar_md5=NA_character_,
    background_csv_crs=background_csv_crs,
    background_csv_x_column=background_csv_x_column,
    background_csv_y_column=background_csv_y_column,
    background_gpkg_layer=background_gpkg_layer,
    fixed_spatial_kde_independent_source=fixed_spatial_kde_independent_source,
    effective_sampling_method=effective_sampling_method,
    sampling_settings=list(target=background_target,
      bandwidth=kde_bandwidth_m, batch=sampling_batch_size,
      max_proposals=maximum_sampling_proposals,
      seed=random_seed, metric_crs=kde_metric_crs,
      spatial_training_bg_target=spatial_training_bg_target,
      spatial_bg_max_proposals=spatial_bg_max_proposals,
      spatial_test_bg_method=spatial_test_bg_method,
      spatial_test_bg_target=spatial_test_bg_target,
      spatial_test_bg_max_proposals=spatial_test_bg_max_proposals,
      save_fold_tifs=spatial_save_fold_tifs,
      make_ensemble_maps=spatial_make_ensemble_maps,
      make_response_curves=spatial_make_response_curves,
      response_grid_points=spatial_response_grid_points,
      make_future_maps=make_future_maps,
      modeling_engine="maxnet"),
    occurrence_coordinates=occ_swd[,c("longitude","latitude")],
    occurrence_cells=occ_cells, background_cells=selected_cells,
    fold_occ_folds=spatial_groups$occs.grp,
    fold_bg_folds=spatial_groups$bg.grp,
    predictors=names(env_current)
  )
  sig_tmp <- tempfile("spatial_signature_")
  saveRDS(signature_inputs, sig_tmp, version=3)
  checkpoint_signature <- unname(tools::md5sum(sig_tmp))
  unlink(sig_tmp)
  manifest_file <- file.path(cvdir,"checkpoint_manifest.rds")
  # Never silently overwrite fold directories from an older non-checkpointed
  # version of this workflow. Their performance outputs may be valuable.
  legacy_folds <- list.files(cvdir, pattern="^fold_[0-9]+$", full.names=TRUE)
  if (!file.exists(manifest_file) && length(legacy_folds)) {
    stop("The spatial_cv folder already contains folds from an ",
         "older run without a checkpoint manifest. To protect those results, ",
         "rename/archive that folder or choose another results_directory. ",
         "Then start this process-managed workflow again.")
  }
  if (file.exists(manifest_file)) {
    previous <- readRDS(manifest_file)
    if (!identical(previous$signature,checkpoint_signature)) {
      # A failed first fold leaves no DONE checkpoint, but a code fix changes
      # the signed manifest. It is safe to restart that unfinished run because
      # no model is being reused. Preserve the old manifest for inspection.
      completed_markers <- list.files(cvdir, pattern="^DONE[.]rds$",
        recursive=TRUE, full.names=TRUE)
      if (length(completed_markers)) stop(
        "EXISTING spatial checkpoints belong to different inputs/settings/code. ",
        "At least one completed fold exists, so no old fit will be silently reused. ",
        "Choose a NEW results_directory or archive the previous validation folder."
      )
      backup <- file.path(cvdir, paste0("checkpoint_manifest_before_fix_",
        format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds"))
      if (!file.copy(manifest_file, backup, overwrite=FALSE))
        stop("Cannot preserve the previous checkpoint manifest: ", manifest_file)
      saveRDS(list(signature=checkpoint_signature,created=Sys.time(),
                   inputs=signature_inputs),manifest_file)
      msg("No completed spatial-fold checkpoints found. Saved prior manifest to ",
          basename(backup), "; restarting unfinished folds with corrected code.")
    } else {
      msg("Spatial-fold checkpoint manifest verified. Completed folds can be reused.")
    }
  } else {
    saveRDS(list(signature=checkpoint_signature,created=Sys.time(),
                 inputs=signature_inputs),manifest_file)
  }

  write.csv(data.frame(x=occ_swd$longitude,y=occ_swd$latitude,
      cell=occ_cells,fold_block=spatial_groups$occs.grp),
      file.path(cvdir,"occurrence_folds.csv"),row.names=FALSE)
  write.csv(data.frame(x=bg_swd$longitude,y=bg_swd$latitude,
      cell=selected_cells,fold_block=spatial_groups$bg.grp),
      file.path(cvdir,"background_folds.csv"),row.names=FALSE)

  # Save only small vector data and pure helper functions, never SpatRaster
  # external pointers or fitted models. Each child reopens current raster
  # files as lightweight file-backed references. Don't save huge raw rasters.
  parent_lib_paths <- .libPaths()
  worker_objects <- c(
    "parent_lib_paths","results_directory","cvdir","current_directory","missing_predictor_crs",
    "multiband_band_names",
    "terra_memfrac","terra_memmax_gb",
    "aicc_chunk_cells","aicc_progress_every_blocks","aicc_clamp_to_samples",
    "aicc_reference_check","aicc_reference_max_cells","aicc_reference_tolerance",
    "categorical_variables","maxnet_make_jackknife",
    "feature_classes","regularization_multipliers",
    "background_sampling_method","effective_sampling_method", "is_saved_sampling",
    "occ_kde_xy","kde_bandwidth_sd_xy", "background_target","kde_bandwidth_m",
    "kde_metric_crs","sampling_batch_size","random_seed",
    "spatial_training_bg_target","spatial_bg_max_proposals",
    "spatial_save_fold_tifs","spatial_make_ensemble_maps","make_current_maps",
    "spatial_make_response_curves", "spatial_response_grid_points",
    "make_future_maps", "future_directory", "spatial_test_bg_method",
    "spatial_test_bg_target","spatial_test_bg_max_proposals",
    "spatial_block_orientation",
    "occ_swd","bg_swd","occ_cells","occ_center_sf","study_geom",
    "spatial_groups","fold_ids","checkpoint_signature",
    "inside_area","get_values","valid_values",
    "collect_model_memory","clean_orphaned_terra_files",
    "release_candidate"
  )
  missing_objects <- setdiff(worker_objects,ls(envir=.GlobalEnv,all.names=TRUE))
  if (length(missing_objects)) stop("Internal worker-state variables missing: ",
                                    paste(missing_objects,collapse=", "))
  state_file <- file.path(cvdir,"worker_state.RData")
  save(list=worker_objects,file=state_file,compress="xz",envir=.GlobalEnv)
  rm(worker_objects,missing_objects)
  invisible(gc(verbose=FALSE))

  rscript <- file.path(R.home("bin"), if (.Platform$OS.type=="windows")
                          "Rscript.exe" else "Rscript")
  if (!file.exists(rscript)) stop("Rscript binary not found: ",rscript)
  logdir <- file.path(cvdir,"worker_logs")
  dir.create(logdir,recursive=TRUE,showWarnings=FALSE)

  # Build a human-readable HTML report from the spatial validation CSV outputs.
  write_spatial_validation_html <- function(all_rows = NULL) {
    report_file <- file.path(cvdir, "spatial_validation_report.html")
    metrics_file <- file.path(cvdir, "fold_metrics.csv")
    summary_file <- file.path(cvdir, "fold_metrics_summary.csv")
    occ_file <- file.path(cvdir, "occurrence_folds.csv")
    bg_file <- file.path(cvdir, "background_folds.csv")
    html_escape <- function(x) {
      x <- as.character(x)
      x <- gsub("&", "&amp;", x, fixed = TRUE)
      x <- gsub("<", "&lt;", x, fixed = TRUE)
      x <- gsub(">", "&gt;", x, fixed = TRUE)
      x <- gsub('"', "&quot;", x, fixed = TRUE)
      x
    }
    fmt_num <- function(x, digits = 4) {
      ifelse(is.finite(x), formatC(x, digits = digits, format = "f"), "")
    }
    if (is.null(all_rows)) {
      if (!file.exists(metrics_file)) return(invisible(NULL))
      all_rows <- read.csv(metrics_file, stringsAsFactors = FALSE)
    }
    sumtab <- if (file.exists(summary_file)) read.csv(summary_file, stringsAsFactors = FALSE) else NULL
    occ_tab <- if (file.exists(occ_file)) read.csv(occ_file, stringsAsFactors = FALSE) else NULL
    bg_tab <- if (file.exists(bg_file)) read.csv(bg_file, stringsAsFactors = FALSE) else NULL
    completed_folds <- sort(unique(all_rows$fold_id))
    expected_folds <- sort(unique(fold_ids))
    status_text <- if (length(completed_folds) == length(expected_folds) && identical(completed_folds, expected_folds)) {
      paste0("Complete: all ", length(expected_folds), " spatial blocks finished.")
    } else {
      paste0("Partial: completed spatial blocks ", paste(completed_folds, collapse = ", "),
             " of expected ", paste(expected_folds, collapse = ", "), ".")
    }
    occ_counts <- if (!is.null(occ_tab)) table(occ_tab$fold_block) else NULL
    bg_counts <- if (!is.null(bg_tab)) table(bg_tab$fold_block) else NULL
    lines <- c(
      '<!DOCTYPE html>',
      '<html lang="en"><head><meta charset="UTF-8">',
      '<title>Spatial Validation Report</title>',
      '<style>',
      'body{font-family:Arial,Helvetica,sans-serif;margin:24px;line-height:1.4;color:#111;}',
      'h1,h2,h3{margin-top:1.2em;}',
      'table{border-collapse:collapse;margin:12px 0 20px 0;font-size:14px;}',
      'th,td{border:1px solid #999;padding:6px 10px;text-align:left;vertical-align:top;}',
      'th{background:#f0f0f0;}',
      '.mono{font-family:Consolas,Menlo,monospace;}',
      '.note{color:#444;}',
      '</style></head><body>',
      '<h1>Spatial Cross-Validation and Model Selection Report</h1>',
      paste0('<p><strong>Created:</strong> ', html_escape(as.character(Sys.time())), '<br>'),
      paste0('<strong>Results directory:</strong> <span class="mono">', html_escape(results_directory), '</span><br>'),
      paste0('<strong>Status:</strong> ', html_escape(status_text), '<br>'),
      paste0('<strong>Spatial block orientation:</strong> ', html_escape(spatial_block_orientation), '<br>'),
      paste0('<strong>Background sampling method:</strong> ', html_escape(background_sampling_method), '<br>'),
      paste0('<strong>Validation-background rule:</strong> ', html_escape(spatial_test_bg_method), '</p>'),
      if (identical(spatial_test_bg_method, 'full'))
        '<p>ENMeval-style full background evaluation: each fold fits with pooled background points assigned to the three TRAINING geographic blocks; its withheld occurrences are scored against ALL pooled background points across the four blocks. The same background pool is drawn once from the configured KDE or other sampling distribution.</p>'
      else
        '<p>Alternate spatial background mode: training-background KDE is recomputed from training presences only (when KDE is active); test backgrounds come from the withheld block.</p>',
      if (identical(spatial_test_bg_method, 'full') && identical(effective_sampling_method,'kde') && !is_saved_sampling)
        '<p class="note">Caveat: the single KDE was estimated from all occurrences, including withheld ones, so the training-background sampling distribution is not strictly independent of the withheld occurrence locations.</p>'
      else '',

      '<p><strong>Parameter selection:</strong> one FC/RM combination selected by the lowest mean training delta AICc over all four geographic folds; identical FC/RM in every fitted fold and in the final full-data model.</p>',
      '<p class="note"><strong>Important:</strong> the withheld blocks determine the training subsets used for AICc tuning (not test-AUC tuning). These are cross-validation performance scores, not an untouched external validation of the final fitted model. Different training data yield different fitted coefficients despite shared FC/RM.</p>',
      '<p class="note">This report summarizes cross-validated spatial block performance. ',
      'For final full-data Maxent response curves and the final Maxent HTML report, see ',
      '<span class="mono">results/maxent_final_model/maxent.html</span> when that option was run.</p>'
    )
    selected_file <- file.path(cvdir,"selected_cv_parameters.csv")
    if (file.exists(selected_file)) {
      chosen_cv <- read.csv(selected_file, stringsAsFactors=FALSE)
      if (nrow(chosen_cv)==1L)
        lines <- c(lines,paste0('<p><strong>Pooled CV selection: FC=</strong>',
          html_escape(chosen_cv$fc[1]), ' <strong>RM=</strong>',
          html_escape(chosen_cv$rm[1]),
          ' <strong>Mean training delta AICc=</strong>',
          html_escape(fmt_num(chosen_cv$mean_delta_AICc[1])),
          ' <strong>Mean withheld AUC (evaluation)=</strong>',
          html_escape(fmt_num(chosen_cv$mean_auc_test[1])), '</p>'))
    }
    if (!is.null(sumtab) && nrow(sumtab)) {
      lines <- c(lines, '<h2>Across-fold summary</h2>', '<table><tr><th>Metric</th><th>Mean</th><th>SD</th><th>Folds</th></tr>')
      for (i in seq_len(nrow(sumtab))) {
        lines <- c(lines, paste0('<tr><td>', html_escape(sumtab$metric[i]), '</td><td>',
                                 html_escape(fmt_num(sumtab$mean[i])), '</td><td>',
                                 html_escape(fmt_num(sumtab$sd[i])), '</td><td>',
                                 html_escape(sumtab$folds[i]), '</td></tr>'))
      }
      lines <- c(lines, '</table>')
    }
    if (!is.null(occ_counts) || !is.null(bg_counts)) {
      lines <- c(lines, '<h2>Fold sizes</h2>', '<table><tr><th>Spatial block</th><th>Occurrence records</th><th>Background records</th></tr>')
      for (fold in expected_folds) {
        ocn <- if (!is.null(occ_counts) && as.character(fold) %in% names(occ_counts)) as.integer(occ_counts[[as.character(fold)]]) else NA_integer_
        bgn <- if (!is.null(bg_counts) && as.character(fold) %in% names(bg_counts)) as.integer(bg_counts[[as.character(fold)]]) else NA_integer_
        lines <- c(lines, paste0('<tr><td>', fold, '</td><td>', ifelse(is.na(ocn), '', ocn), '</td><td>', ifelse(is.na(bgn), '', bgn), '</td></tr>'))
      }
      lines <- c(lines, '</table>')
    }
    if (nrow(all_rows)) {
      show_cols <- c('fold_id','selected_fc','selected_rm','training_aicc','n_train_occ','n_test_occ','n_train_bg','n_test_bg','auc_train','auc_test','auc_diff','CORR','Kappa','TSS','omission_test_10pct','threshold_training_max_sensitivity_specificity','median_habitat_suitability','suitable_area_10pct_km2','suitable_area_max_sens_spec_km2','current_prediction_footprint_km2','n_current_prediction_cells','sensitivity_test','specificity_background_test','train_kde_sd_x_m','train_kde_sd_y_m','train_bg_proposals')
      show_cols <- intersect(show_cols, names(all_rows))
      numeric_cols <- c('selected_rm','training_aicc','auc_train','auc_test','auc_diff','CORR','Kappa','TSS','omission_test_10pct','threshold_training_max_sensitivity_specificity','median_habitat_suitability','suitable_area_10pct_km2','suitable_area_max_sens_spec_km2','current_prediction_footprint_km2','n_current_prediction_cells','sensitivity_test','specificity_background_test','train_kde_sd_x_m','train_kde_sd_y_m')
      lines <- c(lines, '<h2>Per-fold results</h2>', '<table><tr>', paste0('<th>', html_escape(show_cols), '</th>', collapse=''), '</tr>')
      for (i in seq_len(nrow(all_rows))) {
        cells <- character(length(show_cols))
        for (j in seq_along(show_cols)) {
          nm <- show_cols[j]
          val <- all_rows[[nm]][i]
          if (nm %in% numeric_cols) val <- fmt_num(as.numeric(val))
          cells[j] <- paste0('<td>', html_escape(val), '</td>')
        }
        lines <- c(lines, paste0('<tr>', paste(cells, collapse=''), '</tr>'))
      }
      lines <- c(lines, '</table>')
    }
    lines <- c(lines,
      '<h2>Files</h2>',
      '<ul>',
      '<li><span class="mono">fold_metrics_summary.csv</span> — mean and SD across spatial folds</li>',
      '<li><span class="mono">fold_metrics.csv</span> — one row per spatial fold for pooled-CV-selected FC/RM</li>',
      '<li><span class="mono">candidate_cv_summary.csv</span> — all FC/RM combinations ranked by mean training delta AICc</li>',
      '<li><span class="mono">candidate_cv_fold_scores.csv</span> — every candidate on every fold</li>',
      '<li><span class="mono">selected_cv_parameters.csv</span> — one FC/RM chosen by lowest mean training delta AICc</li>',
      '<li><span class="mono">occurrence_folds.csv</span> and <span class="mono">background_folds.csv</span> — fold assignments</li>',
      '</ul>',
      '</body></html>'
    )
    writeLines(lines, report_file, useBytes = TRUE)
    invisible(report_file)
  }

  # Rebuild summary from completed individual metrics. Never trust a partial
  # global CSV left behind by an interrupted run.
  update_fold_summary <- function() {
    fold_paths <- file.path(cvdir,paste0("fold_",fold_ids))
    done_files <- file.path(fold_paths,"DONE.rds")
    metrics_files <- file.path(fold_paths,"fold_metrics.csv")
    completed <- which(vapply(seq_along(fold_ids),function(i) {
      if (!file.exists(done_files[i]) || !file.exists(metrics_files[i])) return(FALSE)
      state <- tryCatch(readRDS(done_files[i]),error=function(e) NULL)
      !is.null(state) && identical(state$signature,checkpoint_signature) &&
        identical(as.integer(state$fold),as.integer(fold_ids[i]))
    },logical(1)))
    if (!length(completed)) return(invisible(NULL))
    rows <- lapply(completed,function(i) {
      z <- read.csv(metrics_files[i],stringsAsFactors=FALSE)
      if (nrow(z)!=1L || z$fold_id[1]!=fold_ids[i])
        stop("Invalid saved fold metrics in ",metrics_files[i])
      z
    })
    all_rows <- do.call(rbind,rows)
    write.csv(all_rows,file.path(cvdir,"fold_metrics.csv"),row.names=FALSE)
    columns <- intersect(c("auc_train", "auc_test", "auc_diff", "CORR", "Kappa", "TSS",
                           "omission_test_10pct", "sensitivity_test", "specificity_background_test",
                           "median_habitat_suitability", "suitable_area_10pct_km2", "suitable_area_max_sens_spec_km2", "current_prediction_footprint_km2", "n_current_prediction_cells"),
                         names(all_rows))
    sumtab <- data.frame(metric=columns,
      mean=vapply(all_rows[columns],function(x) mean(x,na.rm=TRUE),numeric(1)),
      sd=vapply(all_rows[columns],function(x) if (sum(is.finite(x))>1L)
        sd(x,na.rm=TRUE) else NA_real_,numeric(1)),
      folds=nrow(all_rows))
    write.csv(sumtab,file.path(cvdir,"fold_metrics_summary.csv"),row.names=FALSE)
    write_spatial_validation_html(all_rows)
    invisible(all_rows)
  }

  # Pass 1: tune the FULL candidate grid on each identical geographic fold.
  # Fit models only after ALL candidates have training AICc scores across folds.
  for (fold_id in fold_ids) {
    fold_dir <- file.path(cvdir,paste0("fold_",fold_id))
    tune_file <- file.path(fold_dir,"TUNED.rds")
    prior <- if (file.exists(tune_file)) tryCatch(readRDS(tune_file),
                    error=function(e) NULL) else NULL
    valid_tuned <- !is.null(prior) &&
      identical(prior$signature,checkpoint_signature) &&
      identical(as.integer(prior$fold),as.integer(fold_id)) &&
      file.exists(file.path(fold_dir,"training_AICc.csv")) &&
      file.exists(file.path(fold_dir,"candidate_cv_scores.csv"))
    if (valid_tuned) {
      msg("Skipping completed tuning fold ",fold_id," (verified checkpoint).")
      next
    }
    # Do not overwrite previous finished models even if tuning is damaged.
    if (file.exists(file.path(fold_dir,"DONE.rds")))
      stop("A fitted fold has no valid tuning checkpoint: ",fold_dir,
           ". Archive the spatial_cv folder and rerun.")
    if (dir.exists(fold_dir)) unlink(fold_dir,recursive=TRUE,force=TRUE)
    worker_temp_dir <- file.path(cvdir,paste0("terra_temporary_fold_",fold_id))
    if (dir.exists(worker_temp_dir)) unlink(worker_temp_dir,recursive=TRUE,force=TRUE)
    dir.create(fold_dir,recursive=TRUE,showWarnings=FALSE)
    logfile <- file.path(logdir,paste0("tune_fold_",fold_id,".log"))
    msg("Tuning candidate grid on spatial fold ",fold_id,"; log: ",logfile)
    args <- c("--vanilla",shQuote(worker_script),shQuote(state_file),
              as.character(fold_id),"tune")
    status <- tryCatch(system2(rscript,args=args,stdout=logfile,
                               stderr=logfile,wait=TRUE),
                       error=function(e) 127L)
    tuned <- if (file.exists(tune_file)) tryCatch(readRDS(tune_file),
                  error=function(e) NULL) else NULL
    if (!identical(as.integer(status),0L) || is.null(tuned) ||
        !identical(tuned$signature,checkpoint_signature) ||
        !identical(as.integer(tuned$fold),as.integer(fold_id))) {
      lines <- if(file.exists(logfile)) readLines(logfile,warn=FALSE) else character(0)
      if(length(lines)) message(paste(tail(lines,30L),collapse="\n"))
      stop("Spatial candidate tuning failed for fold ",fold_id,
           ". Completed tuning folds are preserved. See: ",logfile)
    }
    if (dir.exists(worker_temp_dir)) unlink(worker_temp_dir,recursive=TRUE,force=TRUE)
  }
  # Pool mean training delta AICc: choose ONE FC/RM for all fold fits AND final fit.
  pooled_cv_selected <- maxent_select_pooled_spatial_cv(cvdir,fold_ids)
  msg("POOLED spatial CV selected FC=",pooled_cv_selected$fc[1],
      " RM=",pooled_cv_selected$rm[1],
      " mean training delta AICc=",signif(pooled_cv_selected$mean_delta_AICc[1],5),
      "; mean withheld AUC (evaluation only)=",signif(pooled_cv_selected$mean_auc_test[1],5))

  # Pass 2: refit the same CV-selected FC/RM within each training fold and
  # produce the original metrics, maps, response-curve and importance outputs.
  for (fold_id in fold_ids) {
    fold_dir <- file.path(cvdir,paste0("fold_",fold_id))
    done_file <- file.path(fold_dir,"DONE.rds")
    existing <- if (file.exists(done_file))
      tryCatch(readRDS(done_file),error=function(e) NULL) else NULL
    valid_done <- !is.null(existing) &&
       identical(existing$signature,checkpoint_signature) &&
       identical(as.integer(existing$fold),as.integer(fold_id)) &&
       file.exists(file.path(fold_dir,"fold_metrics.csv")) &&
       file.exists(file.path(fold_dir,"training_selected_model.csv")) &&
       file.exists(file.path(fold_dir,"training_AICc.csv")) &&
       file.exists(file.path(fold_dir,"candidate_cv_scores.csv")) &&
       file.exists(file.path(fold_dir,"heldout_occurrence_predictions.csv")) &&
       file.exists(file.path(fold_dir,"heldout_background_predictions.csv")) &&
       (!isTRUE(maxnet_make_jackknife) ||
        file.exists(file.path(fold_dir,"maxnet_jackknife_results.csv")))
    if (valid_done) {
      msg("Skipping completed spatial fold ",fold_id," (verified checkpoint).")
      update_fold_summary()
      next
    }
    # Retain phase-1 candidate scores, AICc tables and TUNED checkpoint.
    # Remove only incomplete phase-2 artifacts if a previous fit was interrupted.
    if (!file.exists(file.path(fold_dir,"TUNED.rds")))
      stop("Fit phase cannot proceed without tuned fold: ",fold_dir)
    previous_fit <- setdiff(list.files(fold_dir,full.names=TRUE),
      file.path(fold_dir,c("TUNED.rds","candidate_cv_scores.csv",
                           "training_AICc.csv","categorical_training_support.csv")))
    if (length(previous_fit)) unlink(previous_fit,recursive=TRUE,force=TRUE)
    # Leftover scratch rasters from an interrupted old child cannot be live.
    worker_temp_dir <- file.path(cvdir,paste0("terra_temporary_fold_",fold_id))
    if (dir.exists(worker_temp_dir))
      unlink(worker_temp_dir,recursive=TRUE,force=TRUE)
    dir.create(fold_dir,recursive=TRUE,showWarnings=FALSE)
    logfile <- file.path(logdir,paste0("fold_",fold_id,".log"))
    msg("Starting fresh R subprocess for spatial fold ",fold_id,
        "/4. Log: ",logfile)
    args <- c("--vanilla",shQuote(worker_script),shQuote(state_file),
              as.character(fold_id),"fit")
    status <- tryCatch(system2(rscript,args=args,stdout=logfile,
                               stderr=logfile,wait=TRUE),
                       error=function(e) {
                         msg("Subprocess error: ",conditionMessage(e))
                         127L
                       })
    marker <- if (file.exists(done_file))
      tryCatch(readRDS(done_file),error=function(e) NULL) else NULL
    if (!identical(as.integer(status),0L) || is.null(marker) ||
        !identical(marker$signature,checkpoint_signature) ||
        !identical(as.integer(marker$fold),as.integer(fold_id))) {
      lines <- if (file.exists(logfile)) readLines(logfile,warn=FALSE) else character(0)
      if (length(lines)) message(paste(tail(lines,30L),collapse="\n"))
      stop("Spatial fold ",fold_id," failed (exit code ",status,"). ",
           "Completed earlier folds are intact. Review: ",logfile,
           ". Rerunning the controller resumes from this fold.")
    }
    msg("Completed spatial fold ",fold_id,
        "; child R process exited and released its R memory.")
    # The child is gone; its scratch rasters can now safely be deleted.
    if (dir.exists(worker_temp_dir))
      unlink(worker_temp_dir,recursive=TRUE,force=TRUE)
    update_fold_summary()
  }
  spatial_tab <- update_fold_summary()
  if (is.null(spatial_tab) || nrow(spatial_tab)!=length(fold_ids))
    stop("Not all four spatial folds have valid checkpoints; stopping.")
  writeLines(c(
    "Four-fold spatial cross-validation: 4 independent R child processes.",
    "ALL FC/RM candidates were evaluated on the identical geographic folds; their mean training delta AICc selected ONE global FC/RM. Test AUC was not used for selection.",
    "The same CV-selected FC/RM was refitted on all four folds and full data; model coefficients differ among training folds.",
    "Held-out geographic blocks also guided FC/RM selection, so these are CV-selection performance estimates, not independent post-selection validation.",
    "Every child uses the same selected FC/RM but different training records.",
    "Spatial folds are strictly sequential, and each child exits before the next starts.",
    paste("Spatial orientation:",spatial_block_orientation),
    paste("Spatial evaluation-background rule:",spatial_test_bg_method),
    if (identical(spatial_test_bg_method,"full"))
      "FULL: sample pooled backgrounds ONCE, train using the THREE training geographic background blocks, and evaluate withheld occurrences against ALL FOUR blocks' pooled backgrounds." else
      "ALTERNATE: for KDE fitting, training backgrounds are drawn using spatial training occurrences only; validation backgrounds are in the withheld block.",
    if (identical(spatial_test_bg_method,"full") && identical(effective_sampling_method,"kde") && !is_saved_sampling)
      "CAVEAT: pooled KDE was estimated using all presences, including subsequently held-out locations, so background choice for training is not independent of test presences." else
      "Background generation follows the requested sampling mode.",
    "Full-data AICc diagnostics are optional (disabled by default); FC/RM selection uses lowest mean training delta AICc.",
    "For SPECTRE comparisons use identical occurrence_folds.csv assignments.",
    "AUC compares presences with background points, not true absences."
  ),file.path(cvdir,"methods_note.txt"))
  msg("SPATIAL CV-selection folds complete: mean held-out AUC = ",
      signif(mean(spatial_tab$auc_test),5))
  rm(spatial_groups,spatial_tab)
  invisible(gc(verbose=FALSE))
  clean_orphaned_terra_files()
}

# Spatial subprocesses completed; proceed to optional full-data tuning and final fitting.

# ---------------------- SERIAL FULL-LANDSCAPE AICc -------------------------
# ENMeval fits/cross-validates using SWD tables, then a custom streaming pass
# calculates the SAME full-landscape AICc normalization over ALL valid raster
# cells. No AICc prediction raster is constructed, even temporarily.
# One FC/RM model is handled at a time and discarded after recording results.
partitions <- if (nrow(occ_swd) >= leave_one_out_below) "randomkfold" else "jackknife"
number_replicates <- if (partitions == "randomkfold") {
  min(as.integer(crossvalidation_folds), nrow(occ_swd))
} else {
  nrow(occ_swd)
}
msg("Validation: ", partitions, " (", number_replicates,
    " folds); FC/RM chosen by lowest mean training delta AICc.")

# All-data occurrence/background SWD tables already contain coordinates
# AND predictor values. Raster cells are streamed only for AICc normalization.

candidate_settings <- expand.grid(
  fc = feature_classes,
  rm = regularization_multipliers,
  stringsAsFactors = FALSE
)
if (nrow(candidate_settings) == 0L) stop("No tuning combinations configured.")

if (!isTRUE(skip_full_data_aicc_tuning)) {
  # Incremental CSV allows inspection/recovery of past results if tuning fails.
  tuning_rows <- vector("list", nrow(candidate_settings))
  tuning_out <- file.path(results_directory, "enmeval_results.csv")
  tuning_work <- file.path(results_directory, "enmeval_single_model_work")
  dir.create(tuning_work, recursive = TRUE, showWarnings = FALSE)

  for (j in seq_len(nrow(candidate_settings))) {
    fc_j <- as.character(candidate_settings$fc[j])
    rm_j <- as.numeric(candidate_settings$rm[j])
    msg("TUNING ", j, "/", nrow(candidate_settings), ": FC=", fc_j,
        ", RM=", rm_j, " (full-landscape normalization)")

    # ENMeval's random folds must be identical for every candidate model. Reset
    # the SAME seed before each independent ENMevaluate() call. For jackknife,
    # folds are deterministic. We are NOT resetting the KDE background sample.
    set.seed(random_seed + 12345L)

    # Isolate each candidate's files so it is safe to delete them after reading
    # the summary metrics (rather than accumulating 30 candidate workspaces).
    candidate_path <- file.path(tuning_work,
      paste0("fc_", fc_j, "_rm_", format(rm_j, scientific = FALSE)))
    dir.create(candidate_path, recursive = TRUE, showWarnings = FALSE)

    trial <- tryCatch(
      evaluate_candidate_streamed(
        occ_swd = full_tune_occ_swd, bg_swd = full_tune_bg_swd,
        env = full_fit_env_raster,
        fc = fc_j, rm = rm_j,
        partitions = partitions,
        partition.settings = if (partitions == "randomkfold")
          list(kfolds = number_replicates) else NULL,
        categoricals = full_fit_categorical,
        path = candidate_path,
        chunk_cells = aicc_chunk_cells,
        clamp_to_samples = aicc_clamp_to_samples,
        progress_every = aicc_progress_every_blocks,
        validation_bg = "full", msg = msg
      ),
      error = function(e) {
        stop("Tuning or streamed AICc failed for FC=", fc_j,
             ", RM=", rm_j, ": ", conditionMessage(e), call. = FALSE)
      }
    )
    row <- trial$row
    if (nrow(row) != 1L || !("AICc" %in% names(row))) {
      stop("ENMeval returned unexpected results for FC=", fc_j, ", RM=", rm_j)
    }
    # OPTIONAL and OFF BY DEFAULT: compare the first candidate on a deliberately
    # SMALL study area to ENMeval's original raster-based normalization.
    if (j == 1L && isTRUE(aicc_reference_check)) {
      msg("Checking streamed AICc against full-raster ENMeval on small extent ...")
      ref_path <- file.path(candidate_path, "reference_check")
      dir.create(ref_path, recursive = TRUE, showWarnings = FALSE)
      set.seed(random_seed + 12345L)
      check_delta <- compare_aicc_reference(
        streamed_result = row, env = full_fit_env_raster,
        occ_swd = full_tune_occ_swd, bg_swd = full_tune_bg_swd,
        fc = fc_j, rm = rm_j,
        partitions = partitions,
        partition.settings = if (partitions == "randomkfold")
          list(kfolds = number_replicates) else NULL,
        categoricals = full_fit_categorical, path = ref_path,
        tolerance = aicc_reference_tolerance,
        max_cells = aicc_reference_max_cells
      )
      msg("  Reference AICc difference: ", signif(check_delta, 7))
      rm(check_delta)
    }
    tuning_rows[[j]] <- as.data.frame(row)
    # Individual calls all report delta.AICc=0. Recompute it ACROSS candidates
    # only after collecting the absolute AICc values below.
    progress <- do.call(rbind, tuning_rows[seq_len(j)])
    progress$AICc <- as.numeric(progress$AICc)
    progress$delta.AICc <- if (any(is.finite(progress$AICc))) {
      progress$AICc - min(progress$AICc[is.finite(progress$AICc)])
    } else rep(NA_real_, nrow(progress))
    write.csv(progress, tuning_out, row.names = FALSE)
    msg("  AICc=", format(row$AICc[[1]], digits = 12),
        ", nonzero coefficients=", if ("ncoef" %in% names(row))
          row$ncoef[[1]] else "unavailable")

    # Keep the compact numerical candidate row, but release the ENMeval object
    # (and embedded models) before cleaning any candidate output files.
    rm(trial, row, progress)
    release_candidate(candidate_path)
  }

  # Compute cross-model AICc differences and Akaike weights correctly.
  tab <- do.call(rbind, tuning_rows)
  tab$AICc <- as.numeric(tab$AICc)
  if (!all(c("fc", "rm", "ncoef") %in% names(tab))) {
    stop("Expected columns fc, rm and ncoef are missing from ENMeval results.")
  }
  valid_aic <- which(is.finite(tab$AICc))
  if (!length(valid_aic)) stop("No finite full-landscape AICc; inspect enmeval_results.csv.")
  tab$delta.AICc <- tab$AICc - min(tab$AICc[valid_aic])
  weights <- exp(-0.5 * tab$delta.AICc)
  weights[!is.finite(weights)] <- 0
  tab$w.AICc <- weights / sum(weights)
  if ("w.AIC" %in% names(tab)) tab$w.AIC <- tab$w.AICc
  write.csv(tab, tuning_out, row.names = FALSE)

  # After all candidate models are finished, remove the empty tuning directory.
  unlink(tuning_work, recursive = TRUE, force = TRUE)

  # Select minimum AICc, then fewest nonzero parameters, then smaller rm.
  ok <- which(is.finite(tab$delta.AICc) & is.finite(as.numeric(tab$rm)))
  min_delta <- min(tab$delta.AICc[ok])
  ties <- ok[abs(tab$delta.AICc[ok] - min_delta) <= 1e-8]
  complexity <- suppressWarnings(as.numeric(tab$ncoef))
  complexity[!is.finite(complexity)] <- Inf
  ord <- order(complexity[ties], as.numeric(tab$rm[ties]), as.character(tab$fc[ties]))
  full_data_aicc_optimum <- tab[ties[ord[1]], , drop = FALSE]
  write.csv(full_data_aicc_optimum,
            file.path(results_directory,"full_data_AICc_optimal_model.csv"),row.names=FALSE)
} else {
  msg("Skipping the optional full-data 30-candidate AICc scan; ",
      "selecting FC/RM exclusively from mean training delta AICc across folds.")
  # Do not accidentally publish old diagnostics from an earlier run using
  # this same results folder. These two files are exclusive to full-data tuning.
  for (name in c("enmeval_results.csv", "full_data_AICc_optimal_model.csv")) {
    old_file <- file.path(results_directory, name)
    if (file.exists(old_file) && !file.remove(old_file))
      stop("Could not remove stale full-data AICc diagnostic: ", old_file)
  }
  tab <- NULL
  tuning_rows <- NULL
  full_data_aicc_optimum <- NULL
}
if (identical(validation_method, "auto")) {
  # Every candidate is fitted separately to each conventional CV training
  # subset (random 10-fold or leave-one-out); the COMPLETE background pool
  # is reused unchanged for every fold, as in Maxent Java GUI.
  # Choose one FC/RM using minimum MEAN within-fold delta AICc.
  source("maxent_auto_cv_selection.R", local = FALSE)
  auto_cv_selected <- maxent_tune_auto_mean_delta_aicc(
    results_directory=results_directory,
    current_directory=current_directory,
    multiband_band_names=multiband_band_names,
    missing_predictor_crs=missing_predictor_crs,
    occ_swd=full_tune_occ_swd,
    bg_swd=full_tune_bg_swd,
    categorical_variables=full_fit_categorical,
    feature_classes=feature_classes,
    regularization_multipliers=regularization_multipliers,
    number_replicates=number_replicates,
    partitions=partitions,
    random_seed=random_seed,
    aicc_chunk_cells=aicc_chunk_cells,
    aicc_clamp_to_samples=aicc_clamp_to_samples,
    aicc_progress_every_blocks=aicc_progress_every_blocks,
    terra_memfrac=terra_memfrac, terra_memmax_gb=terra_memmax_gb,
    msg=msg
  )
}
if (identical(validation_method,"spatial_cv")) {
  pooled_cv_selected <- read.csv(file.path(results_directory,"spatial_cv",
                                                   "selected_cv_parameters.csv"),
                                 stringsAsFactors=FALSE)
  if (!isTRUE(skip_full_data_aicc_tuning)) {
    wanted <- which(as.character(tab$fc)==as.character(pooled_cv_selected$fc[1]) &
                    as.numeric(tab$rm)==as.numeric(pooled_cv_selected$rm[1]))
    if (length(wanted)!=1L) stop("Global spatial CV-selected candidate missing from full-data grid")
    best <- tab[wanted,,drop=FALSE]
  } else {
    # Full-data AICc is NOT calculated when the optional tuning scan is off.
    # Keep existing selected_model.csv columns for downstream reports.
    best <- data.frame(fc=as.character(pooled_cv_selected$fc[1]),
                       rm=as.numeric(pooled_cv_selected$rm[1]),
                       ncoef=NA_real_, AICc=NA_real_,
                       delta.AICc=NA_real_, w.AICc=NA_real_)
  }
  best$selection_method <- "lowest_mean_spatial_training_delta_AICc"
  best$cv_mean_delta_AICc <- as.numeric(pooled_cv_selected$mean_delta_AICc[1])
  best$cv_mean_auc_test <- as.numeric(pooled_cv_selected$mean_auc_test[1])
  best$cv_sd_auc_test <- as.numeric(pooled_cv_selected$sd_auc_test[1])
} else {
  if (!isTRUE(skip_full_data_aicc_tuning)) {
    wanted <- which(as.character(tab$fc)==as.character(auto_cv_selected$fc[1]) &
                    as.numeric(tab$rm)==as.numeric(auto_cv_selected$rm[1]))
    if (length(wanted)!=1L) stop("Auto mean-delta-AICc selection missing from full-data grid")
    best <- tab[wanted,,drop=FALSE]
  } else {
    best <- data.frame(fc=as.character(auto_cv_selected$fc[1]),
                       rm=as.numeric(auto_cv_selected$rm[1]),
                       ncoef=NA_real_, AICc=NA_real_,
                       delta.AICc=NA_real_, w.AICc=NA_real_)
  }
  best$selection_method <- "lowest_mean_auto_training_delta_AICc"
  best$cv_mean_delta_AICc <- as.numeric(auto_cv_selected$mean_delta_AICc[1])
  best$cv_mean_auc_test <- NA_real_
  best$cv_sd_auc_test <- NA_real_
}
write.csv(best,file.path(results_directory,"selected_model.csv"),row.names=FALSE)
selected_fc <- as.character(best$fc[[1]])
selected_rm <- as.numeric(best$rm[[1]])
msg("Chosen Maxent: FC=",selected_fc,", RM=",selected_rm,
    " (method=",best$selection_method[1],
    if (isTRUE(skip_full_data_aicc_tuning))
      "; full-data AICc tuning SKIPPED" else
      paste0("; full-data AICc for selected configuration=",
             format(best$AICc[[1]],digits=12)), ")")
writeLines(if (isTRUE(skip_full_data_aicc_tuning)) c(
  "Full-data candidate AICc tuning: SKIPPED by user setting.",
  "Final full-data MODEL FITTING is still performed with the FC/RM selected",
  "by lowest mean TRAINING delta AICc across validation folds.",
  "Full-data candidate AICc and the separate full-data AICc optimum were not computed.",
  "Set skip_full_data_aicc_tuning <- FALSE to enable the optional diagnostic scan."
) else c(
  "Full-data candidate AICc tuning: ENABLED (optional diagnostic).",
  "Final FC/RM selection still uses lowest mean TRAINING delta AICc across folds."
), file.path(results_directory, "full_data_AICc_tuning_status.txt"))

# --------------------- FIT CONVENTIONAL MAXNET CV ----------------------------
# Match standard Java Maxent GUI crossvalidation behavior for AUTO CV:
# partition OCCURRENCES only; use the identical COMPLETE sampled background
# pool for fitting AND evaluation in EVERY conventional replicate.
# Backgrounds are drawn once (KDE by default), never partitioned here.
# The optional four-block SPATIAL validation above remains unchanged.
# Keep conventional replicate maps as reference outputs. Spatially withheld
# spatial-CV fold scores are parameter-selection performance estimates.
fit_vars <- full_fit_vars
fit_env <- rbind(occ_swd[, fit_vars, drop = FALSE], bg_swd[, fit_vars, drop = FALSE])
labels <- c(rep(1, nrow(occ_swd)), rep(0, nrow(bg_swd)))
set.seed(random_seed + 333)
if (identical(partitions, "jackknife")) {
  occ_folds <- seq_len(nrow(occ_swd))
} else {
  occ_folds <- sample(rep(seq_len(number_replicates), length.out = nrow(occ_swd)))
}
# Java GUI parity: do NOT create background folds. Every replicate uses all BG.
if (nrow(bg_swd) == 0L) stop("No background samples for conventional CV")
final_model <- list(models = vector("list", number_replicates))
fold_metrics <- vector("list", number_replicates)
conventional_test_threshold_rows <- vector("list", number_replicates)
conventional_dir <- file.path(results_directory,"maxnet_cv")
dir.create(conventional_dir, recursive = TRUE, showWarnings = FALSE)
for (i in seq_len(number_replicates)) {
  occ_tr <- occ_folds != i
  occ_te <- !occ_tr
  if (!any(occ_tr) || !any(occ_te)) stop("Too few occurrences for conventional CV")
  # All sampled background cells contribute to each training model.
  # Independently remove any predictor constant in THIS training fold;
  # keep it in all other folds and in the full-data model if estimable.
  screen <- maxent_screen_fold_predictors(
    occ_swd[occ_tr,,drop=FALSE], bg_swd, fit_vars,
    categorical_variables, fold_label=paste0('Auto CV model fold ',i),
    audit_file=file.path(conventional_dir,paste0('fold_',i-1),
                         'training_predictor_screen.csv'))
  fold_vars <- screen$predictors
  train <- rbind(occ_swd[occ_tr,fold_vars,drop=FALSE],
                 bg_swd[,fold_vars,drop=FALSE])
  p <- c(rep(1,sum(occ_tr)),rep(0,nrow(bg_swd)))
  cm <- maxnet_fit(train,p,selected_fc,selected_rm)
  cm$fold_omitted_predictors <- screen$omitted
  for (v in full_dropped_categorical)
    cm$categorical_training_support[[v]] <- full_categorical_support[[v]]
  po <- maxnet_predict_points(cm,occ_swd[occ_tr,,drop=FALSE])
  pb <- maxnet_predict_points(cm,bg_swd)
  to <- maxnet_predict_points(cm,occ_swd[occ_te,,drop=FALSE])
  # Test presence AUC uses the same entire BG sample as training AUC,
  # matching Java Maxent's conventional replicate background comparison.
  tb <- pb
  classification <- maxent_pb_fold_metrics(po, pb, to, tb)
  conventional_test_threshold_rows[[i]] <- data.frame(
    fold = i - 1, maxent_pb_test_threshold_diagnostic(to, tb))
  fold_metrics[[i]] <- data.frame(fold=i-1,auc.train=maxnet_auc_background(po,pb),
    auc.test=maxnet_auc_background(to,tb),auc.diff=NA_real_,
    COR=classification$COR, CORR=classification$CORR,
    Kappa=classification$Kappa, TSS=classification$TSS,
    threshold_training_max_sensitivity_specificity = classification$threshold_training_max_sensitivity_specificity,
    training_10pct_threshold = as.numeric(stats::quantile(po[is.finite(po)],
      probs=0.1,names=FALSE)))
  fold_metrics[[i]]$auc.diff <- fold_metrics[[i]]$auc.train-fold_metrics[[i]]$auc.test
  if (isTRUE(maxnet_make_jackknife)) {
    jk_dir <- file.path(conventional_dir, paste0("fold_", i - 1))
    maxnet_jackknife_table(train, p, selected_fc, selected_rm,
      output_dir = jk_dir, fold_id = i - 1,
      test_occ = occ_swd[occ_te, fold_vars, drop = FALSE],
      test_bg = bg_swd[, fold_vars, drop = FALSE],
      response_occ = if (isTRUE(make_publication_outputs) &&
                         isTRUE(spatial_make_response_curves)) occ_swd else NULL,
      response_bg = if (isTRUE(make_publication_outputs) &&
                        isTRUE(spatial_make_response_curves)) bg_swd else NULL,
      response_grid_points = spatial_response_grid_points)
  }
  final_model$models[[i]] <- cm
  rm(cm,train,p,po,pb,to,tb)
  collect_model_memory()
}
# Audit conventional-CV sample counts, ensuring every BG is present in
# EVERY training and evaluation fold, including small-sample jackknife CV.
conventional_bg_audit <- data.frame(
  fold = seq_len(number_replicates) - 1L,
  training_occurrences = vapply(seq_len(number_replicates),
    function(i) sum(occ_folds != i), integer(1)),
  test_occurrences = vapply(seq_len(number_replicates),
    function(i) sum(occ_folds == i), integer(1)),
  training_backgrounds = rep(nrow(bg_swd), number_replicates),
  evaluation_backgrounds = rep(nrow(bg_swd), number_replicates),
  background_source = rep("same_complete_sample", number_replicates),
  stringsAsFactors = FALSE)
utils::write.csv(conventional_bg_audit,
                 file.path(conventional_dir, "fold_sample_counts.csv"), row.names=FALSE)
writeLines(c(
  "CONVENTIONAL AUTO CV: standard Java Maxent GUI background behavior.",
  "Only occurrence records are partitioned into CV folds.",
  "Every model is trained using the same COMPLETE KDE-sampled background pool.",
  "Every fold is evaluated against that SAME complete background pool.",
  "Training and test presence samples differ; background sample does not.",
  "For spatial_cv, spatial_test_bg_method='full' uses 3 pooled geographic background blocks for training and all 4 for testing."
), file.path(conventional_dir, "background_handling.txt"))
metrics <- do.call(rbind,fold_metrics)
mean_row <- metrics[1,,drop=FALSE]
mean_row$fold <- "mean"
for (nm in names(metrics)[names(metrics)!="fold"]) {
  vals <- as.numeric(metrics[[nm]])
  mean_row[[nm]] <- if (any(is.finite(vals))) mean(vals[is.finite(vals)]) else NA_real_
}
write.csv(rbind(metrics,mean_row),file.path(results_directory,"metrics_table.csv"),row.names=FALSE)
saveRDS(final_model,file.path(results_directory,"maxnet_model_replicates.rds"))

# -------------------- FULL-DATA MODEL AND R-GENERATED HTML ------------------
full_data_model <- NULL
if (isTRUE(fit_full_data_final_model)) {
  full_model_dir <- file.path(results_directory,"maxent_final_model")
  dir.create(full_model_dir,recursive=TRUE,showWarnings=FALSE)
  msg("Fitting final full-data model with maxnet (no Java) ...")
  full_data_model <- maxnet_fit(fit_env,labels,selected_fc,selected_rm)
  full_data_model$fold_omitted_predictors <- full_screen$omitted
  for (v in full_dropped_categorical)
    full_data_model$categorical_training_support[[v]] <- full_categorical_support[[v]]
  saveRDS(full_data_model,file.path(full_model_dir,"maxent_full_data_model.rds"))
  maxnet_full_permutation(full_data_model,occ_swd[,fit_vars,drop=FALSE],
    bg_swd[,fit_vars,drop=FALSE],full_model_dir,seed=random_seed)
  if (isTRUE(maxnet_make_jackknife)) {
    maxnet_jackknife_table(fit_env,labels,selected_fc,selected_rm,full_model_dir)
  }
  maxent_fold_response_data(full_data_model,fold_id=0,occ_swd=occ_swd,
    bg_swd=bg_swd,predictor_names=names(env_current),
    categorical_variables=categorical_variables,output_dir=full_model_dir,
    selected_fc=selected_fc,selected_rm=selected_rm,
    grid_points=spatial_response_grid_points)
  maxnet_html_report(full_model_dir,"Full-data maxnet model",full_data_model,
    selected_fc,selected_rm,nrow(occ_swd),nrow(bg_swd))
}
# Fitting tables remain until completion; source values are only sampled points.

# ------------------------- DISK-BACKED PREDICTION MAPS -----------------------
# The GeoTIFFs (*.tif) are scientific prediction rasters.
# The TIFFs (*.tiff) are publication/display FIGURES.
# Match the FOUR original figure names and the original plotting choices:
#   predmaxavg.tiff
#   predmaxavg_fewer_legend_labels.tiff
#   predmaxfutureavg.tiff
#   predmaxfutureavg_fewer_legend_labels.tiff
# EXACT original: raster::plot without axes, GADM Hawaii black outline,
# fields::image.plot vertical key, 21 original colors/22 breaks, and 12x12
# inch 600 dpi Ghostscript bitmap(type="tiff24nc").

# Use the original raster::plot + Hawaii border + fields::image.plot
# and original Ghostscript bitmap TIFF device for every prediction FIGURE.
source("maxent_original_figure_style.R", local = FALSE)

write_prediction_map_set <- function(r, prefix, subdir = results_directory,
                                     make_ascii = isTRUE(save_summary_ascii_maps),
                                     make_figures = isTRUE(make_600dpi_map_figures)) {
  if (is.character(r)) r <- terra::rast(r)
  tif_file <- file.path(subdir, paste0(prefix, ".tif"))
  if (!file.exists(tif_file)) {
    terra::writeRaster(r, tif_file, overwrite = TRUE,
      wopt = list(datatype = "FLT4S", gdal = c("COMPRESS=LZW")))
  }
  if (isTRUE(make_ascii)) {
    terra::writeRaster(terra::rast(tif_file), file.path(subdir, paste0(prefix, ".asc")),
      filetype = "AAIGrid", NAflag = -9999, overwrite = TRUE)
  }
  if (isTRUE(make_figures)) {
    rr <- terra::rast(tif_file)
    write_original_style_tiff(rr, file.path(subdir, paste0(prefix, ".tiff")), fewer_labels = FALSE)
    write_original_style_tiff(rr, file.path(subdir, paste0(prefix, "_fewer_legend_labels.tiff")), fewer_labels = TRUE)
    rm(rr)
  }
  invisible(tif_file)
}

aggregate_prediction_stack <- function(input_files, out_prefix, out_dir = results_directory,
                                       include_sd = TRUE,
                                       make_ascii = isTRUE(save_summary_ascii_maps),
                                       make_figures = isTRUE(make_600dpi_map_figures)) {
  input_files <- normalizePath(input_files[file.exists(input_files)], winslash = "/", mustWork = FALSE)
  if (!length(input_files)) return(invisible(NULL))
  s <- terra::rast(input_files)
  mean_file <- file.path(out_dir, paste0(out_prefix, "avg.tif"))
  mean_r <- terra::app(s, fun = mean, na.rm = TRUE, filename = mean_file,
    overwrite = TRUE, wopt = list(datatype = "FLT4S", gdal = c("COMPRESS=LZW")))
  if (isTRUE(make_ascii)) {
    terra::writeRaster(mean_r, file.path(out_dir, paste0(out_prefix, "avg.asc")),
      filetype = "AAIGrid", NAflag = -9999, overwrite = TRUE)
  }
  if (isTRUE(make_figures)) {
    write_original_style_tiff(mean_r, file.path(out_dir, paste0(out_prefix, "avg.tiff")), fewer_labels = FALSE)
    write_original_style_tiff(mean_r, file.path(out_dir, paste0(out_prefix, "avg_fewer_legend_labels.tiff")), fewer_labels = TRUE)
  }
  out <- list(mean = mean_file)
  # Record the number of contributing replicate models where missing categories
  # are not estimable. A cell estimated by 1 of 4 folds is not a 4-fold mean.
  if (isTRUE(include_sd)) {
    n_file <- file.path(out_dir, paste0(out_prefix, "n_folds.tif"))
    n_r <- terra::app(s, fun = function(z) sum(is.finite(z)),
                     filename = n_file, overwrite = TRUE,
                     wopt = list(datatype="INT2U",gdal="COMPRESS=LZW"))
    if (isTRUE(make_ascii)) terra::writeRaster(n_r,
      file.path(out_dir,paste0(out_prefix,"n_folds.asc")),overwrite=TRUE,NAflag=-9999)
    out$n_folds <- n_file
    rm(n_r)
  }
  if (isTRUE(include_sd)) {
    sd_fun <- function(x) if (sum(is.finite(x)) < 2L) NA_real_ else stats::sd(x, na.rm = TRUE)
    sd_file <- file.path(out_dir, paste0(out_prefix, "sd.tif"))
    sd_r <- terra::app(s, fun = sd_fun, filename = sd_file,
      overwrite = TRUE, wopt = list(datatype = "FLT4S", gdal = c("COMPRESS=LZW")))
    if (isTRUE(make_ascii)) {
      terra::writeRaster(sd_r, file.path(out_dir, paste0(out_prefix, "sd.asc")),
        filetype = "AAIGrid", NAflag = -9999, overwrite = TRUE)
    }
    if (isTRUE(make_figures)) {
      write_original_style_tiff(sd_r, file.path(out_dir, paste0(out_prefix, "sd.tiff")),
                                fewer_labels = FALSE, sd_scale = TRUE)
      write_original_style_tiff(sd_r, file.path(out_dir, paste0(out_prefix, "sd_fewer_legend_labels.tiff")),
                                fewer_labels = TRUE, sd_scale = TRUE)
    }
    rm(sd_r)
    out$sd <- sd_file
  }
  rm(mean_r, s)
  collect_model_memory()
  clean_orphaned_terra_files()
  invisible(out)
}

make_full_data_prediction_maps <- function() {
  if (!isTRUE(fit_full_data_final_model) || !isTRUE(make_full_data_model_maps)) return(invisible(NULL))
  full_model_dir <- file.path(results_directory, "maxent_final_model")
  model_file <- file.path(full_model_dir, "maxent_full_data_model.rds")
  if (!file.exists(model_file)) return(invisible(NULL))
  msg("Generating full-data prediction maps from the saved full-data Maxent model ...")
  m <- if (exists("full_data_model", envir = .GlobalEnv, inherits = FALSE) &&
           !is.null(get("full_data_model", envir = .GlobalEnv)))
    get("full_data_model", envir = .GlobalEnv) else readRDS(model_file)
  if (isTRUE(make_current_maps)) {
    pr <- maxnet_predict_file(m, env_current,
      file.path(full_model_dir, "fullmodel_predmax.tif"))
    rm(pr)
    write_prediction_map_set(file.path(full_model_dir, "fullmodel_predmax.tif"),
      prefix = "fullmodel_predmax", subdir = full_model_dir,
      make_ascii = isTRUE(save_summary_ascii_maps), make_figures = isTRUE(make_600dpi_map_figures))
  }
  if (!is.null(env_future) && isTRUE(make_future_maps)) {
    prf <- maxnet_predict_file(m, env_future,
      file.path(full_model_dir, "fullmodel_predmaxfuture.tif"))
    rm(prf)
    write_prediction_map_set(file.path(full_model_dir, "fullmodel_predmaxfuture.tif"),
      prefix = "fullmodel_predmaxfuture", subdir = full_model_dir,
      make_ascii = isTRUE(save_summary_ascii_maps), make_figures = isTRUE(make_600dpi_map_figures))
  }
  rm(m)
  collect_model_memory()
  clean_orphaned_terra_files()
  invisible(TRUE)
}

make_spatial_cv_ensemble_maps <- function() {
  if (!identical(validation_method, "spatial_cv") || !isTRUE(spatial_make_ensemble_maps)) return(invisible(NULL))
  cvdir <- file.path(results_directory, "spatial_cv")
  out_dir <- file.path(cvdir, "ensemble_maps")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  current_files <- file.path(cvdir, paste0("fold_", fold_ids), "fold_training_model.tif")
  if (isTRUE(make_current_maps) && !all(file.exists(current_files))) {
    previous <- file.path(out_dir,"spatialblock_predmaxavg.tif")
    if (!file.exists(previous)) stop("Cannot build current ensemble: spatial-fold map missing.")
    msg("Current spatial-fold ensemble already exists; fold intermediates may have been removed.")
    current_files <- character(0)
  }
  current_files <- current_files[file.exists(current_files)]
  if (length(current_files)) {
    msg("Building spatial-fold ensemble CURRENT mean/SD maps from ", length(current_files), " spatial-fold models ...")
    aggregate_prediction_stack(current_files, out_prefix = "spatialblock_predmax", out_dir = out_dir,
      include_sd = TRUE, make_ascii = isTRUE(save_summary_ascii_maps),
      make_figures = isTRUE(make_600dpi_map_figures))
    if (!isTRUE(spatial_save_fold_tifs)) unlink(current_files)
  }
  future_files <- file.path(cvdir, paste0("fold_", fold_ids), "fold_training_model_future.tif")
  if (!is.null(env_future) && isTRUE(make_future_maps) && !all(file.exists(future_files))) {
    previous <- file.path(out_dir,"spatialblock_predmaxfutureavg.tif")
    if (!file.exists(previous)) stop("Cannot build future ensemble: spatial-fold map missing.")
    msg("Future spatial-fold ensemble already exists; fold intermediates may have been removed.")
    future_files <- character(0)
  }
  future_files <- future_files[file.exists(future_files)]
  if (length(future_files)) {
    msg("Building spatial-fold ensemble FUTURE mean/SD maps from ", length(future_files), " spatial-fold models ...")
    aggregate_prediction_stack(future_files, out_prefix = "spatialblock_predmaxfuture", out_dir = out_dir,
      include_sd = TRUE, make_ascii = isTRUE(save_summary_ascii_maps),
      make_figures = isTRUE(make_600dpi_map_figures))
    if (!isTRUE(spatial_save_fold_tifs)) unlink(future_files)
  }
  invisible(TRUE)
}

# Generate optional full-data prediction maps while the full fitted model
# remains available in this R session (avoids restoring it from disk).
make_full_data_prediction_maps()
if (exists("full_data_model", envir = .GlobalEnv, inherits = FALSE)) {
  rm(full_data_model)
  collect_model_memory()
}

# In spatial-CV mode the conventional replicates remain diagnostic only.
# The canonical predmaxavg names are reserved for the spatial-fold ensemble.
conventional_map_directory <- if (identical(validation_method, "spatial_cv")) {
  path <- file.path(results_directory, "conventional_cv_maps")
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
} else results_directory

# Area and median metrics are computed for EACH CURRENT CV-fold prediction.
conventional_area_by_fold <- vector("list",number_replicates)
make_fold_predictions <- function(env, prefix, output_directory = conventional_map_directory) {
  if (is.null(env)) return(NULL)
  fold_files <- character(number_replicates)
  for (i in seq_len(number_replicates)) {
    name <- paste0(prefix, i - 1L)
    dest <- file.path(output_directory, paste0(name, ".tif"))
    msg("Predicting ", name, " (", i, "/", number_replicates, ") to disk ...")
    # Predict with maxnet while terra streams the raster to a disk file.
    single <- final_model$models[[i]]
    predicted <- maxnet_predict_file(single, env, dest)
    if (identical(prefix,"predmax")) {
      t10 <- fold_metrics[[i]]$training_10pct_threshold[1L]
      tss <- fold_metrics[[i]]$threshold_training_max_sensitivity_specificity[1L]
      conventional_area_by_fold[[i]] <<- maxent_fold_range_metrics(predicted,t10,tss)
    }
    # Keep neither the predicted SpatRaster handle nor the borrowed single
    # replicate reference beyond its turn. final_model remains until maps finish.
    rm(predicted, single)
    fold_files[i] <- dest
    if (isTRUE(save_ascii_maps)) {
      terra::writeRaster(terra::rast(dest), file.path(output_directory,
                         paste0(name, ".asc")), filetype = "AAIGrid",
                         NAflag = -9999, overwrite = TRUE)
    }
    collect_model_memory()
    clean_orphaned_terra_files()
  }
  msg("Computing fold-mean map ", prefix, "avg.tif in disk-backed blocks ...")
  mean_file <- file.path(output_directory, paste0(prefix, "avg.tif"))
  # app() reads only small chunks from GeoTIFF fold files.
  stack_on_disk <- terra::rast(fold_files)
  averaged <- terra::app(stack_on_disk, fun = mean, na.rm = TRUE,
                         filename = mean_file, overwrite = TRUE,
                         wopt = list(datatype = "FLT4S", gdal = c("COMPRESS=LZW")))
  rm(stack_on_disk)
  if (isTRUE(save_summary_ascii_maps)) {
    terra::writeRaster(averaged, file.path(output_directory,
                       paste0(prefix, "avg.asc")), filetype = "AAIGrid",
                       NAflag = -9999, overwrite = TRUE)
  }
  if (isTRUE(make_600dpi_map_figures)) {
    # Recreate BOTH output figures from the original script.
    write_original_style_tiff(
      averaged,
      file.path(output_directory, paste0(prefix, "avg.tiff")),
      fewer_labels = FALSE
    )
    write_original_style_tiff(
      averaged,
      file.path(output_directory,
                paste0(prefix, "avg_fewer_legend_labels.tiff")),
      fewer_labels = TRUE
    )
  }
  rm(averaged)
  collect_model_memory()
  clean_orphaned_terra_files()
  if (!isTRUE(save_each_replicate_tif)) unlink(fold_files)
  invisible(mean_file)
}

if (isTRUE(make_current_maps)) {
  make_fold_predictions(env_current, "predmax")
} else {
  # Area metrics are part of the validation results even if map exports
  # are disabled; create temporary fold rasters and then discard them.
  area_temp_dir <- tempfile("conventional_area_")
  dir.create(area_temp_dir,recursive=TRUE,showWarnings=FALSE)
  previous_save_replicates <- save_each_replicate_tif
  previous_summary_asc <- save_summary_ascii_maps
  previous_figure_flag <- make_600dpi_map_figures
  save_each_replicate_tif <- FALSE
  save_summary_ascii_maps <- FALSE
  make_600dpi_map_figures <- FALSE
  make_fold_predictions(env_current,"predmax",output_directory=area_temp_dir)
  save_each_replicate_tif <- previous_save_replicates
  save_summary_ascii_maps <- previous_summary_asc
  make_600dpi_map_figures <- previous_figure_flag
  unlink(area_temp_dir,recursive=TRUE,force=TRUE)
}
if (!is.null(env_future) && isTRUE(make_future_maps)) {
  make_fold_predictions(env_future, "predmaxfuture")
} else if (is.null(env_future)) {
  msg("No future predictor layers found; skipping future projections.")
}

# Attach the landscape statistics to the original per-fold metrics table.
# This runs before the publication exporter and does NOT touch model fitting.
if (any(vapply(conventional_area_by_fold,is.null,logical(1))))
  stop("Missing conventional fold landscape metrics")
landscape_rows <- do.call(rbind,conventional_area_by_fold)
if (nrow(landscape_rows)!=nrow(metrics)) stop("Landscape/CV fold mismatch")
for (nm in names(landscape_rows)) metrics[[nm]] <- landscape_rows[[nm]]
mean_row <- metrics[1,,drop=FALSE]
mean_row$fold <- "mean"
for (nm in setdiff(names(metrics),"fold")) {
  z <- as.numeric(metrics[[nm]])
  mean_row[[nm]] <- if (any(is.finite(z))) mean(z[is.finite(z)]) else NA_real_
}
write.csv(rbind(metrics,mean_row),file.path(results_directory,"metrics_table.csv"),row.names=FALSE)

# Optional spatial-fold ensemble maps from independently trained folds.
make_spatial_cv_ensemble_maps()

# Keep the four original figure names, but derive them from the PRIMARY
# spatial-fold ENSEMBLE when spatial_cv is selected. Conventional replicate
# figures are retained under results/conventional_cv_maps/ instead.
# Use hard links where supported to avoid duplicating large raster/figure files.
make_canonical_spatial_figures <- function() {
  if (!identical(validation_method, "spatial_cv") ||
      !isTRUE(spatial_make_ensemble_maps)) return(invisible(NULL))
  ensemble_dir <- file.path(results_directory, "spatial_cv", "ensemble_maps")
  for (scenario in c("current", "future")) {
    if (scenario == "current" && !isTRUE(make_current_maps)) next
    if (scenario == "future" && (is.null(env_future) || !isTRUE(make_future_maps))) next
    old_prefix <- if (scenario == "current") "spatialblock_predmaxavg" else "spatialblock_predmaxfutureavg"
    new_prefix <- if (scenario == "current") "predmaxavg" else "predmaxfutureavg"
    suffixes <- c(".tif", ".tiff", "_fewer_legend_labels.tiff")
    if (isTRUE(save_summary_ascii_maps)) suffixes <- c(suffixes, ".asc", ".prj")
    for (suffix in suffixes) {
      original <- file.path(ensemble_dir, paste0(old_prefix, suffix))
      destination <- file.path(results_directory, paste0(new_prefix, suffix))
      if (!file.exists(original)) {
        if (identical(suffix, ".tif")) stop("Missing recommended spatial ensemble map: ", original)
        next
      }
      if (file.exists(destination)) unlink(destination)
      linked <- if (.Platform$OS.type != "windows")
        suppressWarnings(tryCatch(isTRUE(file.link(original, destination)),
                                   error = function(e) FALSE)) else FALSE
      if (!linked && !file.copy(original, destination, overwrite = TRUE))
        stop("Could not create canonical spatial-fold output: ", destination)
    }
  }
  writeLines(c(
    "CANONICAL SUITABILITY MAPS — SOURCE",
    "Validation method: four-fold spatial cross-validation",
    "predmaxavg and predmaxfutureavg are cellwise means of evaluable spatial-fold predictions.",
    "Unrepresented categorical classes are NoData (NA); cells may have fewer than four model contributions.",
    "The per-cell n_folds rasters in spatial_cv/ensemble_maps document contribution counts.",
    "Every spatial-fold model uses the SAME FC/RM selected by lowest mean training delta AICc.",
    "Withheld folds were used to select settings; performance estimates are post-selection CV scores.",
    "These are NOT the full-data model, and NOT conventional random-CV replicates.",
    "Full-data maps: results/maxent_final_model/",
    "Conventional replicate maps: results/conventional_cv_maps/",
    "Spatial mean/SD rasters: results/spatial_cv/ensemble_maps/"
  ), file.path(results_directory, "predmaxavg_MODEL_SOURCE.txt"))
  invisible(TRUE)
}
make_canonical_spatial_figures()

# In conventional-CV mode, retain response curves from each ordinary CV
# replicate on the same environmental grid. These are not spatial test folds.
if (identical(validation_method, "auto") && isTRUE(make_publication_outputs)) {
  conventional_curve_dir <- file.path(results_directory, "conventional_cv_response_curves")
  if (dir.exists(conventional_curve_dir)) unlink(conventional_curve_dir, recursive = TRUE, force = TRUE)
  dir.create(conventional_curve_dir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(number_replicates)) {
    one_model <- final_model$models[[i]]
    if (!isTRUE(maxnet_make_jackknife)) {
      fold_train <- rbind(occ_swd[occ_folds != i, fit_vars, drop = FALSE],
                          bg_swd[, fit_vars, drop = FALSE])
      fold_labels <- c(rep(1, sum(occ_folds != i)), rep(0, nrow(bg_swd)))
      maxent_fit_univariate_response_data(
        fold_train, fold_labels, fold_id = i - 1L,
        reference_occ = occ_swd, reference_bg = bg_swd,
        output_dir = file.path(results_directory, 'maxnet_cv', paste0('fold_', i - 1L)),
        selected_fc = selected_fc, selected_rm = selected_rm,
        grid_points = spatial_response_grid_points)
      rm(fold_train, fold_labels)
      collect_model_memory()
    }
    maxent_fold_response_data(
      one_model, fold_id = i, occ_swd = occ_swd, bg_swd = bg_swd,
      predictor_names = names(env_current),
      categorical_variables = categorical_variables,
      output_dir = file.path(conventional_curve_dir, paste0("fold_", i)),
      selected_fc = selected_fc, selected_rm = selected_rm)
    rm(one_model)
    collect_model_memory()
  }
}

# -------------------------- MAXNET RESULTS CSV ------------------------------
# Native Java maxentResults.csv is not generated by maxnet. This CSV retains
# reproducible fields, and NA placeholders for non-equivalent Java diagnostics.
source("maxnet_results_export.R", local = FALSE)
maxnet_write_results(results_directory,selected_fc,selected_rm,
  training_aicc=as.numeric(best$AICc[[1]]),
  column_template=maxnet_results_header_file,
  validation_method=validation_method)

# ---------------------------- REPRODUCIBILITY --------------------------------
# IMPORTANT: Read background metadata from the saved sampling summary rather
# than assuming that every user-setting variable still exists in the workspace.
# This prevents the `background_sampling_method` missing-object error when the
# summary code is rerun after model fitting or via a recovery workflow.
bg_summary_file <- file.path(results_directory, "background_sampling_summary.csv")
if (!file.exists(bg_summary_file)) {
  stop("Cannot write run_summary.txt: missing ", bg_summary_file,
       ". This file is created when background sampling finishes.")
}
summary_bg_saved <- utils::read.csv(bg_summary_file, stringsAsFactors = FALSE)
if (!all(c("parameter", "value") %in% names(summary_bg_saved))) {
  stop("The saved background sampling summary needs parameter and value columns.")
}
bg_setting <- function(parameter, default = "not recorded") {
  i <- match(parameter, summary_bg_saved$parameter)
  if (is.na(i)) return(default)
  value <- as.character(summary_bg_saved$value[i])
  if (is.na(value) || !nzchar(value) || value == "NA") default else value
}

writeLines(capture.output(sessionInfo()),
           file.path(results_directory, "sessionInfo.txt"))
writeLines(c(
  "Low-RAM maxnet modeling completed (no Java).",
  paste("Original occurrences:", occurrence_input$input_count),
  paste("Unique valid occurrence cells:", nrow(occ_swd)),
  paste("Requested background:", bg_setting("requested_background")),
  paste("Accepted background:", bg_setting("sampled_background")),
  paste("Background shortfall:", bg_setting("shortfall")),
  paste("Background sampling method:", bg_setting("sampling_method")),
  paste("Background sampling proposals:", bg_setting("sampling_proposals")),
  "Each selected background point occupies a distinct current predictor cell.",
  paste("Gaussian KDE X bandwidth/SD (m):", bg_setting("kde_bandwidth_x_m", "not applicable")),
  paste("Gaussian KDE Y bandwidth/SD (m):", bg_setting("kde_bandwidth_y_m", "not applicable")),
  paste("KDE bandwidth method:", bg_setting("kde_bandwidth_method", "not applicable")),
  paste("Effective sampling distribution:", bg_setting("effective_sampling_method")),
  paste("Imported bias-scheme file:", bg_setting("saved_bias_scheme_file", "none")),
  paste("Imported EXACT background points:",bg_setting("fixed_background_points_file", "none")),
  paste("Imported background points MD5:",bg_setting("fixed_background_points_md5", "none")),
  paste("Exported reusable bias-scheme file:", bg_setting("bias_scheme_export")),
  "Mode 'saved' generates a new draw from an existing distribution; mode 'fixed' uses exactly the saved cells.",
  paste("Validation method:", validation_method),
  paste("Spatial-block output:", if (validation_method == "spatial_cv")
        file.path(results_directory,"spatial_cv") else "not requested"),
  paste("Spatial-block HTML report:", if (validation_method == "spatial_cv")
        file.path(results_directory,"spatial_cv","spatial_validation_report.html") else "not requested"),
  paste("ENMeval partition:", partitions),
  paste("Conventional maxnet CV replicate count:", number_replicates),
  "Conventional AUTO CV: occurrence folds only; all sampled backgrounds used for training AND testing in every fold.",
  paste("Conventional fold sample audit:",file.path(results_directory,"maxnet_cv","fold_sample_counts.csv")),
  paste("Additional full-data Maxent fit:", isTRUE(fit_full_data_final_model)),
  paste("Full-data HTML report:", if (isTRUE(fit_full_data_final_model))
        file.path(results_directory, "maxent_final_model", "maxent.html") else "not requested"),
  paste("Full-data current map:", if (isTRUE(fit_full_data_final_model) && isTRUE(make_full_data_model_maps) && isTRUE(make_current_maps))
        file.path(results_directory, "maxent_final_model", "fullmodel_predmax.tif") else "not requested"),
  paste("Full-data future map:", if (isTRUE(fit_full_data_final_model) && isTRUE(make_full_data_model_maps) && !is.null(env_future) && isTRUE(make_future_maps))
        file.path(results_directory, "maxent_final_model", "fullmodel_predmaxfuture.tif") else "not requested"),
  paste("Spatial-block ensemble maps:", if (identical(validation_method, "spatial_cv") && isTRUE(spatial_make_ensemble_maps))
        file.path(results_directory, "spatial_cv", "ensemble_maps") else "not requested"),
  paste("Publication output directory:", if (isTRUE(make_publication_outputs))
        file.path(results_directory, "publication_outputs") else "not requested"),
  paste("Selected FC:", selected_fc),
  paste("Selected RM:", selected_rm),
  "AICc normalized by streaming maxnet exponential predictions over ALL valid environmental cells.",
  paste("AICc streaming chunk cells:",aicc_chunk_cells),
  paste("AICc clamping to sampled predictor ranges:",aicc_clamp_to_samples),
  "For spatial-fold mode, report spatial_cv/fold_metrics.csv",
  "as independent spatial test metrics; final all-data outputs are not tests.",
  "No KDE or environmental mask rasters were created.",
  "One FC/RM model at a time; temporary tuning files are released and deleted.",
  "Model maps are produced by terra and maxnet entirely without Java."
), file.path(results_directory, "run_summary.txt"))
# ------------------ ORIGINAL TEST-OPTIMIZED THRESHOLD DIAGNOSTIC ------------
# Additional historical comparison only. Test-optimized thresholds use the
# withheld observations themselves and must not replace training-threshold
# performance statistics in publication_outputs/.
source("maxent_spatial_classification_metrics.R", local = FALSE)
make_test_threshold_diagnostic <- function() {
  diag_dir <- file.path(results_directory, "diagnostics")
  dir.create(diag_dir, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(diag_dir, "test_optimized_threshold_by_fold.csv")
  if (identical(validation_method, "spatial_cv")) {
    base <- file.path(results_directory, "spatial_cv")
    folders <- list.dirs(base, recursive = FALSE, full.names = TRUE)
    folders <- folders[grepl("^fold_[0-9]+$", basename(folders))]
    fold_rows <- lapply(folders, function(folder) {
      ppath <- file.path(folder, "heldout_occurrence_predictions.csv")
      bpath <- file.path(folder, "heldout_background_predictions.csv")
      if (!file.exists(ppath) || !file.exists(bpath)) return(NULL)
      p <- read.csv(ppath, stringsAsFactors = FALSE)$prediction
      b <- read.csv(bpath, stringsAsFactors = FALSE)$prediction
      if (!length(p) || !length(b)) return(NULL)
      z <- maxent_pb_test_threshold_diagnostic(p, b)
      data.frame(fold = sub("^fold_", "", basename(folder)), z)
    })
    fold_rows <- Filter(Negate(is.null), fold_rows)
    if (!length(fold_rows)) return(invisible(NULL))
    write.csv(do.call(rbind, fold_rows), out, row.names = FALSE)
  } else {
    # Conventional replicate scores are supplied by the CV engine itself.
    if (exists("conventional_test_threshold_rows", inherits = FALSE) &&
        length(conventional_test_threshold_rows))
      write.csv(do.call(rbind, conventional_test_threshold_rows), out, row.names = FALSE)
  }
  if (file.exists(out)) writeLines(c(
    "TEST-OPTIMIZED THRESHOLD — DIAGNOSTIC ONLY",
    "Uses withheld occurrence/background predictions to choose the threshold",
    "that maximizes TEST sensitivity + sampled-background specificity.",
    "These test data are thus reused for threshold selection and assessment.",
    "Do NOT report its TSS/Kappa as independently validated performance.",
    "The curated publication metrics use TRAINING-derived thresholds."
  ), file.path(diag_dir, "test_optimized_threshold_README.txt"))
  invisible(out)
}
make_test_threshold_diagnostic()

# ------------------------- PUBLICATION OUTPUTS ------------------------------
# metrics_summary.csv and maxentsummary.csv use independent spatial-block
# statistics when spatial spatial validation is selected. Conventional maxnet
# replicate metrics remain separate and clearly labeled.
if (isTRUE(make_publication_outputs)) {
  msg("Assembling publication HTML, maps, response-curve tables and metrics ...")
  maxent_publication_outputs(
    results_directory = results_directory,
    validation_method = validation_method,
    include_geotiffs = include_geotiffs_in_publication,
    make_curves = isTRUE(spatial_make_response_curves),
    make_current_maps = isTRUE(make_current_maps),
    make_future_maps = isTRUE(make_future_maps),
    spatial_ensemble_enabled = isTRUE(spatial_make_ensemble_maps),
    full_data_maps_enabled = isTRUE(make_full_data_model_maps) && isTRUE(fit_full_data_final_model),
    conventional_maps_enabled = TRUE,
    include_figure_tiffs = isTRUE(make_600dpi_map_figures),
    future_predictors_available = !is.null(env_future)
  )
}
# Add jackknife gain/AUC results to the Maxent-compatible results tables and
# central publication report after the curated folder has been assembled.
if (isTRUE(maxnet_make_jackknife)) {
  source("maxnet_jackknife_reporting.R", local = FALSE)
  maxnet_export_jackknife_results(results_directory, validation_method,
    update_publication = isTRUE(make_publication_outputs))
}
msg("DONE. Outputs: ", results_directory)

# -------------------- FINAL MEMORY RELEASE (AFTER ALL OUTPUTS) ---------------
# Keep result files, prediction GeoTIFFs, TIFF figures and R-generated
# maxnet reports on disk. Saved maxnet RDS files are plain R objects.
if (isTRUE(release_final_model_at_end) && exists("final_model", inherits = FALSE)) {
  rm(final_model)
  msg("Released final Maxent replicates from the R session.")
}
if (isTRUE(release_working_data_at_end)) {
  large_intermediates <- c(
    "env_current", "env_future", "ref", "occ_raw_sf", "occ_ref_sf",
    "occ_center_sf", "occ_sf", "occ_swd", "bg_sf", "bg_swd",
    "occ_table", "occ_xy_ref", "bg_center_xy", "occ_cells",
    "selected_cells", "fit_env", "labels", "occ_kde_xy",
    "occ_tuning_xy", "bg_tuning_xy", "tuning_rows", "tab",
    "fold_metrics", "metrics", "mx", "candidate_settings"
  )
  in_scope <- intersect(large_intermediates,
                        ls(envir = environment(), all.names = TRUE))
  if (length(in_scope)) rm(list = in_scope, envir = environment())
  rm(large_intermediates, in_scope)
  msg("Released large completed-workflow data objects from the R session.")
}
collect_model_memory()
clean_orphaned_terra_files()
# Loaded R packages remain available at the end of the run.

# ----------------------- FINAL BACKGROUND CHECK -----------------------------
# Do this LAST, after all models, graphics, summaries and memory cleanup.
# The check reads saved counts rather than depending on large in-memory data.
source("maxent_background_sampling_advice.R", local = FALSE)
maxent_background_sampling_end_report(
  results_directory = results_directory,
  validation_method = validation_method,
  spatial_training_bg_target = spatial_training_bg_target,
  spatial_test_bg_target = spatial_test_bg_target,
  spatial_test_bg_method = spatial_test_bg_method
)
