# =============================================================================
# INDEPENDENT AUDIT OF OCCURRENCE COUNTS FOR ALL EIGHT FINAL FITTED MODELS
# =============================================================================
# Reporting only: reads original saved model results, does not refit models,
# resample occurrences, change models, or edit the Word manuscript.
# Run via the master megascript, or run_table3_and_occurrence_audit_only.R.
# Working directory: paper_outputs/occurrence_count_audit/
# =============================================================================
options(stringsAsFactors = FALSE)
stage_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
mega_dir <- dirname(dirname(stage_dir))
pub_dir <- file.path(stage_dir, "publication_tables")
dir.create(pub_dir, recursive = TRUE, showWarnings = FALSE)
reviewer_dir <- file.path(mega_dir, "paper_outputs", "reviewer_required_tables", "publication_tables")
manifest_file <- file.path(mega_dir, "paper_outputs", "model_run_directory_manifest.csv")
if (!file.exists(manifest_file)) stop("Missing model manifest: ", manifest_file)

read_csv_required <- function(path) {
  if (!file.exists(path)) stop("Missing occurrence-audit input: ", path)
  d <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE,
                                check.names = FALSE, na.strings = c("", "NA", "NaN")),
                error = function(e) stop("Cannot read ", path, ": ", conditionMessage(e)))
  if (!is.data.frame(d)) stop("Invalid CSV: ", path)
  d
}
normalized <- function(s) gsub("[^a-z0-9]", "", tolower(as.character(s)))
col_required <- function(d, candidates, file) {
  ind <- match(normalized(candidates), normalized(names(d)))
  ind <- ind[!is.na(ind)]
  if (!length(ind)) stop("Missing column ", paste(candidates, collapse = "/"),
                          " in ", file, "; found: ", paste(names(d), collapse = ", "))
  if (sum(normalized(names(d)) == normalized(names(d)[ind[1L]])) != 1L)
    stop("Ambiguous normalized column in ", file, ": ", names(d)[ind[1L]])
  d[[ind[1L]]]
}
int_vector <- function(v, context) {
  x <- suppressWarnings(as.numeric(as.character(v)))
  if (!length(x) || any(!is.finite(x)) || any(x < 0) || any(x != floor(x)))
    stop("Missing, negative, or noninteger counts: ", context)
  as.integer(x)
}
check_rows <- list()
record <- function(model, check, passed, expected, observed, source) {
  check_rows[[length(check_rows) + 1L]] <<- data.frame(
    model = model, check = check, pass = isTRUE(passed),
    expected = as.character(expected), observed = as.character(observed),
    source = source, stringsAsFactors = FALSE)
}
scenario_text <- function(s) if (s == "climate") "Climate only" else "Climate + SPECTRE"
key_for <- function(species, scenario) {
  sp <- tolower(trimws(sub("^M\\.[[:space:]]*", "", as.character(species))))
  sc <- tolower(trimws(as.character(scenario)))
  sc <- ifelse(sc %in% c("climate", "climate only"), "climate",
               ifelse(sc %in% c("all", "climate + spectre", "climate+spectre"), "all", "UNKNOWN"))
  paste(sp, sc, sep = "|")
}
manifest <- read_csv_required(manifest_file)
for (n in c("species", "scenario", "results_dir")) if (!n %in% names(manifest))
  stop("Manifest missing required field: ", n)
manifest$key <- key_for(manifest$species, manifest$scenario)
expected <- as.vector(outer(c("abscessus", "chelonae", "chimaera", "gordonae"),
                            c("climate", "all"), paste, sep = "|"))
if (nrow(manifest) != 8L || anyDuplicated(manifest$key) ||
    !setequal(manifest$key, expected))
  stop("Expected exactly eight fitted species-scenario runs; found: ",
       paste(manifest$key, collapse = ", "))
manifest <- manifest[match(expected, manifest$key), , drop = FALSE]
s2_file <- file.path(reviewer_dir, "Table_S2_occurrence_counts.csv")
s4_file <- file.path(reviewer_dir, "Table_S4_spatial_block_sample_sizes.csv")
s2 <- read_csv_required(s2_file)
s4 <- read_csv_required(s4_file)
for (n in c("species", "scenario", "raw_input", "unique_input_coordinates",
            "excluded_duplicate_raster_cells", "other_exclusions",
            "retained_raster_cells", "spatial_blocks", "background_locations"))
  if (!n %in% names(s2)) stop("S2 missing column: ", n)
for (n in c("species", "scenario", "fold", "train_occ", "withheld_occ"))
  if (!n %in% names(s4)) stop("S4 missing column: ", n)
s2$key <- key_for(s2$species, s2$scenario)
s4$key <- key_for(s4$species, s4$scenario)
if (nrow(s2) != 8L || anyDuplicated(s2$key) || !setequal(s2$key, expected))
  stop("Table S2 must have exactly one row for each of eight fitted models.")
if (nrow(s4) != 32L || anyDuplicated(paste(s4$key, s4$fold)))
  stop("Table S4 must have exactly four unique spatial folds per fitted model.")

rows <- list()
fold_rows <- list()
for (i in seq_len(nrow(manifest))) {
  one <- manifest[i, , drop = FALSE]
  key <- one$key
  rd <- as.character(one$results_dir)
  validation_file <- file.path(rd, "occurrence_record_validation.csv")
  occ_file <- file.path(rd, "occurrence_swd.csv")
  bg_file <- file.path(rd, "background_swd.csv")
  folds_file <- file.path(rd, "spatial_cv", "fold_metrics.csv")
  validation <- read_csv_required(validation_file)
  occ <- read_csv_required(occ_file)
  bg <- read_csv_required(bg_file)
  folds <- read_csv_required(folds_file)
  statuses <- tolower(trimws(as.character(col_required(validation, "status", validation_file))))
  record(key, "complete_nonmissing_validation_status", !anyNA(statuses) &&
           all(nzchar(statuses)), "all statuses assigned",
         paste(sum(!is.na(statuses) & nzchar(statuses)), "/", nrow(validation)), validation_file)
  n_raw <- nrow(validation)
  n_retained <- sum(statuses == "retained", na.rm = TRUE)
  n_duplicate <- sum(statuses == "duplicate_raster_cell", na.rm = TRUE)
  n_other <- sum(!is.na(statuses) & !statuses %in% c("retained", "duplicate_raster_cell"))
  n_swd <- nrow(occ)
  n_bg <- nrow(bg)
  raw_x <- suppressWarnings(as.numeric(as.character(col_required(validation, "original_x", validation_file))))
  raw_y <- suppressWarnings(as.numeric(as.character(col_required(validation, "original_y", validation_file))))
  valid_coord <- is.finite(raw_x) & is.finite(raw_y) &
    !is.na(statuses) & statuses != "invalid_input_coordinates"
  unique_coord <- nrow(unique(data.frame(x = raw_x[valid_coord], y = raw_y[valid_coord])))
  record(key, "raw_partition", n_raw == n_retained + n_duplicate + n_other,
         n_raw, n_retained + n_duplicate + n_other, validation_file)
  record(key, "retained_audit_matches_occurrence_SWD", n_retained == n_swd,
         n_retained, n_swd, paste(validation_file, occ_file, sep = " ; "))

  s2row <- s2[s2$key == key, , drop = FALSE]
  ground_truth <- c(raw_input = n_raw, unique_input_coordinates = unique_coord,
                    excluded_duplicate_raster_cells = n_duplicate,
                    other_exclusions = n_other, retained_raster_cells = n_swd,
                    spatial_blocks = 4L, background_locations = n_bg)
  for (field in names(ground_truth)) {
    observed <- int_vector(s2row[[field]], paste("Table S2", key, field))
    record(key, paste0("S2_", field), observed == ground_truth[[field]],
           ground_truth[[field]], observed, paste(validation_file, s2_file, sep = " ; "))
  }
  foldid <- as.character(col_required(folds, "fold_id", folds_file))
  fold_train <- int_vector(col_required(folds, "n_train_occ", folds_file),
                           paste(key, "fold n_train_occ"))
  fold_test <- int_vector(col_required(folds, "n_test_occ", folds_file),
                          paste(key, "fold n_test_occ"))
  record(key, "four_unique_geographic_folds", nrow(folds) == 4L &&
           !anyNA(foldid) && !anyDuplicated(foldid),
         "four unique folds", paste(foldid, collapse = ","), folds_file)
  record(key, "every_fold_train_plus_test_equals_retained_SWD",
         length(fold_train) == 4L && all(fold_train + fold_test == n_swd),
         n_swd, paste(fold_train + fold_test, collapse = ","), folds_file)
  record(key, "withheld_counts_partition_retained_SWD",
         length(fold_test) == 4L && sum(fold_test) == n_swd,
         n_swd, sum(fold_test), folds_file)
  s4rows <- s4[s4$key == key, , drop = FALSE]
  record(key, "S4_has_four_folds", nrow(s4rows) == 4L &&
           setequal(as.character(s4rows$fold), foldid),
         paste(foldid, collapse = ","),
         paste(s4rows$fold, collapse = ","), s4_file)
  for (j in seq_len(nrow(folds))) {
    match_s4 <- which(as.character(s4rows$fold) == foldid[j])
    if (length(match_s4) != 1L) {
      record(key, paste0("S4_fold_", foldid[j]), FALSE, "one fold row", "missing or duplicated", s4_file)
      next
    }
    saved_train <- int_vector(s4rows$train_occ[match_s4], "S4 train_occ")
    saved_test <- int_vector(s4rows$withheld_occ[match_s4], "S4 withheld_occ")
    ok <- saved_train == fold_train[j] && saved_test == fold_test[j]
    record(key, paste0("S4_fold_", foldid[j], "_partition"), ok,
           paste(fold_train[j], fold_test[j], sep = "+"),
           paste(saved_train, saved_test, sep = "+"), s4_file)
    fold_rows[[length(fold_rows) + 1L]] <- data.frame(
      species = paste("M.", one$species), scenario = scenario_text(one$scenario),
      fold = foldid[j], training_occurrences = fold_train[j],
      withheld_occurrences = fold_test[j], total = fold_train[j] + fold_test[j],
      stringsAsFactors = FALSE)
  }
  rows[[i]] <- data.frame(
    species = paste("M.", one$species), scenario = scenario_text(one$scenario),
    raw_input = n_raw, unique_input_coordinates = unique_coord,
    duplicates_by_raster_cell = n_duplicate, other_exclusions = n_other,
    final_occupied_raster_cells = n_swd, n_background = n_bg,
    n_spatial_folds = length(foldid),
    record_validation_source = normalizePath(validation_file, winslash = "/"),
    retained_swd_source = normalizePath(occ_file, winslash = "/"),
    fold_metrics_source = normalizePath(folds_file, winslash = "/"),
    stringsAsFactors = FALSE)
}
verified <- do.call(rbind, rows)
checks <- do.call(rbind, check_rows)
utils::write.csv(verified, file.path(pub_dir, "Occurrence_Count_Independent_Audit.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, fold_rows), file.path(pub_dir, "Occurrence_Count_Folds_Independent_Audit.csv"), row.names = FALSE)
utils::write.csv(checks, file.path(pub_dir, "Occurrence_Count_Audit_Checks.csv"), row.names = FALSE)
failed <- checks[!checks$pass | is.na(checks$pass), , drop = FALSE]
writeLines(c("OCCURRENCE COUNT AUDIT OF EIGHT FINAL MODEL RUNS",
             paste("Checks passed:", nrow(checks) - nrow(failed), "of", nrow(checks)),
             if (nrow(failed)) "STATUS: FAIL" else "STATUS: PASS",
             if (nrow(failed)) paste("Failed:", paste(paste(failed$model, failed$check), collapse = "; ")) else
               "S2, S4, raw occurrence audits, retained SWD and fold partitions agree."),
           file.path(pub_dir, "Occurrence_Count_Audit_Summary.txt"))
if (nrow(failed)) stop("Occurrence count audit failed. Inspect ",
                       file.path(pub_dir, "Occurrence_Count_Audit_Checks.csv"),
                       ". Do not publish inconsistent counts.")

# Generate manuscript-ready text from verified results; no manually typed counts.
species_order <- c("abscessus", "chelonae", "chimaera", "gordonae")
get_counts <- function(sc) {
  vapply(species_order, function(sp) {
    r <- verified[key_for(verified$species, verified$scenario) == paste(sp, sc, sep = "|"),
                  "final_occupied_raster_cells"]
    if (length(r) != 1L) stop("Missing verified final count for ", sp, "/", sc)
    as.integer(r)
  }, integer(1))
}
c_counts <- get_counts("climate")
a_counts <- get_counts("all")
join_counts <- function(v) paste(head(v, -1L), collapse = ", ")
clause <- function(v) paste0(join_counts(v), ", and ", tail(v, 1L))
text_lines <- c(
  paste0("After occurrence filtering, the final climate-only models contained ",
         clause(c_counts), " occupied raster cells for M. abscessus, M. chelonae, ",
         "M. chimaera, and M. gordonae, respectively. The corresponding climate + SPECTRE ",
         "models contained ", clause(a_counts), " occupied raster cells (Supplementary Table S2)."),
  "All eight models were evaluated using four geographic spatial blocks and 10,000 pooled background locations for evaluation. Training and withheld occurrence counts for each block are reported in Supplementary Table S4."
)
writeLines(text_lines, file.path(pub_dir, "Manuscript_Occurrence_Counts_Replacement.txt"))
message("Independent occurrence-count audit passed for all eight models. Manuscript-ready text saved.")
