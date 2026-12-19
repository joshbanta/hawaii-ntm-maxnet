## ===== COMMON AUTOMATIC MAXENT RUN DISCOVERY =====
## Run this script with getwd() set to its intended working folder.
## If folders have moved, set this optional override to the directory that
## CONTAINS all eight 'running maxent using r ...' directories.
maxent_runs_root_override <- NULL

locate_maxent_runs_root <- function(working_directory = getwd(), override = maxent_runs_root_override) {
  if (!is.null(override) && nzchar(override)) {
    if (!dir.exists(override)) stop("maxent_runs_root_override does not exist: ", override)
    return(normalizePath(override, winslash = "/", mustWork = TRUE))
  }
  current <- normalizePath(working_directory, winslash = "/", mustWork = TRUE)
  ancestors <- current
  for (i in 1:10) {
    parent <- dirname(tail(ancestors, 1))
    if (identical(parent, tail(ancestors, 1))) break
    ancestors <- c(ancestors, parent)
  }
  candidates <- unique(unlist(lapply(ancestors, function(a) c(
    file.path(a, "maxent models", "hawaii to hawaii", "with replication"),
    file.path(a, "hawaii to hawaii", "with replication"),
    file.path(a, "with replication"), a
  )), use.names = FALSE))
  for (candidate in candidates) {
    if (!dir.exists(candidate)) next
    children <- list.dirs(candidate, recursive = FALSE, full.names = FALSE)
    if (any(grepl("^running maxent using r ", children, ignore.case = TRUE))) {
      message("Located Maxent run folders: ", candidate)
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
    }
  }
  stop("Could not locate the eight model directories automatically from: ", current,
       "\nExpected: ../maxent models/hawaii to hawaii/with replication/",
       "\nSet maxent_runs_root_override to their containing directory.")
}

find_maxent_runs <- function() {
  parent <- locate_maxent_runs_root()
  dirs <- list.dirs(parent, recursive = FALSE, full.names = TRUE)
  dirs <- dirs[grepl("^running maxent using r ", basename(dirs), ignore.case = TRUE)]
  epithets <- trimws(sub("^running maxent using r ", "", basename(dirs), ignore.case = TRUE))
  climate <- grepl(" climate only$", epithets, ignore.case = TRUE)
  raw <- trimws(sub(" climate only$", "", epithets, ignore.case = TRUE))
  names_lower <- tolower(raw)
  names_lower[names_lower == "cheloneae"] <- "chelonae"
  names_lower[names_lower == "gordoneae"] <- "gordonae"
  keep <- names_lower %in% c("abscessus", "chelonae", "chimaera", "gordonae")
  runs <- data.frame(species = names_lower[keep],
                     scenario = ifelse(climate[keep], "climate", "all"),
                     run_dir = dirs[keep], stringsAsFactors = FALSE)
  runs$results_dir <- file.path(runs$run_dir, "JavaFree_maxnet", "results")
  runs$key <- paste(runs$species, runs$scenario, sep = "|")
  if (anyDuplicated(runs$key)) stop("Ambiguous run folders: ",
                                  paste(runs$key[duplicated(runs$key)], collapse = ", "))
  expected <- as.vector(outer(c("abscessus", "chelonae", "chimaera", "gordonae"),
                              c("climate", "all"), paste, sep = "|"))
  missing_runs <- setdiff(expected, runs$key)
  if (length(missing_runs)) stop("Missing model run folder(s): ",
                                paste(missing_runs, collapse = ", "),
                                "\nFound: ", paste(basename(runs$run_dir), collapse = "; "))
  if (any(!dir.exists(runs$results_dir))) stop(
    "Missing JavaFree_maxnet/results directory for: ",
    paste(basename(runs$run_dir[!dir.exists(runs$results_dir)]), collapse = "; "))
  runs$species <- factor(runs$species,
                         levels = c("abscessus", "chelonae", "chimaera", "gordonae"))
  runs$scenario <- factor(runs$scenario, levels = c("climate", "all"))
  runs <- runs[order(runs$species, runs$scenario), , drop = FALSE]
  runs$species <- as.character(runs$species)
  runs$scenario <- as.character(runs$scenario)
  rownames(runs) <- NULL
  runs
}

find_run_source <- function(run_dir, relative_path, description) {
  path <- file.path(run_dir, relative_path)
  if (!file.exists(path)) stop("Missing ", description, ": ", path,
                               "\nCheck that the model finished and created publication outputs.")
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

new_output_dir <- function(dirname) {
  out <- file.path(getwd(), dirname)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  normalizePath(out, winslash = "/", mustWork = TRUE)
}

## VERSION: CLIMATE 
selected_scenario <- "climate"

library(magick)

## =========================
## USER SETTINGS
## =========================

input_folder <- getwd()
output_folder <- new_output_dir("evaluation_metrics_outputs")

out_csv <- file.path(output_folder, "compiled_metrics_table.csv")
tex_file <- file.path(output_folder, "compiled_metrics_table_full_document.tex")
full_page_pdf_file <- file.path(output_folder, "compiled_metrics_table_full_document.pdf")
tif_file <- file.path(output_folder, "compiled_metrics_table.tif")
cropped_pdf_file <- file.path(output_folder, "compiled_metrics_table.pdf")

digits_to_show <- 4

## =========================
## FIND SPECIES METRICS FILES
## =========================

runs <- find_maxent_runs()
runs <- runs[runs$scenario == selected_scenario, , drop = FALSE]
metrics_files <- vapply(runs$results_dir, find_run_source,
                        character(1),
                        relative_path = "publication_outputs/metrics_table.csv",
                        description = "publication metrics table")
write.csv(data.frame(species = paste0("M. ", runs$species),
                     scenario = runs$scenario, source_file = metrics_files),
          file.path(output_folder, "input_sources.csv"), row.names = FALSE)

## =========================
## SPECIES NAMES AND METRICS
## =========================

get_species_epithet <- function(file) {
  sub(" metrics_table\\.csv$", "", basename(file), ignore.case = TRUE)
}

# Escapes characters that otherwise have a special meaning in LaTeX.
# Species names normally need none of these, but underscores are common in filenames.
escape_latex <- function(x) {
  x <- gsub("\\\\", "\\\\textbackslash{}", x, fixed = TRUE)
  x <- gsub("_", "\\\\_", x, fixed = TRUE)
  x <- gsub("&", "\\\\&", x, fixed = TRUE)
  x <- gsub("%", "\\\\%", x, fixed = TRUE)
  x <- gsub("#", "\\\\#", x, fixed = TRUE)
  x
}

metric_cols <- c("auc_train", "auc_test", "AUCdiff", "CORR", "Kappa", "TSS")

# Accept the column names from the NEW publication table and the
# older/conventional results/metrics_table.csv (and original script).
metric_aliases <- list(
  auc_train = c("auc_train", "auc.train"),
  auc_test  = c("auc_test",  "auc.test"),
  AUCdiff   = c("AUCdiff", "auc_diff", "auc.diff"),
  CORR      = c("CORR", "COR"),
  Kappa     = c("Kappa"),
  TSS       = c("TSS")
)

metric_labels_latex <- c(
  "AUC$_{\\mathrm{TRAIN}}$",
  "AUC$_{\\mathrm{TEST}}$",
  "AUC$_{\\mathrm{DIFF}}$",
  "COR",
  "Kappa",
  "TSS"
)

metric_labels_csv <- c("AUC_TRAIN", "AUC_TEST", "AUC_DIFF", "COR", "Kappa", "TSS")

## Include three per-fold range-size metrics from your October 21 workflow.
## Set FALSE to retain exactly the six rows in the original metrics figure.
include_range_size_metrics <- FALSE
if (isTRUE(include_range_size_metrics)) {
  extra <- list(
    Median_Habitat_Suitability = "median_habitat_suitability",
    Suitable_Area_10pct_km2 = "suitable_area_10pct_km2",
    Suitable_Area_Max_Sens_Spec_km2 = "suitable_area_max_sens_spec_km2"
  )
  # Only include an extra row if EVERY species provides its mean; never
  # silently substitute an uncomputed value.
  available_in_all <- vapply(extra, function(field) all(vapply(metrics_files, function(file)
    field %in% names(utils::read.csv(file, nrows = 1L, check.names = FALSE)), logical(1))), logical(1))
  for (row_label in names(extra)[available_in_all]) {
    field <- extra[[row_label]]
    metric_cols <- c(metric_cols, field)
    metric_aliases[[field]] <- field
    metric_labels_latex <- c(metric_labels_latex,
      switch(row_label,
        Median_Habitat_Suitability = "Median habitat suitability",
        Suitable_Area_10pct_km2 = "Suitable area (10\\% threshold; km$^2$)",
        Suitable_Area_Max_Sens_Spec_km2 = "Suitable area (max sens. + spec.; km$^2$)"))
    metric_labels_csv <- c(metric_labels_csv, row_label)
  }
  if (any(!available_in_all)) message("New range metrics unavailable for ALL species: ",
      paste(names(extra)[!available_in_all], collapse = ", "),
      ". Those rows were omitted; core metrics preserved.")
}


## =========================
## EXTRACT EXPLICIT MEAN ROW
## =========================

extract_one_metrics_file <- function(file) {
  x <- read.csv(file, check.names = FALSE, stringsAsFactors = FALSE)
  if (!nrow(x)) stop("Empty metrics file: ", basename(file))

  # NEW: results/publication_outputs/metrics_table.csv has statistic =
  # fold_1, fold_2, ..., mean, sd. Never use the final 'sd' row.
  # AUTO root: results/metrics_table.csv has fold = 1, 2, ..., mean.
  # ORIGINAL: first column may contain 'averages'.
  row_label_columns <- c("statistic", "fold", "X", "X.1", "V1")
  match_col <- intersect(row_label_columns, names(x))
  mean_rows <- integer(0)
  if (length(match_col)) {
    for (column in match_col) {
      labels <- tolower(trimws(as.character(x[[column]])))
      idx <- which(labels %in% c("mean", "averages", "average"))
      if (length(idx)) {
        mean_rows <- idx
        break
      }
    }
  }

  if (length(mean_rows) != 1L) {
    stop(
      "Could not identify exactly one mean/averages row in ", basename(file), ".\n",
      "Use the metrics_table.csv from results/publication_outputs/; ",
      "its 'statistic' column must include exactly one row labeled 'mean'.\n",
      "Available columns: ", paste(names(x), collapse = ", ")
    )
  }

  summary_row <- x[mean_rows, , drop = FALSE]
  values <- vapply(metric_cols, function(m) {
    matches <- intersect(metric_aliases[[m]], names(summary_row))
    if (!length(matches)) {
      stop("Missing metric '", m, "' in ", basename(file), ". ",
           "Columns present: ", paste(names(summary_row), collapse = ", "))
    }
    value <- suppressWarnings(as.numeric(summary_row[[matches[1L]]][1L]))
    if (!is.finite(value)) {
      warning("Metric '", m, "' in ", basename(file),
              " is not a finite number. Displaying NA in the table.")
      return(NA_real_)
    }
    value
  }, numeric(1))
  values
}

## =========================
## COMPILE TABLE
## =========================

species_epithets <- runs$species
species_names <- paste0("M. ", species_epithets)
species_names_latex <- paste0("\\textit{M. ", escape_latex(species_epithets), "}")

compiled_values <- lapply(metrics_files, extract_one_metrics_file)
compiled_matrix <- do.call(cbind, compiled_values)
if (is.null(dim(compiled_matrix))) {
  compiled_matrix <- matrix(compiled_matrix, ncol = 1L)
}
colnames(compiled_matrix) <- species_names
rownames(compiled_matrix) <- metric_labels_csv

compiled_table_csv <- data.frame(
  Metric = metric_labels_csv,
  round(compiled_matrix, digits_to_show),
  check.names = FALSE
)
write.csv(compiled_table_csv, out_csv, row.names = FALSE, na = "")

## =========================
## BUILD LaTeX TABLE (ORIGINAL STYLE)
## =========================

# Preserve the matrix shape even when only one species file is supplied.
formatted_matrix <- matrix(
  ifelse(is.finite(compiled_matrix),
         sprintf(paste0("%.", digits_to_show, "f"), compiled_matrix),
         "--"),
  nrow = nrow(compiled_matrix), ncol = ncol(compiled_matrix),
  dimnames = dimnames(compiled_matrix)
)

align_string <- paste0("l", paste(rep("c", length(species_names_latex)), collapse = ""))
header_line <- paste(c("Metric", species_names_latex), collapse = " & ")

table_rows <- character(length(metric_labels_latex))
for (i in seq_along(metric_labels_latex)) {
  table_rows[i] <- paste0(
    "\\metricsrow ", metric_labels_latex[i], " & ",
    paste(formatted_matrix[i, ], collapse = " & "),
    " \\\\"
  )
}

latex_table <- c(
  paste0("\\begin{tabular}{", align_string, "}"),
  "\\toprule",
  paste0("\\metricsrow ", header_line, " \\\\"),
  "\\midrule",
  table_rows,
  "\\bottomrule",
  "\\end{tabular}"
)

full_latex <- c(
  "\\documentclass{article}",
  "\\usepackage[margin=1in]{geometry}",
  "\\usepackage{booktabs}",
  "\\usepackage{array}",
  "\\newcommand{\\metricsrow}{\\rule[-0.22em]{0pt}{1.1em}}",
  "\\begin{document}",
  "\\thispagestyle{empty}",
  "\\noindent",
  latex_table,
  "\\end{document}"
)
writeLines(full_latex, tex_file)

## =========================
## COMPILE AND RENDER
## =========================

if (!nzchar(Sys.which("pdflatex"))) {
  stop("LaTeX isn't installed. On Ubuntu, install texlive-latex-base and ",
       "texlive-latex-recommended, then rerun. The CSV and .tex were saved.")
}

compile_metric_pdf <- function() {
  previous_dir <- getwd()
  on.exit(setwd(previous_dir), add = TRUE)
  setwd(output_folder)
  transcript <- suppressWarnings(system2("pdflatex",
    args = c("-interaction=nonstopmode", "-halt-on-error", basename(tex_file)),
    stdout = TRUE, stderr = TRUE))
  if ((!is.null(attr(transcript, "status")) && attr(transcript, "status") != 0L) ||
      !file.exists(full_page_pdf_file)) {
    stop("pdflatex failed: ", paste(tail(transcript, 20L), collapse = "\n"))
  }
}
compile_metric_pdf()
if (!file.exists(full_page_pdf_file)) {
  stop("Expected LaTeX output is missing: ", full_page_pdf_file)
}

## Rasterize page to 600-dpi PNG with pdftoppm when available, which
## avoids ImageMagick's sometimes-restricted PDF decoder.
png_file <- file.path(output_folder, "compiled_metrics_table.png")
if (nzchar(Sys.which("pdftoppm"))) {
  call <- suppressWarnings(system2("pdftoppm",
    args = c("-f", "1", "-singlefile", "-r", "600", "-png",
             shQuote(full_page_pdf_file),
             shQuote(file.path(output_folder, "compiled_metrics_table_page"))),
    stdout = TRUE, stderr = TRUE))
  source_png <- file.path(output_folder, "compiled_metrics_table_page.png")
  if ((!is.null(attr(call, "status")) && attr(call, "status") != 0L) ||
      !file.exists(source_png)) stop("pdftoppm failed: ", paste(tail(call, 10L), collapse = "\n"))
  img <- magick::image_read(source_png)
  unlink(source_png)
} else img <- magick::image_read_pdf(full_page_pdf_file, density = 600)
img <- magick::image_background(img, "white", flatten = TRUE)
img <- magick::image_trim(img)
magick::image_write(img, path = png_file, format = "png", density = "600x600")
magick::image_write(img, path = tif_file, format = "tiff", density = "600x600")
## Cropped PDF via R graphics avoids ImageMagick PDF write policies.
info <- magick::image_info(img)
grDevices::pdf(cropped_pdf_file, width = info$width[1] / 600,
               height = info$height[1] / 600, paper = "special")
tryCatch({
  grid::grid.newpage()
  grid::grid.raster(as.raster(img), width = grid::unit(1, "npc"),
                    height = grid::unit(1, "npc"), interpolate = FALSE)
}, finally = grDevices::dev.off())

cat("\nCompiled ", length(metrics_files), " species:\n  ",
    paste(species_names, collapse = ", "), "\n", sep = "")
cat("Saved: ", paste(c(out_csv, tex_file, full_page_pdf_file,
                        tif_file, cropped_pdf_file, png_file), collapse = ", "), "\n", sep = "")

## =========================
## SHOW TABLE IN R
## =========================

compiled_table_csv
