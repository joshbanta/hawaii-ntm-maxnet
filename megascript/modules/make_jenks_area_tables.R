## ================================================================
## SHARED-JENKS SUITABILITY AREA TABLE — AUTOMATIC EIGHT-RUN INPUTS
## Inputs: eight results/maxent_final_model/fullmodel_predmax.tif rasters from the Maxent runs
## Outputs: shared breaks, four-class GeoTIFFs, area CSV, LaTeX,
##          PDF, PNG (600 dpi), and TIFF (600 dpi, if magick exists).
## ================================================================

## =========================
## USER SETTINGS
## =========================

input_folder  <- getwd()
output_folder <- "jenks_breaks_outputs"

target_crs <- "EPSG:32604"   # Hawai'i, UTM zone 4N (meters)
missing_raster_crs <- "EPSG:4326"  # ONLY if the input raster really is WGS84 lon/lat
n_classes <- 4L
category_labels <- c("Lowest suitability", "Low", "Moderate", "High")
species_names <- c("M. abscessus", "M. chelonae", "M. chimaera", "M. gordonae")
scenarios <- c("climate", "all")

## Set to Inf to pool all valid cells, as in the original script.
## For large rasters, set a finite count (e.g., 100000) to limit RAM
## during estimation of SHARED Jenks thresholds; the resulting area
## counts still use all valid projected cells, never a sample.
max_jenks_values_per_raster <- Inf
random_seed <- 123L

## Keep classified geographic raster outputs, and the original TIFF.
save_classified_geotiffs <- TRUE
make_tiff <- TRUE   # optional; needs the R package 'magick'
image_dpi <- 600L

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

## -------------------------
## SETUP / FILE DISCOVERY
## -------------------------

for (pkg in c("terra", "classInt")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Missing R package '", pkg, "'. Run install.packages('", pkg, "').")
  }
}

if (length(category_labels) != n_classes || n_classes != 4L) {
  stop("This four-class table expects n_classes=4 and four category labels.")
}
if (!is.infinite(max_jenks_values_per_raster) &&
    (!is.numeric(max_jenks_values_per_raster) || max_jenks_values_per_raster < 4)) {
  stop("max_jenks_values_per_raster must be Inf or at least 4.")
}

out_dir <- file.path(input_folder, output_folder)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## Read the FULL-DATA model GeoTIFFs from the CURRENT Maxent results directories.
## These are geographic rasters, NOT the 600-dpi publication TIFF figures.
runs <- find_maxent_runs()
model_files <- data.frame(
  species = paste0("M. ", runs$species),
  scenario = runs$scenario,
  file = vapply(runs$results_dir, function(root) {
    source_file <- file.path(root, "maxent_final_model", "fullmodel_predmax.tif")
    if (!file.exists(source_file)) stop("Missing full-data current suitability GeoTIFF: ",
                                        source_file)
    normalizePath(source_file, winslash = "/", mustWork = TRUE)
  }, character(1)), stringsAsFactors = FALSE
)
## Keep a record of which run/raster each column came from.
print(model_files)
write.csv(model_files, file.path(out_dir, "input_rasters_manifest.csv"),
          row.names = FALSE)

## =========================
## OPEN / PROJECT ALL RASTERS
## =========================

projected_rasters <- vector("list", nrow(model_files))
file_stubs <- character(nrow(model_files))
for (i in seq_len(nrow(model_files))) {
  species <- model_files$species[i]
  scenario <- model_files$scenario[i]
  infile <- model_files$file[i]
  cat("Projecting ", basename(infile), " to ", target_crs, "\n", sep = "")

  r <- terra::rast(infile)
  if (terra::nlyr(r) != 1L) {
    stop("Input must be a single-band suitability map: ", infile)
  }
  old_crs <- terra::crs(r)
  if (is.na(old_crs) || !nzchar(trimws(old_crs))) {
    if (is.null(missing_raster_crs) || !nzchar(missing_raster_crs)) {
      stop("Raster has no CRS: ", infile,
           ". Set missing_raster_crs to the raster's KNOWN original CRS.")
    }
    warning("Assigning the user-declared missing_raster_crs=", missing_raster_crs,
            " to ", basename(infile), ". Verify this is the raster's real CRS.")
    terra::crs(r) <- missing_raster_crs
  }

  file_stubs[i] <- paste0(gsub("[^a-zA-Z0-9]+", "_",
                               sub("^M\\. ", "", species)), "_", scenario)
  ## Project to disk. The temporary file is NOT included in your outputs.
  tmp_file <- tempfile(pattern = paste0("proj_", file_stubs[i], "_"),
                       fileext = ".tif")
  projected_rasters[[i]] <- terra::project(
    r, target_crs, method = "bilinear", filename = tmp_file,
    overwrite = TRUE, wopt = list(datatype = "FLT4S", gdal = "COMPRESS=LZW")
  )
  rm(r)
}

## =========================
## GET SHARED JENKS BREAKS
## =========================

set.seed(random_seed)
all_vals <- numeric(0)
for (i in seq_along(projected_rasters)) {
  v <- terra::values(projected_rasters[[i]], mat = FALSE)
  v <- v[is.finite(v) & v >= 0 & v <= 1]
  if (!length(v)) stop("No valid [0,1] suitability cells: ", model_files$file[i])
  if (is.finite(max_jenks_values_per_raster) &&
      length(v) > max_jenks_values_per_raster) {
    v <- sample(v, size = as.integer(max_jenks_values_per_raster))
  }
  cat("Shared Jenks input: ", basename(model_files$file[i]),
      " (", length(v), " suitability values)\n", sep = "")
  all_vals <- c(all_vals, v)
  rm(v)
}
if (length(unique(all_vals)) < n_classes) {
  stop("Fewer than ", n_classes, " distinct suitability values across rasters.")
}

## classInt's 'jenks' implementation may itself subsample large datasets.
jenks <- classInt::classIntervals(all_vals, n = n_classes, style = "jenks")
breaks <- as.numeric(jenks$brks)
breaks[1L] <- 0
breaks[length(breaks)] <- 1
if (length(breaks) != n_classes + 1L ||
    any(!is.finite(breaks)) || any(diff(breaks) <= 0)) {
  stop("Jenks returned invalid or duplicate class boundaries: ",
       paste(breaks, collapse = ", "))
}

break_table <- data.frame(class = seq_len(n_classes),
                          suitability_class = category_labels,
                          lower_break = head(breaks, -1L),
                          upper_break = tail(breaks, -1L),
                          stringsAsFactors = FALSE)
write.csv(break_table, file.path(out_dir, "shared_jenks_breaks.csv"),
          row.names = FALSE)
print(break_table)
rm(all_vals)
gc(verbose = FALSE)

## =========================
## CLASSIFY AND SUM AREA (km²)
## =========================

rcl <- cbind(breaks[-length(breaks)], breaks[-1L], seq_len(n_classes))
colnames(rcl) <- c("from", "to", "class")
area_results <- data.frame(suitability_class = category_labels,
                           stringsAsFactors = FALSE)

for (i in seq_len(nrow(model_files))) {
  species <- model_files$species[i]
  scenario <- model_files$scenario[i]
  cat("Classifying ", species, " / ", scenario, "\n", sep = "")
  proj <- projected_rasters[[i]]

  ## Ignore values outside cloglog [0,1], retaining NA coverage.
  valid_proj <- terra::ifel(proj >= 0 & proj <= 1, proj, NA)
  classified_file <- file.path(out_dir,
                                paste0(file_stubs[i], "_jenks_4class.tif"))
  temp_class_file <- tempfile(pattern = "jenks_classes_", fileext = ".tif")
  r_class <- terra::classify(
    valid_proj, rcl = rcl, include.lowest = TRUE, right = TRUE,
    filename = if (save_classified_geotiffs) classified_file else temp_class_file,
    overwrite = TRUE, wopt = list(datatype = "INT1U", gdal = "COMPRESS=LZW")
  )

  pixel_area_km2 <- prod(terra::res(r_class)) / 1000000
  ## The chosen target projection has meter units, so this is km².
  f <- as.data.frame(terra::freq(r_class))
  counts <- rep(0, n_classes)
  if (nrow(f)) {
    if (!all(c("value", "count") %in% names(f))) {
      stop("Unexpected terra::freq() fields: ", paste(names(f), collapse = ", "))
    }
    cls <- as.integer(as.character(f$value))
    keep <- !is.na(cls) & cls %in% seq_len(n_classes)
    counts[cls[keep]] <- as.numeric(f$count[keep])
  }
  area_results[[paste(species, scenario, sep = " | ")]] <-
    counts * pixel_area_km2
  rm(valid_proj, r_class, f, counts)
}

write.csv(area_results, file.path(out_dir, "suitability_area_results_raw.csv"),
          row.names = FALSE)
print(area_results)

## =========================
## GENERATE LATEX TABLE
## =========================

## The configured species names contain no TeX-special characters.
fmt <- function(x) formatC(x, format = "f", digits = 2, big.mark = "")

latex_species <- paste0("\\textbf{\\textit{", species_names, "}}")
header_1 <- paste0(
  " & ",
  paste(paste0("\\multicolumn{2}{c|}{", latex_species, "}"), collapse = " & "),
  " \\\\")
header_2 <- paste0(
  "\\textbf{Suitability Class} & ",
  paste(rep(c("\\textbf{Climate}",
              "\\textbf{Climate + SPECTRE}"),
            times = length(species_names)), collapse = " & "),
  " \\\\")

latex_rows <- vapply(seq_len(n_classes), function(j) {
  row_values <- category_labels[j]
  for (sp in species_names) {
    row_values <- c(row_values,
                    fmt(area_results[[paste(sp, "climate", sep = " | ")]][j]),
                    fmt(area_results[[paste(sp, "all", sep = " | ")]][j]))
  }
  paste0(paste(row_values, collapse = " & "), " \\\\")
}, character(1))

colspec <- paste0("|l|", paste(rep("cc|", length(species_names)), collapse = ""))
latex_lines <- c(
  "\\documentclass[border=6pt]{standalone}",
  "\\usepackage[T1]{fontenc}",
  "\\usepackage{array}",
  "\\usepackage{graphicx}",
  "\\begin{document}",
  paste0("\\begin{tabular}{", colspec, "}"),
  "\\hline",
  header_1,
  "\\hline",
  header_2,
  "\\hline",
  latex_rows,
  "\\hline",
  "\\end{tabular}",
  "\\end{document}"
)
tex_file <- file.path(out_dir, "suitability_area_table.tex")
pdf_file <- file.path(out_dir, "suitability_area_table.pdf")
png_file <- file.path(out_dir, "suitability_area_table.png")
tif_file <- file.path(out_dir, "suitability_area_table.tif")
writeLines(latex_lines, tex_file, useBytes = TRUE)

## =========================
## COMPILE PDF AND 600-DPI PNG
## =========================

if (!nzchar(Sys.which("pdflatex"))) {
  stop("LaTeX saved to: ", tex_file,
       ". Install pdflatex (Ubuntu: sudo apt install texlive-latex-extra).")
}

compile_pdf <- function() {
  oldwd <- getwd()
  on.exit(setwd(oldwd), add = TRUE)
  setwd(out_dir)
  log <- suppressWarnings(system2(
    "pdflatex",
    args = c("-interaction=nonstopmode", "-halt-on-error",
             "suitability_area_table.tex"),
    stdout = TRUE, stderr = TRUE
  ))
  status <- attr(log, "status")
  if (!is.null(status) && status != 0L || !file.exists("suitability_area_table.pdf")) {
    stop("pdflatex failed. Review ", file.path(out_dir,
         "suitability_area_table.log"), "\n", paste(tail(log, 25L), collapse = "\n"))
  }
}
compile_pdf()

## First try pdftoppm, which avoids PDF-read security policies in
## some ImageMagick installations. If unavailable, use R magick.
if (nzchar(Sys.which("pdftoppm"))) {
  log <- suppressWarnings(system2(
    "pdftoppm",
    args = c("-f", "1", "-singlefile", "-r", as.character(image_dpi),
             "-png", shQuote(normalizePath(pdf_file)),
             shQuote(file.path(out_dir, "suitability_area_table"))),
    stdout = TRUE, stderr = TRUE
  ))
  status <- attr(log, "status")
  if ((!is.null(status) && status != 0L) || !file.exists(png_file)) {
    stop("pdftoppm failed:\n", paste(tail(log, 25L), collapse = "\n"))
  }
} else if (requireNamespace("magick", quietly = TRUE)) {
  im <- magick::image_read_pdf(pdf_file, density = image_dpi)
  im <- magick::image_background(im, "white", flatten = TRUE)
  magick::image_write(im, path = png_file, format = "png",
                      density = paste0(image_dpi, "x", image_dpi))
} else {
  stop("PDF and TeX created. To make PNG, install Ubuntu 'poppler-utils' ",
       "(provides pdftoppm) or the R package 'magick'.")
}

if (isTRUE(make_tiff)) {
  if (requireNamespace("magick", quietly = TRUE)) {
    im <- magick::image_read(png_file)
    magick::image_write(im, path = tif_file, format = "tiff",
                        density = paste0(image_dpi, "x", image_dpi),
                        compression = "lzw")
  } else {
    warning("Optional TIFF skipped: install.packages('magick') to enable it.")
  }
}

cat("\nDone. Outputs in: ", normalizePath(out_dir), "\n", sep = "")
cat("  shared_jenks_breaks.csv\n  suitability_area_results_raw.csv\n")
cat("  suitability_area_table.tex\n  suitability_area_table.pdf\n")
cat("  suitability_area_table.png (", image_dpi, " dpi)\n", sep = "")
if (file.exists(tif_file)) cat("  suitability_area_table.tif (", image_dpi, " dpi)\n", sep = "")
cat("  *_jenks_4class.tif (classified georeferenced rasters)\n")

## Save a publication-ready caption; it documents that the lowest Jenks
## class is RELATIVE and does not imply ecological absence. This is a
## formatting change only: numerical class breaks and area computations
## above are not changed.
writeLines(
  "Table 3. Geographic area (km²) assigned to four classes of relative predicted environmental suitability for each NTM species and modeling scenario. Classes were defined using one shared set of Jenks natural breaks calculated from the pooled full-model suitability surfaces. 'Lowest suitability' refers to the lowest relative predicted values, not confirmed absence or a biologically validated unsuitability threshold.",
  file.path(out_dir, "Table_3_publication_caption.txt")
)
