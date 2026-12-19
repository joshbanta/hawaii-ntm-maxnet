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

selected_scenario <- "climate"

## =========================
## USER SETTINGS
## =========================
input_folder <- new_output_dir("test_gain_table_outputs")
out_csv <- "compiled_maxent_test_gain_table.csv"
digits_to_show <- 4L
make_figures <- TRUE       # FALSE: generate CSV and .tex without PDF/TIFF
max_variables_per_table <- 6L  # Repeat Species + Full Model in every table

## =========================
## VARIABLE NAME LOOKUP TABLES (your original labels)
## =========================
bioclim_names <- c(
  bio1 = "Annual Mean Temp.",
  bio2 = "Mean Diurnal Range",
  bio3 = "Isothermality",
  bio4 = "Temp. Seasonality",
  bio5 = "Max Temp. Of Warmest Month",
  bio6 = "Min Temp. Of Coldest Month",
  bio7 = "Temp. Annual Range",
  bio8 = "Mean Temp. Of Wettest Quarter",
  bio9 = "Mean Temp. Of Driest Quarter",
  bio10 = "Mean Temp. Of Warmest Quarter",
  bio11 = "Mean Temp. Of Coldest Quarter",
  bio12 = "Annual Precip.",
  bio13 = "Precip. Of Wettest Month",
  bio14 = "Precip. Of Driest Month",
  bio15 = "Precip. Seasonality",
  bio16 = "Precip. Of Wettest Quarter",
  bio17 = "Precip. Of Driest Quarter",
  bio18 = "Precip. Of Warmest Quarter",
  bio19 = "Precip. Of Coldest Quarter"
)

soilgrids_names <- c(
  soilgrids_bdod = "Bulk Density",
  soilgrids_cec = "Cation Exchange Capacity",
  soilgrids_cfvo = "Coarse Fragments",
  soilgrids_clay = "Clay Content",
  soilgrids_nitrogen = "Total Nitrogen",
  soilgrids_ocd = "Organic Carbon Density",
  soilgrids_ocs = "Organic Carbon Stocks",
  soilgrids_phh2o = "Soil pH",
  soilgrids_sand = "Sand Content",
  soilgrids_silt = "Silt Content",
  soilgrids_soc = "Soil Organic Carbon"
)

spectre_names <- c(
  spectre_layer_1_matched = "Mining Area",
  spectre_layer_2_matched = "Hazard Potential",
  spectre_layer_3_matched = "Human Population Density",
  spectre_layer_4_matched = "Built Area",
  spectre_layer_5_matched = "Road Density",
  spectre_layer_6_matched = "Human Footprint",
  spectre_layer_7_matched = "Impact Area",
  spectre_layer_8_matched = "Modified Area",
  spectre_layer_9_matched = "Human Biomes",
  spectre_layer_10_matched = "Fire Occurrence",
  spectre_layer_11_matched = "Crop Percentage",
  spectre_layer_12_matched = "Crop Percentage",
  spectre_layer_13_matched = "Livestock Biomass",
  spectre_layer_14_matched = "Forest Loss",
  spectre_layer_15_matched = "Forest Trend",
  spectre_layer_16_matched = "NPP Carbon",
  spectre_layer_17_matched = "NPP Carbon Percentage",
  spectre_layer_18_matched = "Nighttime Lights",
  spectre_layer_19_matched = "Fertilizer Application",
  spectre_layer_20_matched = "Temperature Trend",
  spectre_layer_21_matched = "Temperature Trend Significance",
  spectre_layer_22_matched = "Climate Extremes",
  spectre_layer_23_matched = "Climate Velocity",
  spectre_layer_24_matched = "Aridity Trend"
)

all_variable_names <- c(bioclim_names, soilgrids_names, spectre_names)

## =========================
## DISCOVER INPUT FILES
## =========================
if (!dir.exists(input_folder)) stop("Input directory does not exist: ", input_folder)

runs <- find_maxent_runs()
runs <- runs[runs$scenario == selected_scenario, , drop = FALSE]
input_files <- vapply(runs$results_dir, find_run_source,
                      character(1),
                      relative_path = "publication_outputs/jackknife_summary.csv",
                      description = "jackknife test gain summary")
epithets <- runs$species
write.csv(data.frame(species = paste0("M. ", epithets),
                     scenario = runs$scenario, source_file = input_files),
          file.path(input_folder, "input_sources.csv"), row.names = FALSE)

## =========================
## READ EXPLICIT FOLD MEANS
## =========================
extract_summary_file <- function(path) {
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  need <- c("variant", "variable", "metric", "mean", "n_folds")
  if (!all(need %in% names(x))) stop(
    "Missing columns in ", basename(path), ": ",
    paste(setdiff(need, names(x)), collapse = ", "),
    ". Use the NEW workflow's jackknife_summary.csv."
  )
  x <- x[!is.na(x$metric) & x$metric == "test_gain", , drop = FALSE]
  all_rows <- x[!is.na(x$variant) & x$variant == "all" &
                  !is.na(x$variable) & x$variable == "(all)", , drop = FALSE]
  if (nrow(all_rows) != 1L)
    stop("Expected exactly one full-model test_gain mean in ", basename(path))
  if (!is.finite(suppressWarnings(as.numeric(all_rows$mean[1]))))
    stop("Full-model test gain is not finite in ", basename(path))
  only <- x[!is.na(x$variant) & x$variant == "only", , drop = FALSE]
  if (!nrow(only)) stop("No variable-only test_gain rows in ", basename(path))
  if (anyNA(only$variable) || anyDuplicated(only$variable))
    stop("Missing/duplicate variable-only names in ", basename(path))
  means <- suppressWarnings(as.numeric(only$mean))
  n <- suppressWarnings(as.integer(only$n_folds))
  if (any(!is.finite(means))) warning(
    "Some variable-only test gains are not estimable in ", basename(path),
    "; these are retained as NA (not replaced with zero).", call. = FALSE)
  if (any(n < as.integer(all_rows$n_folds[1]), na.rm = TRUE)) warning(
    "Some variable-only test gains use fewer evaluable folds than the full model in ",
    basename(path), ". Consult jackknife_summary.csv n_folds.", call. = FALSE)
  names(means) <- as.character(only$variable)
  list(full = as.numeric(all_rows$mean[1]), only = means)
}

# Always read the current workflow's publication jackknife summary CSV.
# Input file discovery above passes the EXACT file path:
#   <run>/JavaFree_maxnet/results/publication_outputs/jackknife_summary.csv
# The old filename-based dispatch required a leading space before
# 'jackknife_summary.csv', so it misidentified the real unprefixed filename.
# There is no need for a legacy wide-table fallback.
items <- lapply(input_files, extract_summary_file)
names(items) <- epithets

## =========================
## BUILD UNION OF VARIABLES ACROSS SPECIES
## =========================
# Don't infer variable columns from the first species: one analysis might be
# climate-only while another contains climate + SPECTRE + soil variables.
all_vars <- unique(unlist(lapply(items, function(z) names(z$only)),
                          use.names = FALSE))
if (!length(all_vars)) stop("No variable-only test-gain values found.")

# Retain the order of the original lookup tables; append unknown variables.
known <- all_vars[all_vars %in% names(all_variable_names)]
known <- names(all_variable_names)[names(all_variable_names) %in% known]
unknown <- sort(setdiff(all_vars, known))
all_vars <- c(known, unknown)

make_publication_name <- function(x) {
  if (x %in% names(all_variable_names)) return(unname(all_variable_names[[x]]))
  x <- gsub("[_.]", " ", x)
  tools::toTitleCase(x)
}
publication_names <- vapply(all_vars, make_publication_name, character(1))

# Your lookup intentionally repeats some descriptions (e.g. Crop Percentage
# for SPECTRE 11 and 12). Distinguish these in the CSV/table so data aren't
# silently overwritten by duplicate column headings.
duplicated_labels <- duplicated(publication_names) |
                     duplicated(publication_names, fromLast = TRUE)
if (any(duplicated_labels)) {
  for (i in which(duplicated_labels)) {
    id <- if (grepl("^spectre_layer_[0-9]+_matched$", all_vars[i]))
      paste0("SPECTRE ", sub("^spectre_layer_([0-9]+)_matched$", "\\1", all_vars[i]))
    else all_vars[i]
    publication_names[i] <- paste0(publication_names[i], " (", id, ")")
  }
}
if (anyDuplicated(publication_names)) stop("Publication names still duplicate; review lookup tables")

compiled_table <- data.frame(
  Species = paste0("M. ", names(items)),
  `Full Model` = vapply(items, function(z) z$full, numeric(1)),
  stringsAsFactors = FALSE, check.names = FALSE
)
for (i in seq_along(all_vars)) {
  variable <- all_vars[i]
  compiled_table[[paste0("Only ", publication_names[i])]] <- vapply(items, function(z) {
    if (!variable %in% names(z$only)) return(NA_real_)
    as.numeric(z$only[[variable]])
  }, numeric(1))
}
for (j in seq.int(2L, ncol(compiled_table))) {
  compiled_table[[j]] <- round(compiled_table[[j]], digits_to_show)
}
write.csv(compiled_table, file.path(input_folder, out_csv),
          row.names = FALSE, na = "")

## =========================
## LaTeX GENERATION: retain original standalone / makecell style
## =========================
latex_escape <- function(x) {
  x <- gsub("&", "\\\\&", x, fixed = TRUE)
  x <- gsub("%", "\\\\%", x, fixed = TRUE)
  x <- gsub("_", "\\\\_", x, fixed = TRUE)
  x <- gsub("#", "\\\\#", x, fixed = TRUE)
  x <- gsub("$", "\\\\$", x, fixed = TRUE)
  x
}
make_cell <- function(x) {
  words <- strsplit(x, " +")[[1]]
  paste0("\\makecell[c]{",
         paste0("\\textbf{", latex_escape(words), "}", collapse = "\\\\"),
         "}")
}
make_species <- function(x) paste0("\\textit{", latex_escape(x), "}")
make_rows <- function(dat) {
  result <- character(nrow(dat))
  for (i in seq_len(nrow(dat))) {
    vals <- vapply(dat[i, -1, drop = FALSE], function(z) {
      if (is.na(z[1]) || !is.finite(as.numeric(z[1]))) return("--")
      sprintf(paste0("%.", digits_to_show, "f"), as.numeric(z[1]))
    }, character(1))
    result[i] <- paste0(paste(c(make_species(dat$Species[i]), vals),
                              collapse = " & "), " \\\\")
  }
  result
}

make_one_table <- function(dat, file_stub) {
  tex_file <- file.path(input_folder, paste0(file_stub, ".tex"))
  pdf_file <- file.path(input_folder, paste0(file_stub, ".pdf"))
  tif_file <- file.path(input_folder, paste0(file_stub, ".tif"))
  header <- paste(c("\\textbf{Species}",
                    vapply(colnames(dat)[-1], make_cell, character(1))),
                  collapse = " & ")
  column_def <- paste0(
    ">{\\raggedright\\arraybackslash}m{2.0cm}",
    paste(rep(">{\\centering\\arraybackslash}m{1.75cm}", ncol(dat) - 1L),
          collapse = "")
  )
  tex_doc <- c(
    "\\documentclass[border=3pt]{standalone}",
    "\\usepackage{booktabs}",
    "\\usepackage{makecell}",
    "\\usepackage{array}",
    "\\usepackage{graphicx}",
    "\\renewcommand{\\arraystretch}{1.35}",
    "\\begin{document}",
    "\\small",
    paste0("\\begin{tabular}{", column_def, "}"),
    "\\toprule",
    paste0(header, " \\\\"),
    "\\midrule",
    make_rows(dat),
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{document}"
  )
  writeLines(tex_doc, tex_file)
  cat("Wrote: ", basename(tex_file), "\n", sep = "")
  if (!isTRUE(make_figures)) return(invisible(tex_file))
  if (!requireNamespace("tinytex", quietly = TRUE)) stop(
    "Install R package 'tinytex' (and a LaTeX distribution) to render figures. ",
    "The CSV and TeX source have already been saved."
  )
  if (!requireNamespace("magick", quietly = TRUE)) stop(
    "Install R package 'magick' (and ImageMagick/Ghostscript) to render figures. ",
    "The CSV and TeX source have already been saved."
  )
  # Work in the desired output folder so LaTeX finds its standalone source.
  previous_wd <- getwd()
  on.exit(setwd(previous_wd), add = TRUE)
  setwd(input_folder)
  tinytex::latexmk(basename(tex_file))
  if (!file.exists(pdf_file)) stop("LaTeX did not create ", pdf_file)
  png_file <- file.path(input_folder, paste0(file_stub, ".png"))
  if (nzchar(Sys.which("pdftoppm"))) {
    cmd <- suppressWarnings(system2("pdftoppm",
      args = c("-f", "1", "-singlefile", "-r", "600", "-png",
               shQuote(pdf_file), shQuote(file.path(input_folder, file_stub))),
      stdout = TRUE, stderr = TRUE))
    if ((!is.null(attr(cmd, "status")) && attr(cmd, "status") != 0L) ||
        !file.exists(png_file)) stop("pdftoppm failed: ", paste(tail(cmd, 10), collapse = "\n"))
    img <- magick::image_read(png_file)
  } else {
    img <- magick::image_read_pdf(pdf_file, density = 600)
  }
  img <- magick::image_background(img, color = "white", flatten = TRUE)
  magick::image_write(img, png_file, format = "png", density = "600x600")
  magick::image_write(img, tif_file, format = "tiff", density = "600x600")
  cat("Wrote: ", basename(pdf_file), ", ", basename(tif_file), "\n", sep = "")
  invisible(c(tex_file, pdf_file, tif_file))
}

## =========================
## PRODUCE TABLES, SIX PREDICTORS IN EACH
## =========================
if (length(max_variables_per_table) != 1L ||
    is.na(max_variables_per_table) ||
    !is.finite(max_variables_per_table) ||
    max_variables_per_table < 1 ||
    max_variables_per_table != as.integer(max_variables_per_table)) {
  stop("max_variables_per_table must be a positive whole number.")
}

variable_cols <- grep("^Only ", colnames(compiled_table), value = TRUE)
if (!length(variable_cols)) stop("No 'Only ...' predictor columns found.")

variable_groups <- split(variable_cols,
  ceiling(seq_along(variable_cols) / as.integer(max_variables_per_table)))

table_files <- character(0)
for (i in seq_along(variable_groups)) {
  dat <- compiled_table[, c("Species", "Full Model", variable_groups[[i]]),
                        drop = FALSE]
  cat("\nMaking table ", i, " of ", length(variable_groups), ": ",
      length(variable_groups[[i]]), " predictor(s)\n", sep = "")
  print(colnames(dat))
  stub <- paste0("test_gain_table_", i)
  make_one_table(dat, stub)
  if (isTRUE(make_figures)) {
    table_files <- c(table_files, file.path(input_folder,
                                          paste0(stub, ".tif")))
  }
}

## =========================
## STACK ALL TABLE TIFFS VERTICALLY AND MAKE COMBINED PDF
## =========================
if (isTRUE(make_figures)) {
  # Every TIFF is rendered from LaTeX at 600 dpi in make_one_table().
  # White-pad the shorter tables on the right so all are aligned on the left.
  imgs <- lapply(table_files, magick::image_read)
  imgs <- lapply(imgs, function(img)
    magick::image_background(img, color = "white", flatten = TRUE))
  image_sizes <- lapply(imgs, magick::image_info)
  max_width <- max(vapply(image_sizes, function(x) x$width[1], numeric(1)))

  padded <- Map(function(img, info) {
    magick::image_extent(
      img,
      geometry = paste0(max_width, "x", info$height[1]),
      gravity = "west",
      color = "white"
    )
  }, imgs, image_sizes)

  combined <- magick::image_append(magick::image_join(padded), stack = TRUE)
  combined_tif <- file.path(input_folder, "test_gain_table_combined.tif")
  combined_png <- file.path(input_folder, "test_gain_table_combined.png")
  combined_pdf <- file.path(input_folder, "test_gain_table_combined.pdf")

  magick::image_write(combined, path = combined_png,
                      format = "png", density = "600x600")
  magick::image_write(combined, path = combined_tif,
                      format = "tiff", density = "600x600")
  cat("Wrote: ", basename(combined_tif), "\n", sep = "")

  # Use R's PDF device rather than image_write(format='pdf'), which on some
  # machines generates blank or incorrectly sized PDF pages. At 600 dpi,
  # divide pixel dimensions by 600 to get physical dimensions in inches.
  info <- magick::image_info(combined)
  pdf_width_in <- info$width[1] / 600
  pdf_height_in <- info$height[1] / 600

  grDevices::pdf(file = combined_pdf,
                 width = pdf_width_in,
                 height = pdf_height_in,
                 onefile = TRUE, paper = "special")
  tryCatch({
    grid::grid.newpage()
    grid::grid.raster(as.raster(combined),
                      width = grid::unit(1, "npc"),
                      height = grid::unit(1, "npc"),
                      interpolate = FALSE)
  }, finally = {
    grDevices::dev.off()
  })
  cat("Wrote: ", basename(combined_pdf), "\n", sep = "")
}

cat("\nDONE\n",
    "Species: ", paste(names(items), collapse = ", "), "\n",
    "Predictors: ", length(all_vars), "\n",
    "Individual tables: ", length(variable_groups), "\n",
    "CSV: ", file.path(input_folder, out_csv), "\n", sep = "")
if (!isTRUE(make_figures))
  cat("PDF and TIFF files skipped because make_figures = FALSE.\n")
print(compiled_table)
