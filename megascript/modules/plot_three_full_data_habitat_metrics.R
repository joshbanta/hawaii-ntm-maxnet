# ============================================================
# THREE POTENTIAL-RANGE-SIZE FIGURES FROM THE CURRENT MAXNET WORKFLOW
#
# Put this script inside your existing folder: "raster medians"
# Set that folder as the R working directory and run:
#     source("plot_three_range_size_metrics_from_maxent.R")
#
# Reads eight EXISTING Maxent model results directly:
#   maxent models/hawaii to hawaii/with replication/
#     running maxent using r <species> [climate only]/
#       JavaFree_maxnet/results/maxent_final_model/full_data_range_size_metrics.csv
#
# Figure 1: Median habitat suitability from final full-data model
# Figure 2: Full-data potentially suitable area (km2),
#           10th-percentile training-presence suitability threshold
# Figure 3: Full-data potentially suitable area (km2),
#           training maximum sensitivity + specificity threshold (TSS)
#
# IMPORTANT: These are measurements from the FULL-DATA model's
# prediction raster and full-data training thresholds. No CV means are used.
#
# Axis box endpoints coincide exactly with the first and last y-axis tick.
# Y-axis titles use line = 4 and a compact 6-line left margin.
# Each figure is written as 600-dpi TIFF, 600-dpi PNG and vector PDF.
# Output CSVs document source paths, means, standard deviations, and
# fold counts. Only base R is required.
# ============================================================

## =========================
## USER SETTINGS
## =========================

input_folder <- getwd()
output_folder <- file.path(input_folder, "raster_medians_outputs")

# Usually leave NULL: script locates the sibling "maxent models" folder.
# If analyses have been moved, set this to the directory containing all
# eight "running maxent using r ..." directories.
maxent_runs_root_override <- NULL

# Keep the original dimensions, colors, symbols, axis style, and species order.
figure_width_in <- 7
figure_height_in <- 5
figure_dpi <- 600

species_order <- c(
  "M. chelonae",
  "M. abscessus",
  "M. chimaera",
  "M. gordonae"
)

species_colors <- c(
  "M. chelonae" = "black",
  "M. abscessus" = "red",
  "M. chimaera" = "orange",
  "M. gordonae" = "blue"
)

species_symbols <- c(
  "M. chelonae" = 17,
  "M. abscessus" = 16,
  "M. chimaera" = 18,
  "M. gordonae" = 15
)

# Species labels normally align exactly with their Climate + SPECTRE points.
# Move only labels that would collide vertically; no manual offsets.
label_cex <- 1.1
label_font <- 3
label_gap_multiplier <- 1.20  # spacing relative to printed label height

## =========================
## FIND THE EIGHT MODEL DIRECTORIES
## =========================

locate_model_root <- function(working_directory, override = NULL) {
  if (!is.null(override)) {
    if (!dir.exists(override)) stop("The specified model root does not exist: ", override)
    root <- normalizePath(override, winslash = "/", mustWork = TRUE)
    if (!any(grepl("^running maxent using r ",
                   list.dirs(root, recursive = FALSE, full.names = FALSE),
                   ignore.case = TRUE)))
      stop("The model root override does not contain 'running maxent using r ...' directories: ", root)
    return(root)
  }

  wd <- normalizePath(working_directory, winslash = "/", mustWork = TRUE)
  ancestors <- wd
  for (i in seq_len(12L)) {
    parent <- dirname(tail(ancestors, 1L))
    if (identical(parent, tail(ancestors, 1L))) break
    ancestors <- c(ancestors, parent)
  }

  candidates <- unique(unlist(lapply(ancestors, function(a) c(
    file.path(a, "maxent models", "hawaii to hawaii", "with replication"),
    file.path(a, "hawaii to hawaii", "with replication"),
    file.path(a, "with replication"),
    a
  )), use.names = FALSE))

  for (candidate in candidates) {
    if (!dir.exists(candidate)) next
    children <- list.dirs(candidate, recursive = FALSE, full.names = FALSE)
    if (any(grepl("^running maxent using r ", children, ignore.case = TRUE)))
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
  }

  stop("Cannot locate model runs from working directory: ", wd,
       "\nExpected sibling folder: ../maxent models/hawaii to hawaii/with replication/",
       "\nIf your directories have moved, set maxent_runs_root_override above.")
}

# Accept both actual folder spellings: "chelonae" / "cheloneae",
# "gordonae" / "gordoneae". Do NOT select a different scenario as fallback.
find_model_directory <- function(root, species_epithet, scenario) {
  spellings <- switch(species_epithet,
    chelonae = c("chelonae", "cheloneae"),
    gordonae = c("gordonae", "gordoneae"),
    abscessus = "abscessus",
    chimaera = "chimaera",
    stop("Unrecognized species epithet: ", species_epithet)
  )
  suffix <- if (identical(scenario, "climate")) " climate only" else ""
  candidate_dirs <- file.path(root,
    paste0("running maxent using r ", spellings, suffix))
  found <- candidate_dirs[dir.exists(candidate_dirs)]
  if (length(found) != 1L)
    stop("Expected exactly one model run for ", species_epithet, " / ", scenario,
         "; found ", length(found), ".\nTried:\n",
         paste(candidate_dirs, collapse = "\n"))
  normalizePath(found, winslash = "/", mustWork = TRUE)
}

metric_columns <- c(
  "median_habitat_suitability",
  "suitable_area_10pct_km2",
  "suitable_area_max_sens_spec_km2"
)

metric_file_stubs <- c(
  median_habitat_suitability = "range_size_median_habitat_suitability",
  suitable_area_10pct_km2 = "range_size_10pct_training_presence_km2",
  suitable_area_max_sens_spec_km2 = "range_size_max_sens_spec_km2"
)

## =========================
## READ FULL-DATA MODEL VALUES (instead of spatial-fold means)
## =========================

read_model_metrics <- function(species, scenario, root) {
  epithet <- sub("^M\\. ", "", species)
  run_dir <- find_model_directory(root, epithet, scenario)
  input_file <- file.path(run_dir, "JavaFree_maxnet", "results",
                          "maxent_final_model", "full_data_range_size_metrics.csv")
  if (!file.exists(input_file))
    stop("Full-data metric CSV not found: ", input_file,
         "\nRun modules/fit_full_data_univariate_and_area.R for this model first.")
  x <- utils::read.csv(input_file, check.names = FALSE,
                       stringsAsFactors = FALSE)
  missing <- setdiff(metric_columns, names(x))
  if (nrow(x) != 1L || length(missing))
    stop("Expected one full-data metric row containing ",
         paste(metric_columns, collapse=", "), " in: ", input_file,
         if (length(missing)) paste("; missing:",paste(missing,collapse=", ")) else "")
  out <- data.frame(species = species, scenario = scenario,
                    source_file = normalizePath(input_file,
                                                winslash = "/", mustWork = TRUE),
                    stringsAsFactors = FALSE)
  for (metric in metric_columns) {
    value <- suppressWarnings(as.numeric(x[[metric]][1L]))
    if (!is.finite(value)) stop("Nonfinite metric '",metric,"' in ", input_file)
    out[[metric]] <- value
    # One final full-data model, so fold SD and fold count do not apply.
    out[[paste0(metric, "_sd")]] <- NA_real_
    out[[paste0(metric, "_n_folds")]] <- NA_integer_
  }
  out
}

root <- locate_model_root(input_folder, maxent_runs_root_override)
message("Reading full-data model metrics from: ", root)
records <- lapply(species_order, function(species) {
  lapply(c("climate", "all"), function(scenario)
    read_model_metrics(species, scenario, root))
})
model_metrics <- do.call(rbind, unlist(records, recursive = FALSE))
rownames(model_metrics) <- NULL

## =========================
## WRITE ALL OUTPUTS TO THIS SCRIPT'S FOLDER
## =========================

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
output_folder <- normalizePath(output_folder, winslash = "/", mustWork = TRUE)

utils::write.csv(model_metrics,
  file.path(output_folder, "range_size_metrics_by_model.csv"),
  row.names = FALSE)
utils::write.csv(model_metrics[c("species", "scenario", "source_file")],
  file.path(output_folder, "input_sources.csv"),
  row.names = FALSE)

long_metrics <- do.call(rbind, lapply(metric_columns, function(metric) {
  data.frame(species = model_metrics$species,
             scenario = model_metrics$scenario,
             metric = metric,
             mean = model_metrics[[metric]],
             sd = model_metrics[[paste0(metric, "_sd")]],
             n_folds = model_metrics[[paste0(metric, "_n_folds")]],
             stringsAsFactors = FALSE)
}))
utils::write.csv(long_metrics,
  file.path(output_folder, "range_size_metrics_long.csv"),
  row.names = FALSE)

## =========================
## CREATE ORIGINAL-STYLE COMPARISON FIGURES
## =========================

metric_axis_label <- function(metric) {
  switch(metric,
    median_habitat_suitability =
      "Median Habitat Suitability",
    suitable_area_10pct_km2 =
      "Potentially Suitable Habitat Area (km\u00b2)",
    suitable_area_max_sens_spec_km2 =
      "Potentially Suitable Habitat Area (km\u00b2)",
    stop("Unknown range metric: ", metric)
  )
}

# Calculate Y TICKS FIRST. The plotting region then uses exactly
# range(ticks), with yaxs = "i" so R does not add extra 4% space.
# Consequently, the lower-left corner meets the LOWEST y tick,
# and the upper-left corner meets the HIGHEST y tick.
make_y_axis <- function(metric, values) {
  v <- as.numeric(values)
  v <- v[is.finite(v)]
  if (!length(v)) stop("No finite plotting values for ", metric)

  if (identical(metric, "median_habitat_suitability") && max(v) <= 0.4) {
    # Match the original 0–0.4 scale while ensuring the top tick = box top.
    ticks <- seq(0, 0.4, by = 0.1)
  } else {
    span <- diff(range(v))
    padding <- if (span > 0) 0.08 * span else max(abs(v[1]) * 0.1, 1)
    bottom_target <- if (identical(metric, "median_habitat_suitability"))
      0 else max(0, min(v) - padding)
    top_target <- max(v) + padding
    ticks <- pretty(c(bottom_target, top_target), n = 5)
    ticks <- ticks[is.finite(ticks) & ticks >= 0]

    # pretty() normally encloses the target interval; enforce that all
    # observations still fit if a numerical corner case is encountered.
    step <- if (length(ticks) >= 2L) median(diff(ticks)) else
      max(abs(top_target - bottom_target) / 5, 0.1)
    while (min(ticks) > min(v)) {
      candidate <- min(ticks) - step
      ticks <- sort(unique(c(if (candidate >= 0) candidate else 0, ticks)))
    }
    while (max(ticks) < max(v)) ticks <- c(ticks, max(ticks) + step)
    if (identical(metric, "median_habitat_suitability"))
      ticks <- sort(unique(c(0, ticks)))
  }

  ticks <- sort(unique(ticks))
  list(ticks = ticks, limits = c(min(ticks), max(ticks)))
}

# Place each species name directly across from its Climate + SPECTRE point.
# Only overlapping labels are moved, with the smallest collective adjustment
# (least-squares isotonic regression with a minimum vertical separation).
# Unlike a manual label-offset scheme, labels that are already sufficiently
# separated remain at EXACTLY the height of their points.
place_label_y <- function(point_y, ylim, labels,
                          cex = label_cex,
                          font = label_font,
                          gap_multiplier = label_gap_multiplier) {
  stopifnot(length(point_y) == length(labels),
            all(is.finite(point_y)))
  n <- length(point_y)
  if (n < 2L) return(point_y)

  # Measure the actual text on the active PDF/PNG/TIFF graphics device.
  # 'user' units make collision avoidance adapt to each metric's y-axis.
  label_height <- max(graphics::strheight(
    labels, units = "user", cex = cex, font = font
  ))
  minimum_gap <- gap_multiplier * label_height

  # Keep text completely within the vertical plotting region.
  lower <- ylim[1L] + label_height * 0.55
  upper <- ylim[2L] - label_height * 0.55
  if ((n - 1L) * minimum_gap > upper - lower)
    stop("Insufficient vertical plot height to separate the species labels.")

  ord <- order(point_y)
  sorted_y <- point_y[ord]
  index <- seq_len(n) - 1L

  # Constrained least-squares solution for successive label centers at
  # least 'minimum_gap' apart. This keeps isolated labels unchanged.
  adjusted <- stats::isoreg(sorted_y - index * minimum_gap)$yf +
    index * minimum_gap

  # Only when needed, move out-of-bounds groups back inside the box while
  # retaining at least the minimum gap. Ordinary points are unchanged.
  if (adjusted[1L] < lower) {
    adjusted[1L] <- lower
    for (i in seq.int(2L, n))
      adjusted[i] <- max(adjusted[i], adjusted[i - 1L] + minimum_gap)
  }
  if (adjusted[n] > upper) {
    adjusted[n] <- upper
    for (i in seq.int(n - 1L, 1L, by = -1L))
      adjusted[i] <- min(adjusted[i], adjusted[i + 1L] - minimum_gap)
  }

  if (adjusted[1L] < lower - 1e-8 * diff(ylim) ||
      adjusted[n] > upper + 1e-8 * diff(ylim))
    stop("Unable to place labels within plotting bounds.")

  output <- numeric(n)
  output[ord] <- adjusted
  names(output) <- labels
  output
}

draw_one_range_graph <- function(metric) {
  values <- model_metrics[[metric]]
  axis_spec <- make_y_axis(metric, values)
  y_ticks <- axis_spec$ticks
  ylim <- axis_spec$limits

  # Compact left margin and title at line 4, as requested.
  par(mar = c(5.5, 6.0, 1.5, 1.5),
      mgp = c(3.0, 1.1, 0),
      xpd = FALSE, las = 1,
      font.lab = 2, font.axis = 2,
      cex.lab = 1.35, cex.axis = 1.15, lwd = 2,
      yaxs = "i", xaxs = "i", lend = "butt")

  # Using the EXACT tick endpoints as ylim ensures the bottom and top
  # edges of box() intersect the first and last y-axis tick marks.
  plot(NA, xlim = c(0.7, 2.85), ylim = ylim,
       xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n")
  box(lwd = 2)

  axis(1, at = c(1, 2),
       labels = c("Climate", "Climate + Spectre"),
       font = 2, lwd = 2, lwd.ticks = 2)

  ylabels <- format(y_ticks, scientific = FALSE,
                    trim = TRUE, big.mark = "")
  axis(2, at = y_ticks, labels = ylabels,
       font = 2, lwd = 2, lwd.ticks = 2)
  title(ylab = metric_axis_label(metric), line = 4,
        cex.lab = 1.35, font.lab = 2)

  ends <- vapply(species_order, function(sp) {
    z <- model_metrics[model_metrics$species == sp &
                       model_metrics$scenario == "all", metric, drop = TRUE]
    if (length(z) != 1L) stop("Missing all-predictor mean for ", sp)
    as.numeric(z)
  }, numeric(1))

  # Default label position = EXACT height of each corresponding
  # Climate + SPECTRE point. Shift only labels that would overlap.
  label_y <- place_label_y(ends, ylim, labels = species_order)

  # Permit species labels to extend rightwards within the existing margin.
  for (i in seq_along(species_order)) {
    sp <- species_order[i]
    sub <- model_metrics[model_metrics$species == sp, , drop = FALSE]
    sub <- sub[match(c("climate", "all"), sub$scenario), , drop = FALSE]
    y <- as.numeric(sub[[metric]])
    if (length(y) != 2L || any(!is.finite(y)))
      stop("Two finite means required for ", sp, " in ", metric)
    lines(c(1, 2), y, col = species_colors[[sp]], lwd = 3)
    points(c(1, 2), y, col = species_colors[[sp]],
           pch = species_symbols[[sp]], cex = 2)
    text(x = 2.10, y = label_y[i], labels = sp,
         col = species_colors[[sp]], pos = 4,
         cex = label_cex, font = label_font, xpd = NA)
  }
}

for (metric in metric_columns) {
  stub <- file.path(output_folder, metric_file_stubs[[metric]])

  grDevices::tiff(paste0(stub, ".tif"),
    width = figure_width_in, height = figure_height_in,
    units = "in", res = figure_dpi, compression = "lzw")
  tryCatch(draw_one_range_graph(metric), finally = grDevices::dev.off())

  grDevices::png(paste0(stub, ".png"),
    width = figure_width_in, height = figure_height_in,
    units = "in", res = figure_dpi)
  tryCatch(draw_one_range_graph(metric), finally = grDevices::dev.off())

  grDevices::pdf(paste0(stub, ".pdf"),
    width = figure_width_in, height = figure_height_in,
    onefile = FALSE)
  tryCatch(draw_one_range_graph(metric), finally = grDevices::dev.off())
  message("Created: ", basename(stub), " (.tif, .png, .pdf)")
}

message("DONE. All outputs are in: ", output_folder)
print(model_metrics[, c("species", "scenario", metric_columns), drop = FALSE])
