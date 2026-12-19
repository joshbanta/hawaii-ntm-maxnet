# ============================================================================
# FOUR ORIGINAL FULL-DATA UNIVARIATE RESPONSE CURVE FIGURES + ORIGINAL 2 x 2 TILER
# Updated ONLY to read response-curve LINES from the CURRENT FULL-DATA MAXNET
# model CSVs, without copying source files into this working directory.
#
# Source:
#   <model run>/JavaFree_maxnet/results/maxent_final_model/
#       univariate_response_curve_prediction_points.csv
#
# These are full-data separately fitted univariate (predictor-only) response curves,
# NOT CV-fold means or conditional slices of multivariable fits.
# The plotted X/Y axes, labels, ticks, breaks, colors, themes, point-label
# placements, output sizes, and panel assembly below are UNCHANGED from the
# FIVE USER-SUPPLIED ORIGINAL SCRIPTS.
#
# Place script in your response-curves plotting folder and run:
#   source("make_four_full_model_response_curves_and_tile.R")
# ============================================================================

library(ggplot2)
library(dplyr)
library(readr)
library(stringr)
library(magick)

# ============================================================================
# FILE DISCOVERY / OUTPUT SETTINGS -- NEW INPUT ROUTING ONLY
# ============================================================================

# Optional absolute path to the folder CONTAINING the eight
# "running maxent using r ..." folders. Leave NULL for auto-discovery.
maxent_runs_root_override <- NULL

output_dir <- getwd()  # The mega-runner already sets working directory to paper_outputs/response_curves/
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

locate_maxent_runs_root <- function(working_directory = getwd(),
                                     override = maxent_runs_root_override) {
  if (!is.null(override) && nzchar(override)) {
    if (!dir.exists(override)) stop("Run-directory override does not exist: ", override)
    return(normalizePath(override, winslash = "/", mustWork = TRUE))
  }
  current <- normalizePath(working_directory, winslash = "/", mustWork = TRUE)
  ancestors <- current
  repeat {
    parent <- dirname(tail(ancestors, 1L))
    if (identical(parent, tail(ancestors, 1L))) break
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
  stop("Could not locate the model runs from: ", current,
       "\nSet maxent_runs_root_override to the folder containing the model runs.")
}

find_full_model_response_inputs <- function() {
  parent <- locate_maxent_runs_root()
  dirs <- list.dirs(parent, recursive = FALSE, full.names = TRUE)
  dirs <- dirs[grepl("^running maxent using r ", basename(dirs), ignore.case = TRUE)]
  tail_name <- trimws(sub("^running maxent using r ", "", basename(dirs),
                          ignore.case = TRUE))
  # These four plots use the Climate + SPECTRE models, not climate-only runs.
  dirs <- dirs[!grepl(" climate only$", tail_name, ignore.case = TRUE)]
  tail_name <- tail_name[!grepl(" climate only$", tail_name, ignore.case = TRUE)]
  species <- tolower(tail_name)
  species[species == "cheloneae"] <- "chelonae"
  species[species == "gordoneae"] <- "gordonae"
  species[species == "godornae"] <- "gordonae"
  wanted <- c("chelonae", "gordonae", "abscessus", "chimaera")
  keep <- species %in% wanted
  species <- species[keep]
  dirs <- dirs[keep]
  if (anyDuplicated(species)) stop("Found duplicate model directories for: ",
                                   paste(unique(species[duplicated(species)]), collapse = ", "))
  missing <- setdiff(wanted, species)
  if (length(missing)) stop("Missing Climate + SPECTRE model run(s): ",
                            paste(missing, collapse = ", "))
  runs <- data.frame(species = species, run_dir = dirs, stringsAsFactors = FALSE)
  runs <- runs[match(wanted, runs$species), , drop = FALSE]
  runs$response_csv <- file.path(runs$run_dir, "JavaFree_maxnet", "results",
                                  "maxent_final_model", "univariate_response_curve_prediction_points.csv")
  absent <- runs$response_csv[!file.exists(runs$response_csv)]
  if (length(absent)) stop(
    "Missing full-data predictor-only response-curve CSV(s):\n",
    paste(absent, collapse = "\n"),
    "\nThese are written only when the final full-data model was fitted. ",
    "The script will NOT substitute fold-averaged curves.")
  utils::write.csv(runs, file.path(output_dir, "input_sources.csv"), row.names = FALSE)
  runs
}

full_model_sources <- find_full_model_response_inputs()

load_full_model_response_data <- function(predictor, transform_x, species_labels) {
  out <- lapply(seq_len(nrow(full_model_sources)), function(i) {
    row <- full_model_sources[i, , drop = FALSE]
    src <- utils::read.csv(row$response_csv, stringsAsFactors = FALSE,
                           check.names = FALSE)
    required <- c("predictor", "predictor_value", "predicted_cloglog")
    if (!all(required %in% names(src)))
      stop("Unexpected response-curve CSV format: ", row$response_csv,
           "\nExpected: ", paste(required, collapse = ", "))
    x <- src[src$predictor == predictor, , drop = FALSE]
    if ("predictor_type" %in% names(x))
      x <- x[is.na(x$predictor_type) | x$predictor_type == "continuous", , drop = FALSE]
    if (!nrow(x)) stop("Predictor '", predictor, "' not found in full-data response file:\n",
                       row$response_csv, "\nPredictors available: ",
                       paste(unique(src$predictor), collapse = ", "))
    if ("fold_id" %in% names(x) && length(unique(x$fold_id)) > 1L)
      stop("Expected one full-data predictor-only response curve, not multiple folds: ", row$response_csv)
    x_num <- suppressWarnings(as.numeric(x$predictor_value))
    y_num <- suppressWarnings(as.numeric(x$predicted_cloglog))
    valid <- is.finite(x_num) & is.finite(y_num)
    if (sum(valid) < 2L || length(unique(x_num[valid])) < 2L)
      stop("Not enough valid response-curve points for ", row$species, "/", predictor,
           " in: ", row$response_csv)
    d <- data.frame(
      species = row$species,
      species_label = unname(species_labels[row$species]),
      x_plot = transform_x(x_num[valid]),
      y_plot = y_num[valid], stringsAsFactors = FALSE)
    d <- d[order(d$x_plot), , drop = FALSE]
    d
  })
  do.call(rbind, out)
}

# ============================================================================
# ORIGINAL INDIVIDUAL PLOT: ANTHROPOGENIC FOOTPRINT
# ============================================================================
local({
## =========================
## USER SETTINGS
## =========================

input_folder <- getwd()  # retained from the original script; inputs discovered above

out_tif <- file.path(output_dir, "footprint_perc_response_curves.tif")
out_pdf <- file.path(output_dir, "footprint_perc_response_curves.pdf")

x_axis_label <- expression(
  bold(
    paste("Anthropogenic Footprint (%)")
  )
)

y_axis_label <- "Habitat Suitability"

x_min <- 0
x_max <- 100

y_min <- 0
y_max <- 1

label_x <- 30
label_top_percent <- 0.64
label_spacing_percent <- 0.065

transform_x <- function(x) {
  x
}

## =========================
## SPECIES COLORS
## =========================

species_colors <- c(
  abscessus = "red",
  chelonae = "black",
  chimaera = "orange",
  gordonae = "blue"
)

species_labels <- c(
  abscessus = "M. abscessus",
  chelonae = "M. chelonae",
  chimaera = "M. chimaera",
  gordonae = "M. gordonae"
)

## =========================
## FIND FULL-DATA MODEL RESPONSE CURVES (only input/data change)
## =========================

response_data <- load_full_model_response_data(
  predictor = "spectre_layer_6_matched",
  transform_x = transform_x,
  species_labels = species_labels
)

## =========================
## SET SPECIES ORDER
## =========================

response_data$species <- factor(
  response_data$species,
  levels = c(
    "chelonae",
    "gordonae",
    "abscessus",
    "chimaera"
  )
)

## =========================
## LABEL POSITIONS
## Spacing controlled as percentage of y-axis range
## =========================

label_top_y <- y_min + label_top_percent * (y_max - y_min)
label_spacing_y <- label_spacing_percent * (y_max - y_min)

label_data <- data.frame(
  species = factor(
    c(
      "chelonae",
      "gordonae",
      "abscessus",
      "chimaera"
    ),
    levels = c(
      "chelonae",
      "gordonae",
      "abscessus",
      "chimaera"
    )
  ),
  species_label = c(
    "bolditalic('M. chelonae')",
    "bolditalic('M. gordonae')",
    "bolditalic('M. abscessus')",
    "bolditalic('M. chimaera')"
  ),
  x_plot = rep(label_x, 4),
  y_plot = label_top_y - label_spacing_y * 0:3
)

## =========================
## MAKE PLOT
## =========================

p <- ggplot(
  response_data,
  aes(
    x = x_plot,
    y = y_plot,
    color = species,
    group = species
  )
) +
  geom_line(
    linewidth = 1.8
  ) +
  geom_text(
    data = label_data,
    aes(
      x = x_plot,
      y = y_plot,
      label = species_label,
      color = species
    ),
    parse = TRUE,
    hjust = 0,
    size = 5,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = species_colors,
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(x_min, x_max),
    breaks = seq(x_min, x_max, 20),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(y_min, y_max),
    breaks = seq(y_min, y_max, 0.2),
    expand = c(0, 0)
  ) +
  labs(
    x = x_axis_label,
    y = y_axis_label
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(linewidth = 1.2, color = "black"),
    axis.ticks = element_line(linewidth = 1.2, color = "black"),
    axis.ticks.length = unit(0.22, "cm"),
    plot.margin = margin(10, 50, 10, 10)
  )

## =========================
## SAVE OUTPUTS
## =========================

ggsave(
  filename = out_tif,
  plot = p,
  width = 6,
  height = 4.5,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

ggsave(
  filename = out_pdf,
  plot = p,
  width = 6,
  height = 4.5,
  units = "in"
)

p
})

# ============================================================================
# ORIGINAL INDIVIDUAL PLOT: AVERAGE ANNUAL TEMPERATURE
# ============================================================================
local({
## =========================
## USER SETTINGS
## =========================

input_folder <- getwd()  # retained from the original script; inputs discovered above

out_tif <- file.path(output_dir, "annual_temperature_response_curves.tif")
out_pdf <- file.path(output_dir, "annual_temperature_response_curves.pdf")

x_axis_label <- expression(
  bold(
    paste(
      "Average Annual Temperature (",
      degree,
      "C)"
    )
  )
)

y_axis_label <- "Habitat Suitability"

y_min <- 0
y_max <- 1

x_min <- 0
x_max <- 30

label_x <- 11

label_top_percent <- 0.83
label_spacing_percent <- 0.065

transform_x <- function(x) {
  x
}

## =========================
## SPECIES COLORS
## =========================

species_colors <- c(
  abscessus = "red",
  chelonae = "black",
  chimaera = "orange",
  gordonae = "blue"
)

species_labels <- c(
  abscessus = "M. abscessus",
  chelonae = "M. chelonae",
  chimaera = "M. chimaera",
  gordonae = "M. gordonae"
)

## =========================
## FIND FULL-DATA MODEL RESPONSE CURVES (only input/data change)
## =========================

response_data <- load_full_model_response_data(
  predictor = "bio1",
  transform_x = transform_x,
  species_labels = species_labels
)

## =========================
## SET SPECIES ORDER
## =========================

response_data$species <- factor(
  response_data$species,
  levels = c(
    "chelonae",
    "gordonae",
    "abscessus",
    "chimaera"
  )
)

## =========================
## LABEL POSITIONS
## =========================

label_top_y <- y_min + label_top_percent * (y_max - y_min)

label_spacing_y <- label_spacing_percent *
  (y_max - y_min)

label_data <- data.frame(
  species = factor(
    c(
      "chelonae",
      "gordonae",
      "abscessus",
      "chimaera"
    ),
    levels = c(
      "chelonae",
      "gordonae",
      "abscessus",
      "chimaera"
    )
  ),
  species_label = c(
    "bolditalic('M. chelonae')",
    "bolditalic('M. gordonae')",
    "bolditalic('M. abscessus')",
    "bolditalic('M. chimaera')"
  ),
  x_plot = rep(label_x, 4),
  y_plot = label_top_y - label_spacing_y * 0:3
)

## =========================
## MAKE PLOT
## =========================

p <- ggplot(
  response_data,
  aes(
    x = x_plot,
    y = y_plot,
    color = species,
    group = species
  )
) +
  geom_line(
    linewidth = 1.8,
    lineend = "square"
  ) +
  geom_text(
    data = label_data,
    aes(
      x = x_plot,
      y = y_plot,
      label = species_label,
      color = species
    ),
    parse = TRUE,
    hjust = 0,
    size = 5,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = species_colors,
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(x_min, x_max),
    breaks = seq(x_min, x_max, 5),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = c(0, 0)
  ) +
  labs(
    x = x_axis_label,
    y = y_axis_label
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.title = element_text(
      face = "bold"
    ),
    axis.text = element_text(
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 1.2,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 1.2,
      color = "black"
    ),
    axis.ticks.length = unit(
      0.22,
      "cm"
    ),
    plot.margin = margin(
      10,
      50,
      10,
      10
    )
  )

## =========================
## SAVE OUTPUTS
## =========================

ggsave(
  filename = out_tif,
  plot = p,
  width = 6,
  height = 4.5,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

ggsave(
  filename = out_pdf,
  plot = p,
  width = 6,
  height = 4.5,
  units = "in"
)

p
})

# ============================================================================
# ORIGINAL INDIVIDUAL PLOT: ROAD DENSITY
# ============================================================================
local({
## =========================
## USER SETTINGS
## =========================

input_folder <- getwd()  # retained from the original script; inputs discovered above

out_tif <- file.path(output_dir, "road_density_response_curves.tif")
out_pdf <- file.path(output_dir, "road_density_response_curves.pdf")

x_axis_label <- expression(
  bold(
    paste("Road Density (m/km"^2, ")")
  )
)

y_axis_label <- "Habitat Suitability"

x_min <- 0
x_max <- 10000

y_min <- 0
y_max <- 1

label_x <- 5750
label_top_percent <- 0.70
label_spacing_percent <- 0.065

transform_x <- function(x) {
  x
}

## =========================
## SPECIES COLORS
## =========================

species_colors <- c(
  abscessus = "red",
  chelonae = "black",
  chimaera = "orange",
  gordonae = "blue"
)

species_labels <- c(
  abscessus = "M. abscessus",
  chelonae = "M. chelonae",
  chimaera = "M. chimaera",
  gordonae = "M. gordonae"
)

## =========================
## FIND FULL-DATA MODEL RESPONSE CURVES (only input/data change)
## =========================

response_data <- load_full_model_response_data(
  predictor = "spectre_layer_5_matched",
  transform_x = transform_x,
  species_labels = species_labels
)

## =========================
## SET SPECIES ORDER
## =========================

response_data$species <- factor(
  response_data$species,
  levels = c(
    "chelonae",
    "gordonae",
    "abscessus",
    "chimaera"
  )
)

## =========================
## LABEL POSITIONS
## Spacing controlled as percentage of y-axis range
## =========================

label_top_y <- y_min + label_top_percent * (y_max - y_min)
label_spacing_y <- label_spacing_percent * (y_max - y_min)

label_data <- data.frame(
  species = factor(
    c(
      "chelonae",
      "gordonae",
      "abscessus",
      "chimaera"
    ),
    levels = c(
      "chelonae",
      "gordonae",
      "abscessus",
      "chimaera"
    )
  ),
  species_label = c(
    "bolditalic('M. chelonae')",
    "bolditalic('M. gordonae')",
    "bolditalic('M. abscessus')",
    "bolditalic('M. chimaera')"
  ),
  x_plot = rep(label_x, 4),
  y_plot = label_top_y - label_spacing_y * 0:3
)

## =========================
## MAKE PLOT
## =========================

p <- ggplot(
  response_data,
  aes(
    x = x_plot,
    y = y_plot,
    color = species,
    group = species
  )
) +
  geom_line(
    linewidth = 1.8
  ) +
  geom_text(
    data = label_data,
    aes(
      x = x_plot,
      y = y_plot,
      label = species_label,
      color = species
    ),
    parse = TRUE,
    hjust = 0,
    size = 5,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = species_colors,
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(x_min, x_max),
    breaks = seq(x_min, x_max, 2000),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(y_min, y_max),
    breaks = seq(y_min, y_max, 0.2),
    expand = c(0, 0)
  ) +
  labs(
    x = x_axis_label,
    y = y_axis_label
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(linewidth = 1.2, color = "black"),
    axis.ticks = element_line(linewidth = 1.2, color = "black"),
    axis.ticks.length = unit(0.22, "cm"),
    plot.margin = margin(10, 50, 10, 10)
  )

## =========================
## SAVE OUTPUTS
## =========================

ggsave(
  filename = out_tif,
  plot = p,
  width = 6,
  height = 4.5,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

ggsave(
  filename = out_pdf,
  plot = p,
  width = 6,
  height = 4.5,
  units = "in"
)

p
})

# ============================================================================
# ORIGINAL INDIVIDUAL PLOT: BUILT AREA
# ============================================================================
local({
## =========================
## USER SETTINGS
## =========================

input_folder <- getwd()  # retained from the original script; inputs discovered above

out_tif <- file.path(output_dir, "built_area_response_curves.tif")
out_pdf <- file.path(output_dir, "built_area_response_curves.pdf")

x_axis_label <- "Built Area (%)"
y_axis_label <- "Habitat Suitability"

x_min <- 0
x_max <- 100

y_min <- 0.3
y_max <- 1

label_x <- 54
label_top_percent <- 0.70
label_spacing_percent <- 0.065

transform_x <- function(x) {
  x
}

## =========================
## SPECIES COLORS
## =========================

species_colors <- c(
  abscessus = "red",
  chelonae = "black",
  chimaera = "orange",
  gordonae = "blue"
)

species_labels <- c(
  abscessus = "M. abscessus",
  chelonae = "M. chelonae",
  chimaera = "M. chimaera",
  gordonae = "M. gordonae"
)

## =========================
## FIND FULL-DATA MODEL RESPONSE CURVES (only input/data change)
## =========================

response_data <- load_full_model_response_data(
  predictor = "spectre_layer_4_matched",
  transform_x = transform_x,
  species_labels = species_labels
)

## =========================
## SET SPECIES ORDER
## =========================

response_data$species <- factor(
  response_data$species,
  levels = c(
    "chelonae",
    "gordonae",
    "abscessus",
    "chimaera"
  )
)

## =========================
## LABEL POSITIONS
## Spacing controlled as percentage of y-axis range
## =========================

label_top_y <- y_min + label_top_percent * (y_max - y_min)
label_spacing_y <- label_spacing_percent * (y_max - y_min)

label_data <- data.frame(
  species = factor(
    c(
      "chelonae",
      "gordonae",
      "abscessus",
      "chimaera"
    ),
    levels = c(
      "chelonae",
      "gordonae",
      "abscessus",
      "chimaera"
    )
  ),
  species_label = c(
    "bolditalic('M. chelonae')",
    "bolditalic('M. gordonae')",
    "bolditalic('M. abscessus')",
    "bolditalic('M. chimaera')"
  ),
  x_plot = rep(label_x, 4),
  y_plot = label_top_y - label_spacing_y * 0:3
)

## =========================
## MAKE PLOT
## =========================

p <- ggplot(
  response_data,
  aes(
    x = x_plot,
    y = y_plot,
    color = species,
    group = species
  )
) +
  geom_line(
    linewidth = 1.8
  ) +
  geom_text(
    data = label_data,
    aes(
      x = x_plot,
      y = y_plot,
      label = species_label,
      color = species
    ),
    parse = TRUE,
    hjust = 0,
    size = 5,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = species_colors,
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(x_min, x_max),
    breaks = seq(x_min, x_max, 10),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(y_min, y_max),
    breaks = seq(y_min, y_max, 0.1),
    expand = c(0, 0)
  ) +
  labs(
    x = x_axis_label,
    y = y_axis_label
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(linewidth = 1.2, color = "black"),
    axis.ticks = element_line(linewidth = 1.2, color = "black"),
    axis.ticks.length = unit(0.22, "cm"),
    plot.margin = margin(10, 50, 10, 10)
  )

## =========================
## SAVE OUTPUTS
## =========================

ggsave(
  filename = out_tif,
  plot = p,
  width = 6,
  height = 4.5,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

ggsave(
  filename = out_pdf,
  plot = p,
  width = 6,
  height = 4.5,
  units = "in"
)

p
})

# ============================================================================
# ORIGINAL 2 x 2 TILING -- no visual modifications
# ============================================================================
local({
## =========================
## USER SETTINGS
## =========================

img_folder <- output_dir

out_file_tif <- file.path(output_dir, "combined_response_curves_4panel.tif")
out_file_pdf <- file.path(output_dir, "combined_response_curves_4panel.pdf")
out_file_png <- file.path(output_dir, "combined_response_curves_4panel.png")

## Put the four image file names here, in the order you want A, B, C, D
## Layout will be:
## A  B
## C  D

plot_files <- c(
  "footprint_perc_response_curves.tif",
  "annual_temperature_response_curves.tif",
  "road_density_response_curves.tif",
  "built_area_response_curves.tif"
)

panel_labels <- c("A", "B", "C", "D")

panel_width <- 1200
white_border <- "25x25"

panel_label_size <- 105

## With gravity = "southeast", this means:
## +horizontal offset from right edge
## +vertical offset from bottom edge
panel_label_location <- "+150+260"

## =========================
## READ, TRIM, RESIZE, AND LABEL PANELS
## =========================

panels <- lapply(seq_along(plot_files), function(i) {
  
  file <- file.path(img_folder, plot_files[i])
  
  if (!file.exists(file)) {
    stop(paste("File not found:", file))
  }
  
  img <- image_read(file)
  
  img <- image_trim(img)
  
  img <- image_border(
    img,
    color = "white",
    geometry = white_border
  )
  
  img <- image_resize(
    img,
    paste0(panel_width, "x")
  )
  
  img <- image_annotate(
    img,
    panel_labels[i],
    size = panel_label_size,
    color = "black",
    gravity = "southeast",
    location = panel_label_location,
    font = "Arial",
    weight = 700
  )
  
  img
})

## =========================
## TILE PANELS IN 2 x 2 CONFIGURATION
## =========================

top_row <- image_append(
  image_join(panels[1:2]),
  stack = FALSE
)

bottom_row <- image_append(
  image_join(panels[3:4]),
  stack = FALSE
)

final <- image_append(
  image_join(c(top_row, bottom_row)),
  stack = TRUE
)

## =========================
## SAVE OUTPUTS
## =========================

image_write(
  final,
  path = out_file_tif,
  format = "tiff"
)

image_write(
  final,
  path = out_file_pdf,
  format = "pdf"
)

image_write(
  final,
  path = out_file_png,
  format = "png"
)
})

message("Done: full-data predictor-only response curves and original 2x2 tile saved to: ",
        normalizePath(output_dir, winslash = "/", mustWork = TRUE))
