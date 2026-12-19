# ============================================================
# HAWAIʻI MAXENT MAP TILER — ORIGINAL COMPOSITION PRESERVED
# Adapted directly from combined_maps_geotiff_updated(1).R
#
# PLACE IN: tiling hawaii maps/tile_hawaii_maxent_maps.R
# RUN FROM THAT FOLDER:
#   source("tile_hawaii_maxent_maps.R")
#
# Automatically discovers eight sibling Maxent analyses in:
#   maxent models/hawaii to hawaii/with replication/
#
# Uses the CURRENT full-data predictions and the original
# publication-style TIFF images, rather than fold-average maps.
# Creates BOTH original 4-row figures, individual difference maps,
# and georeferenced difference rasters.
# ============================================================

# ============================================================
# CREATE:
#   1. Original 2-column figure
#   2. Difference rasters:
#        (Climate + SPECTRE) - Climate
#   3. New 3-column figure:
#        Climate | Climate + SPECTRE | Difference
#
# Required GeoTIFF raster files:
#   cheloneae_climate_full_data_current.tif
#   cheloneae_all_full_data_current.tif
#   abscessus_climate_full_data_current.tif
#   abscessus_all_full_data_current.tif
#   chimaera_climate_full_data_current.tif
#   chimaera_all_full_data_current.tif
#   gordonae_climate_full_data_current.tif
#   gordonae_all_full_data_current.tif
#
# Required TIFF map image files:
#   One climate TIFF and one climate + SPECTRE TIFF per species,
#   named *_full_data_current_fewer_legend_labels.tiff
#
# Difference interpretation:
#   Blue  = lower suitability after adding SPECTRE
#   White = no change
#   Red   = higher suitability after adding SPECTRE
#
# Panel labels in the 3-column figure:
#   A  B  C
#   D  E  F
#   G  H  I
#   J  K  L
# ============================================================

library(magick)
library(terra)
library(sf)
library(geodata)
library(fields)
library(raster)

# ============================================================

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

# GENERAL SETTINGS
# ============================================================

# All generated outputs go into a NEW subfolder of this script's
# working directory. Source model outputs remain untouched.
script_directory <- getwd()
img_folder <- file.path(script_directory, "hawaii_map_tiles_outputs")
dir.create(img_folder, recursive = TRUE, showWarnings = FALSE)

# Which model prediction to tile? Your original example used FULL-DATA
# predictions. Leave this set to "full_data" for that same scientific map.
# Alternative: "cv_ensemble" for the mean of validation-fold models.
prediction_source <- "full_data"
stopifnot(prediction_source %in% c("full_data", "cv_ensemble"))

runs <- find_maxent_runs()
write.csv(runs, file.path(img_folder, "model_run_sources.csv"), row.names = FALSE)


out_file_2col <- file.path(img_folder, "combined_2col_4row.tif")
out_file_3col <- file.path(img_folder, "combined_3col_4row_with_difference.tif")

species_order <- c(
  "chelonae",
  "abscessus",
  "chimaera",
  "gordonae"
)

species_labels <- c(
  "M. chelonae",
  "M. abscessus",
  "M. chimaera",
  "M. gordonae"
)

col1_header <- "Climate"
col2_header <- "Climate + SPECTRE"
col3_header <- "Difference"

panel_width <- 1200
species_label_width <- 240
header_height <- 180

# ============================================================
# DOWNLOAD AND PREPARE THE HAWAIʻI BOUNDARY
# ============================================================

hawaii_border <- geodata::gadm(
  country = "USA",
  level = 1,
  path = file.path(tempdir(), "hawaii_gadm_temporary")
)

hawaii_border <- hawaii_border[hawaii_border$NAME_1 == "Hawaii", ]
hawaii_border <- st_as_sf(hawaii_border)
hawaii_border <- st_transform(hawaii_border, 4326)

# ============================================================
# FIND THE ORIGINAL MAP TIFF FILES FROM COMPLETED MAXENT RUNS
# ============================================================

# Exactly the visual TIFF generated by the workflow's existing renderer.
# No redrawing, re-coloring, or changing the legend/labels here.
get_source_run <- function(species, group) {
  r <- runs[runs$species == species & runs$scenario == group, , drop = FALSE]
  if (nrow(r) != 1L)
    stop("Expected exactly one run for ", species, "/", group)
  r
}

source_image_file <- function(species, group) {
  r <- get_source_run(species, group)
  d <- r$results_dir[1L]
  if (prediction_source == "full_data") {
    d <- file.path(d, "maxent_final_model")
    stem <- "fullmodel_predmax"
  } else {
    stem <- "predmaxavg"
  }
  candidates <- file.path(d, c(
    paste0(stem, "_fewer_legend_labels.tiff"),
    paste0(stem, ".tiff")
  ))
  hit <- candidates[file.exists(candidates)]
  if (!length(hit)) stop(
    "Could not find the publication-style current-map TIFF for ",
    species, "/", group, " in: ", d, "\nLooked for:\n",
    paste(candidates, collapse = "\n"), "\n",
    "If full-data maps were not generated, set prediction_source <- 'cv_ensemble' ",
    "to tile the fold-average maps instead."
  )
  normalizePath(hit[1L], winslash = "/", mustWork = TRUE)
}

find_tif_file <- function(species, group) {
  source_image_file(species, group)
}

# ============================================================
# HELPER FUNCTIONS FOR IMAGE ASSEMBLY
# ============================================================

make_species_label <- function(label, width, height) {
  
  tmp <- tempfile(fileext = ".png")
  
  png(
    filename = tmp,
    width = width,
    height = height,
    bg = "white",
    res = 150
  )
  
  par(mar = c(0, 0, 0, 0))
  plot.new()
  
  text(
    x = 0.5,
    y = 0.5,
    labels = label,
    srt = 90,
    cex = 3.5,
    font = 4
  )
  
  dev.off()
  
  img <- image_read(tmp)
  unlink(tmp)
  
  img
}

make_column_header <- function(label, width, height, location = "+0+25") {
  
  img <- image_blank(
    width = width,
    height = height,
    color = "white"
  )
  
  image_annotate(
    img,
    label,
    size = 85,
    color = "black",
    gravity = "north",
    location = location,
    font = "Arial",
    weight = 700
  )
}

prepare_panel <- function(file, label) {
  
  img <- image_read(file)
  
  img <- image_trim(img)
  
  img <- image_border(
    img,
    color = "white",
    geometry = "25x25"
  )
  
  img <- image_resize(
    img,
    geometry = paste0(panel_width, "x", panel_width)
  )
  
  img <- image_extent(
    img,
    geometry = paste0(panel_width, "x", panel_width),
    gravity = "center",
    color = "white"
  )
  
  img <- image_annotate(
    img,
    label,
    size = 130,
    color = "black",
    gravity = "northwest",
    location = "+35+80",
    font = "Arial",
    weight = 700
  )
  
  img
}

pad_panels_to_same_height <- function(images) {
  
  heights <- sapply(images, function(img) image_info(img)$height)
  max_height <- max(heights)
  
  lapply(images, function(img) {
    
    info <- image_info(img)
    
    image_extent(
      img,
      geometry = paste0(info$width, "x", max_height),
      gravity = "center",
      color = "white"
    )
  })
}

# ============================================================
# PART 1:
# CREATE THE ORIGINAL 2-COLUMN FIGURE
# ============================================================

panel_labels_2col <- LETTERS[1:8]

rows_2col <- lapply(seq_along(species_order), function(i) {
  
  sp <- species_order[i]
  
  climate_file <- find_tif_file(sp, "climate")
  all_file     <- find_tif_file(sp, "all")
  
  label_left  <- panel_labels_2col[(i - 1) * 2 + 1]
  label_right <- panel_labels_2col[(i - 1) * 2 + 2]
  
  climate_img <- prepare_panel(climate_file, label_left)
  all_img     <- prepare_panel(all_file, label_right)
  
  panels <- pad_panels_to_same_height(
    list(climate_img, all_img)
  )
  
  panel_row <- image_append(
    image_join(panels),
    stack = FALSE
  )
  
  row_info <- image_info(panel_row)
  
  row_header <- make_species_label(
    species_labels[i],
    width = species_label_width,
    height = row_info$height
  )
  
  image_append(
    image_join(list(row_header, panel_row)),
    stack = FALSE
  )
})

combined_2col <- image_append(
  image_join(rows_2col),
  stack = TRUE
)

header_blank_2col <- image_blank(
  width = species_label_width,
  height = header_height,
  color = "white"
)

header1_2col <- make_column_header(
  col1_header,
  width = panel_width,
  height = header_height,
  location = "-40+25"
)

header2_2col <- make_column_header(
  col2_header,
  width = panel_width,
  height = header_height,
  location = "-80+25"
)

headers_2col <- image_append(
  image_join(
    list(
      header_blank_2col,
      header1_2col,
      header2_2col
    )
  ),
  stack = FALSE
)

final_2col <- image_append(
  image_join(
    list(
      headers_2col,
      combined_2col
    )
  ),
  stack = TRUE
)

image_write(
  final_2col,
  path = out_file_2col,
  format = "tiff"
)

# ============================================================
# PART 2:
# FIND THE GEOTIFF RASTERS (same model source as displayed panels)
# ============================================================

find_geotiff_file <- function(species, model_type) {
  r <- get_source_run(species, model_type)
  path <- if (prediction_source == "full_data") {
    file.path(r$results_dir[1L], "maxent_final_model", "fullmodel_predmax.tif")
  } else {
    file.path(r$results_dir[1L], "predmaxavg.tif")
  }
  if (!file.exists(path)) stop(
    "Required georeferenced prediction GeoTIFF not found for ",
    species, "/", model_type, ":\n", path
  )
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

# ============================================================
# PART 3:
# CONTINUOUS BLUE-WHITE-RED DIFFERENCE PALETTE
# ============================================================

difference_colors <- colorRampPalette(
  c(
    "#08306B",
    "#6BAED6",
    "#FFFFFF",
    "#FC9272",
    "#99000D"
  )
)(255)

# ============================================================
# PART 4:
# CALCULATE AND WRITE THE DIFFERENCE RASTERS
# Difference = (Climate + SPECTRE) - Climate
# ============================================================

difference_rasters <- vector(
  mode = "list",
  length = length(species_order)
)

names(difference_rasters) <- species_order

for(i in seq_along(species_order)) {
  
  sp <- species_order[i]
  
  climate_tif <- find_geotiff_file(sp, "climate")
  all_tif     <- find_geotiff_file(sp, "all")
  
  climate_raster <- rast(climate_tif)
  all_raster     <- rast(all_tif)
  
  geometry_matches <- compareGeom(
    climate_raster,
    all_raster,
    stopOnError = FALSE
  )
  
  if(!geometry_matches) {
    stop(
      paste0(
        "Raster geometry does not match for M. ",
        sp,
        ". The climate-only and climate + SPECTRE rasters ",
        "must have the same extent, resolution, and coordinate system."
      )
    )
  }
  
  difference_raster <- all_raster - climate_raster
  
  difference_rasters[[i]] <- difference_raster
  
  difference_asc_file <- file.path(
    img_folder,
    paste0("M. ", sp, " difference.asc")
  )
  
  difference_tif_file <- file.path(
    img_folder,
    paste0("M. ", sp, " difference.tif")
  )
  
  writeRaster(
    round(difference_raster, 6),
    filename = difference_asc_file,
    overwrite = TRUE,
    NAflag = -9999,
    filetype = "AAIGrid"
  )
  
  writeRaster(
    difference_raster,
    filename = difference_tif_file,
    overwrite = TRUE
  )
}

# ============================================================
# PART 5:
# CREATE A SHARED SYMMETRIC CONTINUOUS SCALE
# ============================================================

max_abs_difference <- max(
  sapply(
    difference_rasters,
    function(x) {
      as.numeric(
        global(
          abs(x),
          fun = "max",
          na.rm = TRUE
        )[1, 1]
      )
    }
  ),
  na.rm = TRUE
)

if(max_abs_difference == 0) {
  max_abs_difference <- 0.000001
}

# ============================================================
# PART 6:
# RENDER INDIVIDUAL DIFFERENCE MAP TIFF FILES
#
# This follows the same plotting structure as the original
# MaxEnt maps:
#
#   1. Convert the terra SpatRaster to a raster RasterLayer
#   2. Plot the raster
#   3. Add the Hawaiʻi outline
#   4. Add the continuous legend
#
# Do not add box() manually.
# ============================================================

difference_map_files <- character(length(species_order))

for(i in seq_along(species_order)) {
  
  sp <- species_order[i]
  
  difference_raster <- difference_rasters[[i]]
  
  # Convert the terra SpatRaster to a raster RasterLayer
  # so that the plotting behavior matches the original maps.
  difference_raster_for_plot <- raster::raster(
    difference_raster
  )
  
  difference_map_file <- file.path(
    img_folder,
    paste0("M. ", sp, " difference map.tiff")
  )
  
  difference_map_files[i] <- difference_map_file
  
  bitmap(
    file = difference_map_file,
    height = 12,
    width = 12,
    units = "in",
    res = 600,
    type = "tiff24nc"
  )
  
  # Plot using the same general structure as the template.
  # No breaks are supplied, so the color ramp remains continuous.
  raster::plot(
    difference_raster_for_plot,
    col = difference_colors,
    zlim = c(
      -max_abs_difference,
      max_abs_difference
    ),
    legend = FALSE,
    axes = FALSE
  )
  
  # Add the Hawaiʻi outline.
  plot(
    st_geometry(hawaii_border),
    add = TRUE,
    border = "black",
    lwd = 2
  )
  
  # Add the continuous legend.
  fields::image.plot(
    legend.only = TRUE,
    col = difference_colors,
    zlim = c(
      -max_abs_difference,
      max_abs_difference
    ),
    horizontal = FALSE,
    axis.args = list(
      cex.axis = 1
    )
  )
  
  dev.off()
}

# ============================================================
# PART 7:
# CREATE THE NEW 3-COLUMN TILED FIGURE
#
# Panel labels advance by row from LEFT TO RIGHT:
#
#   A  B  C
#   D  E  F
#   G  H  I
#   J  K  L
# ============================================================

panel_labels_3col <- LETTERS[1:12]

rows_3col <- lapply(seq_along(species_order), function(i) {
  
  sp <- species_order[i]
  
  climate_file    <- find_tif_file(sp, "climate")
  all_file        <- find_tif_file(sp, "all")
  difference_file <- difference_map_files[i]
  
  row_labels <- panel_labels_3col[
    ((i - 1) * 3 + 1):(i * 3)
  ]
  
  label_left   <- row_labels[1]
  label_middle <- row_labels[2]
  label_right  <- row_labels[3]
  
  climate_img <- prepare_panel(
    climate_file,
    label_left
  )
  
  all_img <- prepare_panel(
    all_file,
    label_middle
  )
  
  difference_img <- prepare_panel(
    difference_file,
    label_right
  )
  
  panels <- pad_panels_to_same_height(
    list(
      climate_img,
      all_img,
      difference_img
    )
  )
  
  panel_row <- image_append(
    image_join(panels),
    stack = FALSE
  )
  
  row_info <- image_info(panel_row)
  
  row_header <- make_species_label(
    species_labels[i],
    width = species_label_width,
    height = row_info$height
  )
  
  image_append(
    image_join(
      list(
        row_header,
        panel_row
      )
    ),
    stack = FALSE
  )
})

combined_3col <- image_append(
  image_join(rows_3col),
  stack = TRUE
)

header_blank_3col <- image_blank(
  width = species_label_width,
  height = header_height,
  color = "white"
)

header1_3col <- make_column_header(
  col1_header,
  width = panel_width,
  height = header_height,
  location = "-40+25"
)

header2_3col <- make_column_header(
  col2_header,
  width = panel_width,
  height = header_height,
  location = "-80+25"
)

header3_3col <- make_column_header(
  col3_header,
  width = panel_width,
  height = header_height,
  location = "-10+25"
)

headers_3col <- image_append(
  image_join(
    list(
      header_blank_3col,
      header1_3col,
      header2_3col,
      header3_3col
    )
  ),
  stack = FALSE
)

final_3col <- image_append(
  image_join(
    list(
      headers_3col,
      combined_3col
    )
  ),
  stack = TRUE
)

image_write(
  final_3col,
  path = out_file_3col,
  format = "tiff"
)

# ============================================================
# ADDITIONAL EXPORT FORMATS OF THE SAME COMPOSITE FIGURES
# (The original TIFF figures above remain unchanged.)
# ============================================================

write_additional_png_pdf <- TRUE
output_dpi <- 300L

save_identical_composite <- function(img, tiff_file) {
  if (!isTRUE(write_additional_png_pdf)) return(invisible(NULL))
  stub <- tools::file_path_sans_ext(tiff_file)
  magick::image_write(img, paste0(stub, ".png"), format = "png",
                      density = paste0(output_dpi, "x", output_dpi))
  info <- magick::image_info(img)
  grDevices::pdf(paste0(stub, ".pdf"),
                 width = info$width[1] / output_dpi,
                 height = info$height[1] / output_dpi,
                 onefile = TRUE, paper = "special")
  tryCatch({
    grid::grid.newpage()
    grid::grid.raster(as.raster(img),
                      width = grid::unit(1, "npc"),
                      height = grid::unit(1, "npc"), interpolate = FALSE)
  }, finally = grDevices::dev.off())
}

save_identical_composite(final_2col, out_file_2col)
save_identical_composite(final_3col, out_file_3col)

source_manifest <- expand.grid(species = species_order,
                               scenario = c("climate", "all"),
                               stringsAsFactors = FALSE)
source_manifest$publication_tiff <- mapply(find_tif_file,
                                          source_manifest$species,
                                          source_manifest$scenario)
source_manifest$prediction_geotiff <- mapply(find_geotiff_file,
                                            source_manifest$species,
                                            source_manifest$scenario)
source_manifest$prediction_source <- prediction_source
write.csv(source_manifest, file.path(img_folder, "input_sources.csv"),
          row.names = FALSE)

# ============================================================
# DONE
# ============================================================

message("Created original 2-column figure: ", out_file_2col)
message("Created new 3-column figure: ", out_file_3col)
message("Created difference rasters and individual difference maps.")
message("All figures, difference rasters, and manifests saved in: ", img_folder)
