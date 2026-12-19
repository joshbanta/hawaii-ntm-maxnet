# =============================================================================
# ORIGINAL MAXENT PUBLICATION TIFF STYLE — verbatim plotting choices
# Based on: "Running maxent in r with bias file current and future including
# other metrics(2).R".  This file changes only FIGURES, not raster values,
# Maxent models, CV, model selection, or background sampling.
# =============================================================================

original_color_palette <- c(
  "#0131FF", "#0362FF", "#0092FF", "#03C3FF", "#02F3FF",
  "#03FFDA", "#03FFAA", "#03FF79", "#03FF47", "#03FF17",
  "#18FF00", "#47FF01", "#7AFF02", "#ABFF03", "#DBFF00",
  "#FFF204", "#FFC201", "#FF9103", "#FF6101", "#FF2F01", "#FF0000"
)
original_color_breaks <- c(
  0, 0.05, 0.1, 0.14, 0.19, 0.24, 0.29, 0.33, 0.38, 0.43,
  0.48, 0.52, 0.57, 0.62, 0.67, 0.71, 0.76, 0.81, 0.86,
  0.9, 0.95, 1
)
stopifnot(length(original_color_palette) == length(original_color_breaks) - 1L)

# Download ONLY the Hawaii outline from a public GitHub repository when needed.
# Source: https://github.com/glynnbird/usstatesgeojson/blob/master/hawaii.geojson
# Do not include or create a persistent boundaries/ folder. The downloaded
# GeoJSON exists only in R's temporary directory and is deleted after reading.
# The geometry differs slightly from the original GADM coastline; ALL plotting
# commands, figure dimensions, colors, and legend settings remain unchanged.
legacy_original_hawaii_border <- local({
  cached <- NULL
  source_url <- paste0(
    "https://raw.githubusercontent.com/glynnbird/usstatesgeojson/",
    "master/hawaii.geojson"
  )
  function() {
    if (!is.null(cached)) return(cached)
    if (!requireNamespace("sf", quietly = TRUE))
      stop("The 'sf' package is needed to read the Hawaii outline.")

    # Never store downloaded boundaries beside scripts, in results/, or in ZIP.
    boundary_file <- tempfile(pattern = "hawaii_boundary_", fileext = ".geojson")
    on.exit(unlink(boundary_file), add = TRUE)
    download_result <- tryCatch(
      utils::download.file(source_url, boundary_file, mode = "wb", quiet = TRUE),
      error = function(e) e
    )
    if (inherits(download_result, "error") ||
        !identical(as.integer(download_result), 0L) ||
        !file.exists(boundary_file) ||
        file.info(boundary_file)$size < 100L) {
      detail <- if (inherits(download_result, "error"))
        conditionMessage(download_result) else "download did not succeed"
      stop("Could not download Hawaii-only GeoJSON from GitHub: ", detail,
           ". An internet connection is needed to make the original-style TIFFs.")
    }

    hawaii_border <- tryCatch(
      sf::st_read(boundary_file, quiet = TRUE),
      error = function(e) stop("Downloaded Hawaii GeoJSON could not be read: ",
                               conditionMessage(e))
    )
    if (!nrow(hawaii_border) || all(sf::st_is_empty(hawaii_border)))
      stop("Downloaded Hawaii GeoJSON has no usable polygons.")
    if (is.na(sf::st_crs(hawaii_border)))
      sf::st_crs(hawaii_border) <- 4326  # GeoJSON is WGS84 longitude/latitude
    hawaii_border <- sf::st_transform(hawaii_border, 4326)
    if (!any(as.character(sf::st_geometry_type(hawaii_border)) %in%
             c("POLYGON", "MULTIPOLYGON")))
      stop("Downloaded Hawaii GeoJSON does not contain polygons.")
    cached <<- hawaii_border  # Only in memory for this R session
    cached
  }
})

# The original plot() operates on a raster::RasterLayer rather than terra's
# SpatRaster.  Open the EXISTING on-disk GeoTIFF as a RasterLayer so that the
# default plot dimensions, margins, axes and raster drawing match the original.
# This does not read the entire GeoTIFF into memory.
legacy_original_plot_raster <- function(r) {
  if (!requireNamespace("raster", quietly = TRUE))
    stop("The 'raster' package is required for the exact original TIFF plotting. Install it with install.packages('raster').")
  if (is.character(r) && length(r) == 1L && file.exists(r))
    return(list(layer = raster::raster(r), scratch = NULL))
  if (inherits(r, "RasterLayer")) return(list(layer = r, scratch = NULL))
  if (!inherits(r, "SpatRaster") || terra::nlyr(r) != 1L)
    stop("Expected a single-band SpatRaster or a GeoTIFF filename.")
  src <- tryCatch(terra::sources(r), error = function(e) character(0))
  src <- src[file.exists(src)]
  if (length(src) == 1L)
    return(list(layer = raster::raster(src), scratch = NULL))
  # Uncommon unsaved raster case. Keep the conversion file-backed, not in RAM.
  scratch <- tempfile("original_figure_", fileext = ".tif")
  terra::writeRaster(r, scratch, overwrite = TRUE)
  list(layer = raster::raster(scratch), scratch = scratch)
}

# Render using the same three graphics calls, in the same order, as the
# original R script. No terra plot(), added axes, bounding box, customized
# margins, smooth resampling, title, or alternate legend design.
legacy_draw_original_map <- function(r, fewer_labels = FALSE, sd_scale = FALSE) {
  if (!requireNamespace("fields", quietly = TRUE))
    stop("Install the 'fields' package to make the original vertical legend.")
  image <- legacy_original_plot_raster(r)
  if (!is.null(image$scratch)) on.exit(unlink(image$scratch), add = TRUE)
  hawaii_border <- legacy_original_hawaii_border()
  breaks <- if (isTRUE(sd_scale))
    seq(0, 0.6, length.out = length(original_color_breaks)) else
    original_color_breaks
  color_palette <- original_color_palette

  # Explicitly call sp's S4 plot generic. graphics::plot() bypasses the
  # RasterLayer plot method in this context and fails with:
  # Error in as.double(y): cannot coerce type 'S4' to vector of type 'double'.
  # sp::plot() dispatches to raster's registered plot,Raster,ANY method,
  # preserving the original script's map appearance.
  if (!requireNamespace("sp", quietly = TRUE))
    stop("The 'sp' package is required for plotting RasterLayer objects.")
  sp::plot(image$layer, col = color_palette, breaks = breaks,
           legend = FALSE, axes = FALSE)
  plot(sf::st_geometry(hawaii_border), add = TRUE, border = "black", lwd = 2)
  breaks3 <- breaks
  if (isTRUE(fewer_labels)) {
    # Original: breaks2[seq(1,length(breaks),by=2)] <- "";
    #           breaks3 <- as.numeric(breaks2)
    breaks3[seq(from = 1, to = length(breaks), by = 2)] <- NA_real_
  }
  fields::image.plot(legend.only = TRUE,
                     col = color_palette,
                     zlim = range(breaks),
                     breaks = breaks,
                     lab.breaks = breaks3,
                     horizontal = FALSE,
                     axis.args = list(cex.axis = 1))
  invisible(NULL)
}

# Exactly the output device in the original R script (Ghostscript bitmap).
# A native grDevices::tiff device has noticeably different rendering.
write_original_style_tiff <- function(r, path, fewer_labels = FALSE,
                                      sd_scale = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  grDevices::bitmap(path, height = 12, width = 12, units = 'in',
                    res = 600, type = "tiff24nc")
  on.exit(grDevices::dev.off(), add = TRUE)
  legacy_draw_original_map(r, fewer_labels = fewer_labels, sd_scale = sd_scale)
  invisible(path)
}
