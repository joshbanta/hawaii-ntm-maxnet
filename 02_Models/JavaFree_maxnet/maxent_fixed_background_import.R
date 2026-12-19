# Shared fixed-background point reader for Java and Java-free workflows.
# No companion RDS or historical raster-grid agreement is needed. Background
# cell IDs are determined from the current predictor raster, not an old grid.
maxent_read_fixed_background_points <- function(path, ref, csv_crs=NULL,
                                                csv_x_column="x", csv_y_column="y",
                                                gpkg_layer=NULL) {
  ext <- tolower(tools::file_ext(path))
  target_crs <- sf::st_crs(terra::crs(ref))
  if (is.na(target_crs)) stop("Current predictor raster has no valid CRS.")

  if (identical(ext, "csv")) {
    tab <- utils::read.csv(path, stringsAsFactors=FALSE, check.names=FALSE)
    if (!all(c(csv_x_column, csv_y_column) %in% names(tab)))
      stop("Background CSV is missing coordinate columns: ",
           paste(setdiff(c(csv_x_column,csv_y_column), names(tab)), collapse=", "))
    if (nrow(tab) < 1L) stop("Background CSV has no points.")
    x <- suppressWarnings(as.numeric(as.character(tab[[csv_x_column]])))
    y <- suppressWarnings(as.numeric(as.character(tab[[csv_y_column]])))
    if (any(!is.finite(x) | !is.finite(y)))
      stop("Background CSV contains missing or non-numeric coordinates.")
    # NULL means these CSV coordinates already use the CURRENT predictor CRS;
    # for lon/lat or another CRS, explicitly set background_csv_crs.
    input_crs <- if (is.null(csv_crs)) target_crs else sf::st_crs(csv_crs)
    if (is.na(input_crs)) stop("background_csv_crs is invalid.")
    pts <- sf::st_as_sf(data.frame(x=x, y=y), coords=c("x", "y"), crs=input_crs)
  } else if (identical(ext, "gpkg")) {
    if (is.null(gpkg_layer)) {
      layers <- sf::st_layers(path)$name
      if (length(layers) != 1L)
        stop("Background GPKG has multiple layers; specify background_gpkg_layer.")
      gpkg_layer <- layers[[1]]
    }
    pts <- sf::st_read(path, layer=gpkg_layer, quiet=TRUE)
    if (!nrow(pts)) stop("Background GPKG layer contains no points.")
    if (!all(as.character(sf::st_geometry_type(pts)) == "POINT"))
      stop("Background GPKG must contain only POINT geometries.")
    if (is.na(sf::st_crs(pts)))
      stop("Background GPKG has no CRS; assign its true CRS before importing.")
    if (any(sf::st_is_empty(pts)))
      stop("Background GPKG contains empty geometries.")
  } else {
    stop("Fixed background input must be a .csv or .gpkg file, not: ", ext)
  }

  pts <- sf::st_transform(pts, target_crs)
  xy <- sf::st_coordinates(pts)[,1:2,drop=FALSE]
  if (any(!is.finite(xy)))
    stop("Background coordinates are non-finite after CRS transformation.")
  ids <- terra::cellFromXY(ref, xy)
  if (anyNA(ids))
    stop(sum(is.na(ids)), " background point(s) fall outside the current predictor grid.")
  if (anyDuplicated(ids))
    stop("Multiple supplied backgrounds fall in the same current raster cell (",
         sum(duplicated(ids)), " duplicates). Fixed sampling requires unique cells.")
  # Preserve the exact set of eligible current-grid cells; the saved/returned
  # background CSV and GPKG use the centers of those cells for reproducibility.
  centers <- terra::xyFromCell(ref, ids)
  data.frame(raster_cell=as.numeric(ids), x=centers[,1], y=centers[,2])
}
