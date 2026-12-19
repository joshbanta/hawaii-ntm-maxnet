# =============================================================================
# FILE-BACKED ENVIRONMENTAL PREDICTOR INPUTS — ESRI ASCII and (MULTIBAND) GEOTIFF
# =============================================================================
# A directory may contain single-band .asc/.tif/.tiff files, multiband
# .tif/.tiff files, or a mixture. Every raster BAND becomes one predictor.
# This never reads the full raster grid into RAM or creates a converted raster.
#
# Naming policy:
#   Single-band file: its filename stem, as in previous script versions.
#   Multiband TIFF with meaningful GDAL band descriptions: those band names.
#   Only one multiband TIFF in folder, with generic band labels: band1, band2,
#       etc., IN FILE BAND ORDER (current and future can have different filenames).
#   Mixed inputs / multiple multiband TIFFs with generic labels:
#       <filename>_band1, <filename>_band2, etc.
#   Optional band_names override: the ordered names of the ONE multiband file
#       in a given directory (can differ from its original GDAL band labels).
# Duplicate final predictor names are an error, not silently uniquified.
# =============================================================================

maxent_generic_band_name <- function(label, stem, i) {
  # Strip separators so that lyr.1, lyr_1, lyr1 etc. are equivalent.
  compact <- function(s) tolower(gsub("[^A-Za-z0-9]", "", as.character(s)))
  z <- compact(label)
  st <- compact(stem)
  z %in% c(paste0("lyr", i), paste0("layer", i),
           paste0("band", i), paste0("b", i), paste0("x", i),
           paste0(st, i), paste0(st, "band", i), paste0(st, "lyr", i),
           paste0(st, "layer", i))
}

read_predictor_directory <- function(directory, required = TRUE,
                                     manifest_file = NULL, band_names = NULL) {
  if (!dir.exists(directory)) {
    if (isTRUE(required)) stop("Predictor directory not found: ", directory)
    return(NULL)
  }
  files <- list.files(directory, pattern = "\\.(asc|tif|tiff)$",
                      ignore.case = TRUE, full.names = TRUE)
  if (!length(files)) {
    if (isTRUE(required))
      stop("No .asc/.tif/.tiff predictor files in: ", directory)
    return(NULL)
  }
  files <- sort(files)
  stems <- tools::file_path_sans_ext(basename(files))
  # Keep backward-compatible GeoTIFF precedence for same-named .asc/.tif;
  # never allow the duplicate format to become an unintended extra predictor.
  priority <- ifelse(grepl("\\.tif$", files, ignore.case = TRUE), 1L,
              ifelse(grepl("\\.tiff$", files, ignore.case = TRUE), 2L, 3L))
  ord <- order(tolower(stems), priority, basename(files))
  files <- files[ord]
  stems <- stems[ord]
  skipped <- duplicated(tolower(stems))
  if (any(skipped)) {
    message("Input: preferring GeoTIFF when more than one file shares a stem; ",
            "ignoring: ", paste(basename(files[skipped]), collapse = ", "))
    files <- files[!skipped]
    stems <- stems[!skipped]
  }

  # Count multiband files without reading raster values; this determines
  # whether generic band labels can be independent of a file's basename.
  sources <- vector("list", length(files))
  bands_per_file <- integer(length(files))
  original_crs <- character(length(files))
  effective_crs <- character(length(files))
  original_epsg <- rep(NA_character_,length(files))
  effective_epsg <- rep(NA_character_,length(files))
  crs_source <- character(length(files))
  crs_label <- function(value) {
    if (!is.character(value) || length(value)!=1L || is.na(value) || !nzchar(value))
      return(list(epsg=NA_character_,label='MISSING'))
    info <- tryCatch(sf::st_crs(value),error=function(e) NA)
    if (is.na(info)) return(list(epsg=NA_character_,label='INVALID'))
    code <- suppressWarnings(as.integer(info$epsg))
    epsg <- if (length(code)==1L && is.finite(code)) paste0('EPSG:',code) else NA_character_
    list(epsg=epsg,label=if (!is.na(epsg)) epsg else 'Defined CRS without EPSG code')
  }
  for (i in seq_along(files)) {
    sources[[i]] <- tryCatch(terra::rast(files[i]), error = function(e) {
      stop("Cannot open predictor raster '", files[i], "': ",
           conditionMessage(e), call. = FALSE)
    })
    bands_per_file[i] <- terra::nlyr(sources[[i]])
    if (!is.finite(bands_per_file[i]) || bands_per_file[i] < 1L)
      stop("Input contains no raster bands: ", files[i])
    original <- crs_label(terra::crs(sources[[i]]))
    original_crs[i] <- original$label
    original_epsg[i] <- original$epsg
    crs_source[i] <- 'embedded_raster_metadata'
    if (!nzchar(terra::crs(sources[[i]]))) {
      if (is.null(missing_predictor_crs) ||
          !is.character(missing_predictor_crs) ||
          length(missing_predictor_crs) != 1L ||
          is.na(missing_predictor_crs) || !nzchar(missing_predictor_crs)) {
        stop("Predictor raster '", basename(files[i]), "' lacks CRS metadata. ",
             "Set missing_predictor_crs to its KNOWN original CRS. ",
             "Never assign the KDE projection to environmental layers.")
      }
      warning("Missing CRS on ", basename(files[i]), "; assuming ",
              missing_predictor_crs, ". Verify that this is correct.", call. = FALSE)
      if (is.na(sf::st_crs(missing_predictor_crs)))
        stop("Invalid missing_predictor_crs; supply the verified actual CRS.")
      terra::crs(sources[[i]]) <- missing_predictor_crs
      crs_source[i] <- 'explicit_missing_predictor_crs_assignment'
    }
    effective <- crs_label(terra::crs(sources[[i]]))
    effective_crs[i] <- effective$label
    effective_epsg[i] <- effective$epsg
    if (any(terra::inMemory(sources[[i]])))
      warning("Input appears to be held in memory: ", basename(files[i]),
              ". File-backed rasters are recommended.", call. = FALSE)
  }
  multi_files <- which(bands_per_file > 1L)
  if (!is.null(band_names)) {
    if (length(multi_files) > 0L && length(multi_files) != 1L)
      stop("multiband_band_names can be set only when EACH predictor directory ",
           "has exactly one multiband TIFF. Otherwise embed band descriptions ",
           "in GeoTIFFs or use separate named single-band files.")
    if (length(multi_files) == 1L &&
        (!is.character(band_names) || length(band_names) !=
         bands_per_file[multi_files] || anyNA(band_names) ||
         any(!nzchar(trimws(band_names)))))
      stop("multiband_band_names must provide exactly ",
           bands_per_file[multi_files], " nonblank predictor names, ",
           "in band order, for ", basename(files[multi_files]), ".")
  }

  # Fail at the first geometrically incompatible layer. Matching current and
  # future *predictor names* is checked separately by the controller.
  ref <- sources[[1]][[1]]
  for (i in seq_along(sources)) {
    ok <- tryCatch(terra::compareGeom(ref, sources[[i]], stopOnError = TRUE),
                   error = function(e) {
                     stop("Predictor grid mismatch in ", basename(files[i]),
                          " (CRS, extent, rows, columns or resolution). ",
                          "All rasters within current/ or within future/ ",
                          "must share an identical grid. ", conditionMessage(e),
                          call. = FALSE)
                   })
    if (!isTRUE(ok)) stop("Incompatible grid: ", files[i])
  }

  final_names <- character(0)
  mapping <- vector("list", length(files))
  sole_unnamed_stack <- length(files) == 1L && length(multi_files) == 1L
  for (i in seq_along(files)) {
    nb <- bands_per_file[i]
    old <- as.character(names(sources[[i]]))
    if (length(old) != nb) old <- rep("", nb)
    if (nb == 1L) {
      new <- stems[i]
      how <- "filename"
    } else if (!is.null(band_names)) {
      new <- band_names
      how <- rep("explicit_multiband_band_names", nb)
    } else {
      generic <- vapply(seq_len(nb), function(j) {
        is.na(old[j]) || !nzchar(trimws(old[j])) ||
          maxent_generic_band_name(old[j], stems[i], j)
      }, logical(1))
      new <- old
      if (all(generic) && sole_unnamed_stack) {
        new <- paste0("band", seq_len(nb))
        how <- rep("band_position", nb)
        warning("The ", nb, " bands of ", basename(files[i]),
                " have no descriptive names; using band1..band", nb,
                " in file order. Current/future must contain bands in ",
                "the SAME scientific variable order. Set multiband_band_names ",
                "to assign bio1, bio12, biome, etc. explicitly.", call. = FALSE)
      } else {
        if (any(generic)) new[generic] <- paste0(stems[i], "_band", which(generic))
        how <- ifelse(generic, "filename_band_position", "band_description")
        if (any(generic))
          message("Generic band labels in ", basename(files[i]),
                  " were assigned file-based names; see input_predictors_*.csv")
      }
    }
    new <- trimws(as.character(new))
    new <- make.names(new)
    # Keep every name explicit; make.names(..., unique=TRUE) would silently
    # hide duplicate predictors and break current/future consistency.
    if (anyDuplicated(new))
      stop("Duplicate band names inside ", basename(files[i]), ": ",
           paste(unique(new[duplicated(new)]), collapse = ", "),
           ". Supply unique GDAL descriptions or multiband_band_names.")
    names(sources[[i]]) <- new
    final_names <- c(final_names, new)
    mapping[[i]] <- data.frame(
      predictor = new,
      source_file = normalizePath(files[i], winslash = "/", mustWork = TRUE),
      input_format = if (grepl("\\.asc$", files[i], ignore.case = TRUE))
        "ESRI_ASCII" else "GeoTIFF",
      band_number = seq_len(nb),
      bands_in_file = rep(nb, nb),
      original_band_name = old,
      naming_rule = how,
      original_crs = rep(original_crs[i], nb),
      effective_crs = rep(effective_crs[i], nb),
      original_epsg = rep(original_epsg[i], nb),
      effective_epsg = rep(effective_epsg[i], nb),
      crs_source = rep(crs_source[i], nb),
      stringsAsFactors = FALSE)
  }
  if (anyDuplicated(final_names)) {
    dup <- unique(final_names[duplicated(final_names)])
    where <- do.call(rbind, mapping)
    rows <- where[where$predictor %in% dup, , drop = FALSE]
    stop("Duplicate predictor name(s) across input files/bands: ",
         paste(dup, collapse = ", "), ". Conflicts: ",
         paste(paste0(basename(rows$source_file), " band ", rows$band_number),
               collapse = "; "), ". Rename source files or band descriptions.")
  }

  predictors <- sources[[1]]
  if (length(sources) > 1L) {
    for (i in 2:length(sources)) predictors <- c(predictors, sources[[i]])
  }
  names(predictors) <- final_names
  if (terra::nlyr(predictors) != length(final_names))
    stop("Internal error: final predictor count differs from the file band count")
  if (!is.null(manifest_file)) {
    dir.create(dirname(manifest_file), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(do.call(rbind, mapping), manifest_file, row.names = FALSE)
  }
  message("Input ", basename(normalizePath(directory, winslash = "/")), ": ",
          length(final_names), " predictor bands from ", length(files),
          " file(s); ", length(multi_files), " multiband file(s). Names: ",
          paste(final_names, collapse = ", "))
  predictors
}
