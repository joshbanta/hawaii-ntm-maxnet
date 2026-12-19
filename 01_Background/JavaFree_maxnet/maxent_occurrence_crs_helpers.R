# =============================================================================
# OCCURRENCE INPUTS AND TRANSPARENT CRS / SPATIAL COVERAGE AUDIT
# The occurrence CSV carries no CRS; the user must provide its actual CRS.
# GeoPackage POINT geometries use their embedded CRS. All CRS assignments
# are documented; no CRS is inferred from coordinate values.
# =============================================================================

maxent_crs_info <- function(crs_text) {
  if (length(crs_text) != 1L || is.na(crs_text) || !nzchar(crs_text))
    return(list(epsg = NA_character_, label = 'MISSING'))
  s <- tryCatch(sf::st_crs(crs_text), error = function(e) NA)
  if (is.na(s)) return(list(epsg = NA_character_, label = 'UNRECOGNIZED CRS'))
  epsg <- suppressWarnings(as.integer(s$epsg))
  epsg_text <- if (length(epsg) == 1L && is.finite(epsg))
    paste0('EPSG:', epsg) else NA_character_
  label <- if (!is.na(epsg_text)) epsg_text else {
    z <- s$input
    if (is.null(z) || length(z) != 1L || is.na(z) || !nzchar(z))
      'Valid CRS without identifiable EPSG code'
    else substr(z, 1L, 240L)
  }
  list(epsg = epsg_text, label = label)
}

maxent_read_occurrence_input <- function(input_format, occurrence_csv,
                                          occurrence_gpkg, occurrence_gpkg_layer,
                                          occurrence_csv_crs,
                                          occ_x_column, occ_y_column) {
  if (identical(input_format, 'csv')) {
    raw <- utils::read.csv(occurrence_csv, check.names = FALSE)
    if (ncol(raw) < 2L) stop('Occurrence CSV must have at least two columns.')
    if (is.null(occ_x_column)) occ_x_column <- names(raw)[1]
    if (is.null(occ_y_column)) occ_y_column <- names(raw)[2]
    if (!all(c(occ_x_column,occ_y_column) %in% names(raw)))
      stop('Occurrence coordinate CSV columns not found: ',
           paste(c(occ_x_column,occ_y_column),collapse=', '))
    crs_obj <- sf::st_crs(occurrence_csv_crs)
    if (is.na(crs_obj)) stop('Invalid occurrence_csv_crs: ', occurrence_csv_crs)
    full_xy <- cbind(suppressWarnings(as.numeric(raw[[occ_x_column]])),
                     suppressWarnings(as.numeric(raw[[occ_y_column]])))
    source_file <- occurrence_csv
    source_layer <- NA_character_
    crs_origin <- 'CSV: explicitly assigned occurrence_csv_crs'
  } else if (identical(input_format, 'gpkg')) {
    if (!is.null(occurrence_gpkg_layer) &&
        (!is.character(occurrence_gpkg_layer) || length(occurrence_gpkg_layer) != 1L ||
         is.na(occurrence_gpkg_layer)))
      stop('occurrence_gpkg_layer must be NULL or one valid layer name.')
    layers <- sf::st_layers(occurrence_gpkg)$name
    if (!length(layers)) stop('GeoPackage contains no vector layers: ', occurrence_gpkg)
    if (is.null(occurrence_gpkg_layer) || !nzchar(occurrence_gpkg_layer)) {
      if (length(layers) != 1L)
        stop('The GeoPackage contains multiple layers (',paste(layers,collapse=', '),
             '). Set occurrence_gpkg_layer to the POINT layer to use.')
      occurrence_gpkg_layer <- layers[[1L]]
    }
    if (!occurrence_gpkg_layer %in% layers)
      stop('No GeoPackage layer named ', occurrence_gpkg_layer,
           '. Available: ',paste(layers,collapse=', '))
    raw <- sf::st_read(occurrence_gpkg, layer = occurrence_gpkg_layer, quiet = TRUE)
    if (is.na(sf::st_crs(raw)))
      stop('GeoPackage occurrence layer has no defined CRS: ', occurrence_gpkg_layer,
           '. Define its actual CRS in a GIS before using it.')
    type <- as.character(sf::st_geometry_type(raw))
    bad_types <- unique(type[!type %in% c('POINT')])
    if (length(bad_types))
      stop('GeoPackage occurrence geometry must be POINT (one occurrence per feature); ',
           'found: ', paste(bad_types,collapse=', '),
           '. Convert multipoints to individual POINT features if necessary.')
    full_xy <- matrix(NA_real_,nrow=nrow(raw),ncol=2L)
    present <- which(!sf::st_is_empty(raw))
    if (length(present)) {
      coords <- sf::st_coordinates(raw[present,,drop=FALSE])
      if (nrow(coords) != length(present))
        stop('Could not extract exactly one coordinate pair per POINT feature.')
      full_xy[present,] <- coords[,1:2,drop=FALSE]
    }
    crs_obj <- sf::st_crs(raw)
    source_file <- occurrence_gpkg
    source_layer <- occurrence_gpkg_layer
    crs_origin <- 'GeoPackage: embedded layer CRS'
  } else stop('occurrence_input_format must be "csv" or "gpkg".')
  if (nrow(full_xy) < 1L) stop('Occurrence input has no records.')
  ok <- is.finite(full_xy[,1]) & is.finite(full_xy[,2])
  if (!any(ok)) stop('Occurrence input has no valid finite point coordinates.')
  table <- data.frame(x = full_xy[ok,1], y = full_xy[ok,2])
  points <- sf::st_as_sf(table, coords = c('x','y'), crs=crs_obj)
  list(table=table, points=points, input_count=nrow(full_xy),
       input_xy=full_xy, record_ids=which(ok), invalid_input_ids=which(!ok),
       source_file=source_file, source_layer=source_layer,
       crs=crs_obj, crs_origin=crs_origin)
}

maxent_write_input_crs_report <- function(results_directory, occurrence_input,
                                         occurrence_input_format,
                                         current_directory, future_directory,
                                         env_current, env_future,
                                         missing_predictor_crs,
                                         allow_future_crs_mismatch,
                                         occurrence_status) {
  read_manifest <- function(file) {
    if (file.exists(file))
      utils::read.csv(file, stringsAsFactors=FALSE,check.names=FALSE)
    else NULL
  }
  cur <- read_manifest(file.path(results_directory,'input_predictors_current.csv'))
  fut <- if (is.null(env_future)) NULL else
    read_manifest(file.path(results_directory,'input_predictors_future.csv'))
  source <- occurrence_input$source_file
  crs_o <- maxent_crs_info(occurrence_input$crs$wkt)
  crs_cur <- maxent_crs_info(terra::crs(env_current))
  crs_fut <- if (is.null(env_future))
    list(epsg=NA_character_,label='NOT PROVIDED') else
    maxent_crs_info(terra::crs(env_future))
  mismatched <- !is.null(env_future) &&
    !isTRUE(sf::st_crs(terra::crs(env_current)) == sf::st_crs(terra::crs(env_future)))
  entries <- list(data.frame(input_type='occurrences',
    source_file=normalizePath(source,winslash='/',mustWork=TRUE),
    layer=if (is.na(occurrence_input$source_layer)) '' else occurrence_input$source_layer,
    original_epsg=crs_o$epsg, effective_epsg=crs_o$epsg,
    crs_source=occurrence_input$crs_origin, original_crs=crs_o$label,
    effective_crs=crs_o$label,stringsAsFactors=FALSE))
  raster_rows <- function(d, kind) {
    if (is.null(d) || !nrow(d)) return(NULL)
    if (!all(c('source_file','band_number','original_crs','effective_crs',
               'original_epsg','effective_epsg','crs_source') %in% names(d)))
      stop('Raster input manifest is missing CRS audit columns. Re-run with the updated input helper.')
    d <- d[!duplicated(d$source_file),,drop=FALSE]
    data.frame(input_type=kind,source_file=d$source_file,layer='',
               original_epsg=d$original_epsg,effective_epsg=d$effective_epsg,
               crs_source=d$crs_source,original_crs=d$original_crs,
               effective_crs=d$effective_crs,stringsAsFactors=FALSE)
  }
  entries <- Filter(Negate(is.null), c(entries,
    list(raster_rows(cur,'current_raster'),raster_rows(fut,'future_raster'))))
  csv <- do.call(rbind,entries)
  utils::write.csv(csv,file.path(results_directory,'input_crs_report.csv'),row.names=FALSE,na='')
  x <- occurrence_input$input_xy
  n <- occurrence_input$input_count
  src_ids <- occurrence_input$record_ids
  full <- data.frame(record_number=seq_len(n),original_x=x[,1],original_y=x[,2],
                     status=occurrence_status,stringsAsFactors=FALSE)
  utils::write.csv(full,file.path(results_directory,'occurrence_record_validation.csv'),
                   row.names=FALSE,na='')
  levels <- c('retained','invalid_input_coordinates','outside_current_raster_extent',
              'duplicate_raster_cell','outside_study_area','missing_predictor_values')
  counts <- table(factor(occurrence_status, levels=levels))
  counts <- data.frame(status=names(counts),records=as.integer(counts),
                       stringsAsFactors=FALSE)
  utils::write.csv(counts,file.path(results_directory,'occurrence_validation_summary.csv'),
                   row.names=FALSE)
  lines <- c(
    'MAXENT INPUT CRS AND OCCURRENCE VALIDATION',
    paste('Occurrence source:', normalizePath(source,winslash='/',mustWork=TRUE)),
    paste('Occurrence format:',toupper(occurrence_input_format)),
    paste('Occurrence layer:',if (is.na(occurrence_input$source_layer)) '(CSV)' else occurrence_input$source_layer),
    paste('Occurrence CRS:',crs_o$label, '—', occurrence_input$crs_origin),
    paste('Current raster CRS:',crs_cur$label),
    paste('Future raster CRS:',crs_fut$label),
    paste('Current/future CRS mismatch:',if (mismatched) 'YES' else 'NO'),
    paste('Explicit future CRS mismatch override:',allow_future_crs_mismatch),
    paste('Missing raster CRS manual setting:',if (is.null(missing_predictor_crs))
      '(none)' else missing_predictor_crs),
    '', 'Raster source CRS audit (full details in input_crs_report.csv):',
    paste0('  ',basename(csv$source_file),' [',csv$input_type,']: ',
           csv$effective_crs, ' (',csv$crs_source,')'),
    '',paste('Original occurrence records:',n),
    paste('Valid coordinate records:',length(src_ids)),
    paste('Retained unique occurrence cells:',sum(occurrence_status=='retained')),
    '', 'Occurrence exclusion counts:',
    paste0('  ',counts$status,': ',counts$records),
    '', 'CRS SAFETY NOTES:',
    '  A CSV CRS is always user-declared, never auto-detected.',
    '  A GeoPackage CRS comes from its embedded spatial layer metadata.',
    '  Raster CRS metadata missing: explicit user setting only; never guessed.',
    '  Assigning a missing CRS changes the interpretation of coordinates, not cell positions.',
    '  Occurrence coordinates are transformed to CURRENT raster CRS; rasters are not reprojected.',
    '  A future grid can have a different extent or resolution if its CRS is appropriate.',
    '  Check the current/future variable meanings and units independently of CRS.'
  )
  writeLines(lines,file.path(results_directory,'input_crs_report.txt'))
  message('CRS/occurrence validation: ',file.path(results_directory,'input_crs_report.txt'))
  invisible(csv)
}
