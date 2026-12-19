# Per-fold landscape summaries. These statistics describe CURRENT prediction
# raster cells. Thresholds come ONLY from this fold's TRAINING occurrences.
# The fixed raster footprint is not cropped to a withheld spatial block.
# Actual cell surface areas (km2) are computed by terra::cellSize.

maxent_raster_median_large <- function(r, n_valid, vmin, vmax,
                                       chunk_cells = 200000L,
                                       buffer_limit = 100000L) {
  if (vmin == vmax) return(vmin)
  chunk_rows <- max(1L, as.integer(floor(chunk_cells / terra::ncol(r))))
  nrows <- terra::nrow(r)
  seq_rows <- seq.int(1L, nrows, by=chunk_rows)
  terra::readStart(r)
  on.exit(terra::readStop(r), add=TRUE)
  for_each <- function(f) {
    for (row in seq_rows) {
      z <- as.numeric(terra::readValues(r, row=row,
                           nrows=min(chunk_rows, nrows-row+1L), mat=FALSE))
      z <- z[is.finite(z)]
      if (length(z)) f(z)
    }
  }
  kth <- function(k) {
    lo <- vmin - max(1e-13, abs(vmin)*1e-12)
    hi <- vmax + max(1e-13, abs(vmax)*1e-12)
    for (step in seq_len(16L)) {
      if (hi <= lo) return(lo)
      n_bins <- 2048L
      bins <- numeric(n_bins)
      same_value <- NA_real_; all_same <- TRUE
      for_each(function(z) {
        z <- z[z >= lo & z <= hi]
        if (!length(z)) return(invisible(NULL))
        if (!is.finite(same_value)) same_value <<- z[1L]
        if (any(z != same_value)) all_same <<- FALSE
        b <- pmax.int(1L, pmin.int(n_bins,
          as.integer(floor((z-lo)/(hi-lo)*n_bins))+1L))
        bins <<- bins + tabulate(b, nbins=n_bins)
      })
      if (all_same && is.finite(same_value)) return(same_value)
      cc <- cumsum(bins)
      target <- which(cc >= k)[1L]
      if (is.na(target)) stop('Median rank not found in streamed histogram')
      before <- if (target > 1L) cc[target-1L] else 0
      count <- bins[target]
      old_lo <- lo; span <- hi-lo
      lo <- old_lo + (target-1L)/n_bins*span
      hi <- old_lo + target/n_bins*span
      k <- k - before
      if (count <= buffer_limit) {
        vals <- numeric(0)
        for_each(function(z) {
          sel <- z[z >= lo & z <= hi]
          if (length(sel)) vals <<- c(vals, sel)
        })
        # Floating boundary checks. Rare endpoints may coincide exactly with
        # bin borders; use an additional histogram pass instead of guessing.
        if (length(vals) == count && k >= 1 && k <= length(vals))
          return(sort(vals, partial=as.integer(k))[as.integer(k)])
      }
    }
    stop('Cannot compute exact raster median within streaming precision')
  }
  k1 <- as.integer((n_valid + 1)/2)
  k2 <- as.integer((n_valid + 2)/2)
  if (k1 == k2) kth(k1) else (kth(k1)+kth(k2))/2
}

maxent_fold_range_metrics <- function(prediction_raster,
                                      training_10pct_threshold,
                                      training_max_sens_spec_threshold,
                                      chunk_cells=200000L) {
  pred <- if (inherits(prediction_raster,'SpatRaster')) prediction_raster else
    terra::rast(prediction_raster)
  if (terra::nlyr(pred) != 1L) stop('Expected one predicted cloglog band')
  crs <- terra::crs(pred)
  if (is.na(crs) || !nzchar(crs)) stop('No CRS for fold area metrics')
  t10 <- as.numeric(training_10pct_threshold)[1L]
  tss <- as.numeric(training_max_sens_spec_threshold)[1L]
  if (!is.finite(t10) || !is.finite(tss))
    stop('Training-derived suitability thresholds must be finite')
  area_file <- tempfile('maxent_cell_area_km2_',fileext='.tif')
  on.exit(unlink(area_file),add=TRUE)
  areas <- terra::cellSize(pred, unit='km', mask=FALSE,
                           filename=area_file, overwrite=TRUE)
  chunk_rows <- max(1L, as.integer(floor(chunk_cells/terra::ncol(pred))))
  nrows <- terra::nrow(pred)
  terra::readStart(pred); terra::readStart(areas)
  readers_open <- TRUE
  on.exit(if (readers_open) {terra::readStop(pred); terra::readStop(areas)},add=TRUE)
  count <- 0; total_area <- 0; area10 <- 0; area_tss <- 0
  small <- terra::ncell(pred) <= 1000000
  buffered <- if (small) numeric(0) else NULL
  minval <- Inf; maxval <- -Inf
  for (row in seq.int(1L,nrows,by=chunk_rows)) {
    nr <- min(chunk_rows,nrows-row+1L)
    z <- as.numeric(terra::readValues(pred,row=row,nrows=nr,mat=FALSE))
    a <- as.numeric(terra::readValues(areas,row=row,nrows=nr,mat=FALSE))
    ok <- is.finite(z) & is.finite(a) & a >= 0
    z <- z[ok]; a <- a[ok]
    if (!length(z)) next
    count <- count + length(z)
    minval <- min(minval,min(z)); maxval <- max(maxval,max(z))
    total_area <- total_area + sum(a)
    # Tenth-percentile suitability threshold: pixels >= training quantile.
    # Maximum-sensitivity-plus-specificity: strict >, identical to TSS.
    area10 <- area10 + sum(a[z >= t10])
    area_tss <- area_tss + sum(a[z > tss])
    if (small) buffered <- c(buffered,z)
  }
  terra::readStop(pred); terra::readStop(areas); readers_open <- FALSE
  # on.exit remains robust if an intermediate R error occurs.
  if (!count) stop('No valid current-condition prediction pixels to summarize')
  med <- if (small) stats::median(buffered) else
    maxent_raster_median_large(pred,count,minval,maxval,
                               chunk_cells=chunk_cells)
  data.frame(median_habitat_suitability=med,
    suitable_area_10pct_km2=area10,
    suitable_area_max_sens_spec_km2=area_tss,
    current_prediction_footprint_km2=total_area,
    n_current_prediction_cells=count)
}
