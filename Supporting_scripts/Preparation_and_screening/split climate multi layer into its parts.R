library(terra)

## =========================
## USER SETTINGS
## =========================

in_file <- "worldclim_bioclim_hawaii_30sec.tif"

out_dir <- "worldclim_bioclim_hawaii_30sec_split"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## =========================
## READ MULTI-LAYER RASTER
## =========================

r <- rast(in_file)

print(r)

## =========================
## ASSIGN BIOCLIM NAMES IF NEEDED
## =========================

if (nlyr(r) == 19) {
  names(r) <- paste0("bio", 1:19)
}

print(names(r))

## =========================
## SPLIT AND SAVE EACH LAYER
## =========================

for (i in 1:nlyr(r)) {
  
  layer_name <- names(r)[i]
  
  out_file <- file.path(
    out_dir,
    paste0(layer_name, ".tif")
  )
  
  writeRaster(
    r[[i]],
    filename = out_file,
    overwrite = TRUE
  )
  
  cat("Saved:", out_file, "\n")
}

cat("\nDone.\nSaved", nlyr(r), "individual raster files to:\n", out_dir, "\n")