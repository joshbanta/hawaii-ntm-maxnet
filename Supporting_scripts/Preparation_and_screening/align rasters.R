# Hawaii component of the archived preparation script.
library(terra)
bioclim <- rast("worldclim_bioclim_hawaii_30sec.tif")
target_rast <- bioclim
# -----------------------------
# 1. Existing raster to match
# -----------------------------

print(target_rast)

cat("\nTarget CRS:\n")
print(crs(target_rast))

cat("\nTarget resolution:\n")
print(res(target_rast))

# -----------------------------
# 2. Find SPECTRE tif files
# -----------------------------

input_dir <- getwd()

spectre_files <- list.files(
  input_dir,
  pattern = "spectre.*\\.tif$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(spectre_files) == 0) {
  stop("No tif files containing 'spectre' were found in the working directory.")
}

cat("\nSPECTRE files found:\n")
print(basename(spectre_files))

# -----------------------------
# 3. Import SPECTRE rasters
# -----------------------------
# SPECTRE tif files are multi-layer rasters.

spectre_rasters <- rast(spectre_files)

names(spectre_rasters) <- paste0(
  "spectre_layer_",
  seq_len(nlyr(spectre_rasters))
)

cat("\nImported raster stack:\n")
print(spectre_rasters)

# -----------------------------
# 4. Match CRS, extent,
#    resolution, and alignment
# -----------------------------
# SPECTRE variables are continuous,
# so bilinear interpolation is appropriate.

spectre_matched <- terra::project(
  spectre_rasters,
  target_rast,
  method = "bilinear"
)

# -----------------------------
# 5. Save matched rasters
# -----------------------------

output_dir <- file.path(input_dir, "spectre_matched_to_target")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

for (i in 1:nlyr(spectre_matched)) {
  
  out_file <- file.path(
    output_dir,
    paste0(names(spectre_matched)[i], "_matched.tif")
  )
  
  writeRaster(
    spectre_matched[[i]],
    filename = out_file,
    overwrite = TRUE,
    gdal = c("COMPRESS=LZW")
  )
  
  cat("Saved:", out_file, "\n")
}

# -----------------------------
# 6. Quick check
# -----------------------------

print(spectre_matched)

plot(
  spectre_matched[[3]],
  main = names(spectre_matched)[3]
)

cat(
  "\nDone.\nMatched SPECTRE rasters saved to:\n",
  output_dir,
  "\n"
)
