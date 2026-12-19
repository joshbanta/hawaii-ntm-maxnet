
# ============================================================
# SPLIT MULTILAYER GEOTIFF INTO INDIVIDUAL ASCII RASTERS
# Preserves original extent, resolution, and cell alignment
# ============================================================

# Install terra if necessary
if (!requireNamespace("terra", quietly = TRUE)) {
  install.packages("terra")
}
library(terra)

# 1. Find GeoTIFF files in the working directory
tif_files <- list.files(
  path = getwd(),
  pattern = "\\.(tif|tiff)$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(tif_files) == 0) {
  stop("No GeoTIFF files found in the working directory.")
}

if (length(tif_files) > 1) {
  stop("Multiple GeoTIFF files found. Leave only the target GeoTIFF in the working directory.")
}

# 2. Load the multilayer GeoTIFF
r <- rast(tif_files[1])

cat("Input file:", basename(tif_files[1]), "\n")
cat("Number of layers:", nlyr(r), "\n")
cat("Original extent:\n")
print(ext(r))
cat("Original resolution:\n")
print(res(r))

# ESRI ASCII requires square raster cells
if (!isTRUE(all.equal(res(r)[1], res(r)[2],
                      tolerance = 1e-10))) {
  stop("ASCII Grid cannot exactly preserve non-square cells.")
}

# 3. Create output directory
output_dir <- file.path(getwd(), "ASC_layers")
dir.create(output_dir, showWarnings = FALSE)

# 4. Export each layer separately
layer_names <- names(r)

# Clean filenames and ensure uniqueness
layer_names <- gsub("[^A-Za-z0-9_-]", "_", layer_names)
layer_names <- make.unique(layer_names, sep = "_")

for (i in seq_len(nlyr(r))) {
  
  output_file <- file.path(
    output_dir,
    paste0(layer_names[i], ".asc")
  )
  
  writeRaster(
    r[[i]],
    filename = output_file,
    filetype = "AAIGrid",
    NAflag = -9999,
    overwrite = TRUE
  )
  
  # 5. Verify extent, resolution, and dimensions
  check <- rast(output_file)
  
  if (!isTRUE(all.equal(
    as.vector(ext(check)),
    as.vector(ext(r)),
    tolerance = 1e-10
  ))) {
    stop("Extent mismatch in: ", output_file)
  }
  
  if (!isTRUE(all.equal(
    res(check), res(r),
    tolerance = 1e-10
  ))) {
    stop("Resolution mismatch in: ", output_file)
  }
  
  if (nrow(check) != nrow(r) ||
      ncol(check) != ncol(r)) {
    stop("Raster dimensions mismatch in: ", output_file)
  }
  
  cat(
    "[", i, "/", nlyr(r), "] Created: ",
    basename(output_file), "\n",
    sep = ""
  )
}

cat("\nSUCCESS: All layers exported and verified.\n")
cat("Output folder:", output_dir, "\n")
