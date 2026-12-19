# Hawaii component of the archived preparation script.
# Highest available resolution: 0.5 arc-minutes / 30 seconds

pkgs <- c("terra", "geodata")
to_install <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(to_install) > 0) install.packages(to_install)

library(terra)
library(geodata)

# -----------------------------
# 1. Set up folders
# -----------------------------

base_dir <- getwd()

dir_bioclim <- file.path(base_dir, "worldclim_bioclim")
dir_raw     <- file.path(dir_bioclim, "raw_download")

dir_hawaii      <- file.path(dir_bioclim, "hawaii_clipped")

dir.create(dir_raw, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_hawaii, recursive = TRUE, showWarnings = FALSE)

# 3. Download Hawaii bioclim layers
# -----------------------------
# The USA country download may return an empty raster for Hawaii,
# so use the WorldClim tile that covers Hawaii instead.

hawaii_ext <- terra::ext(-161, -154, 18, 23)

bioclim_hawaii_tile <- geodata::worldclim_tile(
  var = "bio",
  res = 0.5,
  lon = -157,
  lat = 20,
  path = dir_raw
)

bioclim_hawaii <- terra::crop(
  bioclim_hawaii_tile,
  hawaii_ext
)

out_file_hawaii <- file.path(
  dir_hawaii,
  "worldclim_bioclim_hawaii_30sec.tif"
)

terra::writeRaster(
  bioclim_hawaii,
  filename = out_file_hawaii,
  overwrite = TRUE
)

