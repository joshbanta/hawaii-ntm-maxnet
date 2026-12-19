# Hawaii component of the archived preparation script.
##Hawaii

# Download SPECTRE data for Hawaii using only a Hawaii bounding box

#install.packages(
#  "gecko",
#  dependencies = TRUE
#)

#install.packages("rbibutils")
pkgs <- c("terra", "gecko")
to_install <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(to_install) > 0) install.packages(to_install)

library(terra)
library(gecko)

# -----------------------------
# 1. Set up folders
# -----------------------------

base_dir <- getwd()

dir_spectre <- file.path(base_dir, "spectre")
dir_raw     <- file.path(dir_spectre, "raw_download")
dir_out     <- file.path(dir_spectre, "hawaii_clipped")

dir.create(dir_raw, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 2. Define Hawaii bounding box
# -----------------------------
# Approximate bounding box for the main Hawaiian Islands
# Longitude: -161 to -154
# Latitude:    18 to 23

hawaii_ext <- terra::ext(-161, -154, 18, 23)

# -----------------------------
# 3. Download SPECTRE layers
# -----------------------------

spectre_layers <- 1:21

spectre_hawaii <- gecko::spectre.area(
  index = spectre_layers,
  ext = hawaii_ext,
  res = 1,
  normalize = FALSE,
  filepath = file.path(dir_raw, "spectre_hawaii_bbox.tif")
)

# -----------------------------
# 4. Save output
# -----------------------------

out_file <- file.path(dir_out, "spectre_hawaii_bbox.tif")

writeRaster(
  spectre_hawaii,
  filename = out_file,
  overwrite = TRUE
)

# -----------------------------
# 5. Save citations
# -----------------------------

cit <- lapply(spectre_layers, gecko::spectre.citations)

citation_text <- unlist(cit)

writeLines(
  citation_text,
  con = file.path(dir_out, "spectre_layer_citations.txt")
)

# -----------------------------
# 6. Quick check
# -----------------------------

print(spectre_hawaii)
plot(spectre_hawaii[[2]], main = names(spectre_hawaii)[2])

cat("\nDone.\nSaved Hawaii SPECTRE raster to:\n", out_file, "\n")


