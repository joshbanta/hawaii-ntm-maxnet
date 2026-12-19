library(terra)
library(geodata)

## =========================
## USER SETTINGS
## =========================

template_file <- "spectre_hawaii_bbox.tif"

output_folder <- "hawaii_bioclim_ascii"

download_folder <- "worldclim_downloads"

## =========================
## SETUP
## =========================

dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)
dir.create(download_folder, showWarnings = FALSE, recursive = TRUE)

template <- rast(template_file)

## If template has no CRS, assume EPSG:4326
if (is.na(crs(template)) || crs(template) == "") {
  crs(template) <- "EPSG:4326"
}

## =========================
## DOWNLOAD ONLY NEEDED WORLDCLIM 30s BIOCLIM TILES
## =========================

template_4326 <- project(template, "EPSG:4326")
template_ext <- ext(template_4326)

xseq <- seq(xmin(template_ext), xmax(template_ext), length.out = 3)
yseq <- seq(ymin(template_ext), ymax(template_ext), length.out = 3)

tile_points <- expand.grid(lon = xseq, lat = yseq)

bio_list <- list()

for (i in seq_len(nrow(tile_points))) {
  
  message("Downloading/checking WorldClim tile for lon = ",
          tile_points$lon[i], ", lat = ", tile_points$lat[i])
  
  bio_list[[i]] <- geodata::worldclim_tile(
    var = "bio",
    res = 0.5,   ## 0.5 arc-minutes = 30 arc-seconds
    lon = tile_points$lon[i],
    lat = tile_points$lat[i],
    path = download_folder
  )
}

bio_files <- unique(unlist(lapply(bio_list, sources)))
bio_list <- lapply(bio_files, rast)

if (length(bio_list) == 1) {
  bio <- bio_list[[1]]
} else {
  bio <- do.call(mosaic, bio_list)
}

bio <- crop(bio, ext(project(template, "EPSG:4326")))

## =========================
## PROJECT, MATCH TEMPLATE, AND WRITE
## =========================

for (i in 1:nlyr(bio)) {
  
  message("Processing layer: ", names(bio)[i])
  
  bio_one <- bio[[i]]
  
  ## Project directly to the exact original template grid
  bio_one_matched <- project(
    bio_one,
    template,
    method = "bilinear"
  )
  
  ## Force exact template metadata
  ext(bio_one_matched) <- ext(template)
  crs(bio_one_matched) <- crs(template)
  
  compareGeom(
    bio_one_matched,
    template,
    stopOnError = TRUE
  )
  
  out_file <- file.path(
    output_folder,
    paste0(names(bio)[i], ".asc")
  )
  
  writeRaster(
    bio_one_matched,
    filename = out_file,
    filetype = "AAIGrid",
    overwrite = TRUE,
    NAflag = -9999
  )
  
  message("Wrote: ", out_file)
}

message("Done. ASCII rasters written to: ", output_folder)