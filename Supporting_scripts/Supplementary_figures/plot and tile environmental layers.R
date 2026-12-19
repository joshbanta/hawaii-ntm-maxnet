library(terra)
library(fields)
library(magick)
library(tools)

## =========================
## USER SETTINGS
## =========================

input_folder <- getwd()

out_csv <- "raster_panel_key.csv"
combined_tif <- "combined_raster_maps_2xn.tif"
combined_pdf <- "combined_raster_maps_2xn.pdf"

## individual panel TIFF settings
panel_width_in <- 8
panel_height_in <- 6
panel_res <- 600

## tiling settings
tile_columns <- 2
tile_panel_width <- 1800

## number of colors in the continuous ramp
n_colors <- 200

## raster file types to include
raster_pattern <- "\\.(tif|tiff|asc|img|grd)$"

## =========================
## COMMON COLOR RAMP
## A uses this ramp
## B-D use the inverted version
## =========================

base_palette_fun <- function(n) {
  colorRampPalette(c(
    "#2c7bb6",
    "#00a6ca",
    "#00ccbc",
    "#90eb9d",
    "#ffff8c",
    "#f9d057",
    "#f29e2e",
    "#e76818",
    "#d7191c"
  ))(n)
}

inverted_palette_fun <- function(n) {
  rev(base_palette_fun(n))
}

## =========================
## FIND RASTER FILES
## =========================

raster_files <- list.files(
  path = input_folder,
  pattern = raster_pattern,
  full.names = TRUE,
  ignore.case = TRUE
)

## exclude outputs if script is re-run
raster_files <- raster_files[
  !grepl("_panel\\.tif$", basename(raster_files), ignore.case = TRUE)
]

raster_files <- raster_files[
  !basename(raster_files) %in% c(
    combined_tif,
    combined_pdf
  )
]

raster_files <- sort(raster_files)

if (length(raster_files) == 0) {
  stop("No raster files were found in the working directory.")
}

panel_labels <- LETTERS[seq_along(raster_files)]

if (length(raster_files) > length(LETTERS)) {
  stop("Too many rasters for automatic panel labels.")
}

## =========================
## WRITE PANEL KEY CSV
## =========================

panel_key <- data.frame(
  panel = panel_labels,
  raster_file = basename(raster_files),
  stringsAsFactors = FALSE
)

write.csv(
  panel_key,
  out_csv,
  row.names = FALSE
)

print(panel_key)

## =========================
## FUNCTION TO MAKE ONE PANEL TIFF
## =========================

make_panel_tif <- function(raster_file, panel_label, palette_fun) {
  
  r <- rast(raster_file)
  
  ## if multilayer, use first layer
  if (nlyr(r) > 1) {
    r <- r[[1]]
  }
  
  r_min <- as.numeric(global(r, "min", na.rm = TRUE)[1, 1])
  r_max <- as.numeric(global(r, "max", na.rm = TRUE)[1, 1])
  
  if (!is.finite(r_min) || !is.finite(r_max)) {
    stop(paste("Raster has no finite values:", basename(raster_file)))
  }
  
  ## protect against constant rasters
  if (r_min == r_max) {
    r_max <- r_min + 1e-6
  }
  
  color_palette <- palette_fun(n_colors)
  
  breaks <- seq(r_min, r_max, length.out = n_colors + 1)
  
  tick_vals <- pretty(c(r_min, r_max), n = 5)
  tick_vals <- tick_vals[
    tick_vals >= r_min & tick_vals <= r_max
  ]
  
  out_panel_tif <- file.path(
    input_folder,
    paste0(
      panel_label, "_",
      file_path_sans_ext(basename(raster_file)),
      "_panel.tif"
    )
  )
  
  tiff(
    filename = out_panel_tif,
    width = panel_width_in,
    height = panel_height_in,
    units = "in",
    res = panel_res,
    compression = "lzw"
  )
  
  par(
    mar = c(0.4, 0.4, 0.4, 7.0),
    xaxs = "i",
    yaxs = "i"
  )
  
  plot(
    r,
    col = color_palette,
    breaks = breaks,
    legend = FALSE,
    axes = FALSE,
    box = FALSE,
    main = ""
  )
  
  box()
  
  e <- ext(r)
  
  text(
    x = e[1] + 0.04 * (e[2] - e[1]),
    y = e[4] - 0.05 * (e[4] - e[3]),
    labels = panel_label,
    font = 2,
    cex = 2.2,
    adj = c(0, 1)
  )
  
  fields::image.plot(
    legend.only = TRUE,
    col = color_palette,
    zlim = c(r_min, r_max),
    breaks = breaks,
    horizontal = FALSE,
    smallplot = c(0.900, 0.925, 0.14, 0.86),
    legend.width = 3.8,
    axis.args = list(
      at = tick_vals,
      labels = format(
        tick_vals,
        digits = 4,
        trim = TRUE,
        scientific = FALSE
      ),
      las = 1,
      cex.axis = 0.85
    )
  )
  
  dev.off()
  
  return(out_panel_tif)
}

## =========================
## MAKE INDIVIDUAL PANEL TIFFS
## A keeps original ramp
## B-D use inverted ramp
## =========================

panel_tif_files <- vector("character", length(raster_files))

for (i in seq_along(raster_files)) {
  
  current_palette_fun <- if (i == 1) {
    base_palette_fun
  } else {
    inverted_palette_fun
  }
  
  panel_tif_files[i] <- make_panel_tif(
    raster_file = raster_files[i],
    panel_label = panel_labels[i],
    palette_fun = current_palette_fun
  )
}

## update CSV with panel TIFF names
panel_key$panel_tif <- basename(panel_tif_files)

write.csv(
  panel_key,
  out_csv,
  row.names = FALSE
)

## =========================
## TILE TIFFS INTO A 2-COLUMN LAYOUT
## =========================

panel_imgs <- lapply(panel_tif_files, image_read)

panel_imgs <- lapply(panel_imgs, function(img) {
  image_resize(img, paste0(tile_panel_width, "x"))
})

## if odd number of panels, add a blank panel
if (length(panel_imgs) %% tile_columns != 0) {
  
  info1 <- image_info(panel_imgs[[1]])
  
  blank_img <- image_blank(
    width = info1$width,
    height = info1$height,
    color = "white"
  )
  
  panel_imgs[[length(panel_imgs) + 1]] <- blank_img
}

row_starts <- seq(1, length(panel_imgs), by = tile_columns)

row_imgs <- lapply(row_starts, function(i) {
  image_append(
    image_join(panel_imgs[i:(i + tile_columns - 1)]),
    stack = FALSE
  )
})

final_img <- image_append(
  image_join(row_imgs),
  stack = TRUE
)

## =========================
## SAVE TILED OUTPUTS
## =========================

image_write(
  final_img,
  path = file.path(input_folder, combined_tif),
  format = "tiff"
)

image_write(
  final_img,
  path = file.path(input_folder, combined_pdf),
  format = "pdf"
)