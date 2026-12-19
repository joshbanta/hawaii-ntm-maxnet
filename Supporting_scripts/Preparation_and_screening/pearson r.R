# Pearson correlation analysis for all raster files in the working directory
# Includes option to use all cells or a random subset of cells

pkgs <- c("terra", "readr")
to_install <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(to_install) > 0) install.packages(to_install)

library(terra)
library(readr)

# -----------------------------
# 1. User settings
# -----------------------------

input_dir <- getwd()

output_dir <- file.path(input_dir, "pearson_correlation_results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Raster file types to include
raster_extensions <- c(
  "tif", "tiff", "asc", "bil", "grd", "img", "vrt"
)

# Use all complete raster cells?
# TRUE = use all cells
# FALSE = use random subset
use_all_cells <- TRUE

# Number of cells to sample if use_all_cells = FALSE
sample_size <- 10000

# Random seed for repeatable sampling
set.seed(123)

# -----------------------------
# 2. Find raster files
# -----------------------------

raster_pattern <- paste0("\\.(", paste(raster_extensions, collapse = "|"), ")$")

raster_files <- list.files(
  input_dir,
  pattern = raster_pattern,
  full.names = TRUE,
  recursive = FALSE,
  ignore.case = TRUE
)

if (length(raster_files) < 2) {
  stop("Fewer than two raster files were found. Pearson correlation requires at least two rasters.")
}

cat("\nRaster files found:\n")
print(basename(raster_files))

# -----------------------------
# 3. Read rasters
# -----------------------------

r <- terra::rast(raster_files)

# Make names that work for both single-layer and multi-layer files
new_names <- character(0)

for (f in raster_files) {
  
  temp_r <- terra::rast(f)
  base_name <- tools::file_path_sans_ext(basename(f))
  
  if (terra::nlyr(temp_r) == 1) {
    new_names <- c(new_names, base_name)
  } else {
    new_names <- c(
      new_names,
      paste0(base_name, "_layer_", seq_len(terra::nlyr(temp_r)))
    )
  }
}

names(r) <- make.names(new_names, unique = TRUE)

cat("\nRaster stack:\n")
print(r)

# -----------------------------
# 4. Check raster geometry
# -----------------------------

same_geom <- all(sapply(2:terra::nlyr(r), function(i) {
  terra::compareGeom(r[[1]], r[[i]], stopOnError = FALSE)
}))

if (!same_geom) {
  stop(
    "The rasters do not have the same extent, resolution, CRS, or alignment. ",
    "Project/resample/crop them to the same grid before running correlation."
  )
}

# -----------------------------
# 5. Extract raster values
# -----------------------------

if (use_all_cells) {
  
  cat("\nUsing ALL complete raster cells...\n")
  
  raster_values <- terra::as.data.frame(
    r,
    na.rm = TRUE
  )
  
} else {
  
  cat("\nUsing RANDOM SAMPLE of raster cells...\n")
  
  raster_values <- terra::spatSample(
    r,
    size = sample_size,
    method = "random",
    na.rm = TRUE,
    as.df = TRUE,
    values = TRUE
  )
  
  raster_values <- raster_values[, names(r), drop = FALSE]
  raster_values <- na.omit(raster_values)
}

if (nrow(raster_values) < 3) {
  stop("Too few complete raster cells were available for Pearson correlation.")
}

# Remove zero-variance layers
zero_var <- names(raster_values)[
  sapply(raster_values, function(x) var(x, na.rm = TRUE) == 0)
]

if (length(zero_var) > 0) {
  cat("\nRemoving zero-variance layers:\n")
  print(zero_var)
  raster_values <- raster_values[, !names(raster_values) %in% zero_var, drop = FALSE]
}

if (ncol(raster_values) < 2) {
  stop("Fewer than two usable raster layers remain after removing zero-variance layers.")
}

# -----------------------------
# 6. Pearson correlation analysis
# -----------------------------

cor_matrix <- cor(
  raster_values,
  method = "pearson",
  use = "complete.obs"
)

# -----------------------------
# 7. Convert matrix to pairwise table
# -----------------------------

cor_table <- as.data.frame(as.table(cor_matrix))
names(cor_table) <- c("variable_1", "variable_2", "pearson_r")

# Remove self-correlations
cor_table <- cor_table[cor_table$variable_1 != cor_table$variable_2, ]

# Keep each pair only once
cor_table$pair_id <- apply(
  cor_table[, c("variable_1", "variable_2")],
  1,
  function(x) paste(sort(x), collapse = "___")
)

cor_table <- cor_table[!duplicated(cor_table$pair_id), ]
cor_table$pair_id <- NULL

# Add absolute correlation
cor_table$abs_pearson_r <- abs(cor_table$pearson_r)

# Sort strongest correlations first
cor_table <- cor_table[order(-cor_table$abs_pearson_r), ]

# -----------------------------
# 8. Save results
# -----------------------------

write.csv(
  cor_matrix,
  file = file.path(output_dir, "pearson_correlation_matrix.csv"),
  row.names = TRUE
)

write_csv(
  cor_table,
  file.path(output_dir, "pearson_correlation_pairwise_table.csv")
)

write_csv(
  raster_values,
  file.path(output_dir, "raster_values_used_for_correlation.csv")
)

# -----------------------------
# 9. Print summary
# -----------------------------

cat("\n=============================\n")
cat("Pearson correlation matrix\n")
cat("=============================\n")
print(round(cor_matrix, 3))

cat("\n=============================\n")
cat("Strongest pairwise correlations\n")
cat("=============================\n")
print(head(cor_table, 25))

cat("\nDone.\nResults saved to:\n", output_dir, "\n")