# Generic VIF analysis for ALL raster subfolders
# in the working directory

pkgs <- c("terra", "usdm", "readr")

to_install <- pkgs[!pkgs %in% installed.packages()[, "Package"]]

if (length(to_install) > 0) {
  install.packages(to_install)
}

library(terra)
library(usdm)
library(readr)

# -----------------------------
# 1. User settings
# -----------------------------

base_dir <- getwd()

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

# VIF threshold
vif_threshold <- 10

# Random seed
set.seed(123)

# -----------------------------
# 2. Find all subfolders
# -----------------------------

subfolders <- list.dirs(
  base_dir,
  recursive = FALSE,
  full.names = TRUE
)

if (length(subfolders) == 0) {
  stop("No subfolders found in working directory.")
}

cat("\nSubfolders found:\n")
print(basename(subfolders))

# -----------------------------
# 3. Process each subfolder
# -----------------------------

for (input_dir in subfolders) {
  
  cat("\n====================================\n")
  cat("Processing folder:\n")
  cat(input_dir, "\n")
  cat("====================================\n")
  
  output_dir <- file.path(input_dir, "vif_results")
  
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  # -----------------------------
  # Find raster files
  # -----------------------------
  
  raster_pattern <- paste0(
    "\\.(",
    paste(raster_extensions, collapse = "|"),
    ")$"
  )
  
  raster_files <- list.files(
    input_dir,
    pattern = raster_pattern,
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
  )
  
  # Remove files inside vif_results
  raster_files <- raster_files[
    !grepl("vif_results", raster_files)
  ]
  
  if (length(raster_files) == 0) {
    
    cat("\nNo raster files found. Skipping.\n")
    next
  }
  
  cat("\nRaster files found:\n")
  print(basename(raster_files))
  
  # -----------------------------
  # Read rasters
  # -----------------------------
  
  r <- terra::rast(raster_files)
  
  # Build names
  new_names <- character(0)
  
  for (f in raster_files) {
    
    temp_r <- terra::rast(f)
    
    base_name <- tools::file_path_sans_ext(
      basename(f)
    )
    
    if (terra::nlyr(temp_r) == 1) {
      
      new_names <- c(
        new_names,
        base_name
      )
      
    } else {
      
      new_names <- c(
        new_names,
        paste0(
          base_name,
          "_layer_",
          seq_len(terra::nlyr(temp_r))
        )
      )
    }
  }
  
  names(r) <- make.names(
    new_names,
    unique = TRUE
  )
  
  # -----------------------------
  # Require at least 2 layers
  # -----------------------------
  
  if (terra::nlyr(r) < 2) {
    
    cat("\nFewer than 2 raster layers. Skipping.\n")
    next
  }
  
  cat("\nRaster stack:\n")
  print(r)
  
  # -----------------------------
  # Check geometry
  # -----------------------------
  
  same_geom <- all(
    sapply(
      2:terra::nlyr(r),
      function(i) {
        terra::compareGeom(
          r[[1]],
          r[[i]],
          stopOnError = FALSE
        )
      }
    )
  )
  
  if (!same_geom) {
    
    cat(
      "\nRasters do not match in geometry.\n",
      "Skipping folder.\n"
    )
    
    next
  }
  
  # -----------------------------
  # Extract values
  # -----------------------------
  
  if (use_all_cells) {
    
    cat("\nUsing ALL complete raster cells...\n")
    
    vif_data <- terra::as.data.frame(
      r,
      na.rm = TRUE
    )
    
  } else {
    
    cat("\nUsing RANDOM SAMPLE...\n")
    
    vif_data <- terra::spatSample(
      r,
      size = sample_size,
      method = "random",
      na.rm = TRUE,
      as.df = TRUE,
      values = TRUE
    )
    
    vif_data <- vif_data[
      ,
      names(r),
      drop = FALSE
    ]
    
    vif_data <- na.omit(vif_data)
  }
  
  if (nrow(vif_data) < 3) {
    
    cat("\nToo few complete cells. Skipping.\n")
    next
  }
  
  # -----------------------------
  # Remove zero variance
  # -----------------------------
  
  zero_var <- names(vif_data)[
    sapply(
      vif_data,
      function(x) var(x, na.rm = TRUE) == 0
    )
  ]
  
  if (length(zero_var) > 0) {
    
    cat("\nRemoving zero-variance layers:\n")
    print(zero_var)
    
    vif_data <- vif_data[
      ,
      !names(vif_data) %in% zero_var,
      drop = FALSE
    ]
  }
  
  if (ncol(vif_data) < 2) {
    
    cat(
      "\nFewer than 2 usable layers remain.\n",
      "Skipping folder.\n"
    )
    
    next
  }
  
  # -----------------------------
  # Calculate VIFs
  # -----------------------------
  
  vif_raw <- usdm::vif(vif_data)
  
  vif_step_result <- usdm::vifstep(
    vif_data,
    th = vif_threshold
  )
  
  vif_cor_result <- usdm::vifcor(
    vif_data,
    th = vif_threshold
  )
  
  # -----------------------------
  # Save results
  # -----------------------------
  
  vif_raw_df <- as.data.frame(vif_raw)
  
  vif_step_excluded <- as.data.frame(
    vif_step_result@excluded
  )
  
  vif_step_selected <- as.data.frame(
    vif_step_result@results
  )
  
  vif_cor_excluded <- as.data.frame(
    vif_cor_result@excluded
  )
  
  vif_cor_selected <- as.data.frame(
    vif_cor_result@results
  )
  
  write_csv(
    vif_raw_df,
    file.path(
      output_dir,
      "vif_raw_all_variables.csv"
    )
  )
  
  write_csv(
    vif_step_excluded,
    file.path(
      output_dir,
      "vifstep_excluded_variables.csv"
    )
  )
  
  write_csv(
    vif_step_selected,
    file.path(
      output_dir,
      "vifstep_selected_variables.csv"
    )
  )
  
  write_csv(
    vif_cor_excluded,
    file.path(
      output_dir,
      "vifcor_excluded_variables.csv"
    )
  )
  
  write_csv(
    vif_cor_selected,
    file.path(
      output_dir,
      "vifcor_selected_variables.csv"
    )
  )
  
  write_csv(
    vif_data,
    file.path(
      output_dir,
      "raster_values_used_for_vif.csv"
    )
  )
  
  cat(
    "\nDone processing:\n",
    basename(input_dir),
    "\n"
  )
}

cat("\n====================================\n")
cat("ALL FOLDERS COMPLETE\n")
cat("====================================\n")