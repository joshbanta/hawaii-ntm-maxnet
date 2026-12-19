# Reproduction guide

[Repository overview](README.md) · [Methods](Methods.md)

## Requirements

The manuscript reports R 4.6.1. Use an R installation with Rscript available. Main packages include sf, terra, raster, maxnet, glmnet, ENMeval and fields. Supporting scripts use packages including geodata, gecko, usdm, readr, dplyr, stringr, classInt, magick, ggplot2 and tinytex. Install a working LaTeX distribution with pdflatex and the image conversion tools required by the table scripts. Some original scripts install packages automatically. The archive does not contain a complete version lockfile. Supplementary Figure 1 requires Python 3, NumPy and Matplotlib.

## 1. Prepare the private workspace

Start R in the repository root. Supply the original environmental sample table and choose a new directory outside this repository. Its parent directory must exist.

```r
source("prepare_project.R")
work <- file.path(dirname(getwd()), "Hawaii_private")
base <- prepare_project(master = file.choose(), work = work)
```

Required fields are `category`, `Longitude`, `Latitude` and `NTM_TAXA_1` through `NTM_TAXA_6`. Coordinates use decimal degrees (EPSG 4326). Checks are specific to this study. The function creates nine input directories under `maxent models/hawaii to hawaii/with replication`, each with its own `occ.csv` and `JavaFree_maxnet` folder. It also creates the private Table S1 reference file from [Predictors.md](Predictors.md). Existing work directories are refused.

## 2. Supply environmental inputs

Provide the original aligned predictor rasters under `current/` in each run directory. Preserve the study grid, mask, names, layer order and CRS. Use the original pooled background grid for `all species`. The four directories ending in `climate only` use five predictors. The other four species directories use 15. Future projections are outside this analysis.

The [preparation and screening utilities](Supporting_scripts/Preparation_and_screening/) are archived supporting code. Run relevant sections in separate data folders. The Pearson script expects candidate rasters in the working directory and the VIF script processes raster subdirectories. The [Pearson correlation matrix](Hawaii_NTM_Pearson_Correlations.xlsx) contains the archived coefficients for the 33 manuscript predictors. The exact sequence of historical raster preparation steps is unavailable. Downloading contemporary source files may yield different grids or values.

## 3. Generate the shared background and fit the eight models

Continue in the R session from step 1. Each driver runs in a fresh process. The pooled driver also performs ancillary fits. Only its background export is used as the shared input. If the original fixed background file is available, assign its private path to `bg` instead of rerunning the pooled driver.

```r
fit <- function(folder) {
  start <- setwd(file.path(folder, "JavaFree_maxnet"))
  on.exit(setwd(start))
  if (dir.exists("results")) stop("Existing results. Inspect before repeating.")
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("--vanilla", "maxent_modern_low_ram_subprocess.R"))
  if (status != 0 || !file.exists("results/run_summary.txt"))
    stop("Inspect the run in ", folder)
}
pooled <- file.path(base, "all species")
fit(pooled)
bg <- file.path(pooled, "JavaFree_maxnet", "results", "background_points.csv")
runs <- list.dirs(base, recursive = FALSE, full.names = TRUE)
runs <- runs[startsWith(basename(runs), "running maxent using r ")]
stopifnot(length(runs) == 8L, file.exists(bg))
for (folder in runs) {
  target <- file.path(folder, "background_points.csv")
  if (!file.exists(target)) stopifnot(file.copy(bg, target))
  stopifnot(unname(tools::md5sum(bg)) == unname(tools::md5sum(target)))
  fit(folder)
}
```

## 4. Compile the results

After all eight fits complete, run the following in the same session. The postprocessing script locates its sibling model directory automatically.

```r
source(file.path(work, "megascript", "run_hawaii_megascript.R"), chdir = TRUE)
report <- read.csv(file.path(work, "megascript", "paper_outputs", "pipeline_stage_status.csv"))
stopifnot(nrow(report) > 0, all(report$success))
```

Check the stage logs as well as exit codes. For variable-specific fold counts, consult each model’s `JavaFree_maxnet/results/publication_outputs/jackknife_summary.csv` and the corresponding fold-level training predictor screens.

## 5. Supplementary figures

For Figure S1, obtain the [GADM 4.1 United States level 1 GeoJSON archive](https://geodata.ucdavis.edu/gadm/gadm4.1/json/gadm41_USA_1.json.zip). From the repository root, adjust both paths as needed.

```sh
python3 Supporting_scripts/Supplementary_figures/figure_S1.py "../Hawaii_private" "../gadm41_USA_1.json.zip"
```

The land filter retains 256 of 262 distinct locations. It applies to this map only. The script writes the image to the private working directory and refuses to overwrite it. For Figure S2 run the environmental plotting utility from a folder with the four corresponding rasters ordered as annual mean temperature, built area, road density and human footprint. Check the generated panel key before using the image.
