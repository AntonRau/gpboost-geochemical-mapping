## 00_setup.R -- packages, paths, global constants.
## Run this first (or it is loaded by the other scripts via source()).

suppressPackageStartupMessages({
  library(gpboost)
})

## --- Paths ------------------------------------------------------------------
## Project root = folder of the .Rproj file. RStudio sets the working directory
## there when the project is opened. All data now live IN the repo under data/.
PROJECT_ROOT <- getwd()

RAW_DIR  <- file.path(PROJECT_ROOT, "data", "raw")        # raw case-study data
RAW_CSV  <- file.path(RAW_DIR, "golconda_espec_locality_25m.csv")# processed demo data
PROC_DIR <- file.path(PROJECT_ROOT, "data", "processed")  # processed inputs
OUT_DIR  <- file.path(PROJECT_ROOT, "output")             # generated results

## Only for the one-off verification in 00_prepare.R (original demo file, external).
DEMO_DIR <- normalizePath(
  file.path(PROJECT_ROOT, "..", "..", "2_data", "golconda_idw_demo"),
  mustWork = FALSE)

dir.create(PROC_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)

## --- Constants (identical to the IDW demo, for a fair comparison) -----------
SEED         <- 42L      # same seed as the demo
MATERN_SHAPE <- 1.5      # Matern 3/2; alternatives: 0.5 (exponential), 2.5
COORD_SCALE  <- 1000     # metres -> kilometres (better-conditioned range params)
GRID_M       <- 100      # prediction-grid resolution in metres (04_predict_grid.R)

set.seed(SEED)
