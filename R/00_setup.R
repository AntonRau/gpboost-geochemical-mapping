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
RAW_CSV  <- file.path(RAW_DIR, "golconda_espec_locality_25m.csv")
PROC_DIR <- file.path(PROJECT_ROOT, "data", "processed")  # processed inputs
OUT_DIR  <- file.path(PROJECT_ROOT, "output")             # generated results

## Only for the one-off verification in 01_prepare.R (original demo file, external).
DEMO_DIR <- normalizePath(
  file.path(PROJECT_ROOT, "..", "..", "2_data", "golconda_idw_demo"),
  mustWork = FALSE)

dir.create(PROC_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)

## --- Constants (identical to the IDW demo, for a fair comparison) -----------
SEED         <- 42L      # same seed as the demo
MATERN_SHAPE <- 1.5      # Matern 3/2; alternatives: 0.5 (exponential), 2.5
COORD_SCALE  <- 1000     # metres -> kilometres (better-conditioned range params)
GRID_M       <- 100      # prediction-grid resolution in metres (05_predict_grid.R)
RUN_KRIG     <- FALSE    # "Boosting + elements + kriged Cu" (22 -> 20 -> 19). Dropped from the
                         # report (ad-hoc stacking outside y = F(X) + b(s) + eps); TRUE brings it back
RUN_ARD      <- FALSE    # "GP + cov, covariates in mean + ARD kernel" (17 -> 19). Not part of the
                         # report; TRUE runs 17 and puts the model back into the 19 figures
QR_LIK       <- "quantile_regression_tkc"   # ALD quantile GP (09, 15, 20): Laplace curvature from the
                         # triangular-kernel estimator (TKC; Nava & Sigrist 2026, Sec. 2.3), recommended
                         # under misspecification. "quantile_regression" = GPBoost default (Fisher-Laplace)

set.seed(SEED)

## --- Figures: sorted into topic subfolders of output/figures/ ----------------
## Every script saves via fig_file("<name>.png"); the file name decides the folder
## (first matching pattern wins, anything unknown -> 99_other).
FIG_ROOT   <- file.path(OUT_DIR, "figures")
FIG_GROUPS <- c(
  "01_data"                = "^fig0[123]_|^fig_covariate_cu|^fig_cu_predictor",
  "02_model_comparison"    = "^fig0[4567]_|^fig_models_",
  "03_gp"                  = "^gp_|^fig10_",
  "04_gpboost"             = "^fig12_",
  "05_quantile"            = "^fig11_|^fig_quantile_",
  "06_spatial_cv"          = "^fig_spatial_cv",
  "07_elements"            = "^fig_elements",
  "08_geologic_validation" = "^fig_geologic")
fig_folder <- function(name) {
  hit <- names(FIG_GROUPS)[vapply(FIG_GROUPS, grepl, logical(1), x = basename(name))]
  if (length(hit)) hit[1] else "99_other"
}
fig_file <- function(name) {
  d <- file.path(FIG_ROOT, fig_folder(name))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  file.path(d, basename(name))
}
## Move loose PNGs from output/figures/ into their subfolder (one-off migration of figures
## written before the subfolders existed). If both copies exist, the newer one is kept.
organize_figures <- function() {
  loose <- list.files(FIG_ROOT, pattern = "\\.png$", full.names = TRUE)
  for (f in loose) {
    to <- fig_file(basename(f))
    if (file.exists(to) && file.mtime(to) >= file.mtime(f)) { file.remove(f); next }
    if (file.exists(to)) file.remove(to)
    if (!file.rename(f, to)) { file.copy(f, to, overwrite = TRUE); file.remove(f) }
  }
  if (length(loose)) cat(sprintf("organize_figures(): sorted %d loose figure(s) into subfolders of %s\n",
                                 length(loose), FIG_ROOT))
  invisible(loose)
}
