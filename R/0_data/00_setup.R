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
## FIX_NU (set BEFORE source(), e.g.  FIX_NU <- 0.5; source("run_all.R")): every Matern kernel of the
## pipeline uses this smoothness, nothing estimates nu (the "est. shape" GPs 14/17 are skipped) and
## all results go to their own folder output_nu<..>/ (e.g. output_nu12 for nu = 1/2), so the default
## run in output/ is never touched. NULL (default) = Matern 3/2 with the usual nu estimation.
if (!exists("FIX_NU")) FIX_NU <- NULL
MATERN_SHAPE <- if (is.null(FIX_NU)) 1.5 else as.numeric(FIX_NU)   # Matern 3/2; alternatives: 0.5 (exponential), 2.5
NU_LAB <- unname(c("0.5" = "1/2", "1.5" = "3/2", "2.5" = "5/2")[as.character(MATERN_SHAPE)])
if (is.na(NU_LAB)) NU_LAB <- format(MATERN_SHAPE)
OUT_DIR  <- file.path(PROJECT_ROOT,                       # generated results
                      if (is.null(FIX_NU)) "output" else paste0("output_nu", gsub("[^0-9]", "", NU_LAB)))
if (!is.null(FIX_NU)) cat(sprintf("[FIX_NU] Matern nu = %s fixed everywhere -> %s\n", NU_LAB, basename(OUT_DIR)))

## Only for the one-off verification in 01_prepare.R (original demo file, external).
DEMO_DIR <- normalizePath(
  file.path(PROJECT_ROOT, "..", "..", "2_data", "golconda_idw_demo"),
  mustWork = FALSE)

dir.create(PROC_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)

## --- Constants (identical to the IDW demo, for a fair comparison) -----------
SEED         <- 42L      # same seed as the demo
## MATERN_SHAPE: see FIX_NU above (1.5 = Matern 3/2 by default)
COORD_SCALE  <- 1000     # metres -> kilometres (better-conditioned range params)
GRID_M       <- 100      # prediction-grid resolution in metres (13_gp_grid.R)
RUN_KRIG     <- FALSE    # "Boosting + elements + kriged Cu" (30 -> 40 -> 61). Dropped from the
                         # report (ad-hoc stacking outside y = F(X) + b(s) + eps); TRUE brings it back
RUN_ARD      <- FALSE    # "GP + cov, covariates in mean + ARD kernel" (R/archive/gp_kernelcov_ard.R
                         # -> 61). Not part of the report; TRUE runs it and puts the model back into 61
QR_LIK       <- "quantile_regression_tkc"   # ALD quantile models (20-23, 40, 50): Laplace curvature from the
                         # triangular-kernel estimator (TKC; Nava & Sigrist 2026, Sec. 2.3), recommended
                         # under misspecification. "quantile_regression" = GPBoost default (Fisher-Laplace)
## GP approximation used by EVERY Matern GP of the pipeline (GPBoost gp_approx; wrappers in gp_helpers.R).
## "none" = exact GP (default): with ~900 localities the exact GP is as fast as Vecchia (benchmarked).
## "vecchia" pays off only from a few thousand points; set before source(), e.g. GP_APPROX <- "vecchia".
## A change re-tunes all cached hyperparameters (it is part of TUNE_TAG, functions/tuning.R).
if (!exists("GP_APPROX"))        GP_APPROX        <- "none"
if (!exists("GP_NUM_NEIGHBORS")) GP_NUM_NEIGHBORS <- 30L   # Vecchia neighbours (only if GP_APPROX = "vecchia")

set.seed(SEED)

## --- Output layout: results and figures sorted by pipeline stage ----------------
## output/results/<stage>/  CSV / RDS written by the scripts   (out_file("<name>"))
## output/figures/<stage>/  PNG figures                         (fig_file("<name>"))
## output/nested_tuning/    cache of the nested-CV tuning (functions/tuning.R)
## The stage folders mirror R/<stage>/; the FILE NAME decides the folder (first matching pattern
## wins; unknown names -> 9_other), so no script needs to know where another one writes.
RES_ROOT <- file.path(OUT_DIR, "results")
FIG_ROOT <- file.path(OUT_DIR, "figures")
RES_GROUPS <- c(
  "3_elements"   = "^elements_|_elements_config\\.rds$",
  "5_conformal"  = "_uacqr_",
  "2_quantile"   = "^quantile_",
  "4_kmeans_cv"  = "^kmeans_cv_",
  "x_old_spatial_cv" = "^spatial_cv_",           # results of the former block CV (superseded)
  "1_mean"       = "^(gp_|idw_|gpboost_|linear_|boost_|rf_|rfgp_|model_shape_sources)")
FIG_GROUPS <- c(
  "0_data"       = "^fig0[123]_|^fig_covariate_cu|^fig_cu_predictor",
  "5_conformal"  = "^fig11_quantile_surfaces_uacqr",
  "1_mean"       = "^fig0[4567]_|^fig_models_|^gp_|^fig10_|^fig12_",
  "2_quantile"   = "^fig11_|^fig_quantile_",
  "3_elements"   = "^fig_elements",
  "4_kmeans_cv"  = "^fig_kmeans_cv",
  "x_old_spatial_cv" = "^fig_spatial_cv",       # figures of the former block CV (superseded)
  "6_geology"    = "^fig_geologic")
.group_of <- function(name, groups) {
  hit <- names(groups)[vapply(groups, grepl, logical(1), x = basename(name))]
  if (length(hit)) hit[1] else "9_other"
}
.stage_path <- function(root, groups) function(name)
  vapply(name, function(n) {
    d <- file.path(root, .group_of(n, groups))
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
    file.path(d, basename(n))
  }, "", USE.NAMES = FALSE)
out_file <- .stage_path(RES_ROOT, RES_GROUPS)   # e.g. out_file("gp_prediction_grid.csv")
fig_file <- .stage_path(FIG_ROOT, FIG_GROUPS)   # e.g. fig_file("fig01_copper_overview.png")
fig_folder <- function(name) .group_of(name, FIG_GROUPS)

## Move every result / figure that is not in its stage folder (files written by an older
## layout: loose in output/ or in the former figure subfolders) and drop emptied folders.
## Runs on every source() of this file; a no-op once everything is in place.
organize_output <- function(verbose = TRUE) {
  mv <- function(f, to) {
    if (normalizePath(f, mustWork = FALSE) == normalizePath(to, mustWork = FALSE)) return(FALSE)
    if (file.exists(to) && file.mtime(to) >= file.mtime(f)) { file.remove(f); return(TRUE) }
    if (file.exists(to)) file.remove(to)
    if (!file.rename(f, to)) { file.copy(f, to, overwrite = TRUE); file.remove(f) }
    TRUE
  }
  res <- list.files(OUT_DIR, pattern = "\\.(csv|rds)$", full.names = TRUE)          # loose results
  res <- res[!dir.exists(res)]
  figs <- list.files(FIG_ROOT, pattern = "\\.png$", full.names = TRUE, recursive = TRUE)
  n <- sum(vapply(res,  function(f) mv(f, out_file(basename(f))), logical(1))) +
       sum(vapply(figs, function(f) mv(f, fig_file(basename(f))), logical(1)))
  for (d in list.dirs(FIG_ROOT, recursive = FALSE))                                   # old, now empty
    if (!length(list.files(d, recursive = TRUE, all.files = TRUE))) unlink(d, recursive = TRUE)
  if (n && verbose) cat(sprintf("organize_output(): moved %d file(s) into %s / %s\n", n, RES_ROOT, FIG_ROOT))
  invisible(n)
}
organize_output()
