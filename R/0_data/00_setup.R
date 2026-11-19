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
PROC_DIR <- file.path(PROJECT_ROOT, "data", "processed")  # processed inputs SHARED by all targets
                                                          # (localities, covariates, grid, demo files)

## --- Target element ----------------------------------------------------------
## TARGET (set BEFORE source(), e.g.  TARGET <- "Fe"; source("run_all.R"); default "Cu"): the E-spec
## element that is modelled. Everything target-specific lives in its own folders:
##   data/processed/<TARGET>/   model.csv, audit.csv, cv_folds.csv, correlation tables (01 / 02 / 03)
##   output[_nu..]/<TARGET>/    results/<stage>/, figures/<stage>/, nested_tuning/
## The target is always modelled in ppm (percent elements: 1 % = 10,000 ppm), so y_log10 = log10(ppm)
## for every element and all *_ppm columns keep their meaning. run_targets.R runs several elements.
TARGETS <- list(
  Cu = list(col = "CUPPM_S", unit = "ppm", to_ppm = 1,   name = "copper"),
  Fe = list(col = "FEPCT_S", unit = "%",   to_ppm = 1e4, name = "iron"),
  Ca = list(col = "CAPCT_S", unit = "%",   to_ppm = 1e4, name = "calcium"),
  Ni = list(col = "NIPPM_S", unit = "ppm", to_ppm = 1,   name = "nickel"))
if (!exists("TARGET")) TARGET <- "Cu"
if (!TARGET %in% names(TARGETS)) stop("TARGET must be one of ", paste(names(TARGETS), collapse = ", "))
TG <- TARGETS[[TARGET]]
## figure / console labels: "Cu" -> the target symbol, "copper" -> its name (tlab("log10 Cu (ppm)"))
tlab <- function(s) {
  s <- gsub("\\bCu\\b", TARGET, s)
  s <- gsub("\\bcopper\\b", TG$name, s)
  s <- gsub("\\bSentinel\\b", SPEC_LABEL, s)                 # "terrain + Sentinel" -> "terrain + AVIRIS" (see below)
  gsub("\\bCopper\\b", paste0(toupper(substr(TG$name, 1, 1)), substring(TG$name, 2)), s)
}
TPROC_DIR <- file.path(PROC_DIR, TARGET)                  # processed inputs of THIS target
## colour-bar breaks for ppm maps on a log scale: 1-3-10 steps over 1 ppm .. 1,000,000 ppm, so every
## element gets several labels (Cu ~ 5-20,000 ppm, Fe / Ca ~ 100-200,000 ppm)
PPM_BREAKS <- as.vector(outer(c(1, 3), 10^(0:6)))
ppm_label  <- function(x) ifelse(x >= 1e6, paste0(x / 1e6, "M"), ifelse(x >= 1e3, paste0(x / 1e3, "k"), format(x, trim = TRUE)))
## FIX_NU (set BEFORE source(), e.g.  FIX_NU <- 0.5; source("run_all.R")): every Matern kernel of the
## pipeline uses this smoothness, nothing estimates nu (the "est. shape" GPs 14/17 are skipped) and
## all results go to their own folder output_nu<..>/ (e.g. output_nu12 for nu = 1/2), so the default
## run in output/ is never touched. NULL (default) = Matern 3/2 with the usual nu estimation.
if (!exists("FIX_NU")) FIX_NU <- NULL
MATERN_SHAPE <- if (is.null(FIX_NU)) 1.5 else as.numeric(FIX_NU)   # Matern 3/2; alternatives: 0.5 (exponential), 2.5
NU_LAB <- unname(c("0.5" = "1/2", "1.5" = "3/2", "2.5" = "5/2")[as.character(MATERN_SHAPE)])
if (is.na(NU_LAB)) NU_LAB <- format(MATERN_SHAPE)
## --- Spectral covariate source ----------------------------------------------------------------------
## SPECTRAL_SOURCE (set BEFORE source(), e.g.  SPECTRAL_SOURCE <- "aviris"; source("run_all.R"), or as environment
## variable; default "sentinel"): which remote-sensing product provides the spectral covariates of the *_cov models.
##   "sentinel": 12 Sentinel-2 index bands + 5 provided PCA bands     -> data/processed/covariates_at_*.csv
##   "aviris"  : AVIRIS-5 hyperspectral mosaic (2_data/AVIRIS5_Golconda) -> shape PCs + band-depth indices
##               (functions/spectral_aviris.R)                            -> data/processed/covariates_aviris_at_*.csv
## The 7 terrain covariates are the same in both. An "aviris" run writes ALL its results to output[_nu..]_aviris/
## (OUT_SUFFIX below), so the Sentinel results are never overwritten; the location-only and element models are
## identical in both runs. Exported to the environment so the parallel workers of 50 / nested_prefill inherit it.
if (!exists("SPECTRAL_SOURCE")) SPECTRAL_SOURCE <- Sys.getenv("SPECTRAL_SOURCE", "sentinel")
SPECTRAL_SOURCE <- match.arg(tolower(SPECTRAL_SOURCE), c("sentinel", "aviris"))
Sys.setenv(SPECTRAL_SOURCE = SPECTRAL_SOURCE)
SPEC_LABEL <- c(sentinel = "Sentinel", aviris = "AVIRIS")[[SPECTRAL_SOURCE]]   # figure / console label
## AVIRIS_SEAMFIX (set BEFORE source(), e.g.  AVIRIS_SEAMFIX <- TRUE, or environment variable AVIRIS_SEAMFIX=1; default
## FALSE; only with SPECTRAL_SOURCE = "aviris"): the AVIRIS covariate tables with the flight-line seam at easting 461.6 km
## corrected (R/tools/aviris_seam_fix.R, functions/aviris_seam.R -> data/processed/covariates_aviris_seamfix_at_*.csv;
## 03 does not extract these, it stops if they are missing). Such a run writes ALL its results to
## output[_nu..]_aviris_seamfix[_<suffix>][_allcov]/ (OUT_SUFFIX below), so the uncorrected AVIRIS runs are never
## overwritten; R/tools/seed_seamfix.R copies the models without spectral covariates from the uncorrected run.
## Exported to the environment so the parallel workers of 50 / nested_prefill inherit it.
if (!exists("AVIRIS_SEAMFIX")) AVIRIS_SEAMFIX <- Sys.getenv("AVIRIS_SEAMFIX", "")
AVIRIS_SEAMFIX <- isTRUE(AVIRIS_SEAMFIX) || tolower(as.character(AVIRIS_SEAMFIX)[1]) %in% c("1", "true", "yes")
if (AVIRIS_SEAMFIX && SPECTRAL_SOURCE != "aviris")
  stop("AVIRIS_SEAMFIX = TRUE needs SPECTRAL_SOURCE = \"aviris\" (unset the environment variable AVIRIS_SEAMFIX for a Sentinel run)")
Sys.setenv(AVIRIS_SEAMFIX = if (AVIRIS_SEAMFIX) "1" else "")
## --- Covariate features of the TREE models ------------------------------------------------------------
## COV_FEATURES (set BEFORE source(), e.g.  COV_FEATURES <- "all"; source("run_all.R"), or as environment variable;
## default "pca"): what the trees of every + cov tree model see next to the coordinates -- GPBoost + cov (18),
## Boosting + cov (19b), RF / RF + GP + cov (19c), their grids (19d) and quantile versions (23, 40, 50, 51):
##   "pca": the first COV_N_PC principal components of the standardised covariates (PCA on the training rows)
##   "all": every covariate itself (COV_ALL: 24 with Sentinel, 26 with AVIRIS)
## The linear + cov models (16, 19, 21) always use all covariates and do not depend on it. A run with "all" writes
## ALL its results to output[_nu..][_aviris]_allcov/ (OUT_SUFFIX below), so the "pca" runs are never overwritten;
## R/tools/seed_allcov.R copies the models that do not depend on the tree features from the "pca" run.
## Exported to the environment so the parallel workers of 50 / nested_prefill inherit it.
if (!exists("COV_FEATURES")) COV_FEATURES <- Sys.getenv("COV_FEATURES", "pca")
COV_FEATURES <- match.arg(tolower(COV_FEATURES), c("pca", "all"))
Sys.setenv(COV_FEATURES = COV_FEATURES)
COV_N_PC <- 3L                                            # covariate PCs of the "pca" design
## OUT_SUFFIX (set before source(), or as environment variable, e.g. OUT_SUFFIX <- "bench_vecchia"): a test run
## writes everything (results, figures, tuning cache) to output[_nu..]_<suffix>/ and never touches the main
## run. The environment variable also reaches the parallel workers of 50 / nested_prefill (they inherit it).
if (!exists("OUT_SUFFIX")) OUT_SUFFIX <- Sys.getenv("OUT_SUFFIX", "")
if (SPECTRAL_SOURCE == "aviris" && !grepl("aviris", OUT_SUFFIX))   # aviris -> output[_nu..]_aviris[_<suffix>]
  OUT_SUFFIX <- if (nzchar(OUT_SUFFIX)) paste0("aviris_", OUT_SUFFIX) else "aviris"
if (AVIRIS_SEAMFIX && !grepl("seamfix", OUT_SUFFIX))               # seamfix -> output[_nu..]_aviris_seamfix[_<suffix>]
  OUT_SUFFIX <- sub("aviris", "aviris_seamfix", OUT_SUFFIX, fixed = TRUE)
if (!AVIRIS_SEAMFIX && grepl("seamfix", OUT_SUFFIX))
  stop("OUT_SUFFIX = \"", OUT_SUFFIX, "\" is a seam-corrected folder, but AVIRIS_SEAMFIX is not set")
if (COV_FEATURES == "all" && !grepl("allcov", OUT_SUFFIX))         # all -> output[_nu..][_aviris][_<suffix>]_allcov
  OUT_SUFFIX <- if (nzchar(OUT_SUFFIX)) paste0(OUT_SUFFIX, "_allcov") else "allcov"
Sys.setenv(OUT_SUFFIX = OUT_SUFFIX)
OUT_BASE <- file.path(PROJECT_ROOT,                       # generated results (all targets)
                      paste0(if (is.null(FIX_NU)) "output" else paste0("output_nu", gsub("[^0-9]", "", NU_LAB)),
                             if (nzchar(OUT_SUFFIX)) paste0("_", OUT_SUFFIX) else ""))
OUT_DIR  <- file.path(OUT_BASE, TARGET)                   # results of THIS target
if (!is.null(FIX_NU)) cat(sprintf("[FIX_NU] Matern nu = %s fixed everywhere -> %s\n", NU_LAB, basename(OUT_BASE)))
if (SPECTRAL_SOURCE != "sentinel") cat(sprintf("[SPECTRAL] %s covariates%s -> %s\n", SPEC_LABEL,
                                                if (AVIRIS_SEAMFIX) " (seam-corrected)" else "", basename(OUT_BASE)))
if (COV_FEATURES != "pca") cat(sprintf("[COV_FEATURES] trees see all covariates -> %s\n", basename(OUT_BASE)))
cat(sprintf("[TARGET] %s (%s, raw column %s) -> %s\n", TARGET, TG$name, TG$col,
            file.path(basename(OUT_BASE), TARGET)))

## Only for the one-off verification in 01_prepare.R (original demo file, external).
DEMO_DIR <- normalizePath(
  file.path(PROJECT_ROOT, "..", "..", "2_data", "golconda_idw_demo"),
  mustWork = FALSE)

## one-off migration of the former single-target layout: output[_nu..]/{results,figures,nested_tuning}
## held the copper run -> moved to output[_nu..]/Cu/ (only if Cu/ does not have them yet)
for (.d in c("results", "figures", "nested_tuning")) {
  .from <- file.path(OUT_BASE, .d); .to <- file.path(OUT_BASE, "Cu", .d)
  if (dir.exists(.from) && !dir.exists(.to)) {
    dir.create(dirname(.to), showWarnings = FALSE, recursive = TRUE)
    if (file.rename(.from, .to)) cat(sprintf("[layout] moved %s -> %s\n", .from, .to))
  }
}
rm(.d, .from, .to)

dir.create(PROC_DIR,  showWarnings = FALSE, recursive = TRUE)
dir.create(TPROC_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR,   showWarnings = FALSE, recursive = TRUE)

## --- Constants (identical to the IDW demo, for a fair comparison) -----------
SEED         <- 42L      # same seed as the demo
## MATERN_SHAPE: see FIX_NU above (1.5 = Matern 3/2 by default)
COORD_SCALE  <- 1000     # metres -> kilometres (better-conditioned range params)
GRID_M       <- 100      # prediction-grid resolution in metres (13_gp_grid.R)
RUN_KRIG     <- FALSE    # "Boosting + elements + kriged Cu" (kriged TARGET) (30 -> 40 -> 61). Dropped from the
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
## (also read from the environment variables GP_APPROX / GP_NUM_NEIGHBORS, so parallel workers inherit them)
if (!exists("GP_APPROX"))        GP_APPROX        <- Sys.getenv("GP_APPROX", "none")
if (!exists("GP_NUM_NEIGHBORS")) GP_NUM_NEIGHBORS <- as.integer(Sys.getenv("GP_NUM_NEIGHBORS", "30"))   # Vecchia neighbours (only if GP_APPROX = "vecchia")

set.seed(SEED)

## --- Output layout: results and figures sorted by TARGET and pipeline stage -------
## output/<TARGET>/results/<stage>/  CSV / RDS written by the scripts   (out_file("<name>"))
## output/<TARGET>/figures/<stage>/  PNG figures                         (fig_file("<name>"))
## output/<TARGET>/nested_tuning/    cache of the nested-CV tuning (functions/tuning.R)
## output/_comparison/               all targets side by side (R/6_figures/63_compare_targets.R)
## The stage folders mirror R/<stage>/; the FILE NAME decides the folder (first matching pattern
## wins; unknown names -> 9_other), so no script needs to know where another one writes.
RES_ROOT <- file.path(OUT_DIR, "results")
FIG_ROOT <- file.path(OUT_DIR, "figures")
RES_GROUPS <- c(
  "0_data"       = "^aviris_check_",               # stage 0: AVIRIS covariate checks (R/0_data/05_check_aviris.R)
  "7_design"     = "^alc_",                        # stage 7: active learning / sampling design (R/7_design)
  "3_elements"   = "^elements_|_elements_config\\.rds$",
  "5_conformal"  = "_uacqr_",
  "2_quantile"   = "^quantile_",
  "4_kmeans_cv"  = "^kmeans_cv_",
  "x_old_spatial_cv" = "^spatial_cv_",           # results of the former block CV (superseded)
  "1_mean"       = "^(gp_|idw_|gpboost_|linear_|boost_|rf_|rfgp_|model_shape_sources|pooled_)")
FIG_GROUPS <- c(
  "7_design"     = "^fig_alc",
  "0_data"       = "^fig0[123]_|^fig_covariate_|^fig_predictor_contrast|^fig_aviris_",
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
fig_file <- .stage_path(FIG_ROOT, FIG_GROUPS)   # e.g. fig_file("fig01_overview.png")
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
