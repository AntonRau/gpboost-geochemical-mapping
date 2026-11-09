## run_all.R -- one entry point that runs the whole pipeline in order.
## Open the RStudio project first (working directory = project root), then source("run_all.R").
##
## Goal: predict copper (Cu, ppm) in the Golconda quadrangle; does GPBoost (boosted trees + Matern
## GP) beat a plain GP / IDW, and how well do the models quantify uncertainty? Every model is
## scored on the SAME folds: random 10-fold CV (interpolation) and k-means 10-fold CV (one cluster
## of the coordinates held out per fold = extrapolation), functions/cv_folds.R. Everything estimated
## inside a fold (nested tuning, conformal calibration) uses inner folds of the SAME scheme.
##
## The pipeline runs stage by stage; the folders of R/ are the stages, numbered in run order:
##
##   0_data        00_setup                 packages, paths, constants, output layout (sourced by all)
##                 01_prepare               raw CSV -> data/processed/<TARGET>/model.csv (Cu verified = IDW demo)
##                 02_load_data             read the processed inputs, scale to km (sourced by all)
##                 03_extract_covariates    terrain + spectral (Sentinel | AVIRIS, SPECTRAL_SOURCE) covariates at localities + grid (terra)
##   1_mean        10_idw                   IDW baseline + grid
##                 11_gp_fit / 12_gp_cv / 13_gp_grid    GP (Matern 3/2): full fit, CV, prediction grid
##                 14_gp_maternshape        GP with estimated Matern smoothness
##                 15_gpboost               GPBoost: trees on the coordinates + GP (nested CV)
##                 16_gp_cov / 17_gp_cov_maternshape    GP + terrain + Sentinel in the linear mean
##                 18_gpboost_cov           GPBoost + covariates (nested CV)
##                 19_linear                linear models WITHOUT GP (coords trend / + cov / + elements):
##                                          mean, Gauss quantiles and ALD linear quantile regression
##                 19b_boost_nogp           boosting WITHOUT GP (coords, + cov): mean, quantile-loss
##                                          boosting, residual conformal (nested CV)
##                 19c_rf                   random forest WITHOUT GP and RF + GP (residual kriging)
##                                          (coords, + cov, + elements): mean, QRF / Gauss, conformal
##                 19d_mean_grids           100 m prediction grids of the linear, boosting, RF and
##                                          RF + GP models (coords, + cov) for the Results 1 maps
##   2_quantile    20_quantile_gp / 21_quantile_gp_cov          ALD quantile GP (+ Gauss reference)
##                 22_quantile_gpboost / 23_quantile_gpboost_cov quantile GPBoost (Gaussian quantiles)
##   3_elements    30_elements              Cu from co-located E-spec elements (CV only, no map)
##   4_kmeans_cv   40_kmeans_cv             k-means CV vs random CV for all models
##   5_conformal   50_quantile_uacqr        conformal calibration (CQR / uncertainty-aware CQR) of
##                                          the ALD quantile GP and GPBoost; needs 20
##   6_figures     60_gp_maps / 61_diagnostics / 62_geologic_validation   all figures (read results only)
##
## Not in the pipeline: R/7_design/ (stage 7, where to sample next: ALC active learning on the
## GPBoost + cov (all) model, run via R/tools/alc.sh on Euler, see README), R/tools/nested_prefill.R
## (parallel pre-tuning of the nested-CV cache) and R/archive/ (cv_sentinel_mean.R, gp_kernelcov_ard.R, spatial_folds.R = the former block CV;
## gp_kernelcov_ard.R runs only with RUN_ARD <- TRUE).
## Outputs: output/<TARGET>/results/<stage>/ (CSV, RDS) and output/<TARGET>/figures/<stage>/ (PNG), see 00_setup.R.
##
## TARGET (element): TARGET <- "Fe"; source("run_all.R") runs the whole pipeline for iron (Cu default;
## Cu, Fe, Ca, Ni defined in 00_setup.R). Each target has its own data/processed/<TARGET>/ and
## output/<TARGET>/ (results, figures, tuning cache). All targets in one go, each in a fresh R process,
## + the cross-target comparison: source("run_targets.R").

## Toggles (stages that can be skipped). Each can also be set BEFORE source("run_all.R"), e.g.
##   RUN_CONFORMAL <- FALSE; RUN_FIGURES <- FALSE; source("run_all.R")
## (when 50 runs in parallel in a second session); they apply to that run only.
## Matern smoothness: FIX_NU <- 0.5; source("run_all.R") fixes nu = 1/2 in every model (no nu
## estimation, 14/17 skipped) and writes everything to output_nu12/ instead of output/ (00_setup.R).
.TOGGLES <- c("RUN_COV_MODELS", "RUN_ELEMENTS", "RUN_KMEANS_CV", "RUN_CONFORMAL", "RUN_FIGURES", "RUN_GEOVALID")
if (!exists("RUN_COV_MODELS")) RUN_COV_MODELS <- TRUE   # FALSE -> skip 03 + the covariate models 16/17/18/21/23 (03 needs 'terra')
if (!exists("RUN_ELEMENTS"))   RUN_ELEMENTS   <- TRUE   # FALSE -> skip 3_elements
if (!exists("RUN_KMEANS_CV"))  RUN_KMEANS_CV  <- TRUE   # FALSE -> skip 4_kmeans_cv
if (!exists("RUN_CONFORMAL"))  RUN_CONFORMAL  <- TRUE   # FALSE -> skip 5_conformal (e.g. run in parallel in another session)
if (!exists("RUN_FIGURES"))    RUN_FIGURES    <- TRUE   # FALSE -> skip 6_figures
if (!exists("RUN_GEOVALID"))   RUN_GEOVALID   <- TRUE   # FALSE -> skip 62_geologic_validation (needs sf + the interpretation shapefiles)

## --- sanity: are we at the project root? -----------------------------------
if (!file.exists("R/0_data/00_setup.R"))
  stop("Working directory is not the project root. Open the .Rproj first, ",
       "or setwd() to the folder that contains R/ and functions/.")

## --- package check (fail early with a clear message) -----------------------
need <- c("gpboost", "ranger", "FNN", "sf")           # core pipeline (ranger: random forests, 19c)
if (RUN_FIGURES)    need <- c(need, "ggplot2", "patchwork")
if (RUN_COV_MODELS) need <- c(need, "terra")          # raster extraction in 03_extract_covariates
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss))
  stop("Missing packages: ", paste(miss, collapse = ", "),
       "\n  install.packages(c(", paste(sprintf('\"%s\"', miss), collapse = ", "), "))")

## --- step runner (banner + timing + clear failure) -------------------------
run_step <- function(path, label) {
  cat("\n", strrep("=", 70), "\n", sprintf("  >> %s   (%s)\n", label, path),
      strrep("=", 70), "\n", sep = "")
  t0 <- Sys.time()
  ok <- tryCatch({ source(path, local = FALSE); TRUE },
                 error = function(e) { message("FAILED at ", path, ": ", conditionMessage(e)); FALSE })
  if (!ok) stop("Pipeline stopped at ", path, ".")
  cat(sprintf("   done in %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
source("R/0_data/00_setup.R")                         # RUN_ARD, OUT_DIR

## --- the pipeline ----------------------------------------------------------
t_all <- Sys.time()
## 0  data
run_step("R/0_data/01_prepare.R",               "01  Prepare & verify target from raw data")
if (RUN_COV_MODELS)
  run_step("R/0_data/03_extract_covariates.R",  paste0("03  Extract terrain + ", SPEC_LABEL, " covariates (terra)"))
## 1  mean prediction
run_step("R/1_mean/10_idw.R",                   "10  IDW (native baseline)")
run_step("R/1_mean/11_gp_fit.R",                "11  GP fit on all localities")
run_step("R/1_mean/12_gp_cv.R",                 "12  GP cross-validation (random folds)")
run_step("R/1_mean/13_gp_grid.R",               "13  GP prediction grid")
if (is.null(FIX_NU)) run_step("R/1_mean/14_gp_maternshape.R", "14  GP with estimated Matern shape")
run_step("R/1_mean/15_gpboost.R",               "15  GPBoost: trees on coordinates + Matern GP")
if (RUN_COV_MODELS) {
  run_step("R/1_mean/16_gp_cov.R",              "16  GP + terrain + Sentinel (linear mean)")
  if (is.null(FIX_NU)) run_step("R/1_mean/17_gp_cov_maternshape.R", "17  GP + covariates, estimated Matern shape")
  run_step("R/1_mean/18_gpboost_cov.R",         "18  GPBoost + covariates")
  if (RUN_ARD) run_step("R/archive/gp_kernelcov_ard.R", "--  GP: covariates in mean + ARD kernel (archive)")
}
run_step("R/1_mean/19_linear.R",                "19  Linear models without GP (mean + quantile)")
run_step("R/1_mean/19b_boost_nogp.R",           "19b Boosting without GP (coords, + cov): mean + quantile")
run_step("R/1_mean/19c_rf.R",                   "19c Random forest without / with GP: mean + quantile")
run_step("R/1_mean/19d_mean_grids.R",           "19d Prediction grids: linear, boosting, RF, RF + GP")
## 2  quantile prediction
run_step("R/2_quantile/20_quantile_gp.R",       "20  Quantile GP (ALD) + Gauss reference")
run_step("R/2_quantile/22_quantile_gpboost.R",  "22  Quantile GPBoost")
if (RUN_COV_MODELS) {
  run_step("R/2_quantile/21_quantile_gp_cov.R",      "21  Quantile GP + covariates")
  run_step("R/2_quantile/23_quantile_gpboost_cov.R", "23  Quantile GPBoost + covariates")
}
## 3  co-located elements
if (RUN_ELEMENTS)
  run_step("R/3_elements/30_elements.R",        tlab("30  Cu from co-located elements (CV only)"))
## 4  k-means CV, 5  conformal calibration
if (RUN_KMEANS_CV)
  run_step("R/4_kmeans_cv/40_kmeans_cv.R",      "40  k-means CV vs random CV")
if (RUN_CONFORMAL)
  run_step("R/5_conformal/50_quantile_uacqr.R", "50  ALD quantile GP / GPBoost: raw vs CQR vs UA-CQR")
## 6  figures
if (RUN_FIGURES) {
  run_step("R/6_figures/60_gp_maps.R",          "60  GP maps + GP-IDW difference")
  run_step("R/6_figures/61_diagnostics.R",      "61  Full figure suite")
  if (RUN_GEOVALID)
    run_step("R/6_figures/62_geologic_validation.R", "62  Geologic validation (predictions vs mapped geology)")
}

cat("\n", strrep("=", 70), "\n",
    sprintf("  PIPELINE COMPLETE in %.1f s. Outputs in %s\n",
            as.numeric(difftime(Sys.time(), t_all, units = "secs")), OUT_DIR),
    strrep("=", 70), "\n", sep = "")
rm(list = intersect(c(.TOGGLES, ".TOGGLES", "FIX_NU", "GP_APPROX", "GP_NUM_NEIGHBORS", "TARGET", "OUT_SUFFIX", "SPECTRAL_SOURCE"), ls(all.names = TRUE)))   # toggles, FIX_NU and TARGET apply to this run only
