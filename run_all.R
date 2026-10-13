## run_all.R -- one entry point that runs the whole pipeline in order.
## Open the RStudio project first (so the working directory is the project root),
## then either  source("run_all.R")  or click "Source".
##
## Goal: predict copper (Cu, ppm) in the Golconda quadrangle and ask whether GPBoost
## (tree-boosted mean + Matern GP) beats a plain GP / IDW. Every model reuses the SAME
## 20 random 80/20 folds, so held-out RMSE(log10) is directly comparable across them.
##
## Scripts are numbered 00-22 in run order (no gaps). 00_setup + 02_load_data are
## infrastructure sourced by every script; the rest are the steps below, in families.
##
##   DATA
##     01_prepare            raw CSV -> data/processed/copper_model.csv (verified = IDW demo)
##     12_extract_covariates terrain (DEM) + 12 Sentinel indices + 5 Sentinel PCA bands at
##                           localities + grid (needs terra); also writes the covariate-vs-Cu and
##                           element-vs-Cu correlation tables + the predictor-contrast figure
##
##   BASELINE GP + IDW (location only)
##     03_fit_gp             one GP fit on all 902 localities -> covariance params + beta
##     04_cv_evaluate        GP over the 20 folds -> gp_random_* (pooled metrics + held-out preds)
##     05_predict_grid       GP on all data -> gp_prediction_grid.csv (surface + predictive SD)
##     06_cv_covariates      (optional) GP with the 12 Sentinel indices in the linear mean
##     07_idw                native IDW baseline (reproduces the demo) + grid
##     08_matern_shape       GP that ESTIMATES the Matern smoothness nu (best so far, ~0.622)
##
##   QUANTILE GP (predictive intervals)
##     09_quantile_gp        quantile-regression GP, tau 0.25/0.5/0.75 (IQR + posterior SE).
##                           SHAPE_SOURCE toggle: fixed 3/2 or nu estimated on the Gaussian GP.
##
##   GPBOOST (the thesis model: boosted trees + Matern GP)
##     10_gpboost            trees on (X,Y) + Matern GP; scored by NESTED CV (booster re-tuned inside
##                           every outer fold, functions/tuning.R; cache in output/nested_tuning/)
##     11_gpboost_quantile   quantile GPBoost (boosted mean x asymmetric-Laplace GP); SHAPE_SOURCE
##
##   COVARIATE MODELS (terrain + Sentinel added; baselines above left untouched)
##     13_gp_cov             GP + covariates in the linear mean
##     13b_gp_cov_maternshape  same, Matern smoothness nu estimated (matern_estimate_shape)
##     14_gpboost_cov        GPBoost + covariates; FEATURES toggle (all / pca / elevation / coords)
##     15_quantile_gp_cov    quantile GP + covariates
##     16_gpboost_quantile_cov quantile GPBoost + covariates; SHAPE_SOURCE toggle
##     17_gp_kernelcov       GP with covariates in mean AND ARD kernel -- OFF by default
##                           (RUN_ARD in 00_setup.R); not part of the report
##
##   OUTPUTS
##     18_plot               GP prediction / uncertainty / GP-IDW difference maps
##     19_diagnostics        full figure suite: cross-model registry figures (fig01-07),
##                           per-model diagnostics, and the RMSE / MAE / pinball comparison bars
##     20_spatial_cv         second evaluation: spatially buffered block CV vs random CV
##                           (fairer test of prediction into un-sampled ground)
##     21_geologic_validation overlay the predicted Cu surface with the INDEPENDENT interpretation
##                           shapefiles (mining / alteration / rock contacts); qualitative check
##     22_gpboost_elements   Cu from the CO-LOCATED E-spec elements (V, Ni, Fe, Ag, ...): GP + linear
##                           elements vs boosting (no GP) vs GPBoost -- where trees CAN help.
##                           CV only (elements exist only at sampled localities -> no map)
##
## NB on results so far: terrain + Sentinel covariates carry ~no signal for Cu (they neither
## beat nor, once regularised, hurt the ~0.62 location-only floor, which is nugget-dominated).
## The strong predictors are the OTHER geochemical elements in the raw table, usable in the
## held-out-CV sense -- see the project notes / supervisor discussion.
##
## Toggles (groups of steps):
RUN_COVARIATES <- TRUE    # FALSE -> skip 06_cv_covariates (the Sentinel-only-in-mean GP check)
RUN_FIGURES    <- TRUE    # FALSE -> skip 18_plot + 19_diagnostics (all plotting)
RUN_EXTRA      <- TRUE    # FALSE -> skip 08/09/10/11 (Matern-shape, quantile GP, GPBoost,
                          #   quantile GPBoost); the quantile/boosted ones are the slow steps
RUN_COV_MODELS <- TRUE    # FALSE -> skip 12 + 13/14/15/16/17 (the covariate models).
                          #   12_extract_covariates needs 'terra' and re-extracts if GRID_M changed.
RUN_SPATIAL_CV <- TRUE    # FALSE -> skip 20_spatial_cv (random vs spatial-block CV comparison)
RUN_GEOVALID   <- TRUE    # FALSE -> skip 21_geologic_validation (overlay the predicted Cu surface
                          #   with the INDEPENDENT interpretation shapefiles; needs sf + 2_data/)
RUN_ELEMENTS   <- TRUE    # FALSE -> skip 22_gpboost_elements (Cu from co-located elements; 2 tunings)

## --- sanity: are we at the project root? -----------------------------------
if (!file.exists("R/00_setup.R"))
  stop("Working directory is not the project root. Open the .Rproj first, ",
       "or setwd() to the folder that contains R/ and functions/.")

## --- package check (fail early with a clear message) -----------------------
need <- c("gpboost", "FNN", "sf")                     # core pipeline
if (RUN_FIGURES)    need <- c(need, "ggplot2", "patchwork")
if (RUN_COV_MODELS) need <- c(need, "terra")          # raster extraction in 12_extract_covariates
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

## --- the pipeline ----------------------------------------------------------
t_all <- Sys.time()
run_step("R/01_prepare.R",      "01  Prepare & verify target from raw data")
run_step("R/03_fit_gp.R",       "03  Fit GP on all localities")
run_step("R/04_cv_evaluate.R",  "04  GP cross-validation (random folds)")
run_step("R/05_predict_grid.R", "05  GP prediction grid")
if (RUN_COVARIATES)
  run_step("R/06_cv_covariates.R", "06  GP + Sentinel covariates (optional)")
run_step("R/07_idw.R",          "07  IDW (native baseline)")
if (RUN_EXTRA) {
  run_step("R/08_matern_shape.R",     "08  GP with estimated Matern shape")
  run_step("R/09_quantile_gp.R",      "09  Quantile-regression GP (tau 0.25/0.75, IQR)")
  run_step("R/10_gpboost.R",          "10  GPBoost: trees on coordinates + Matern GP")
  run_step("R/11_gpboost_quantile.R", "11  Quantile GPBoost (boosted mean + ALD GP)")
}
if (RUN_COV_MODELS) {
  run_step("R/12_extract_covariates.R",   "12  Extract terrain + Sentinel covariates (terra)")
  run_step("R/13_gp_cov.R",                "13  GP + terrain + Sentinel (linear mean)")
  run_step("R/13b_gp_cov_maternshape.R",   "13b GP + terrain + Sentinel, estimated Matern shape")
  run_step("R/14_gpboost_cov.R",           "14  GPBoost + terrain + Sentinel (FEATURES toggle)")
  run_step("R/15_quantile_gp_cov.R",       "15  Quantile GP + covariates")
  run_step("R/16_gpboost_quantile_cov.R",  "16  Quantile GPBoost + covariates")
  if (RUN_ARD) run_step("R/17_gp_kernelcov.R", "17  GP: covariates in mean + ARD kernel")
}
if (RUN_FIGURES) {
  run_step("R/18_plot.R",        "18  GP maps + GP-IDW difference")
  run_step("R/19_diagnostics.R", "19  Full figure suite (cross-model + per-model + bars)")
}
if (RUN_SPATIAL_CV)
  run_step("R/20_spatial_cv.R",  "20  Spatial block CV vs random CV")
if (RUN_GEOVALID)
  run_step("R/21_geologic_validation.R", "21  Geologic validation (predictions vs mapped geology)")
if (RUN_ELEMENTS)
  run_step("R/22_gpboost_elements.R", "22  GPBoost with co-located elements (CV only)")
if (RUN_SPATIAL_CV)        # needs data/processed/spatial_block_folds.csv from 20
  run_step("R/23_quantile_gp_uacqr.R", "23  ALD quantile GP: raw vs CQR vs uncertainty-aware CQR intervals")

organize_figures()   # sort any loose figures into the topic subfolders of output/figures/
cat("\n", strrep("=", 70), "\n",
    sprintf("  PIPELINE COMPLETE in %.1f s. Outputs in %s\n",
            as.numeric(difftime(Sys.time(), t_all, units = "secs")), OUT_DIR),
    strrep("=", 70), "\n", sep = "")
