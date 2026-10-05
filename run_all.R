## run_all.R -- one entry point that runs the whole pipeline in order.
## Open the RStudio project first (so the working directory is the project root),
## then either  source("run_all.R")  or click "Source".
##
## Scripts are numbered 00-19 in run order (no gaps). 00_setup + 02_load_data are
## infrastructure sourced by the others; the rest are the steps below.
##   01_prepare           raw CSV -> data/processed/copper_model.csv, verify = demo
##   03_fit_gp            single GP fit on all 902 localities -> covariance params + beta
##   04_cv_evaluate       GP on the 20 random folds -> gp_random_* (metrics + held-out preds)
##   05_predict_grid      GP on all data -> gp_prediction_grid.csv (surface + predictive SD)
##   06_cv_covariates     (optional) GP with the 12 Sentinel indices in the mean
##   07_idw               native IDW baseline -> idw_* (metrics + held-out preds + grid)
##   08_matern_shape      GP with estimated Matern smoothness
##   09_quantile_gp       quantile-regression GP (tau 0.25/0.5/0.75, IQR)
##   10_gpboost           GPBoost: trees on coordinates + Matern GP
##   11_gpboost_quantile  quantile GPBoost (boosted mean + ALD GP)
##   12_extract_covariates terrain + Sentinel covariates (needs 'terra') for the cov models
##   13_gp_cov            GP + covariates (linear mean)
##   14_gpboost_cov       GPBoost + covariates (FEATURES toggle)
##   15_quantile_gp_cov   quantile GP + covariates
##   16_gpboost_quantile_cov quantile GPBoost + covariates
##   17_gp_kernelcov      GP: covariates in mean + ARD kernel (regularisation toggles)
##   18_plot              GP maps + GP-IDW difference
##   19_diagnostics       full figure suite (cross-model + per-model + comparison bars)
##
## Toggles:
RUN_COVARIATES <- TRUE    # set FALSE to skip 06_cv_covariates.R (the Sentinel-only GP check)
RUN_FIGURES    <- TRUE    # set FALSE to skip 18_plot.R and 19_diagnostics.R (plotting)
RUN_EXTRA      <- TRUE    # set FALSE to skip 08/09/10/11 (Matern-shape, quantile GP, GPBoost,
                          #   quantile GPBoost); some are slow (Laplace-approx / boosting)
RUN_COV_MODELS <- TRUE    # set FALSE to skip 12 + 13/14/15/16/17 (the covariate models).
                          #   12_extract_covariates needs 'terra' and re-extracts if GRID_M changed.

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
  run_step("R/09_quantile_gp.R",      "09  Quantile-regression GP (tau 0.25/0.5/0.75, IQR)")
  run_step("R/10_gpboost.R",          "10  GPBoost: trees on coordinates + Matern GP")
  run_step("R/11_gpboost_quantile.R", "11  Quantile GPBoost (boosted mean + ALD GP)")
}
if (RUN_COV_MODELS) {
  run_step("R/12_extract_covariates.R",   "12  Extract terrain + Sentinel covariates (terra)")
  run_step("R/13_gp_cov.R",                "13  GP + terrain + Sentinel (linear mean)")
  run_step("R/14_gpboost_cov.R",           "14  GPBoost + terrain + Sentinel (FEATURES toggle)")
  run_step("R/15_quantile_gp_cov.R",       "15  Quantile GP + covariates")
  run_step("R/16_gpboost_quantile_cov.R",  "16  Quantile GPBoost + covariates")
  run_step("R/17_gp_kernelcov.R",          "17  GP: covariates in mean + ARD kernel")
}
if (RUN_FIGURES) {
  run_step("R/18_plot.R",        "18  GP maps + GP-IDW difference")
  run_step("R/19_diagnostics.R", "19  Full figure suite (cross-model + per-model + bars)")
}

cat("\n", strrep("=", 70), "\n",
    sprintf("  PIPELINE COMPLETE in %.1f s. Outputs in %s\n",
            as.numeric(difftime(Sys.time(), t_all, units = "secs")), OUT_DIR),
    strrep("=", 70), "\n", sep = "")
