## run_all.R -- one entry point that runs the whole pipeline in order.
## Open the RStudio project first (so the working directory is the project root),
## then either  source("run_all.R")  or click "Source".
##
## Order of steps and what each produces:
##   00_prepare      raw CSV -> data/processed/copper_model.csv (+ copper_audit.csv), verify = demo
##   02_fit_gp       single GP fit on all 902 localities -> covariance params + beta
##   03_cv_evaluate  GP on the 20 random folds -> gp_random_* (metrics + held-out preds)
##   04_predict_grid GP on all data -> gp_prediction_grid.csv (surface + predictive SD)
##   05_cv_covariates (optional) GP with the 12 Sentinel indices in the mean
##   07_bayes_linreg RFF/trend weight-space model -> bayes_linreg_* (metrics + grid)
##   09_idw          native IDW (3rd model) -> idw_* (metrics + held-out preds + grid)
##   06_plot         GP / RFF maps + GP-IDW difference
##   08_diagnostics  unified demo-style figure suite for GP, RFF and IDW
##
## Toggles:
RUN_COVARIATES <- TRUE    # set FALSE to skip 05_cv_covariates.R (the Sentinel check)
RUN_FIGURES    <- TRUE    # set FALSE to skip 06_plot.R and 08_diagnostics.R (plotting)
RUN_EXTRA      <- TRUE     # set FALSE to skip 10/11/12 (Matern-shape, quantile GP, GPBoost);
                          #   these are slower (quantile GP fits many Laplace-approx models)

## --- sanity: are we at the project root? -----------------------------------
if (!file.exists("R/00_setup.R"))
  stop("Working directory is not the project root. Open the .Rproj first, ",
       "or setwd() to the folder that contains R/ and functions/.")

## --- package check (fail early with a clear message) -----------------------
need <- c("gpboost", "FNN", "sf")                     # core pipeline
if (RUN_FIGURES) need <- c(need, "ggplot2", "patchwork")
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
run_step("R/00_prepare.R",     "00  Prepare & verify target from raw data")
run_step("R/02_fit_gp.R",      "02  Fit GP on all localities")
run_step("R/03_cv_evaluate.R", "03  GP cross-validation (random folds)")
run_step("R/04_predict_grid.R","04  GP prediction grid")
if (RUN_COVARIATES)
  run_step("R/05_cv_covariates.R", "05  GP + Sentinel covariates (optional)")
run_step("R/07_bayes_linreg.R","07  Weight-space model (RFF / trend)")
run_step("R/09_idw.R",         "09  IDW (native, 3rd model)")
if (RUN_EXTRA) {
  run_step("R/10_matern_shape.R","10  GP with estimated Matern shape")
  run_step("R/11_quantile_gp.R", "11  Quantile-regression GP (tau 0.05/0.5/0.95)")
  run_step("R/12_gpboost.R",     "12  GPBoost: trees on Sentinel + Matern GP")
}
if (RUN_FIGURES) {
  run_step("R/06_plot.R",        "06  GP / RFF maps + GP-IDW difference")
  run_step("R/08_diagnostics.R", "08  Unified figure suite (GP, RFF, IDW)")
  if (RUN_EXTRA)
    run_step("R/13_diagnostics_extra.R", "13  Diagnostics for new models + comparison")
}

cat("\n", strrep("=", 70), "\n",
    sprintf("  PIPELINE COMPLETE in %.1f s. Outputs in %s\n",
            as.numeric(difftime(Sys.time(), t_all, units = "secs")), OUT_DIR),
    strrep("=", 70), "\n", sep = "")
