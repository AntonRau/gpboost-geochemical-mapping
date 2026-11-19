## 19d_mean_grids.R -- 100 m prediction grids of the mean models that had no map yet, so that every
## mapping model of Results 1 can be shown as a surface (GP, IDW, GPBoost, GP + cov and GPBoost + cov
## already write their grids in 10 / 13 / 15 / 16 / 18):
##   Linear (coords), Linear + cov       Gaussian linear model without GP, as in 19_linear
##   Boosting (coords), Boosting + cov   L2 boosting without GP, as in 19b
##   RF (coords), RF + cov               random forest, as in 19c
##   RF + GP (coords), RF + GP + cov     random forest + Matern GP kriged on its out-of-bag residuals, as in 19c
## Full-data fits on all localities. The boosting and forest configs are tuned ONCE on all localities
## with the same tuner and budget as the nested CV (tune_boost_nogp / tune_rf) and cached next to the
## fold configs as nested_tuning/{boost,rf}_<key>_full_rep00.rds; the CV scores are not affected.
## Covariate features as in 18 / 19b / 19c (first N_PC covariate PCs, PCA on all localities); the
## linear + cov design uses all standardised covariates, as 16 and 19_linear do.
## Elements models are not mapped: the elements are known only at the sampled localities.
##
## Run:  FIX_NU <- 0.5; TARGET <- "Cu"; source("R/1_mean/19d_mean_grids.R")   (then TARGET <- "Fe")
##       on Euler as 4 parallel jobs (Cu / Fe x coords / cov):  bash R/tools/grids19d.sh
## Outputs (results/1_mean): {linear,boost,rf,rfgp}{,_cov}_prediction_grid.csv
##                           columns X, Y, <model>_log10, <model>_ppm

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")
source("functions/tuning.R")
source("functions/rf.R")

CFG_COV <- load_gpb_config("gpboost_cov", list(features = COV_FEATURES, n_pc = COV_N_PC))     # same features as 18 / 19b / 19c
g0 <- build_grid(GRID_M)

SETS <- list(list(key = "coords", suf = "", dat = model, grid = g0,
                  Xlin = function(tr, df) make_Xtrend(df, coord_stats(tr))))
if (file.exists(.cov_loc_path()))
  SETS <- c(SETS, list(list(key = "cov", suf = "_cov", dat = add_cov_localities(model), grid = add_cov_grid(g0),
                            Xlin = function(tr, df) { st <- cov_stats(tr); make_Xcov(df, st$center, st$scale) })))
## optional: GRID_SETS <- "coords" (or "cov") before source() runs only that feature set, so the sets can
## run as parallel jobs (R/tools/grids19d.sh); default: both
if (exists("GRID_SETS")) SETS <- Filter(function(s) s$key %in% GRID_SETS, SETS)

save_grid <- function(g, name, mu) {
  out <- data.frame(X = g$X, Y = g$Y, mu, 10^mu)
  names(out)[3:4] <- paste0(name, c("_log10", "_ppm"))
  write.csv(out, out_file(paste0(name, "_prediction_grid.csv")), row.names = FALSE)
  cat(sprintf("%-10s grid saved (ppm: min=%.1f median=%.1f max=%.1f)\n",
              name, min(10^mu), median(10^mu), max(10^mu)))
}

for (s in SETS) {
  t0 <- Sys.time()
  d <- s$dat; g <- s$grid
  ## linear model without GP (Gaussian likelihood), standardisation from all localities
  save_grid(g, paste0("linear", s$suf), pred_lin(fit_lin(s$Xlin(d, d), d$y_log10), s$Xlin(d, g))$mu)
  ## boosting without GP: trees and rounds tuned on all localities (random inner folds)
  fb <- nogp_features(s$key, CFG_COV$features, CFG_COV$n_pc)
  cb <- nested_cfg(paste0("boost_", s$key), "full", 0, d$CLUSTER_ID, function() tune_boost_nogp(fb, d))
  save_grid(g, paste0("boost", s$suf), pred_boost_nogp(fb, d, g, cb))
  ## random forest (config tuned on random inner folds, as boosting) and RF + GP (residual kriging)
  fr <- rf_features(s$key, CFG_COV$features, CFG_COV$n_pc)
  cr <- nested_cfg(paste0("rf_", s$key), "full", 0, d$CLUSTER_ID, function() tune_rf(fr, d, folds = rf_folds(d, "full")))
  save_grid(g, paste0("rf", s$suf),   pred_rf(fr, d, g, cr))
  save_grid(g, paste0("rfgp", s$suf), pred_rfgp(fr, d, g, cr))
  cat(sprintf("== %s done (%.0fs)\n", s$key, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
