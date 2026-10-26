## 15_gpboost.R -- GPBoost (location-only), with the BOOSTER PROPERLY TUNED.
##   fixed effect  F(coords) : boosted trees on (X_km, Y_km) -- hyperparameters
##                             tuned by gpb.grid.search.tune.parameters()
##   random effect f(coords) : Matern GP on the coordinates
## Location-only (no Sentinel) -> comparable to the GP/IDW and griddable.
## Same random 10-fold CV for the final comparison.
##
## NESTED CV (functions/tuning.R): the CV score uses, in every outer fold, hyperparameters
## tuned on that fold's TRAINING rows only (inner random 10-fold CV, random search, NUM_TRY_NESTED combos),
## so the held-out localities never influence the tuning. The tuning on ALL localities below
## (NUM_TRY combos) is used only for the full-data fit (grid surface, SHAP).

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/build_grid.R")
source("functions/tuning.R")

feat <- function(df) as.matrix(df[, c("X_km", "Y_km")])

## GP random effect. "matern" (fixed 3/2) keeps tuning tractable; set
## "matern_estimate_shape" to also estimate nu (much slower across the grid search).
GP_COV <- "matern_estimate_shape"
if (!is.null(FIX_NU)) GP_COV <- "matern"     # FIX_NU run: nu fixed, not estimated
record_shape("gpboost", if (GP_COV == "matern") "fixed" else "estimated",
             if (GP_COV == "matern") MATERN_SHAPE else NA_real_)
make_gpm <- function(coords) make_gpb_gpm(coords, GP_COV)

## ---- tune the booster -----------------------------------------------------
param_grid <- PARAM_GRID                          # functions/tuning.R
NUM_TRY <- NUM_TRY_NESTED                         # random-search budget (functions/tuning.R), full-data fit

## REUSE_FULL_TUNING = TRUE: re-use the saved full-data config (same GP_COV) instead of the NUM_TRY-combo
## search on all localities. That config only drives the full-data fit (grid, SHAP values);
## the CV scores use the nested per-fold configs and are not affected.
if (!exists("REUSE_FULL_TUNING")) REUSE_FULL_TUNING <- TRUE
best_params <- list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L,
                    min_data_in_leaf = 20L)        # fallback if the tuner errors
best_nrounds <- 50L
f_cfg <- out_file("gpboost_config.rds")
old_cfg <- if (REUSE_FULL_TUNING && file.exists(f_cfg)) readRDS(f_cfg) else NULL
if (!is.null(old_cfg) && identical(old_cfg$gp_cov, GP_COV) && identical(old_cfg$tune_tag, TUNE_TAG)) {
  cat("Re-using the saved full-data config (REUSE_FULL_TUNING = TRUE):", f_cfg, "\n")
  tune <- structure("reused", class = "try-error")
  best_params  <- old_cfg$params[setdiff(names(old_cfg$params), "verbose")]
  best_nrounds <- old_cfg$nrounds
} else {
cat("Tuning the booster on ALL localities (full-data fit only) ...\n")
tune <- try({
  dall <- gpb.Dataset(data = feat(model), label = model$y_log10)
  gpb.grid.search.tune.parameters(param_grid = param_grid, num_try_random = NUM_TRY,
    data = dall, gp_model = make_gpm(feat(model)),
    nrounds = 500L, early_stopping_rounds = 20L, nfold = INNER_K,
    metric = "l2", verbose_eval = 0L, cv_seed = SEED)
}, silent = TRUE)
if (!inherits(tune, "try-error")) {
  best_params  <- tune$best_params
  best_nrounds <- max(1L, tune$best_iter)
  cat(sprintf("Tuned CV score (MSE, log10): %.4f  -> RMSE %.3f\n",
              tune$best_score, sqrt(tune$best_score)))
}
}
params <- c(best_params, list(verbose = -1L))
cat("Best params: ",
    paste(sprintf("%s=%s", names(best_params), unlist(best_params)), collapse = ", "),
    sprintf(" | nrounds=%d\n", best_nrounds))
## full-data config (grid / SHAP; 22 uses it for its grid only)
save_gpb_config("gpboost", params = params, nrounds = best_nrounds, gp_cov = GP_COV)

## ---- NESTED CV on the same random 10-fold CV ----------------------------------
## each fold: tune on its training rows (cached in output/nested_tuning/, shared with 22 / 40)
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
pred_all <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- model$CLUSTER_ID %in% ids_test
  tr <- model[!it, ]; te <- model[it, ]
  cfg <- nested_cfg("gpboost", "random", r, tr$CLUSTER_ID,
                    function() tune_gpb(feat(tr), tr$y_log10, gp_coords = feat(tr), gp_cov = GP_COV))
  bst <- gpboost(data = feat(tr), label = tr$y_log10, gp_model = make_gpm(feat(tr)),
                 nrounds = cfg$nrounds, params = cfg$params, verbose = 0)
  pr <- predict(bst, data = feat(te), gp_coords_pred = feat(te),
                predict_var = FALSE, pred_latent = FALSE)
  pred_all <- rbind(pred_all, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                    observed_ppm = te$cu_ppm, predicted_ppm = 10^pr$response_mean))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pred_all, out_file("gpboost_heldout_predictions.csv"), row.names = FALSE)
ns <- nested_summary(); ns <- ns[ns$model == "gpboost" & ns$scheme == "random", ]
cat(sprintf("Nested tuning: nrounds per fold median %s (range %s)\n",
            median(as.numeric(ns$nrounds)), paste(range(as.numeric(ns$nrounds)), collapse = "-")))

m <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
cat("\n== GPBoost (nested CV: tuned inside each fold): POOLED ==\n")
print(round(m[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("\nReference (pooled RMSE log10): GP est-shape 0.622 | GP 3/2 0.627 | IDW 0.662\n")

## ---- full-data fit -> grid surface ----------------------------------------
bst_full <- gpboost(data = feat(model), label = model$y_log10, gp_model = make_gpm(feat(model)),
                    nrounds = best_nrounds, params = params, verbose = 0)
g  <- build_grid(GRID_M)
pg <- predict(bst_full, data = feat(g), gp_coords_pred = feat(g),
              predict_var = TRUE, pred_latent = FALSE)
g$gpboost_log10    <- pg$response_mean
g$gpboost_ppm      <- 10^pg$response_mean
g$gpboost_sd_log10 <- if (!is.null(pg$response_var)) sqrt(pmax(pg$response_var, 0)) else NA_real_
write.csv(g[, c("X", "Y", "gpboost_log10", "gpboost_ppm", "gpboost_sd_log10")],
          out_file("gpboost_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("\nGrid saved (ppm: min=%.1f median=%.1f max=%.1f)\n",
            min(g$gpboost_ppm), median(g$gpboost_ppm), max(g$gpboost_ppm)))

## SHAP (TreeSHAP) of the full-data fit: per-locality contribution of each coordinate to the trees +
## the GP posterior mean b(s) as its own term -> gpboost_shap_{importance,values}.csv (figures in 61)
write_shap(shap_gpb(bst_full, feat(model), feat(model)), model$CLUSTER_ID, "gpboost")
