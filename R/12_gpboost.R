## 12_gpboost.R -- the full GPBoost algorithm: gradient tree-boosting for the mean
## PLUS a Matern GP random effect for the residual spatial correlation.
##   fixed effect  F(x) : boosted trees over the 12 Sentinel covariates
##   random effect b(s) : Matern GP on the coordinates, smoothness nu ESTIMATED
##                        (cov_function="matern_estimate_shape"; see GP_COV below)
## This is the step beyond the linear-mean GP: trees can capture nonlinear covariate
## effects the linear mean (05_cv_covariates.R) could not. Evaluated on the SAME
## 20 random folds -> directly comparable to the GP (0.627) and GP+linear-Sentinel (0.633).
##
## Note on the grid: boosting needs the covariates AT the prediction location. Sentinel
## indices exist only at the 902 localities, not on the grid, so a full-quadrangle GPBoost
## surface would first require sampling the Sentinel raster on the grid. Here we therefore
## report the CV comparison; the surface step is deferred until covariates are on the grid.

source("R/01_load_data.R")
source("functions/gp_helpers.R")

SENT <- sprintf("s2_%02d", 1:12)
mc <- merge(model, sentinel[, c("CLUSTER_ID", SENT)], by = "CLUSTER_ID")
mc <- mc[order(mc$CLUSTER_ID), ]
feat <- function(df) as.matrix(df[, SENT])          # trees handle NA + scale internally

## boosting hyperparameters (modest; small n) -- tune later if promising
params <- list(objective = "regression_l2", learning_rate = 0.05,
               max_depth = 3L, min_data_in_leaf = 20L, num_leaves = 7L, verbose = -1L)

## GP random effect: Matern with the smoothness nu ESTIMATED from the data
## (set GP_COV <- "matern" + cov_fct_shape = MATERN_SHAPE to fix nu = 3/2 instead).
GP_COV <- "matern_estimate_shape"
make_gpm <- function(coords) {
  if (GP_COV == "matern_estimate_shape")
    GPModel(gp_coords = coords, cov_function = "matern_estimate_shape", likelihood = "gaussian")
  else
    GPModel(gp_coords = coords, cov_function = "matern",
            cov_fct_shape = MATERN_SHAPE, likelihood = "gaussian")
}

## ---- pick nrounds by GPBoost's own CV on all data -------------------------
cat("Choosing nrounds via gpb.cv (GP random effect + Sentinel trees)...\n")
best_nrounds <- 100L
try({
  dall <- gpb.Dataset(data = feat(mc), label = mc$y_log10)
  gpm  <- make_gpm(as.matrix(mc[, c("X_km", "Y_km")]))
  cv <- gpb.cv(params = params, data = dall, gp_model = gpm, nrounds = 300L,
               nfold = 4L, eval = "l2", early_stopping_rounds = 15L, verbose = -1L)
  best_nrounds <- max(1L, cv$best_iter)
}, silent = TRUE)
cat(sprintf("Using nrounds = %d\n", best_nrounds))

## ---- CV on the same 20 random folds ---------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
pred_all <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!it, ]; te <- mc[it, ]
  gpm <- make_gpm(as.matrix(tr[, c("X_km", "Y_km")]))
  bst <- gpboost(data = feat(tr), label = tr$y_log10, gp_model = gpm,
                 nrounds = best_nrounds, params = params, verbose = 0)
  pr <- predict(bst, data = feat(te), gp_coords_pred = as.matrix(te[, c("X_km", "Y_km")]),
                predict_var = FALSE, pred_latent = FALSE)
  pred_all <- rbind(pred_all, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                    observed_ppm = te$cu_ppm, predicted_ppm = 10^pr$response_mean))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pred_all, file.path(OUT_DIR, "gpboost_heldout_predictions.csv"), row.names = FALSE)

## ---- full-data fit -> feature importance (which Sentinel bands matter) ------
gpm_full <- make_gpm(as.matrix(mc[, c("X_km", "Y_km")]))
bst_full <- gpboost(data = feat(mc), label = mc$y_log10, gp_model = gpm_full,
                    nrounds = best_nrounds, params = params, verbose = 0)
imp <- gpb.importance(bst_full, percentage = TRUE)
write.csv(imp, file.path(OUT_DIR, "gpboost_feature_importance.csv"), row.names = FALSE)
cat("\n== GPBoost feature importance (Gain %) ==\n"); print(imp)

m <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
cat("\n== GPBoost (trees on Sentinel + Matern GP): POOLED over all hold-out events ==\n")
print(round(m[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("\nReferences (pooled RMSE log10):\n")
cat("  GP intercept (spatial only)      : 0.627\n")
cat("  GP + 12 Sentinel (linear mean)   : 0.633\n")
cat("  IDW_log10                        : 0.662\n")
cat("If GPBoost <= 0.627, the trees add nonlinear covariate signal; if ~0.63, they do not.\n")
