## 12_gpboost.R -- GPBoost using LOCATION ONLY (no Sentinel covariates), so it is
## directly comparable to the GP and IDW (same inputs: coordinates) AND can predict
## on the full grid (coordinates exist everywhere; Sentinel did not).
##   fixed effect  F(coords) : boosted trees on the (X_km, Y_km) coordinates -> a
##                             nonlinear spatial TREND for the mean
##   random effect f(coords) : Matern GP (smoothness nu estimated) on the same
##                             coordinates -> smooth residual spatial correlation
## The Sentinel bands were found uninformative (linear mean in 05, and earlier the
## Sentinel-feature GPBoost), so they are dropped. This GPBoost therefore asks a
## different question: does a boosted nonlinear spatial trend add anything over the
## plain GP's constant mean? Evaluated on the SAME 20 random folds (-> vs GP 0.627).

source("R/01_load_data.R")
source("functions/gp_helpers.R")
source("functions/build_grid.R")

feat <- function(df) as.matrix(df[, c("X_km", "Y_km")])   # trees on coordinates only

params <- list(objective = "regression_l2", learning_rate = 0.05,
               max_depth = 3L, min_data_in_leaf = 20L, num_leaves = 7L, verbose = -1L)

## GP random effect: Matern with smoothness nu estimated (set GP_COV <- "matern"
## + cov_fct_shape = MATERN_SHAPE to fix nu = 3/2 instead).
GP_COV <- "matern_estimate_shape"
make_gpm <- function(coords) {
  if (GP_COV == "matern_estimate_shape")
    GPModel(gp_coords = coords, cov_function = "matern_estimate_shape", likelihood = "gaussian")
  else
    GPModel(gp_coords = coords, cov_function = "matern",
            cov_fct_shape = MATERN_SHAPE, likelihood = "gaussian")
}

## ---- pick nrounds by GPBoost's own CV on all data -------------------------
cat("Choosing nrounds via gpb.cv (GP random effect + trees on coordinates)...\n")
best_nrounds <- 100L
try({
  dall <- gpb.Dataset(data = feat(model), label = model$y_log10)
  cv <- gpb.cv(params = params, data = dall, gp_model = make_gpm(feat(model)),
               nrounds = 300L, nfold = 4L, eval = "l2",
               early_stopping_rounds = 15L, verbose = -1L)
  best_nrounds <- max(1L, cv$best_iter)
}, silent = TRUE)
cat(sprintf("Using nrounds = %d\n", best_nrounds))

## ---- CV on the same 20 random folds ---------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
pred_all <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- model$CLUSTER_ID %in% ids_test
  tr <- model[!it, ]; te <- model[it, ]
  bst <- gpboost(data = feat(tr), label = tr$y_log10, gp_model = make_gpm(feat(tr)),
                 nrounds = best_nrounds, params = params, verbose = 0)
  pr <- predict(bst, data = feat(te), gp_coords_pred = feat(te),
                predict_var = FALSE, pred_latent = FALSE)
  pred_all <- rbind(pred_all, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                    observed_ppm = te$cu_ppm, predicted_ppm = 10^pr$response_mean))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pred_all, file.path(OUT_DIR, "gpboost_heldout_predictions.csv"), row.names = FALSE)

m <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
cat("\n== GPBoost (trees on coordinates + Matern GP): POOLED over all hold-out events ==\n")
print(round(m[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("\nReference (pooled RMSE log10): GP intercept 0.627 | IDW 0.662\n")
cat("~0.627 => the boosted spatial trend adds nothing over the plain GP mean.\n")

## ---- full-data fit -> grid surface (now possible: coords exist on the grid) -
bst_full <- gpboost(data = feat(model), label = model$y_log10, gp_model = make_gpm(feat(model)),
                    nrounds = best_nrounds, params = params, verbose = 0)
g  <- build_grid(GRID_M)
pg <- predict(bst_full, data = feat(g), gp_coords_pred = feat(g),
              predict_var = TRUE, pred_latent = FALSE)
g$gpboost_log10    <- pg$response_mean
g$gpboost_ppm      <- 10^pg$response_mean
g$gpboost_sd_log10 <- if (!is.null(pg$response_var)) sqrt(pmax(pg$response_var, 0)) else NA_real_
out <- g[, c("X", "Y", "gpboost_log10", "gpboost_ppm", "gpboost_sd_log10")]
write.csv(out, file.path(OUT_DIR, "gpboost_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("\nGrid saved -> %s  (ppm: min=%.1f median=%.1f max=%.1f)\n",
            file.path(OUT_DIR, "gpboost_prediction_grid.csv"),
            min(g$gpboost_ppm), median(g$gpboost_ppm), max(g$gpboost_ppm)))

## feature importance: which coordinate axis the trees use (minor diagnostic)
imp <- gpb.importance(bst_full, percentage = TRUE)
write.csv(imp, file.path(OUT_DIR, "gpboost_feature_importance.csv"), row.names = FALSE)
cat("\n== GPBoost coordinate importance (Gain %) ==\n"); print(imp)
