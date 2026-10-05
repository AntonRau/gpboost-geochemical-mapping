## 14_gpboost_cov.R -- GPBoost WITH covariates, alongside the location-only GPBoost (10).
##   fixed effect  F(X) : boosted trees on (X_km, Y_km, 7 terrain, 12 Sentinel)
##   random effect f(s) : Matern GP on the coordinates
## This is where boosting has the best chance to beat the GP: the trees can exploit the
## terrain/spectral covariates that a location-only model cannot see. Booster tuned by
## gpb.grid.search.tune.parameters(); same 20 random folds as everything else.
## LightGBM handles covariate scale and missing values natively, so the raw covariates
## go straight into the feature matrix.
##
## FEATURES toggle (which covariates the TREES see; the GP stays on coordinates):
##   "all"       : coords + all 19 covariates (original GPBoost+cov)
##   "pca"       : coords + first N_PC covariate PCs  (fewer, de-noised -> less overfit)
##   "elevation" : coords + elevation only (the one covariate that mildly correlates)
##   "coords"    : coords only (= location-only GPBoost, model 10)
## The covariates carry ~no signal, so trimming them brings this model back toward the
## 0.623 location baseline rather than beating it.
##
## Honesty caveat (unchanged): hyperparameters are tuned by the tuner's own 5-fold CV on
## all localities, then re-scored on our 20 folds -> a mild optimistic bias.

source("R/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")

FEATURES <- "pca"      # "all" | "pca" | "elevation" | "coords"
N_PC     <- 3L         # covariate PCs when FEATURES = "pca"

mc <- add_cov_localities(model)

GP_COV <- "matern_estimate_shape"     # "matern_estimate_shape" also possible (slower in the grid search)
record_shape("gpboostcov", if (GP_COV == "matern") "fixed" else "estimated",
             if (GP_COV == "matern") MATERN_SHAPE else NA_real_)
make_gpm <- function(coords) {
  if (GP_COV == "matern_estimate_shape")
    GPModel(gp_coords = coords, cov_function = "matern_estimate_shape", likelihood = "gaussian")
  else
    GPModel(gp_coords = coords, cov_function = "matern",
            cov_fct_shape = MATERN_SHAPE, likelihood = "gaussian")
}
coords <- function(df) as.matrix(df[, c("X_km", "Y_km")])

## ---- tree features per FEATURES mode --------------------------------------
## standardised covariates (train stats) -> PCA input; trees themselves need no scaling.
Zcov <- function(df, st) {
  Z <- as.matrix(df[, COV_ALL, drop = FALSE])
  Z <- sweep(Z, 2, st$center[COV_ALL], "-"); Z <- sweep(Z, 2, st$scale[COV_ALL], "/")
  Z[is.na(Z)] <- 0; Z
}
feat_ctx <- function(tr) {               # training context (only PCA needs one)
  if (FEATURES == "pca") {
    st  <- cov_stats(tr)
    rot <- prcomp(Zcov(tr, st), center = FALSE, scale. = FALSE)$rotation[
             , seq_len(min(N_PC, length(COV_ALL))), drop = FALSE]
    list(st = st, rot = rot)
  } else list()
}
feat_sel <- function(df, ctx = list()) {
  co <- as.matrix(df[, c("X_km", "Y_km")])
  if (FEATURES == "coords")    return(co)
  if (FEATURES == "all")       return(as.matrix(df[, c("X_km", "Y_km", COV_ALL)]))
  if (FEATURES == "elevation") return(cbind(co, elevation = df$elevation))
  cbind(co, Zcov(df, ctx$st) %*% ctx$rot)                      # pca
}
cat(sprintf("FEATURES = %s%s\n", FEATURES,
            if (FEATURES == "pca") sprintf(" (N_PC=%d)", N_PC) else ""))
ctx_all <- feat_ctx(mc)

## ---- tune the booster -----------------------------------------------------
param_grid <- list(
  learning_rate    = c(0.01, 0.05, 0.10),
  max_depth        = c(2L, 3L, 5L),
  num_leaves       = c(7L, 15L, 31L),
  min_data_in_leaf = c(10L, 20L, 50L),
  lambda_l2        = c(0, 1, 10),
  bagging_fraction = c(0.7, 1.0))
NUM_TRY <- 25L

cat("Tuning the booster (with covariates) via gpb.grid.search.tune.parameters...\n")
best_params  <- list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L, min_data_in_leaf = 20L)
best_nrounds <- 50L
tune <- try({
  dall <- gpb.Dataset(data = feat_sel(mc, ctx_all), label = mc$y_log10)
  gpb.grid.search.tune.parameters(param_grid = param_grid, num_try_random = NUM_TRY,
    data = dall, gp_model = make_gpm(coords(mc)),
    nrounds = 500L, early_stopping_rounds = 20L, nfold = 5L,
    metric = "l2", verbose_eval = 0L, cv_seed = SEED)
}, silent = TRUE)
if (!inherits(tune, "try-error")) {
  best_params  <- tune$best_params
  best_nrounds <- max(1L, tune$best_iter)
  cat(sprintf("Tuned CV score (MSE, log10): %.4f  -> RMSE %.3f\n",
              tune$best_score, sqrt(tune$best_score)))
}
params <- c(best_params, list(verbose = -1L))
cat("Best params: ",
    paste(sprintf("%s=%s", names(best_params), unlist(best_params)), collapse = ", "),
    sprintf(" | nrounds=%d\n", best_nrounds))

## ---- CV on the same 20 random folds ---------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
pred_all <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!it, ]; te <- mc[it, ]
  ctx <- feat_ctx(tr)
  bst <- gpboost(data = feat_sel(tr, ctx), label = tr$y_log10, gp_model = make_gpm(coords(tr)),
                 nrounds = best_nrounds, params = params, verbose = 0)
  pr <- predict(bst, data = feat_sel(te, ctx), gp_coords_pred = coords(te),
                predict_var = FALSE, pred_latent = FALSE)
  pred_all <- rbind(pred_all, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                    observed_ppm = te$cu_ppm, predicted_ppm = 10^pr$response_mean))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pred_all, file.path(OUT_DIR, "gpboost_cov_heldout_predictions.csv"), row.names = FALSE)

m <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
cat("\n== GPBoost + terrain + Sentinel (tuned): POOLED ==\n")
print(round(m[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("Reference (pooled RMSE log10): GPBoost location-only 0.624 | GP 3/2 0.627 | IDW 0.662\n")

## ---- full-data fit -> grid surface + importance ---------------------------
bst_full <- gpboost(data = feat_sel(mc, ctx_all), label = mc$y_log10, gp_model = make_gpm(coords(mc)),
                    nrounds = best_nrounds, params = params, verbose = 0)
g  <- add_cov_grid(build_grid(GRID_M))
pg <- predict(bst_full, data = feat_sel(g, ctx_all), gp_coords_pred = coords(g),
              predict_var = TRUE, pred_latent = FALSE)
g$gpboost_cov_log10    <- pg$response_mean
g$gpboost_cov_ppm      <- 10^pg$response_mean
g$gpboost_cov_sd_log10 <- if (!is.null(pg$response_var)) sqrt(pmax(pg$response_var, 0)) else NA_real_
write.csv(g[, c("X", "Y", "gpboost_cov_log10", "gpboost_cov_ppm", "gpboost_cov_sd_log10")],
          file.path(OUT_DIR, "gpboost_cov_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("\nGrid saved (ppm: min=%.1f median=%.1f max=%.1f)\n",
            min(g$gpboost_cov_ppm), median(g$gpboost_cov_ppm), max(g$gpboost_cov_ppm)))

imp <- gpb.importance(bst_full, percentage = TRUE)
write.csv(imp, file.path(OUT_DIR, "gpboost_cov_feature_importance.csv"), row.names = FALSE)
cat("\n== GPBoost feature importance (Gain %) -- do the covariates earn their place? ==\n")
print(imp)
