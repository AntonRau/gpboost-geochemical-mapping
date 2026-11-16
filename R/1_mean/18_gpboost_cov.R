## 18_gpboost_cov.R -- GPBoost WITH covariates, alongside the location-only GPBoost (15).
##   fixed effect  F(X) : boosted trees on (X_km, Y_km, 7 terrain, 12 Sentinel, 5 Sentinel PCA)
##   random effect f(s) : Matern GP on the coordinates
## This is where boosting has the best chance to beat the GP: the trees can exploit the
## terrain/spectral covariates that a location-only model cannot see. Booster tuned by
## gpb.grid.search.tune.parameters(); same random 10-fold CV as everything else.
## LightGBM handles covariate scale and missing values natively, so the raw covariates
## go straight into the feature matrix.
##
## FEATURES toggle (which covariates the TREES see; the GP stays on coordinates):
##   "all"       : coords + all 24 covariates (COV_ALL)                  -> model "gpboost_covall"
##   "pca"       : coords + first N_PC covariate PCs  (fewer, de-noised)  -> model "gpboost_cov" (default)
##   "elevation" : coords + elevation only (the one covariate that mildly correlates)
##   "coords"    : coords only (= location-only GPBoost, model 15)
## Set it BEFORE source(), e.g.  FEATURES <- "all"; source("R/1_mean/18_gpboost_cov.R").
## The default is the run's design COV_FEATURES (00_setup.R; "pca" unless the run is an all-covariates run,
## COV_FEATURES <- "all" -> output..._allcov/, where "all" is the default and IS the model "gpboost_cov").
## Every FEATURES value other than the run's design is its own model: STEM = "gpboost_cov<FEATURES>" names its
## config (<STEM>_config.rds), its nested-tuning cache (nested_tuning/<STEM>_*), its held-out
## predictions, grid and SHAP files, so the variants never overwrite each other and never share a
## fold config. "gpboost_covall" is the design model of stage 7 (R/7_design/, active learning) and is
## scored under k-means CV by 40 (model "GPBoost + cov (all)") once its config exists.
## The covariates carry ~no signal, so trimming them brings this model back toward the
## 0.623 location baseline rather than beating it.
##
## NESTED CV (functions/tuning.R): every outer fold is scored with hyperparameters tuned on
## its own training rows (same FEATURES, PCA fitted on those rows). The tuning on ALL
## localities is used only for the full-data fit (grid, SHAP).

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")
source("functions/tuning.R")

if (!exists("FEATURES")) FEATURES <- COV_FEATURES   # "all" | "pca" | "elevation" | "coords"; default = the run's design
N_PC     <- COV_N_PC   # covariate PCs when FEATURES = "pca"
STEM     <- if (identical(FEATURES, COV_FEATURES)) "gpboost_cov" else paste0("gpboost_cov", FEATURES)
KEY      <- gsub("_", "", STEM)                 # model_shape_sources.csv key (gpboostcov, gpboostcovall, ...)

mc <- add_cov_localities(model)

GP_COV <- "matern_estimate_shape"     # "matern_estimate_shape" also possible (slower in the grid search)
if (!is.null(FIX_NU)) GP_COV <- "matern"     # FIX_NU run: nu fixed, not estimated
record_shape(KEY, if (GP_COV == "matern") "fixed" else "estimated",
             if (GP_COV == "matern") MATERN_SHAPE else NA_real_)
make_gpm <- function(coords) make_gpb_gpm(coords, GP_COV)
coords <- function(df) as.matrix(df[, c("X_km", "Y_km")])

## ---- tree features per FEATURES mode --------------------------------------
## shared with 40_kmeans_cv.R (functions/covariates.R): PCA fitted on the training fold only
feat_ctx <- function(tr) gpb_feat_ctx(tr, FEATURES, N_PC)
feat_sel <- function(df, ctx = list()) gpb_feat(df, ctx, FEATURES)
cat(sprintf("FEATURES = %s%s -> model %s\n", FEATURES,
            if (FEATURES == "pca") sprintf(" (N_PC=%d)", N_PC) else "", STEM))
ctx_all <- feat_ctx(mc)

## ---- tune the booster -----------------------------------------------------
param_grid <- PARAM_GRID                          # functions/tuning.R
NUM_TRY <- NUM_TRY_NESTED                         # random-search budget (functions/tuning.R), full-data fit

## REUSE_FULL_TUNING = TRUE: re-use the saved full-data config (same GP_COV / FEATURES / N_PC) instead
## of the NUM_TRY-combo search on all localities. That config only drives the full-data fit (grid, feature
## SHAP); the CV scores use the nested per-fold configs and are not affected.
if (!exists("REUSE_FULL_TUNING")) REUSE_FULL_TUNING <- TRUE
best_params  <- list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L, min_data_in_leaf = 20L)
best_nrounds <- 50L
f_cfg <- out_file(paste0(STEM, "_config.rds"))
old_cfg <- if (REUSE_FULL_TUNING && file.exists(f_cfg)) readRDS(f_cfg) else NULL
reuse <- !is.null(old_cfg) && identical(old_cfg$gp_cov, GP_COV) &&
         identical(old_cfg$features, FEATURES) && identical(as.integer(old_cfg$n_pc), as.integer(N_PC)) &&
         identical(old_cfg$tune_tag, TUNE_TAG)
if (reuse) {
  cat("Re-using the saved full-data config (REUSE_FULL_TUNING = TRUE):", f_cfg, "\n")
  tune <- structure("reused", class = "try-error")
  best_params  <- old_cfg$params[setdiff(names(old_cfg$params), "verbose")]
  best_nrounds <- old_cfg$nrounds
} else {
cat("Tuning the booster (with covariates) via gpb.grid.search.tune.parameters...\n")
tune <- try({
  dall <- gpb.Dataset(data = feat_sel(mc, ctx_all), label = mc$y_log10)
  gpb.grid.search.tune.parameters(param_grid = param_grid, num_try_random = NUM_TRY,
    data = dall, gp_model = make_gpm(coords(mc)),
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
## full-data config (grid / SHAP; FEATURES + N_PC are read by 23, 40 and 70)
save_gpb_config(STEM, params = params, nrounds = best_nrounds, gp_cov = GP_COV,
                features = FEATURES, n_pc = N_PC)

## ---- NESTED CV on the same random 10-fold CV (fold configs shared with 23 / 40) ----
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
pred_all <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!it, ]; te <- mc[it, ]
  ctx <- feat_ctx(tr)
  cfg <- nested_cfg(STEM, "random", r, tr$CLUSTER_ID,
                    function() tune_gpb(feat_sel(tr, ctx), tr$y_log10, gp_coords = coords(tr), gp_cov = GP_COV))
  bst <- gpboost(data = feat_sel(tr, ctx), label = tr$y_log10, gp_model = make_gpm(coords(tr)),
                 nrounds = cfg$nrounds, params = cfg$params, verbose = 0)
  pr <- predict(bst, data = feat_sel(te, ctx), gp_coords_pred = coords(te),
                predict_var = FALSE, pred_latent = FALSE)
  pred_all <- rbind(pred_all, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                    observed_ppm = te$y_ppm, predicted_ppm = 10^pr$response_mean))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pred_all, out_file(paste0(STEM, "_heldout_predictions.csv")), row.names = FALSE)

m <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
cat(sprintf(paste0("\n== GPBoost + terrain + ", SPEC_LABEL, " [%s] (nested CV): POOLED ==\n"), FEATURES))
print(round(m[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("Reference (pooled RMSE log10): GPBoost location-only 0.624 | GP 3/2 0.627 | IDW 0.662\n")

## ---- full-data fit -> grid surface + SHAP ---------------------------
bst_full <- gpboost(data = feat_sel(mc, ctx_all), label = mc$y_log10, gp_model = make_gpm(coords(mc)),
                    nrounds = best_nrounds, params = params, verbose = 0)
g  <- add_cov_grid(build_grid(GRID_M))
pg <- predict(bst_full, data = feat_sel(g, ctx_all), gp_coords_pred = coords(g),
              predict_var = TRUE, pred_latent = FALSE)
g[[paste0(STEM, "_log10")]]    <- pg$response_mean
g[[paste0(STEM, "_ppm")]]      <- 10^pg$response_mean
g[[paste0(STEM, "_sd_log10")]] <- if (!is.null(pg$response_var)) sqrt(pmax(pg$response_var, 0)) else NA_real_
write.csv(g[, c("X", "Y", paste0(STEM, c("_log10", "_ppm", "_sd_log10")))],
          out_file(paste0(STEM, "_prediction_grid.csv")), row.names = FALSE)
cat(sprintf("\nGrid saved (ppm: min=%.1f median=%.1f max=%.1f)\n",
            min(g[[paste0(STEM, "_ppm")]]), median(g[[paste0(STEM, "_ppm")]]), max(g[[paste0(STEM, "_ppm")]])))

## SHAP (TreeSHAP) of the full-data fit -- do the covariates earn their place next to the coordinates
## and the GP? -> <STEM>_shap_{importance,values}.csv (importance + dependence figures in 61)
write_shap(shap_gpb(bst_full, feat_sel(mc, ctx_all), coords(mc)), mc$CLUSTER_ID, STEM)
