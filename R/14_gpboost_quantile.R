## 14_gpboost_quantile.R -- QUANTILE regression with GPBoost: boosted trees on the
## coordinates (nonlinear spatial trend) + Matern GP, with the asymmetric-Laplace
## likelihood. This combines the two axes: a BOOSTED mean (like 12) x a QUANTILE
## likelihood (like 11). Location-only, same 20 random folds.
##
## When a gp_model is supplied, gpboost() takes the loss FROM the gp_model's
## likelihood -- so we set likelihood="quantile_regression" on the GPModel and do
## NOT set `objective` in params. The tau-quantile is the LATENT predictor
## (fixed_effect from the trees + random_effect_mean from the GP), obtained with
## pred_latent = TRUE. (pred_latent = FALSE would give the asymmetric-Laplace
## response mean, which is shifted off the quantile for tau != 0.5.)
##
## Outputs: quantile_gpboost_heldout_predictions.csv, quantile_gpboost_cv_summary.csv,
##          quantile_gpboost_prediction_grid.csv

source("R/01_load_data.R")
source("functions/gp_helpers.R")
source("functions/build_grid.R")

TAU_LO <- 0.25; TAU_MID <- 0.50; TAU_HI <- 0.75
NOMINAL <- TAU_HI - TAU_LO
TAUS <- c(lo = TAU_LO, mid = TAU_MID, hi = TAU_HI)
NROUNDS <- 50L                      # modest, fixed (small n; tune later if needed)
GP_COV  <- "matern_estimate_shape"  # or "matern" + cov_fct_shape = MATERN_SHAPE

feat <- function(df) as.matrix(df[, c("X_km", "Y_km")])
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

## boosting params WITHOUT objective (inferred from the gp_model likelihood)
qparams <- list(learning_rate = 0.05, max_depth = 3L,
                min_data_in_leaf = 20L, num_leaves = 7L, verbose = -1L)

make_qgpm <- function(coords, tau) {
  if (GP_COV == "matern_estimate_shape")
    GPModel(gp_coords = coords, cov_function = "matern_estimate_shape",
            likelihood = "quantile_regression", likelihood_additional_param = tau)
  else
    GPModel(gp_coords = coords, cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
            likelihood = "quantile_regression", likelihood_additional_param = tau)
}
fit_qboost <- function(tr, tau)
  gpboost(data = feat(tr), label = tr$y_log10, gp_model = make_qgpm(feat(tr), tau),
          nrounds = NROUNDS, params = qparams, verbose = 0)
## tau-quantile = latent predictor = trees (fixed) + GP (random), on the log10 scale
predict_q <- function(bst, df) {
  p <- predict(bst, data = feat(df), gp_coords_pred = feat(df),
               predict_var = FALSE, pred_latent = TRUE)
  as.numeric(p$fixed_effect + p$random_effect_mean)
}

## ---- CV on the same random folds ------------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
ev <- data.frame(); pa <- data.frame()
cat(sprintf("Quantile-GPBoost CV: tau = %.2f/%.2f/%.2f x 20 folds (boosted mean + ALD GP)\n",
            TAU_LO, TAU_MID, TAU_HI))
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- model$CLUSTER_ID %in% ids_test
  tr <- model[!it, ]; te <- model[it, ]
  qlo  <- predict_q(fit_qboost(tr, TAU_LO),  te)
  qmid <- predict_q(fit_qboost(tr, TAU_MID), te)
  qhi  <- predict_q(fit_qboost(tr, TAU_HI),  te)
  yl <- te$y_log10
  pa <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
              observed_ppm = te$cu_ppm, observed_log10 = yl,
              qlo_log10 = qlo, qmid_log10 = qmid, qhi_log10 = qhi))
  ev <- rbind(ev, data.frame(repeat_id = r,
              pinball_lo  = pinball(yl, qlo,  TAU_LO),
              pinball_mid = pinball(yl, qmid, TAU_MID),
              pinball_hi  = pinball(yl, qhi,  TAU_HI),
              coverage    = mean(yl >= qlo & yl <= qhi)))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pa, file.path(OUT_DIR, "quantile_gpboost_heldout_predictions.csv"), row.names = FALSE)
write.csv(ev, file.path(OUT_DIR, "quantile_gpboost_cv_summary.csv"), row.names = FALSE)

## ---- summary: median accuracy (RMSE + MAE log10), pinball, coverage -------
mae_log10  <- mean(abs(pa$qmid_log10 - pa$observed_log10))
rmse_log10 <- sqrt(mean((pa$qmid_log10 - pa$observed_log10)^2))
cat(sprintf("\n== Quantile-GPBoost, tau=0.5 (median): RMSE(log10)=%.3f | MAE(log10)=%.3f ==\n",
            rmse_log10, mae_log10))
cat("   compare 11 (linear-mean quantile GP) and the Gaussian GP (RMSE 0.627).\n")
cat(sprintf("Mean pinball: lo=%.4f mid=%.4f hi=%.4f | IQR coverage=%.1f%% (nominal %.0f%%)\n",
            mean(ev$pinball_lo), mean(ev$pinball_mid), mean(ev$pinball_hi),
            100 * mean(ev$coverage), 100 * NOMINAL))

## ---- grid surfaces: Q25/Q50/Q75 + IQR (location-only -> griddable) ---------
g <- build_grid(GRID_M)
cat(sprintf("\nGrid @ %g m (%d cells): fitting tau = %.2f/%.2f/%.2f on all data...\n",
            GRID_M, nrow(g), TAU_LO, TAU_MID, TAU_HI))
for (nm in names(TAUS)) {
  q <- predict_q(fit_qboost(model, TAUS[[nm]]), g)
  g[[paste0(nm, "_log10")]] <- q
  g[[paste0(nm, "_ppm")]]   <- 10^q
}
g$iqr_log10 <- g$hi_log10 - g$lo_log10
out <- g[, c("X", "Y", "lo_ppm", "mid_ppm", "hi_ppm",
             "lo_log10", "mid_log10", "hi_log10", "iqr_log10")]
write.csv(out, file.path(OUT_DIR, "quantile_gpboost_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("Saved grid -> %s  (median ppm: min=%.1f median=%.1f max=%.1f)\n",
            file.path(OUT_DIR, "quantile_gpboost_prediction_grid.csv"),
            min(g$mid_ppm), median(g$mid_ppm), max(g$mid_ppm)))
