## 11_quantile_gp.R -- quantile-regression GP ALONGSIDE the Gaussian GP.
## Fits a spatial GP with an asymmetric-Laplace likelihood at tau = 0.05, 0.5, 0.95
## (likelihood="quantile_regression", quantile via likelihood_additional_param).
## Same Matern 3/2 kernel and intercept mean, same 20 random folds.
##   - tau = 0.5  gives the conditional MEDIAN -> comparable to the Gaussian GP.
##   - tau = 0.05 / 0.95 give a 90% predictive band -> genuine intervals (what the
##     Gaussian GP's plug-in SD only approximates, and what IDW cannot give).
## Evaluated by pinball (quantile) loss and empirical coverage of the 90% band.

source("R/01_load_data.R")
source("functions/gp_helpers.R")

TAUS <- c(lo = 0.05, mid = 0.50, hi = 0.95)

## pinball / check loss on the log10 scale (lower is better) for one quantile
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

fit_qgp <- function(tr, tau) {
  fitGPModel(gp_coords = as.matrix(tr[, c("X_km", "Y_km")]),
             cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
             X = make_X(tr), y = tr$y_log10,
             likelihood = "quantile_regression", likelihood_additional_param = tau)
}
pred_qgp <- function(gp, te) {
  predict(gp, gp_coords_pred = as.matrix(te[, c("X_km", "Y_km")]),
          X_pred = make_X(te), predict_var = FALSE, predict_response = TRUE)$mu
}

## ---- CV on the same random folds ------------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
ev <- data.frame()   # per (repeat) evaluation
pa <- data.frame()   # all held-out events (log10 quantiles + observed)
cat("Quantile-GP CV: 3 quantiles x 20 folds (Laplace approx -> slower than the Gaussian GP)\n")
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- model$CLUSTER_ID %in% ids_test
  tr <- model[!it, ]; te <- model[it, ]
  q <- sapply(TAUS, function(tau) pred_qgp(fit_qgp(tr, tau), te))   # n_te x 3 (log10)
  yl <- te$y_log10
  pa <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
              observed_ppm = te$cu_ppm, observed_log10 = yl,
              q05_log10 = q[, "lo"], q50_log10 = q[, "mid"], q95_log10 = q[, "hi"]))
  ev <- rbind(ev, data.frame(repeat_id = r,
              pinball05 = pinball(yl, q[, "lo"], 0.05),
              pinball50 = pinball(yl, q[, "mid"], 0.50),
              pinball95 = pinball(yl, q[, "hi"], 0.95),
              coverage90 = mean(yl >= q[, "lo"] & yl <= q[, "hi"])))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pa, file.path(OUT_DIR, "quantile_gp_heldout_predictions.csv"), row.names = FALSE)

## ---- summary: median accuracy, pinball, coverage --------------------------
med <- metrics(pa$observed_ppm, 10^pa$q50_log10)     # median vs Gaussian GP
cat("\n== Quantile GP, tau=0.5 (median): POOLED accuracy ==\n")
print(round(med[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("   reference Gaussian-GP pooled RMSE(log10) = 0.627 (mean-regression, geometric median)\n")
cat(sprintf("\nMean pinball loss (log10):  tau=0.05 %.4f | tau=0.5 %.4f | tau=0.95 %.4f\n",
            mean(ev$pinball05), mean(ev$pinball50), mean(ev$pinball95)))
cat(sprintf("Empirical 90%% interval coverage: %.1f%%  (nominal 90%%)\n",
            100 * mean(ev$coverage90)))
cat("   coverage well below 90% => intervals too narrow; above => too wide.\n")
write.csv(ev, file.path(OUT_DIR, "quantile_gp_cv_summary.csv"), row.names = FALSE)

## ---- grid surfaces: median + 90% band (coordinates only -> no covariates) --
source("functions/build_grid.R")
g <- build_grid(GRID_M)
cat(sprintf("\nQuantile-GP grid @ %g m (%d cells): fitting tau = 0.05, 0.5, 0.95 on all data...\n",
            GRID_M, nrow(g)))
for (nm in names(TAUS)) {
  gp <- fit_qgp(model, TAUS[[nm]])
  mu <- predict(gp, gp_coords_pred = as.matrix(g[, c("X_km", "Y_km")]),
                X_pred = make_X(g), predict_var = FALSE, predict_response = TRUE)$mu
  g[[paste0(nm, "_log10")]] <- mu
  g[[paste0(nm, "_ppm")]]   <- 10^mu
}
out <- g[, c("X", "Y", "lo_ppm", "mid_ppm", "hi_ppm", "lo_log10", "mid_log10", "hi_log10")]
write.csv(out, file.path(OUT_DIR, "quantile_gp_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("Saved -> %s\n", file.path(OUT_DIR, "quantile_gp_prediction_grid.csv")))
cat(sprintf("  median ppm : min=%.1f median=%.1f max=%.1f\n",
            min(g$mid_ppm), median(g$mid_ppm), max(g$mid_ppm)))
cat(sprintf("  90%% band width (log10) : median=%.3f\n", median(g$hi_log10 - g$lo_log10)))
