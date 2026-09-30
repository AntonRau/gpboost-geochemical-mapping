## 11_quantile_gp.R -- quantile-regression GP ALONGSIDE the Gaussian GP.
## Spatial GP with the asymmetric-Laplace likelihood (Fisher-Laplace inference of
## Nava & Sigrist 2026, arXiv:2605.21197 -- what GPBoost's likelihood="quantile_regression"
## implements). Same Matern 3/2 kernel and intercept mean, same 20 random folds.
##
## Quantiles: tau = 0.25, 0.5, 0.75.
##   - tau = 0.5             -> conditional MEDIAN (comparable to the Gaussian GP).
##   - IQR = Q0.75 - Q0.25   -> predictive-uncertainty measure (supervisor's request).
## The central interval [Q0.25, Q0.75] has nominal coverage 50% (= TAU_HI - TAU_LO).
## To also get a 90% band later, add 0.05/0.95 to the tau grid below.
## Evaluated by pinball (quantile) loss, IQR-interval coverage, and median accuracy.

source("R/01_load_data.R")
source("functions/gp_helpers.R")

TAU_LO <- 0.25; TAU_MID <- 0.50; TAU_HI <- 0.75
NOMINAL <- TAU_HI - TAU_LO                       # 0.50 central-interval coverage
TAUS <- c(lo = TAU_LO, mid = TAU_MID, hi = TAU_HI)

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
ev <- data.frame(); pa <- data.frame()
cat(sprintf("Quantile-GP CV: tau = %.2f / %.2f / %.2f x 20 folds (Laplace approx -> slow)\n",
            TAU_LO, TAU_MID, TAU_HI))
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- model$CLUSTER_ID %in% ids_test
  tr <- model[!it, ]; te <- model[it, ]
  q <- sapply(TAUS, function(tau) pred_qgp(fit_qgp(tr, tau), te))   # n_te x 3 (log10)
  yl <- te$y_log10
  pa <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
              observed_ppm = te$cu_ppm, observed_log10 = yl,
              qlo_log10 = q[, "lo"], qmid_log10 = q[, "mid"], qhi_log10 = q[, "hi"]))
  ev <- rbind(ev, data.frame(repeat_id = r,
              pinball_lo  = pinball(yl, q[, "lo"],  TAU_LO),
              pinball_mid = pinball(yl, q[, "mid"], TAU_MID),
              pinball_hi  = pinball(yl, q[, "hi"],  TAU_HI),
              coverage    = mean(yl >= q[, "lo"] & yl <= q[, "hi"]),
              iqr_log10   = mean(q[, "hi"] - q[, "lo"])))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pa, file.path(OUT_DIR, "quantile_gp_heldout_predictions.csv"), row.names = FALSE)
write.csv(ev, file.path(OUT_DIR, "quantile_gp_cv_summary.csv"), row.names = FALSE)

## ---- summary: median accuracy, pinball, IQR coverage ----------------------
med <- metrics(pa$observed_ppm, 10^pa$qmid_log10)     # median vs Gaussian GP
cat("\n== Quantile GP, tau=0.5 (median): POOLED accuracy ==\n")
print(round(med[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("   reference Gaussian-GP pooled RMSE(log10) = 0.627 (mean-regression, geometric median)\n")
cat(sprintf("\nMean pinball loss (log10):  tau=%.2f %.4f | tau=%.2f %.4f | tau=%.2f %.4f\n",
            TAU_LO, mean(ev$pinball_lo), TAU_MID, mean(ev$pinball_mid), TAU_HI, mean(ev$pinball_hi)))
cat(sprintf("IQR-interval [%.2f, %.2f] coverage: %.1f%%  (nominal %.0f%%)\n",
            TAU_LO, TAU_HI, 100 * mean(ev$coverage), 100 * NOMINAL))
cat(sprintf("Mean held-out IQR width (log10): %.3f  (= factor %.2fx in ppm)\n",
            mean(ev$iqr_log10), 10^mean(ev$iqr_log10)))
cat("   coverage below 50% => IQR too narrow; above => too wide (see CQR next for a guarantee).\n")

## ---- grid surfaces: 25/50/75 quantiles + IQR-uncertainty map ---------------
source("functions/build_grid.R")
g <- build_grid(GRID_M)
cat(sprintf("\nQuantile-GP grid @ %g m (%d cells): fitting tau = %.2f / %.2f / %.2f on all data...\n",
            GRID_M, nrow(g), TAU_LO, TAU_MID, TAU_HI))
for (nm in names(TAUS)) {
  gp <- fit_qgp(model, TAUS[[nm]])
  mu <- predict(gp, gp_coords_pred = as.matrix(g[, c("X_km", "Y_km")]),
                X_pred = make_X(g), predict_var = FALSE, predict_response = TRUE)$mu
  g[[paste0(nm, "_log10")]] <- mu
  g[[paste0(nm, "_ppm")]]   <- 10^mu
}
g$iqr_log10     <- g$hi_log10 - g$lo_log10        # IQR uncertainty on the log10 scale
g$iqr_ppm_ratio <- g$hi_ppm / g$lo_ppm            # multiplicative IQR on the ppm scale
out <- g[, c("X", "Y", "lo_ppm", "mid_ppm", "hi_ppm",
             "lo_log10", "mid_log10", "hi_log10", "iqr_log10", "iqr_ppm_ratio")]
write.csv(out, file.path(OUT_DIR, "quantile_gp_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("Saved -> %s\n", file.path(OUT_DIR, "quantile_gp_prediction_grid.csv")))
cat(sprintf("  median ppm : min=%.1f median=%.1f max=%.1f\n",
            min(g$mid_ppm), median(g$mid_ppm), max(g$mid_ppm)))
cat(sprintf("  IQR (log10): min=%.3f median=%.3f max=%.3f  (higher = more uncertain)\n",
            min(g$iqr_log10), median(g$iqr_log10), max(g$iqr_log10)))
