## 09_quantile_gp.R -- quantile-regression GP ALONGSIDE the Gaussian GP.
## Spatial GP with the asymmetric-Laplace likelihood (Fisher-Laplace inference of
## Nava & Sigrist 2026, arXiv:2605.21197 -- what GPBoost's likelihood="quantile_regression"
## implements). Intercept mean, same 20 random folds.
##
## KERNEL: fixed Matern (cov_function="matern"), smoothness set by SHAPE_SOURCE below.
##   "fixed_32"          -> nu = 3/2 (MATERN_SHAPE); like-for-like with the Gaussian GP + IDW.
##   "gaussian_estimate" -> nu estimated ONCE on the stable Gaussian GP, clamped + snapped to
##                          the nearest {0.5,1.5,2.5} (see resolve_matern_shape in gp_helpers).
## nu is NOT estimated inside the quantile fit itself (weakly identified under the ALD
## likelihood -> degenerate/unstable); the same toggle is used in the quantile GPBoost
## models 11/16. Report both to show the quantile results are insensitive to the smoothness.
##
## Quantiles: tau = 0.25, 0.5, 0.75.  IQR = Q0.75 - Q0.25 is the predictive-uncertainty
## measure (spread of the RESPONSE). Separately, each quantile surface carries a posterior
## STANDARD ERROR (how well we know that quantile line -- epistemic, about the ESTIMATE),
## from the latent GP posterior variance.
##
## Prediction: the tau-quantile is the latent location mu_tau = X beta + f(s), so we predict
## with predict_response = FALSE (predict_response = TRUE would return the asymmetric-Laplace
## RESPONSE mean, which is shifted off the quantile for tau != 0.5). $mu = quantile (log10),
## $var = its latent posterior variance -> SE = sqrt(var).
##
## Outputs (all in output/):
##   quantile_gp_heldout_predictions.csv  q's + SEs at held-out localities
##   quantile_gp_cv_summary.csv           per-fold pinball, coverage, IQR
##   quantile_gp_coverage.csv             TABLE: empirical vs nominal coverage + error
##   quantile_gp_se_summary.csv           TABLE: posterior SE per quantile (held-out + grid)
##   quantile_gp_prediction_grid.csv      Q25/Q50/Q75 surfaces + SEs + IQR

source("R/02_load_data.R")
source("functions/gp_helpers.R")

TAU_LO <- 0.25; TAU_MID <- 0.50; TAU_HI <- 0.75
NOMINAL <- TAU_HI - TAU_LO                       # 0.50 central-interval coverage
TAUS <- c(lo = TAU_LO, mid = TAU_MID, hi = TAU_HI)
SHAPE_SOURCE <- "fixed_32"   # "fixed_32" (nu = 3/2) | "gaussian_estimate" (see gp_helpers)

pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

## resolve the (fixed) Matern smoothness ONCE on all localities, then reuse for every tau/fold
SHAPE <- resolve_matern_shape(as.matrix(model[, c("X_km", "Y_km")]), model$y_log10, SHAPE_SOURCE)
cat(sprintf("Quantile GP: using Matern nu = %.2f (SHAPE_SOURCE = %s)\n", SHAPE, SHAPE_SOURCE))
record_shape("qgp", if (SHAPE_SOURCE == "fixed_32") "fixed" else "estimated", SHAPE)

fit_qgp <- function(tr, tau) {
  fitGPModel(gp_coords = as.matrix(tr[, c("X_km", "Y_km")]),
             cov_function = "matern", cov_fct_shape = SHAPE,   # fixed nu (SHAPE_SOURCE above)
             X = make_X(tr), y = tr$y_log10,
             likelihood = "quantile_regression", likelihood_additional_param = tau)
}
## predict the tau-quantile (latent location) + its posterior SE, on the log10 scale
predict_q <- function(gp, df) {
  p <- predict(gp, gp_coords_pred = as.matrix(df[, c("X_km", "Y_km")]),
               X_pred = make_X(df), predict_var = TRUE, predict_response = FALSE)
  list(q = as.numeric(p$mu), se = sqrt(pmax(as.numeric(p$var), 0)))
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
  pr <- lapply(TAUS, function(tau) predict_q(fit_qgp(tr, tau), te))
  yl <- te$y_log10
  qlo <- pr$lo$q; qmid <- pr$mid$q; qhi <- pr$hi$q
  pa <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
              observed_ppm = te$cu_ppm, observed_log10 = yl,
              qlo_log10 = qlo, qmid_log10 = qmid, qhi_log10 = qhi,
              se_lo = pr$lo$se, se_mid = pr$mid$se, se_hi = pr$hi$se))
  ev <- rbind(ev, data.frame(repeat_id = r,
              pinball_lo  = pinball(yl, qlo,  TAU_LO),
              pinball_mid = pinball(yl, qmid, TAU_MID),
              pinball_hi  = pinball(yl, qhi,  TAU_HI),
              coverage    = mean(yl >= qlo & yl <= qhi),
              iqr_log10   = mean(qhi - qlo)))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pa, file.path(OUT_DIR, "quantile_gp_heldout_predictions.csv"), row.names = FALSE)
write.csv(ev, file.path(OUT_DIR, "quantile_gp_cv_summary.csv"), row.names = FALSE)

## ---- median accuracy vs Gaussian GP ---------------------------------------
med <- metrics(pa$observed_ppm, 10^pa$qmid_log10)
cat("\n== Quantile GP, tau=0.5 (median): POOLED accuracy ==\n")
print(round(med[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("   reference Gaussian-GP pooled RMSE(log10) = 0.627\n")

## ---- TABLE 1: coverage error (empirical vs nominal) -----------------------
n_ev <- nrow(pa)
emp <- c(mean(pa$observed_log10 <= pa$qlo_log10),
         mean(pa$observed_log10 <= pa$qmid_log10),
         mean(pa$observed_log10 <= pa$qhi_log10),
         mean(pa$observed_log10 >= pa$qlo_log10 & pa$observed_log10 <= pa$qhi_log10))
nom <- c(TAU_LO, TAU_MID, TAU_HI, NOMINAL)
cov_tbl <- data.frame(
  quantity  = c("P(y <= Q0.25)", "P(y <= Q0.50)", "P(y <= Q0.75)", "interval [Q0.25,Q0.75]"),
  nominal   = nom, empirical = round(emp, 3),
  coverage_error = round(emp - nom, 3),
  mc_se = round(sqrt(emp * (1 - emp) / n_ev), 3))          # rough (held-out events overlap)
write.csv(cov_tbl, file.path(OUT_DIR, "quantile_gp_coverage.csv"), row.names = FALSE)
cat("\n== TABLE: coverage vs nominal (pooled over", n_ev, "hold-out events) ==\n")
print(cov_tbl, row.names = FALSE)
cat("  coverage_error = empirical - nominal; near 0 = calibrated. mc_se is an approximate\n")
cat("  binomial guide only (repeated localities across folds are not independent).\n")

## ---- grid surfaces: quantiles + posterior SE + IQR ------------------------
source("functions/build_grid.R")
g <- build_grid(GRID_M)
cat(sprintf("\nQuantile-GP grid @ %g m (%d cells): fitting tau = %.2f / %.2f / %.2f on all data...\n",
            GRID_M, nrow(g), TAU_LO, TAU_MID, TAU_HI))
for (nm in names(TAUS)) {
  pr <- predict_q(fit_qgp(model, TAUS[[nm]]), g)
  g[[paste0(nm, "_log10")]] <- pr$q
  g[[paste0(nm, "_ppm")]]   <- 10^pr$q
  g[[paste0(nm, "_se")]]    <- pr$se            # log10-scale posterior SE of the quantile
}
g$iqr_log10     <- g$hi_log10 - g$lo_log10
g$iqr_ppm_ratio <- g$hi_ppm / g$lo_ppm
out <- g[, c("X", "Y", "lo_ppm", "mid_ppm", "hi_ppm",
             "lo_log10", "mid_log10", "hi_log10",
             "lo_se", "mid_se", "hi_se", "iqr_log10", "iqr_ppm_ratio")]
write.csv(out, file.path(OUT_DIR, "quantile_gp_prediction_grid.csv"), row.names = FALSE)

## sanity: median surface should sit near the ~44 ppm background, not ~1 ppm
if (median(g$mid_ppm) < 5 || median(g$mid_ppm) > 500)
  warning("Median quantile surface looks off (", round(median(g$mid_ppm), 1),
          " ppm). Check predict_response/link.")

## ---- TABLE 2: posterior standard error per quantile -----------------------
se_tbl <- data.frame(
  quantile = c(TAU_LO, TAU_MID, TAU_HI),
  se_heldout_median = round(c(median(pa$se_lo), median(pa$se_mid), median(pa$se_hi)), 3),
  se_heldout_mean   = round(c(mean(pa$se_lo),   mean(pa$se_mid),   mean(pa$se_hi)),   3),
  se_grid_median    = round(c(median(g$lo_se),  median(g$mid_se),  median(g$hi_se)),  3),
  se_grid_max       = round(c(max(g$lo_se),     max(g$mid_se),     max(g$hi_se)),     3))
write.csv(se_tbl, file.path(OUT_DIR, "quantile_gp_se_summary.csv"), row.names = FALSE)
cat("\n== TABLE: posterior SE of each quantile estimate (log10 scale) ==\n")
print(se_tbl, row.names = FALSE)
cat("  SE = how well we KNOW the quantile line (epistemic); small at data, large in gaps.\n")
cat("  Distinct from the IQR, which is the spread of the RESPONSE.\n")

cat(sprintf("\nSaved grid -> %s\n", file.path(OUT_DIR, "quantile_gp_prediction_grid.csv")))
cat(sprintf("  median ppm : min=%.1f median=%.1f max=%.1f\n",
            min(g$mid_ppm), median(g$mid_ppm), max(g$mid_ppm)))
cat(sprintf("  IQR (log10): median=%.3f | median-quantile SE (log10): median=%.3f\n",
            median(g$iqr_log10), median(g$mid_se)))
