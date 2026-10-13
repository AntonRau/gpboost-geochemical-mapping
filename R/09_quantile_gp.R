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
## Quantiles: tau = 0.25, 0.75 (median tau=0.5 dropped -- no insight, fewer fits).
##            IQR = Q0.75 - Q0.25 is the predictive-uncertainty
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
##   quantile_gp_prediction_grid.csv      Q25/Q75 surfaces + SEs + IQR
##   quantile_gp_gauss_prediction_grid.csv  Gauss reference on the grid: Q25/Q75/width from mu +- 0.674 SD
##   quantile_gp_gauss_heldout_predictions.csv  REFERENCE "GP + Gauss": the Gaussian GP (= 04) on the
##                                        SAME folds, q_tau = mu + qnorm(tau) * sd (sd = predictive SD
##                                        incl. nugget). Separates the effect of the distributional
##                                        assumption (ALD vs Gauss) from the model (GP vs GPBoost).

source("R/02_load_data.R")
source("functions/gp_helpers.R")

TAU_LO <- 0.25; TAU_HI <- 0.75                   # median (tau = 0.5) dropped
NOMINAL <- TAU_HI - TAU_LO                       # 0.50 central-interval coverage
TAUS <- c(lo = TAU_LO, hi = TAU_HI)
CV_REPS <- 10L               # random-holdout repeats to use (of 20); matched to the quantile
                             #   GPBoost (11/16) so the pinball comparison is on the SAME folds.
SHAPE_SOURCE <- "fixed_32"   # "fixed_32" (nu = 3/2) | "gaussian_estimate" (see gp_helpers)
RUN_GAUSS_REF <- TRUE        # also write the "GP + Gauss" reference quantiles (fast: 1 Gaussian fit/fold)

pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

## resolve the (fixed) Matern smoothness ONCE on all localities, then reuse for every tau/fold
SHAPE <- resolve_matern_shape(as.matrix(model[, c("X_km", "Y_km")]), model$y_log10, SHAPE_SOURCE)
cat(sprintf("Quantile GP: using Matern nu = %.2f (SHAPE_SOURCE = %s), likelihood = %s\n", SHAPE, SHAPE_SOURCE, QR_LIK))
record_shape("qgp", if (SHAPE_SOURCE == "fixed_32") "fixed" else "estimated", SHAPE)

fit_qgp <- function(tr, tau) {
  fitGPModel(gp_coords = as.matrix(tr[, c("X_km", "Y_km")]),
             cov_function = "matern", cov_fct_shape = SHAPE,   # fixed nu (SHAPE_SOURCE above)
             X = make_X(tr), y = tr$y_log10,
             likelihood = QR_LIK, likelihood_additional_param = tau)   # QR_LIK: 00_setup.R
}
## predict the tau-quantile (latent location) + its posterior SE, on the log10 scale
predict_q <- function(gp, df) {
  p <- predict(gp, gp_coords_pred = as.matrix(df[, c("X_km", "Y_km")]),
               X_pred = make_X(df), predict_var = TRUE, predict_response = FALSE)
  list(q = as.numeric(p$mu), se = sqrt(pmax(as.numeric(p$var), 0)))
}

## ---- CV on the same random folds ------------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- head(sort(unique(random_splits$rep_id)), CV_REPS)
ev <- data.frame(); pa <- data.frame()
cat(sprintf("Quantile-GP CV: tau = %.2f / %.2f x %d folds (Laplace approx -> slow)\n",
            TAU_LO, TAU_HI, length(reps)))
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- model$CLUSTER_ID %in% ids_test
  tr <- model[!it, ]; te <- model[it, ]
  pr <- lapply(TAUS, function(tau) predict_q(fit_qgp(tr, tau), te))
  yl <- te$y_log10
  qlo <- pr$lo$q; qhi <- pr$hi$q
  pa <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
              observed_ppm = te$cu_ppm, observed_log10 = yl,
              qlo_log10 = qlo, qhi_log10 = qhi,
              se_lo = pr$lo$se, se_hi = pr$hi$se))
  ev <- rbind(ev, data.frame(repeat_id = r,
              pinball_lo  = pinball(yl, qlo,  TAU_LO),
              pinball_hi  = pinball(yl, qhi,  TAU_HI),
              coverage    = mean(yl >= qlo & yl <= qhi),
              iqr_log10   = mean(qhi - qlo)))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pa, file.path(OUT_DIR, "quantile_gp_heldout_predictions.csv"), row.names = FALSE)
write.csv(ev, file.path(OUT_DIR, "quantile_gp_cv_summary.csv"), row.names = FALSE)

## ---- REFERENCE: Gaussian GP + normal predictive quantiles, same folds ----------
if (RUN_GAUSS_REF) {
  pg <- data.frame()
  for (r in reps) {
    ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
    it <- model$CLUSTER_ID %in% ids_test
    tr <- model[!it, ]; te <- model[it, ]
    gp <- fit_gp(as.matrix(tr[, c("X_km", "Y_km")]), tr$y_log10, make_X(tr))   # = 04
    p  <- predict(gp, gp_coords_pred = as.matrix(te[, c("X_km", "Y_km")]), X_pred = make_X(te),
                  predict_var = TRUE, predict_response = TRUE)                 # var incl. nugget
    mu <- as.numeric(p$mu); sd <- sqrt(pmax(as.numeric(p$var), 0))
    pg <- rbind(pg, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                observed_ppm = te$cu_ppm, observed_log10 = te$y_log10,
                qlo_log10 = mu + qnorm(TAU_LO) * sd, qhi_log10 = mu + qnorm(TAU_HI) * sd,
                mu_log10 = mu, sd_log10 = sd, method = "gaussian"))
  }
  write.csv(pg, file.path(OUT_DIR, "quantile_gp_gauss_heldout_predictions.csv"), row.names = FALSE)
  cat(sprintf("GP + Gauss reference: mean pinball %.4f (ALD quantile GP: %.4f)\n",
      mean(c(pinball(pg$observed_log10, pg$qlo_log10, TAU_LO), pinball(pg$observed_log10, pg$qhi_log10, TAU_HI))),
      mean(c(pinball(pa$observed_log10, pa$qlo_log10, TAU_LO), pinball(pa$observed_log10, pa$qhi_log10, TAU_HI)))))
}

## ---- TABLE 1: coverage error (empirical vs nominal) -----------------------
n_ev <- nrow(pa)
emp <- c(mean(pa$observed_log10 <= pa$qlo_log10),
         mean(pa$observed_log10 <= pa$qhi_log10),
         mean(pa$observed_log10 >= pa$qlo_log10 & pa$observed_log10 <= pa$qhi_log10))
nom <- c(TAU_LO, TAU_HI, NOMINAL)
cov_tbl <- data.frame(
  quantity  = c("P(y <= Q0.25)", "P(y <= Q0.75)", "interval [Q0.25,Q0.75]"),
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
cat(sprintf("\nQuantile-GP grid @ %g m (%d cells): fitting tau = %.2f / %.2f on all data...\n",
            GRID_M, nrow(g), TAU_LO, TAU_HI))
for (nm in names(TAUS)) {
  pr <- predict_q(fit_qgp(model, TAUS[[nm]]), g)
  g[[paste0(nm, "_log10")]] <- pr$q
  g[[paste0(nm, "_ppm")]]   <- 10^pr$q
  g[[paste0(nm, "_se")]]    <- pr$se            # log10-scale posterior SE of the quantile
}
g$iqr_log10     <- g$hi_log10 - g$lo_log10
g$iqr_ppm_ratio <- g$hi_ppm / g$lo_ppm
out <- g[, c("X", "Y", "lo_ppm", "hi_ppm", "lo_log10", "hi_log10",
             "lo_se", "hi_se", "iqr_log10", "iqr_ppm_ratio")]
write.csv(out, file.path(OUT_DIR, "quantile_gp_prediction_grid.csv"), row.names = FALSE)

## ---- Gauss reference on the same grid: Gaussian GP (= 05), q = mu +- 0.674 * predictive SD ----
## Written next to the ALD grid so 19 can draw both side by side (fig11_quantile_surfaces_ald_vs_gauss).
if (RUN_GAUSS_REF) {
  gp_all <- fit_gp(as.matrix(model[, c("X_km", "Y_km")]), model$y_log10, make_X(model))
  pg <- predict(gp_all, gp_coords_pred = as.matrix(g[, c("X_km", "Y_km")]), X_pred = make_X(g),
                predict_var = TRUE, predict_response = TRUE)                    # var incl. nugget
  mu <- as.numeric(pg$mu); sd <- sqrt(pmax(as.numeric(pg$var), 0))
  gg <- data.frame(X = g$X, Y = g$Y, lo_log10 = mu + qnorm(TAU_LO) * sd, hi_log10 = mu + qnorm(TAU_HI) * sd,
                   sd_log10 = sd)
  gg$lo_ppm <- 10^gg$lo_log10; gg$hi_ppm <- 10^gg$hi_log10; gg$iqr_log10 <- gg$hi_log10 - gg$lo_log10
  write.csv(gg, file.path(OUT_DIR, "quantile_gp_gauss_prediction_grid.csv"), row.names = FALSE)
  cat(sprintf("Gauss grid saved (width log10: min=%.3f median=%.3f max=%.3f)\n",
              min(gg$iqr_log10), median(gg$iqr_log10), max(gg$iqr_log10)))
}

## sanity: the interval midpoint should sit near the ~44 ppm background, not ~1 ppm
mid_chk <- 10^((g$lo_log10 + g$hi_log10) / 2)
if (median(mid_chk) < 5 || median(mid_chk) > 500)
  warning("Quantile interval looks off (midpoint ", round(median(mid_chk), 1),
          " ppm). Check predict_response/link.")

## ---- TABLE 2: posterior standard error per quantile -----------------------
se_tbl <- data.frame(
  quantile = c(TAU_LO, TAU_HI),
  se_heldout_median = round(c(median(pa$se_lo), median(pa$se_hi)), 3),
  se_heldout_mean   = round(c(mean(pa$se_lo),   mean(pa$se_hi)),   3),
  se_grid_median    = round(c(median(g$lo_se),  median(g$hi_se)),  3),
  se_grid_max       = round(c(max(g$lo_se),     max(g$hi_se)),     3))
write.csv(se_tbl, file.path(OUT_DIR, "quantile_gp_se_summary.csv"), row.names = FALSE)
cat("\n== TABLE: posterior SE of each quantile estimate (log10 scale) ==\n")
print(se_tbl, row.names = FALSE)
cat("  SE = how well we KNOW the quantile line (epistemic); small at data, large in gaps.\n")
cat("  Distinct from the IQR, which is the spread of the RESPONSE.\n")

cat(sprintf("\nSaved grid -> %s\n", file.path(OUT_DIR, "quantile_gp_prediction_grid.csv")))
cat(sprintf("  IQR (log10): median=%.3f | Q75 ppm: median=%.1f\n",
            median(g$iqr_log10), median(g$hi_ppm)))
