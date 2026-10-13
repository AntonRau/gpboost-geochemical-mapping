## 15_quantile_gp_cov.R -- quantile-regression GP WITH the full covariate set in the
## linear mean, alongside the location-only quantile GP (11, untouched).
## Asymmetric-Laplace likelihood (Fisher-Laplace, Nava & Sigrist 2026); tau = 0.25/0.75;
## IQR = Q0.75 - Q0.25 (response spread); each quantile also carries a posterior SE
## (epistemic, about the estimate). Same Matern 3/2 and same 20 random folds as 11.
## The tau-quantile is the latent location -> predict_response = FALSE.
## Covariate standardisation fit on each training fold only (NA -> 0).
##
## Outputs: quantile_gp_cov_heldout_predictions.csv, quantile_gp_cov_cv_summary.csv,
##          quantile_gp_cov_coverage.csv, quantile_gp_cov_se_summary.csv,
##          quantile_gp_cov_prediction_grid.csv,
##          quantile_gp_cov_gauss_heldout_predictions.csv (REFERENCE "GP + cov + Gauss": Gaussian
##          GP + cov (= 13) on the same folds, q_tau = mu + qnorm(tau) * predictive SD)

source("R/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")

TAU_LO <- 0.25; TAU_HI <- 0.75   # median (tau = 0.5) dropped
NOMINAL <- TAU_HI - TAU_LO
TAUS <- c(lo = TAU_LO, hi = TAU_HI)
CV_REPS <- 10L               # random-holdout repeats to use (of 20); matched to 11/16/09
RUN_GAUSS_REF <- TRUE        # also write the "GP + cov + Gauss" reference quantiles
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

mc <- add_cov_localities(model)

fit_qgp <- function(tr, tau, st)
  fitGPModel(gp_coords = as.matrix(tr[, c("X_km", "Y_km")]),
             cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
             X = make_Xcov(tr, st$center, st$scale), y = tr$y_log10,
             likelihood = QR_LIK, likelihood_additional_param = tau)   # QR_LIK: 00_setup.R
predict_q <- function(gp, df, st) {
  p <- predict(gp, gp_coords_pred = as.matrix(df[, c("X_km", "Y_km")]),
               X_pred = make_Xcov(df, st$center, st$scale),
               predict_var = TRUE, predict_response = FALSE)
  list(q = as.numeric(p$mu), se = sqrt(pmax(as.numeric(p$var), 0)))
}

## ---- CV on the same random folds ------------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- head(sort(unique(random_splits$rep_id)), CV_REPS)
ev <- data.frame(); pa <- data.frame()
cat(sprintf("Quantile-GP+cov CV: tau = %.2f/%.2f x %d folds (Laplace approx -> slow)\n",
            TAU_LO, TAU_HI, length(reps)))
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!it, ]; te <- mc[it, ]
  st <- cov_stats(tr)
  pr <- lapply(TAUS, function(tau) predict_q(fit_qgp(tr, tau, st), te, st))
  yl <- te$y_log10
  qlo <- pr$lo$q; qhi <- pr$hi$q
  pa <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
              observed_ppm = te$cu_ppm, observed_log10 = yl,
              qlo_log10 = qlo, qhi_log10 = qhi,
              se_lo = pr$lo$se, se_hi = pr$hi$se))
  ev <- rbind(ev, data.frame(repeat_id = r,
              pinball_lo = pinball(yl, qlo, TAU_LO),
              pinball_hi = pinball(yl, qhi, TAU_HI),
              coverage = mean(yl >= qlo & yl <= qhi), iqr_log10 = mean(qhi - qlo)))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pa, file.path(OUT_DIR, "quantile_gp_cov_heldout_predictions.csv"), row.names = FALSE)
write.csv(ev, file.path(OUT_DIR, "quantile_gp_cov_cv_summary.csv"), row.names = FALSE)

## ---- REFERENCE: Gaussian GP + cov + normal predictive quantiles, same folds ------
if (RUN_GAUSS_REF) {
  pg <- data.frame()
  for (r in reps) {
    ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
    it <- mc$CLUSTER_ID %in% ids_test
    tr <- mc[!it, ]; te <- mc[it, ]; st <- cov_stats(tr)
    gp <- fit_gp(as.matrix(tr[, c("X_km", "Y_km")]), tr$y_log10, make_Xcov(tr, st$center, st$scale))  # = 13
    p  <- predict(gp, gp_coords_pred = as.matrix(te[, c("X_km", "Y_km")]),
                  X_pred = make_Xcov(te, st$center, st$scale),
                  predict_var = TRUE, predict_response = TRUE)
    mu <- as.numeric(p$mu); sd <- sqrt(pmax(as.numeric(p$var), 0))
    pg <- rbind(pg, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                observed_ppm = te$cu_ppm, observed_log10 = te$y_log10,
                qlo_log10 = mu + qnorm(TAU_LO) * sd, qhi_log10 = mu + qnorm(TAU_HI) * sd,
                mu_log10 = mu, sd_log10 = sd, method = "gaussian"))
  }
  write.csv(pg, file.path(OUT_DIR, "quantile_gp_cov_gauss_heldout_predictions.csv"), row.names = FALSE)
}

## ---- TABLE 1: coverage error ----------------------------------------------
n_ev <- nrow(pa)
emp <- c(mean(pa$observed_log10 <= pa$qlo_log10),
         mean(pa$observed_log10 <= pa$qhi_log10),
         mean(pa$observed_log10 >= pa$qlo_log10 & pa$observed_log10 <= pa$qhi_log10))
nom <- c(TAU_LO, TAU_HI, NOMINAL)
cov_tbl <- data.frame(
  quantity = c("P(y <= Q0.25)", "P(y <= Q0.75)", "interval [Q0.25,Q0.75]"),
  nominal = nom, empirical = round(emp, 3), coverage_error = round(emp - nom, 3),
  mc_se = round(sqrt(emp * (1 - emp) / n_ev), 3))
write.csv(cov_tbl, file.path(OUT_DIR, "quantile_gp_cov_coverage.csv"), row.names = FALSE)
cat("\n== TABLE: coverage vs nominal (pooled over", n_ev, "hold-out events) ==\n")
print(cov_tbl, row.names = FALSE)

## ---- grid surfaces: quantiles + SE + IQR ----------------------------------
st <- cov_stats(mc)
g  <- add_cov_grid(build_grid(GRID_M))
cat(sprintf("\nGrid @ %g m (%d cells): fitting tau = %.2f/%.2f on all data...\n",
            GRID_M, nrow(g), TAU_LO, TAU_HI))
for (nm in names(TAUS)) {
  pr <- predict_q(fit_qgp(mc, TAUS[[nm]], st), g, st)
  g[[paste0(nm, "_log10")]] <- pr$q
  g[[paste0(nm, "_ppm")]]   <- 10^pr$q
  g[[paste0(nm, "_se")]]    <- pr$se
}
g$iqr_log10 <- g$hi_log10 - g$lo_log10
write.csv(g[, c("X", "Y", "lo_ppm", "hi_ppm", "lo_log10", "hi_log10",
                "lo_se", "hi_se", "iqr_log10")],
          file.path(OUT_DIR, "quantile_gp_cov_prediction_grid.csv"), row.names = FALSE)

## ---- TABLE 2: posterior SE per quantile -----------------------------------
se_tbl <- data.frame(
  quantile = c(TAU_LO, TAU_HI),
  se_heldout_median = round(c(median(pa$se_lo), median(pa$se_hi)), 3),
  se_heldout_mean   = round(c(mean(pa$se_lo),   mean(pa$se_hi)),   3),
  se_grid_median    = round(c(median(g$lo_se),  median(g$hi_se)),  3),
  se_grid_max       = round(c(max(g$lo_se),     max(g$hi_se)),     3))
write.csv(se_tbl, file.path(OUT_DIR, "quantile_gp_cov_se_summary.csv"), row.names = FALSE)
cat("\n== TABLE: posterior SE of each quantile estimate (log10 scale) ==\n")
print(se_tbl, row.names = FALSE)
cat(sprintf("\nSaved grid (IQR log10: median=%.3f | Q75 ppm median=%.1f)\n",
            median(g$iqr_log10), median(g$hi_ppm)))
