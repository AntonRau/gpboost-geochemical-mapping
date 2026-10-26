## 22_quantile_gpboost.R -- QUANTILE regression with GPBoost: boosted trees on the
## coordinates (nonlinear spatial trend) + Matern GP, with the asymmetric-Laplace
## likelihood. A BOOSTED mean (like 15) x a QUANTILE likelihood (like 20).
## Location-only, same random 10-fold CV.
##
## When a gp_model is supplied, gpboost() takes the loss FROM the gp_model's likelihood
## -- so likelihood="quantile_regression" on the GPModel and NO `objective` in params.
## The tau-quantile is the LATENT predictor (trees' fixed_effect + GP random_effect_mean),
## obtained with pred_latent = TRUE.
##
## SPEED (this version). The previous version was pathologically slow (~6 h / fold)
## because the Matern smoothness nu was re-estimated via Bessel-function derivatives,
## AND the GP covariance was re-fit on EVERY boosting round (train_gp_model_cov_pars
## defaults TRUE) -- each such re-fit a full Laplace optimisation, ~50x per booster.
## Fix (both the smoothness and the covariance are found ONCE, then held fixed):
##   1) SHAPE_SOURCE: the Matern smoothness nu, resolved ONCE by gp_helpers::resolve_matern_shape
##      and then held FIXED. "fixed_32" uses nu = 3/2; "gaussian_estimate" estimates nu once on
##      the STABLE Gaussian GP, clamps it, and snaps to a fast half-integer {0.5,1.5,2.5}.
##      nu is NOT estimated inside the ALD/boosted fit (there it collapsed to a degenerate
##      ~0.07 that CRASHED gpboost when held fixed).
##   2) frozen GP: with that fixed nu, the GP (variance, range) is estimated on the TRAINING rows
##      of each fit (intercept ALD GP), passed as init_cov_pars and held fixed while the trees are
##      boosted (train_gp_model_cov_pars = FALSE). The boosting settings (trees and rounds) are
##      TUNED per fold and tau on the pinball loss (tune_qgpb in functions/tuning.R); nothing fixed.
##
## QUANTILE_METHOD (which way the tau-quantiles are produced):
##   "gaussian" : ONE Gaussian GPBoost per fold, configured by NESTED CV (the fold's own tuning,
##                shared with 15 via output/nested_tuning/; the full-data config of 15 only for the grid);
##                its predictive distribution on the log10 scale is N(mu, sd^2) (sd incl. nugget,
##                predict_var = TRUE) -> q_tau = mu + qnorm(tau) * sd. Stable, fast, never crosses.
##   "ald"      : the asymmetric-Laplace quantile GPBoost (one booster per tau, latent predictor).
##                Kept for comparison: here it is numerically unstable at tau = 0.75 (exploding /
##                crossing quantiles in some folds -- ALD has zero curvature, so the Laplace
##                approximation inside each boosting round is ill-conditioned).
##
## Outputs: quantile_gpboost_heldout_predictions.csv, quantile_gpboost_cv_summary.csv,
##          quantile_gpboost_prediction_grid.csv

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/build_grid.R")
source("functions/tuning.R")

QUANTILE_METHOD <- "gaussian"  # "gaussian" (from Gaussian GPBoost, model 15) | "ald" (asymmetric Laplace)
TAU_LO <- 0.25; TAU_HI <- 0.75   # median (tau = 0.5) dropped: no insight, and 1/3 fewer fits
NOMINAL <- TAU_HI - TAU_LO
TAUS <- c(lo = TAU_LO, hi = TAU_HI)
CV_REPS <- 10L                # number of random folds to use (of 10 = all); lower = faster.
SHAPE_SOURCE  <- "fixed_32"   # Matern smoothness: "fixed_32" (nu = 3/2) or "gaussian_estimate"
                              #   (estimate once on the Gaussian GP, clamp + snap to {0.5,1.5,2.5}).
                              #   Snapping matters here: a non-half-integer nu uses a slow Bessel
                              #   kernel rebuilt every boosting round. See resolve_matern_shape.

feat <- function(df) as.matrix(df[, c("X_km", "Y_km")])
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))


## resolve the (fixed) Matern smoothness ONCE; see gp_helpers::resolve_matern_shape.
## nu is NOT estimated inside the boosted/ALD fit (there it collapsed to a degenerate ~0.07
## that crashed gpboost). "gaussian_estimate" estimates once on the Gaussian GP, clamped and
## snapped to a fast half-integer; "fixed_32" uses 3/2. Reused for every tau/fold.
SHAPE <- resolve_matern_shape(feat(model), model$y_log10, SHAPE_SOURCE)
cat(sprintf("Quantile-GPBoost: using Matern nu = %.2f (SHAPE_SOURCE = %s)\n", SHAPE, SHAPE_SOURCE))
if (QUANTILE_METHOD == "ald")
  record_shape("qgpboost", if (SHAPE_SOURCE == "fixed_32") "fixed" else "estimated", SHAPE)

## ---- "gaussian": quantiles from the Gaussian GPBoost of 15 (same tuned config) ----
if (QUANTILE_METHOD == "gaussian") {
  CFG <- load_gpb_config("gpboost", list(
    params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L,
                  min_data_in_leaf = 20L, verbose = -1L), nrounds = 50L, gp_cov = "matern"))
  record_shape("qgpboost", if (CFG$gp_cov == "matern") "fixed" else "estimated",
               if (CFG$gp_cov == "matern") MATERN_SHAPE else NA_real_)
  cat(sprintf("QUANTILE_METHOD = gaussian: GPBoost config of 15 (nrounds=%d, gp_cov=%s)\n",
              CFG$nrounds, CFG$gp_cov))
}
gauss_q <- function(tr, df, cfg = CFG) {
  fit1 <- function(cf) gpboost(data = feat(tr), label = tr$y_log10,
                               gp_model = make_gpb_gpm(feat(tr), cf),
                               nrounds = cfg$nrounds, params = cfg$params, verbose = 0)
  run <- function(cf) {
    bst <- fit1(cf); on.exit(try(bst$finalize(), silent = TRUE), add = TRUE)
    predict(bst, data = feat(df), gp_coords_pred = feat(df), predict_var = TRUE, pred_latent = FALSE)
  }
  ok <- function(p) !is.null(p) && all(is.finite(p$response_mean)) && all(is.finite(p$response_var))
  p <- if (identical(cfg$gp_cov, "matern_estimate_shape"))
         tryCatch(run(cfg$gp_cov), error = function(e) NULL) else run("matern")
  if (!ok(p)) p <- run("matern")             # nu-estimation failed (error or non-finite) -> 3/2
  invisible(gc(FALSE))
  mu <- as.numeric(p$response_mean); sd <- sqrt(pmax(as.numeric(p$response_var), 0))
  list(lo = mu + qnorm(TAU_LO) * sd, hi = mu + qnorm(TAU_HI) * sd)
}

## ---- "ald": the GP covariance (variance, range) is estimated on the TRAINING rows of each fit
##      (intercept ALD GP at the fixed shape), then held fixed while boosting; the boosting settings
##      (trees AND rounds) are TUNED per fold and tau on the pinball loss (tune_qgpb, functions/tuning.R,
##      inner random folds of the training rows; cached in nested_tuning/qgpb22_<tau>_random_repNN)
if (QUANTILE_METHOD == "ald") write.csv(data.frame(tau = unname(TAUS), shape = SHAPE, cov_pars = "per fit (training rows)"),
          out_file("quantile_gpboost_matern_shape.csv"), row.names = FALSE)

qpred <- function(tr, df, nm, r = 99L) {                 # r = 99: the full-data grid fit
  tau <- TAUS[[nm]]
  Xtr <- feat(tr); Xte <- feat(df)
  g0  <- fitGPModel(gp_coords = feat(tr), cov_function = "matern", cov_fct_shape = SHAPE,
                    X = matrix(1, nrow(tr), 1), y = tr$y_log10, likelihood = QR_LIK,
                    likelihood_additional_param = tau)
  cp  <- g0$get_cov_pars(); if (is.matrix(cp)) cp <- cp[1, ]; cp <- as.numeric(cp)
  cfg <- nested_cfg(sprintf("qgpb22_%s", nm), "random", r, tr$CLUSTER_ID,
                    function() tune_qgpb(Xtr, tr$y_log10, feat(tr), tau, SHAPE, cp))
  gpm <- GPModel(gp_coords = feat(tr), cov_function = "matern", cov_fct_shape = SHAPE,
                 likelihood = QR_LIK, likelihood_additional_param = tau)
  gpm$set_optim_params(params = list(init_cov_pars = cp))
  bst <- gpboost(data = Xtr, label = tr$y_log10, gp_model = gpm,
                 nrounds = cfg$nrounds, params = cfg$params, verbose = 0)
  p <- predict(bst, data = Xte, gp_coords_pred = feat(df), predict_var = FALSE, pred_latent = TRUE)
  q <- as.numeric(p$fixed_effect + p$random_effect_mean)
  try(bst$finalize(), silent = TRUE); rm(bst, g0); invisible(gc(FALSE))   # free the C++ handles (see header)
  q
}
## both quantiles for the rows of df, by the chosen method
qpred_both <- function(tr, df, cfg = if (exists("CFG")) CFG else NULL, r = 99L)
  if (QUANTILE_METHOD == "gaussian") gauss_q(tr, df, cfg) else
    list(lo = qpred(tr, df, "lo", r), hi = qpred(tr, df, "hi", r))

## ---- CV on the random folds (first CV_REPS of them) -----------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
reps <- head(reps, CV_REPS)
ev <- data.frame(); pa <- data.frame()
cat(sprintf("Quantile-GPBoost CV [%s]: tau = %.2f/%.2f x %d folds\n",
            QUANTILE_METHOD, TAU_LO, TAU_HI, length(reps)))
for (r in reps) {
  t0 <- Sys.time()
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- model$CLUSTER_ID %in% ids_test
  tr <- model[!it, ]; te <- model[it, ]
  ## nested CV: the fold's own config, tuned on its training rows (same cache as 15)
  cfg_r <- if (QUANTILE_METHOD == "gaussian")
    nested_cfg("gpboost", "random", r, tr$CLUSTER_ID,
               function() tune_gpb(feat(tr), tr$y_log10, gp_coords = feat(tr), gp_cov = CFG$gp_cov)) else NULL
  if (!is.null(cfg_r)) cfg_r$gp_cov <- CFG$gp_cov
  qq <- qpred_both(tr, te, cfg_r, r); qlo <- qq$lo; qhi <- qq$hi
  yl <- te$y_log10
  pa <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
              observed_ppm = te$cu_ppm, observed_log10 = yl,
              qlo_log10 = qlo, qhi_log10 = qhi, method = QUANTILE_METHOD))
  ev <- rbind(ev, data.frame(repeat_id = r,
              pinball_lo  = pinball(yl, qlo,  TAU_LO),
              pinball_hi  = pinball(yl, qhi,  TAU_HI),
              coverage    = mean(yl >= qlo & yl <= qhi)))
  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("repeat %2d done (%.1fs)\n", r, dt))
  if (r == reps[1])
    cat(sprintf("  -> ~%.1f min projected for all %d folds + grid\n",
                dt * (length(reps) + 1) / 60, length(reps)))
}
write.csv(pa, out_file("quantile_gpboost_heldout_predictions.csv"), row.names = FALSE)
write.csv(ev, out_file("quantile_gpboost_cv_summary.csv"), row.names = FALSE)

## ---- summary: interval calibration (pinball, coverage) --------------------
cat(sprintf("\nMean pinball: lo=%.4f hi=%.4f | IQR [Q25,Q75] coverage=%.1f%% (nominal %.0f%%)\n",
            mean(ev$pinball_lo), mean(ev$pinball_hi),
            100 * mean(ev$coverage), 100 * NOMINAL))
cat(sprintf("Method = %s | crossing quantiles (Q75 < Q25): %.1f%% | Q75 range [%.2f, %.2f] log10\n",
            QUANTILE_METHOD, 100 * mean(pa$qhi_log10 < pa$qlo_log10),
            min(pa$qhi_log10), max(pa$qhi_log10)))

## ---- grid surfaces: Q25/Q75 + IQR (location-only -> griddable) ------------
g <- build_grid(GRID_M)
cat(sprintf("\nGrid @ %g m (%d cells): fitting tau = %.2f/%.2f on all data...\n",
            GRID_M, nrow(g), TAU_LO, TAU_HI))
qg <- qpred_both(model, g)
for (nm in names(TAUS)) {
  g[[paste0(nm, "_log10")]] <- qg[[nm]]
  g[[paste0(nm, "_ppm")]]   <- 10^qg[[nm]]
}
g$iqr_log10 <- g$hi_log10 - g$lo_log10
out <- g[, c("X", "Y", "lo_ppm", "hi_ppm", "lo_log10", "hi_log10", "iqr_log10")]
write.csv(out, out_file("quantile_gpboost_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("Saved grid -> %s  (IQR log10: median=%.3f | Q75 ppm median=%.1f)\n",
            out_file("quantile_gpboost_prediction_grid.csv"),
            median(g$iqr_log10), median(g$hi_ppm)))
