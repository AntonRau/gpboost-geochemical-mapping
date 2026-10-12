## 16_gpboost_quantile_cov.R -- quantile GPBoost WITH covariates, alongside the
## location-only quantile GPBoost (11). Boosted trees on (coords + 7 terrain + 12 Sentinel)
## x the asymmetric-Laplace likelihood (or, QUANTILE_METHOD = "gaussian", the predictive
## distribution of the Gaussian GPBoost+cov). tau = 0.25/0.75.
## Loss is taken from the gp_model likelihood (quantile_regression) -> no `objective` in
## params. The tau-quantile is the LATENT predictor (trees + GP), obtained with
## pred_latent = TRUE. LightGBM handles covariate scale/missing natively (feat_cov).
## tau = 0.25/0.75 (median dropped: no insight, 1/3 fewer fits). Same 20 random folds.
##
## QUANTILE_METHOD (which way the tau-quantiles are produced):
##   "gaussian" : ONE Gaussian GPBoost per fold, configured by NESTED CV (the fold's own tuning, shared with 14
##                via output/nested_tuning/; same FEATURES / in-fold PCA; the full-data config of 14 only for the grid);
##                its predictive distribution on the log10 scale is N(mu, sd^2) (sd incl. nugget,
##                predict_var = TRUE) -> q_tau = mu + qnorm(tau) * sd. Stable, fast, never crosses.
##   "ald"      : the asymmetric-Laplace quantile GPBoost (one booster per tau, latent predictor).
##                Kept for comparison: here it is numerically unstable at tau = 0.75 (exploding /
##                crossing quantiles in some folds -- ALD has zero curvature, so the Laplace
##                approximation inside each boosting round is ill-conditioned).
##
## Outputs: quantile_gpboost_cov_heldout_predictions.csv, quantile_gpboost_cov_cv_summary.csv,
##          quantile_gpboost_cov_prediction_grid.csv

source("R/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")
source("functions/tuning.R")

QUANTILE_METHOD <- "gaussian"  # "gaussian" (from Gaussian GPBoost+cov, model 14) | "ald" (asymmetric Laplace)
TAU_LO <- 0.25; TAU_HI <- 0.75   # median (tau = 0.5) dropped
NOMINAL <- TAU_HI - TAU_LO
TAUS <- c(lo = TAU_LO, hi = TAU_HI)
NROUNDS <- 30L                # boosting rounds (was 50)
CV_REPS <- 10L                # number of random folds to use here (of the 20); raise to 20 to match
FREEZE_COV    <- TRUE         # don't re-estimate the GP cov each boosting round (key speed fix)
SEED_COV_PARS <- TRUE        # TRUE = also seed frozen cov (variance,range) via set_optim_params;
                              #   default FALSE uses GPBoost's auto-init, held fixed (most robust)
SHAPE_SOURCE  <- "fixed_32"   # Matern smoothness: "fixed_32" (nu = 3/2) or "gaussian_estimate"
                              #   (estimate once on the Gaussian GP, clamp + snap to {0.5,1.5,2.5};
                              #   non-half-integer nu uses a slow Bessel kernel). See resolve_matern_shape.
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

mc <- add_cov_localities(model)
coords <- function(df) as.matrix(df[, c("X_km", "Y_km")])

## train_gp_model_cov_pars = FALSE -> the GP covariance is not re-fit each boosting round
qparams <- list(learning_rate = 0.05, max_depth = 3L,
                min_data_in_leaf = 20L, num_leaves = 7L, verbose = -1L,
                train_gp_model_cov_pars = !FREEZE_COV)

## resolve the (fixed) Matern smoothness ONCE; see gp_helpers::resolve_matern_shape.
## nu is NOT estimated inside the ALD/boosted fit (there it collapsed to a degenerate ~0.07
## that crashed gpboost); "gaussian_estimate" estimates once on the Gaussian GP, clamped+snapped.
SHAPE <- resolve_matern_shape(coords(mc), mc$y_log10, SHAPE_SOURCE)
cat(sprintf("Quantile-GPBoost+cov: using Matern nu = %.2f (SHAPE_SOURCE = %s)\n", SHAPE, SHAPE_SOURCE))
if (QUANTILE_METHOD == "ald")
  record_shape("qgpboostcov", if (SHAPE_SOURCE == "fixed_32") "fixed" else "estimated", SHAPE)

## ---- "gaussian": quantiles from the Gaussian GPBoost+cov of 14 (same config + FEATURES) ----
if (QUANTILE_METHOD == "gaussian") {
  CFG <- load_gpb_config("gpboost_cov", list(
    params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L,
                  min_data_in_leaf = 20L, verbose = -1L), nrounds = 50L, gp_cov = "matern",
    features = "pca", n_pc = 3L))
  record_shape("qgpboostcov", if (CFG$gp_cov == "matern") "fixed" else "estimated",
               if (CFG$gp_cov == "matern") MATERN_SHAPE else NA_real_)
  cat(sprintf("QUANTILE_METHOD = gaussian: GPBoost+cov config of 14 (nrounds=%d, gp_cov=%s, features=%s)\n",
              CFG$nrounds, CFG$gp_cov, CFG$features))
}
gauss_q <- function(tr, df, cfg = CFG) {
  ctx  <- gpb_feat_ctx(tr, cfg$features, cfg$n_pc)            # in-fold PCA, as in 14
  fit1 <- function(cf) gpboost(data = gpb_feat(tr, ctx, cfg$features), label = tr$y_log10,
                               gp_model = make_gpb_gpm(coords(tr), cf),
                               nrounds = cfg$nrounds, params = cfg$params, verbose = 0)
  run <- function(cf) {
    bst <- fit1(cf); on.exit(try(bst$finalize(), silent = TRUE), add = TRUE)
    predict(bst, data = gpb_feat(df, ctx, cfg$features), gp_coords_pred = coords(df), predict_var = TRUE, pred_latent = FALSE)
  }
  ok <- function(p) !is.null(p) && all(is.finite(p$response_mean)) && all(is.finite(p$response_var))
  p <- if (identical(cfg$gp_cov, "matern_estimate_shape"))
         tryCatch(run(cfg$gp_cov), error = function(e) NULL) else run("matern")
  if (!ok(p)) p <- run("matern")             # nu-estimation failed (error or non-finite) -> 3/2
  invisible(gc(FALSE))
  mu <- as.numeric(p$response_mean); sd <- sqrt(pmax(as.numeric(p$response_var), 0))
  list(lo = mu + qnorm(TAU_LO) * sd, hi = mu + qnorm(TAU_HI) * sd)
}

## build a quantile GPModel with the FIXED shape; optionally seed frozen cov pars
.cov_warned <- FALSE
build_gpm <- function(crd, tau, init = NULL) {
  gpm <- GPModel(gp_coords = crd, cov_function = "matern", cov_fct_shape = SHAPE,
                 likelihood = "quantile_regression", likelihood_additional_param = tau)
  if (SEED_COV_PARS && !is.null(init)) {
    ok <- tryCatch({ gpm$set_optim_params(params = list(init_cov_pars = init)); TRUE },
                   error = function(e) FALSE)
    if (!ok && !.cov_warned) {
      message("set_optim_params(init_cov_pars) unavailable -> GPBoost auto-init cov pars (still fast)")
      .cov_warned <<- TRUE
    }
  }
  gpm
}

## step 2 (only if SEED_COV_PARS): GP (variance, range) ONCE per tau at the fixed shape
INIT <- setNames(vector("list", length(TAUS)), names(TAUS))
if (QUANTILE_METHOD == "ald" && FREEZE_COV && SEED_COV_PARS) {
  cat(sprintf("Estimating GP covariance once per tau (fixed Matern shape nu = %.3f)...\n", SHAPE))
  for (nm in names(TAUS)) {
    INIT[[nm]] <- tryCatch({
      g0 <- fitGPModel(gp_coords = coords(mc), cov_function = "matern",
                       cov_fct_shape = SHAPE, X = matrix(1, nrow(mc), 1),
                       y = mc$y_log10, likelihood = "quantile_regression",
                       likelihood_additional_param = TAUS[[nm]])
      cp <- g0$get_cov_pars(); if (is.matrix(cp)) cp <- cp[1, ]; cp <- as.numeric(cp)
      cat(sprintf("  tau %.2f -> init cov pars: %s\n", TAUS[[nm]],
                  paste(round(cp, 4), collapse = ", "))); cp
    }, error = function(e) {
      cat(sprintf("  tau %.2f: one-off cov estimate failed (%s) -> auto-init\n",
                  TAUS[[nm]], conditionMessage(e))); NULL })
  }
}
if (QUANTILE_METHOD == "ald") write.csv(data.frame(tau = unname(TAUS), shape = SHAPE,
          init_cov_pars = vapply(names(TAUS),
            function(nm) if (is.null(INIT[[nm]])) "auto-init"
                         else paste(round(INIT[[nm]], 5), collapse = ";"), "")),
          file.path(OUT_DIR, "quantile_gpboost_cov_matern_shape.csv"), row.names = FALSE)

fit_qboost <- function(tr, nm)
  gpboost(data = feat_cov(tr), label = tr$y_log10,
          gp_model = build_gpm(coords(tr), TAUS[[nm]], INIT[[nm]]),
          nrounds = NROUNDS, params = qparams, verbose = 0)
predict_q <- function(bst, df) {
  p <- predict(bst, data = feat_cov(df), gp_coords_pred = coords(df),
               predict_var = FALSE, pred_latent = TRUE)
  as.numeric(p$fixed_effect + p$random_effect_mean)
}
## fit, predict, then IMMEDIATELY free the booster (see 11): gpboost C++ handles left to
## accumulate across folds make every later fit progressively slower.
qpred <- function(tr, df, nm) {
  bst <- fit_qboost(tr, nm)
  q   <- predict_q(bst, df)
  try(bst$finalize(), silent = TRUE)
  rm(bst); invisible(gc(FALSE))
  q
}
## both quantiles for the rows of df, by the chosen method
qpred_both <- function(tr, df, cfg = if (exists("CFG")) CFG else NULL)
  if (QUANTILE_METHOD == "gaussian") gauss_q(tr, df, cfg) else
    list(lo = qpred(tr, df, "lo"), hi = qpred(tr, df, "hi"))

## ---- CV on the random folds (first CV_REPS of them) -----------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
reps <- head(reps, CV_REPS)
ev <- data.frame(); pa <- data.frame()
cat(sprintf("Quantile-GPBoost+cov CV [%s]: tau = %.2f/%.2f x %d folds\n",
            QUANTILE_METHOD, TAU_LO, TAU_HI, length(reps)))
for (r in reps) {
  t0 <- Sys.time()
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!it, ]; te <- mc[it, ]
  ## nested CV: the fold's own config, tuned on its training rows (same cache as 14)
  cfg_r <- NULL
  if (QUANTILE_METHOD == "gaussian") {
    ctx_r <- gpb_feat_ctx(tr, CFG$features, CFG$n_pc)
    cfg_r <- nested_cfg("gpboost_cov", "random", r, tr$CLUSTER_ID,
                        function() tune_gpb(gpb_feat(tr, ctx_r, CFG$features), tr$y_log10,
                                            gp_coords = coords(tr), gp_cov = CFG$gp_cov))
    cfg_r[c("gp_cov", "features", "n_pc")] <- CFG[c("gp_cov", "features", "n_pc")]
  }
  qq <- qpred_both(tr, te, cfg_r); qlo <- qq$lo; qhi <- qq$hi
  yl <- te$y_log10
  pa <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
              observed_ppm = te$cu_ppm, observed_log10 = yl,
              qlo_log10 = qlo, qhi_log10 = qhi, method = QUANTILE_METHOD))
  ev <- rbind(ev, data.frame(repeat_id = r,
              pinball_lo = pinball(yl, qlo, TAU_LO),
              pinball_hi = pinball(yl, qhi, TAU_HI), coverage = mean(yl >= qlo & yl <= qhi)))
  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("repeat %2d done (%.1fs)\n", r, dt))
  if (r == reps[1])
    cat(sprintf("  -> ~%.1f min projected for all %d folds + grid\n",
                dt * (length(reps) + 1) / 60, length(reps)))
}
write.csv(pa, file.path(OUT_DIR, "quantile_gpboost_cov_heldout_predictions.csv"), row.names = FALSE)
write.csv(ev, file.path(OUT_DIR, "quantile_gpboost_cov_cv_summary.csv"), row.names = FALSE)

cat(sprintf("\nMean pinball: lo=%.4f hi=%.4f | IQR [Q25,Q75] coverage=%.1f%% (nominal %.0f%%)\n",
            mean(ev$pinball_lo), mean(ev$pinball_hi),
            100 * mean(ev$coverage), 100 * NOMINAL))
cat(sprintf("Method = %s | crossing quantiles (Q75 < Q25): %.1f%% | Q75 range [%.2f, %.2f] log10\n",
            QUANTILE_METHOD, 100 * mean(pa$qhi_log10 < pa$qlo_log10),
            min(pa$qhi_log10), max(pa$qhi_log10)))

## ---- grid surfaces: Q25/Q75 + IQR -----------------------------------------
g <- add_cov_grid(build_grid(GRID_M))
cat(sprintf("\nGrid @ %g m (%d cells): fitting tau = %.2f/%.2f on all data...\n",
            GRID_M, nrow(g), TAU_LO, TAU_HI))
qg <- qpred_both(mc, g)
for (nm in names(TAUS)) {
  g[[paste0(nm, "_log10")]] <- qg[[nm]]
  g[[paste0(nm, "_ppm")]]   <- 10^qg[[nm]]
}
g$iqr_log10 <- g$hi_log10 - g$lo_log10
write.csv(g[, c("X", "Y", "lo_ppm", "hi_ppm", "lo_log10", "hi_log10", "iqr_log10")],
          file.path(OUT_DIR, "quantile_gpboost_cov_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("Saved grid (IQR log10: median=%.3f | Q75 ppm median=%.1f)\n",
            median(g$iqr_log10), median(g$hi_ppm)))
