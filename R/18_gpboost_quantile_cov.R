## 18_gpboost_quantile_cov.R -- quantile GPBoost WITH covariates, alongside the
## location-only quantile GPBoost (14). Boosted trees on (coords + 7 terrain + 12 Sentinel)
## x the asymmetric-Laplace likelihood. tau = 0.25/0.5/0.75; same 20 random folds.
## Loss is taken from the gp_model likelihood (quantile_regression) -> no `objective` in
## params. The tau-quantile is the LATENT predictor (trees + GP), obtained with
## pred_latent = TRUE. LightGBM handles covariate scale/missing natively (feat_cov).
##
## Outputs: quantile_gpboost_cov_heldout_predictions.csv, quantile_gpboost_cov_cv_summary.csv,
##          quantile_gpboost_cov_prediction_grid.csv

source("R/01_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")

TAU_LO <- 0.25; TAU_MID <- 0.50; TAU_HI <- 0.75
NOMINAL <- TAU_HI - TAU_LO
TAUS <- c(lo = TAU_LO, mid = TAU_MID, hi = TAU_HI)
NROUNDS <- 30L                # boosting rounds (was 50)
CV_REPS <- 10L                # number of random folds to use here (of the 20); raise to 20 to match
FREEZE_COV          <- TRUE   # don't re-estimate the GP cov each boosting round (key speed fix)
ESTIMATE_SHAPE_ONCE <- TRUE   # find the Matern smoothness nu ONCE, then reuse it fixed
SEED_COV_PARS       <- FALSE  # TRUE = also seed frozen cov (variance,range) via set_optim_params;
                              #   default FALSE uses GPBoost's auto-init, held fixed (most robust)
SHAPE_RANGE <- c(0.5, 3.0)    # guardrail: a tiny nu makes Matern unstable and can CRASH gpboost
SNAP_SHAPE_HALF_INT <- TRUE   # speed: GPBoost Matern is fast only at nu in {0.5,1.5,2.5}
                              #   (other nu -> slow Bessel kernel). Snap the estimate to nearest.
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

mc <- add_cov_localities(model)
coords <- function(df) as.matrix(df[, c("X_km", "Y_km")])

## train_gp_model_cov_pars = FALSE -> the GP covariance is not re-fit each boosting round
qparams <- list(learning_rate = 0.05, max_depth = 3L,
                min_data_in_leaf = 20L, num_leaves = 7L, verbose = -1L,
                train_gp_model_cov_pars = !FREEZE_COV)

## step 1: find the Matern shape nu ONCE on the STABLE Gaussian GP, then clamp + reuse it.
## (Estimating it on the ALD/quantile fit gave a degenerate nu ~ 0.07 that crashed gpboost.)
SHAPE <- MATERN_SHAPE
if (ESTIMATE_SHAPE_ONCE) SHAPE <- tryCatch({
  cat("Estimating the Matern shape once (matern_estimate_shape, Gaussian GP)...\n")
  gS <- fitGPModel(gp_coords = coords(mc), cov_function = "matern_estimate_shape",
                   X = matrix(1, nrow(mc), 1), y = mc$y_log10, likelihood = "gaussian")
  cp <- gS$get_cov_pars(); if (is.matrix(cp)) cp <- cp[1, ]
  sh <- as.numeric(cp[grepl("shape|smooth", names(cp), ignore.case = TRUE)][1])
  if (!is.finite(sh)) stop("no shape parameter in get_cov_pars()")
  cat(sprintf("  estimated Matern shape nu = %.3f (3/2 = 1.5)\n", sh))
  if (sh < SHAPE_RANGE[1] || sh > SHAPE_RANGE[2]) {
    sh <- min(max(sh, SHAPE_RANGE[1]), SHAPE_RANGE[2])
    cat(sprintf("  -> clamped to nu = %.3f (outside [%.2f, %.2f])\n",
                sh, SHAPE_RANGE[1], SHAPE_RANGE[2]))
  }
  sh
}, error = function(e) {
  cat(sprintf("  shape estimation failed (%s) -> using nu = %.2f\n",
              conditionMessage(e), MATERN_SHAPE)); MATERN_SHAPE })

## snap to the nearest fast (closed-form) smoothness -- the key speed lever
if (SNAP_SHAPE_HALF_INT) {
  grid_sh <- c(0.5, 1.5, 2.5)
  snapped <- grid_sh[which.min(abs(grid_sh - SHAPE))]
  if (!isTRUE(all.equal(snapped, SHAPE)))
    cat(sprintf("  snapping nu %.3f -> %.1f (fast closed-form Matern)\n", SHAPE, snapped))
  SHAPE <- snapped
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
if (FREEZE_COV && SEED_COV_PARS) {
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
write.csv(data.frame(tau = unname(TAUS), shape = SHAPE,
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
## fit, predict, then IMMEDIATELY free the booster (see 14): gpboost C++ handles left to
## accumulate across folds make every later fit progressively slower.
qpred <- function(tr, df, nm) {
  bst <- fit_qboost(tr, nm)
  q   <- predict_q(bst, df)
  try(bst$finalize(), silent = TRUE)
  rm(bst); invisible(gc(FALSE))
  q
}

## ---- CV on the random folds (first CV_REPS of them) -----------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
reps <- head(reps, CV_REPS)
ev <- data.frame(); pa <- data.frame()
cat(sprintf("Quantile-GPBoost+cov CV: tau = %.2f/%.2f/%.2f x %d folds\n",
            TAU_LO, TAU_MID, TAU_HI, length(reps)))
for (r in reps) {
  t0 <- Sys.time()
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!it, ]; te <- mc[it, ]
  qlo  <- qpred(tr, te, "lo")
  qmid <- qpred(tr, te, "mid")
  qhi  <- qpred(tr, te, "hi")
  yl <- te$y_log10
  pa <- rbind(pa, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
              observed_ppm = te$cu_ppm, observed_log10 = yl,
              qlo_log10 = qlo, qmid_log10 = qmid, qhi_log10 = qhi))
  ev <- rbind(ev, data.frame(repeat_id = r,
              pinball_lo = pinball(yl, qlo, TAU_LO), pinball_mid = pinball(yl, qmid, TAU_MID),
              pinball_hi = pinball(yl, qhi, TAU_HI), coverage = mean(yl >= qlo & yl <= qhi)))
  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("repeat %2d done (%.1fs)\n", r, dt))
  if (r == reps[1])
    cat(sprintf("  -> ~%.1f min projected for all %d folds + grid\n",
                dt * (length(reps) + 1) / 60, length(reps)))
}
write.csv(pa, file.path(OUT_DIR, "quantile_gpboost_cov_heldout_predictions.csv"), row.names = FALSE)
write.csv(ev, file.path(OUT_DIR, "quantile_gpboost_cov_cv_summary.csv"), row.names = FALSE)

mae_log10  <- mean(abs(pa$qmid_log10 - pa$observed_log10))
rmse_log10 <- sqrt(mean((pa$qmid_log10 - pa$observed_log10)^2))
cat(sprintf("\n== Quantile-GPBoost + cov, tau=0.5 (median): RMSE(log10)=%.3f | MAE(log10)=%.3f ==\n",
            rmse_log10, mae_log10))
cat("   compare 14 (location-only quantile GPBoost) and the Gaussian GP (RMSE 0.627).\n")
cat(sprintf("Mean pinball: lo=%.4f mid=%.4f hi=%.4f | IQR coverage=%.1f%% (nominal %.0f%%)\n",
            mean(ev$pinball_lo), mean(ev$pinball_mid), mean(ev$pinball_hi),
            100 * mean(ev$coverage), 100 * NOMINAL))

## ---- grid surfaces: Q25/Q50/Q75 + IQR -------------------------------------
g <- add_cov_grid(build_grid(GRID_M))
cat(sprintf("\nGrid @ %g m (%d cells): fitting tau = %.2f/%.2f/%.2f on all data...\n",
            GRID_M, nrow(g), TAU_LO, TAU_MID, TAU_HI))
for (nm in names(TAUS)) {
  q <- qpred(mc, g, nm)
  g[[paste0(nm, "_log10")]] <- q
  g[[paste0(nm, "_ppm")]]   <- 10^q
}
g$iqr_log10 <- g$hi_log10 - g$lo_log10
write.csv(g[, c("X", "Y", "lo_ppm", "mid_ppm", "hi_ppm",
                "lo_log10", "mid_log10", "hi_log10", "iqr_log10")],
          file.path(OUT_DIR, "quantile_gpboost_cov_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("Saved grid (median ppm: min=%.1f median=%.1f max=%.1f)\n",
            min(g$mid_ppm), median(g$mid_ppm), max(g$mid_ppm)))
