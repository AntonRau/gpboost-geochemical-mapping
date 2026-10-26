## gp_helpers.R -- error metrics (matching the demo) and a GP fit wrapper.

## Error metrics on the ppm and log10 scales.
## truth, pred: vectors in ppm (linear scale, > 0).
metrics <- function(truth, pred) {
  err   <- pred - truth
  denom <- sum((truth - mean(truth))^2)
  data.frame(
    n          = length(truth),
    mae_ppm    = mean(abs(err)),
    rmse_ppm   = sqrt(mean(err^2)),
    bias_ppm   = mean(err),
    r2         = if (denom > 0) 1 - sum(err^2) / denom else NA_real_,
    rmse_log10 = sqrt(mean((log10(pred) - log10(truth))^2))
  )
}

## A GP with a linear mean (X %*% beta) plus a Matern GP on the coordinates:
##   y = X beta + f(coords) + eps,   f ~ GP(0, Matern),  eps ~ N(0, nugget)
## coords: matrix (n x 2) in km; y: log10 target; X: design matrix INCLUDING intercept.
fit_gp <- function(coords, y, X, shape = MATERN_SHAPE) {
  fitGPModel(
    gp_coords     = coords,
    cov_function  = "matern",
    cov_fct_shape = shape,
    X             = X,
    y             = y,
    likelihood    = "gaussian"
  )
  ## Standard errors are no longer passed here; use std_err = TRUE in
  ## summary() / get_cov_pars() / get_coef() (gpboost >= 1.5).
}

## Design matrix for the linear mean. Intercept only to start;
## add columns (e.g. Sentinel indices) later via cols.
make_X <- function(df, cols = character(0)) {
  X <- cbind(intercept = 1, as.matrix(df[, cols, drop = FALSE]))
  storage.mode(X) <- "double"
  X
}

## Resolve the Matern smoothness nu to use for a model, consistently across scripts.
##   source = "fixed_32"          -> MATERN_SHAPE (1.5); no fitting, fully comparable.
##   source = "gaussian_estimate" -> estimate nu ONCE on the STABLE Gaussian GP
##            (cov_function="matern_estimate_shape", likelihood="gaussian", intercept mean),
##            clamp to `range`, and (snap) round to the nearest FAST half-integer {0.5,1.5,2.5}.
## Why not estimate nu inside a quantile / boosted fit directly: under the asymmetric-Laplace
## likelihood nu is weakly identified and collapsed to a degenerate ~0.07 (which then crashed
## gpboost); non-half-integer nu also forces a slow Bessel kernel. Estimating once on the
## Gaussian GP, clamping and snapping avoids all three issues. Robust: any failure -> MATERN_SHAPE.
## Returns a single numeric nu.
resolve_matern_shape <- function(coords, y, source = "fixed_32",
                                 range = c(0.5, 3.0), snap = TRUE) {
  if (!identical(source, "gaussian_estimate")) return(MATERN_SHAPE)
  cat("Estimating Matern shape once on the Gaussian GP (matern_estimate_shape)...\n")
  nu <- tryCatch({
    g  <- fitGPModel(gp_coords = coords, cov_function = "matern_estimate_shape",
                     X = matrix(1, length(y), 1), y = y, likelihood = "gaussian")
    cp <- g$get_cov_pars(); if (is.matrix(cp)) cp <- cp[1, ]
    s  <- as.numeric(cp[grepl("shape|smooth", names(cp), ignore.case = TRUE)][1])
    if (!is.finite(s)) stop("no shape parameter in get_cov_pars()")
    s
  }, error = function(e) {
    message("  shape estimation failed (", conditionMessage(e), ") -> nu = ", MATERN_SHAPE)
    NA_real_ })
  if (!is.finite(nu)) return(MATERN_SHAPE)
  cat(sprintf("  estimated nu = %.3f", nu))
  nu <- min(max(nu, range[1]), range[2])
  if (snap) { gr <- c(0.5, 1.5, 2.5); nu <- gr[which.min(abs(gr - nu))] }
  cat(sprintf(" -> using nu = %.2f (clamped%s)\n", nu, if (snap) " + snapped to {0.5,1.5,2.5}" else ""))
  nu
}

## Record which Matern smoothness a model ACTUALLY used, so the diagnostics figures can
## label each model "fixed nu" vs "estimated nu" truthfully -- including when a GP_COV /
## SHAPE_SOURCE toggle was flipped. Upserts one row (keyed by `key`) into
## output/model_shape_sources.csv. source in {"fixed","estimated","none"}; nu the value used
## (NA for "none"/IDW or when nu is estimated inside the fit). Called by the model scripts.
record_shape <- function(key, source, nu = NA_real_) {
  f   <- out_file("model_shape_sources.csv")
  row <- data.frame(key = key, shape_source = source, nu = as.numeric(nu),
                    stringsAsFactors = FALSE)
  if (file.exists(f)) {
    old <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(old) && "key" %in% names(old)) row <- rbind(old[old$key != key, ], row)
  }
  write.csv(row, f, row.names = FALSE)
  invisible(row)
}

## ---- shared GPBoost plumbing (15, 18 and 40 use the SAME code path) -------------------
## GP random effect for a GPBoost booster; gp_cov in {"matern", "matern_estimate_shape"}.
make_gpb_gpm <- function(coords, gp_cov = "matern", shape = MATERN_SHAPE) {
  if (!is.null(FIX_NU)) gp_cov <- "matern"                 # FIX_NU run: nu fixed everywhere
  if (identical(gp_cov, "matern_estimate_shape"))
    GPModel(gp_coords = coords, cov_function = "matern_estimate_shape", likelihood = "gaussian")
  else
    GPModel(gp_coords = coords, cov_function = "matern", cov_fct_shape = shape,
            likelihood = "gaussian")
}
## Persist / reload the configuration a GPBoost script actually used (tuned params, nrounds,
## GP covariance, feature set), so 40_kmeans_cv.R re-scores EXACTLY the main-pipeline model.
save_gpb_config <- function(name, ...) {
  saveRDS(c(list(...), list(tune_tag = if (exists("TUNE_TAG")) TUNE_TAG else NA_character_)),
          out_file(paste0(name, "_config.rds")))
}
load_gpb_config <- function(name, default) {
  f <- out_file(paste0(name, "_config.rds"))
  if (file.exists(f)) { cfg <- readRDS(f); default[names(cfg)] <- cfg; return(default) }
  message("  ", basename(f), " not found -> fallback config (run the main script first ",
          "so the k-means CV re-scores the tuned model)")
  default
}

## Matern correlation (Rasmussen-Williams parametrisation, as in GPBoost) and the
## EFFECTIVE range = distance at which the latent GP correlation drops to `level`.
matern_cor <- function(d, rho, nu) {
  x <- sqrt(2 * nu) * d / rho
  ifelse(x == 0, 1, 2^(1 - nu) / gamma(nu) * x^nu * besselK(x, nu))
}
matern_eff_range <- function(rho, nu, level = 0.05) {
  uniroot(function(d) matern_cor(d, rho, nu) - level, c(1e-9, 100 * rho))$root
}

## ---- linear model WITHOUT a GP: y = X beta + eps (GPBoost, no random effect) ----------------
## fitGPModel with X but neither gp_coords nor group_data is GPBoost's "iid model": the only random
## effect is a dummy whose variance is fixed at ~0, so the model is purely linear. Same likelihoods
## and optimiser as the GP models, so "Linear" vs "GP" differs by exactly the GP term b(s):
##   likelihood = "gaussian"   OLS; predictive variance = sigma^2 (noise only)
##   likelihood = QR_LIK, tau  linear quantile regression via the asymmetric Laplace likelihood
## (LightGBM inside GPBoost only fits trees; a linear model is a GPModel with fixed effects only.)
fit_lin <- function(X, y, likelihood = "gaussian", tau = NULL) {
  args <- list(X = X, y = y, likelihood = likelihood)
  if (!is.null(tau)) args$likelihood_additional_param <- tau
  fit <- tryCatch(do.call(fitGPModel, args), error = function(e) e)
  if (inherits(fit, "error") && likelihood != "gaussian" && likelihood != "quantile_regression") {
    message("  fit_lin: ", likelihood, " failed (", conditionMessage(fit), ") -> quantile_regression")
    args$likelihood <- "quantile_regression"; fit <- do.call(fitGPModel, args)
  } else if (inherits(fit, "error")) stop(fit)
  fit
}
## Gaussian linear model: mean + predictive SD (noise) on the log10 scale
pred_lin <- function(fit, X) {
  p <- predict(fit, X_pred = X, predict_var = TRUE, predict_response = TRUE)
  list(mu = as.numeric(p$mu), sd = sqrt(pmax(as.numeric(p$var), 0)))
}
## ALD linear model: the tau-quantile X beta (latent location)
pred_lin_q <- function(fit, X)
  as.numeric(predict(fit, X_pred = X, predict_var = FALSE, predict_response = FALSE)$mu)
## location-only linear design: intercept + standardised coordinates (linear trend surface);
## centre / scale from the TRAINING rows (well-conditioned, no leakage)
coord_stats <- function(tr) { Z <- as.matrix(tr[, c("X_km", "Y_km")])
  list(center = colMeans(Z), scale = pmax(apply(Z, 2, sd), 1e-8)) }
make_Xtrend <- function(df, st) {
  Z <- sweep(sweep(as.matrix(df[, c("X_km", "Y_km")]), 2, st$center, "-"), 2, st$scale, "/")
  X <- cbind(intercept = 1, Z); storage.mode(X) <- "double"; X
}

## ---- GP approximation switch (GP_APPROX, 00_setup.R) ------------------------------------------
## Every GPModel / fitGPModel call with gp_coords goes through these wrappers, so one setting switches
## all Matern GPs of the pipeline (scripts, tuner, parallel workers) between exact and Vecchia.
## GP_APPROX = "none" passes the call through unchanged.
gp_approx_args <- function() if (!exists("GP_APPROX") || identical(GP_APPROX, "none")) list() else
  list(gp_approx = GP_APPROX, num_neighbors = GP_NUM_NEIGHBORS)
.with_gp_approx <- function(a) if (!is.null(a$gp_coords) && is.null(a$gp_approx)) c(a, gp_approx_args()) else a
fitGPModel <- function(...) do.call(gpboost::fitGPModel, .with_gp_approx(list(...)))
GPModel    <- function(...) do.call(gpboost::GPModel,    .with_gp_approx(list(...)))

## ---- SHAP values (TreeSHAP) for a GPBoost / boosting model --------------------------------------
## Replaces the split-gain importance. For locality i the TREE part of the prediction splits exactly:
##   F(x_i) = baseline + sum_j phi_ij        phi_ij = SHAP value of feature j, in log10 Cu units
## (TreeSHAP of LightGBM: predict(..., predcontrib = TRUE); the GP is ignored there). GPBoost adds the
## GP posterior mean b(s_i) on top, latent mean = F(x_i) + b(s_i); b is returned as its own term
## "GP b(s)" so trees and GP are compared on the same scale (both compete for the spatial signal).
## X: feature matrix with column names; coords: GP coordinates (NULL for boosting without a GP).
SHAP_GP <- "GP b(s)"
shap_gpb <- function(bst, X, coords = NULL) {
  phi <- predict(bst, data = X, predcontrib = TRUE)
  if (!is.matrix(phi)) phi <- matrix(phi, nrow = nrow(X), byrow = TRUE)
  p <- ncol(X); stopifnot(ncol(phi) == p + 1)
  colnames(phi) <- c(colnames(X), "baseline")
  gp <- NULL
  if (!is.null(coords)) {
    pr  <- predict(bst, data = X, gp_coords_pred = coords, pred_latent = TRUE)
    gp  <- as.numeric(pr$random_effect_mean)
    gap <- max(abs(rowSums(phi) - as.numeric(pr$fixed_effect)))
    if (gap > 1e-6) warning(sprintf("shap_gpb: trees != baseline + sum(SHAP) (max gap %.2g)", gap))
  }
  list(phi = phi[, seq_len(p), drop = FALSE], base = phi[, p + 1], gp = gp, X = X)
}
## global importance = mean |SHAP| per term (average shift of the prediction it causes, log10 Cu)
shap_importance <- function(s) {
  a <- colMeans(abs(s$phi), na.rm = TRUE)
  d <- data.frame(Feature = names(a), term = "trees", mean_abs_shap = unname(a), mean_shap = unname(colMeans(s$phi)))
  if (!is.null(s$gp))
    d <- rbind(d, data.frame(Feature = SHAP_GP, term = "GP", mean_abs_shap = mean(abs(s$gp)), mean_shap = mean(s$gp)))
  d$share_pct <- 100 * d$mean_abs_shap / sum(d$mean_abs_shap)
  d[order(-d$mean_abs_shap), ]
}
## <stem>_shap_importance.csv  Feature, term (trees / GP), mean_abs_shap, mean_shap, share_pct
## <stem>_shap_values.csv      long: CLUSTER_ID, Feature, value (feature value), shap   (+ GP rows)
write_shap <- function(s, ids, stem, top_print = 15) {
  imp <- shap_importance(s)
  write.csv(imp, out_file(paste0(stem, "_shap_importance.csv")), row.names = FALSE)
  long <- data.frame(CLUSTER_ID = rep(ids, ncol(s$phi)), Feature = rep(colnames(s$phi), each = nrow(s$phi)),
                     value = as.numeric(s$X), shap = as.numeric(s$phi))
  if (!is.null(s$gp)) long <- rbind(long, data.frame(CLUSTER_ID = ids, Feature = SHAP_GP, value = NA_real_, shap = s$gp))
  write.csv(long, out_file(paste0(stem, "_shap_values.csv")), row.names = FALSE)
  cat(sprintf(tlab("\n== %s: mean |SHAP| (log10 Cu; baseline %.3f) ==\n"), stem, s$base[1]))
  print(transform(head(imp, top_print), mean_abs_shap = round(mean_abs_shap, 4), mean_shap = round(mean_shap, 4),
                  share_pct = round(share_pct, 1)), row.names = FALSE)
  invisible(imp)
}
