## 19_gp_kernelcov.R -- GP with covariates in the mean and/or the kernel, now with
## REGULARISATION toggles to curb the ARD overfitting we diagnosed (nugget Error_var
## collapsed to ~0.009 and all 19 covariate ranges went short -> the kernel interpolated
## training noise -> worst held-out RMSE, 0.677).
##
## All controls live in THIS one file (no extra scripts). Change a toggle, re-source.
## The DEFAULT config below is the de-overfit recommendation; to reproduce the original
## (worst) model set KERNEL_MODE="ard", MEAN_MODE="cov", ANCHOR_NUGGET=FALSE.
##
## Three GP-side levers (combine freely):
##   KERNEL_MODE   shrink the kernel's flexibility (fewer length-scales)
##   MEAN_MODE     prune / ridge-penalise the covariate mean
##   ANCHOR_NUGGET fix the GP nugget so the kernel cannot interpolate noise away
## (The 4th lever discussed -- tightening the boosters -- applies to models 16/18, which
##  have trees; it has no meaning for this GP, so it is not here.)
##
## Honest expectation: the covariates carry ~no signal (covariate-only CV-RMSE 0.684 ~=
## the mean baseline), so regularisation brings these models back toward the spatial-only
## GP (~0.627) -- it recovers the ceiling, it cannot beat it.
##
## Outputs (same names as before, so the figures keep working):
##   gp_kernelcov_random_split_metrics.csv, gp_kernelcov_heldout_predictions.csv,
##   gp_kernelcov_prediction_grid.csv, gp_kernelcov_coefficients.csv,
##   gp_kernelcov_ard_ranges.csv

source("R/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")

## ============================ regularisation controls ======================
KERNEL_MODE   <- "pca"      # "ard"  : ARD Matern over coords + all 19 covariates (overfits)
                            # "pca"  : ARD over coords + first N_PC covariate PCs (fewer dims)
                            # "space": spatial GP only (covariates not in the kernel)
N_PC          <- 3L         # number of covariate PCs when KERNEL_MODE = "pca"
MEAN_MODE     <- "ridge"    # "cov"      : all covariates in the mean (OLS)
                            # "ridge"    : ridge-penalised covariate mean (regression-kriging)
                            # "elevation": only elevation in the mean
                            # "intercept": no covariates in the mean
RIDGE_LAMBDA  <- NULL       # ridge penalty; NULL -> chosen by internal 5-fold CV
ANCHOR_NUGGET <- TRUE       # fix the GP nugget at the spatial-GP estimate (no interpolation)
## ===========================================================================
stopifnot(KERNEL_MODE %in% c("ard", "pca", "space"),
          MEAN_MODE   %in% c("cov", "ridge", "elevation", "intercept"))
cat(sprintf("Config: KERNEL_MODE=%s%s | MEAN_MODE=%s | ANCHOR_NUGGET=%s\n",
            KERNEL_MODE, if (KERNEL_MODE == "pca") sprintf("(N_PC=%d)", N_PC) else "",
            MEAN_MODE, ANCHOR_NUGGET))

mc <- add_cov_localities(model)

## standardised covariates (training stats), NA -> 0
Zcov <- function(df, st) {
  Z <- as.matrix(df[, COV_ALL, drop = FALSE])
  Z <- sweep(Z, 2, st$center[COV_ALL], "-"); Z <- sweep(Z, 2, st$scale[COV_ALL], "/")
  Z[is.na(Z)] <- 0; Z
}
## ridge coefficients on [1, standardised covariates]; intercept unpenalised
ridge_beta <- function(Z, y, lambda) {
  Zc <- cbind(1, Z); p <- ncol(Zc); P <- diag(p); P[1, 1] <- 0
  if (is.null(lambda)) {
    grid <- 10^seq(-2, 3, length.out = 12); set.seed(SEED)
    fold <- sample(rep(1:5, length.out = nrow(Zc)))
    sse <- sapply(grid, function(l) {
      s <- 0
      for (k in 1:5) { tr <- fold != k
        b <- solve(crossprod(Zc[tr, ]) + l * P, crossprod(Zc[tr, ], y[tr]))
        s <- s + sum((y[!tr] - Zc[!tr, ] %*% b)^2) }
      s })
    lambda <- grid[which.min(sse)]
  }
  list(beta = solve(crossprod(Zc) + lambda * P, crossprod(Zc, y)), lambda = lambda)
}
## nugget (error variance) of a plain spatial GP -> the anchor value
spatial_nugget <- function(tr) tryCatch({
  co <- scale(as.matrix(tr[, c("X_km", "Y_km")]))
  g  <- fitGPModel(gp_coords = co, cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
                   X = matrix(1, nrow(tr), 1), y = tr$y_log10, likelihood = "gaussian")
  cp <- g$get_cov_pars(); if (is.matrix(cp)) cp <- cp[1, ]
  nu <- as.numeric(cp[grepl("error|nugget", names(cp), ignore.case = TRUE)][1])
  if (!is.finite(nu)) nu <- as.numeric(cp[1]); nu
}, error = function(e) NA_real_)

## raw GP-kernel inputs for a data.frame, per KERNEL_MODE
gp_raw <- function(df, ctx) {
  co <- as.matrix(df[, c("X_km", "Y_km")])
  if (KERNEL_MODE == "space") return(co)
  Z <- Zcov(df, ctx$st)
  if (KERNEL_MODE == "ard") return(cbind(co, Z))
  cbind(co, Z %*% ctx$rot)                       # pca
}
gp_in <- function(df, ctx)                        # z-scored kernel inputs (train stats)
  sweep(sweep(gp_raw(df, ctx), 2, ctx$gcenter, "-"), 2, ctx$gscale, "/")

mean_design <- function(df, ctx) {
  if (MEAN_MODE == "cov")       make_Xcov(df, ctx$st$center, ctx$st$scale)
  else if (MEAN_MODE == "elevation") make_Xcov(df, ctx$st$center, ctx$st$scale, cols = "elevation")
  else                          make_X(df)        # intercept only (also used for ridge residual GP)
}
ridge_pred <- function(df, ctx) as.numeric(cbind(1, Zcov(df, ctx$st)) %*% ctx$ridge$beta)

## everything estimated on the TRAINING fold
prep <- function(tr) {
  ctx <- list(st = cov_stats(tr))
  if (KERNEL_MODE == "pca") {
    pr <- prcomp(Zcov(tr, ctx$st), center = FALSE, scale. = FALSE)
    ctx$rot <- pr$rotation[, seq_len(min(N_PC, ncol(pr$rotation))), drop = FALSE]
  }
  raw <- gp_raw(tr, ctx)
  ctx$gcenter <- colMeans(raw)
  ctx$gscale  <- apply(raw, 2, sd); ctx$gscale[ctx$gscale == 0 | is.na(ctx$gscale)] <- 1
  if (MEAN_MODE == "ridge")  ctx$ridge  <- ridge_beta(Zcov(tr, ctx$st), tr$y_log10, RIDGE_LAMBDA)
  if (ANCHOR_NUGGET)         ctx$nugget <- spatial_nugget(tr)
  ctx
}

.anchor_warned <- FALSE
fit_fold <- function(tr, ctx) {
  ridge <- MEAN_MODE == "ridge"
  Xtr  <- if (ridge) matrix(1, nrow(tr), 1) else mean_design(tr, ctx)
  ytr  <- if (ridge) tr$y_log10 - ridge_pred(tr, ctx) else tr$y_log10
  gpin <- gp_in(tr, ctx); d <- ncol(gpin); npar <- 2L + d
  gp <- GPModel(gp_coords = gpin, cov_function = "matern_ard", cov_fct_shape = MATERN_SHAPE,
                likelihood = "gaussian")
  if (ANCHOR_NUGGET && !is.null(ctx$nugget) && is.finite(ctx$nugget)) {
    v <- var(ytr)
    init <- c(ctx$nugget, max(v - ctx$nugget, 0.01 * v), rep(1, d))
    ok <- tryCatch({ gp$set_optim_params(params = list(
            init_cov_pars = init, estimate_cov_par_index = c(0L, rep(1L, npar - 1L)))); TRUE },
          error = function(e) FALSE)
    if (!ok && !.anchor_warned) {
      message("anchor-nugget not applied (estimate_cov_par_index unsupported) -> nugget estimated")
      .anchor_warned <<- TRUE
    }
  }
  gp$fit(y = ytr, X = Xtr)
  gp
}
pred_fold <- function(gp, df, ctx) {
  ridge <- MEAN_MODE == "ridge"
  Xp <- if (ridge) matrix(1, nrow(df), 1) else mean_design(df, ctx)
  pr <- predict(gp, gp_coords_pred = gp_in(df, ctx), X_pred = Xp,
                predict_var = TRUE, predict_response = TRUE)
  mu <- as.numeric(pr$mu); if (ridge) mu <- mu + ridge_pred(df, ctx)
  list(mu = mu, var = as.numeric(pr$var))
}

## ---- CV on the same 20 random folds ---------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
res <- data.frame(); pred_all <- data.frame()
for (r in reps) {
  t0 <- Sys.time()
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!it, ]; te <- mc[it, ]
  ctx <- prep(tr)
  pr  <- pred_fold(fit_fold(tr, ctx), te, ctx)
  pred_ppm <- 10^pr$mu
  m <- metrics(te$cu_ppm, pred_ppm); m$repeat_id <- r; res <- rbind(res, m)
  pred_all <- rbind(pred_all, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                    observed_ppm = te$cu_ppm, predicted_ppm = pred_ppm))
  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("repeat %2d: RMSE(log10)=%.3f | R2=%.3f (%.1fs)\n", r, m$rmse_log10, m$r2, dt))
  if (r == reps[1])
    cat(sprintf("  -> ~%.1f min projected for all %d folds + grid\n",
                dt * (length(reps) + 1) / 60, length(reps)))
}
write.csv(res,      file.path(OUT_DIR, "gp_kernelcov_random_split_metrics.csv"), row.names = FALSE)
write.csv(pred_all, file.path(OUT_DIR, "gp_kernelcov_heldout_predictions.csv"),  row.names = FALSE)

pooled <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
cat("\n== GP cov (regularised:", KERNEL_MODE, "/", MEAN_MODE,
    if (ANCHOR_NUGGET) "/ nugget-anchored" else "", "): POOLED ==\n")
print(round(pooled[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("Reference RMSE(log10): GP 0.627 | GP+cov(mean) 0.634 | original ARD 0.677 | IDW 0.662\n")

## ---- full-data fit: coefficients + cov pars (ARD ranges/nugget) + grid -----
ctx <- prep(mc)
gpf <- fit_fold(mc, ctx)

coef_tab <- NULL
if (MEAN_MODE == "ridge") {
  coef_tab <- data.frame(term = c("intercept", COV_ALL), coef = as.numeric(ctx$ridge$beta))
  cat(sprintf("\nRidge lambda = %.4g\n", ctx$ridge$lambda))
} else if (MEAN_MODE %in% c("cov", "elevation")) {
  b <- tryCatch(as.numeric(get_coef(gpf)), error = function(e) NULL)
  terms <- if (MEAN_MODE == "cov") c("intercept", COV_ALL) else c("intercept", "elevation")
  if (!is.null(b) && length(b) == length(terms)) coef_tab <- data.frame(term = terms, coef = b)
}
if (!is.null(coef_tab))
  write.csv(coef_tab, file.path(OUT_DIR, "gp_kernelcov_coefficients.csv"), row.names = FALSE)

cp <- tryCatch({ x <- gpf$get_cov_pars(); if (is.matrix(x)) x[1, ] else x }, error = function(e) NULL)
if (!is.null(cp)) {
  cpv <- as.numeric(cp); names(cpv) <- names(cp)
  write.csv(data.frame(param = names(cpv), value = cpv),
            file.path(OUT_DIR, "gp_kernelcov_ard_ranges.csv"), row.names = FALSE)
  cat("\n== covariance parameters (nugget should NOT be ~0 now) ==\n"); print(round(cpv, 4))
}

g  <- add_cov_grid(build_grid(GRID_M))
pg <- pred_fold(gpf, g, ctx)
g$gp_kernelcov_log10    <- pg$mu
g$gp_kernelcov_ppm      <- 10^pg$mu
g$gp_kernelcov_sd_log10 <- sqrt(pmax(pg$var, 0))
write.csv(g[, c("X", "Y", "gp_kernelcov_log10", "gp_kernelcov_ppm", "gp_kernelcov_sd_log10")],
          file.path(OUT_DIR, "gp_kernelcov_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("\nGrid saved (ppm: min=%.1f median=%.1f max=%.1f)\n",
            min(g$gp_kernelcov_ppm), median(g$gp_kernelcov_ppm), max(g$gp_kernelcov_ppm)))
