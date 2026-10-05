## 19_gp_kernelcov.R -- covariates in BOTH the mean AND the kernel.
##   y = X beta + f(z) + eps
##     X        = intercept + standardised covariates   (covariates in the LINEAR MEAN)
##     f(z)     ~ GP with an ANISOTROPIC Matern (cov_function = "matern_ard"), where
##                z = [X_km, Y_km, 19 covariates] and EACH input dimension gets its own
##                range parameter. So two points are correlated when they are close in
##                space AND similar in terrain/spectra (covariates in the KERNEL).
## Gaussian likelihood, Matern 3/2 (fixed shape), same 20 random folds -> comparable on
## RMSE to GP (0.627), GP+cov-mean (0.634), GPBoost (0.623), IDW (0.662).
##
## Why ARD (not plain "matern"): the GP inputs mix spatial km with standardised indices;
## a single isotropic range would be meaningless. ARD gives one range per dimension, so
## irrelevant covariates are shrunk out automatically. The fitted per-dimension ranges are
## therefore also a RELEVANCE diagnostic: a very large range = that covariate barely moves
## the GP (effectively irrelevant); a small range = the GP varies quickly along it (used).
##
## MEAN_COV: TRUE (default) = covariates in mean AND kernel; FALSE = kernel only (intercept mean).
##
## Outputs: gp_kernelcov_random_split_metrics.csv, gp_kernelcov_heldout_predictions.csv,
##          gp_kernelcov_prediction_grid.csv, gp_kernelcov_coefficients.csv,
##          gp_kernelcov_ard_ranges.csv  (per-dimension relevance)

source("R/01_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")

MEAN_COV <- TRUE                        # covariates in the mean too (vs kernel-only)
GP_IN <- c("X_km", "Y_km", COV_ALL)     # 21 kernel-input dimensions

mc <- add_cov_localities(model)

## z-score the GP input dims (coords + covariates) from the TRAINING fold; NA -> 0.
## (ARD estimates a range per dim regardless of scale, but z-scoring conditions the
##  optimiser and makes the ranges comparable across dimensions.)
gstats <- function(tr) {
  ctr <- colMeans(tr[, GP_IN], na.rm = TRUE)
  sdv <- apply(tr[, GP_IN], 2, sd, na.rm = TRUE); sdv[sdv == 0 | is.na(sdv)] <- 1
  list(center = ctr, scale = sdv)
}
gp_in <- function(df, s) {
  Z <- as.matrix(df[, GP_IN])
  Z <- sweep(Z, 2, s$center, "-"); Z <- sweep(Z, 2, s$scale, "/")
  Z[is.na(Z)] <- 0; storage.mode(Z) <- "double"; Z
}
Xmean <- function(df, st) if (MEAN_COV) make_Xcov(df, st$center, st$scale) else make_X(df)

fit_k <- function(tr, gs, st)
  fitGPModel(gp_coords = gp_in(tr, gs), cov_function = "matern_ard", cov_fct_shape = MATERN_SHAPE,
             X = Xmean(tr, st), y = tr$y_log10, likelihood = "gaussian")
pred_k <- function(gp, df, gs, st)
  predict(gp, gp_coords_pred = gp_in(df, gs), X_pred = Xmean(df, st),
          predict_var = TRUE, predict_response = TRUE)

## ---- CV on the same 20 random folds ---------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
res <- data.frame(); pred_all <- data.frame()
cat(sprintf("GP cov-in-mean+kernel (matern_ard, %d GP-input dims) x %d folds...\n",
            length(GP_IN), length(reps)))
for (r in reps) {
  t0 <- Sys.time()
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!it, ]; te <- mc[it, ]
  gs <- gstats(tr); st <- cov_stats(tr)
  gp <- fit_k(tr, gs, st)
  pr <- pred_k(gp, te, gs, st)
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
cat("\n== GP, covariates in MEAN + KERNEL (matern_ard): POOLED ==\n")
print(round(pooled[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("Reference RMSE(log10): GP 0.627 | GP+cov(mean) 0.634 | GPBoost 0.623 | IDW 0.662\n")

## ---- full-data fit: coefficients + ARD ranges (relevance) + grid ----------
gs <- gstats(mc); st <- cov_stats(mc)
gpf <- fit_k(mc, gs, st)

beta <- tryCatch(as.numeric(get_coef(gpf)), error = function(e) NULL)
if (!is.null(beta) && MEAN_COV && length(beta) == length(COV_ALL) + 1)
  write.csv(data.frame(term = c("intercept", COV_ALL), coef = beta),
            file.path(OUT_DIR, "gp_kernelcov_coefficients.csv"), row.names = FALSE)

## per-dimension ARD ranges = relevance readout (large range -> covariate ~ irrelevant)
cp <- tryCatch({ x <- gpf$get_cov_pars(); if (is.matrix(x)) x[1, ] else x }, error = function(e) NULL)
if (!is.null(cp)) {
  cpv <- as.numeric(cp); names(cpv) <- names(cp)
  write.csv(data.frame(param = names(cpv), value = cpv),
            file.path(OUT_DIR, "gp_kernelcov_ard_ranges.csv"), row.names = FALSE)
  cat("\n== covariance parameters (per-dimension ARD ranges; large = ~irrelevant) ==\n")
  print(round(cpv, 4))
}

g  <- add_cov_grid(build_grid(GRID_M))
pg <- pred_k(gpf, g, gs, st)
g$gp_kernelcov_log10    <- pg$mu
g$gp_kernelcov_ppm      <- 10^pg$mu
g$gp_kernelcov_sd_log10 <- sqrt(pmax(pg$var, 0))
write.csv(g[, c("X", "Y", "gp_kernelcov_log10", "gp_kernelcov_ppm", "gp_kernelcov_sd_log10")],
          file.path(OUT_DIR, "gp_kernelcov_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("\nGrid saved (ppm: min=%.1f median=%.1f max=%.1f)\n",
            min(g$gp_kernelcov_ppm), median(g$gp_kernelcov_ppm), max(g$gp_kernelcov_ppm)))
