## 13b_gp_cov_maternshape.R -- GP + terrain + Sentinel (linear mean) with the Matern smoothness
## nu ESTIMATED (cov_function = "matern_estimate_shape") instead of fixed at 3/2.
## Counterpart of 08 (location-only GP, estimated shape) for the covariate model of 13:
## same 20 random folds, same covariates, standardisation fit on each TRAINING fold only.
##   y = X beta + f(coords) + eps,  f ~ Matern(nu estimated)
##
## Outputs: gp_cov_maternshape_heldout_predictions.csv  (-> 19 bars, Results 1 chart)
##          model_shape_sources.csv row "gpcovest" (full-data nu estimate)

source("R/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")

mc <- add_cov_localities(model)       # localities + 19 covariates
fit_es <- function(df, st)
  fitGPModel(gp_coords = as.matrix(df[, c("X_km", "Y_km")]), cov_function = "matern_estimate_shape",
             X = make_Xcov(df, st$center, st$scale), y = df$y_log10, likelihood = "gaussian")

## ---- full-data fit: which smoothness does the covariate model prefer? ----------
st_all <- cov_stats(mc)
gp_es  <- fit_es(mc, st_all)
cat("\n== GP + cov, estimated Matern shape: covariance parameters ==\n")
print(summary(gp_es, std_err = TRUE))
cpv    <- gp_es$get_cov_pars(); if (is.matrix(cpv)) cpv <- cpv[1, ]
nu_est <- as.numeric(cpv[grepl("shape|smooth", names(cpv), ignore.case = TRUE)][1])
record_shape("gpcovest", "estimated", nu_est)
cat(sprintf("estimated nu = %.3f (GP + cov in 13 uses nu = %.1f)\n", nu_est, MATERN_SHAPE))

## ---- CV on the same 20 random folds as 13 ------------------------------------------
random_splits <- splits[splits$scheme == "random", ]
pred_all <- data.frame()
for (r in sort(unique(random_splits$rep_id))) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!it, ]; te <- mc[it, ]
  st <- cov_stats(tr)
  gp <- tryCatch(fit_es(tr, st), error = function(e) {           # rare: shape estimate fails
    message("  repeat ", r, ": estimate_shape failed -> nu = 3/2"); fit_gp(
      as.matrix(tr[, c("X_km", "Y_km")]), tr$y_log10, make_Xcov(tr, st$center, st$scale)) })
  pr <- predict(gp, gp_coords_pred = as.matrix(te[, c("X_km", "Y_km")]),
                X_pred = make_Xcov(te, st$center, st$scale),
                predict_var = FALSE, predict_response = TRUE)
  pred_all <- rbind(pred_all, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                    observed_ppm = te$cu_ppm, predicted_ppm = 10^pr$mu))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pred_all, file.path(OUT_DIR, "gp_cov_maternshape_heldout_predictions.csv"), row.names = FALSE)

d <- log10(pred_all$predicted_ppm) - log10(pred_all$observed_ppm)
cat(sprintf("\n== GP + cov, estimated shape: pooled RMSE(log10) = %.3f, MAE(log10) = %.3f ==\n",
            sqrt(mean(d^2)), mean(abs(d))))
cat("Reference: GP + cov (nu = 3/2) 0.638 | GP est. shape (location only) 0.622 | GP 3/2 0.627\n")
