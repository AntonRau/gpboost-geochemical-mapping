## 15_gp_cov.R -- GP with a linear mean that now carries the FULL covariate set
## (7 terrain + 12 Sentinel = 19), ALONGSIDE the location-only GP (03/04, untouched).
##   y = X beta + f(coords) + eps,  X = intercept + standardised covariates
## Same Matern 3/2 kernel and same 20 random folds -> directly comparable to GP 3/2 (0.627).
## Covariate standardisation is fit on each TRAINING fold only (no leakage); missing
## values map to 0 (= the training mean after centering).
##
## Outputs: gp_cov_random_split_metrics.csv, gp_cov_heldout_predictions.csv,
##          gp_cov_prediction_grid.csv, gp_cov_coefficients.csv

source("R/01_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")

mc <- add_cov_localities(model)       # localities + 19 covariates

## ---- CV on the same 20 random folds ---------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
res <- data.frame(); pred_all <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!it, ]; te <- mc[it, ]
  st <- cov_stats(tr)
  gp <- fit_gp(as.matrix(tr[, c("X_km", "Y_km")]), tr$y_log10, make_Xcov(tr, st$center, st$scale))
  pr <- predict(gp, gp_coords_pred = as.matrix(te[, c("X_km", "Y_km")]),
                X_pred = make_Xcov(te, st$center, st$scale),
                predict_var = TRUE, predict_response = TRUE)
  pred_ppm <- 10^pr$mu
  m <- metrics(te$cu_ppm, pred_ppm); m$repeat_id <- r
  res <- rbind(res, m)
  pred_all <- rbind(pred_all, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                    observed_ppm = te$cu_ppm, predicted_ppm = pred_ppm))
  cat(sprintf("repeat %2d: RMSE(log10)=%.3f | RMSE=%.1f ppm | R2=%.3f\n",
              r, m$rmse_log10, m$rmse_ppm, m$r2))
}
write.csv(res,      file.path(OUT_DIR, "gp_cov_random_split_metrics.csv"), row.names = FALSE)
write.csv(pred_all, file.path(OUT_DIR, "gp_cov_heldout_predictions.csv"),  row.names = FALSE)

pooled <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
cat("\n== GP + terrain + Sentinel (linear mean): POOLED ==\n")
print(round(pooled[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat("Reference (pooled RMSE log10): GP 3/2 location-only 0.627 | IDW 0.662\n")

## ---- full-data fit -> coefficients + grid surface -------------------------
st <- cov_stats(mc)
gp_full <- fit_gp(as.matrix(mc[, c("X_km", "Y_km")]), mc$y_log10, make_Xcov(mc, st$center, st$scale))
cat("\n== Full-data coefficients (standardised covariates) ==\n")
co <- tryCatch({
  s <- summary(gp_full, std_err = TRUE); s
}, error = function(e) { cat("summary() failed:", conditionMessage(e), "\n"); NULL })
beta <- tryCatch(get_coef(gp_full), error = function(e) NULL)
if (!is.null(beta)) {
  cat("coefficients:\n"); print(round(as.numeric(beta), 4))
  write.csv(data.frame(term = c("intercept", COV_ALL), coef = as.numeric(beta)),
            file.path(OUT_DIR, "gp_cov_coefficients.csv"), row.names = FALSE)
}

g  <- add_cov_grid(build_grid(GRID_M))
pg <- predict(gp_full, gp_coords_pred = as.matrix(g[, c("X_km", "Y_km")]),
              X_pred = make_Xcov(g, st$center, st$scale),
              predict_var = TRUE, predict_response = TRUE)
g$gp_cov_log10    <- pg$mu
g$gp_cov_ppm      <- 10^pg$mu
g$gp_cov_sd_log10 <- sqrt(pmax(pg$var, 0))
write.csv(g[, c("X", "Y", "gp_cov_log10", "gp_cov_ppm", "gp_cov_sd_log10")],
          file.path(OUT_DIR, "gp_cov_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("\nGrid saved (ppm: min=%.1f median=%.1f max=%.1f)\n",
            min(g$gp_cov_ppm), median(g$gp_cov_ppm), max(g$gp_cov_ppm)))
