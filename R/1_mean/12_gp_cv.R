## 12_gp_cv.R -- random 10-fold CV (the SAME folds as IDW); GP vs. baseline.
## Per repeat: fit GP on training localities, predict held-out localities,
## back-transform to ppm, compute the demo's metrics.

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")

random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))

res      <- data.frame()   # metrics per fold
pred_all <- data.frame()   # ALL prediction events -> for a pooled metric like IDW
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r &
                                       random_splits$role == "test"]
  is_test  <- model$CLUSTER_ID %in% ids_test
  tr <- model[!is_test, ]
  te <- model[ is_test, ]

  gp <- fit_gp(as.matrix(tr[, c("X_km", "Y_km")]), tr$y_log10, make_X(tr))

  pr <- predict(
    gp,
    gp_coords_pred   = as.matrix(te[, c("X_km", "Y_km")]),
    X_pred           = make_X(te),
    predict_var      = TRUE,
    predict_response = TRUE          # prediction on the response scale (incl. nugget)
  )

  pred_ppm <- 10^pr$mu               # back to ppm (geometric, like IDW_log10)
  m <- metrics(te$cu_ppm, pred_ppm)
  m$repeat_id <- r
  res <- rbind(res, m)
  pred_all <- rbind(pred_all,
    data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
               observed_ppm = te$cu_ppm, predicted_ppm = pred_ppm))
  cat(sprintf("repeat %2d: RMSE(log10)=%.3f | RMSE=%.1f ppm | R2=%.3f\n",
              r, m$rmse_log10, m$rmse_ppm, m$r2))
}

write.csv(res,      out_file("gp_random_split_metrics.csv"), row.names = FALSE)
write.csv(pred_all, out_file("gp_random_heldout_predictions.csv"), row.names = FALSE)

## --- Comparison with IDW ---------------------------------------------------
## Two aggregations: (a) mean over folds, (b) POOLED over all events.
## Only (b) is exactly analogous to the pooled IDW number.
gp_mean   <- colMeans(res[, c("rmse_log10", "rmse_ppm", "mae_ppm", "r2")])
gp_pooled <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)

idw <- read.csv(out_file("idw_random_heldout_predictions.csv"))     # 10_idw.R, same folds
idw_pooled <- metrics(idw$observed_ppm, idw$predicted_ppm)
cols <- c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")

cat("\n===== GP intercept: mean over the 10 folds =====\n")
print(round(gp_mean, 3))
cat("\n===== GP intercept: POOLED (all events, like IDW) =====\n")
print(round(gp_pooled[, cols], 3))
cat("\n===== IDW_log10: POOLED (10_idw.R, same folds) =====\n")
print(idw_pooled[, cols])
