## 10_idw.R -- IDW as a self-contained model (not just a copied baseline).
##   log10 target (Cu, Fe, Ca or Ni; ppm), 12 nearest neighbours, inverse-square weights, geometric back-
##   transform. SAME random 10-fold CV as the GP -> directly comparable; own GRID_M
##   grid -> same resolution as the GP surface. IDW gives no predictive
##   variance by design (that is precisely what the GP adds).

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")     # metrics()
source("functions/idw.R")            # idw_predict()
source("functions/build_grid.R")     # build_grid()

IDW_K <- 12L; IDW_POWER <- 2         # demo policy

cols <- c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")
## ---- check: native IDW reproduces the demo on the demo's 20 random 80/20 splits -------
## (copper only: the demo exists for Cu; splits_demo is NULL for the other targets, 02_load_data.R)
if (!is.null(splits_demo) && file.exists(file.path(PROC_DIR, "pooled_metrics.csv"))) {
dsp <- splits_demo[splits_demo$scheme == "random", ]
chk <- do.call(rbind, lapply(sort(unique(dsp$rep_id)), function(r) {
  is_test <- model$CLUSTER_ID %in% dsp$CLUSTER_ID[dsp$rep_id == r & dsp$role == "test"]
  tr <- model[!is_test, ]; te <- model[is_test, ]
  data.frame(observed_ppm = te$y_ppm,
             predicted_ppm = idw_predict(tr[, c("X", "Y")], tr$y_ppm, te[, c("X", "Y")],
                                         k = IDW_K, power = IDW_POWER, log_space = TRUE)$pred) }))
idw_demo_folds <- metrics(chk$observed_ppm, chk$predicted_ppm)
demo <- read.csv(file.path(PROC_DIR, "pooled_metrics.csv"))
demo_idw <- demo[demo$scheme == "random" & demo$model == "IDW_log10", ]
cat("\n===== IDW (native, R) on the demo splits: POOLED =====\n")
print(round(idw_demo_folds[, cols], 3))
cat("\n===== IDW_log10: POOLED (demo, Python) -- must match =====\n")
print(demo_idw[, cols])
stopifnot("native IDW reproduces the demo pooled RMSE(log10)" =
          abs(idw_demo_folds$rmse_log10 - demo_idw$rmse_log10) < 5e-3)
cat("VERIFIED: native IDW == demo IDW on the demo folds.\n")
}

## ---- CV on the pipeline's random 10-fold CV (same folds as every model) --------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
res <- data.frame(); pred_all <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r &
                                       random_splits$role == "test"]
  is_test  <- model$CLUSTER_ID %in% ids_test
  tr <- model[!is_test, ]; te <- model[is_test, ]
  pr <- idw_predict(tr[, c("X", "Y")], tr$y_ppm, te[, c("X", "Y")],
                    k = IDW_K, power = IDW_POWER, log_space = TRUE)
  m <- metrics(te$y_ppm, pr$pred); m$repeat_id <- r
  res <- rbind(res, m)
  pred_all <- rbind(pred_all,
    data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
               observed_ppm = te$y_ppm, predicted_ppm = pr$pred))
  cat(sprintf("fold %2d: RMSE(log10)=%.3f | RMSE=%.1f ppm | R2=%.3f\n",
              r, m$rmse_log10, m$rmse_ppm, m$r2))
}
write.csv(res,      out_file("idw_random_split_metrics.csv"), row.names = FALSE)
write.csv(pred_all, out_file("idw_random_heldout_predictions.csv"), row.names = FALSE)
idw_pooled <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
cat("\n===== IDW, random 10-fold CV: POOLED =====\n")
print(round(idw_pooled[, cols], 3))

## ---- grid surface at GRID_M ----------------------------------------------
g  <- build_grid(GRID_M)
pg <- idw_predict(model[, c("X", "Y")], model$y_ppm, g[, c("X", "Y")],
                  k = IDW_K, power = IDW_POWER, log_space = TRUE)
g$idw_log10 <- log10(pg$pred)
g$idw_ppm   <- pg$pred
g$nearest_m <- pg$nearest                      # distance to nearest locality (m)
out <- g[, c("X", "Y", "idw_log10", "idw_ppm", "nearest_m")]
write.csv(out, out_file("idw_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("\nGrid @ %g m: %d cells. IDW ppm: min=%.1f median=%.1f max=%.1f\n",
            GRID_M, nrow(g), min(g$idw_ppm), median(g$idw_ppm), max(g$idw_ppm)))
cat(sprintf("Saved -> %s\n", out_file("idw_prediction_grid.csv")))
