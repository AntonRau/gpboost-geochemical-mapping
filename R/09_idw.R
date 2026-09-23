## 09_idw.R -- IDW as a third, self-contained model (not just a copied baseline).
##   log10 Cu, 12 nearest neighbours, inverse-square weights, geometric back-
##   transform. SAME random folds as GP/RFF -> directly comparable; own GRID_M
##   grid -> same resolution as the GP/RFF surfaces. IDW gives no predictive
##   variance by design (that is precisely what the GP adds).

source("R/01_load_data.R")
source("functions/gp_helpers.R")     # metrics()
source("functions/idw.R")            # idw_predict()
source("functions/build_grid.R")     # build_grid()

IDW_K <- 12L; IDW_POWER <- 2         # demo policy

## ---- CV on the same random folds -----------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
res <- data.frame(); pred_all <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r &
                                       random_splits$role == "test"]
  is_test  <- model$CLUSTER_ID %in% ids_test
  tr <- model[!is_test, ]; te <- model[is_test, ]
  pr <- idw_predict(tr[, c("X", "Y")], tr$cu_ppm, te[, c("X", "Y")],
                    k = IDW_K, power = IDW_POWER, log_space = TRUE)
  m <- metrics(te$cu_ppm, pr$pred); m$repeat_id <- r
  res <- rbind(res, m)
  pred_all <- rbind(pred_all,
    data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
               observed_ppm = te$cu_ppm, predicted_ppm = pr$pred))
  cat(sprintf("repeat %2d: RMSE(log10)=%.3f | RMSE=%.1f ppm | R2=%.3f\n",
              r, m$rmse_log10, m$rmse_ppm, m$r2))
}
write.csv(res,      file.path(OUT_DIR, "idw_random_split_metrics.csv"), row.names = FALSE)
write.csv(pred_all, file.path(OUT_DIR, "idw_random_heldout_predictions.csv"), row.names = FALSE)

## ---- comparison: native IDW vs demo IDW (sanity) vs GP/RFF ----------------
idw_pooled <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
demo <- read.csv(file.path(PROC_DIR, "pooled_metrics.csv"))
demo_idw <- demo[demo$scheme == "random" & demo$model == "IDW_log10", ]
cols <- c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")
cat("\n===== IDW (native, R): POOLED over all events =====\n")
print(round(idw_pooled[, cols], 3))
cat("\n===== IDW_log10: POOLED (demo, Python) -- must match =====\n")
print(demo_idw[, cols])
stopifnot("native IDW reproduces the demo pooled RMSE(log10)" =
          abs(idw_pooled$rmse_log10 - demo_idw$rmse_log10) < 5e-3)
cat("VERIFIED: native IDW == demo IDW on the shared folds.\n")

## ---- grid surface at GRID_M ----------------------------------------------
g  <- build_grid(GRID_M)
pg <- idw_predict(model[, c("X", "Y")], model$cu_ppm, g[, c("X", "Y")],
                  k = IDW_K, power = IDW_POWER, log_space = TRUE)
g$idw_log10 <- log10(pg$pred)
g$idw_ppm   <- pg$pred
g$nearest_m <- pg$nearest                      # distance to nearest locality (m)
out <- g[, c("X", "Y", "idw_log10", "idw_ppm", "nearest_m")]
write.csv(out, file.path(OUT_DIR, "idw_prediction_grid.csv"), row.names = FALSE)
cat(sprintf("\nGrid @ %g m: %d cells. IDW ppm: min=%.1f median=%.1f max=%.1f\n",
            GRID_M, nrow(g), min(g$idw_ppm), median(g$idw_ppm), max(g$idw_ppm)))
cat(sprintf("Saved -> %s\n", file.path(OUT_DIR, "idw_prediction_grid.csv")))
