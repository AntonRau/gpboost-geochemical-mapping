## 05_cv_covariates.R -- wie 03, aber linearer Mittelwert MIT Sentinel-Kovariaten.
## Standardisierung + NA-Imputation werden pro Fold NUR aus dem Training geschaetzt
## (kein Leakage). Gleiche random-Folds wie IDW/03 -> direkt vergleichbar.

source("R/01_load_data.R")
source("functions/gp_helpers.R")

SENTINEL_COLS <- sprintf("s2_%02d", 1:12)
mc <- merge(model, sentinel[, c("CLUSTER_ID", SENTINEL_COLS)],
            by = "CLUSTER_ID", all.x = TRUE, sort = FALSE)
mc <- mc[order(mc$CLUSTER_ID), ]

## Design-Matrix: Intercept + standardisierte Kovariaten.
## center/scale kommen aus dem Trainings-Fold; fehlende Werte -> Mittel (=0 nach Zentrierung).
make_Xcov <- function(df, center, scale) {
  Z <- as.matrix(df[, SENTINEL_COLS, drop = FALSE])
  Z <- sweep(Z, 2, center, "-")
  Z <- sweep(Z, 2, scale,  "/")
  Z[is.na(Z)] <- 0
  X <- cbind(intercept = 1, Z)
  storage.mode(X) <- "double"
  X
}

random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))

res <- data.frame(); pred_all <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r &
                                       random_splits$role == "test"]
  is_test  <- mc$CLUSTER_ID %in% ids_test
  tr <- mc[!is_test, ]; te <- mc[is_test, ]

  ctr <- colMeans(tr[, SENTINEL_COLS], na.rm = TRUE)
  sdv <- apply(tr[, SENTINEL_COLS], 2, sd, na.rm = TRUE); sdv[sdv == 0 | is.na(sdv)] <- 1

  gp <- fit_gp(as.matrix(tr[, c("X_km", "Y_km")]), tr$y_log10, make_Xcov(tr, ctr, sdv))
  pr <- predict(gp,
                gp_coords_pred   = as.matrix(te[, c("X_km", "Y_km")]),
                X_pred           = make_Xcov(te, ctr, sdv),
                predict_var      = TRUE, predict_response = TRUE)

  pred_ppm <- 10^pr$mu
  m <- metrics(te$cu_ppm, pred_ppm); m$repeat_id <- r
  res <- rbind(res, m)
  pred_all <- rbind(pred_all,
    data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
               observed_ppm = te$cu_ppm, predicted_ppm = pred_ppm))
  cat(sprintf("repeat %2d: RMSE(log10)=%.3f | RMSE=%.1f ppm | R2=%.3f\n",
              r, m$rmse_log10, m$rmse_ppm, m$r2))
}
write.csv(res, file.path(OUT_DIR, "gp_cov_random_split_metrics.csv"), row.names = FALSE)

## --- Vergleich: GP+Kovariaten vs. IDW (gepoolt) ---------------------------
gp_pooled <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
idw <- read.csv(file.path(DATA_DIR, "outputs/pooled_metrics.csv"))
idw_pooled <- idw[idw$scheme == "random" & idw$model == "IDW_log10", ]
cols <- c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")
cat("\n===== GP + Sentinel-Kovariaten: GEPOOLT =====\n"); print(round(gp_pooled[, cols], 3))
cat("\n===== IDW_log10: GEPOOLT (aus Demo) =====\n");      print(idw_pooled[, cols])

## --- Full-data-Fit: welche Baender haben ueberhaupt einen linearen Effekt? --
ctr <- colMeans(mc[, SENTINEL_COLS], na.rm = TRUE)
sdv <- apply(mc[, SENTINEL_COLS], 2, sd, na.rm = TRUE); sdv[sdv == 0 | is.na(sdv)] <- 1
gp_full <- fit_gp(as.matrix(mc[, c("X_km", "Y_km")]), mc$y_log10, make_Xcov(mc, ctr, sdv))
cat("\n===== Full-data GP + Kovariaten: Koeffizienten (standardisiert) =====\n")
print(summary(gp_full, std_err = TRUE))
