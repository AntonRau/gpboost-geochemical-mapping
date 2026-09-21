## 03_cv_evaluate.R -- CV auf DENSELBEN random-Folds wie IDW; GP vs. Baseline.
## Pro Repeat: GP auf Trainingslokalitaeten fitten, auf Testlokalitaeten vorhersagen,
## zurueck nach ppm transformieren, Metriken wie in der Demo berechnen.

source("R/01_load_data.R")
source("functions/gp_helpers.R")

random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))

res <- data.frame()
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
    predict_response = TRUE          # Vorhersage auf Antwort-Skala (inkl. Nugget)
  )

  pred_ppm <- 10^pr$mu               # zurueck nach ppm (geometrisch, wie IDW_log10)
  m <- metrics(te$cu_ppm, pred_ppm)
  m$repeat_id <- r
  res <- rbind(res, m)
  cat(sprintf("repeat %2d: RMSE(log10)=%.3f | RMSE=%.1f ppm | R2=%.3f\n",
              r, m$rmse_log10, m$rmse_ppm, m$r2))
}

write.csv(res, file.path(OUT_DIR, "gp_random_split_metrics.csv"), row.names = FALSE)

## --- Vergleich mit der IDW-Demo (gepoolte Metriken) ------------------------
idw <- read.csv(file.path(DATA_DIR, "outputs/pooled_metrics.csv"))
cat("\n===== GP: Mittel ueber die 20 Folds =====\n")
print(round(colMeans(res[, c("rmse_log10", "rmse_ppm", "mae_ppm", "r2")]), 3))
cat("\n===== IDW_log10 (gepoolt, random) aus der Demo =====\n")
print(idw[idw$scheme == "random" & idw$model == "IDW_log10", ])
