## 04_predict_grid.R -- GP auf allen Daten, Vorhersage auf dem 100m-Grid + Varianz.
## Das ist der Mehrwert gegenueber IDW: kalibrierte Praediktions-Unsicherheit.

source("R/01_load_data.R")
source("functions/gp_helpers.R")

coords <- as.matrix(model[, c("X_km", "Y_km")])
gp <- fit_gp(coords, model$y_log10, make_X(model))

pr <- predict(
  gp,
  gp_coords_pred   = as.matrix(grid[, c("X_km", "Y_km")]),
  X_pred           = make_X(grid),
  predict_var      = TRUE,
  predict_response = TRUE
)

grid$gp_log10    <- pr$mu
grid$gp_sd_log10 <- sqrt(pr$var)     # Praediktions-SD auf log10-Skala
grid$gp_ppm      <- 10^pr$mu         # zurueck nach ppm

out <- grid[, c("X", "Y", "gp_log10", "gp_sd_log10", "gp_ppm",
                "cu_idw_log10_ppm", "nearest_sample_m", "inside_sample_hull")]
names(out)[names(out) == "cu_idw_log10_ppm"] <- "idw_ppm"
write.csv(out, file.path(OUT_DIR, "gp_prediction_grid.csv"), row.names = FALSE)

cat(sprintf("Grid-Vorhersage (%d Zellen) gespeichert -> %s\n",
            nrow(out), file.path(OUT_DIR, "gp_prediction_grid.csv")))
cat(sprintf("GP ppm  : min=%.1f  median=%.1f  max=%.1f\n",
            min(out$gp_ppm), median(out$gp_ppm), max(out$gp_ppm)))
cat("Hinweis: predict_response=FALSE gibt die SD der latenten Flaeche (ohne Nugget).\n")
