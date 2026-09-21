## 04_predict_grid.R -- GP auf allen Daten, Vorhersage auf einem SELBST gebauten
## Grid der Aufloesung GRID_M (m) + Varianz. Mehrwert ggue. IDW: kalibrierte Unsicherheit.

source("R/01_load_data.R")
source("functions/gp_helpers.R")
source("functions/build_grid.R")

coords <- as.matrix(model[, c("X_km", "Y_km")])
gp <- fit_gp(coords, model$y_log10, make_X(model))

## eigenes Grid bei GRID_M (statt der fixen Demo-CSV)
g <- build_grid(GRID_M)
cat(sprintf("Grid @ %g m: %d Zellen innerhalb der AOI\n", GRID_M, nrow(g)))

pr <- predict(
  gp,
  gp_coords_pred   = as.matrix(g[, c("X_km", "Y_km")]),
  X_pred           = make_X(g),
  predict_var      = TRUE,
  predict_response = TRUE
)
g$gp_log10    <- pr$mu
g$gp_sd_log10 <- sqrt(pr$var)     # Praediktions-SD auf log10-Skala
g$gp_ppm      <- 10^pr$mu         # zurueck nach ppm

## IDW-Vergleich nur moeglich, wenn das Demo-Grid passt (100 m): per Koordinate joinen.
g$idw_ppm <- NA_real_
if (isTRUE(all.equal(GRID_M, 100))) {
  key <- function(x, y) paste(round(x), round(y))
  lookup <- stats::setNames(grid$cu_idw_log10_ppm, key(grid$X, grid$Y))
  g$idw_ppm <- as.numeric(lookup[key(g$X, g$Y)])
  cat(sprintf("IDW-Vergleich verfuegbar: %d/%d Zellen gematcht.\n",
              sum(is.finite(g$idw_ppm)), nrow(g)))
} else {
  cat("Hinweis: GRID_M != 100 -> kein IDW-Vergleich (idw_ppm = NA).\n")
}

out <- g[, c("X", "Y", "gp_log10", "gp_sd_log10", "gp_ppm", "idw_ppm")]
write.csv(out, file.path(OUT_DIR, "gp_prediction_grid.csv"), row.names = FALSE)

cat(sprintf("Gespeichert -> %s\n", file.path(OUT_DIR, "gp_prediction_grid.csv")))
cat(sprintf("GP ppm  : min=%.1f  median=%.1f  max=%.1f\n",
            min(g$gp_ppm), median(g$gp_ppm), max(g$gp_ppm)))
cat("Hinweis: predict_response=FALSE gibt die SD der latenten Flaeche (ohne Nugget).\n")
