## 04_predict_grid.R -- GP on all data, prediction on a SELF-BUILT grid of
## resolution GRID_M (m) + variance. Value over IDW: calibrated uncertainty.

source("R/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/build_grid.R")

coords <- as.matrix(model[, c("X_km", "Y_km")])
gp <- fit_gp(coords, model$y_log10, make_X(model))

## our own grid at GRID_M (instead of the fixed demo CSV)
g <- build_grid(GRID_M)
cat(sprintf("Grid @ %g m: %d cells inside the AOI\n", GRID_M, nrow(g)))

pr <- predict(
  gp,
  gp_coords_pred   = as.matrix(g[, c("X_km", "Y_km")]),
  X_pred           = make_X(g),
  predict_var      = TRUE,
  predict_response = TRUE
)
g$gp_log10    <- pr$mu
g$gp_sd_log10 <- sqrt(pr$var)     # predictive SD on the log10 scale
g$gp_ppm      <- 10^pr$mu         # back to ppm

## IDW comparison only possible if the demo grid matches (100 m): join by coordinate.
g$idw_ppm <- NA_real_
if (isTRUE(all.equal(GRID_M, 100))) {
  key <- function(x, y) paste(round(x), round(y))
  lookup <- stats::setNames(grid$cu_idw_log10_ppm, key(grid$X, grid$Y))
  g$idw_ppm <- as.numeric(lookup[key(g$X, g$Y)])
  cat(sprintf("IDW comparison available: %d/%d cells matched.\n",
              sum(is.finite(g$idw_ppm)), nrow(g)))
} else {
  cat("Note: GRID_M != 100 -> no IDW comparison (idw_ppm = NA).\n")
}

out <- g[, c("X", "Y", "gp_log10", "gp_sd_log10", "gp_ppm", "idw_ppm")]
write.csv(out, file.path(OUT_DIR, "gp_prediction_grid.csv"), row.names = FALSE)

cat(sprintf("Saved -> %s\n", file.path(OUT_DIR, "gp_prediction_grid.csv")))
cat(sprintf("GP ppm  : min=%.1f  median=%.1f  max=%.1f\n",
            min(g$gp_ppm), median(g$gp_ppm), max(g$gp_ppm)))
cat("Note: predict_response=FALSE gives the latent-surface SD (without nugget).\n")
