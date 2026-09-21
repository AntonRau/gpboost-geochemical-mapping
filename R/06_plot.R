## 06_plot.R -- Karten aus der GP-Vorhersageflaeche (NACH R/04_predict_grid.R).
## PNGs in output/figures/: GP-Vorhersage (ppm), GP-Unsicherheit (SD), GP-IDW-Differenz.

source("R/00_setup.R")
if (!requireNamespace("ggplot2", quietly = TRUE))
  stop("ggplot2 fehlt -> install.packages('ggplot2')")
library(ggplot2)

grid_file <- file.path(OUT_DIR, "gp_prediction_grid.csv")
if (!file.exists(grid_file)) stop("Erst R/04_predict_grid.R laufen lassen.")
g   <- read.csv(grid_file)
pts <- read.csv(file.path(PROC_DIR, "copper_model.csv"))

FIG <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
g$log10_diff <- g$gp_log10 - log10(g$idw_ppm)      # GP - IDW auf log10-Skala

base_theme <- theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), plot.title = element_text(face = "bold"))
sample_layer <- geom_point(data = pts, aes(X / 1000, Y / 1000), inherit.aes = FALSE,
                           size = 0.25, colour = "white", alpha = 0.5)

## 1) GP-Vorhersage (ppm, log-Farbskala)
p1 <- ggplot(g, aes(X / 1000, Y / 1000, fill = gp_ppm)) +
  geom_raster() + sample_layer + coord_equal() +
  scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)") +
  labs(title = "GP-Vorhersage (Intercept, Matern 3/2)",
       x = "Easting (km)", y = "Northing (km)") + base_theme

## 2) GP-Unsicherheit (Praediktions-SD, log10) -- das, was IDW nicht liefert
p2 <- ggplot(g, aes(X / 1000, Y / 1000, fill = gp_sd_log10)) +
  geom_raster() + sample_layer + coord_equal() +
  scale_fill_viridis_c(option = "magma", name = "SD (log10)") +
  labs(title = "GP-Praediktionsunsicherheit",
       x = "Easting (km)", y = "Northing (km)") + base_theme

ggsave(file.path(FIG, "gp_prediction_ppm.png"), p1, width = 6, height = 6, dpi = 160)
ggsave(file.path(FIG, "gp_uncertainty_sd.png"), p2, width = 6, height = 6, dpi = 160)

## 3) GP - IDW (log10-Differenz) -- nur wenn IDW-Vergleich vorhanden (GRID_M = 100)
if (any(is.finite(g$log10_diff))) {
  lim <- max(abs(g$log10_diff), na.rm = TRUE)
  p3 <- ggplot(g, aes(X / 1000, Y / 1000, fill = log10_diff)) +
    geom_raster() + coord_equal() +
    scale_fill_gradient2(name = "GP - IDW\n(log10)", limits = c(-lim, lim)) +
    labs(title = "Differenz GP - IDW",
         x = "Easting (km)", y = "Northing (km)") + base_theme
  ggsave(file.path(FIG, "gp_minus_idw.png"), p3, width = 6, height = 6, dpi = 160)
  cat("3 Karten gespeichert in", FIG, "\n")
} else {
  cat("2 Karten gespeichert (kein IDW-Vergleich bei GRID_M != 100) in", FIG, "\n")
}

## ---- optional: Buch-Modell-Flaechen (nach R/07_bayes_linreg.R) ------------
blr_file <- file.path(OUT_DIR, "bayes_linreg_prediction_grid.csv")
if (file.exists(blr_file)) {
  b <- read.csv(blr_file)
  q1 <- ggplot(b, aes(X / 1000, Y / 1000, fill = rff_ppm)) +
    geom_raster() + sample_layer + coord_equal() +
    scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)") +
    labs(title = "RFF-BLR Vorhersage (approximiert GP)",
         x = "Easting (km)", y = "Northing (km)") + base_theme
  q2 <- ggplot(b, aes(X / 1000, Y / 1000, fill = rff_sd_log10)) +
    geom_raster() + sample_layer + coord_equal() +
    scale_fill_viridis_c(option = "magma", name = "SD (log10)") +
    labs(title = "RFF-BLR Unsicherheit",
         x = "Easting (km)", y = "Northing (km)") + base_theme
  q3 <- ggplot(b, aes(X / 1000, Y / 1000, fill = trend_ppm)) +
    geom_raster() + sample_layer + coord_equal() +
    scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)") +
    labs(title = "Trend-BLR Vorhersage (fast konstant)",
         x = "Easting (km)", y = "Northing (km)") + base_theme
  ggsave(file.path(FIG, "blr_rff_ppm.png"),    q1, width = 6, height = 6, dpi = 160)
  ggsave(file.path(FIG, "blr_rff_sd.png"),     q2, width = 6, height = 6, dpi = 160)
  ggsave(file.path(FIG, "blr_trend_ppm.png"),  q3, width = 6, height = 6, dpi = 160)
  cat("BLR-Karten (RFF Vorhersage/SD, Trend) gespeichert in", FIG, "\n")
}
