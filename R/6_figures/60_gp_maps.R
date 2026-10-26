## 60_gp_maps.R -- maps from the GP prediction surface (AFTER R/1_mean/13_gp_grid.R).
## PNGs in output/<TARGET>/figures/: GP prediction (ppm), GP uncertainty (SD), GP-IDW difference.

source("R/0_data/00_setup.R")
if (!requireNamespace("ggplot2", quietly = TRUE))
  stop("ggplot2 missing -> install.packages('ggplot2')")
library(ggplot2)

grid_file <- out_file("gp_prediction_grid.csv")
if (!file.exists(grid_file)) stop("Run R/1_mean/13_gp_grid.R first.")
g   <- read.csv(grid_file)
pts <- read.csv(file.path(TPROC_DIR, "model.csv"))

FIG <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
g$log10_diff <- g$gp_log10 - log10(g$idw_ppm)      # GP - IDW on the log10 scale

XLAB <- "Easting (km; NAD83 / UTM 11N)"; YLAB <- "Northing (km)"
base_theme <- theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), plot.title = element_text(face = "bold"))
sample_layer <- geom_point(data = pts, aes(X / 1000, Y / 1000), inherit.aes = FALSE,
                           size = 0.25, colour = "white", alpha = 0.5)

## 1) GP prediction (ppm, log colour scale)
p1 <- ggplot(g, aes(X / 1000, Y / 1000, fill = gp_ppm)) +
  geom_raster() + sample_layer + coord_equal() +
  scale_fill_viridis_c(trans = "log10", name = tlab("Cu (ppm)")) +
  labs(title = sprintf("GP prediction (intercept, Matern %s)", NU_LAB), x = XLAB, y = YLAB) + base_theme

## 2) GP uncertainty (predictive SD, log10) -- what IDW cannot provide
p2 <- ggplot(g, aes(X / 1000, Y / 1000, fill = gp_sd_log10)) +
  geom_raster() + sample_layer + coord_equal() +
  scale_fill_viridis_c(option = "magma", name = "SD (log10)") +
  labs(title = "GP predictive uncertainty", x = XLAB, y = YLAB) + base_theme

ggsave(fig_file("gp_prediction_ppm.png"), p1, width = 6, height = 6, dpi = 160)
ggsave(fig_file("gp_uncertainty_sd.png"), p2, width = 6, height = 6, dpi = 160)

## 3) GP - IDW (log10 difference) -- only if an IDW comparison exists (GRID_M = 100)
if (any(is.finite(g$log10_diff))) {
  lim <- max(abs(g$log10_diff), na.rm = TRUE)
  p3 <- ggplot(g, aes(X / 1000, Y / 1000, fill = log10_diff)) +
    geom_raster() + coord_equal() +
    scale_fill_gradient2(name = "GP - IDW\n(log10)", limits = c(-lim, lim)) +
    labs(title = "Difference GP - IDW", x = XLAB, y = YLAB) + base_theme
  ggsave(fig_file("gp_minus_idw.png"), p3, width = 6, height = 6, dpi = 160)
  cat("3 maps saved in", FIG, "\n")
} else {
  cat("2 maps saved (no IDW comparison at GRID_M != 100) in", FIG, "\n")
}

