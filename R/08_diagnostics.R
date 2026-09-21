## 08_diagnostics.R -- demo-style diagnostic figures for the GP AND the RFF-BLR model.
## Prerequisite: R/04_predict_grid.R, R/03_cv_evaluate.R and R/07_bayes_linreg.R
## have run (they provide the grids + held-out predictions).
## Produces in output/figures/:
##   08_surface_support_{GP,RFF}.png   -- surface + distance + convex hull
##   08_holdout_design.png             -- random and spatial-gap splits (shared)
##   08_heldout_perf_{GP,RFF}.png      -- scatter, error map, RMSE by fold

source("R/01_load_data.R")
for (pkg in c("ggplot2", "patchwork", "sf", "FNN"))
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(pkg, " missing -> install.packages('", pkg, "')")
library(ggplot2); library(patchwork)

FIG <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
XLAB <- "Easting (km; NAD83 / UTM 11N)"; YLAB <- "Northing (km)"
base_theme <- theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 10))
loc   <- model[, c("CLUSTER_ID", "X", "Y", "cu_ppm")]
locxy <- as.matrix(loc[, c("X", "Y")])

gp  <- read.csv(file.path(OUT_DIR, "gp_prediction_grid.csv"))
blr <- read.csv(file.path(OUT_DIR, "bayes_linreg_prediction_grid.csv"))

## ---------- support: distance to nearest locality + convex hull -----------
gridxy <- as.matrix(gp[, c("X", "Y")])
gp$dist_m <- FNN::knnx.dist(locxy, gridxy, k = 1)[, 1]
hull <- sf::st_convex_hull(sf::st_union(
  sf::st_as_sf(loc, coords = c("X", "Y"), crs = 26911)))
gp$inside_hull <- as.integer(sf::st_intersects(
  sf::st_as_sf(gp, coords = c("X", "Y"), crs = 26911, remove = FALSE),
  hull, sparse = FALSE)[, 1])

## ---------- figure 1: prediction surface + support (per model) ------------
surface_fig <- function(df, ppm, title) {
  df$ppm <- ppm
  s <- ggplot(df, aes(X / 1000, Y / 1000)) +
    geom_raster(aes(fill = ppm)) +
    geom_point(data = loc, aes(X / 1000, Y / 1000), size = .12,
               colour = "black", alpha = .35, inherit.aes = FALSE) +
    coord_equal() + scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)") +
    labs(title = title, x = XLAB, y = YLAB) + base_theme
  d <- ggplot(gp, aes(X / 1000, Y / 1000, fill = dist_m)) + geom_raster() +
    coord_equal() + scale_fill_viridis_c(option = "magma", name = "Metres") +
    labs(title = "Distance to nearest eligible locality", x = XLAB, y = YLAB) + base_theme
  h <- ggplot(gp, aes(X / 1000, Y / 1000, fill = factor(inside_hull))) + geom_raster() +
    coord_equal() +
    scale_fill_manual(values = c("0" = "grey85", "1" = "grey25"),
                      name = NULL, labels = c("outside", "inside")) +
    labs(title = "Inside sample convex hull", x = XLAB, y = YLAB) + base_theme
  s | d | h
}
ggsave(file.path(FIG, "08_surface_support_GP.png"),
       surface_fig(gp,  gp$gp_ppm,   "Full-data GP surface"),      width = 15, height = 5, dpi = 150)
ggsave(file.path(FIG, "08_surface_support_RFF.png"),
       surface_fig(blr, blr$rff_ppm, "Full-data RFF-BLR surface"), width = 15, height = 5, dpi = 150)

## ---------- figure 2: hold-out design (shared) ----------------------------
design_panel <- function(scheme, rep, title) {
  ids <- splits$CLUSTER_ID[splits$scheme == scheme & splits$rep_id == rep & splits$role == "test"]
  d <- model; d$Role <- ifelse(d$CLUSTER_ID %in% ids, "Held out", "Training")
  ggplot(d, aes(X / 1000, Y / 1000, colour = Role)) +
    geom_point(size = .5) + coord_equal() +
    scale_colour_manual(values = c("Training" = "#8da0cb", "Held out" = "#d95f02"), name = NULL) +
    labs(title = title, x = XLAB, y = YLAB) + base_theme
}
ggsave(file.path(FIG, "08_holdout_design.png"),
       design_panel("random", 0, "Random 80/20 hold-out (repeat 0)") |
       design_panel("spatial_gap", 0, "Spatial gap hold-out (repeat 0)"),
       width = 11, height = 5.5, dpi = 150)

## ---------- figure 3: held-out performance (per model) --------------------
perf_fig <- function(pred_file, title) {
  h <- read.csv(file.path(OUT_DIR, pred_file))
  h$le <- log10(h$predicted_ppm / h$observed_ppm)          # signed log10 error
  lims <- range(c(h$observed_ppm, h$predicted_ppm))
  sc <- ggplot(h, aes(observed_ppm, predicted_ppm)) +
    geom_point(size = .4, alpha = .12) + geom_abline(linetype = "dashed") +
    scale_x_log10(limits = lims) + scale_y_log10(limits = lims) + coord_equal() +
    labs(title = "Held-out: observed vs predicted",
         x = "Observed Cu (ppm)", y = "Held-out prediction (ppm)") + base_theme
  agg <- aggregate(le ~ CLUSTER_ID, h, mean)
  agg <- merge(agg, model[, c("CLUSTER_ID", "X", "Y")], by = "CLUSTER_ID")
  lim <- max(abs(agg$le))
  em <- ggplot(agg, aes(X / 1000, Y / 1000, colour = le)) + geom_point(size = .9) +
    coord_equal() + scale_colour_gradient2(name = "log10(pred / obs)", limits = c(-lim, lim)) +
    labs(title = "Where does the model miss? (red = overprediction)", x = XLAB, y = YLAB) + base_theme
  fold <- aggregate(le ~ repeat_id, h, function(e) sqrt(mean(e^2)))
  names(fold)[2] <- "rmse_log10"
  fr <- ggplot(fold, aes(repeat_id, rmse_log10)) + geom_line() + geom_point(size = 1) +
    labs(title = "RMSE by fold", x = "Random split repeat", y = "RMSE (log10)") + base_theme
  (sc | em | fr) + patchwork::plot_annotation(
    title = title, theme = theme(plot.title = element_text(face = "bold")))
}
ggsave(file.path(FIG, "08_heldout_perf_GP.png"),
       perf_fig("gp_random_heldout_predictions.csv", "GP (Matern, intercept)"),
       width = 15, height = 5, dpi = 150)
ggsave(file.path(FIG, "08_heldout_perf_RFF.png"),
       perf_fig("rff_random_heldout_predictions.csv", "RFF-BLR (M=1000)"),
       width = 15, height = 5, dpi = 150)

cat("Diagnostic figures saved in", FIG, "\n")
