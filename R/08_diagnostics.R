## 08_diagnostics.R -- unified demo-style figure suite for ALL THREE models:
## GP (Matern 3/2), RFF-BLR (weight-space GP), and IDW. Mirrors the demo's
## copper figures (01 overview, 03 hold-out design, 04 held-out performance,
## 05 prediction+support, 06 error by distance) and adds a shared surface
## comparison plus the GP/RFF predictive-uncertainty maps (which IDW cannot give).
##
## Prerequisites (run first): R/03_cv_evaluate.R, R/04_predict_grid.R,
## R/07_bayes_linreg.R, R/09_idw.R  (grids + held-out predictions per model).
##
## Figures in output/figures/:
##   fig01_copper_overview.png                    (shared: the data)
##   fig02_holdout_design.png                     (shared: random + spatial-gap folds)
##   fig03_surface_support_{GP,RFF,IDW}.png        (per model: surface + support)
##   fig04_heldout_perf_{GP,RFF,IDW}.png           (per model: scatter + error map + RMSE/fold)
##   fig05_error_by_distance.png                  (all three models overlaid)
##   fig06_surfaces_compare.png                   (GP | RFF | IDW, shared colour scale)
##   fig07_uncertainty_GP_RFF.png                 (predictive SD; IDW has none by design)

source("R/01_load_data.R")
for (pkg in c("ggplot2", "patchwork", "sf", "FNN"))
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(pkg, " missing -> install.packages('", pkg, "')")
library(ggplot2); library(patchwork)

FIG  <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
XLAB <- "Easting (km; NAD83 / UTM 11N)"; YLAB <- "Northing (km)"
base_theme <- theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 10))
loc   <- model[, c("CLUSTER_ID", "X", "Y", "cu_ppm")]
locxy <- as.matrix(loc[, c("X", "Y")])

## ---- support columns (distance to nearest locality + convex-hull flag) -----
hull <- sf::st_convex_hull(sf::st_union(
  sf::st_as_sf(loc, coords = c("X", "Y"), crs = 26911)))
add_support <- function(df) {
  df$dist_m <- FNN::knnx.dist(locxy, as.matrix(df[, c("X", "Y")]), k = 1)[, 1]
  df$inside_hull <- as.integer(sf::st_intersects(
    sf::st_as_sf(df, coords = c("X", "Y"), crs = 26911, remove = FALSE),
    hull, sparse = FALSE)[, 1])
  df
}

## ---- grids + per-model registry -------------------------------------------
gp  <- add_support(read.csv(file.path(OUT_DIR, "gp_prediction_grid.csv")))
blr <- add_support(read.csv(file.path(OUT_DIR, "bayes_linreg_prediction_grid.csv")))
idw <- add_support(read.csv(file.path(OUT_DIR, "idw_prediction_grid.csv")))

MODELS <- list(
  GP  = list(grid = gp,  ppm = "gp_ppm",  sd = "gp_sd_log10",
             heldout = "gp_random_heldout_predictions.csv",  title = "GP (Matern 3/2, intercept)"),
  RFF = list(grid = blr, ppm = "rff_ppm", sd = "rff_sd_log10",
             heldout = "rff_random_heldout_predictions.csv", title = "RFF-BLR (M=1000)"),
  IDW = list(grid = idw, ppm = "idw_ppm", sd = NA,
             heldout = "idw_random_heldout_predictions.csv", title = "IDW (log10, 12 NN)"))

## shared ppm colour limits so the three surfaces are directly comparable
ppm_lims <- range(unlist(lapply(MODELS, function(m) m$grid[[m$ppm]])), na.rm = TRUE)

## ---- fig 01: copper overview (shared) -------------------------------------
h <- ggplot(loc, aes(cu_ppm)) +
  geom_histogram(bins = 40, fill = "#4575b4", colour = "white", linewidth = .15) +
  scale_x_log10() + labs(title = "Copper distribution (902 eligible localities)",
                         x = "Cu (ppm, log scale)", y = "Localities") + base_theme
mp <- ggplot(loc, aes(X / 1000, Y / 1000, colour = cu_ppm)) +
  geom_point(size = .8) + coord_equal() +
  scale_colour_viridis_c(trans = "log10", name = "Cu (ppm)") +
  labs(title = "Sampled localities", x = XLAB, y = YLAB) + base_theme
ec <- ggplot(loc, aes(cu_ppm)) + stat_ecdf(geom = "step", colour = "#4575b4") +
  scale_x_log10() + labs(title = "Empirical CDF", x = "Cu (ppm, log scale)",
                         y = "Fraction <= x") + base_theme
ggsave(file.path(FIG, "fig01_copper_overview.png"), (h | mp | ec),
       width = 15, height = 5, dpi = 150)

## ---- fig 02: hold-out design (shared) -------------------------------------
design_panel <- function(scheme, rep, title) {
  ids <- splits$CLUSTER_ID[splits$scheme == scheme & splits$rep_id == rep & splits$role == "test"]
  d <- model; d$Role <- ifelse(d$CLUSTER_ID %in% ids, "Held out", "Training")
  ggplot(d, aes(X / 1000, Y / 1000, colour = Role)) +
    geom_point(size = .5) + coord_equal() +
    scale_colour_manual(values = c("Training" = "#8da0cb", "Held out" = "#d95f02"), name = NULL) +
    labs(title = title, x = XLAB, y = YLAB) + base_theme
}
gap_scheme <- if ("spatial_gap" %in% splits$scheme) "spatial_gap" else "random"
ggsave(file.path(FIG, "fig02_holdout_design.png"),
       design_panel("random", 0, "Random 80/20 hold-out (repeat 0)") |
       design_panel(gap_scheme, 0, sprintf("%s hold-out (repeat 0)", gap_scheme)),
       width = 11, height = 5.5, dpi = 150)

## ---- fig 03: surface + support, per model ---------------------------------
surface_support <- function(m, key) {
  df <- m$grid; df$ppm <- df[[m$ppm]]
  s <- ggplot(df, aes(X / 1000, Y / 1000)) +
    geom_raster(aes(fill = ppm)) +
    geom_point(data = loc, aes(X / 1000, Y / 1000), size = .12,
               colour = "black", alpha = .35, inherit.aes = FALSE) +
    coord_equal() + scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)", limits = ppm_lims) +
    labs(title = sprintf("%s: prediction surface", key), x = XLAB, y = YLAB) + base_theme
  d <- ggplot(df, aes(X / 1000, Y / 1000, fill = dist_m)) + geom_raster() +
    coord_equal() + scale_fill_viridis_c(option = "magma", name = "Metres") +
    labs(title = "Distance to nearest locality", x = XLAB, y = YLAB) + base_theme
  hh <- ggplot(df, aes(X / 1000, Y / 1000, fill = factor(inside_hull))) + geom_raster() +
    coord_equal() +
    scale_fill_manual(values = c("0" = "grey85", "1" = "grey25"),
                      name = NULL, labels = c("outside", "inside")) +
    labs(title = "Inside sample convex hull", x = XLAB, y = YLAB) + base_theme
  (s | d | hh) + patchwork::plot_annotation(
    title = m$title, theme = theme(plot.title = element_text(face = "bold")))
}
for (key in names(MODELS))
  ggsave(file.path(FIG, sprintf("fig03_surface_support_%s.png", key)),
         surface_support(MODELS[[key]], key), width = 15, height = 5, dpi = 150)

## ---- fig 04: held-out performance, per model ------------------------------
perf_fig <- function(m) {
  h <- read.csv(file.path(OUT_DIR, m$heldout))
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
    title = m$title, theme = theme(plot.title = element_text(face = "bold")))
}
for (key in names(MODELS))
  ggsave(file.path(FIG, sprintf("fig04_heldout_perf_%s.png", key)),
         perf_fig(MODELS[[key]]), width = 15, height = 5, dpi = 150)

## ---- fig 05: error by distance to nearest TRAINING locality (all models) --
## reconstruct the per-fold nearest-training distance for every held-out event
rs <- splits[splits$scheme == "random", ]
nt <- data.frame()
for (r in sort(unique(rs$rep_id))) {
  idt <- rs$CLUSTER_ID[rs$rep_id == r & rs$role == "test"]
  it  <- model$CLUSTER_ID %in% idt
  te  <- model[it, ]; tr <- model[!it, ]
  d   <- FNN::knnx.dist(as.matrix(tr[, c("X", "Y")]), as.matrix(te[, c("X", "Y")]), k = 1)[, 1]
  nt  <- rbind(nt, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID, nearest_train_m = d))
}
brks <- c(0, 50, 100, 150, 200, 300, 500, Inf)
labs_mid <- c(25, 75, 125, 175, 250, 400, 700)                 # bin representatives (m)
ed <- data.frame()
for (key in names(MODELS)) {
  h <- read.csv(file.path(OUT_DIR, MODELS[[key]]$heldout))
  h <- merge(h, nt, by = c("repeat_id", "CLUSTER_ID"))
  h$le  <- log10(h$predicted_ppm / h$observed_ppm)
  h$bin <- cut(h$nearest_train_m, breaks = brks, include.lowest = TRUE, labels = FALSE)
  agg <- aggregate(le ~ bin, h, function(e) sqrt(mean(e^2)))
  agg$model <- key; agg$dist_m <- labs_mid[agg$bin]
  ed <- rbind(ed, agg)
}
names(ed)[names(ed) == "le"] <- "rmse_log10"
p_ed <- ggplot(ed, aes(dist_m, rmse_log10, colour = model)) +
  geom_line(linewidth = .7) + geom_point(size = 1.6) +
  scale_colour_manual(values = c(GP = "#1b9e77", RFF = "#7570b3", IDW = "#d95f02"), name = NULL) +
  labs(title = "Held-out error vs. distance to nearest training locality",
       x = "Distance to nearest training locality (m)", y = "RMSE (log10)") + base_theme
ggsave(file.path(FIG, "fig05_error_by_distance.png"), p_ed, width = 8, height = 5, dpi = 150)

## ---- fig 06: the three surfaces side by side (shared scale) ----------------
surf_only <- function(m, key) {
  df <- m$grid; df$ppm <- df[[m$ppm]]
  ggplot(df, aes(X / 1000, Y / 1000, fill = ppm)) + geom_raster() +
    geom_point(data = loc, aes(X / 1000, Y / 1000), size = .1,
               colour = "white", alpha = .4, inherit.aes = FALSE) +
    coord_equal() + scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)", limits = ppm_lims) +
    labs(title = m$title, x = XLAB, y = YLAB) + base_theme
}
ggsave(file.path(FIG, "fig06_surfaces_compare.png"),
       (surf_only(MODELS$GP, "GP") | surf_only(MODELS$RFF, "RFF") | surf_only(MODELS$IDW, "IDW")) +
         patchwork::plot_layout(guides = "collect"),
       width = 15, height = 5.2, dpi = 150)

## ---- fig 07: predictive uncertainty, GP vs RFF (IDW has none) --------------
sd_lims <- range(c(gp$gp_sd_log10, blr$rff_sd_log10), na.rm = TRUE)
u_gp <- ggplot(gp, aes(X / 1000, Y / 1000, fill = gp_sd_log10)) + geom_raster() +
  coord_equal() + scale_fill_viridis_c(option = "magma", name = "SD (log10)", limits = sd_lims) +
  labs(title = "GP predictive uncertainty", x = XLAB, y = YLAB) + base_theme
u_rff <- ggplot(blr, aes(X / 1000, Y / 1000, fill = rff_sd_log10)) + geom_raster() +
  coord_equal() + scale_fill_viridis_c(option = "magma", name = "SD (log10)", limits = sd_lims) +
  labs(title = "RFF-BLR predictive uncertainty", x = XLAB, y = YLAB) + base_theme
ggsave(file.path(FIG, "fig07_uncertainty_GP_RFF.png"),
       (u_gp | u_rff) + patchwork::plot_layout(guides = "collect") +
         patchwork::plot_annotation(
           title = "Calibrated uncertainty -- the GP/RFF value over IDW (IDW yields no SD)",
           theme = theme(plot.title = element_text(face = "bold", size = 10))),
       width = 11, height = 5.2, dpi = 150)

cat("Unified figure suite (GP, RFF, IDW) saved in", FIG, "\n")
