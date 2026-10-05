## 08_diagnostics.R -- unified figure suite driven by ONE model registry, so every
## point-prediction model (GP, GP+cov, IDW, GPBoost, GPBoost+cov) flows into every
## cross-model figure automatically. A model is included only if its output CSVs
## exist, so the suite degrades gracefully when some models have not been run.
##
## Prerequisites (per model): the grid + held-out CSVs listed in REG below, produced by
##   04_predict_grid (GP), 09_idw (IDW), 12_gpboost, 15_gp_cov, 16_gpboost_cov.
##
## Figures in output/figures/:
##   fig01_copper_overview.png        (shared: the data)
##   fig02_holdout_design.png         (shared: random + spatial-gap folds)
##   fig03_support.png                (distance to nearest + convex hull, once)
##   fig04_heldout_perf_<key>.png     (per model: scatter + error map + RMSE/fold)
##   fig05_error_by_distance.png      (ALL models overlaid, colour + shape per model)
##   fig06_surfaces_compare.png       (ALL mean surfaces, shared colour scale)
##   fig07_uncertainty_compare.png    (ALL models that yield an SD, shared scale)

source("R/01_load_data.R")
for (pkg in c("ggplot2", "patchwork", "sf", "FNN"))
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(pkg, " missing -> install.packages('", pkg, "')")
library(ggplot2); library(patchwork)

FIG  <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
XLAB <- "Easting (km; NAD83 / UTM 11N)"; YLAB <- "Northing (km)"

## ---- shared visual language ------------------------------------------------
## Categorical palette (Okabe-Ito-derived, CVD-validated) + a point shape per model
## as the required secondary channel. Colour follows the MODEL, never its rank.
PAL <- c(GP = "#0072B2", `GP+cov` = "#56B4E9", IDW = "#E69F00",
         GPBoost = "#009E73", `GPBoost+cov` = "#CC79A7", `GP cov m+k` = "#882255")
SHP <- c(GP = 16, `GP+cov` = 17, IDW = 15, GPBoost = 18, `GPBoost+cov` = 8, `GP cov m+k` = 4)
INK <- "#222222"; MUTED <- "#6b6b6b"; GRIDC <- "#e6e6e6"
base_theme <- theme_minimal(base_size = 10.5) + theme(
  plot.title      = element_text(face = "bold", size = 11, colour = INK),
  plot.subtitle   = element_text(size = 9, colour = MUTED),
  axis.title      = element_text(size = 9, colour = MUTED),
  axis.text       = element_text(colour = MUTED),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = GRIDC, linewidth = .3),
  legend.position = "bottom", legend.title = element_text(size = 9, colour = MUTED),
  plot.title.position = "plot")
map_theme <- base_theme + theme(panel.grid.major = element_blank())  # maps: no grid

loc   <- model[, c("CLUSTER_ID", "X", "Y", "cu_ppm")]
locxy <- as.matrix(loc[, c("X", "Y")])

## ---- model registry (single source of truth) ------------------------------
REG_ALL <- list(
  list(key = "GP",          grid = "gp_prediction_grid.csv",          ppm = "gp_ppm",
       sd = "gp_sd_log10",          heldout = "gp_random_heldout_predictions.csv",
       title = "GP (Matern 3/2, intercept)"),
  list(key = "GP+cov",      grid = "gp_cov_prediction_grid.csv",      ppm = "gp_cov_ppm",
       sd = "gp_cov_sd_log10",      heldout = "gp_cov_heldout_predictions.csv",
       title = "GP + terrain + Sentinel"),
  list(key = "IDW",         grid = "idw_prediction_grid.csv",         ppm = "idw_ppm",
       sd = NA,                     heldout = "idw_random_heldout_predictions.csv",
       title = "IDW (log10, 12 NN)"),
  list(key = "GPBoost",     grid = "gpboost_prediction_grid.csv",     ppm = "gpboost_ppm",
       sd = "gpboost_sd_log10",     heldout = "gpboost_heldout_predictions.csv",
       title = "GPBoost (coords + Matern GP)"),
  list(key = "GPBoost+cov", grid = "gpboost_cov_prediction_grid.csv", ppm = "gpboost_cov_ppm",
       sd = "gpboost_cov_sd_log10", heldout = "gpboost_cov_heldout_predictions.csv",
       title = "GPBoost + terrain + Sentinel"),
  list(key = "GP cov m+k", grid = "gp_kernelcov_prediction_grid.csv", ppm = "gp_kernelcov_ppm",
       sd = "gp_kernelcov_sd_log10", heldout = "gp_kernelcov_heldout_predictions.csv",
       title = "GP + cov (mean + ARD kernel)"))
## keep only models whose grid AND held-out files are present
present <- function(m) file.exists(file.path(OUT_DIR, m$grid)) &&
                       file.exists(file.path(OUT_DIR, m$heldout))
REG <- Filter(present, REG_ALL)
if (!length(REG)) stop("No model outputs found in ", OUT_DIR, " -- run the models first.")
KEYS <- vapply(REG, `[[`, "", "key")
cat("Figures will include:", paste(KEYS, collapse = ", "), "\n")

## load + annotate the grids once; compute a shared ppm colour scale
hull <- sf::st_convex_hull(sf::st_union(
  sf::st_as_sf(loc, coords = c("X", "Y"), crs = 26911)))
add_support <- function(df) {
  df$dist_m <- FNN::knnx.dist(locxy, as.matrix(df[, c("X", "Y")]), k = 1)[, 1]
  df$inside_hull <- as.integer(sf::st_intersects(
    sf::st_as_sf(df, coords = c("X", "Y"), crs = 26911, remove = FALSE),
    hull, sparse = FALSE)[, 1])
  df
}
GRID <- setNames(lapply(REG, function(m) add_support(read.csv(file.path(OUT_DIR, m$grid)))), KEYS)
ppm_lims <- range(unlist(Map(function(m, g) g[[m$ppm]], REG, GRID)), na.rm = TRUE)

## ---- fig 01: copper overview (shared) -------------------------------------
h <- ggplot(loc, aes(cu_ppm)) +
  geom_histogram(bins = 40, fill = PAL["GP"], colour = "white", linewidth = .15) +
  scale_x_log10() + labs(title = "Copper distribution",
                         subtitle = "902 eligible localities",
                         x = "Cu (ppm, log scale)", y = "Localities") + base_theme
mp <- ggplot(loc, aes(X / 1000, Y / 1000, colour = cu_ppm)) +
  geom_point(size = .8) + coord_equal() +
  scale_colour_viridis_c(trans = "log10", name = "Cu (ppm)") +
  labs(title = "Sampled localities", x = XLAB, y = YLAB) + map_theme
ec <- ggplot(loc, aes(cu_ppm)) + stat_ecdf(geom = "step", colour = PAL["GP"], linewidth = .6) +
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
    scale_colour_manual(values = c("Training" = "#9bb0d6", "Held out" = "#D55E00"), name = NULL) +
    labs(title = title, x = XLAB, y = YLAB) + map_theme
}
gap_scheme <- if ("spatial_gap" %in% splits$scheme) "spatial_gap" else "random"
ggsave(file.path(FIG, "fig02_holdout_design.png"),
       design_panel("random", 0, "Random 80/20 hold-out (repeat 0)") |
       design_panel(gap_scheme, 0, sprintf("%s hold-out (repeat 0)", gap_scheme)),
       width = 11, height = 5.5, dpi = 150)

## ---- fig 03: support of the prediction (data property, shown ONCE) ---------
support_df <- GRID[[1]]
d_panel <- ggplot(support_df, aes(X / 1000, Y / 1000, fill = dist_m)) + geom_raster() +
  coord_equal() + scale_fill_viridis_c(option = "magma", name = "Metres") +
  labs(title = "Distance to nearest locality", x = XLAB, y = YLAB) + map_theme
h_panel <- ggplot(support_df, aes(X / 1000, Y / 1000, fill = factor(inside_hull))) + geom_raster() +
  coord_equal() +
  scale_fill_manual(values = c("0" = "grey85", "1" = "grey25"),
                    name = NULL, labels = c("outside", "inside")) +
  labs(title = "Inside sample convex hull", x = XLAB, y = YLAB) + map_theme
ggsave(file.path(FIG, "fig03_support.png"), (d_panel | h_panel),
       width = 10, height = 5, dpi = 150)

## ---- fig 04: held-out performance, per model ------------------------------
perf_fig <- function(m) {
  col <- PAL[[m$key]]
  h <- read.csv(file.path(OUT_DIR, m$heldout))
  h$le <- log10(h$predicted_ppm / h$observed_ppm)          # signed log10 error
  rmse <- sqrt(mean(h$le^2)); mae <- mean(abs(h$le))
  lims <- range(c(h$observed_ppm, h$predicted_ppm))
  sc <- ggplot(h, aes(observed_ppm, predicted_ppm)) +
    geom_point(size = .5, alpha = .12, colour = col) + geom_abline(linetype = "dashed", colour = MUTED) +
    annotate("text", x = lims[1], y = lims[2], hjust = 0, vjust = 1, size = 3, colour = INK,
             label = sprintf("RMSE %.3f\nMAE  %.3f", rmse, mae)) +
    scale_x_log10(limits = lims) + scale_y_log10(limits = lims) + coord_equal() +
    labs(title = "Held-out: observed vs predicted",
         x = "Observed Cu (ppm)", y = "Held-out prediction (ppm)") + base_theme
  agg <- aggregate(le ~ CLUSTER_ID, h, mean)
  agg <- merge(agg, model[, c("CLUSTER_ID", "X", "Y")], by = "CLUSTER_ID")
  lim <- max(abs(agg$le))
  em <- ggplot(agg, aes(X / 1000, Y / 1000, colour = le)) + geom_point(size = .9) +
    coord_equal() + scale_colour_gradient2(name = "log10(pred / obs)", limits = c(-lim, lim),
      low = "#2166AC", mid = "grey92", high = "#B2182B") +
    labs(title = "Where does the model miss? (red = overprediction)", x = XLAB, y = YLAB) + map_theme
  fold <- aggregate(le ~ repeat_id, h, function(e) sqrt(mean(e^2)))
  names(fold)[2] <- "rmse_log10"
  fr <- ggplot(fold, aes(repeat_id, rmse_log10)) +
    geom_line(colour = col, linewidth = .6) + geom_point(size = 1.4, colour = col) +
    labs(title = "RMSE by fold", x = "Random split repeat", y = "RMSE (log10)") + base_theme
  (sc | em | fr) + patchwork::plot_annotation(
    title = m$title, theme = theme(plot.title = element_text(face = "bold")))
}
for (m in REG)
  ggsave(file.path(FIG, sprintf("fig04_heldout_perf_%s.png", gsub("[^A-Za-z0-9]", "", m$key))),
         perf_fig(m), width = 15, height = 5, dpi = 150)

## ---- fig 05: error by distance to nearest TRAINING locality (ALL models) --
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
labs_mid <- c(25, 75, 125, 175, 250, 400, 700)
ed <- data.frame()
for (m in REG) {
  h <- read.csv(file.path(OUT_DIR, m$heldout))
  h <- merge(h, nt, by = c("repeat_id", "CLUSTER_ID"))
  h$le  <- log10(h$predicted_ppm / h$observed_ppm)
  h$bin <- cut(h$nearest_train_m, breaks = brks, include.lowest = TRUE, labels = FALSE)
  agg <- aggregate(le ~ bin, h, function(e) sqrt(mean(e^2)))
  agg$model <- m$key; agg$dist_m <- labs_mid[agg$bin]
  ed <- rbind(ed, agg)
}
names(ed)[names(ed) == "le"] <- "rmse_log10"
ed$model <- factor(ed$model, levels = KEYS)
p_ed <- ggplot(ed, aes(dist_m, rmse_log10, colour = model, shape = model)) +
  geom_line(linewidth = .8) + geom_point(size = 2.4) +
  scale_colour_manual(values = PAL[KEYS], name = NULL) +
  scale_shape_manual(values = SHP[KEYS], name = NULL) +
  labs(title = "Held-out error vs. distance to nearest training locality",
       subtitle = "Lower is better; the gap at large distances is where covariates can help",
       x = "Distance to nearest training locality (m)", y = "RMSE (log10)") + base_theme
ggsave(file.path(FIG, "fig05_error_by_distance.png"), p_ed, width = 8.5, height = 5.2, dpi = 150)

## ---- fig 06: all mean surfaces side by side (shared scale) -----------------
surf_only <- function(m) {
  df <- GRID[[m$key]]; df$ppm <- df[[m$ppm]]
  ggplot(df, aes(X / 1000, Y / 1000, fill = ppm)) + geom_raster() +
    geom_point(data = loc, aes(X / 1000, Y / 1000), size = .1,
               colour = "white", alpha = .4, inherit.aes = FALSE) +
    coord_equal() + scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)", limits = ppm_lims) +
    labs(title = m$title, x = NULL, y = NULL) + map_theme
}
ncol6 <- min(length(REG), 3)
ggsave(file.path(FIG, "fig06_surfaces_compare.png"),
       patchwork::wrap_plots(lapply(REG, surf_only), ncol = ncol6, guides = "collect") +
         patchwork::plot_annotation(title = "Predicted copper surface by model (shared colour scale)",
           theme = theme(plot.title = element_text(face = "bold", size = 11))),
       width = 5.4 * ncol6, height = 5 * ceiling(length(REG) / ncol6), dpi = 150)

## ---- fig 07: predictive uncertainty, all models that yield an SD -----------
REG_SD <- Filter(function(m) !is.na(m$sd) &&
                   any(is.finite(GRID[[m$key]][[m$sd]])), REG)
if (length(REG_SD)) {
  sd_lims <- range(unlist(Map(function(m) GRID[[m$key]][[m$sd]], REG_SD)),
                   na.rm = TRUE, finite = TRUE)
  sd_panel <- function(m) {
    df <- GRID[[m$key]]; df$sdv <- df[[m$sd]]
    ggplot(df, aes(X / 1000, Y / 1000, fill = sdv)) + geom_raster() + coord_equal() +
      scale_fill_viridis_c(option = "magma", name = "SD (log10)", limits = sd_lims) +
      labs(title = m$title, x = NULL, y = NULL) + map_theme
  }
  ncol7 <- min(length(REG_SD), 3)
  ggsave(file.path(FIG, "fig07_uncertainty_compare.png"),
         patchwork::wrap_plots(lapply(REG_SD, sd_panel), ncol = ncol7, guides = "collect") +
           patchwork::plot_annotation(
             title = "Predictive uncertainty by model (the value over IDW, which yields no SD)",
             theme = theme(plot.title = element_text(face = "bold", size = 11))),
         width = 5.4 * ncol7, height = 5 * ceiling(length(REG_SD) / ncol7), dpi = 150)
}

cat("Unified figure suite saved in", FIG, " (models:", paste(KEYS, collapse = ", "), ")\n")
