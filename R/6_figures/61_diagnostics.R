## 61_diagnostics.R -- the complete figure suite. Reads only the CSVs in output/<TARGET>/results/,
## so it runs after all model stages (1-5). Three parts:
##   PART A: a model registry drives the cross-model figures. EVERY comparison figure is
##           produced once per DATA GROUP -- location-only (coordinates) vs covariate
##           (terrain + Sentinel) -- so a figure NEVER compares models trained on different
##           data. Included only if the output CSVs exist (degrades gracefully).
##   PART B: per-model diagnostics for the Matern-shape GP, the GPBoost models and the
##           quantile models, plus the pooled RMSE / MAE / pinball comparison bars (per group).
##
## Figures in output/<TARGET>/figures/<stage>/ (see FIG_GROUPS in 00_setup.R)
## ( _loconly = coords only, _cov = terrain + Sentinel ):
##   fig01_overview.png        fig02_holdout_design.png      fig03_support.png
##   fig04_heldout_perf_<key>.png     fig05_error_by_distance_{loconly,cov}.png
##   fig06_surfaces_{loconly,cov}.png fig07_uncertainty_{loconly,cov}.png
##   fig10_maternshape_perf.png
##   fig11_quantile_surfaces[_cov].png   fig11_quantile_se[_cov].png  fig11_quantile_calibration[_cov].png
##   fig11_quantile_surfaces_ald_vs_gauss.png (ALD vs Gauss quantile maps, shared scales)
##   fig12_gpboost_perf[_cov].png        fig12_gpboost_surface[_cov].png
##   fig12_gpboost_importance[_cov].png  (mean |SHAP|, GP b(s) as its own bar)
##   fig12_gpboost_shap_dependence[_cov].png (SHAP dependence of the top features)
##   fig12_gpboost_{perf,surface,importance,shap_dependence}_covall.png  the same four for GPBoost + cov (all)
##   fig12_gpboost_shap_dependence_all_covall.png (and ..._all_cov.png in an all-covariates run): SHAP dependence
##     of EVERY covariate of the all-covariates model, most important first; unused covariates are flat at 0
##   figures/1_mean/shap_dependence_covall/<covariate>.png (..._cov/ in an all-covariates run): the same, one PNG
##     per covariate, with _index.csv (rank and mean |SHAP| of every covariate)
##       (trees on every covariate, 18 with FEATURES = "all"), only if that model was run: its SHAP figures show
##       the single covariates by name; the default + cov model only sees 3 covariate PCs
##   fig_models_{loconly,cov}_rmse.png   fig_models_{loconly,cov}_mae.png
##   fig_quantile_scorecard_{loconly,cov}.png  (pinball per tau + calibration + width + crossing)
##   PART C (results of 30 + the quantile part of 40; skipped if those have not run):
##   fig_elements_folds.png  fig_elements_error_by_level.png  fig_elements_relationships.png
##   fig_elements_shap_dependence.png (SHAP dependence, GPBoost + elements)
##   fig_elements_quantile_scorecard.png (quantile scorecard for the elements models)
##   fig_kmeans_cv_quantile_shift.png

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")     # cov_desc(): covariate labels of the SHAP figures
for (pkg in c("ggplot2", "patchwork", "sf", "FNN"))
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(pkg, " missing -> install.packages('", pkg, "')")
library(ggplot2); library(patchwork)

FIG  <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
XLAB <- "Easting (km; NAD83 / UTM 11N)"; YLAB <- "Northing (km)"
have <- function(f) file.exists(out_file(f))

## ---- shared visual language ------------------------------------------------
## Categorical palette (Okabe-Ito-derived, CVD-validated) + a point shape per model as the
## required secondary channel. Colour follows the MODEL, never its rank.
PAL <- c(GP = "#0072B2", `GP+cov` = "#56B4E9", IDW = "#E69F00",
         GPBoost = "#009E73", `GPBoost+cov` = "#CC79A7", `GP cov m+k` = "#882255",
         ## baselines without a prediction grid (fig05 only); the + cov twin keeps the colour
         Linear = "#882255", Boosting = "#999933", RF = "#6F4E9C", `RF+GP` = "#D55E00",
         `Linear+cov` = "#882255", `Boosting+cov` = "#999933", `RF+cov` = "#6F4E9C", `RF+GP+cov` = "#D55E00")
SHP <- c(GP = 16, `GP+cov` = 17, IDW = 15, GPBoost = 18, `GPBoost+cov` = 8, `GP cov m+k` = 4,
         Linear = 3, Boosting = 7, RF = 10, `RF+GP` = 13,
         `Linear+cov` = 3, `Boosting+cov` = 7, `RF+cov` = 10, `RF+GP+cov` = 13)
INK <- "#222222"; MUTED <- "#6b6b6b"; GRIDC <- "#e6e6e6"
ACCENT <- "#0072B2"; BEST <- "#009E73"; MUTEDBAR <- "#bcd0e8"   # bar highlight / rest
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

## ---- Matern shape source per model (fixed nu vs estimated nu) ---------------
## Defaults reflect the pipeline config; each model script upserts what it ACTUALLY used into
## output/model_shape_sources.csv (via gp_helpers::record_shape), so a flipped GP_COV /
## SHAPE_SOURCE toggle shows up truthfully here. The figures are labelled from this table.
shp_tbl <- data.frame(
  key = c("gp32","gpest","gpcov","gpboost","gpboostcov","gpkernelcov","idw",
          "qgp","qgpcov","qgpboost","qgpboostcov"),
  shape_source = c("fixed","estimated","fixed","fixed","fixed","fixed","none",
                   "fixed","fixed","fixed","fixed"),
  nu = c(MATERN_SHAPE, NA, MATERN_SHAPE, MATERN_SHAPE, MATERN_SHAPE, MATERN_SHAPE, NA,
         MATERN_SHAPE, MATERN_SHAPE, MATERN_SHAPE, MATERN_SHAPE), stringsAsFactors = FALSE)
.scf <- out_file("model_shape_sources.csv")
if (file.exists(.scf)) {
  .sc <- tryCatch(read.csv(.scf, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(.sc) && all(c("key","shape_source","nu") %in% names(.sc)))
    for (i in seq_len(nrow(.sc))) {
      j <- which(shp_tbl$key == .sc$key[i])
      if (length(j)) { shp_tbl$shape_source[j] <- .sc$shape_source[i]; shp_tbl$nu[j] <- .sc$nu[i] }
      else shp_tbl <- rbind(shp_tbl, .sc[i, c("key","shape_source","nu")])
    }
}
## map the figure's model identifiers -> a shape key
reg_shapekey <- c(GP="gp32", `GP+cov`="gpcov", IDW="idw", GPBoost="gpboost",
                  `GPBoost+cov`="gpboostcov", `GP cov m+k`="gpkernelcov")
bar_shapekey <- setNames(c("gp32", "gpest", "gpcov"), c(sprintf("GP (Matern %s)", NU_LAB), "GP (est. shape)", sprintf("GP + cov (Matern %s)", NU_LAB)))
bar_shapekey <- c(bar_shapekey,
                  "GPBoost"="gpboost", "GPBoost + cov"="gpboostcov", "GP + cov (est. shape)"="gpcovest",
                  "GP (cov mean+kernel)"="gpkernelcov", "IDW"="idw",
                  "Linear (coords, no GP)"="idw", "Linear + cov (no GP)"="idw",   # idw key = "no GP"
                  "Boosting (coords, no GP)"="idw", "Boosting + cov (no GP)"="idw",
                  "RF (coords, no GP)"="idw", "RF + cov (no GP)"="idw",
                  "RF + GP (coords)"="gp32", "RF + GP + cov"="gp32")              # residual GP: fixed nu
shp_row <- function(key) { r <- shp_tbl[shp_tbl$key == key, ]; if (nrow(r)) r[1, ] else NULL }
shp_cat <- function(key) {                                   # legend category
  r <- shp_row(key); if (is.null(r)) return("fixed nu")
  switch(r$shape_source, fixed = "fixed nu", estimated = "estimated nu", none = "no GP", "fixed nu") }
shp_suffix <- function(key) {                                # title / label suffix
  r <- shp_row(key); if (is.null(r)) return("")
  nu <- suppressWarnings(as.numeric(r$nu))
  switch(r$shape_source,
    none      = "  (no GP kernel)",
    estimated = if (is.finite(nu)) sprintf("  (nu~%.1f, estimated)", nu) else "  (nu estimated)",
    sprintf("  (nu=%.1f, fixed)", if (is.finite(nu)) nu else MATERN_SHAPE)) }
SHP_FILL <- c(`fixed nu` = "#0072B2", `estimated nu` = "#E69F00", `no GP` = "#BBBBBB")

loc   <- model[, c("CLUSTER_ID", "X", "Y", "y_ppm")]
locxy <- as.matrix(loc[, c("X", "Y")])

## ===========================================================================
## PART A -- model registry + cross-model figures (fig01-07)
## ===========================================================================
REG_ALL <- list(
  list(key = "GP",          grid = "gp_prediction_grid.csv",          ppm = "gp_ppm",
       sd = "gp_sd_log10",          heldout = "gp_random_heldout_predictions.csv",
       title = sprintf("GP (Matern %s, intercept)", NU_LAB)),
  list(key = "GP+cov",      grid = "gp_cov_prediction_grid.csv",      ppm = "gp_cov_ppm",
       sd = "gp_cov_sd_log10",      heldout = "gp_cov_heldout_predictions.csv",
       title = paste0("GP + terrain + ", SPEC_LABEL)),
  list(key = "IDW",         grid = "idw_prediction_grid.csv",         ppm = "idw_ppm",
       sd = NA,                     heldout = "idw_random_heldout_predictions.csv",
       title = "IDW (log10, 12 NN)"),
  list(key = "GPBoost",     grid = "gpboost_prediction_grid.csv",     ppm = "gpboost_ppm",
       sd = "gpboost_sd_log10",     heldout = "gpboost_heldout_predictions.csv",
       title = "GPBoost (coords + Matern GP)"),
  list(key = "GPBoost+cov", grid = "gpboost_cov_prediction_grid.csv", ppm = "gpboost_cov_ppm",
       sd = "gpboost_cov_sd_log10", heldout = "gpboost_cov_heldout_predictions.csv",
       title = paste0("GPBoost + terrain + ", SPEC_LABEL)),
  list(key = "GP cov m+k", grid = "gp_kernelcov_prediction_grid.csv", ppm = "gp_kernelcov_ppm",
       sd = "gp_kernelcov_sd_log10", heldout = "gp_kernelcov_heldout_predictions.csv",
       title = "GP + cov (mean + ARD kernel)"))
if (!RUN_ARD) REG_ALL <- Filter(function(m) m$key != "GP cov m+k", REG_ALL)   # ARD only if RUN_ARD
present <- function(m) file.exists(out_file(m$grid)) &&
                       file.exists(out_file(m$heldout))
REG <- Filter(present, REG_ALL)
if (!length(REG)) stop("No model outputs found in ", OUT_DIR, " -- run the models first.")
KEYS <- vapply(REG, `[[`, "", "key")
cat("Cross-model figures will include:", paste(KEYS, collapse = ", "), "\n")

## Models split by INPUT DATA, so a comparison figure never mixes the two: location-only
## models (coordinates only) vs covariate models (terrain + Sentinel). Each cross-model
## figure below is produced once per group -> never compares different-data models.
LOC_KEYS <- c("GP", "IDW", "GPBoost")                       # coordinates only
REG_LOC  <- Filter(function(m) m$key %in% LOC_KEYS, REG)
REG_COV  <- Filter(function(m) !(m$key %in% LOC_KEYS), REG)  # terrain + Sentinel

hull <- sf::st_convex_hull(sf::st_union(
  sf::st_as_sf(loc, coords = c("X", "Y"), crs = 26911)))
add_support <- function(df) {
  df$dist_m <- FNN::knnx.dist(locxy, as.matrix(df[, c("X", "Y")]), k = 1)[, 1]
  df$inside_hull <- as.integer(sf::st_intersects(
    sf::st_as_sf(df, coords = c("X", "Y"), crs = 26911, remove = FALSE),
    hull, sparse = FALSE)[, 1])
  df
}
GRID <- setNames(lapply(REG, function(m) add_support(read.csv(out_file(m$grid)))), KEYS)
ppm_lims <- range(unlist(Map(function(m, g) g[[m$ppm]], REG, GRID)), na.rm = TRUE)

## ---- fig 01: copper overview (shared) -------------------------------------
h <- ggplot(loc, aes(y_ppm)) +
  geom_histogram(bins = 40, fill = PAL["GP"], colour = "white", linewidth = .15) +
  scale_x_log10() + labs(title = tlab("Copper distribution"), subtitle = sprintf("%d eligible localities", nrow(model)),
                         x = tlab("Cu (ppm, log scale)"), y = "Localities") + base_theme
mp <- ggplot(loc, aes(X / 1000, Y / 1000, colour = y_ppm)) +
  geom_point(size = .8) + coord_equal() +
  scale_colour_viridis_c(trans = "log10", name = tlab("Cu (ppm)")) +
  labs(title = "Sampled localities", x = XLAB, y = YLAB) + map_theme
ec <- ggplot(loc, aes(y_ppm)) + stat_ecdf(geom = "step", colour = PAL["GP"], linewidth = .6) +
  scale_x_log10() + labs(title = "Empirical CDF", x = tlab("Cu (ppm, log scale)"),
                         y = "Fraction <= x") + base_theme
ggsave(fig_file("fig01_overview.png"), (h | mp | ec), width = 15, height = 5, dpi = 150)

## ---- fig 02: hold-out design (shared) -------------------------------------
design_panel <- function(scheme, rep, title) {
  ids <- splits$CLUSTER_ID[splits$scheme == scheme & splits$rep_id == rep & splits$role == "test"]
  d <- model; d$Role <- ifelse(d$CLUSTER_ID %in% ids, "Held out", "Training")
  ggplot(d, aes(X / 1000, Y / 1000, colour = Role)) +
    geom_point(size = .5) + coord_equal() +
    scale_colour_manual(values = c("Training" = "#9bb0d6", "Held out" = "#D55E00"), name = NULL) +
    labs(title = title, x = XLAB, y = YLAB) + map_theme
}
ggsave(fig_file("fig02_holdout_design.png"),
       design_panel("random", 0, "Random 10-fold CV (fold 1)") |
       design_panel("kmeans", 0, "k-means 10-fold CV (fold 1: one cluster)"),
       width = 11, height = 5.5, dpi = 150)

## ---- fig 03: support of the prediction (data property, shown ONCE) ---------
support_df <- GRID[[1]]
d_panel <- ggplot(support_df, aes(X / 1000, Y / 1000, fill = dist_m)) + geom_raster() +
  coord_equal() + scale_fill_viridis_c(option = "magma", name = "Metres") +
  labs(title = "Distance to nearest locality", x = XLAB, y = YLAB) + map_theme
h_panel <- ggplot(support_df, aes(X / 1000, Y / 1000, fill = factor(inside_hull))) + geom_raster() +
  coord_equal() + scale_fill_manual(values = c("0" = "grey85", "1" = "grey25"),
                    name = NULL, labels = c("outside", "inside")) +
  labs(title = "Inside sample convex hull", x = XLAB, y = YLAB) + map_theme
ggsave(fig_file("fig03_support.png"), (d_panel | h_panel), width = 10, height = 5, dpi = 150)

## ---- fig 04: held-out performance, per registry model ---------------------
perf_fig <- function(m) {
  col <- PAL[[m$key]]
  h <- read.csv(out_file(m$heldout))
  h$le <- log10(h$predicted_ppm / h$observed_ppm)
  rmse <- sqrt(mean(h$le^2)); mae <- mean(abs(h$le))
  lims <- range(c(h$observed_ppm, h$predicted_ppm))
  sc <- ggplot(h, aes(observed_ppm, predicted_ppm)) +
    geom_point(size = .5, alpha = .12, colour = col) + geom_abline(linetype = "dashed", colour = MUTED) +
    annotate("text", x = lims[1], y = lims[2], hjust = 0, vjust = 1, size = 3, colour = INK,
             label = sprintf("RMSE %.3f\nMAE  %.3f", rmse, mae)) +
    scale_x_log10(limits = lims) + scale_y_log10(limits = lims) + coord_equal() +
    labs(title = "Held-out: observed vs predicted",
         x = tlab("Observed Cu (ppm)"), y = "Held-out prediction (ppm)") + base_theme
  agg <- aggregate(le ~ CLUSTER_ID, h, mean)
  agg <- merge(agg, model[, c("CLUSTER_ID", "X", "Y")], by = "CLUSTER_ID")
  lim <- max(abs(agg$le))
  em <- ggplot(agg, aes(X / 1000, Y / 1000, colour = le)) + geom_point(size = .9) +
    coord_equal() + scale_colour_gradient2(name = "log10(pred / obs)", limits = c(-lim, lim),
      low = "#2166AC", mid = "grey92", high = "#B2182B") +
    labs(title = "Residuals (red = over-pred.)", x = XLAB, y = YLAB) + map_theme
  fold <- aggregate(le ~ repeat_id, h, function(e) sqrt(mean(e^2)))
  names(fold)[2] <- "rmse_log10"
  fr <- ggplot(fold, aes(repeat_id, rmse_log10)) +
    geom_line(colour = col, linewidth = .6) + geom_point(size = 1.4, colour = col) +
    labs(title = "RMSE by fold", x = "Random split repeat", y = "RMSE (log10)") + base_theme
  ((sc | em | fr) & theme(plot.title = element_text(size = 9.5))) +
    patchwork::plot_annotation(
      title = paste0(m$title, shp_suffix(reg_shapekey[m$key])),
      theme = theme(plot.title = element_text(face = "bold", size = 12)))
}
for (m in REG)
  ggsave(fig_file(sprintf("fig04_heldout_perf_%s.png", gsub("[^A-Za-z0-9]", "", m$key))),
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
brks <- c(0, 50, 100, 150, 200, 300, 500, Inf); labs_mid <- c(25, 75, 125, 175, 250, 400, 700)
## one figure per data group (location-only / covariate) -- never mixes different-data models
fig05_build <- function(reg, file, grouplab) {
  if (!length(reg)) return(invisible())
  keys <- vapply(reg, `[[`, "", "key"); ed <- data.frame()
  for (m in reg) {
    h <- read.csv(out_file(m$heldout))
    h <- merge(h, nt, by = c("repeat_id", "CLUSTER_ID"))
    h$le  <- log10(h$predicted_ppm / h$observed_ppm)
    h$bin <- cut(h$nearest_train_m, breaks = brks, include.lowest = TRUE, labels = FALSE)
    agg <- aggregate(le ~ bin, h, function(e) sqrt(mean(e^2)))
    agg$model <- m$key; agg$dist_m <- labs_mid[agg$bin]; ed <- rbind(ed, agg)
  }
  names(ed)[names(ed) == "le"] <- "rmse_log10"; ed$model <- factor(ed$model, levels = keys)
  p <- ggplot(ed, aes(dist_m, rmse_log10, colour = model, shape = model)) +
    geom_line(linewidth = .8) + geom_point(size = 2.4) +
    scale_colour_manual(values = PAL[keys], name = NULL) +
    scale_shape_manual(values = SHP[keys], name = NULL) +
    labs(title = sprintf("Held-out error vs. distance to nearest training locality -- %s", grouplab),
         subtitle = "Lower is better; large distances are where covariates could in principle help",
         x = "Distance to nearest training locality (m)", y = "RMSE (log10)") + base_theme
  ggsave(fig_file(file), p, width = 9, height = 5.4, dpi = 150); cat(file, "written\n")
}
## + the models without a prediction grid (held-out predictions only): linear (19), boosting without
## GP (19b), random forest without / with GP (19c)
HO <- list(
  list(key = "Linear",       heldout = "linear_heldout_predictions.csv",     grp = "loc"),
  list(key = "Boosting",     heldout = "boost_heldout_predictions.csv",      grp = "loc"),
  list(key = "RF",           heldout = "rf_heldout_predictions.csv",         grp = "loc"),
  list(key = "RF+GP",        heldout = "rfgp_heldout_predictions.csv",       grp = "loc"),
  list(key = "Linear+cov",   heldout = "linear_cov_heldout_predictions.csv", grp = "cov"),
  list(key = "Boosting+cov", heldout = "boost_cov_heldout_predictions.csv",  grp = "cov"),
  list(key = "RF+cov",       heldout = "rf_cov_heldout_predictions.csv",     grp = "cov"),
  list(key = "RF+GP+cov",    heldout = "rfgp_cov_heldout_predictions.csv",   grp = "cov"))
HO <- Filter(function(m) file.exists(out_file(m$heldout)), HO)
fig05_build(c(REG_LOC, Filter(function(m) m$grp == "loc", HO)), "fig05_error_by_distance_loconly.png", "location-only models")
fig05_build(c(REG_COV, Filter(function(m) m$grp == "cov", HO)), "fig05_error_by_distance_cov.png",     "covariate models")

## ---- fig 06: all mean surfaces side by side (shared scale) -----------------
surf_only <- function(m) {
  df <- GRID[[m$key]]; df$ppm <- df[[m$ppm]]
  ggplot(df, aes(X / 1000, Y / 1000, fill = ppm)) + geom_raster() +
    geom_point(data = loc, aes(X / 1000, Y / 1000), size = .1,
               colour = "white", alpha = .4, inherit.aes = FALSE) +
    coord_equal() + scale_fill_viridis_c(trans = "log10", name = tlab("Cu (ppm)"), limits = ppm_lims,
      breaks = PPM_BREAKS, labels = ppm_label) +
    labs(title = paste0(m$title, shp_suffix(reg_shapekey[m$key])), x = NULL, y = NULL) + map_theme
}
## one surface grid per data group (location-only / covariate); shared ppm scale across both
fig06_build <- function(reg, file, grouplab) {
  if (!length(reg)) return(invisible())
  nc <- min(length(reg), 3)
  ggsave(fig_file(file),
         patchwork::wrap_plots(lapply(reg, surf_only), ncol = nc, guides = "collect") +
           patchwork::plot_annotation(
             title = sprintf(tlab("Predicted copper surface -- %s (shared colour scale)"), grouplab),
             theme = theme(plot.title = element_text(face = "bold", size = 11))),
         width = 5.4 * nc, height = 5 * ceiling(length(reg) / nc), dpi = 150)
  cat(file, "written\n")
}
fig06_build(REG_LOC, "fig06_surfaces_loconly.png", "location-only models")
fig06_build(REG_COV, "fig06_surfaces_cov.png",     "covariate models")

## ---- fig 07: predictive uncertainty, per data group (models that yield an SD) ----------
REG_SD <- Filter(function(m) !is.na(m$sd) && any(is.finite(GRID[[m$key]][[m$sd]])), REG)
if (length(REG_SD)) {
  sd_lims <- range(unlist(Map(function(m) GRID[[m$key]][[m$sd]], REG_SD)), na.rm = TRUE, finite = TRUE)
  sd_panel <- function(m) {
    df <- GRID[[m$key]]; df$sdv <- df[[m$sd]]
    ggplot(df, aes(X / 1000, Y / 1000, fill = sdv)) + geom_raster() + coord_equal() +
      scale_fill_viridis_c(option = "magma", name = "SD (log10)", limits = sd_lims, n.breaks = 4) +
      labs(title = paste0(m$title, shp_suffix(reg_shapekey[m$key])), x = NULL, y = NULL) + map_theme
  }
  fig07_build <- function(reg_sd, file, grouplab) {
    if (!length(reg_sd)) return(invisible())
    nc <- min(length(reg_sd), 3)
    ggsave(fig_file(file),
           patchwork::wrap_plots(lapply(reg_sd, sd_panel), ncol = nc, guides = "collect") +
             patchwork::plot_annotation(title = sprintf("Predictive uncertainty -- %s", grouplab),
               theme = theme(plot.title = element_text(face = "bold", size = 11))),
           width = 5.4 * nc, height = 5 * ceiling(length(reg_sd) / nc), dpi = 150)
    cat(file, "written\n")
  }
  fig07_build(Filter(function(m) m$key %in% LOC_KEYS, REG_SD),
              "fig07_uncertainty_loconly.png", "location-only models (IDW yields no SD)")
  fig07_build(Filter(function(m) !(m$key %in% LOC_KEYS), REG_SD),
              "fig07_uncertainty_cov.png", "covariate models")
}

## ===========================================================================
## PART B -- per-model diagnostics + pooled comparison bars
## ===========================================================================

## shared 3-panel held-out performance figure (file-based; used by Matern-shape + GPBoost)
perf_panel <- function(pred_file, title, col = ACCENT) {
  h <- read.csv(out_file(pred_file))
  h$le <- log10(h$predicted_ppm / h$observed_ppm)
  rmse <- sqrt(mean(h$le^2)); mae <- mean(abs(h$le))
  lims <- range(c(h$observed_ppm, h$predicted_ppm))
  sc <- ggplot(h, aes(observed_ppm, predicted_ppm)) +
    geom_point(size = .5, alpha = .12, colour = col) + geom_abline(linetype = "dashed", colour = MUTED) +
    annotate("text", x = lims[1], y = lims[2], hjust = 0, vjust = 1, size = 3, colour = INK,
             label = sprintf("RMSE %.3f\nMAE  %.3f", rmse, mae)) +
    scale_x_log10(limits = lims) + scale_y_log10(limits = lims) + coord_equal() +
    labs(title = "Held-out: observed vs predicted", x = tlab("Observed Cu (ppm)"), y = "Prediction (ppm)") + base_theme
  agg <- aggregate(le ~ CLUSTER_ID, h, mean)
  agg <- merge(agg, model[, c("CLUSTER_ID", "X", "Y")], by = "CLUSTER_ID")
  lim <- max(abs(agg$le))
  em <- ggplot(agg, aes(X / 1000, Y / 1000, colour = le)) + geom_point(size = .9) +
    coord_equal() + scale_colour_gradient2(name = "log10(pred/obs)", limits = c(-lim, lim),
      low = "#2166AC", mid = "grey92", high = "#B2182B") +
    labs(title = "Where does it miss? (red = over)", x = XLAB, y = YLAB) + map_theme
  fold <- aggregate(le ~ repeat_id, h, function(e) sqrt(mean(e^2)))
  names(fold)[2] <- "rmse_log10"
  fr <- ggplot(fold, aes(repeat_id, rmse_log10)) +
    geom_line(colour = col, linewidth = .6) + geom_point(size = 1.4, colour = col) +
    labs(title = "RMSE by fold", x = "Random split repeat", y = "RMSE (log10)") + base_theme
  ((sc | em | fr) & theme(plot.title = element_text(size = 9.5))) +
    patchwork::plot_annotation(
      title = title, theme = theme(plot.title = element_text(face = "bold", size = 12)))
}

## ---- Matern-estimate-shape GP (fig10) -------------------------------------
if (have("gp_maternshape_heldout_predictions.csv")) {
  ggsave(fig_file("fig10_maternshape_perf.png"),
         perf_panel("gp_maternshape_heldout_predictions.csv", "GP (Matern, estimated shape)"),
         width = 15, height = 5, dpi = 150)
  cat("fig10_maternshape_perf.png written\n")
}

## ---- SHAP figures (TreeSHAP values written by 15 / 18 / 30 via gp_helpers::write_shap) --------
## importance: mean |SHAP| per term = average shift of the prediction (log10 Cu) it causes; the GP
##             posterior mean b(s) is its own (grey) bar, so trees and GP are on one scale.
## dependence: one panel per top feature, x = feature value, y = its SHAP value at each locality,
##             black = smooth (loess, or per-level means for few distinct values) = the learned
##             marginal effect; colour = percentile of the feature that best explains the vertical
##             spread around the smooth (|Spearman| with the residual) = the strongest interaction.
## Covariates are labelled by what they measure (cov_desc(), functions/covariates.R: "av_fe3_900" ->
## "Ferric Fe band depth 0.90 um"); coordinates, covariate PCs and elements keep their names.
SHAP_GP <- "GP b(s)"
shap_lab <- function(f) cov_desc(f)
shap_imp_plot <- function(stem, title, col, top = 15) {
  imp <- read.csv(out_file(paste0(stem, "_shap_importance.csv")), stringsAsFactors = FALSE)
  imp <- head(imp[order(-imp$mean_abs_shap), ], top)
  .l  <- ifelse(imp$term == "GP", "GP b(s)  (spatial random effect)", shap_lab(imp$Feature))
  imp$lab <- factor(.l, levels = rev(.l))
  ggplot(imp, aes(lab, mean_abs_shap, fill = term)) + geom_col(width = .7) +
    geom_text(aes(label = sprintf("%.3f  (%.0f%%)", mean_abs_shap, share_pct)), hjust = -0.08,
              size = 2.9, colour = INK) +
    scale_fill_manual(values = c(trees = col, GP = "#9a9a9a"), name = NULL,
                      labels = c(trees = "tree features (TreeSHAP)", GP = "GP posterior mean")) +
    coord_flip(clip = "off") + scale_y_continuous(expand = expansion(mult = c(0, .3))) +
    labs(title = title, subtitle = "mean |SHAP| over all localities (full-data fit); % = share of the total",
         x = NULL, y = tlab("mean |SHAP|  (log10 Cu)")) + base_theme
}
.shap_smooth <- function(x, y) {
  u <- sort(unique(x))
  if (length(u) < 12) return(data.frame(x = u, y = vapply(u, function(a) mean(y[x == a]), 0)))
  f <- tryCatch(loess(y ~ x, span = .5, degree = 1), error = function(e) lm(y ~ x))
  g <- seq(min(x), max(x), length.out = 120)
  data.frame(x = g, y = as.numeric(predict(f, data.frame(x = g))))
}
## used_only = TRUE: only features the trees split on (mean |SHAP| > 0); NULL if there is none
## feats: restrict to these features (e.g. COV_ALL = every covariate, in the order of their importance);
##        features the trees never split on stay in and are flat at 0 ("not used by the trees")
shap_dep_plot <- function(stem, title, top = 6, logx = character(0), ncol = 3, used_only = FALSE, feats = NULL) {
  v   <- read.csv(out_file(paste0(stem, "_shap_values.csv")), stringsAsFactors = FALSE)
  imp <- read.csv(out_file(paste0(stem, "_shap_importance.csv")), stringsAsFactors = FALSE)
  it  <- imp[imp$term == "trees", ]
  if (!is.null(feats)) it <- it[it$Feature %in% feats, ]
  if (used_only) it <- it[it$mean_abs_shap > 0, ]
  if (!nrow(it)) return(NULL)
  feats <- head(it$Feature[order(-it$mean_abs_shap)], top)
  long_lab <- any(nchar(shap_lab(feats)) > 30)               # long covariate names: mean|SHAP| on its own line
  v  <- v[v$Feature != SHAP_GP, ]
  Vx <- tapply(v$value, list(v$CLUSTER_ID, v$Feature), function(z) z[1])
  Vs <- tapply(v$shap,  list(v$CLUSTER_ID, v$Feature), function(z) z[1])
  tx <- function(f, x) if (!f %in% logx) x else {            # elements: log10, <DL at half the minimum
    pos <- x[is.finite(x) & x > 0]; log10(pmax(x, if (length(pos)) min(pos) / 2 else 1)) }
  rows <- lapply(feats, function(f) {
    x <- Vx[, f]; s <- Vs[, f]; ok <- is.finite(x) & is.finite(s); xt <- tx(f, x)
    sm  <- .shap_smooth(xt[ok], s[ok])
    res <- if (nrow(sm) < 2) s - mean(s[ok]) else s - approx(sm$x, sm$y, xt, rule = 2, ties = mean)$y
    oth <- setdiff(colnames(Vx), f)
    r <- vapply(oth, function(k) { z <- Vx[, k]; o <- ok & is.finite(z)
      if (sum(o) < 20 || length(unique(z[o])) < 2 || sd(res[o]) < 1e-10) 0 else
        abs(cor(res[o], z[o], method = "spearman")) }, 0)
    r[!is.finite(r)] <- 0
    k  <- if (length(oth) && max(r) > 0) oth[which.max(r)] else NA
    pc <- if (is.na(k)) rep(NA_real_, length(x)) else
      100 * rank(Vx[, k], na.last = "keep", ties.method = "average") / sum(is.finite(Vx[, k]))
    lab <- if (all(s[ok] == 0)) sprintf("%s\nnot used by the trees", shap_lab(f)) else
      sprintf("%s%s%smean|SHAP| %.3f\ncolour: %s", shap_lab(f), if (f %in% logx) " (log10)" else "",
              if (long_lab) "\n" else "   ", mean(abs(s[ok])), if (is.na(k)) "none" else shap_lab(k))
    list(pts  = data.frame(panel = lab, x = xt[ok], shap = s[ok], pc = pc[ok],
                           dl = ifelse(f %in% logx & x[ok] == 0, "below detection", "measured")),
         line = data.frame(panel = lab, x = sm$x, y = sm$y))
  })
  P <- do.call(rbind, lapply(rows, `[[`, "pts")); L <- do.call(rbind, lapply(rows, `[[`, "line"))
  P$panel <- factor(P$panel, levels = unique(P$panel)); L$panel <- factor(L$panel, levels = levels(P$panel))
  ggplot(P, aes(x, shap)) +
    geom_hline(yintercept = 0, colour = MUTED, linewidth = .3) +
    geom_point(aes(colour = pc, shape = dl), size = 1.2, alpha = .8) +
    geom_line(data = L, aes(x, y), colour = INK, linewidth = .8, inherit.aes = FALSE) +
    scale_colour_gradient2(low = "#2166AC", mid = "#d9d9d9", high = "#B2182B", midpoint = 50,
                           limits = c(0, 100), na.value = "grey60", name = "percentile of the\ncolour feature") +
    scale_shape_manual(values = c(measured = 16, `below detection` = 1), name = NULL,
                       guide = if (any(P$dl == "below detection")) "legend" else "none") +
    facet_wrap(~ panel, scales = "free_x", ncol = min(ncol, length(feats))) +
    labs(title = title,
         subtitle = paste("point = one locality (full-data fit); y = how much this feature moves its prediction",
                          tlab(paste0("(log10 Cu, 0 = average); black = smooth", if (length(feats) > 1) "; shared y scale" else ""))),
         x = "feature value", y = tlab("SHAP value (log10 Cu)")) +
    base_theme + theme(strip.text = element_text(size = 8.5, colour = INK, hjust = 0))
}

## One PNG per covariate: figures/1_mean/shap_dependence<tag>/<covariate>.png, plus _index.csv (covariate, label,
## rank by mean |SHAP|, mean |SHAP|, used by the trees). Every plot has its own y axis, which covers at least
## -0.05 ... +0.05 so that a negligible effect does not fill the panel; unused covariates are flat at 0.
shap_dep_singles <- function(stem, title, tag, feats = COV_ALL) {
  imp <- read.csv(out_file(paste0(stem, "_shap_importance.csv")), stringsAsFactors = FALSE)
  it  <- imp[imp$term == "trees" & imp$Feature %in% feats, ]; it <- it[order(-it$mean_abs_shap), ]
  if (!nrow(it)) return(invisible())
  dir <- file.path(dirname(fig_file(sprintf("fig12_gpboost_shap_dependence_all%s.png", tag))), paste0("shap_dependence", tag))
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  for (i in seq_len(nrow(it))) { f <- it$Feature[i]; used <- it$mean_abs_shap[i] > 0
    p   <- shap_dep_plot(stem, "", top = 1, ncol = 1, feats = f)
    lab <- as.character(p$data$panel[1])                       # "...\ncolour: <feature>" for a covariate the trees use
    colf <- if (used && grepl("colour: ", lab) && !grepl("colour: none", lab)) sub(".*colour: ", "", lab) else NA
    p <- p + expand_limits(y = c(-0.05, 0.05)) +
      labs(title = shap_lab(f), x = shap_lab(f),
           subtitle = paste0(title, ", ", TARGET, " | ", if (used) sprintf("mean |SHAP| %.3f, rank %d of %d covariates", it$mean_abs_shap[i], i, nrow(it))
                             else "not used by the trees", "\npoint = one locality (full-data fit); 0 = average prediction; black = smooth")) +
      guides(colour = if (is.na(colf)) "none" else guide_colourbar(title = paste0("colour: percentile of ", colf), title.position = "top")) +
      theme(strip.text = element_blank(), strip.background = element_blank())
    ggsave(file.path(dir, paste0(f, ".png")), p, width = 6.4, height = 5.2, dpi = 150, bg = "white")
  }
  write.csv(data.frame(covariate = it$Feature, label = shap_lab(it$Feature), rank = seq_len(nrow(it)),
                       mean_abs_shap = it$mean_abs_shap, used_by_trees = it$mean_abs_shap > 0, file = paste0(it$Feature, ".png")),
            file.path(dir, "_index.csv"), row.names = FALSE)
  cat(sprintf("%s: %d single SHAP dependence plots written\n", dir, nrow(it)))
}

## ---- GPBoost perf + surface + SHAP, location-only, +cov and +cov (all) (fig12) -------
## suffix = file tag: "" | "_cov" | "_covall"; top = panels of the SHAP dependence figure;
## used_only: SHAP dependence only of the features the trees use
gpboost_block <- function(suffix, title, col, top = 6, used_only = FALSE) {
  predf <- sprintf("gpboost%s_heldout_predictions.csv", suffix)
  gridf <- sprintf("gpboost%s_prediction_grid.csv", suffix)
  stem  <- sprintf("gpboost%s", suffix)
  ppmc  <- sprintf("gpboost%s_ppm", suffix); sdc <- sprintf("gpboost%s_sd_log10", suffix)
  tag   <- suffix
  if (have(predf)) {
    ggsave(fig_file(sprintf("fig12_gpboost_perf%s.png", tag)),
           perf_panel(predf, title, col), width = 15, height = 5, dpi = 150)
    cat(sprintf("fig12_gpboost_perf%s.png written\n", tag))
  }
  if (have(gridf)) {
    gb <- read.csv(out_file(gridf))
    s <- ggplot(gb, aes(X / 1000, Y / 1000, fill = .data[[ppmc]])) + geom_raster() +
      geom_point(data = model, aes(X / 1000, Y / 1000), size = .1,
                 colour = "white", alpha = .4, inherit.aes = FALSE) +
      coord_equal() + scale_fill_viridis_c(trans = "log10", name = tlab("Cu (ppm)"),
        breaks = PPM_BREAKS, labels = ppm_label) +
      labs(title = tlab("Prediction (Cu ppm)"), x = XLAB, y = YLAB) + map_theme
    panels <- s
    if (!is.null(gb[[sdc]]) && any(is.finite(gb[[sdc]]))) {
      u <- ggplot(gb, aes(X / 1000, Y / 1000, fill = .data[[sdc]])) + geom_raster() +
        coord_equal() + scale_fill_viridis_c(option = "magma", name = "SD (log10)", n.breaks = 3) +
        labs(title = "Predictive SD", x = XLAB, y = YLAB) + map_theme
      panels <- s | u
    }
    ggsave(fig_file(sprintf("fig12_gpboost_surface%s.png", tag)),
           panels + patchwork::plot_annotation(title = title,
             theme = theme(plot.title = element_text(face = "bold", size = 12))),
           width = 11, height = 5.4, dpi = 150)
    cat(sprintf("fig12_gpboost_surface%s.png written\n", tag))
  }
  if (have(paste0(stem, "_shap_importance.csv"))) {
    p <- shap_imp_plot(stem, paste(title, "- SHAP importance"), col)
    ggsave(fig_file(sprintf("fig12_gpboost_importance%s.png", tag)), p,
           width = if (max(nchar(levels(p$data$lab))) > 34) 9.5 else 7.5,   # room for the covariate names
           height = max(3, 0.36 * nrow(p$data) + 1.4), dpi = 150, bg = "white")
    cat(sprintf("fig12_gpboost_importance%s.png written\n", tag))
  }
  if (have(paste0(stem, "_shap_values.csv"))) {
    p <- shap_dep_plot(stem, paste(title, "- SHAP dependence"), top = top, used_only = used_only)
    if (is.null(p)) cat(sprintf("fig12_gpboost_shap_dependence%s.png skipped: the trees use no feature\n", tag)) else {
      nf <- length(unique(p$data$panel))
      ggsave(fig_file(sprintf("fig12_gpboost_shap_dependence%s.png", tag)), p,
             width = if (nf < 3) 4.6 * nf + 1.4 else 13, height = 4.2 * ceiling(nf / 3) + 1.2, dpi = 150, bg = "white")
      cat(sprintf("fig12_gpboost_shap_dependence%s.png written\n", tag))
    }
    if (used_only) {            # all-covariates models: one more figure with EVERY covariate, most important first
      pa <- shap_dep_plot(stem, paste(title, "- SHAP dependence of every covariate"), top = Inf, ncol = 6, feats = COV_ALL)
      if (!is.null(pa)) { nf <- length(unique(pa$data$panel))
        ggsave(fig_file(sprintf("fig12_gpboost_shap_dependence_all%s.png", tag)), pa,
               width = 20, height = 3.4 * ceiling(nf / 6) + 1.5, dpi = 130, bg = "white", limitsize = FALSE)
        cat(sprintf("fig12_gpboost_shap_dependence_all%s.png written (%d covariates)\n", tag, nf)) }
      shap_dep_singles(stem, title, tag)
    }
  }
}
gpboost_block("",     "GPBoost (coords + Matern GP)", "#009E73")
## in an all-covariates run (COV_FEATURES = "all") the + cov model has one tree feature per covariate
.allcov <- identical(COV_FEATURES, "all")
gpboost_block("_cov", paste0("GPBoost + terrain + ", SPEC_LABEL, if (.allcov) " (all covariates)"), "#CC79A7",
              top = if (.allcov) 9 else 6, used_only = .allcov)
## GPBoost + cov (all): trees on every covariate (18 with FEATURES = "all"; on Euler R/tools/alc.sh tune). A no-op
## unless that model was run. Its SHAP figures are the ones that show the single covariates.
gpboost_block("_covall", paste0("GPBoost + all covariates (terrain + ", SPEC_LABEL, ")"), "#AA4499",
              top = 9, used_only = TRUE)

## ---- quantile GP surfaces + SE + calibration, location-only and +cov (fig11)
quantile_block <- function(gridf, heldf, cvf, tag, title) {
  if (have(gridf)) {
    g <- read.csv(out_file(gridf))
    if (is.null(g$iqr_log10)) g$iqr_log10 <- g$hi_log10 - g$lo_log10
    lim <- range(c(g$lo_ppm, g$hi_ppm))
    qmap <- function(col, ttl) ggplot(g, aes(X / 1000, Y / 1000, fill = .data[[col]])) +
      geom_raster() + coord_equal() +
      scale_fill_viridis_c(trans = "log10", name = tlab("Cu (ppm)"), limits = lim) +
      labs(title = ttl, x = NULL, y = NULL) + map_theme
    bmap <- ggplot(g, aes(X / 1000, Y / 1000, fill = iqr_log10)) + geom_raster() + coord_equal() +
      scale_fill_viridis_c(option = "magma", name = "log10") +
      labs(title = "IQR width (Q75-Q25)", x = NULL, y = NULL) + map_theme
    ggsave(fig_file(sprintf("fig11_quantile_surfaces%s.png", tag)),
           (qmap("lo_ppm", "Lower (Q25)") | qmap("hi_ppm", "Upper (Q75)") | bmap) +
             patchwork::plot_layout(guides = "collect") +
             patchwork::plot_annotation(title = title,
               theme = theme(plot.title = element_text(face = "bold", size = 11))),
           width = 14, height = 5, dpi = 150)
    cat(sprintf("fig11_quantile_surfaces%s.png written\n", tag))
    if (!is.null(g$hi_se)) {
      se_lim <- range(c(g$lo_se, g$hi_se), na.rm = TRUE)
      smap <- function(col, ttl) ggplot(g, aes(X / 1000, Y / 1000, fill = .data[[col]])) +
        geom_raster() + coord_equal() +
        scale_fill_viridis_c(option = "magma", name = "SE (log10)", limits = se_lim) +
        labs(title = ttl, x = NULL, y = NULL) + map_theme
      ggsave(fig_file(sprintf("fig11_quantile_se%s.png", tag)),
             (smap("lo_se", "SE of Q25") | smap("hi_se", "SE of Q75")) +
               patchwork::plot_layout(guides = "collect") + patchwork::plot_annotation(
                 title = paste(title, "- posterior SE of each quantile (how well we know the line)"),
                 theme = theme(plot.title = element_text(face = "bold", size = 10))),
             width = 11, height = 5, dpi = 150)
      cat(sprintf("fig11_quantile_se%s.png written\n", tag))
    }
  }
  if (have(heldf)) {
    h <- read.csv(out_file(heldf))
    ho <- aggregate(cbind(observed_log10, qlo_log10, qhi_log10) ~ CLUSTER_ID, h, mean)
    ho$mid <- (ho$qlo_log10 + ho$qhi_log10) / 2          # interval midpoint, only to order the x-axis
    ho <- ho[order(ho$mid), ]; ho$rank <- seq_len(nrow(ho))
    ho$inside <- ho$observed_log10 >= ho$qlo_log10 & ho$observed_log10 <= ho$qhi_log10
    cov <- mean(ho$inside)
    iv <- ggplot(ho, aes(rank)) +
      geom_ribbon(aes(ymin = qlo_log10, ymax = qhi_log10), fill = "#9bb0d6", alpha = .5) +
      geom_point(aes(y = observed_log10, colour = inside), size = .5) +
      scale_colour_manual(values = c("TRUE" = "grey30", "FALSE" = "#D55E00"),
                          name = NULL, labels = c("outside", "inside")) +
      labs(title = sprintf("Held-out IQR [Q25,Q75] (coverage %.0f%%, nominal 50%%)", 100 * cov),
           x = "Locality (sorted by interval midpoint)", y = tlab("log10 Cu")) + base_theme
    if (have(cvf)) {
      cv <- read.csv(out_file(cvf))
      cvp <- ggplot(cv, aes(repeat_id, 100 * coverage)) +
        geom_hline(yintercept = 50, linetype = "dashed", colour = "#D55E00") +
        geom_line(colour = ACCENT) + geom_point(size = 1, colour = ACCENT) +
        labs(title = "Per-fold IQR coverage (nominal 50%)", x = "Random split repeat",
             y = "Coverage (%)") + base_theme
      ggsave(fig_file(sprintf("fig11_quantile_calibration%s.png", tag)), (iv | cvp),
             width = 14, height = 5, dpi = 150)
    } else {
      ggsave(fig_file(sprintf("fig11_quantile_calibration%s.png", tag)), iv,
             width = 8, height = 5, dpi = 150)
    }
    cat(sprintf("fig11_quantile_calibration%s.png written\n", tag))
  }
}
quantile_block("quantile_gp_prediction_grid.csv", "quantile_gp_heldout_predictions.csv",
               "quantile_gp_cv_summary.csv", "", "Quantile GP (location-only)")
quantile_block("quantile_gp_cov_prediction_grid.csv", "quantile_gp_cov_heldout_predictions.csv",
               "quantile_gp_cov_cv_summary.csv", "_cov", paste0("Quantile GP + terrain + ", SPEC_LABEL))

## ---- ALD vs Gauss quantile maps side by side (location-only), shared colour scales ----
## Top row: quantile GP (ALD), each quantile its own GP -> width varies in space.
## Bottom row: Gaussian GP, Q25/Q75 = mu -+ 0.674 * predictive SD -> width nearly constant.
if (have("quantile_gp_prediction_grid.csv") && have("quantile_gp_gauss_prediction_grid.csv")) {
  ga <- read.csv(out_file("quantile_gp_prediction_grid.csv"))
  gs <- read.csv(out_file("quantile_gp_gauss_prediction_grid.csv"))
  if (is.null(ga$iqr_log10)) ga$iqr_log10 <- ga$hi_log10 - ga$lo_log10
  qlim <- range(c(ga$lo_ppm, ga$hi_ppm, gs$lo_ppm, gs$hi_ppm), na.rm = TRUE)
  wlim <- range(c(ga$iqr_log10, gs$iqr_log10), na.rm = TRUE)
  qmap2 <- function(d, col, ttl) ggplot(d, aes(X / 1000, Y / 1000, fill = .data[[col]])) + geom_raster() +
    coord_equal() + scale_fill_viridis_c(trans = "log10", name = tlab("Cu (ppm)"), limits = qlim) +
    labs(title = ttl, x = NULL, y = NULL) + map_theme
  wmap2 <- function(d, ttl) ggplot(d, aes(X / 1000, Y / 1000, fill = iqr_log10)) + geom_raster() +
    coord_equal() + scale_fill_viridis_c(option = "magma", name = "width (log10)", limits = wlim) +
    labs(title = ttl, x = NULL, y = NULL) + map_theme
  p_ag <- (qmap2(ga, "lo_ppm", "ALD: Q25") | qmap2(ga, "hi_ppm", "ALD: Q75") | wmap2(ga, "ALD: width Q75 - Q25")) /
          (qmap2(gs, "lo_ppm", "Gauss: Q25") | qmap2(gs, "hi_ppm", "Gauss: Q75") | wmap2(gs, "Gauss: width Q75 - Q25")) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      title = "Quantile maps, location-only: ALD quantile GP (top) vs Gaussian GP (bottom)",
      subtitle = sprintf("same colour scales; median width ALD %.2f vs Gauss %.2f (log10)",
                         median(ga$iqr_log10, na.rm = TRUE), median(gs$iqr_log10, na.rm = TRUE)),
      theme = theme(plot.title = element_text(face = "bold", size = 12),
                    plot.subtitle = element_text(size = 9, colour = MUTED)))
  ggsave(fig_file("fig11_quantile_surfaces_ald_vs_gauss.png"), p_ag, width = 14, height = 9.5, dpi = 150)
  cat("fig11_quantile_surfaces_ald_vs_gauss.png written\n")
}

## ---- pooled comparison: RMSE + MAE (mean-prediction models), pinball (quantile) --
## The quantile models produce only an interval (Q25/Q75), no point prediction, so they are
## NOT in the point-accuracy bars -- their score is the pinball loss below.
## each model tagged by its data group (loc / cov) so the bars are split -> never mixed
rows <- list(); grp_of <- character(0)
add2 <- function(name, obs, predlog) {
  d <- predlog - log10(obs); rows[[name]] <<- c(rmse = sqrt(mean(d^2)), mae = mean(abs(d))) }
addf <- function(name, f, grp) if (have(f)) { hh <- read.csv(out_file(f))
  add2(name, hh$observed_ppm, log10(hh$predicted_ppm)); grp_of[name] <<- grp }
addf(sprintf("GP (Matern %s)", NU_LAB), "gp_random_heldout_predictions.csv",      "loc")
addf("GP (est. shape)",      "gp_maternshape_heldout_predictions.csv", "loc")
addf("GPBoost",              "gpboost_heldout_predictions.csv",         "loc")
addf("IDW",                  "idw_random_heldout_predictions.csv",      "loc")
addf(sprintf("GP + cov (Matern %s)", NU_LAB), "gp_cov_heldout_predictions.csv",        "cov")
addf("GP + cov (est. shape)", "gp_cov_maternshape_heldout_predictions.csv", "cov")
addf("GPBoost + cov",        "gpboost_cov_heldout_predictions.csv",     "cov")
addf("Linear (coords, no GP)", "linear_heldout_predictions.csv",        "loc")   # 19
addf("Linear + cov (no GP)",   "linear_cov_heldout_predictions.csv",    "cov")   # 19
addf("Boosting (coords, no GP)", "boost_heldout_predictions.csv",       "loc")   # 19b
addf("Boosting + cov (no GP)",   "boost_cov_heldout_predictions.csv",   "cov")   # 19b
addf("RF (coords, no GP)",       "rf_heldout_predictions.csv",          "loc")   # 19c
addf("RF + GP (coords)",         "rfgp_heldout_predictions.csv",        "loc")   # 19c
addf("RF + cov (no GP)",         "rf_cov_heldout_predictions.csv",      "cov")   # 19c
addf("RF + GP + cov",            "rfgp_cov_heldout_predictions.csv",    "cov")   # 19c
if (RUN_ARD) addf("GP (cov mean+kernel)", "gp_kernelcov_heldout_predictions.csv", "cov")

## generic horizontal bar: lowest value highlighted, direct labels
bar <- function(d, metric, ttl, xlab) {
  d <- d[order(d[[metric]]), ]; d$model <- factor(d$model, levels = d$model)
  d$hl <- c("best", rep("rest", nrow(d) - 1))
  ggplot(d, aes(model, .data[[metric]], fill = hl)) + geom_col(width = .72) +
    geom_text(aes(label = sprintf("%.3f", .data[[metric]])), hjust = -0.15, size = 3, colour = INK) +
    scale_fill_manual(values = c(best = BEST, rest = MUTEDBAR), guide = "none") +
    coord_flip(clip = "off") + ylim(0, max(d[[metric]]) * 1.12) +
    labs(title = ttl, x = NULL, y = xlab) + base_theme + theme(panel.grid.major.y = element_blank())
}

## same bar, but COLOURED BY MATERN SHAPE SOURCE (fixed nu / estimated nu / no GP); best labelled.
bar_shape <- function(d, metric, ttl, xlab, sub2 = "") {
  d <- d[order(d[[metric]]), ]; d$model <- factor(d$model, levels = d$model)
  d$shp <- factor(d$shp, levels = names(SHP_FILL))
  d$lab <- sprintf("%.3f", d[[metric]]); d$lab[1] <- paste0(d$lab[1], "   (best)")
  ggplot(d, aes(model, .data[[metric]], fill = shp)) + geom_col(width = .72) +
    geom_text(aes(label = lab), hjust = -0.1, size = 3, colour = INK) +
    scale_fill_manual(values = SHP_FILL, name = "Matern shape", drop = FALSE) +
    coord_flip(clip = "off") + ylim(0, max(d[[metric]]) * 1.18) +
    labs(title = ttl,
         subtitle = paste0("bar colour = Matern smoothness source (fixed nu / estimated nu / no GP)", sub2),
         x = NULL, y = xlab) +
    base_theme + theme(panel.grid.major.y = element_blank())
}

## fold count actually used by a model (distinct repeat_id in its held-out / cv file),
## so the figures state the comparison basis (random 10-fold CV for all models).
nfold <- function(f) if (have(f)) length(unique(read.csv(out_file(f))$repeat_id)) else NA_integer_
foldnote <- function(n) if (is.na(n)) "" else sprintf("  (random %d-fold CV)", n)
if (length(rows)) {
  M <- do.call(rbind, rows)
  df <- data.frame(model = rownames(M), rmse = M[, "rmse"], mae = M[, "mae"], stringsAsFactors = FALSE)
  df$grp <- grp_of[df$model]
  ## attach each model's Matern shape source (for the bar fill)
  skey   <- function(nm) { k <- bar_shapekey[nm]; if (is.na(k)) "gp32" else unname(k) }
  df$shp <- vapply(df$model, function(nm) shp_cat(skey(nm)), character(1))
  ## one RMSE + one MAE bar PER data group -> a figure never mixes location-only with covariates
  bars_for <- function(sub, tag, grouplab, note_file) {
    if (!nrow(sub)) return(invisible())
    note <- foldnote(nfold(note_file))
    ggsave(fig_file(sprintf("fig_models_%s_rmse.png", tag)),
           bar_shape(sub, "rmse", sprintf("Pooled RMSE(log10) -- %s (rewards the MEAN; lower is better)", grouplab),
               "RMSE (log10)", sub2 = note), width = 9, height = 0.5 * nrow(sub) + 1.7, dpi = 150)
    ggsave(fig_file(sprintf("fig_models_%s_mae.png", tag)),
           bar_shape(sub, "mae", sprintf("Pooled MAE(log10) -- %s (rewards the MEDIAN; lower is better)", grouplab),
               "MAE (log10)", sub2 = note), width = 9, height = 0.5 * nrow(sub) + 1.7, dpi = 150)
    cat(sprintf("fig_models_%s_rmse.png + fig_models_%s_mae.png written\n", tag, tag))
  }
  bars_for(df[df$grp == "loc", ], "loconly", "location-only models", "gp_random_heldout_predictions.csv")
  bars_for(df[df$grp == "cov", ], "cov",     "covariate models",     "gp_cov_heldout_predictions.csv")
  write.csv(df[, c("model", "grp", "rmse", "mae")], out_file("pooled_error_comparison.csv"), row.names = FALSE)   # -> 63
  cat("\n== pooled error summary (log10) ==\n")
  print(round(df[order(df$rmse), c("rmse", "mae")], 3))
}

## ---- quantile models: full scorecard (not just pinball) -------------------
## Pinball alone hides HOW a quantile model is wrong. Per model (pooled held-out, same folds):
##   accuracy    pinball loss at tau = 0.25 and 0.75 separately (proper scoring rule)
##   calibration P(y <= Q25) vs 0.25, P(y <= Q75) vs 0.75, P(Q25 <= y <= Q75) vs 0.50
##               (+- 2 binomial SE as a rough guide; held-out events overlap across folds)
##   sharpness   median interval width Q75 - Q25 (log10) -- narrower is better ONLY if calibrated
##   validity    share of crossing quantiles (Q75 < Q25) -- must be 0
## "ALD" = asymmetric-Laplace quantile model; "Gauss" = q = mu + qnorm(tau) * predictive SD of
## the Gaussian model. GP + Gauss vs Quantile GP isolates the distributional assumption;
## GP + Gauss vs GPBoost + Gauss isolates what the trees add. Split by data group.
QS <- list(
  list(f = "quantile_gp_heldout_predictions.csv",           grp = "loc", lab = "Quantile GP"),
  list(f = "quantile_gp_gauss_heldout_predictions.csv",     grp = "loc", lab = "GP"),
  list(f = "quantile_gpboost_heldout_predictions.csv",      grp = "loc", lab = "GPBoost"),
  list(f = "quantile_gp_cov_heldout_predictions.csv",       grp = "cov", lab = "Quantile GP + cov"),
  list(f = "quantile_gp_cov_gauss_heldout_predictions.csv", grp = "cov", lab = "GP + cov"),
  list(f = "quantile_gpboost_cov_heldout_predictions.csv",  grp = "cov", lab = "GPBoost + cov"),
  ## linear models without GP (19)
  list(f = "quantile_linear_heldout_predictions.csv",           grp = "loc", lab = "Quantile linear (ALD)", fixed = TRUE),
  list(f = "quantile_linear_gauss_heldout_predictions.csv",     grp = "loc", lab = "Linear (Gauss)", fixed = TRUE),
  list(f = "quantile_linear_cov_heldout_predictions.csv",       grp = "cov", lab = "Quantile linear + cov (ALD)", fixed = TRUE),
  list(f = "quantile_linear_cov_gauss_heldout_predictions.csv", grp = "cov", lab = "Linear + cov (Gauss)", fixed = TRUE),
  ## boosting without GP (19b)
  list(f = "quantile_boost_qloss_heldout_predictions.csv",     grp = "loc", lab = "Boosting (quantile loss)", fixed = TRUE),
  list(f = "quantile_boost_conf_heldout_predictions.csv",      grp = "loc", lab = "Boosting (conformal)", fixed = TRUE),
  list(f = "quantile_boost_cov_qloss_heldout_predictions.csv", grp = "cov", lab = "Boosting + cov (quantile loss)", fixed = TRUE),
  list(f = "quantile_boost_cov_conf_heldout_predictions.csv",  grp = "cov", lab = "Boosting + cov (conformal)", fixed = TRUE),
  ## random forests without / with GP (19c)
  list(f = "quantile_rf_qrf_heldout_predictions.csv",        grp = "loc", lab = "RF (QRF)", fixed = TRUE),
  list(f = "quantile_rf_conf_heldout_predictions.csv",       grp = "loc", lab = "RF (conformal)", fixed = TRUE),
  list(f = "quantile_rfgp_gauss_heldout_predictions.csv",    grp = "loc", lab = "RF + GP (Gauss)", fixed = TRUE),
  list(f = "quantile_rfgp_conf_heldout_predictions.csv",     grp = "loc", lab = "RF + GP (conformal)", fixed = TRUE),
  list(f = "quantile_rf_cov_qrf_heldout_predictions.csv",    grp = "cov", lab = "RF + cov (QRF)", fixed = TRUE),
  list(f = "quantile_rf_cov_conf_heldout_predictions.csv",   grp = "cov", lab = "RF + cov (conformal)", fixed = TRUE),
  list(f = "quantile_rfgp_cov_gauss_heldout_predictions.csv", grp = "cov", lab = "RF + GP + cov (Gauss)", fixed = TRUE),
  list(f = "quantile_rfgp_cov_conf_heldout_predictions.csv", grp = "cov", lab = "RF + GP + cov (conformal)", fixed = TRUE),
  ## co-located elements (30), with the coords-only GP as reference -> fig_elements_quantile_scorecard
  list(f = "quantile_gp_heldout_predictions.csv",       grp = "el", lab = "Quantile GP, coords only (ALD)", fixed = TRUE),
  list(f = "quantile_gp_gauss_heldout_predictions.csv", grp = "el", lab = "GP, coords only (Gauss)", fixed = TRUE),
  list(f = "elements_quantile_gplin_gauss_heldout_predictions.csv",   grp = "el", lab = "GP + elements (Gauss)", fixed = TRUE),
  list(f = "elements_quantile_gpboost_gauss_heldout_predictions.csv", grp = "el", lab = "GPBoost + elements (Gauss)", fixed = TRUE),
  list(f = "elements_quantile_qboost_heldout_predictions.csv",        grp = "el", lab = "Boosting + elements (quantile loss)", fixed = TRUE),
  list(f = "elements_quantile_boost_conf_heldout_predictions.csv",    grp = "el", lab = "Boosting + elements (conformal)", fixed = TRUE),
  list(f = "elements_quantile_gpboost_conf_heldout_predictions.csv",  grp = "el", lab = "GPBoost + elements (conformal)", fixed = TRUE),
  list(f = "elements_quantile_linear_ald_heldout_predictions.csv",    grp = "el", lab = "Quantile linear + elements (ALD)", fixed = TRUE),
  list(f = "elements_quantile_linear_gauss_heldout_predictions.csv",  grp = "el", lab = "Linear + elements (Gauss)", fixed = TRUE),
  list(f = "elements_quantile_rf_qrf_heldout_predictions.csv",        grp = "el", lab = "RF + elements (QRF)", fixed = TRUE),
  list(f = "elements_quantile_rf_conf_heldout_predictions.csv",       grp = "el", lab = "RF + elements (conformal)", fixed = TRUE),
  list(f = "elements_quantile_rfgp_gauss_heldout_predictions.csv",    grp = "el", lab = "RF + GP + elements (Gauss)", fixed = TRUE),
  list(f = "elements_quantile_rfgp_conf_heldout_predictions.csv",     grp = "el", lab = "RF + GP + elements (conformal)", fixed = TRUE))
TAU_Q <- c(0.25, 0.75)
pinb <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))
qrows <- list()
for (s in QS) if (have(s$f)) {
  h <- read.csv(out_file(s$f)); y <- h$observed_log10; lo <- h$qlo_log10; hi <- h$qhi_log10
  meth <- if (!is.null(h$method)) h$method[1] else "ald"
  if (isTRUE(s$fixed)) lab <- s$lab else {
    lab <- if (meth == "gaussian") paste(s$lab, "(Gauss)") else paste(s$lab, "(ALD)")
    if (meth != "gaussian" && !grepl("^Quantile", lab)) lab <- paste("Quantile", lab) }
  qrows[[paste(s$grp, lab)]] <- data.frame(model = lab, grp = s$grp, method = meth, n = length(y),
    folds = length(unique(h$repeat_id)),
    pinball_q25 = pinb(y, lo, TAU_Q[1]), pinball_q75 = pinb(y, hi, TAU_Q[2]),
    pinball_mean = mean(c(pinb(y, lo, TAU_Q[1]), pinb(y, hi, TAU_Q[2]))),
    p_below_q25 = mean(y <= lo), p_below_q75 = mean(y <= hi), coverage_50 = mean(y >= lo & y <= hi),
    width_median = median(hi - lo), crossing = mean(hi < lo), stringsAsFactors = FALSE)
}
if (length(qrows)) {
  QT <- do.call(rbind, qrows); rownames(QT) <- NULL
  write.csv(QT, out_file("quantile_model_comparison.csv"), row.names = FALSE)
  cat("\n== quantile models: accuracy / calibration / sharpness ==\n")
  pr <- QT[, c("model", "folds", "pinball_q25", "pinball_q75", "pinball_mean",
               "p_below_q25", "p_below_q75", "coverage_50", "width_median", "crossing")]
  pr[, -(1:2)] <- round(pr[, -(1:2)], 3); print(pr[order(QT$grp, QT$pinball_mean), ], row.names = FALSE)
  cat("  nominal: p_below_q25 = 0.25, p_below_q75 = 0.75, coverage_50 = 0.50, crossing = 0\n")

  TAU_PAL <- c(`tau = 0.25` = "#9ecae1", `tau = 0.75` = "#2b5d8a")   # ordinal -> one hue, 2 shades
  quant_fig <- function(sub, file, grouplab) {
    if (!nrow(sub)) return(invisible())
    ord <- sub$model[order(-sub$pinball_mean)]                     # best at the top
    ## (a) accuracy: pinball per tau
    a <- rbind(data.frame(model = sub$model, tau = "tau = 0.25", v = sub$pinball_q25),
               data.frame(model = sub$model, tau = "tau = 0.75", v = sub$pinball_q75))
    a$model <- factor(a$model, levels = ord)
    pa_ <- ggplot(a, aes(model, v, fill = tau)) +
      geom_col(position = position_dodge(width = .75), width = .7) +
      geom_text(aes(label = sprintf("%.3f", v)), position = position_dodge(width = .75),
                hjust = -0.12, size = 2.8, colour = INK) +
      scale_fill_manual(values = TAU_PAL, name = NULL) +
      coord_flip(clip = "off") + ylim(0, max(a$v) * 1.2) +
      labs(title = "Accuracy: pinball loss per quantile", subtitle = "lower is better",
           x = NULL, y = "Pinball loss (log10)") +
      base_theme + theme(panel.grid.major.y = element_blank())
    ## (b) calibration: empirical vs nominal, +- 2 binomial SE
    cl <- do.call(rbind, lapply(seq_len(nrow(sub)), function(i) {
      r <- sub[i, ]
      data.frame(model = r$model, n = r$n,
                 what = c("P(y <= Q25)", "P(y <= Q75)", "P(Q25 <= y <= Q75)"),
                 nominal = c(.25, .75, .50), emp = c(r$p_below_q25, r$p_below_q75, r$coverage_50)) }))
    cl$se <- sqrt(cl$emp * (1 - cl$emp) / cl$n)
    cl$what <- factor(cl$what, levels = c("P(y <= Q25)", "P(y <= Q75)", "P(Q25 <= y <= Q75)"))
    cl$model <- factor(cl$model, levels = ord)
    cl$ok <- ifelse(abs(cl$emp - cl$nominal) <= 2 * cl$se, "within 2 SE", "off")
    pb_ <- ggplot(cl, aes(100 * emp, model)) +
      geom_vline(aes(xintercept = 100 * nominal), linetype = "dashed", colour = MUTED) +
      geom_errorbarh(aes(xmin = 100 * (emp - 2 * se), xmax = 100 * (emp + 2 * se)),
                     height = .25, colour = MUTED) +
      geom_point(aes(colour = ok), size = 2.6) +
      geom_text(aes(label = sprintf("%.1f", 100 * emp)), vjust = -1, size = 2.7, colour = INK) +
      scale_colour_manual(values = c(`within 2 SE` = BEST, off = "#D55E00"), name = NULL) +
      facet_wrap(~ what, scales = "free_x") +
      labs(title = "Calibration: empirical vs nominal (dashed)",
           subtitle = "% of held-out observations; bars = +- 2 binomial SE (rough guide)",
           x = "%", y = NULL) + base_theme
    ## (c) sharpness + validity
    sub$model <- factor(sub$model, levels = ord)
    sub$lab <- sprintf("%.3f%s", sub$width_median,
                       ifelse(sub$crossing > 0, sprintf("  | %.1f%% crossing!", 100 * sub$crossing), ""))
    pc_ <- ggplot(sub, aes(model, width_median)) + geom_col(width = .6, fill = MUTEDBAR) +
      geom_text(aes(label = lab), hjust = -0.1, size = 2.8,
                colour = ifelse(sub$crossing > 0, "#D55E00", INK)) +
      coord_flip(clip = "off") + ylim(0, max(sub$width_median) * 1.6) +
      labs(title = "Sharpness: median interval width",
           subtitle = "Q75 - Q25 (log10); narrower is better only if calibrated",
           x = NULL, y = "width (log10)") +
      base_theme + theme(panel.grid.major.y = element_blank())
    hh <- 0.45 * nrow(sub) + 2.2
    ggsave(fig_file(file),
           ((pa_ | pc_) / pb_) + patchwork::plot_annotation(
             title = sprintf("Quantile models -- %s (random CV, %d folds)", grouplab, max(sub$folds)),
             subtitle = paste0("ALD = asymmetric-Laplace quantile model; Gauss = mu +- 0.674 x predictive SD of the Gaussian model",
               if (any(grepl("conformal|quantile loss", sub$model))) "; quantile loss = boosting with the pinball loss; conformal = mu + out-of-fold residual quantiles" else ""),
             theme = theme(plot.title = element_text(face = "bold", size = 12),
                           plot.subtitle = element_text(size = 9, colour = MUTED))),
           width = 13, height = 2 * hh + 0.8, dpi = 150)
    cat(file, "written\n")
  }
  quant_fig(QT[QT$grp == "loc", ], "fig_quantile_scorecard_loconly.png", "location-only models")
  quant_fig(QT[QT$grp == "cov", ], "fig_quantile_scorecard_cov.png",     "covariate models")
  quant_fig(QT[QT$grp == "el", ],  "fig_elements_quantile_scorecard.png",
            "co-located elements vs coordinates-only references")
}

## ===========================================================================
## PART C -- result figures for 30 (Cu from co-located elements) and the quantile part of 40
## (read only CSVs -> cheap to re-run; each block is skipped if its inputs are missing)
##   fig_elements_folds.png          per-fold RMSE + paired differences (is the ranking robust?)
##   fig_elements_error_by_level.png bias + RMSE by observed Cu level (where do elements help?)
##   fig_elements_relationships.png  Cu vs the top elements, per measured E-spec level
##   fig_kmeans_cv_quantile_shift.png  coverage + interval width, random -> k-means CV
## ===========================================================================
EL_MODELS <- list(
  list(name = "GP (coords only)",            f = "gp_random_heldout_predictions.csv"),
  list(name = "GP + elements (linear)",      f = "elements_gplin_heldout_predictions.csv"),
  list(name = "Boosting + elements (no GP)", f = "elements_boost_heldout_predictions.csv"),
  list(name = "GPBoost + elements",          f = "elements_gpboost_heldout_predictions.csv"),
  list(name = "Linear + elements (no GP)",   f = "elements_linear_heldout_predictions.csv", if_present = TRUE),   # 19
  list(name = "RF + elements (no GP)",       f = "elements_rf_heldout_predictions.csv",     if_present = TRUE),   # 19c
  list(name = "RF + GP + elements",          f = "elements_rfgp_heldout_predictions.csv",   if_present = TRUE),   # 19c
  list(name = "Boosting + elements + kriged Cu", f = "elements_krig_heldout_predictions.csv", optional = TRUE))
EL_PAL <- c(`GP (coords only)` = "#0072B2", `GP + elements (linear)` = "#56B4E9",
            `Boosting + elements (no GP)` = "#CC79A7", `GPBoost + elements` = "#009E73",
            `Linear + elements (no GP)` = "#E69F00", `RF + elements (no GP)` = "#6F4E9C",
            `RF + GP + elements` = "#D55E00", `Boosting + elements + kriged Cu` = "#882255")
EL_SHP <- c(`GP (coords only)` = 16, `GP + elements (linear)` = 17,
            `Boosting + elements (no GP)` = 15, `GPBoost + elements` = 18,
            `Linear + elements (no GP)` = 4, `RF + elements (no GP)` = 3, `RF + GP + elements` = 7,
            `Boosting + elements + kriged Cu` = 8)
EL_MODELS <- Filter(function(m) (!isTRUE(m$optional) || (RUN_KRIG && have(m$f))) &&   # kriged only if RUN_KRIG
                                (!isTRUE(m$if_present) || have(m$f)), EL_MODELS)       # linear only once 19 ran
EL_PAL <- EL_PAL[vapply(EL_MODELS, `[[`, "", "name")]
if (all(vapply(EL_MODELS, function(m) have(m$f), logical(1)))) {
  EL <- do.call(rbind, lapply(EL_MODELS, function(m) {
    d <- read.csv(out_file(m$f))
    data.frame(model = m$name, repeat_id = d$repeat_id, CLUSTER_ID = d$CLUSTER_ID,
               obs = log10(d$observed_ppm), err = log10(d$predicted_ppm) - log10(d$observed_ppm))
  }))
  EL$model <- factor(EL$model, levels = names(EL_PAL))

  ## ---- (C1) per-fold RMSE + paired differences ------------------------------
  pf <- aggregate(err ~ model + repeat_id, EL, function(e) sqrt(mean(e^2)))
  names(pf)[3] <- "rmse"
  pm <- aggregate(rmse ~ model, pf, mean)
  c1a <- ggplot(pf, aes(model, rmse)) +
    geom_line(aes(group = repeat_id), colour = "grey80", linewidth = .4) +
    geom_point(aes(colour = model, shape = model), size = 1.6, alpha = .7) +
    geom_point(data = pm, aes(colour = model, shape = model), size = 4) +
    geom_text(data = pm, aes(label = sprintf("%.3f", rmse)), nudge_x = .32, size = 3, colour = INK) +
    scale_colour_manual(values = EL_PAL, guide = "none") + scale_shape_manual(values = EL_SHP, guide = "none") +
    scale_x_discrete(labels = function(x) vapply(x, function(z) paste(strwrap(z, 16), collapse = "\n"), "")) +
    labs(title = "RMSE per fold (grey lines = the same fold)",
         subtitle = "large symbol = mean over the 10 folds", x = NULL, y = "RMSE (log10)") + base_theme
  wide <- reshape(pf, idvar = "repeat_id", timevar = "model", direction = "wide")
  REFM <- as.character(pm$model[which.min(pm$rmse)])          # best model = the reference
  ref  <- wide[[paste0("rmse.", REFM)]]
  dd <- do.call(rbind, lapply(setdiff(names(EL_PAL), REFM), function(o)
    data.frame(vs = o, repeat_id = wide$repeat_id, d = ref - wide[[paste0("rmse.", o)]])))
  dd$vs <- factor(dd$vs, levels = rev(setdiff(names(EL_PAL), REFM)))
  ds <- do.call(rbind, lapply(split(dd, dd$vs), function(x)
    data.frame(vs = x$vs[1], m = mean(x$d), lab = sprintf("vs %s\nmean %+.3f | better in %d/%d folds",
               x$vs[1], mean(x$d), sum(x$d < 0), nrow(x)))))
  ylab_map <- setNames(ds$lab, as.character(ds$vs))
  c1b <- ggplot(dd, aes(d, vs)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = MUTED) +
    geom_point(aes(colour = vs, shape = vs), position = position_jitter(height = .12, seed = 1),
               size = 1.8, alpha = .75) +
    geom_point(data = ds, aes(m, vs), shape = 124, size = 7, colour = INK) +
    scale_y_discrete(labels = function(x) ylab_map[x]) +
    scale_colour_manual(values = EL_PAL, guide = "none") + scale_shape_manual(values = EL_SHP, guide = "none") +
    labs(title = sprintf("%s (best) minus each other model, per fold", REFM),
         subtitle = sprintf("< 0 = %s better in that fold; bar = mean", REFM),
         x = "RMSE difference (log10)", y = NULL) + base_theme
  ggsave(fig_file("fig_elements_folds.png"),
         (c1a | c1b) + patchwork::plot_layout(widths = c(1.15, 1)) +
           patchwork::plot_annotation(title = tlab("Cu from co-located elements: is the ranking robust across folds? (10 random folds)"),
             theme = theme(plot.title = element_text(face = "bold", size = 12))),
         width = 14.5, height = 5.6, dpi = 150)
  cat("fig_elements_folds.png written\n")

  ## ---- (C2) bias + RMSE by observed Cu level ---------------------------------
  brk <- unique(quantile(EL$obs[EL$model == "GP (coords only)"], seq(0, 1, length.out = 7)))
  EL$bin <- cut(EL$obs, brk, include.lowest = TRUE)
  lv <- levels(EL$bin)
  lab_ppm <- vapply(lv, function(s) { v <- as.numeric(strsplit(gsub("\\[|\\]|\\(|\\)", "", s), ",")[[1]])
    sprintf("%s-%s", format(signif(10^v[1], 2), big.mark = "'"), format(signif(10^v[2], 2), big.mark = "'")) }, "")
  bb <- aggregate(err ~ model + bin, EL, function(e) c(bias = mean(e), rmse = sqrt(mean(e^2)), n = length(e)))
  bb <- data.frame(model = bb$model, bin = bb$bin, bb$err)
  bb$x <- as.integer(bb$bin)
  nb <- aggregate(n ~ bin, bb[bb$model == "GP (coords only)", ], sum)
  xlabs <- sprintf("%s ppm\n(n=%d)", lab_ppm, nb$n[match(lv, nb$bin)] %/% 1)
  lvl_plot <- function(col, ttl, sub, hline = NULL) {
    p <- ggplot(bb, aes(x, .data[[col]], colour = model, shape = model)) +
      { if (!is.null(hline)) geom_hline(yintercept = hline, linetype = "dashed", colour = MUTED) } +
      geom_line(linewidth = .8) + geom_point(size = 2.6) +
      scale_colour_manual(values = EL_PAL, name = NULL) + scale_shape_manual(values = EL_SHP, name = NULL) +
      scale_x_continuous(breaks = seq_along(lv), labels = xlabs, expand = expansion(mult = .08)) +
      labs(title = ttl, subtitle = sub, x = tlab("Observed Cu (sextiles of the held-out values)"), y = "log10") + base_theme
    p
  }
  c2 <- (lvl_plot("bias", "Bias: mean(predicted - observed)",
                  "> 0 over-predicts, < 0 under-predicts; all models shrink toward the mean", 0) |
         lvl_plot("rmse", tlab("RMSE by observed Cu level"), "lower is better")) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(title = tlab("Where do the co-located elements help? Error by observed copper level"),
      theme = theme(plot.title = element_text(face = "bold", size = 12))) & theme(legend.position = "bottom")
  ggsave(fig_file("fig_elements_error_by_level.png"), c2, width = 13.5, height = 5.6, dpi = 150)
  cat("fig_elements_error_by_level.png written\n")
}

## ---- (C3b) SHAP dependence of the GPBoost + elements model (top 6 features) -------------------
if (have("elements_gpboost_shap_values.csv")) {
  ev <- read.csv(out_file("elements_gpboost_shap_importance.csv"), stringsAsFactors = FALSE)$Feature
  p  <- shap_dep_plot("elements_gpboost", "GPBoost + elements - SHAP dependence (top 6 features)", top = 6,
                      logx = setdiff(ev, c("X_km", "Y_km", SHAP_GP)))
  ggsave(fig_file("fig_elements_shap_dependence.png"), p, width = 13, height = 9.6, dpi = 150)
  cat("fig_elements_shap_dependence.png written\n")
}

## ---- (C3) Cu vs the most important elements (top 6 by mean |SHAP|), per measured E-spec level --
if (have("elements_gpboost_shap_importance.csv") && file.exists(RAW_CSV)) {
  imp <- read.csv(out_file("elements_gpboost_shap_importance.csv"), stringsAsFactors = FALSE)
  imp <- imp[imp$term == "trees", ]
  top <- head(setdiff(imp$Feature[order(-imp$mean_abs_shap)], c("X_km", "Y_km")), 6)
  esp <- read.csv(RAW_CSV, check.names = FALSE)
  col_of <- function(sym) { u <- toupper(sym)
    hit <- intersect(c(paste0(u, "PPM_S"), paste0(u, "PCT_S")), names(esp)); if (length(hit)) hit[1] else NA }
  rel <- do.call(rbind, lapply(top, function(s) {
    cc <- col_of(s); if (is.na(cc)) return(NULL)
    d <- merge(model[, c("CLUSTER_ID", "y_log10")], esp[, c("CLUSTER_ID", cc)], by = "CLUSTER_ID")
    x <- suppressWarnings(as.numeric(d[[cc]])); ok <- is.finite(x)
    unit <- if (grepl("PCT", cc)) "%" else "ppm"
    lev <- ifelse(x[ok] == 0, "<DL", format(x[ok], drop0trailing = TRUE, trim = TRUE))
    a <- aggregate(y ~ lev, data.frame(lev = lev, y = d$y_log10[ok]),
                   function(v) c(med = median(v), lo = quantile(v, .25), hi = quantile(v, .75), n = length(v)))
    a <- data.frame(element = sprintf("%s (%s)  mean|SHAP| %.3f", s, unit, imp$mean_abs_shap[imp$Feature == s]),
                    lev = a$lev, a$y)
    names(a)[3:6] <- c("med", "lo", "hi", "n")
    a <- a[a$n >= 5, ]
    num <- suppressWarnings(as.numeric(a$lev)); a$ord <- ifelse(a$lev == "<DL", -Inf, num)
    a <- a[order(a$ord), ]; a$pos <- seq_len(nrow(a)); a
  }))
  if (!is.null(rel) && nrow(rel)) {
    rel$element <- factor(rel$element, levels = unique(rel$element))
    rel$dl <- ifelse(rel$lev == "<DL", "below detection", "measured")
    med_all <- median(model$y_log10)
    c3 <- ggplot(rel, aes(pos, med)) +
      geom_hline(yintercept = med_all, linetype = "dashed", colour = MUTED) +
      geom_linerange(aes(ymin = lo, ymax = hi), colour = "#009E73", linewidth = .7) +
      geom_line(colour = "#009E73", linewidth = .5) +
      geom_point(aes(size = n, shape = dl), colour = "#009E73") +
      scale_shape_manual(values = c(`below detection` = 1, measured = 16), name = NULL) +
      scale_size_area(max_size = 4, name = "samples") +
      scale_x_continuous(breaks = function(l) NULL) +
      geom_text(aes(y = -Inf, label = lev), vjust = -0.4, size = 2.3, colour = MUTED, angle = 90, hjust = 0) +
      facet_wrap(~ element, scales = "free_x", ncol = 3) +
      labs(title = tlab("Copper against the six most important elements (GPBoost + elements)"),
           subtitle = tlab("point = median log10 Cu per measured E-spec level (only levels with >= 5 samples), bar = IQR; dashed = overall median; open = below detection"),
           x = "element concentration level (E-spec steps, increasing ->)", y = tlab("log10 Cu (ppm)")) +
      base_theme + theme(panel.grid.major.x = element_blank())
    ggsave(fig_file("fig_elements_relationships.png"), c3, width = 12.5, height = 7.2, dpi = 150)
    cat("fig_elements_relationships.png written\n")
  }
}

## ---- (C4) quantile models: what changes from random to k-means CV ------------
## Dumbbell per model: hollow = random 10-fold, filled = k-means 10-fold; the k-means value is
## labelled. Calibration is shown PER QUANTILE (where the ALD collapse actually happens).
if (have("kmeans_cv_quantile_metrics.csv")) {
  sq <- read.csv(out_file("kmeans_cv_quantile_metrics.csv"))
  SCP <- c(random = "#44AA99", kmeans = "#AA4499")
  SCL <- c(random = "random 10-fold", kmeans = "k-means 10-fold")
  sq$grp <- factor(c(loc = "location-only", cov = "with covariates", el = "co-located elements")[sq$grp],
                   levels = c("location-only", "with covariates", "co-located elements"))
  sq$model <- factor(sub(" \\+ cov", "", sq$model), levels = rev(unique(sub(" \\+ cov", "", sq$model))))
  W <- c("P(y <= Q25)  [%]", "P(y <= Q75)  [%]", "Interval width Q75 - Q25", "Mean pinball loss")
  mk <- function(col, w, scale, nominal, fmt)
    data.frame(sq[, c("model", "grp", "scheme")], what = w, v = scale * sq[[col]], nominal = nominal,
               lab = sprintf(fmt, scale * sq[[col]]))
  long <- rbind(mk("p_below_q25", W[1], 100, 25, "%.0f"), mk("p_below_q75", W[2], 100, 75, "%.0f"),
                mk("width_median", W[3], 1, NA, "%.2f"), mk("pinball_mean", W[4], 1, NA, "%.3f"))
  long$what   <- factor(long$what, levels = W)
  long$scheme <- factor(long$scheme, levels = c("random", "kmeans"))
  seg <- reshape(long[, c("model", "grp", "what", "scheme", "v")], idvar = c("model", "grp", "what"),
                 timevar = "scheme", direction = "wide")
  nom <- unique(long[!is.na(long$nominal), c("what", "nominal")])
  c4 <- ggplot(long, aes(v, model)) +
    geom_vline(data = nom, aes(xintercept = nominal), linetype = "dashed", colour = MUTED) +
    geom_segment(data = seg, aes(x = v.random, xend = v.kmeans, y = model, yend = model),
                 colour = "grey85", linewidth = 2.2, lineend = "round") +
    geom_point(aes(colour = scheme, shape = scheme), size = 3, stroke = 1.3, fill = "white") +
    geom_text(data = long[long$scheme == "kmeans", ], aes(label = lab), vjust = -1.05,
              size = 2.7, colour = INK) +
    scale_colour_manual(values = SCP, labels = SCL, name = NULL) +
    scale_shape_manual(values = c(random = 21, kmeans = 19), labels = SCL, name = NULL) +
    scale_x_continuous(expand = expansion(mult = .12)) +
    facet_grid(grp ~ what, scales = "free", space = "free_y", switch = "y") +
    labs(title = "Quantile models when extrapolating: random vs k-means CV",
         subtitle = "hollow = random 10-fold, filled = k-means 10-fold (value labelled); dashed = nominal. ALD = asymmetric Laplace, Gauss = mu +- 0.674 x predictive SD, quantile loss = pinball-loss boosting, conformal = mu + out-of-fold residual quantiles",
         x = NULL, y = NULL) +
    base_theme + theme(strip.text = element_text(face = "bold", size = 9.5, colour = INK),
                       strip.placement = "outside", strip.text.y.left = element_text(angle = 0),
                       panel.spacing.x = grid::unit(1.4, "lines"), panel.spacing.y = grid::unit(1, "lines"),
                       panel.grid.major.y = element_blank(),
                       panel.grid.major.x = element_line(colour = "#efefef", linewidth = .3))
  ggsave(fig_file("fig_kmeans_cv_quantile_shift.png"), c4, width = 14,
         height = 1.6 + 0.55 * nrow(unique(sq[, c("model", "grp")])), dpi = 150)
  cat("fig_kmeans_cv_quantile_shift.png written\n")
}

cat("\nFull diagnostics suite done ->", FIG, "\n")
