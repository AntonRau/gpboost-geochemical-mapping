## 13_diagnostics_extra.R -- diagnostics for the new models (10 Matern-shape GP,
## 11 quantile GP, 12 GPBoost) and a combined cross-model comparison.
## Run AFTER 10/11/12. Each block is skipped if its output CSV is missing, so it
## also works when only some of the new models have been run.
## Figures in output/figures/:
##   fig10_maternshape_perf.png   held-out scatter + error map + RMSE/fold
##   fig11_quantile_surfaces.png  lower / median / upper quantile maps + band width
##   fig11_quantile_calibration.png  per-fold 90% coverage + sorted interval plot
##   fig12_gpboost_perf.png       held-out scatter + error map + RMSE/fold
##   fig12_gpboost_surface.png    GPBoost prediction surface (+ SD)
##   fig12_gpboost_importance.png coordinate gain
##   fig_all_models_rmse.png      pooled RMSE(log10) across models (rewards the mean)
##   fig_all_models_mae.png       pooled MAE(log10) across models (rewards the median)

source("R/01_load_data.R")
source("functions/gp_helpers.R")
for (pkg in c("ggplot2", "patchwork", "sf", "FNN"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop(pkg, " missing")
library(ggplot2); library(patchwork)

FIG  <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
XLAB <- "Easting (km; NAD83 / UTM 11N)"; YLAB <- "Northing (km)"
base_theme <- theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 10))
have <- function(f) file.exists(file.path(OUT_DIR, f))

## ---- shared 3-panel held-out performance figure ---------------------------
perf_fig <- function(pred_file, title) {
  h <- read.csv(file.path(OUT_DIR, pred_file))
  h$le <- log10(h$predicted_ppm / h$observed_ppm)
  lims <- range(c(h$observed_ppm, h$predicted_ppm))
  sc <- ggplot(h, aes(observed_ppm, predicted_ppm)) +
    geom_point(size = .4, alpha = .12) + geom_abline(linetype = "dashed") +
    scale_x_log10(limits = lims) + scale_y_log10(limits = lims) + coord_equal() +
    labs(title = "Held-out: observed vs predicted",
         x = "Observed Cu (ppm)", y = "Prediction (ppm)") + base_theme
  agg <- aggregate(le ~ CLUSTER_ID, h, mean)
  agg <- merge(agg, model[, c("CLUSTER_ID", "X", "Y")], by = "CLUSTER_ID")
  lim <- max(abs(agg$le))
  em <- ggplot(agg, aes(X / 1000, Y / 1000, colour = le)) + geom_point(size = .9) +
    coord_equal() + scale_colour_gradient2(name = "log10(pred/obs)", limits = c(-lim, lim)) +
    labs(title = "Where does it miss? (red = over)", x = XLAB, y = YLAB) + base_theme
  fold <- aggregate(le ~ repeat_id, h, function(e) sqrt(mean(e^2)))
  names(fold)[2] <- "rmse_log10"
  fr <- ggplot(fold, aes(repeat_id, rmse_log10)) + geom_line() + geom_point(size = 1) +
    labs(title = "RMSE by fold", x = "Random split repeat", y = "RMSE (log10)") + base_theme
  (sc | em | fr) + patchwork::plot_annotation(
    title = title, theme = theme(plot.title = element_text(face = "bold")))
}

## ---- 10: Matern-estimate-shape GP -----------------------------------------
if (have("gp_maternshape_heldout_predictions.csv")) {
  ggsave(file.path(FIG, "fig10_maternshape_perf.png"),
         perf_fig("gp_maternshape_heldout_predictions.csv", "GP (Matern, estimated shape)"),
         width = 15, height = 5, dpi = 150)
  cat("fig10_maternshape_perf.png written\n")
}

## ---- 12: GPBoost (trees on coordinates + Matern GP) -----------------------
if (have("gpboost_heldout_predictions.csv")) {
  ggsave(file.path(FIG, "fig12_gpboost_perf.png"),
         perf_fig("gpboost_heldout_predictions.csv", "GPBoost (trees on coordinates + Matern GP)"),
         width = 15, height = 5, dpi = 150)
  cat("fig12_gpboost_perf.png written\n")
}
## GPBoost prediction surface (+ SD) -- now available since it is location-only
if (have("gpboost_prediction_grid.csv")) {
  gb <- read.csv(file.path(OUT_DIR, "gpboost_prediction_grid.csv"))
  s <- ggplot(gb, aes(X / 1000, Y / 1000, fill = gpboost_ppm)) + geom_raster() +
    geom_point(data = model, aes(X / 1000, Y / 1000), size = .1,
               colour = "white", alpha = .4, inherit.aes = FALSE) +
    coord_equal() + scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)") +
    labs(title = "GPBoost prediction", x = XLAB, y = YLAB) + base_theme
  panels <- s
  if (any(is.finite(gb$gpboost_sd_log10))) {
    u <- ggplot(gb, aes(X / 1000, Y / 1000, fill = gpboost_sd_log10)) + geom_raster() +
      coord_equal() + scale_fill_viridis_c(option = "magma", name = "SD (log10)") +
      labs(title = "GPBoost predictive uncertainty", x = XLAB, y = YLAB) + base_theme
    panels <- s | u
  }
  ggsave(file.path(FIG, "fig12_gpboost_surface.png"), panels, width = 11, height = 5, dpi = 150)
  cat("fig12_gpboost_surface.png written\n")
}
if (have("gpboost_feature_importance.csv")) {
  imp <- read.csv(file.path(OUT_DIR, "gpboost_feature_importance.csv"))
  gcol <- intersect(c("Gain", "gain"), names(imp))[1]
  imp <- imp[order(imp[[gcol]]), ]; imp$Feature <- factor(imp$Feature, levels = imp$Feature)
  p <- ggplot(imp, aes(Feature, .data[[gcol]])) +
    geom_col(fill = "#1b9e77") + coord_flip() +
    labs(title = "GPBoost: coordinate importance", x = NULL, y = "Gain (%)") + base_theme
  ggsave(file.path(FIG, "fig12_gpboost_importance.png"), p, width = 6, height = 3, dpi = 150)
  cat("fig12_gpboost_importance.png written\n")
}

## ---- 11: quantile GP surfaces + calibration -------------------------------
if (have("quantile_gp_prediction_grid.csv")) {
  g <- read.csv(file.path(OUT_DIR, "quantile_gp_prediction_grid.csv"))
  if (is.null(g$iqr_log10)) g$iqr_log10 <- g$hi_log10 - g$lo_log10
  lim <- range(c(g$lo_ppm, g$mid_ppm, g$hi_ppm))
  qmap <- function(col, ttl) ggplot(g, aes(X / 1000, Y / 1000, fill = .data[[col]])) +
    geom_raster() + coord_equal() +
    scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)", limits = lim) +
    labs(title = ttl, x = XLAB, y = YLAB) + base_theme
  bmap <- ggplot(g, aes(X / 1000, Y / 1000, fill = iqr_log10)) + geom_raster() + coord_equal() +
    scale_fill_viridis_c(option = "magma", name = "log10") +
    labs(title = "IQR width (Q75-Q25) = uncertainty", x = XLAB, y = YLAB) + base_theme
  ggsave(file.path(FIG, "fig11_quantile_surfaces.png"),
         (qmap("lo_ppm", "Lower (Q25)") | qmap("mid_ppm", "Median (Q50)") |
          qmap("hi_ppm", "Upper (Q75)") | bmap) + patchwork::plot_layout(guides = "collect"),
         width = 18, height = 5, dpi = 150)
  cat("fig11_quantile_surfaces.png written\n")
  ## posterior SE of each quantile estimate (epistemic; distinct from the IQR)
  if (!is.null(g$mid_se)) {
    se_lim <- range(c(g$lo_se, g$mid_se, g$hi_se), na.rm = TRUE)
    smap <- function(col, ttl) ggplot(g, aes(X / 1000, Y / 1000, fill = .data[[col]])) +
      geom_raster() + coord_equal() +
      scale_fill_viridis_c(option = "magma", name = "SE (log10)", limits = se_lim) +
      labs(title = ttl, x = XLAB, y = YLAB) + base_theme
    ggsave(file.path(FIG, "fig11_quantile_se.png"),
           (smap("lo_se", "SE of Q25") | smap("mid_se", "SE of Q50") | smap("hi_se", "SE of Q75")) +
             patchwork::plot_layout(guides = "collect") +
             patchwork::plot_annotation(
               title = "Posterior standard error of each quantile estimate (how well we know the line)",
               theme = theme(plot.title = element_text(face = "bold", size = 10))),
           width = 15, height = 5, dpi = 150)
    cat("fig11_quantile_se.png written\n")
  }
}
if (have("quantile_gp_heldout_predictions.csv")) {
  h <- read.csv(file.path(OUT_DIR, "quantile_gp_heldout_predictions.csv"))
  ## (a) sorted interval plot: held-out localities ordered by predicted median
  ho <- aggregate(cbind(observed_log10, qlo_log10, qmid_log10, qhi_log10) ~ CLUSTER_ID, h, mean)
  ho <- ho[order(ho$qmid_log10), ]; ho$rank <- seq_len(nrow(ho))
  ho$inside <- ho$observed_log10 >= ho$qlo_log10 & ho$observed_log10 <= ho$qhi_log10
  cov <- mean(ho$inside)
  iv <- ggplot(ho, aes(rank)) +
    geom_ribbon(aes(ymin = qlo_log10, ymax = qhi_log10), fill = "#8da0cb", alpha = .5) +
    geom_line(aes(y = qmid_log10), colour = "#3b3b6d", linewidth = .3) +
    geom_point(aes(y = observed_log10, colour = inside), size = .5) +
    scale_colour_manual(values = c("TRUE" = "grey30", "FALSE" = "#d95f02"),
                        name = NULL, labels = c("outside", "inside")) +
    labs(title = sprintf("Held-out IQR intervals [Q25,Q75] (coverage %.0f%%, nominal 50%%)", 100 * cov),
         x = "Locality (sorted by predicted median)", y = "log10 Cu") + base_theme
  ## (b) per-fold coverage
  if (have("quantile_gp_cv_summary.csv")) {
    cv <- read.csv(file.path(OUT_DIR, "quantile_gp_cv_summary.csv"))
    cvp <- ggplot(cv, aes(repeat_id, 100 * coverage)) +
      geom_hline(yintercept = 50, linetype = "dashed", colour = "#d95f02") +
      geom_line() + geom_point(size = 1) +
      labs(title = "Per-fold IQR coverage (nominal 50%)", x = "Random split repeat", y = "Coverage (%)") + base_theme
    ggsave(file.path(FIG, "fig11_quantile_calibration.png"), (iv | cvp),
           width = 14, height = 5, dpi = 150)
  } else {
    ggsave(file.path(FIG, "fig11_quantile_calibration.png"), iv, width = 8, height = 5, dpi = 150)
  }
  cat("fig11_quantile_calibration.png written\n")
}

## ---- combined: pooled RMSE AND MAE (log10) across every model that has run -
## RMSE is minimised by the conditional MEAN, MAE by the MEDIAN -- so the two
## metrics rank the mean-models (GP/GPBoost/IDW) and the median-models (quantile
## GPs) differently. Showing both is the fair comparison.
rows <- list()
add2 <- function(name, obs, predlog) {
  d <- predlog - log10(obs)
  rows[[name]] <<- c(rmse = sqrt(mean(d^2)), mae = mean(abs(d)))
}
addf <- function(name, f) if (have(f)) { h <- read.csv(file.path(OUT_DIR, f))
  add2(name, h$observed_ppm, log10(h$predicted_ppm)) }
addf("GP (Matern 3/2)",    "gp_random_heldout_predictions.csv")
addf("GP (est. shape)",    "gp_maternshape_heldout_predictions.csv")
addf("GPBoost (location)", "gpboost_heldout_predictions.csv")
addf("IDW",                "idw_random_heldout_predictions.csv")
if (have("quantile_gp_heldout_predictions.csv")) {
  h <- read.csv(file.path(OUT_DIR, "quantile_gp_heldout_predictions.csv"))
  add2("Quantile GP (median)", h$observed_ppm, h$qmid_log10) }
if (have("quantile_gpboost_heldout_predictions.csv")) {
  h <- read.csv(file.path(OUT_DIR, "quantile_gpboost_heldout_predictions.csv"))
  add2("Quantile GPBoost (median)", h$observed_ppm, h$qmid_log10) }

if (length(rows)) {
  M <- do.call(rbind, rows); df <- data.frame(model = rownames(M), rmse = M[, "rmse"], mae = M[, "mae"])
  bar <- function(metric, ttl, xlab) {
    d <- df[order(df[[metric]]), ]; d$model <- factor(d$model, levels = d$model)
    ggplot(d, aes(model, .data[[metric]])) + geom_col(fill = "#4575b4") +
      geom_text(aes(label = sprintf("%.3f", .data[[metric]])), hjust = -0.15, size = 3) +
      coord_flip(clip = "off") + ylim(0, max(d[[metric]]) * 1.12) +
      labs(title = ttl, x = NULL, y = xlab) + base_theme
  }
  ggsave(file.path(FIG, "fig_all_models_rmse.png"),
         bar("rmse", "Pooled RMSE(log10) -- rewards the MEAN (lower is better)", "RMSE (log10)"),
         width = 8, height = 4.5, dpi = 150)
  ggsave(file.path(FIG, "fig_all_models_mae.png"),
         bar("mae", "Pooled MAE(log10) -- rewards the MEDIAN (lower is better)", "MAE (log10)"),
         width = 8, height = 4.5, dpi = 150)
  cat("fig_all_models_rmse.png + fig_all_models_mae.png written\n")
  cat("\n== pooled error summary (log10) ==\n")
  print(round(df[order(df$rmse), c("rmse", "mae")], 3))
}
cat("\nExtra diagnostics done ->", FIG, "\n")
