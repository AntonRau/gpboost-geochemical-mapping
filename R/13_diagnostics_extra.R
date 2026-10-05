## 13_diagnostics_extra.R -- diagnostics for the models that 08 does not cover
## (Matern-shape GP, quantile GP, GPBoost + their covariate twins) and the combined
## cross-model error comparison. Run AFTER 10/11/12/14/15/16/17/18. Every block is
## skipped if its output CSV is missing, so it works when only some models have run.
##
## Figures in output/figures/:
##   fig10_maternshape_perf.png            held-out scatter + error map + RMSE/fold
##   fig11_quantile_surfaces[_cov].png     lower/median/upper quantile maps + IQR
##   fig11_quantile_se[_cov].png           posterior SE of each quantile
##   fig11_quantile_calibration[_cov].png  sorted interval plot + per-fold coverage
##   fig12_gpboost_perf[_cov].png          held-out scatter + error map + RMSE/fold
##   fig12_gpboost_surface[_cov].png       GPBoost prediction surface (+ SD)
##   fig12_gpboost_importance[_cov].png    feature gain (coords only vs +covariates)
##   fig_all_models_rmse.png               pooled RMSE (log10), MEAN-prediction models only
##   fig_all_models_mae.png                pooled MAE  (log10), all models (incl. quantile medians)
##   fig_quantile_pinball.png              mean pinball loss, quantile models only

source("R/01_load_data.R")
source("functions/gp_helpers.R")
for (pkg in c("ggplot2", "patchwork", "sf", "FNN"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop(pkg, " missing")
library(ggplot2); library(patchwork)

FIG  <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
XLAB <- "Easting (km; NAD83 / UTM 11N)"; YLAB <- "Northing (km)"
INK <- "#222222"; MUTED <- "#6b6b6b"; GRIDC <- "#e6e6e6"
ACCENT <- "#0072B2"; BEST <- "#009E73"; MUTEDBAR <- "#bcd0e8"
base_theme <- theme_minimal(base_size = 10.5) + theme(
  plot.title      = element_text(face = "bold", size = 11, colour = INK),
  plot.subtitle   = element_text(size = 9, colour = MUTED),
  axis.title      = element_text(size = 9, colour = MUTED),
  axis.text       = element_text(colour = MUTED),
  panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = GRIDC, linewidth = .3),
  legend.position = "bottom", legend.title = element_text(size = 9, colour = MUTED),
  plot.title.position = "plot")
map_theme <- base_theme + theme(panel.grid.major = element_blank())
have <- function(f) file.exists(file.path(OUT_DIR, f))

## ---- shared 3-panel held-out performance figure ---------------------------
perf_fig <- function(pred_file, title, col = ACCENT) {
  h <- read.csv(file.path(OUT_DIR, pred_file))
  h$le <- log10(h$predicted_ppm / h$observed_ppm)
  rmse <- sqrt(mean(h$le^2)); mae <- mean(abs(h$le))
  lims <- range(c(h$observed_ppm, h$predicted_ppm))
  sc <- ggplot(h, aes(observed_ppm, predicted_ppm)) +
    geom_point(size = .5, alpha = .12, colour = col) + geom_abline(linetype = "dashed", colour = MUTED) +
    annotate("text", x = lims[1], y = lims[2], hjust = 0, vjust = 1, size = 3, colour = INK,
             label = sprintf("RMSE %.3f\nMAE  %.3f", rmse, mae)) +
    scale_x_log10(limits = lims) + scale_y_log10(limits = lims) + coord_equal() +
    labs(title = "Held-out: observed vs predicted",
         x = "Observed Cu (ppm)", y = "Prediction (ppm)") + base_theme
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

## ---- 12 / 16: GPBoost perf + surface + importance (location-only and +cov) --
gpboost_block <- function(suffix, title, col) {
  predf <- sprintf("gpboost%s_heldout_predictions.csv", suffix)
  gridf <- sprintf("gpboost%s_prediction_grid.csv", suffix)
  impf  <- sprintf("gpboost%s_feature_importance.csv", suffix)
  ppmc  <- sprintf("gpboost%s_ppm", suffix); sdc <- sprintf("gpboost%s_sd_log10", suffix)
  tag   <- if (suffix == "_cov") "_cov" else ""
  if (have(predf)) {
    ggsave(file.path(FIG, sprintf("fig12_gpboost_perf%s.png", tag)),
           perf_fig(predf, title, col), width = 15, height = 5, dpi = 150)
    cat(sprintf("fig12_gpboost_perf%s.png written\n", tag))
  }
  if (have(gridf)) {
    gb <- read.csv(file.path(OUT_DIR, gridf))
    s <- ggplot(gb, aes(X / 1000, Y / 1000, fill = .data[[ppmc]])) + geom_raster() +
      geom_point(data = model, aes(X / 1000, Y / 1000), size = .1,
                 colour = "white", alpha = .4, inherit.aes = FALSE) +
      coord_equal() + scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)") +
      labs(title = paste(title, "- prediction"), x = XLAB, y = YLAB) + map_theme
    panels <- s
    if (!is.null(gb[[sdc]]) && any(is.finite(gb[[sdc]]))) {
      u <- ggplot(gb, aes(X / 1000, Y / 1000, fill = .data[[sdc]])) + geom_raster() +
        coord_equal() + scale_fill_viridis_c(option = "magma", name = "SD (log10)") +
        labs(title = "predictive uncertainty", x = XLAB, y = YLAB) + map_theme
      panels <- s | u
    }
    ggsave(file.path(FIG, sprintf("fig12_gpboost_surface%s.png", tag)), panels,
           width = 11, height = 5, dpi = 150)
    cat(sprintf("fig12_gpboost_surface%s.png written\n", tag))
  }
  if (have(impf)) {
    imp <- read.csv(file.path(OUT_DIR, impf))
    gcol <- intersect(c("Gain", "gain"), names(imp))[1]
    imp <- imp[order(imp[[gcol]]), ]; imp$Feature <- factor(imp$Feature, levels = imp$Feature)
    p <- ggplot(imp, aes(Feature, .data[[gcol]])) +
      geom_col(fill = col, width = .7) + coord_flip() +
      labs(title = paste(title, "- feature gain"), x = NULL, y = "Gain (%)") + base_theme
    ggsave(file.path(FIG, sprintf("fig12_gpboost_importance%s.png", tag)), p,
           width = 6.5, height = max(3, 0.32 * nrow(imp)), dpi = 150)
    cat(sprintf("fig12_gpboost_importance%s.png written\n", tag))
  }
}
gpboost_block("",     "GPBoost (coords + Matern GP)",      "#009E73")
gpboost_block("_cov", "GPBoost + terrain + Sentinel",      "#CC79A7")

## ---- 11 / 17: quantile GP surfaces + SE + calibration (location-only, +cov) --
quantile_block <- function(gridf, heldf, cvf, tag, title) {
  if (have(gridf)) {
    g <- read.csv(file.path(OUT_DIR, gridf))
    if (is.null(g$iqr_log10)) g$iqr_log10 <- g$hi_log10 - g$lo_log10
    lim <- range(c(g$lo_ppm, g$mid_ppm, g$hi_ppm))
    qmap <- function(col, ttl) ggplot(g, aes(X / 1000, Y / 1000, fill = .data[[col]])) +
      geom_raster() + coord_equal() +
      scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)", limits = lim) +
      labs(title = ttl, x = NULL, y = NULL) + map_theme
    bmap <- ggplot(g, aes(X / 1000, Y / 1000, fill = iqr_log10)) + geom_raster() + coord_equal() +
      scale_fill_viridis_c(option = "magma", name = "log10") +
      labs(title = "IQR width (Q75-Q25)", x = NULL, y = NULL) + map_theme
    ggsave(file.path(FIG, sprintf("fig11_quantile_surfaces%s.png", tag)),
           (qmap("lo_ppm", "Lower (Q25)") | qmap("mid_ppm", "Median (Q50)") |
            qmap("hi_ppm", "Upper (Q75)") | bmap) + patchwork::plot_layout(guides = "collect") +
             patchwork::plot_annotation(title = title,
               theme = theme(plot.title = element_text(face = "bold", size = 11))),
           width = 18, height = 5, dpi = 150)
    cat(sprintf("fig11_quantile_surfaces%s.png written\n", tag))
    if (!is.null(g$mid_se)) {
      se_lim <- range(c(g$lo_se, g$mid_se, g$hi_se), na.rm = TRUE)
      smap <- function(col, ttl) ggplot(g, aes(X / 1000, Y / 1000, fill = .data[[col]])) +
        geom_raster() + coord_equal() +
        scale_fill_viridis_c(option = "magma", name = "SE (log10)", limits = se_lim) +
        labs(title = ttl, x = NULL, y = NULL) + map_theme
      ggsave(file.path(FIG, sprintf("fig11_quantile_se%s.png", tag)),
             (smap("lo_se", "SE of Q25") | smap("mid_se", "SE of Q50") | smap("hi_se", "SE of Q75")) +
               patchwork::plot_layout(guides = "collect") + patchwork::plot_annotation(
                 title = paste(title, "- posterior SE of each quantile (how well we know the line)"),
                 theme = theme(plot.title = element_text(face = "bold", size = 10))),
             width = 15, height = 5, dpi = 150)
      cat(sprintf("fig11_quantile_se%s.png written\n", tag))
    }
  }
  if (have(heldf)) {
    h <- read.csv(file.path(OUT_DIR, heldf))
    ho <- aggregate(cbind(observed_log10, qlo_log10, qmid_log10, qhi_log10) ~ CLUSTER_ID, h, mean)
    ho <- ho[order(ho$qmid_log10), ]; ho$rank <- seq_len(nrow(ho))
    ho$inside <- ho$observed_log10 >= ho$qlo_log10 & ho$observed_log10 <= ho$qhi_log10
    cov <- mean(ho$inside)
    iv <- ggplot(ho, aes(rank)) +
      geom_ribbon(aes(ymin = qlo_log10, ymax = qhi_log10), fill = "#9bb0d6", alpha = .5) +
      geom_line(aes(y = qmid_log10), colour = "#3b3b6d", linewidth = .3) +
      geom_point(aes(y = observed_log10, colour = inside), size = .5) +
      scale_colour_manual(values = c("TRUE" = "grey30", "FALSE" = "#D55E00"),
                          name = NULL, labels = c("outside", "inside")) +
      labs(title = sprintf("Held-out IQR [Q25,Q75] (coverage %.0f%%, nominal 50%%)", 100 * cov),
           x = "Locality (sorted by predicted median)", y = "log10 Cu") + base_theme
    if (have(cvf)) {
      cv <- read.csv(file.path(OUT_DIR, cvf))
      cvp <- ggplot(cv, aes(repeat_id, 100 * coverage)) +
        geom_hline(yintercept = 50, linetype = "dashed", colour = "#D55E00") +
        geom_line(colour = ACCENT) + geom_point(size = 1, colour = ACCENT) +
        labs(title = "Per-fold IQR coverage (nominal 50%)", x = "Random split repeat",
             y = "Coverage (%)") + base_theme
      ggsave(file.path(FIG, sprintf("fig11_quantile_calibration%s.png", tag)), (iv | cvp),
             width = 14, height = 5, dpi = 150)
    } else {
      ggsave(file.path(FIG, sprintf("fig11_quantile_calibration%s.png", tag)), iv,
             width = 8, height = 5, dpi = 150)
    }
    cat(sprintf("fig11_quantile_calibration%s.png written\n", tag))
  }
}
quantile_block("quantile_gp_prediction_grid.csv", "quantile_gp_heldout_predictions.csv",
               "quantile_gp_cv_summary.csv", "", "Quantile GP (location-only)")
quantile_block("quantile_gp_cov_prediction_grid.csv", "quantile_gp_cov_heldout_predictions.csv",
               "quantile_gp_cov_cv_summary.csv", "_cov", "Quantile GP + terrain + Sentinel")

## ---- combined cross-model comparison --------------------------------------
## RMSE is minimised by the conditional MEAN, MAE by the MEDIAN. The quantile models
## target the MEDIAN (and the quantiles), so judging them by RMSE is unfair (and RMSE
## is dominated by a few tail predictions). So:
##   - RMSE bar: MEAN-prediction models only (GP / GPBoost / IDW, +cov).
##   - MAE  bar: all models, incl. the quantile medians (MAE rewards the median).
##   - Pinball bar: the quantile models only (their proper scoring rule).
rows <- list(); is_quant <- character(0)
add2 <- function(name, obs, predlog) {
  d <- predlog - log10(obs); rows[[name]] <<- c(rmse = sqrt(mean(d^2)), mae = mean(abs(d))) }
addf <- function(name, f) if (have(f)) { h <- read.csv(file.path(OUT_DIR, f))
  add2(name, h$observed_ppm, log10(h$predicted_ppm)) }
addq <- function(name, f) if (have(f)) { h <- read.csv(file.path(OUT_DIR, f))
  add2(name, h$observed_ppm, h$qmid_log10); is_quant <<- c(is_quant, name) }
addf("GP (Matern 3/2)",      "gp_random_heldout_predictions.csv")
addf("GP (est. shape)",      "gp_maternshape_heldout_predictions.csv")
addf("GP + cov",             "gp_cov_heldout_predictions.csv")
addf("GPBoost",              "gpboost_heldout_predictions.csv")
addf("GPBoost + cov",        "gpboost_cov_heldout_predictions.csv")
addf("GP (cov mean+kernel)", "gp_kernelcov_heldout_predictions.csv")
addf("IDW",                  "idw_random_heldout_predictions.csv")
addq("Quantile GP (median)",          "quantile_gp_heldout_predictions.csv")
addq("Quantile GP + cov (median)",    "quantile_gp_cov_heldout_predictions.csv")
addq("Quantile GPBoost (median)",     "quantile_gpboost_heldout_predictions.csv")
addq("Quantile GPBoost + cov (med.)", "quantile_gpboost_cov_heldout_predictions.csv")

## generic horizontal bar: lowest value highlighted, direct labels
bar <- function(d, metric, ttl, xlab) {
  d <- d[order(d[[metric]]), ]; d$model <- factor(d$model, levels = d$model)
  d$hl <- c("best", rep("rest", nrow(d) - 1))
  ggplot(d, aes(model, .data[[metric]], fill = hl)) + geom_col(width = .72) +
    geom_text(aes(label = sprintf("%.3f", .data[[metric]])), hjust = -0.15, size = 3, colour = INK) +
    scale_fill_manual(values = c(best = BEST, rest = MUTEDBAR), guide = "none") +
    coord_flip(clip = "off") + ylim(0, max(d[[metric]]) * 1.12) +
    labs(title = ttl, x = NULL, y = xlab) + base_theme +
    theme(panel.grid.major.y = element_blank())
}

if (length(rows)) {
  M <- do.call(rbind, rows)
  df <- data.frame(model = rownames(M), rmse = M[, "rmse"], mae = M[, "mae"])
  df_rmse <- df[!(df$model %in% is_quant), ]          # MEAN-models only in the RMSE bar
  ggsave(file.path(FIG, "fig_all_models_rmse.png"),
         bar(df_rmse, "rmse", "Pooled RMSE(log10), mean-prediction models - rewards the MEAN (lower is better)",
             "RMSE (log10)"),
         width = 8.5, height = 0.5 * nrow(df_rmse) + 1.5, dpi = 150)
  ggsave(file.path(FIG, "fig_all_models_mae.png"),
         bar(df, "mae", "Pooled MAE(log10), all models - rewards the MEDIAN (lower is better)",
             "MAE (log10)"),
         width = 8.5, height = 0.5 * nrow(df) + 1.5, dpi = 150)
  cat("fig_all_models_rmse.png (mean-models) + fig_all_models_mae.png (all) written\n")
  cat("\n== pooled error summary (log10) ==\n")
  print(round(df[order(df$rmse), c("rmse", "mae")], 3))
}

## ---- pinball loss: the proper scoring rule for the quantile models ---------
## mean over folds of the average pinball across tau = 0.25/0.5/0.75 (lower is better).
pb <- list()
addpb <- function(name, f) if (have(f)) {
  cv <- read.csv(file.path(OUT_DIR, f))
  cols <- intersect(c("pinball_lo", "pinball_mid", "pinball_hi"), names(cv))
  if (length(cols)) pb[[name]] <<- mean(rowMeans(cv[, cols, drop = FALSE]))
}
addpb("Quantile GP",              "quantile_gp_cv_summary.csv")
addpb("Quantile GP + cov",        "quantile_gp_cov_cv_summary.csv")
addpb("Quantile GPBoost",         "quantile_gpboost_cv_summary.csv")
addpb("Quantile GPBoost + cov",   "quantile_gpboost_cov_cv_summary.csv")
if (length(pb)) {
  dpb <- data.frame(model = names(pb), pinball = unlist(pb))
  ggsave(file.path(FIG, "fig_quantile_pinball.png"),
         bar(dpb, "pinball", "Mean pinball loss (tau 0.25/0.5/0.75) - quantile models (lower is better)",
             "Pinball loss (log10 scale)"),
         width = 8.5, height = 0.5 * nrow(dpb) + 1.5, dpi = 150)
  cat("fig_quantile_pinball.png written\n")
  cat("\n== mean pinball loss (quantile models) ==\n")
  print(round(dpb[order(dpb$pinball), "pinball", drop = FALSE], 4))
}
cat("\nExtra diagnostics done ->", FIG, "\n")
