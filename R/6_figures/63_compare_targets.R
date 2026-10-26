## 63_compare_targets.R -- all modelled elements side by side (after run_all.R per TARGET, or run_targets.R).
## Reads only the result CSVs of output[_nu..]/<TARGET>/ and writes output[_nu..]/_comparison/:
##   pooled_error_by_target.csv     pooled RMSE / MAE (log10) per model and element, random CV (61)
##   kmeans_cv_by_target.csv        RMSE random vs k-means CV per model and element (40)
##   quantile_by_target.csv         pinball / calibration / width per quantile model and element (61)
##   fig_compare_targets_rmse.png        relative RMSE per model, one colour per element
##   fig_compare_targets_kmeans.png      relative RMSE random vs k-means CV per element
##   fig_compare_targets_quantile.png    relative pinball + 50 % coverage per element
## The elements differ in spread (sd of log10 value), so the figures use RELATIVE errors:
##   relative RMSE = RMSE / sd(log10 y)   (1 = no better than predicting the mean of the element)
##   relative pinball = pinball / sd(log10 y)
## Missing targets / files are skipped. Set TARGETS_CMP before source() to choose the elements.

source("R/0_data/00_setup.R")
if (!exists("TARGETS_CMP")) TARGETS_CMP <- names(TARGETS)
CMP_DIR <- file.path(OUT_BASE, "_comparison"); dir.create(CMP_DIR, showWarnings = FALSE, recursive = TRUE)
res_of  <- function(t, stage, f) file.path(OUT_BASE, t, "results", stage, f)
rd      <- function(p) if (file.exists(p)) utils::read.csv(p, stringsAsFactors = FALSE) else NULL
sd_y    <- vapply(TARGETS_CMP, function(t) { m <- rd(file.path(PROC_DIR, t, "model.csv"))
  if (is.null(m)) NA_real_ else stats::sd(m$y_log10) }, 0)
n_y     <- vapply(TARGETS_CMP, function(t) { m <- rd(file.path(PROC_DIR, t, "model.csv"))
  if (is.null(m)) NA_integer_ else nrow(m) }, 0L)
collect <- function(stage, f) do.call(rbind, lapply(TARGETS_CMP, function(t) {
  d <- rd(res_of(t, stage, f)); if (is.null(d) || !nrow(d)) return(NULL)
  cbind(target = t, n_localities = n_y[[t]], sd_log10 = sd_y[[t]], d) }))

PE <- collect("1_mean", "pooled_error_comparison.csv")
KM <- collect("4_kmeans_cv", "kmeans_cv_metrics.csv")
QT <- collect("2_quantile", "quantile_model_comparison.csv")
if (!is.null(PE)) { PE$rmse_rel <- PE$rmse / PE$sd_log10; PE$mae_rel <- PE$mae / PE$sd_log10
  write.csv(PE, file.path(CMP_DIR, "pooled_error_by_target.csv"), row.names = FALSE) }
if (!is.null(KM)) { KM$rmse_rel <- KM$rmse_log10 / KM$sd_log10
  write.csv(KM, file.path(CMP_DIR, "kmeans_cv_by_target.csv"), row.names = FALSE) }
if (!is.null(QT)) { QT$pinball_rel <- QT$pinball_mean / QT$sd_log10
  write.csv(QT, file.path(CMP_DIR, "quantile_by_target.csv"), row.names = FALSE) }
cat(sprintf("Cross-target comparison of %s -> %s\n",
            paste(unique(c(PE$target, KM$target, QT$target)), collapse = ", "), CMP_DIR))
if (!is.null(PE)) {
  cat("\n== pooled RMSE (log10), random CV: model x element ==\n")
  w <- reshape(PE[, c("model", "target", "rmse")], idvar = "model", timevar = "target", direction = "wide")
  names(w) <- sub("^rmse\\.", "", names(w)); w[, -1] <- round(w[, -1], 3); print(w, row.names = FALSE)
}

if (requireNamespace("ggplot2", quietly = TRUE) && (!is.null(PE) || !is.null(KM) || !is.null(QT))) {
  library(ggplot2)
  T_PAL <- c(Cu = "#E69F00", Fe = "#0072B2", Ca = "#009E73", Ni = "#CC79A7")   # colour = element (+ shape)
  T_SHP <- c(Cu = 16, Fe = 17, Ca = 15, Ni = 18)
  GRP   <- c(loc = "location-only", cov = "with covariates", el = "co-located elements")
  th <- theme_minimal(base_size = 10.5) + theme(panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 11.5), plot.subtitle = element_text(size = 9, colour = "#6b6b6b"),
    legend.position = "bottom", strip.text = element_text(face = "bold"), plot.title.position = "plot")
  dots <- function(d, x, xlab, ttl, sub, ref = NULL, facet = "grp") {
    d$target <- factor(d$target, levels = intersect(names(T_PAL), d$target))
    ord <- aggregate(d[[x]], list(model = d$model), mean, na.rm = TRUE)
    d$model <- factor(d$model, levels = ord$model[order(-ord$x)])
    p <- ggplot(d, aes(.data[[x]], model, colour = target, shape = target)) +
      { if (!is.null(ref)) geom_vline(xintercept = ref, linetype = "dashed", colour = "#6b6b6b") } +
      geom_point(size = 2.6, alpha = .9) +
      scale_colour_manual(values = T_PAL, name = NULL) + scale_shape_manual(values = T_SHP, name = NULL) +
      labs(title = ttl, subtitle = sub, x = xlab, y = NULL) + th
    if (!is.null(facet) && facet %in% names(d))
      p <- p + facet_wrap(stats::as.formula(paste("~", facet)), scales = "free_y", ncol = 1)
    p
  }
  hgt <- function(d, facet = "grp") 1.6 + 0.24 * nrow(unique(d[, intersect(c("model", facet), names(d)), drop = FALSE]))
  if (!is.null(PE)) {
    PE$grp <- factor(GRP[PE$grp], levels = GRP)
    p <- dots(PE, "rmse_rel", "RMSE / sd(log10 value)  (1 = mean-only prediction; lower is better)",
              "Pooled RMSE by element (random 10-fold CV)",
              "relative to each element's spread, so the elements are comparable", ref = 1)
    ggsave(file.path(CMP_DIR, "fig_compare_targets_rmse.png"), p, width = 9, height = hgt(PE), dpi = 150)
  }
  if (!is.null(KM)) {
    KM$scheme <- factor(c(random = "random 10-fold", kmeans = "k-means 10-fold")[KM$scheme],
                        levels = c("random 10-fold", "k-means 10-fold"))
    p <- dots(KM, "rmse_rel", "RMSE / sd(log10 value)  (lower is better)",
              "Random vs k-means CV by element", "one panel per CV scheme", ref = 1, facet = "scheme") +
      facet_wrap(~ scheme, nrow = 1)
    ggsave(file.path(CMP_DIR, "fig_compare_targets_kmeans.png"), p, width = 11,
           height = 1.6 + 0.24 * length(unique(KM$model)), dpi = 150)
  }
  if (!is.null(QT)) {
    QT$grp <- factor(GRP[QT$grp], levels = GRP)
    pa <- dots(QT, "pinball_rel", "mean pinball / sd(log10 value)  (lower is better)",
               "Quantile models by element: accuracy", "tau = 0.25 / 0.75, random CV")
    pb <- dots(QT, "coverage_50", "P(Q25 <= y <= Q75)  (nominal 0.50, dashed)",
               "Quantile models by element: calibration", "share of held-out values inside the 50 % interval", ref = 0.5)
    if (requireNamespace("patchwork", quietly = TRUE)) {
      ggsave(file.path(CMP_DIR, "fig_compare_targets_quantile.png"),
             patchwork::wrap_plots(pa, pb, nrow = 1) + patchwork::plot_layout(guides = "collect") &
               theme(legend.position = "bottom"), width = 15, height = hgt(QT), dpi = 150)
    } else ggsave(file.path(CMP_DIR, "fig_compare_targets_quantile.png"), pa, width = 9, height = hgt(QT), dpi = 150)
  }
  cat("figures written to", CMP_DIR, "\n")
}
