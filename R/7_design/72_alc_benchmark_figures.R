## 72_alc_benchmark_figures.R -- learning curves of the retrospective benchmark (after 71_alc_benchmark.R).
## Reads every results/7_design/alc_bench_<scenario>_s<seed>_<strategy>.csv of the TARGET, averages the
## metrics over the seeds at every number of added samples and draws one figure per scenario:
## test RMSE, misclassification at the cutoff, pinball loss of the 50 % interval, integrated latent variance
## (+ the weighted variances) vs. number of added samples, one line per strategy (mean, band = +/- 1 SE).
## Summary table alc_bench_summary.csv: per scenario x strategy x metric the mean over the curve (= area
## under the learning curve / budget), its ratio to random, and the value at the end of the budget.
##
## Run:  FIX_NU <- 0.5; TARGET <- "Cu"; source("R/7_design/72_alc_benchmark_figures.R")
## Figures (figures/7_design): fig_alc_bench_<scenario>.png, fig_alc_bench_grid_<scenario>.png

source("R/0_data/00_setup.R")
library(ggplot2); library(patchwork)

fs <- list.files(file.path(RES_ROOT, "7_design"), pattern = "^alc_bench_.*\\.csv$", full.names = TRUE)
if (!length(fs)) stop("no alc_bench_*.csv in ", file.path(RES_ROOT, "7_design"), " -- run 71_alc_benchmark.R first")
B <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE))
cat(sprintf("%d runs: %s\n", length(fs), paste(vapply(split(B, B$scenario), function(z)
  sprintf("%s: %d seeds x %d strategies", z$scenario[1], length(unique(z$seed)), length(unique(z$strategy))), ""), collapse = "; ")))

STRAT <- c(alc_map = "ALC-map", alc_cut = "ALC-cut", alc_rich = "ALC-rich", alm = "ALM (max variance)",
           random = "random", maximin = "maximin (space filling)")
PAL   <- c("ALC-map" = "#4477AA", "ALC-cut" = "#EE6677", "ALC-rich" = "#228833", "ALM (max variance)" = "#CCBB44",
           "random" = "#BBBBBB", "maximin (space filling)" = "#AA3377")
METRICS <- c(rmse = "test RMSE (log10)", misclass = "test misclassification at the cutoff", pinball50 = "test pinball loss, 50 % interval",
             ivar_map = "integrated latent variance (grid)", ivar_cut = "latent variance, cut-weighted", ivar_rich = "latent variance, rich-weighted",
             exp_misclass = "expected misclassified share of the grid", cover50 = "test coverage of the 50 % interval", brier = "test Brier score, P(y > c)")
B$Strategy <- factor(STRAT[B$strategy], levels = STRAT)

## mean and SE over the seeds at every n_added
agg <- do.call(rbind, lapply(split(B, list(B$scenario, B$strategy, B$n_added), drop = TRUE), function(z) {
  out <- data.frame(scenario = z$scenario[1], strategy = z$strategy[1], Strategy = z$Strategy[1], n_added = z$n_added[1], n_seeds = nrow(z))
  for (m in names(METRICS)) { v <- z[[m]]; out[[m]] <- mean(v, na.rm = TRUE); out[[paste0(m, "_se")]] <- sd(v, na.rm = TRUE) / sqrt(sum(is.finite(v))) }
  out }))
agg <- agg[order(agg$scenario, agg$strategy, agg$n_added), ]
write.csv(agg, out_file("alc_bench_curves.csv"), row.names = FALSE)

## summary: mean over the curve (area under the learning curve / budget) and value at the end, vs random
summ <- do.call(rbind, lapply(split(agg, list(agg$scenario, agg$strategy), drop = TRUE), function(z) {
  do.call(rbind, lapply(names(METRICS), function(m) data.frame(scenario = z$scenario[1], strategy = z$strategy[1], metric = m,
    mean_curve = mean(z[[m]], na.rm = TRUE), at_start = z[[m]][which.min(z$n_added)], at_end = z[[m]][which.max(z$n_added)],
    n_added_end = max(z$n_added)))) }))
rnd <- summ[summ$strategy == "random", ]
summ$ratio_to_random <- summ$mean_curve / rnd$mean_curve[match(paste(summ$scenario, summ$metric), paste(rnd$scenario, rnd$metric))]
summ <- summ[order(summ$scenario, summ$metric, summ$mean_curve), ]
write.csv(summ, out_file("alc_bench_summary.csv"), row.names = FALSE)
cat("\n== mean over the learning curve, ratio to random (< 1 = better than random; cover50: closer to 0.5 is better) ==\n")
for (sc in unique(summ$scenario)) {
  cat(sprintf("-- %s --\n", sc)); s <- summ[summ$scenario == sc & summ$metric %in% c("rmse", "misclass", "pinball50", "ivar_map"), ]
  w <- reshape(s[, c("strategy", "metric", "ratio_to_random")], idvar = "strategy", timevar = "metric", direction = "wide")
  names(w) <- sub("ratio_to_random\\.", "", names(w)); print(w, row.names = FALSE, digits = 3)
}

## figures
mt <- theme_minimal(base_size = 9.5) + theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10),
                                             panel.grid.minor = element_blank())
curve_panel <- function(d, m, ttl) {
  d$y <- d[[m]]; d$se <- d[[paste0(m, "_se")]]
  ggplot(d, aes(n_added, y, colour = Strategy, fill = Strategy)) +
    geom_ribbon(aes(ymin = y - se, ymax = y + se), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.7) + geom_point(size = 1) +
    scale_colour_manual(values = PAL, name = NULL) + scale_fill_manual(values = PAL, name = NULL) +
    labs(title = ttl, x = "samples added", y = NULL) + mt
}
for (sc in unique(agg$scenario)) {
  d <- agg[agg$scenario == sc, ]
  sub <- sprintf("%s | %s: %s | mean over %d seeds, band = +/- 1 SE | GPBoost + cov (all 24) refitted after every batch", TARGET, sc,
                 if (sc == "clusters") "3 k-means clusters hidden, 2/3 of them = pool, 1/3 = test" else "50 % hidden, 2/3 = pool, 1/3 = test",
                 max(d$n_seeds))
  p <- (curve_panel(d, "rmse", METRICS[["rmse"]]) | curve_panel(d, "misclass", METRICS[["misclass"]])) /
       (curve_panel(d, "pinball50", METRICS[["pinball50"]]) | curve_panel(d, "ivar_map", METRICS[["ivar_map"]])) +
       plot_layout(guides = "collect") & theme(legend.position = "bottom")
  p <- p + plot_annotation(title = sprintf("Retrospective benchmark of the sampling strategies: %s", sc), subtitle = sub,
                           theme = theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 8.5, colour = "grey35")))
  ggsave(fig_file(sprintf("fig_alc_bench_%s.png", sc)), p, width = 11, height = 8.5, dpi = 150, bg = "white")
  q <- (curve_panel(d, "ivar_cut", METRICS[["ivar_cut"]]) | curve_panel(d, "ivar_rich", METRICS[["ivar_rich"]])) /
       (curve_panel(d, "exp_misclass", METRICS[["exp_misclass"]]) | curve_panel(d, "cover50", METRICS[["cover50"]]) + geom_hline(yintercept = 0.5, linetype = "22")) +
       plot_layout(guides = "collect") & theme(legend.position = "bottom")
  q <- q + plot_annotation(title = sprintf("Benchmark, model-internal and calibration metrics: %s", sc), subtitle = sub,
                           theme = theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 8.5, colour = "grey35")))
  ggsave(fig_file(sprintf("fig_alc_bench_grid_%s.png", sc)), q, width = 11, height = 8.5, dpi = 150, bg = "white")
  cat(sprintf("fig_alc_bench_%s.png, fig_alc_bench_grid_%s.png written\n", sc, sc))
}
