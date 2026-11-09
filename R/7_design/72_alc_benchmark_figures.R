## 72_alc_benchmark_figures.R -- learning curves of the retrospective benchmark (after 71_alc_benchmark.R).
## Reads every results/7_design/alc_bench_<scenario>_s<seed>_<strategy>.csv of the TARGET, averages the
## metrics over the seeds at every number of added samples and draws one figure per scenario:
## test RMSE, misclassification at the cutoff, pinball loss of the 50 % interval, integrated latent variance
## (+ the weighted variances) vs. number of added samples, one line per strategy (mean, band = +/- 1 SE).
## Summary table alc_bench_summary.csv: per scenario x strategy x metric the mean over the curve (= area
## under the learning curve / budget), its ratio to random, and the value at the end of the budget.
##
## PAIRED comparison (fig_alc_bench_paired_<scenario>.png, alc_bench_paired.csv): all strategies start from the
## same 5 splits (seeds), so the seed-to-seed spread (different test sets) cancels in strategy - random within a
## seed; mean and SE of that difference over the seeds, % of random (misclassification in percentage points). Steps
## where a seed's pool is used up are dropped (all strategies then hold the same data), and the figure shows only
## steps reached by all seeds.
## The integrated latent variance is also shown divided by the re-estimated sigma2 (ivar_rel): the raw ivar mixes
## the design with the refitted GP variance, which differs between strategies (Cu random50: sigma2 0.18-0.21).
##
## Run:  FIX_NU <- 0.5; TARGET <- "Cu"; source("R/7_design/72_alc_benchmark_figures.R")
## Figures (figures/7_design): fig_alc_bench_<scenario>.png, fig_alc_bench_grid_<scenario>.png,
##   fig_alc_bench_paired_<scenario>.png

source("R/0_data/00_setup.R")
library(ggplot2); library(patchwork)

fs <- list.files(file.path(RES_ROOT, "7_design"), pattern = "^alc_bench_(clusters|random50)_s[0-9]+_.*\\.csv$", full.names = TRUE)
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
B$ivar_rel <- B$ivar_map / B$sigma2                          # design effect, refitted sigma2 divided out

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

## ---- paired comparison with random (same seed = same split, same test set) ----------------------------------------
PM <- c(rmse = "test RMSE, % vs random", pinball50 = "test pinball loss 50 %, % vs random",
        misclass = "test misclassification, pp vs random", ivar_rel = "integrated latent variance / sigma2, % vs random")
key <- c("scenario", "seed", "n_added")
BP <- B[B$n_pool > 0, ]                     # pool used up (all strategies hold the same data -> difference 0): dropped
R0 <- BP[BP$strategy == "random", c(key, names(PM))]
PD <- merge(BP[BP$strategy != "random", c(key, "strategy", "Strategy", names(PM))], R0, by = key, suffixes = c("", "_rnd"))
for (m in names(PM)) PD[[paste0("d_", m)]] <- if (m == "misclass") 100 * (PD[[m]] - PD[[paste0(m, "_rnd")]]) else
  100 * (PD[[m]] / PD[[paste0(m, "_rnd")]] - 1)
pagg <- do.call(rbind, lapply(split(PD, list(PD$scenario, PD$strategy, PD$n_added), drop = TRUE), function(z) {
  out <- data.frame(scenario = z$scenario[1], strategy = z$strategy[1], Strategy = z$Strategy[1], n_added = z$n_added[1], n_seeds = nrow(z))
  for (m in names(PM)) { v <- z[[paste0("d_", m)]]; out[[m]] <- mean(v); out[[paste0(m, "_se")]] <- sd(v) / sqrt(length(v)) }
  out }))
## per seed: mean over the learning curve (steps after the start) -> mean, SE and wins over the seeds
pseed <- aggregate(PD[PD$n_added > 0, paste0("d_", names(PM))], PD[PD$n_added > 0, c("scenario", "strategy", "seed")], mean)
psum <- do.call(rbind, lapply(split(pseed, list(pseed$scenario, pseed$strategy), drop = TRUE), function(z) {
  do.call(rbind, lapply(names(PM), function(m) { v <- z[[paste0("d_", m)]]
    data.frame(scenario = z$scenario[1], strategy = z$strategy[1], metric = m, diff_mean = mean(v), diff_se = sd(v) / sqrt(length(v)),
               seeds_better = sum(v < 0), n_seeds = length(v)) })) }))
psum <- psum[order(psum$scenario, psum$metric, psum$diff_mean), ]
write.csv(psum, out_file("alc_bench_paired.csv"), row.names = FALSE)
cat("\n== PAIRED vs random, mean over the learning curve: diff (SE) [seeds better than random] ==\n")
cat("   (% of random; misclass in percentage points; negative = better than random)\n")
for (sc in unique(psum$scenario)) {
  cat(sprintf("-- %s --\n", sc)); z <- psum[psum$scenario == sc, ]
  z$cell <- sprintf("%+.2f (%.2f) [%d/%d]", z$diff_mean, z$diff_se, z$seeds_better, z$n_seeds)
  w <- reshape(z[, c("strategy", "metric", "cell")], idvar = "strategy", timevar = "metric", direction = "wide")
  names(w) <- sub("cell\\.", "", names(w)); print(w[, c("strategy", names(PM))], row.names = FALSE)
}
for (sc in unique(pagg$scenario)) {
  d <- pagg[pagg$scenario == sc, ]; d <- d[d$n_seeds == max(d$n_seeds), ]       # steps reached by all seeds
  pp <- lapply(names(PM), function(m) curve_panel(d, m, PM[[m]]) + geom_hline(yintercept = 0, colour = "grey40", linetype = "22"))
  p <- (pp[[1]] | pp[[2]]) / (pp[[3]] | pp[[4]]) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  p <- p + plot_annotation(title = sprintf("Strategies minus random, paired by seed: %s", sc),
    subtitle = sprintf("%s | %s | same split and test set per seed; mean over %d seeds, band = +/- 1 SE of the paired difference; below 0 = better than random",
                       TARGET, sc, max(d$n_seeds)),
    theme = theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 8.5, colour = "grey35")))
  ggsave(fig_file(sprintf("fig_alc_bench_paired_%s.png", sc)), p, width = 11, height = 8.5, dpi = 150, bg = "white")
  cat(sprintf("fig_alc_bench_paired_%s.png written\n", sc))
}
