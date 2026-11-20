## 75_alc_simulation_figures.R -- summaries and figures of the simulation study (74_alc_simulation.R calls it).
## Reads every results/7_design/alc_sim_<world>.csv of the TARGET (worlds: conditional, refit, refit_nu15, ...).
##   alc_sim_summary.csv   world x strategy x n: mean and SE over the realisations of every score
##   alc_sim_paired.csv    world x strategy x n: strategy - random within a realisation (same field, same noise),
##                         mean, SE and the share of realisations in which the strategy is better.
##                         RMSE scores in % of random, shares (misclass, sens, top5) in percentage points, hits as a count.
##   alc_sim_paired_grid.csv   the same against the conventional regular grid (strategy - grid), if "grid" was simulated.
##                         The grid is complete at the last n only; before, a random part of its stations is sampled.
## Figures (figures/7_design), per world:
##   fig_alc_sim_<world>.png          the paired differences to random against the number of new samples
##   fig_alc_sim_vs_grid_<world>.png  the paired differences to the regular grid
##   fig_alc_sim_levels_<world>.png   the scores themselves (mean +/- 1 SE)
## Run alone:  FIX_NU <- 0.5; TARGET <- "Cu"; source("R/7_design/75_alc_simulation_figures.R")

source("R/0_data/00_setup.R")
library(ggplot2); library(patchwork)

fs <- list.files(file.path(RES_ROOT, "7_design"), pattern = "^alc_sim_(conditional|refit[A-Za-z0-9_.]*)\\.csv$", full.names = TRUE)
if (!length(fs)) stop("no alc_sim_<world>.csv in ", file.path(RES_ROOT, "7_design"), " -- run 74_alc_simulation.R first")
B <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE))

STRAT <- c(alc_map = "ALC-map", alc_cut = "ALC-cut", alc_rich = "ALC-rich", alm = "ALM (max variance)",
           random = "random", maximin = "maximin (space filling)", grid = "regular grid", grid_infill = "regular grid, infill")
PAL   <- c("ALC-map" = "#4477AA", "ALC-cut" = "#EE6677", "ALC-rich" = "#228833", "ALM (max variance)" = "#CCBB44",
           "random" = "#999999", "maximin (space filling)" = "#AA3377", "regular grid" = "#66CCEE", "regular grid, infill" = "#332288")
## score -> label, unit of the paired difference ("pct" of random, "pp" percentage points, "n" count), better direction
SC <- list(rmse_map  = c("RMSE of the map (all cells)", "pct", "low"),
           rmse_far  = c("RMSE, unsampled ground (far from today's samples)", "pct", "low"),
           rmse_near = c("RMSE, sampled ground (near today's samples)", "pct", "low"),
           rmse_rich = c("RMSE on the truly rich cells (L > c)", "pct", "low"),
           misclass  = c("cells on the wrong side of the cutoff", "pp", "low"),
           sens      = c("truly rich cells predicted rich", "pp", "high"),
           top5      = c("overlap of predicted and true top 5 % of the cells", "pp", "high"),
           hits      = c("new samples with a true latent value above the cutoff", "n", "high"))
se <- function(x) { x <- x[is.finite(x)]; if (length(x) > 1) sd(x) / sqrt(length(x)) else NA_real_ }
B$Strategy <- factor(STRAT[B$strategy], levels = STRAT)

## ---- summary of the scores ---------------------------------------------------------------------------------
vars <- c(names(SC), "ivar_map", "mean_L_new", "sigma2", "rho_km", "tau2")
summ <- do.call(rbind, lapply(split(B, list(B$world, B$strategy, B$n), drop = TRUE), function(z) {
  o <- data.frame(world = z$world[1], strategy = z$strategy[1], n = z$n[1], reps = nrow(z))
  for (v in vars) { o[[v]] <- mean(z[[v]], na.rm = TRUE); o[[paste0(v, "_se")]] <- se(z[[v]]) }
  o }))
summ <- summ[order(summ$world, summ$strategy, summ$n), ]
write.csv(summ, out_file("alc_sim_summary.csv"), row.names = FALSE)

## ---- paired with a reference design (random; the regular grid) -------------------------------------------------
key <- c("world", "rep", "n")
paired_with <- function(ref) {
  PD <- merge(B[B$strategy != ref, c(key, "strategy", names(SC))], B[B$strategy == ref, c(key, names(SC))],
              by = key, suffixes = c("", "_ref"))
  for (v in names(SC)) PD[[paste0("d_", v)]] <- switch(SC[[v]][2],
    pct = 100 * (PD[[v]] / PD[[paste0(v, "_ref")]] - 1), pp = 100 * (PD[[v]] - PD[[paste0(v, "_ref")]]), n = PD[[v]] - PD[[paste0(v, "_ref")]])
  out <- do.call(rbind, lapply(split(PD, list(PD$world, PD$strategy, PD$n), drop = TRUE), function(z) {
    do.call(rbind, lapply(names(SC), function(v) { d <- z[[paste0("d_", v)]]; d <- d[is.finite(d)]
      data.frame(world = z$world[1], strategy = z$strategy[1], n = z$n[1], score = v, unit = SC[[v]][2], better = SC[[v]][3],
                 diff_mean = mean(d), diff_se = se(d), reps = length(d),
                 share_better = if (length(d)) mean(if (SC[[v]][3] == "low") d < 0 else d > 0) else NA_real_) })) }))
  out[order(out$world, out$score, out$strategy, out$n), ]
}
paired <- paired_with("random")
write.csv(paired, out_file("alc_sim_paired.csv"), row.names = FALSE)
paired_grid <- NULL
if ("grid" %in% B$strategy) { paired_grid <- paired_with("grid"); write.csv(paired_grid, out_file("alc_sim_paired_grid.csv"), row.names = FALSE) }

for (w in unique(B$world)) {
  nmax <- max(B$n[B$world == w]); reps <- length(unique(B$rep[B$world == w]))
  cat(sprintf("\n== %s world, %d realisations: after %d new samples ==\n", w, reps, nmax))
  s <- summ[summ$world == w & summ$n %in% c(0, nmax), ]
  lv <- reshape(s[, c("strategy", "n", "rmse_map", "rmse_far", "rmse_rich", "misclass", "top5", "hits")], idvar = "strategy", timevar = "n", direction = "wide")
  cat("-- mean scores at the start (.0) and at the end --\n"); print(lv, row.names = FALSE, digits = 3)
  p <- paired[paired$world == w & paired$n == nmax, ]
  p$cell <- sprintf("%+.2f (%.2f) [%2.0f%%]", p$diff_mean, p$diff_se, 100 * p$share_better)
  pw <- reshape(p[, c("strategy", "score", "cell")], idvar = "strategy", timevar = "score", direction = "wide")
  names(pw) <- sub("cell\\.", "", names(pw))
  cat("-- strategy minus random, paired: mean (SE) [share of realisations better]; RMSE in %, shares in pp, hits as count --\n")
  print(pw[, c("strategy", names(SC))], row.names = FALSE)
  if (!is.null(paired_grid) && any(paired_grid$world == w)) {
    p <- paired_grid[paired_grid$world == w & paired_grid$n == nmax, ]
    p$cell <- sprintf("%+.2f (%.2f) [%2.0f%%]", p$diff_mean, p$diff_se, 100 * p$share_better)
    pw <- reshape(p[, c("strategy", "score", "cell")], idvar = "strategy", timevar = "score", direction = "wide")
    names(pw) <- sub("cell\\.", "", names(pw))
    cat("-- strategy minus the regular grid (complete at this n), paired: same units --\n")
    print(pw[, c("strategy", names(SC))], row.names = FALSE)
  }
}

## ---- figures ----------------------------------------------------------------------------------------------------
mt <- theme_minimal(base_size = 9.5) + theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 9.5),
                                             panel.grid.minor = element_blank())
ann <- function(ttl, sub) plot_annotation(title = ttl, subtitle = sub, theme = theme(plot.title = element_text(face = "bold", size = 12),
                                                                                    plot.subtitle = element_text(size = 8.5, colour = "grey35")))
WORLD <- function(w) if (w == "conditional") "truth drawn from the posterior given the real assays, parameters known" else
  sprintf("synthetic field%s, GP refitted before every batch", if (w == "refit") "" else sprintf(" (%s)", sub("^refit_", "true ", w)))
for (w in unique(B$world)) {
  reps <- length(unique(B$rep[B$world == w]))
  pan <- function(v, pg, ref) { d <- pg[pg$score == v, ]
    ggplot(d, aes(n, diff_mean, colour = Strategy, fill = Strategy)) + geom_hline(yintercept = 0, colour = "grey40", linetype = "22") +
      geom_ribbon(aes(ymin = diff_mean - diff_se, ymax = diff_mean + diff_se), alpha = 0.13, colour = NA) + geom_line(linewidth = 0.7) + geom_point(size = 0.9) +
      scale_colour_manual(values = PAL, name = NULL) + scale_fill_manual(values = PAL, name = NULL) +
      labs(title = SC[[v]][1], subtitle = sprintf("difference to %s in %s; %s = better", ref, c(pct = "%", pp = "percentage points", n = "samples")[[SC[[v]][2]]],
                                                  if (SC[[v]][3] == "low") "below 0" else "above 0"), x = "new samples", y = NULL) +
      mt + theme(plot.subtitle = element_text(size = 8, colour = "grey35")) }
  pfig <- function(pd, ref, ttl, extra = "") { pg <- pd[pd$world == w, ]; pg$Strategy <- factor(STRAT[pg$strategy], levels = STRAT)
    p <- (pan("rmse_map", pg, ref) | pan("rmse_far", pg, ref) | pan("rmse_near", pg, ref)) / (pan("rmse_rich", pg, ref) | pan("misclass", pg, ref) | pan("top5", pg, ref)) +
      plot_layout(guides = "collect") & theme(legend.position = "bottom")
    p + ann(sprintf("%s simulation study, %s world: %s, paired by realisation", TARGET, w, ttl),
            sprintf("%s | %d realisations, every strategy sees the same field and assay noise; band = +/- 1 SE of the paired difference%s", WORLD(w), reps, extra)) }
  ggsave(fig_file(sprintf("fig_alc_sim_%s.png", w)), pfig(paired, "random", "strategies minus random"), width = 13, height = 8.5, dpi = 150, bg = "white")
  if (!is.null(paired_grid) && any(paired_grid$world == w)) {
    ggsave(fig_file(sprintf("fig_alc_sim_vs_grid_%s.png", w)),
           pfig(paired_grid, "the regular grid", "strategies minus the conventional regular grid", "\nthe grid is complete at the last point only (before: a random part of its stations)"),
           width = 13, height = 8.7, dpi = 150, bg = "white")
    cat(sprintf("fig_alc_sim_vs_grid_%s.png written\n", w))
  }
  sg <- summ[summ$world == w, ]; sg$Strategy <- factor(STRAT[sg$strategy], levels = STRAT)
  lev <- function(v, ttl, pct = FALSE) { d <- sg; f <- if (pct) 100 else 1; d$y <- f * d[[v]]; d$s <- f * d[[paste0(v, "_se")]]
    ggplot(d, aes(n, y, colour = Strategy, fill = Strategy)) + geom_ribbon(aes(ymin = y - s, ymax = y + s), alpha = 0.13, colour = NA) +
      geom_line(linewidth = 0.7) + geom_point(size = 0.9) + scale_colour_manual(values = PAL, name = NULL) + scale_fill_manual(values = PAL, name = NULL) +
      labs(title = ttl, x = "new samples", y = NULL) + mt }
  q <- (lev("rmse_map", "RMSE of the map, all cells (log10)") | lev("rmse_far", "RMSE, unsampled ground (log10)") | lev("rmse_rich", "RMSE on the truly rich cells (log10)")) /
       (lev("misclass", "cells on the wrong side of the cutoff (%)", TRUE) | lev("top5", "overlap of predicted and true top 5 % (%)", TRUE) |
        lev("hits", "new samples with a true latent value above the cutoff")) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  q <- q + ann(sprintf("%s simulation study, %s world: scores against the simulated truth", TARGET, w),
               sprintf("%s | mean over %d realisations, band = +/- 1 SE", WORLD(w), reps))
  ggsave(fig_file(sprintf("fig_alc_sim_levels_%s.png", w)), q, width = 13, height = 8.5, dpi = 150, bg = "white")
  cat(sprintf("fig_alc_sim_%s.png, fig_alc_sim_levels_%s.png written\n", w, w))
}
