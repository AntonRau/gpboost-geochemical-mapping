## compare_alc_sensors.R -- stage 7 (ALC, where to sample next) with the two design models side by side:
## GPBoost + all covariates with Sentinel (<prefix>/) and with AVIRIS (<prefix>_aviris/). Reads results/7_design/
## of both folders (70_alc_design.R, 73_alc_campaign.R); files that are missing give NA. Needs base R; the map
## needs ggplot2 + patchwork and data/processed/localities.csv.
##
## Usage (project root):  Rscript R/tools/compare_alc_sensors.R     in R: OUT_PREFIX <- "output_nu12"; source(...)
## Output in <prefix>_comparison/:
##   alc_sensors.csv                       element, block, quantity, sentinel, aviris, both
##     design model    tree rounds and the fitted GP parameters
##     design <kind>   the 20-point design (map / cut / rich): cells shared by both sensors, distance to the
##                     existing localities, P(latent > cutoff) at the points, variance reduction
##     stability       50 subsample refits: Spearman of the criterion, how often the best point stays within 300 m
##     campaign        new samples needed to reduce the mean latent variance of the map (ALC-map and random design)
##   alc_designs_sentinel_vs_aviris.png    the cutoff designs of both sensors on one map

if (!exists("OUT_PREFIX")) OUT_PREFIX <- "output_nu12"
OUT_CMP <- paste0(OUT_PREFIX, "_comparison"); dir.create(OUT_CMP, showWarnings = FALSE)
FOLD <- c(sentinel = OUT_PREFIX, aviris = paste0(OUT_PREFIX, "_aviris"))
rd <- function(sensor, el, file) { f <- file.path(FOLD[[sensor]], el, "results", "7_design", file)
  if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE) else NULL }
out <- data.frame()
add <- function(el, block, quantity, s = NA, a = NA, both = NA)
  out <<- rbind(out, data.frame(element = el, block, quantity, sentinel = s, aviris = a, both))
v <- function(d, expr) if (is.null(d)) NA else tryCatch(eval(substitute(expr), d), error = function(e) NA)

for (el in c("Cu", "Fe")) {
  P <- lapply(c(sentinel = "sentinel", aviris = "aviris"), rd, el = el, file = "alc_design_pars.csv")
  if (all(sapply(P, is.null))) next
  for (q in c("nrounds", "sigma2", "rho_km", "eff_range_km", "tau2", "nugget_share", "cutoff_ppm"))
    add(el, "design model", q, v(P$sentinel, get(q)[1]), v(P$aviris, get(q)[1]))
  ## ---- the 20-point designs ----
  D <- lapply(c(sentinel = "sentinel", aviris = "aviris"), rd, el = el, file = "alc_design_points.csv")
  for (w in c("map", "cut", "rich")) { S <- if (is.null(D$sentinel)) NULL else D$sentinel[D$sentinel$weight == w, ]
    A <- if (is.null(D$aviris)) NULL else D$aviris[D$aviris$weight == w, ]; b <- paste("design", w)
    if (!is.null(S) && !is.null(A) && nrow(S) && nrow(A)) {
      d <- sapply(seq_len(nrow(A)), function(i) min(sqrt((S$X - A$X[i])^2 + (S$Y - A$Y[i])^2)))
      add(el, b, "cells chosen by both sensors", both = sum(d < 1))
      add(el, b, "AVIRIS points > 1 km from every Sentinel point", both = sum(d > 1000)) }
    add(el, b, "points", v(S, length(X)), v(A, length(X)))
    add(el, b, "median distance to the nearest locality (m)", v(S, median(dist_nearest_locality_m)), v(A, median(dist_nearest_locality_m)))
    add(el, b, "points > 1 km from every locality", v(S, sum(dist_nearest_locality_m > 1000)), v(A, sum(dist_nearest_locality_m > 1000)))
    add(el, b, "mean P(latent > cutoff) at the points", v(S, mean(p_above_cut)), v(A, mean(p_above_cut)))
    add(el, b, "reduction of the latent variance of the map (%)", v(S, tail(cum_pct_ivar_map, 1)), v(A, tail(cum_pct_ivar_map, 1)))
    add(el, b, "reduction of the variance with the design's own weights (%)", v(S, tail(cum_pct_ivar_w, 1)), v(A, tail(cum_pct_ivar_w, 1)))
  }
  ## ---- stability: refits on random subsamples of the localities ----
  B <- lapply(c(sentinel = "sentinel", aviris = "aviris"), rd, el = el, file = "alc_design_bootstrap.csv")
  for (w in c("map", "cut", "rich")) { sp <- paste0("spearman_", w); t1 <- paste0("top1_dist_m_", w)
    add(el, "stability", sprintf("%s: Spearman of the criterion, median", w), v(B$sentinel, median(get(sp))), v(B$aviris, median(get(sp))))
    add(el, "stability", sprintf("%s: Spearman of the criterion, 5 %% quantile", w), v(B$sentinel, quantile(get(sp), 0.05)), v(B$aviris, quantile(get(sp), 0.05)))
    add(el, "stability", sprintf("%s: best point within 300 m (%% of refits)", w), v(B$sentinel, 100 * mean(get(t1) <= 300)), v(B$aviris, 100 * mean(get(t1) <= 300)))
    add(el, "stability", sprintf("%s: median jump of the best point (m)", w), v(B$sentinel, median(get(t1))), v(B$aviris, median(get(t1)))) }
  ## ---- campaign size ----
  C <- lapply(c(sentinel = "sentinel", aviris = "aviris"), rd, el = el, file = "alc_campaign_targets.csv")
  g <- function(d, strat, pct) if (is.null(d)) NA else { x <- d$n_needed[d$strategy == strat & d$scale == "pct_map" & d$target_pct == pct]; if (length(x)) x[1] else NA }
  for (st in c("alc_map", "random")) { for (pct in c(5, 10, 25))
      add(el, "campaign", sprintf("%s: samples for -%d %% of the latent variance of the map", st, pct), g(C$sentinel, st, pct), g(C$aviris, st, pct))
    add(el, "campaign", sprintf("%s: reduction after the largest campaign (%%)", st),
        v(C$sentinel, reduction_at_n_max[strategy == st & scale == "pct_map"][1]), v(C$aviris, reduction_at_n_max[strategy == st & scale == "pct_map"][1])) }
}
if (!nrow(out)) stop("no results/7_design/alc_design_pars.csv found under ", OUT_PREFIX, " or ", OUT_PREFIX, "_aviris")
write.csv(out, file.path(OUT_CMP, "alc_sensors.csv"), row.names = FALSE)
options(width = 200)
fmt <- function(x) ifelse(is.na(x), "", formatC(x, digits = 4, format = "g"))
print(transform(out, sentinel = fmt(sentinel), aviris = fmt(aviris), both = fmt(both)), row.names = FALSE)
cat("\n->", file.path(OUT_CMP, "alc_sensors.csv"), "\n")

## ---- map: cutoff designs of both sensors -------------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE) && file.exists("data/processed/localities.csv")) {
  suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
  SURF <- "#fcfcfb"; INK <- "#0b0b0b"; INK2 <- "#52514e"; COL <- c(Sentinel = "#2a78d6", AVIRIS = "#eb6834")
  loc <- read.csv("data/processed/localities.csv")
  panel <- function(el, w, lab) { S <- rd("sentinel", el, "alc_design_points.csv"); A <- rd("aviris", el, "alc_design_points.csv")
    if (is.null(S) || is.null(A)) return(NULL)
    S <- S[S$weight == w, ]; A <- A[A$weight == w, ]
    dmin <- sapply(seq_len(nrow(A)), function(i) min(sqrt((S$X - A$X[i])^2 + (S$Y - A$Y[i])^2)))
    d <- rbind(data.frame(X = S$X, Y = S$Y, sensor = "Sentinel"), data.frame(X = A$X, Y = A$Y, sensor = "AVIRIS")); d$sensor <- factor(d$sensor, names(COL))
    ggplot() + geom_point(data = loc, aes(X / 1000, Y / 1000), colour = "#b5b4ad", size = 0.35) +
      geom_point(data = d, aes(X / 1000, Y / 1000, fill = sensor, shape = sensor, size = sensor), colour = SURF, stroke = 0.7) +
      scale_fill_manual(values = COL, name = "Design model") + scale_shape_manual(values = c(Sentinel = 21, AVIRIS = 24), name = "Design model") +
      scale_size_manual(values = c(Sentinel = 4.0, AVIRIS = 2.5), name = "Design model") +   # shared cells: the circle stays visible around the triangle
      coord_equal() + labs(title = lab, x = "Easting (km)", y = "Northing (km)",
        subtitle = sprintf("%d of %d cells shared, %d AVIRIS points > 1 km\nfrom every Sentinel point", sum(dmin < 1), nrow(A), sum(dmin > 1000))) +
      theme_minimal(base_size = 10) +
      theme(plot.title = element_text(face = "bold", colour = INK, size = 10.5), plot.subtitle = element_text(colour = INK2, size = 8.5),
            axis.title = element_text(colour = INK2, size = 8.5), axis.text = element_text(colour = INK2, size = 7.5),
            panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e9e8e3", linewidth = 0.3),
            legend.title = element_text(colour = INK, size = 9), legend.text = element_text(colour = INK, size = 9)) }
  ps <- Filter(Negate(is.null), list(panel("Cu", "cut", "Cu, ALC-cut"), panel("Cu", "rich", "Cu, ALC-rich"), panel("Fe", "cut", "Fe, ALC-cut")))
  if (length(ps)) {
    p <- wrap_plots(ps, nrow = 1) + plot_layout(guides = "collect") +
      plot_annotation(title = "Where the cutoff designs put the next samples: Sentinel vs AVIRIS covariates in the design model",
        subtitle = "GPBoost + all covariates of the sensor. Grey dots: existing localities. Cutoffs as in alc_design_pars.csv.",
        theme = theme(plot.title = element_text(face = "bold", colour = INK, size = 12), plot.subtitle = element_text(colour = INK2, size = 9),
                      plot.background = element_rect(fill = SURF, colour = NA))) &
      theme(legend.position = "bottom", plot.background = element_rect(fill = SURF, colour = NA))
    ggsave(file.path(OUT_CMP, "alc_designs_sentinel_vs_aviris.png"), p, width = 3.85 * length(ps), height = 6.2, dpi = 170, bg = SURF)
    cat("->", file.path(OUT_CMP, "alc_designs_sentinel_vs_aviris.png"), "\n") }
} else cat("map skipped (needs ggplot2, patchwork and data/processed/localities.csv)\n")
