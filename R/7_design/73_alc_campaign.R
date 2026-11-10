## 73_alc_campaign.R -- how many samples does it take? Campaign-size curves for the design model of 70.
##
## 70 proposes 20 points. This script follows the same designs much further and reports how the gain grows
## with the size of a campaign: the mean latent variance of the map after n = 1 ... CAMP_K new samples for
##   alc_map   greedy ALC with w = 1 (the map design of 70, continued; any first n points are a design)
##   alm       largest latent variance first
##   maximin   farthest from every sample first (space filling, uses no model)
##   random    grid cells drawn at random (CAMP_N_RANDOM designs: mean, min, max)
## and for the cutoff designs of 70 (cut, rich; CAMP_K_W points each) the w-weighted variance they target,
## next to what the map design does to the same weights (weights of today: w0).
## With known covariance parameters the posterior variance depends on the sample LOCATIONS only, not on the
## future assays, so these curves are exact expectations under the fitted model, not simulations
## (74_alc_simulation.R checks them against simulated fields). Two scales are reported:
##   latent      mean posterior variance of b(s) over the grid = the epistemic part, which sampling reduces
##   predictive  latent + tau2 = what a prediction interval for a new assay is built from; tau2 (nugget) is
##               a floor that no number of samples of the same kind removes
## Inputs: results/7_design/alc_design_pars.csv and alc_design_grid.csv of 70_alc_design.R (covariance
## parameters, cutoff, grid, latent mean). No model is fitted here: about an hour on a laptop; memory up to
## 4.5 GB with the 100 m grid (functions/alc.R, dense engine; CAMP_GRID_M <- 200 needs 16 times less).
##
## Run:  FIX_NU <- 0.5; TARGET <- "Cu"; source("R/7_design/73_alc_campaign.R")
##       on Euler:  bash R/tools/alc.sh campaign
## Settings (set before source()):
##   CAMP_K         1500   points of the map-type designs (alc_map, alm, maximin, random)
##   CAMP_K_W        200   points of the cut and rich designs (about 4 s per point on the 100 m grid)
##   CAMP_N_RANDOM    10   random designs
##   CAMP_TARGETS    c(5, 10, 25, 50)   reductions (%) for which the number of samples is reported
##   CAMP_MAPS       c(200, 1000)       campaign sizes whose latent-SD map is drawn (ALC-map design)
##   CAMP_GRID_M     GRID_M             grid resolution (m; a multiple of the grid of 70)
##   ALC_CUTOFF_PPM  NULL               another cutoff (ppm) for the cut / rich designs than the one of 70: a
##                                      new cutoff is evaluated here in minutes, without rerunning 70 (the latent
##                                      mean and SD of the grid do not depend on it)
##   CAMP_REPLOT     FALSE              TRUE: no designs are computed; the summary and the figures are redrawn
##                                      from the three CSVs of an earlier run (a minute, under 1 GB; same ALC_CUTOFF_PPM)
## Outputs (results/7_design):
##   alc_campaign_curve.csv    strategy, n, mean latent variance and % of today, predictive %, cut- and
##                             rich-weighted % (map, cut, rich designs), share of the map still unsampled
##   alc_campaign_targets.csv  strategy x scale x target reduction -> samples needed
##   alc_campaign_points.csv   the ALC designs in greedy order (map: CAMP_K, cut / rich: CAMP_K_W points):
##                             X, Y, lon, lat, distance to the nearest sample (existing or earlier in the
##                             design), cumulative reductions
## Figures (figures/7_design): fig_alc_campaign.png, fig_alc_campaign_cutoff.png

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/alc.R")

if (!exists("CAMP_K"))        CAMP_K        <- 1500L
if (!exists("CAMP_K_W"))      CAMP_K_W      <- 200L
if (!exists("CAMP_N_RANDOM")) CAMP_N_RANDOM <- 10L
if (!exists("CAMP_TARGETS"))  CAMP_TARGETS  <- c(5, 10, 25, 50)
if (!exists("CAMP_MAPS"))     CAMP_MAPS     <- c(200L, 1000L)
if (!exists("CAMP_GRID_M"))   CAMP_GRID_M   <- GRID_M
if (!exists("ALC_CUTOFF_PPM")) ALC_CUTOFF_PPM <- NULL
if (!exists("CAMP_REPLOT"))   CAMP_REPLOT   <- FALSE
t_all <- Sys.time()

## ---- inputs from 70 ------------------------------------------------------------------------------------
for (f in c("alc_design_pars.csv", "alc_design_grid.csv")) if (!file.exists(out_file(f)))
  stop(basename(out_file(f)), " not found in ", dirname(out_file(f)), " -- run R/7_design/70_alc_design.R first")
dp   <- read.csv(out_file("alc_design_pars.csv"), stringsAsFactors = FALSE)
pars <- list(sigma2 = dp$sigma2, rho = dp$rho_km, tau2 = dp$tau2, nu = dp$nu)
cut_ppm <- if (!is.null(ALC_CUTOFF_PPM)) as.numeric(ALC_CUTOFF_PPM) else dp$cutoff_ppm
cut_src <- if (!is.null(ALC_CUTOFF_PPM)) "ALC_CUTOFF_PPM" else dp$cutoff_source
cut  <- log10(cut_ppm)
gd   <- read.csv(out_file("alc_design_grid.csv"))
gstep <- CAMP_GRID_M / GRID_M
if (gstep != round(gstep) || gstep < 1) stop("CAMP_GRID_M must be a multiple of GRID_M = ", GRID_M)
if (gstep > 1) gd <- gd[round((gd$X - min(gd$X)) / GRID_M) %% gstep == 0 & round((gd$Y - min(gd$Y)) / GRID_M) %% gstep == 0, ]
G <- cbind(gd$X, gd$Y) / COORD_SCALE; S <- cbind(model$X_km, model$Y_km); nG <- nrow(G)
CAMP_K <- min(CAMP_K, nG - 1L); CAMP_K_W <- min(CAMP_K_W, nG - 1L); CAMP_MAPS <- CAMP_MAPS[CAMP_MAPS <= CAMP_K]
cat(sprintf("Campaign curves for %s: %d localities, %d grid cells (%d m), Matern %s: sigma2 = %.4f, rho = %.3f km, tau2 = %.4f\n",
            TARGET, nrow(S), nG, CAMP_GRID_M, NU_LAB, pars$sigma2, pars$rho, pars$tau2))
t0 <- Sys.time()
e0 <- alc_dense_new(S, pars, G, build_K = !CAMP_REPLOT)       # a redraw needs single columns only, not the dense matrix
gap <- max(abs(sqrt(e0$dg) - gd$sd_log10))
cat(sprintf("posterior %s of the grid built in %.0f s; latent SD vs alc_design_grid.csv: max |diff| = %.1e%s\n", if (CAMP_REPLOT) "variance" else "covariance",
            as.numeric(difftime(Sys.time(), t0, units = "secs")), gap,
            if (gap > 1e-3) "   <-- CHECK: the grid file does not match these parameters / localities" else " (consistent)"))
iv0   <- mean(e0$dg)                                      # mean latent variance today
w0c   <- alc_weight("cut",  sqrt(e0$dg), gd$mu_log10, cut)
w0r   <- alc_weight("rich", sqrt(e0$dg), gd$mu_log10, cut)
camp_stat <- function(dg) c(ivar_cut = sum(w0c * dg) / sum(w0c), ivar_rich = sum(w0r * dg) / sum(w0r),
                        unsampled = mean(dg > 0.9 * pars$sigma2))   # cells that still have > 90 % of the prior variance
floor_pred <- 100 * pars$tau2 / (iv0 + pars$tau2)
cat(sprintf("today: mean latent variance %.4f (%.0f %% of sigma2), mean predictive variance %.4f; %.0f %% of the cells have more than 90 %% of the prior variance left\n",
            iv0, 100 * iv0 / pars$sigma2, iv0 + pars$tau2, 100 * mean(e0$dg > 0.9 * pars$sigma2)))
cat(sprintf("nugget floor: the predictive variance cannot fall below tau2 = %.0f %% of today's, whatever the number of samples\n", floor_pred))

if (!CAMP_REPLOT) {
## ---- the designs ---------------------------------------------------------------------------------------
run <- function(strategy, kind = "map", k = CAMP_K, seed = NULL, snapshots = integer(0), verbose = TRUE) {
  if (!is.null(seed)) set.seed(seed)
  folds <- strategy == "alc" && kind != "map"             # cut / rich fold their points into K: work on e0 itself and
  e <- if (folds) e0 else alc_dense_clone(e0)             # reset it afterwards (a clone would copy the 1.7 GB matrix)
  r <- alc_dense_greedy(e, k, strategy, kind, mu = gd$mu_log10, cut = cut, stat = camp_stat, keep_u = FALSE,
                        snapshots = snapshots, verbose = verbose)
  if (folds) alc_dense_reset(e0) else rm(e)
  invisible(gc())
  r
}
curve_of <- function(r, strategy) {
  h <- r$hist
  data.frame(strategy = strategy, n = h$step - 1L, ivar_map = h$ivar_map, pct_map = 100 * h$ivar_map / iv0,
             pct_pred = 100 * (h$ivar_map + pars$tau2) / (iv0 + pars$tau2),
             pct_cut = 100 * h$ivar_cut / h$ivar_cut[1], pct_rich = 100 * h$ivar_rich / h$ivar_rich[1],
             unsampled = 100 * h$unsampled, pct_map_min = NA_real_, pct_map_max = NA_real_)
}
res <- list()
cat(sprintf("\n== map-type designs, %d points ==\n", CAMP_K))
for (stg in c("alc_map", "alm", "maximin")) {
  t0 <- Sys.time()
  res[[stg]] <- if (stg == "alc_map") run("alc", "map", snapshots = CAMP_MAPS) else run(stg)
  cat(sprintf("   %s done in %.1f min\n", stg, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
t0 <- Sys.time()
rnd <- lapply(seq_len(CAMP_N_RANDOM), function(i) curve_of(run("random", seed = SEED + i, verbose = FALSE), "random"))
cat(sprintf("   %d random designs done in %.1f min\n", CAMP_N_RANDOM, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat(sprintf("\n== cutoff designs, %d points (cutoff %.4g ppm, %s; %.1f %% of the grid has a latent mean above it) ==\n",
            CAMP_K_W, cut_ppm, cut_src, 100 * mean(gd$mu_log10 > cut)))
for (kind in c("cut", "rich")) {
  t0 <- Sys.time()
  res[[paste0("alc_", kind)]] <- run("alc", kind, k = CAMP_K_W)
  cat(sprintf("   alc_%s done in %.1f min\n", kind, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

## ---- curves, targets, points ------------------------------------------------------------------------------
curve <- do.call(rbind, lapply(names(res), function(s) curve_of(res[[s]], s)))
num   <- setdiff(names(rnd[[1]]), c("strategy", "n", "pct_map_min", "pct_map_max"))
rmean <- rnd[[1]]; for (v in num) rmean[[v]] <- rowMeans(sapply(rnd, `[[`, v))
pm <- sapply(rnd, `[[`, "pct_map"); rmean$pct_map_min <- apply(pm, 1, min); rmean$pct_map_max <- apply(pm, 1, max)
curve <- rbind(curve, rmean)
write.csv(curve, out_file("alc_campaign_curve.csv"), row.names = FALSE)

need <- function(pct, target) { i <- which(100 - pct >= target - 1e-9); if (length(i)) i[1] - 1L else NA_integer_ }
SCALES <- c(pct_map = "latent variance of the map", pct_pred = "predictive variance (latent + tau2)",
            pct_cut = "cut-weighted latent variance", pct_rich = "rich-weighted latent variance")
targets <- do.call(rbind, lapply(unique(curve$strategy), function(s) { z <- curve[curve$strategy == s, ]
  do.call(rbind, lapply(names(SCALES), function(v) data.frame(strategy = s, scale = v, scale_label = SCALES[[v]],
    target_pct = CAMP_TARGETS, n_needed = sapply(CAMP_TARGETS, function(tg) need(z[[v]], tg)), n_max = max(z$n),
    reduction_at_n_max = 100 - z[[v]][nrow(z)]))) }))
write.csv(targets, out_file("alc_campaign_targets.csv"), row.names = FALSE)

to_lonlat <- function(X, Y) {
  if (!requireNamespace("sf", quietly = TRUE)) return(data.frame(lon = rep(NA_real_, length(X)), lat = NA_real_))
  p <- sf::st_as_sf(data.frame(X = X, Y = Y), coords = c("X", "Y"), crs = 26911)
  ll <- sf::st_coordinates(sf::st_transform(p, 4326)); data.frame(lon = ll[, 1], lat = ll[, 2])
}
points <- do.call(rbind, lapply(c("alc_map", "alc_cut", "alc_rich"), function(s) { r <- res[[s]]; k <- length(r$pick); h <- r$hist
  data.frame(design = sub("alc_", "", s), n = seq_len(k), cell = r$pick, X = gd$X[r$pick], Y = gd$Y[r$pick],
             to_lonlat(gd$X[r$pick], gd$Y[r$pick]), dist_nearest_sample_m = 1000 * h$dist[seq_len(k)],
             mu_log10 = gd$mu_log10[r$pick], sd_log10_today = gd$sd_log10[r$pick],
             red_map_pct = 100 - 100 * h$ivar_map[-1] / iv0, red_cut_pct = 100 - 100 * h$ivar_cut[-1] / h$ivar_cut[1],
             red_rich_pct = 100 - 100 * h$ivar_rich[-1] / h$ivar_rich[1]) }))
write.csv(points, out_file("alc_campaign_points.csv"), row.names = FALSE)
} else {
## ---- CAMP_REPLOT: the designs of an earlier run ------------------------------------------------------------------
  for (f in c("alc_campaign_curve.csv", "alc_campaign_targets.csv", "alc_campaign_points.csv")) if (!file.exists(out_file(f)))
    stop(f, " not found -- CAMP_REPLOT needs the outputs of a full run of this script")
  curve   <- read.csv(out_file("alc_campaign_curve.csv"), stringsAsFactors = FALSE)
  targets <- read.csv(out_file("alc_campaign_targets.csv"), stringsAsFactors = FALSE)
  points  <- read.csv(out_file("alc_campaign_points.csv"), stringsAsFactors = FALSE)
  res <- list(alc_map = list(pick = points$cell[points$design == "map"], dg_snap = list()))
  CAMP_K <- length(res$alc_map$pick); CAMP_K_W <- sum(points$design == "cut"); CAMP_MAPS <- CAMP_MAPS[CAMP_MAPS <= CAMP_K]
  if (max(res$alc_map$pick) > nG) stop("alc_campaign_points.csv was computed on another grid (CAMP_GRID_M)")
  e <- alc_dense_clone(e0)                                # latent variance after the saved ALC-map points (for the maps)
  for (j in seq_len(max(CAMP_MAPS, 0L))) { alc_dense_add(e, res$alc_map$pick[j])
    if (j %in% CAMP_MAPS) res$alc_map$dg_snap[[as.character(j)]] <- e$dg }
  rm(e)
  cat(sprintf("\nCAMP_REPLOT: designs read from the CSVs of an earlier run (%d map points, %d cut / rich points)\n", CAMP_K, CAMP_K_W))
}

## the first points should be the designs of 70 (same criterion, other engine). Cells with (almost) the same
## criterion can swap, so the designs are compared by what they achieve on their own weighted variance.
if (file.exists(out_file("alc_design_points.csv")) && gstep == 1) {
  P70 <- read.csv(out_file("alc_design_points.csv"))
  red_of <- function(cells, w) { e <- alc_dense_clone(e0); for (i in cells) alc_dense_add(e, i)
    100 * (1 - sum(w * e$dg) / sum(w * e0$dg)) }
  for (kd in intersect(c("map", if (is.null(ALC_CUTOFF_PPM)) c("cut", "rich")), unique(P70$weight))) {
    a <- P70$cell[P70$weight == kd]; b <- points$cell[points$design == kd][seq_along(a)]
    w <- switch(kd, map = rep(1, nG), cut = w0c, rich = w0r); ra <- red_of(a, w); rb <- red_of(b, w)
    cat(sprintf("check vs 70_alc_design.R, %s design: %d of the first %d points identical; reduction of its variance %.3f %% (70) vs %.3f %% (here)%s\n",
                kd, sum(a == b), length(a), ra, rb, if (abs(ra - rb) > 0.02 * max(ra, rb)) "   <-- CHECK" else
                  if (!all(a == b)) " -> equivalent (ties between equally good cells)" else "")) }
}

cat("\n== samples needed (NA = more than the campaign computed) ==\n")
tw <- reshape(targets[targets$scale %in% c("pct_map", "pct_pred") & !targets$strategy %in% c("alc_cut", "alc_rich"),
                      c("strategy", "scale", "target_pct", "n_needed")],
              idvar = c("strategy", "scale"), timevar = "target_pct", direction = "wide")
names(tw) <- sub("n_needed\\.", "-", names(tw)); names(tw)[-(1:2)] <- paste0(names(tw)[-(1:2)], " %"); print(tw, row.names = FALSE)
cat("-- cutoff-weighted variance: targeted design vs the map design --\n")
tc <- targets[(targets$scale == "pct_cut" & targets$strategy %in% c("alc_cut", "alc_map")) |
              (targets$scale == "pct_rich" & targets$strategy %in% c("alc_rich", "alc_map")), c("strategy", "scale", "target_pct", "n_needed")]
tc <- reshape(tc, idvar = c("strategy", "scale"), timevar = "target_pct", direction = "wide")
names(tc) <- sub("n_needed\\.", "-", names(tc)); names(tc)[-(1:2)] <- paste0(names(tc)[-(1:2)], " %"); print(tc, row.names = FALSE)
am <- curve[curve$strategy == "alc_map", ]; kk <- intersect(c(20, 50, 100, 200, 500, 1000, CAMP_K), am$n)
cat("\n-- ALC-map design: % of today's variance left after n samples --\n")
print(round(am[am$n %in% kk, c("n", "pct_map", "pct_pred", "unsampled")], 1), row.names = FALSE)
nn <- function(k) { P <- G[res$alc_map$pick[seq_len(k)], , drop = FALSE]; D <- alc_dist(P, P); diag(D) <- Inf; 1000 * median(apply(D, 1, min)) }
cat(sprintf("spacing of the new points (median nearest-neighbour distance): %s\n",
            paste(sprintf("n = %d: %.0f m", kk[kk >= 20], sapply(kk[kk >= 20], nn)), collapse = " | ")))

## ---- figures --------------------------------------------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)) {
  library(ggplot2); library(patchwork)
  STRAT <- c(alc_map = "ALC-map", alc_cut = "ALC-cut", alc_rich = "ALC-rich", alm = "ALM (max variance)",
             random = "random", maximin = "maximin (space filling)")
  PAL   <- c("ALC-map" = "#4477AA", "ALC-cut" = "#EE6677", "ALC-rich" = "#228833", "ALM (max variance)" = "#CCBB44",
             "random" = "#999999", "maximin (space filling)" = "#AA3377")
  mt <- theme_minimal(base_size = 9.5) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
                                               plot.subtitle = element_text(size = 8, colour = "grey35"), legend.position = "bottom")
  cm <- curve[curve$strategy %in% c("alc_map", "alm", "maximin", "random"), ]; cm$Strategy <- factor(STRAT[cm$strategy], levels = STRAT)
  tg <- targets[targets$strategy == "alc_map" & targets$scale == "pct_map" & !is.na(targets$n_needed), ]
  pA <- ggplot(cm, aes(n, pct_map, colour = Strategy)) +
    geom_ribbon(data = cm[cm$strategy == "random", ], aes(ymin = pct_map_min, ymax = pct_map_max), fill = "#999999", alpha = 0.25, colour = NA) +
    geom_line(linewidth = 0.7) + scale_colour_manual(values = PAL, name = NULL) +
    geom_segment(data = tg, aes(x = n_needed, xend = n_needed, y = 100 - target_pct, yend = -Inf), inherit.aes = FALSE, linetype = "22", colour = "grey40") +
    geom_point(data = tg, aes(n_needed, 100 - target_pct), inherit.aes = FALSE, size = 1.8) +
    geom_text(data = tg, aes(n_needed, 100 - target_pct, label = sprintf("-%g %%: n = %d", target_pct, n_needed)), inherit.aes = FALSE,
              hjust = -0.08, vjust = -0.5, size = 2.8) +
    labs(title = "Latent (epistemic) variance of the map", subtitle = "mean over the grid, % of today; labels = samples the ALC-map design needs",
         x = "new samples", y = "% of today's mean latent variance") + mt
  pB <- ggplot(am, aes(n)) + geom_line(aes(y = pct_map, colour = "latent variance"), linewidth = 0.7) +
    geom_line(aes(y = pct_pred, colour = "predictive variance (latent + tau2)"), linewidth = 0.7) +
    geom_hline(yintercept = floor_pred, linetype = "22", colour = "#222222") +     # the floor of the black curve only
    annotate("text", x = 0, y = floor_pred, label = sprintf("floor of the predictive variance (nugget tau2): %.0f %%", floor_pred),
             hjust = 0, vjust = 1.6, size = 2.8, colour = "#222222") +
    scale_colour_manual(values = c("latent variance" = "#4477AA", "predictive variance (latent + tau2)" = "#222222"), name = NULL) +
    labs(title = "What the ALC-map campaign does to a prediction", subtitle = sprintf("tau2 = %.3f is %.0f %% of the mean predictive variance today and is not reduced by more samples",
                                                                                 pars$tau2, floor_pred), x = "new samples", y = "% of today") +
    expand_limits(y = c(0, 100)) + mt
  sd_lim <- c(0, sqrt(pars$sigma2))
  sdmap <- function(k) { pk <- res$alc_map$pick[seq_len(k)]
    ggplot(data.frame(X = gd$X, Y = gd$Y, v = sqrt(res$alc_map$dg_snap[[as.character(k)]])), aes(X / 1000, Y / 1000, fill = v)) + geom_raster() + coord_equal() +
      scale_fill_viridis_c(option = "magma", name = "SD (log10)", limits = sd_lim) +
      geom_point(data = model, aes(X / 1000, Y / 1000), inherit.aes = FALSE, size = 0.2, colour = "white", alpha = 0.5) +
      geom_point(data = data.frame(X = gd$X[pk], Y = gd$Y[pk]), aes(X / 1000, Y / 1000), inherit.aes = FALSE, size = 0.45, colour = "#33DDFF") +
      labs(title = sprintf("Latent SD after %d ALC-map samples", k),
           subtitle = sprintf("latent variance -%.0f %%, predictive variance -%.1f %% | white = existing, blue = new", 100 - am$pct_map[am$n == k], 100 - am$pct_pred[am$n == k]),
           x = "Easting (km; NAD83 / UTM 11N)", y = "Northing (km)") + mt + theme(panel.grid = element_blank(), legend.position = "right") }
  maps <- lapply(CAMP_MAPS, sdmap)
  p <- if (length(maps) >= 2) (pA | pB) / (maps[[1]] | maps[[2]]) + plot_layout(heights = c(1, 1.5)) else (pA | pB)
  p <- p + plot_annotation(title = sprintf("%s: how many samples does it take? Campaign-size curves, Matern %s", TARGET, NU_LAB),
    subtitle = sprintf("sigma2 = %.3f, rho = %.2f km, tau2 = %.3f (nugget %.0f %%) | exact expectations under the fitted model, %d existing localities, candidates = all %d grid cells",
                       pars$sigma2, pars$rho, pars$tau2, 100 * pars$tau2 / (pars$tau2 + pars$sigma2), nrow(S), nG),
    theme = theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 9, colour = "grey35")))
  ggsave(fig_file("fig_alc_campaign.png"), p, width = 12.5, height = if (length(maps) >= 2) 12.5 else 5.5, dpi = 150, bg = "white")
  cat("fig_alc_campaign.png written\n")

  cw <- rbind(data.frame(panel = "cut-weighted variance (delineation)", curve[curve$strategy %in% c("alc_cut", "alc_map"), c("strategy", "n")],
                         pct = curve$pct_cut[curve$strategy %in% c("alc_cut", "alc_map")]),
              data.frame(panel = "rich-weighted variance (rich ground)", curve[curve$strategy %in% c("alc_rich", "alc_map"), c("strategy", "n")],
                         pct = curve$pct_rich[curve$strategy %in% c("alc_rich", "alc_map")]))
  cw <- cw[cw$n <= CAMP_K_W, ]; cw$Strategy <- factor(STRAT[cw$strategy], levels = STRAT)
  pw <- ggplot(cw, aes(n, pct, colour = Strategy)) + geom_line(linewidth = 0.8) + facet_wrap(~ panel) +
    scale_colour_manual(values = PAL, name = "design") + expand_limits(y = 100) +
    labs(title = sprintf("%s: the cutoff designs on their own objective, against the map design", TARGET),
         subtitle = sprintf("latent variance weighted with today's cut / rich weights, %% of today | cutoff %.4g ppm (%s)", cut_ppm, cut_src),
         x = "new samples", y = "% of today's weighted latent variance") + mt
  ggsave(fig_file("fig_alc_campaign_cutoff.png"), pw, width = 9.5, height = 4.8, dpi = 150, bg = "white")
  cat("fig_alc_campaign_cutoff.png written\n")
}
cat(sprintf("\n73_alc_campaign done in %.1f min\n", as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
