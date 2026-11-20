## 73_alc_campaign.R -- how many samples does it take? Campaign-size curves for the design model of 70.
##
## 70 proposes 20 points. This script follows the same designs much further and reports how the gain grows
## with the size of a campaign: the mean latent variance of the map after n = 1 ... CAMP_K new samples for
##   alc_map   greedy ALC with w = 1 (the map design of 70, continued; any first n points are a design)
##   alm       largest latent variance first
##   maximin   farthest from every sample first (space filling, uses no model)
##   random    grid cells drawn at random (CAMP_N_RANDOM designs: mean, min, max)
##   grid      the conventional survey: stations on a regular square lattice over the whole quadrangle, laid out
##             without a model and without regard to the existing samples (alc_grid_design() in functions/alc.R).
##             Lattices of different sizes are not nested, so every size in CAMP_GRID_N is a design of its own
##             (CAMP_N_GRID random origins each: mean, min, max); between the sizes the curve is interpolated.
##   grid_infill   the same lattice used as an infill survey: stations that have an existing sample within half
##             the grid spacing are left out (the best a regular grid can do with the existing data; still no model)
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
##   CAMP_GRID_N     c(20, 40, ..., 200, 250, 300, 400, 500, 600, 800, 1000, 1250, 1500)   sizes of the regular
##                         grids (integer(0): no grid);   CAMP_N_GRID  10   origins per size
##   CAMP_TARGETS    c(5, 10, 25, 50)   reductions (%) for which the number of samples is reported
##   CAMP_MAPS       c(200, 1000)       campaign sizes whose latent-SD map is drawn (ALC-map design)
##   CAMP_GRID_M     GRID_M             grid resolution (m; a multiple of the grid of 70)
##   ALC_CUTOFF_PPM  NULL               another cutoff (ppm) for the cut / rich designs than the one of 70: a
##                                      new cutoff is evaluated here in minutes, without rerunning 70 (the latent
##                                      mean and SD of the grid do not depend on it)
##   CAMP_REPLOT     FALSE              TRUE: no designs are computed; the summary and the figures are redrawn
##                                      from the three CSVs of an earlier run (a minute, under 1 GB; same ALC_CUTOFF_PPM).
##                                      If that run has no regular grids yet, they are added now (they need no dense
##                                      matrix: minutes with a fast or forked BLAS, about half an hour on one slow core;
##                                      CAMP_GRID_REDO <- TRUE recomputes them)
## Outputs (results/7_design):
##   alc_campaign_curve.csv    strategy, n, mean latent variance and % of today, predictive %, cut- and
##                             rich-weighted % (map, cut, rich designs), share of the map still unsampled
##   alc_campaign_targets.csv  strategy x scale x target reduction -> samples needed
##   alc_campaign_points.csv   the ALC designs in greedy order (map: CAMP_K, cut / rich: CAMP_K_W points):
##                             X, Y, lon, lat, distance to the nearest sample (existing or earlier in the
##                             design), cumulative reductions
##   alc_campaign_grid.csv     one row per regular grid (design x size x origin): spacing, lattice nodes on the map, % of
##                             today's variance left (map, predictive, cut- and rich-weighted), median distance to an existing sample
##   alc_campaign_grid_points.csv   the stations of the first origin of every design and size
##   alc_campaign_grid_vs_alc.csv   per design and size: reduction of the grid next to ALC-map / maximin / random at the
##                             same n, the ALC samples that reach the grid's reduction (map, cut, rich), samples saved
## Figures (figures/7_design): fig_alc_campaign.png, fig_alc_campaign_cutoff.png, fig_alc_campaign_grid.png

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
if (!exists("CAMP_GRID_N"))   CAMP_GRID_N   <- c(seq(20L, 200L, 20L), 250L, 300L, 400L, 500L, 600L, 800L, 1000L, 1250L, 1500L)
if (!exists("CAMP_N_GRID"))   CAMP_N_GRID   <- 10L
if (!exists("CAMP_GRID_REDO")) CAMP_GRID_REDO <- FALSE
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

## samples needed for a reduction of `target` %: the first n that reaches it; for a curve that was computed at some
## sizes only (the regular grids) by linear interpolation between them. NA = not reached.
need <- function(n, pct, target) {
  red <- 100 - pct; i <- which(red >= target - 1e-9)[1]
  if (is.na(i)) return(NA_integer_)
  if (i == 1L || n[i] - n[i - 1L] == 1L) return(as.integer(n[i]))
  as.integer(ceiling(n[i - 1L] + (target - red[i - 1L]) / (red[i] - red[i - 1L]) * (n[i] - n[i - 1L]) - 1e-9))
}
SCALES <- c(pct_map = "latent variance of the map", pct_pred = "predictive variance (latent + tau2)",
            pct_cut = "cut-weighted latent variance", pct_rich = "rich-weighted latent variance")
to_lonlat <- function(X, Y) {
  if (!requireNamespace("sf", quietly = TRUE)) return(data.frame(lon = rep(NA_real_, length(X)), lat = NA_real_))
  p <- sf::st_as_sf(data.frame(X = X, Y = Y), coords = c("X", "Y"), crs = 26911)
  ll <- sf::st_coordinates(sf::st_transform(p, 4326)); data.frame(lon = ll[, 1], lat = ll[, 2])
}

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

points <- do.call(rbind, lapply(c("alc_map", "alc_cut", "alc_rich"), function(s) { r <- res[[s]]; k <- length(r$pick); h <- r$hist
  data.frame(design = sub("alc_", "", s), n = seq_len(k), cell = r$pick, X = gd$X[r$pick], Y = gd$Y[r$pick],
             to_lonlat(gd$X[r$pick], gd$Y[r$pick]), dist_nearest_sample_m = 1000 * h$dist[seq_len(k)],
             mu_log10 = gd$mu_log10[r$pick], sd_log10_today = gd$sd_log10[r$pick],
             red_map_pct = 100 - 100 * h$ivar_map[-1] / iv0, red_cut_pct = 100 - 100 * h$ivar_cut[-1] / h$ivar_cut[1],
             red_rich_pct = 100 - 100 * h$ivar_rich[-1] / h$ivar_rich[1]) }))
write.csv(points, out_file("alc_campaign_points.csv"), row.names = FALSE)
} else {
## ---- CAMP_REPLOT: the designs of an earlier run ------------------------------------------------------------------
  for (f in c("alc_campaign_curve.csv", "alc_campaign_points.csv")) if (!file.exists(out_file(f)))
    stop(f, " not found -- CAMP_REPLOT needs the outputs of a full run of this script")
  curve   <- read.csv(out_file("alc_campaign_curve.csv"), stringsAsFactors = FALSE)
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

## ---- the regular survey grid (the conventional design) ----------------------------------------------------------
## Every lattice is a design of its own and is evaluated in one step (alc_dense_after(): the latent variance of the
## grid cells after all its stations, exact). Two designs: "grid" = the lattice over the whole quadrangle, "grid_infill"
## = the lattice without the stations that have an existing sample within half the spacing.
## Computed in a full run; a CAMP_REPLOT adds the grids if they are missing.
CAMP_GRID_N <- sort(unique(as.integer(CAMP_GRID_N))); CAMP_GRID_N <- CAMP_GRID_N[CAMP_GRID_N >= 1L & CAMP_GRID_N < nG]
GRIDS     <- c("grid", "grid_infill")
GRID_COLS <- c("design", "n", "rep", "spacing_m", "n_lattice", "ivar_map", "pct_map", "pct_pred", "pct_cut", "pct_rich", "unsampled", "dist_existing_med_m")
have_grid <- file.exists(out_file("alc_campaign_grid.csv")) && all(GRIDS %in% curve$strategy)
gr <- NULL; gpts <- NULL
if (length(CAMP_GRID_N) && CAMP_N_GRID > 0L && (!CAMP_REPLOT || !have_grid || CAMP_GRID_REDO)) {
  cat(sprintf("\n== regular grids: %d sizes (%d ... %d stations) x %d origins, with and without the stations next to existing samples ==\n",
              length(CAMP_GRID_N), min(CAMP_GRID_N), max(CAMP_GRID_N), CAMP_N_GRID))
  t0   <- Sys.time()
  jobs <- expand.grid(rep = seq_len(CAMP_N_GRID), n = CAMP_GRID_N, design = GRIDS, stringsAsFactors = FALSE)
  des  <- lapply(seq_len(nrow(jobs)), function(j) { set.seed(SEED + 100000L + 10000L * jobs$rep[j] + jobs$n[j])   # same origin for both designs
    tryCatch(alc_grid_design(G, jobs$n[j], dmin = if (jobs$design[j] == "grid_infill") e0$dmin), error = function(e) NULL) })
  bad  <- unique(jobs[vapply(des, is.null, logical(1)), c("design", "n")])   # sizes the cells cannot hold (coarse CAMP_GRID_M)
  if (nrow(bad)) { cat(sprintf("   left out, no lattice of that size on the %d m cells: %s\n", CAMP_GRID_M, paste(sprintf("%s n = %d", bad$design, bad$n), collapse = ", ")))
    keep <- !paste(jobs$design, jobs$n) %in% paste(bad$design, bad$n); jobs <- jobs[keep, ]; des <- des[keep]; rownames(jobs) <- NULL }
  st0  <- camp_stat(e0$dg)                                 # today (the weights of the cut / rich columns are today's)
  one  <- function(j) { d <- des[[j]]; dg <- alc_dense_after(e0, d$cells); cs <- camp_stat(dg)
    data.frame(design = jobs$design[j], n = jobs$n[j], rep = jobs$rep[j], spacing_m = 1000 * d$spacing, n_lattice = d$n_lattice,
      ivar_map = mean(dg), pct_map = 100 * mean(dg) / iv0, pct_pred = 100 * (mean(dg) + pars$tau2) / (iv0 + pars$tau2),
      pct_cut = 100 * cs[["ivar_cut"]] / st0[["ivar_cut"]], pct_rich = 100 * cs[["ivar_rich"]] / st0[["ivar_rich"]],
      unsampled = 100 * cs[["unsampled"]], dist_existing_med_m = 1000 * median(e0$dmin[d$cells])) }
  nc   <- min(.alc_cores(), nrow(jobs)); ord <- order(-jobs$n)                 # large designs spread over the workers
  gr   <- unlist(.alc_map(lapply(seq_len(nc), function(k) ord[seq(k, nrow(jobs), by = nc)]), function(idx) lapply(idx, one)), recursive = FALSE)
  gr   <- do.call(rbind, gr); gr <- gr[order(match(gr$design, GRIDS), gr$n, gr$rep), GRID_COLS]
  write.csv(gr, out_file("alc_campaign_grid.csv"), row.names = FALSE)
  gpts <- do.call(rbind, lapply(which(jobs$rep == 1L), function(j) { cl <- des[[j]]$cells
    data.frame(design = jobs$design[j], n = jobs$n[j], station = seq_along(cl), cell = cl, X = gd$X[cl], Y = gd$Y[cl], to_lonlat(gd$X[cl], gd$Y[cl]),
               dist_existing_m = 1000 * e0$dmin[cl], sd_log10_today = gd$sd_log10[cl]) }))
  write.csv(gpts, out_file("alc_campaign_grid_points.csv"), row.names = FALSE)
  grow <- do.call(rbind, lapply(intersect(GRIDS, gr$design), function(g) { z <- gr[gr$design == g, ]
    ag <- aggregate(cbind(ivar_map, pct_map, pct_pred, pct_cut, pct_rich, unsampled) ~ n, z, mean)
    data.frame(strategy = g, n = c(0L, as.integer(ag$n)), ivar_map = c(iv0, ag$ivar_map), pct_map = c(100, ag$pct_map),
               pct_pred = c(100, ag$pct_pred), pct_cut = c(100, ag$pct_cut), pct_rich = c(100, ag$pct_rich),
               unsampled = c(100 * st0[["unsampled"]], ag$unsampled),
               pct_map_min = c(100, as.numeric(tapply(z$pct_map, z$n, min))), pct_map_max = c(100, as.numeric(tapply(z$pct_map, z$n, max)))) }))
  curve <- rbind(curve[!curve$strategy %in% GRIDS, ], grow[, names(curve)])
  write.csv(curve, out_file("alc_campaign_curve.csv"), row.names = FALSE)
  cat(sprintf("   %d regular grids done in %.1f min\n", nrow(jobs), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
} else if (have_grid) {
  gr   <- read.csv(out_file("alc_campaign_grid.csv"), stringsAsFactors = FALSE)
  gpts <- if (file.exists(out_file("alc_campaign_grid_points.csv"))) read.csv(out_file("alc_campaign_grid_points.csv"), stringsAsFactors = FALSE) else NULL
}

targets <- do.call(rbind, lapply(unique(curve$strategy), function(s) { z <- curve[curve$strategy == s, ]; z <- z[order(z$n), ]
  do.call(rbind, lapply(names(SCALES), function(v) data.frame(strategy = s, scale = v, scale_label = SCALES[[v]],
    target_pct = CAMP_TARGETS, n_needed = sapply(CAMP_TARGETS, function(tg) need(z$n, z[[v]], tg)), n_max = max(z$n),
    reduction_at_n_max = 100 - z[[v]][nrow(z)]))) }))
write.csv(targets, out_file("alc_campaign_targets.csv"), row.names = FALSE)

## the grids next to the model-based designs: at the same n, and the ALC samples that reach the grid's reduction
cmp <- NULL
if (!is.null(gr)) {
  pk  <- points$cell[points$design == "map"]
  at  <- function(s, v, n) { z <- curve[curve$strategy == s, ]; z[[v]][match(n, z$n)] }             # NA beyond that design
  eqv <- function(s, v, pct) { z <- curve[curve$strategy == s, ]; z <- z[order(z$n), ]               # first n at least as good
    sapply(pct, function(p) { i <- which(z[[v]] <= p + 1e-9)[1]; if (is.na(i)) NA_integer_ else as.integer(z$n[i]) }) }
  cmp <- do.call(rbind, lapply(intersect(GRIDS, unique(gr$design)), function(g) {
    gm <- curve[curve$strategy == g & curve$n > 0, ]; gm <- gm[order(gm$n), ]; z <- gr[gr$design == g, ]
    data.frame(design = g, n = gm$n, spacing_m = as.numeric(tapply(z$spacing_m, z$n, mean)),
      red_map_grid = 100 - gm$pct_map, red_map_grid_min = 100 - gm$pct_map_max, red_map_grid_max = 100 - gm$pct_map_min,
      red_map_alc_map = 100 - at("alc_map", "pct_map", gm$n), red_map_maximin = 100 - at("maximin", "pct_map", gm$n),
      red_map_random = 100 - at("random", "pct_map", gm$n),
      n_alc_map_equiv = eqv("alc_map", "pct_map", gm$pct_map), n_random_equiv = eqv("random", "pct_map", gm$pct_map),
      red_cut_grid = 100 - gm$pct_cut, red_cut_alc_cut = 100 - at("alc_cut", "pct_cut", gm$n), n_alc_cut_equiv = eqv("alc_cut", "pct_cut", gm$pct_cut),
      red_rich_grid = 100 - gm$pct_rich, red_rich_alc_rich = 100 - at("alc_rich", "pct_rich", gm$n), n_alc_rich_equiv = eqv("alc_rich", "pct_rich", gm$pct_rich),
      unsampled_grid = gm$unsampled, unsampled_alc_map = at("alc_map", "unsampled", gm$n),
      dist_existing_med_m_grid = as.numeric(tapply(z$dist_existing_med_m, z$n, mean)),
      dist_existing_med_m_alc_map = sapply(gm$n, function(k) if (k <= length(pk)) 1000 * median(e0$dmin[pk[seq_len(k)]]) else NA_real_)) }))
  cmp$saved_pct_alc_map <- 100 * (1 - cmp$n_alc_map_equiv / cmp$n)      # samples ALC-map saves for the grid's reduction
  write.csv(cmp, out_file("alc_campaign_grid_vs_alc.csv"), row.names = FALSE)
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
cat("-- cutoff-weighted variance: targeted design vs the map design (and the regular grids) --\n")
tc <- targets[(targets$scale == "pct_cut" & targets$strategy %in% c("alc_cut", "alc_map", "grid", "grid_infill")) |
              (targets$scale == "pct_rich" & targets$strategy %in% c("alc_rich", "alc_map", "grid", "grid_infill")), c("strategy", "scale", "target_pct", "n_needed")]
tc <- reshape(tc, idvar = c("strategy", "scale"), timevar = "target_pct", direction = "wide")
names(tc) <- sub("n_needed\\.", "-", names(tc)); names(tc)[-(1:2)] <- paste0(names(tc)[-(1:2)], " %"); print(tc, row.names = FALSE)
am <- curve[curve$strategy == "alc_map", ]; kk <- intersect(c(20, 50, 100, 200, 500, 1000, CAMP_K), am$n)
cat("\n-- ALC-map design: % of today's variance left after n samples --\n")
print(round(am[am$n %in% kk, c("n", "pct_map", "pct_pred", "unsampled")], 1), row.names = FALSE)
nn <- function(k) { P <- G[res$alc_map$pick[seq_len(k)], , drop = FALSE]; D <- alc_dist(P, P); diag(D) <- Inf; 1000 * median(apply(D, 1, min)) }
cat(sprintf("spacing of the new points (median nearest-neighbour distance): %s\n",
            paste(sprintf("n = %d: %.0f m", kk[kk >= 20], sapply(kk[kk >= 20], nn)), collapse = " | ")))
if (!is.null(cmp)) { ow <- options(width = 220)
  for (g in unique(cmp$design)) {
    cat(sprintf("\n-- %s (mean of %d origins) against the model-based designs: reduction of the latent map variance (%%) --\n",
                c(grid = "regular grid", grid_infill = "regular grid, infill (no station within half the spacing of an existing sample)")[[g]], length(unique(gr$rep))))
    pc <- cmp[cmp$design == g, c("n", "spacing_m", "red_map_grid", "red_map_grid_min", "red_map_grid_max", "red_map_alc_map", "red_map_maximin", "red_map_random",
                                 "n_alc_map_equiv", "saved_pct_alc_map", "dist_existing_med_m_grid", "dist_existing_med_m_alc_map")]
    names(pc) <- c("n", "spacing_m", "grid", "grid_min", "grid_max", "alc_map", "maximin", "random", "n_alc_for_grid", "alc_saves_%", "dist_grid_m", "dist_alc_m")
    print(round(pc, 2), row.names = FALSE)
    cw2 <- cmp[cmp$design == g & !is.na(cmp$red_cut_alc_cut), c("n", "red_cut_grid", "red_cut_alc_cut", "n_alc_cut_equiv", "red_rich_grid", "red_rich_alc_rich", "n_alc_rich_equiv")]
    if (nrow(cw2)) { cat("   on the cutoff objectives: reduction of the cut- / rich-weighted variance (%), against ALC-cut / ALC-rich at the same n\n"); print(round(cw2, 2), row.names = FALSE) }
  }
  options(ow)
}

## ---- figures --------------------------------------------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)) {
  library(ggplot2); library(patchwork)
  STRAT <- c(alc_map = "ALC-map", alc_cut = "ALC-cut", alc_rich = "ALC-rich", alm = "ALM (max variance)",
             random = "random", maximin = "maximin (space filling)", grid = "regular grid", grid_infill = "regular grid, infill")
  PAL   <- c("ALC-map" = "#4477AA", "ALC-cut" = "#EE6677", "ALC-rich" = "#228833", "ALM (max variance)" = "#CCBB44",
             "random" = "#999999", "maximin (space filling)" = "#AA3377", "regular grid" = "#66CCEE", "regular grid, infill" = "#332288")
  mt <- theme_minimal(base_size = 9.5) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
                                               plot.subtitle = element_text(size = 8, colour = "grey35"), legend.position = "bottom")
  cm <- curve[curve$strategy %in% c("alc_map", "alm", "maximin", "random", "grid", "grid_infill"), ]; cm$Strategy <- factor(STRAT[cm$strategy], levels = STRAT)
  cm <- cm[cm$n <= CAMP_K, ]; cgr <- cm[cm$strategy %in% c("grid", "grid_infill") & cm$n > 0, ]   # the grids: one point per size
  tg <- targets[targets$strategy == "alc_map" & targets$scale == "pct_map" & !is.na(targets$n_needed), ]
  pA <- ggplot(cm, aes(n, pct_map, colour = Strategy)) +
    geom_ribbon(data = cm[cm$strategy == "random", ], aes(ymin = pct_map_min, ymax = pct_map_max), fill = "#999999", alpha = 0.25, colour = NA) +
    geom_line(linewidth = 0.7) + scale_colour_manual(values = PAL, name = NULL) +
    geom_linerange(data = cgr, aes(ymin = pct_map_min, ymax = pct_map_max), linewidth = 0.5, show.legend = FALSE) +
    geom_point(data = cgr, size = 1.1, show.legend = FALSE) +
    geom_segment(data = tg, aes(x = n_needed, xend = n_needed, y = 100 - target_pct, yend = -Inf), inherit.aes = FALSE, linetype = "22", colour = "grey40") +
    geom_point(data = tg, aes(n_needed, 100 - target_pct), inherit.aes = FALSE, size = 1.8) +
    geom_text(data = tg, aes(n_needed, 100 - target_pct, label = sprintf("-%g %%: n = %d", target_pct, n_needed)), inherit.aes = FALSE,
              hjust = -0.08, vjust = -0.5, size = 2.8) +
    labs(title = "Latent (epistemic) variance of the map", subtitle = "mean over the map, % of today; labels = samples the ALC-map design needs; regular grid: one lattice per point",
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

  cw <- rbind(data.frame(panel = "cut-weighted variance (delineation)", curve[curve$strategy %in% c("alc_cut", "alc_map", "grid", "grid_infill"), c("strategy", "n")],
                         pct = curve$pct_cut[curve$strategy %in% c("alc_cut", "alc_map", "grid", "grid_infill")]),
              data.frame(panel = "rich-weighted variance (rich ground)", curve[curve$strategy %in% c("alc_rich", "alc_map", "grid", "grid_infill"), c("strategy", "n")],
                         pct = curve$pct_rich[curve$strategy %in% c("alc_rich", "alc_map", "grid", "grid_infill")]))
  cw <- cw[cw$n <= CAMP_K_W, ]; cw$Strategy <- factor(STRAT[cw$strategy], levels = STRAT)
  pw <- ggplot(cw, aes(n, pct, colour = Strategy)) + geom_line(linewidth = 0.8) + facet_wrap(~ panel) +
    geom_point(data = cw[cw$strategy %in% c("grid", "grid_infill") & cw$n > 0, ], size = 1.1, show.legend = FALSE) +
    scale_colour_manual(values = PAL, name = "design") + expand_limits(y = 100) +
    labs(title = sprintf("%s: the cutoff designs on their own objective, against the map design", TARGET),
         subtitle = sprintf("latent variance weighted with today's cut / rich weights, %% of today | cutoff %.4g ppm (%s)", cut_ppm, cut_src),
         x = "new samples", y = "% of today's weighted latent variance") + mt
  ggsave(fig_file("fig_alc_campaign_cutoff.png"), pw, width = 9.5, height = 4.8, dpi = 150, bg = "white")
  cat("fig_alc_campaign_cutoff.png written\n")

  ## the conventional survey against the ALC-map design: the maps at one campaign size, and what the grid costs
  kg <- if (!is.null(cmp) && !is.null(gpts)) intersect(CAMP_MAPS, gpts$n)[1] else NA
  if (!is.na(kg)) {
    map2 <- function(dg, cells, ttl) ggplot(data.frame(X = gd$X, Y = gd$Y, v = sqrt(dg)), aes(X / 1000, Y / 1000, fill = v)) + geom_raster() + coord_equal() +
      scale_fill_viridis_c(option = "magma", name = "SD (log10)", limits = sd_lim) +
      geom_point(data = model, aes(X / 1000, Y / 1000), inherit.aes = FALSE, size = 0.2, colour = "white", alpha = 0.5) +
      geom_point(data = data.frame(X = gd$X[cells], Y = gd$Y[cells]), aes(X / 1000, Y / 1000), inherit.aes = FALSE, size = 0.55, colour = "#33DDFF") +
      labs(title = ttl, subtitle = sprintf("latent variance -%.1f %% | new samples: median %.0f m\nfrom an existing one", 100 - 100 * mean(dg) / iv0, 1000 * median(e0$dmin[cells])),
           x = "Easting (km)", y = "Northing (km)") + mt + theme(panel.grid = element_blank(), legend.position = "right")
    gmap <- function(g, lab) { cl <- gpts$cell[gpts$design == g & gpts$n == kg]
      map2(alc_dense_after(e0, cl), cl, sprintf("%d stations, %s (%.0f m)", kg, lab, gr$spacing_m[gr$design == g & gr$n == kg & gr$rep == 1])) }
    ce <- cmp[cmp$n <= CAMP_K & !is.na(cmp$n_alc_map_equiv), ]; ce$Design <- factor(STRAT[ce$design], levels = STRAT[c("grid", "grid_infill")])
    pE <- ggplot(ce, aes(n, n_alc_map_equiv, colour = Design)) + geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "grey40") +
      geom_line(linewidth = 0.7) + geom_point(size = 1.3) + scale_colour_manual(values = PAL, name = NULL) +
      labs(title = "ALC-map samples that reach the reduction of a regular grid", subtitle = "dashed: as many samples as the grid has stations (below the line: ALC-map needs fewer)",
           x = "stations of the regular grid", y = "ALC-map samples for the same reduction") + mt
    pS <- ggplot(ce, aes(n, saved_pct_alc_map, colour = Design)) + geom_hline(yintercept = 0, linetype = "22", colour = "grey40") +
      geom_line(linewidth = 0.7) + geom_point(size = 1.3) + scale_colour_manual(values = PAL, name = NULL) +
      labs(title = "Samples saved by ALC-map", subtitle = "% of the grid's stations, for the same reduction of the latent map variance",
           x = "stations of the regular grid", y = "% fewer samples with ALC-map") + mt
    pg <- (map2(res$alc_map$dg_snap[[as.character(kg)]], res$alc_map$pick[seq_len(kg)], sprintf("%d ALC-map samples", kg)) |
           gmap("grid", "regular grid") | gmap("grid_infill", "infill grid")) / (pE | pS) + plot_layout(heights = c(1.45, 1)) +
      plot_annotation(title = sprintf("%s: the conventional regular grid against the ALC-map design, Matern %s", TARGET, NU_LAB),
        subtitle = sprintf("top: latent SD of the map after the campaign (white = existing samples, blue = new; one grid origin) | bottom: mean of %d origins per size | infill = no station within half the spacing of an existing sample",
                           length(unique(gr$rep))),
        theme = theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 8.5, colour = "grey35")))
    ggsave(fig_file("fig_alc_campaign_grid.png"), pg, width = 14.5, height = 11.5, dpi = 150, bg = "white")
    cat("fig_alc_campaign_grid.png written\n")
  }
}
cat(sprintf("\n73_alc_campaign done in %.1f min\n", as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
