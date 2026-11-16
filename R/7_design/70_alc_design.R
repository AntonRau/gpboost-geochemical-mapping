## 70_alc_design.R -- where to sample next: an objective sampling design by active learning.
##
## Criterion: ALC (active learning Cohn), the expected reduction of the integrated latent variance over
## the WHOLE 100 m grid when one more sample is taken at s (functions/alc.R; Cohn 1996; Seo et al. 2000;
## Gramacy 2020 ch. 6). It needs only the locations and the fitted covariance parameters, not the future
## assay, so a batch of ALC_K points is planned greedily now: each chosen point joins the design as a
## pseudo-observation before the next one is chosen. Three weightings of the grid cells (one design each):
##   map   w = 1                             the best map everywhere
##   cut   w = Phi(-|mu - c| / sd)           delineation: cells whose side of the cutoff c is uncertain
##   rich  w = Phi((mu - c) / sd)            rich ground: cells probably above c
## Design model: GPBoost + covariates with the trees on ALL 24 covariates ("gpboost_covall", 18 with
## FEATURES = "all"; its config must exist, else the tuned params of "gpboost_cov" are used on the same
## features with a warning). Only the GP part b(s) carries the uncertainty that sampling reduces: mu and
## sd are the LATENT mean / SD (epistemic, no nugget), consistent with the epistemic maps of the report.
## Candidates = every grid cell (replicates next to existing localities allowed), integration = every
## grid cell (no truncation). Stability: ALC_N_BOOT bootstrap refits give the spread of (sigma2, rho,
## tau2) and the rank of every proposed cell under each draw's criterion (evaluated on the real design).
## ALC_BOOT = "subsample" (default): refit on a random ALC_SUB_FRAC (80 %) of the localities WITHOUT
## replacement (estimates centred on the full-data fit, spread slightly inflated by the smaller n);
## "parametric": y* = F(x) + b* + eps* simulated from the fitted model at the real localities and refitted
## (the trees then absorb part of the simulated noise, so tau2 comes out lower than the point estimate).
## Resampling WITH replacement is not offered: duplicated localities with identical values drive tau2
## and rho to 0 (checked).
##
## Run:  FIX_NU <- 0.5; TARGET <- "Cu"; source("R/7_design/70_alc_design.R")     (then TARGET <- "Fe")
##       on Euler:  bash R/tools/alc.sh design      (one job per element; OpenBLAS makes the G x G passes fast)
## Settings (set before source()):
##   ALC_K           20     points per design (greedy batch)
##   ALC_KINDS       c("map", "cut", "rich")
##   ALC_CUTOFF_PPM  NULL   cutoff c in ppm; NULL = 90th percentile of the element's localities (placeholder
##                          until the partners name a geological cutoff)
##   ALC_N_BOOT      50     bootstrap draws for the stability check (0 = skip)
##   ALC_BOOT        "subsample" | "parametric"   (see above); ALC_SUB_FRAC 0.8 for "subsample"
##   ALC_BOOT_GREEDY 0      draws for which the whole greedy batch is repeated too (slow; 0 = ranking only)
##   ALC_BLOCK       1000   candidate columns per block (memory)
## Outputs (results/7_design):
##   alc_design_points.csv      weight, step, X, Y (m), lon, lat, alc, reduction of the integrated variance,
##                              cumulative %, latent mean / SD / P(> c) at the cell, distance to nearest locality
##   alc_design_grid.csv        per cell: mu, sd (before), w_cut, w_rich, alc_<weight> (criterion before the
##                              first pick), sd_after_<weight> (after the ALC_K points)
##   alc_design_curve.csv       weight, step 0..K: integrated latent variance (unweighted and w0-weighted)
##   alc_design_pars.csv        covariance parameters, effective range, nugget share, cutoff, model config
##   alc_design_bootstrap.csv / alc_design_bootstrap_points.csv   stability check (if ALC_N_BOOT > 0)
## Figures (figures/7_design): fig_alc_design_<weight>.png, fig_alc_design_curve.png, fig_alc_design_bootstrap.png

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")
source("functions/alc.R")

if (!exists("ALC_K"))           ALC_K           <- 20L
if (!exists("ALC_KINDS"))       ALC_KINDS       <- c("map", "cut", "rich")
if (!exists("ALC_CUTOFF_PPM"))  ALC_CUTOFF_PPM  <- NULL
if (!exists("ALC_N_BOOT"))      ALC_N_BOOT      <- 50L
if (!exists("ALC_BOOT_GREEDY")) ALC_BOOT_GREEDY <- 0L
if (!exists("ALC_BOOT"))        ALC_BOOT        <- "subsample"
if (!exists("ALC_SUB_FRAC"))    ALC_SUB_FRAC    <- 0.8
if (!exists("ALC_MODEL"))       ALC_MODEL       <- "gpboost_covall"
ALC_FEATURES <- "all"
coords <- function(df) as.matrix(df[, c("X_km", "Y_km")])
feat   <- function(df) gpb_feat(df, list(), ALC_FEATURES)
DESIGN_LAB <- sprintf("GPBoost + cov (all %d, terrain + %s)", length(COV_ALL), SPEC_LABEL)   # figure titles: 24 Sentinel / 26 AVIRIS
t_all  <- Sys.time()

## ---- design model: GPBoost + cov (all 24) on all localities ---------------------------------------------
mc <- add_cov_localities(model)
gc <- add_cov_grid(build_grid(GRID_M))
FALLBACK <- list(params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L, min_data_in_leaf = 20L,
                               verbose = -1L), nrounds = 50L, gp_cov = "matern", features = ALC_FEATURES)
if (file.exists(out_file(paste0(ALC_MODEL, "_config.rds")))) {
  CFG <- load_gpb_config(ALC_MODEL, FALLBACK); CFG_SRC <- ALC_MODEL
} else if (file.exists(out_file("gpboost_cov_config.rds"))) {
  CFG <- load_gpb_config("gpboost_cov", FALLBACK); CFG_SRC <- "gpboost_cov (PCA model's tuning)"
  warning(ALC_MODEL, "_config.rds not found -> trees on all 24 covariates with the tuned params of gpboost_cov. ",
          "Run 18 with FEATURES <- 'all' first (R/tools/alc.sh tune) for the tuned design model.")
} else { CFG <- FALLBACK; CFG_SRC <- "fallback"; warning("no GPBoost + cov config found -> fallback params") }
cat(sprintf("Design model: GPBoost + cov (%s), nrounds = %d, config from %s | %d localities, %d grid cells\n",
            ALC_FEATURES, CFG$nrounds, CFG_SRC, nrow(mc), nrow(gc)))
fit_design <- function(d) alc_fit(feat(d), d$y_log10, coords(d), CFG, MATERN_SHAPE)   # list(bst, gpm, pars)
fit  <- fit_design(mc); bst <- fit$bst
pars <- fit$pars
eff  <- matern_eff_range(pars$rho, pars$nu)
cat(sprintf("GP (Matern %s): sigma2 = %.4f, rho = %.3f km (effective range %.2f km), tau2 = %.4f (nugget share %.0f %%)\n",
            NU_LAB, pars$sigma2, pars$rho, eff, pars$tau2, 100 * pars$tau2 / (pars$tau2 + pars$sigma2)))

## latent mean / SD on the grid from the fitted model, and the same SD from the posterior formulas of alc.R
pl <- predict(bst, data = feat(gc), gp_coords_pred = coords(gc), predict_var = TRUE, pred_latent = TRUE)
mu_g  <- as.numeric(pl$fixed_effect) + as.numeric(pl$random_effect_mean)
sd_gp <- sqrt(pmax(as.numeric(pl$random_effect_cov), 0))
S  <- coords(mc); G <- coords(gc)
st0 <- alc_state(S, pars)
sd_g <- sqrt(alc_var(st0, G))
gap <- max(abs(sd_g - sd_gp))
cat(sprintf("latent SD on the grid: alc.R vs GPBoost predict(pred_latent = TRUE): max |diff| = %.2e%s\n", gap,
            if (gap > 1e-3) "   <-- CHECK (covariance parameters / parametrisation?)" else " (consistent)"))
F_loc <- as.numeric(predict(bst, data = feat(mc), gp_coords_pred = S, predict_var = FALSE, pred_latent = TRUE)$fixed_effect)
alc_finalize(fit)

## ---- cutoff --------------------------------------------------------------------------------------------
cut_ppm <- if (!is.null(ALC_CUTOFF_PPM)) as.numeric(ALC_CUTOFF_PPM) else unname(quantile(model$y_ppm, 0.9))
cut_src <- if (!is.null(ALC_CUTOFF_PPM)) "ALC_CUTOFF_PPM" else "90th percentile of the localities (placeholder)"
cut <- log10(cut_ppm)
cat(sprintf("Cutoff c = %.1f ppm %s (log10 %.3f): %.1f %% of the grid has P(latent > c) > 0.5\n",
            cut_ppm, tlab("Cu"), cut, 100 * mean(mu_g > cut)))
write.csv(data.frame(target = TARGET, model = ALC_MODEL, config_from = CFG_SRC, nrounds = CFG$nrounds, nu = pars$nu,
                     sigma2 = pars$sigma2, rho_km = pars$rho, eff_range_km = eff, tau2 = pars$tau2,
                     nugget_share = pars$tau2 / (pars$tau2 + pars$sigma2), cutoff_ppm = cut_ppm, cutoff_log10 = cut,
                     cutoff_source = cut_src, n_localities = nrow(mc), n_grid = nrow(gc), k = ALC_K),
          out_file("alc_design_pars.csv"), row.names = FALSE)

## ---- the three designs ------------------------------------------------------------------------------------
to_lonlat <- function(X, Y) {
  p <- sf::st_as_sf(data.frame(X = X, Y = Y), coords = c("X", "Y"), crs = 26911)
  ll <- sf::st_coordinates(sf::st_transform(p, 4326)); data.frame(lon = ll[, 1], lat = ll[, 2])
}
near_m <- function(P) 1000 * apply(alc_dist(P, S), 1, min)
designs <- list(); points <- data.frame(); curve <- data.frame()
grid_out <- data.frame(X = gc$X, Y = gc$Y, mu_log10 = mu_g, sd_log10 = sd_g,
                       w_cut = alc_weight("cut", sd_g, mu_g, cut), w_rich = alc_weight("rich", sd_g, mu_g, cut))
for (kind in ALC_KINDS) {
  cat(sprintf("\n== ALC-%s: %s ==\n", kind, ALC_WEIGHTS[[kind]]))
  t0 <- Sys.time()
  d  <- alc_greedy(S, pars, C = G, k = ALC_K, strategy = "alc", kind = kind, G = G, mu = mu_g, cut = cut)
  designs[[kind]] <- d
  h  <- d$hist; K <- ALC_K
  red_map <- h$ivar_map[1:K] - h$ivar_map[2:(K + 1)]; red_w0 <- h$ivar_w0[1:K] - h$ivar_w0[2:(K + 1)]
  pts <- data.frame(weight = kind, step = 1:K, cell = d$pick, X = gc$X[d$pick], Y = gc$Y[d$pick],
                    to_lonlat(gc$X[d$pick], gc$Y[d$pick]), alc = h$score[1:K],
                    red_ivar_map = red_map, red_ivar_w = red_w0,
                    cum_pct_ivar_map = 100 * cumsum(red_map) / h$ivar_map[1],
                    cum_pct_ivar_w   = 100 * cumsum(red_w0)  / h$ivar_w0[1],
                    mu_log10 = mu_g[d$pick], sd_log10_before = sd_g[d$pick], sd_log10_after = sqrt(alc_var(d$state, G[d$pick, , drop = FALSE])),
                    p_above_cut = grid_out$w_rich[d$pick], dist_nearest_locality_m = near_m(G[d$pick, , drop = FALSE]))
  points <- rbind(points, pts)
  curve  <- rbind(curve, data.frame(weight = kind, step = 0:K, ivar_map = h$ivar_map, ivar_w = h$ivar_w0,
                                    pct_ivar_map = 100 * h$ivar_map / h$ivar_map[1], pct_ivar_w = 100 * h$ivar_w0 / h$ivar_w0[1]))
  grid_out[[paste0("alc_", kind)]]      <- d$scores0
  grid_out[[paste0("sd_after_", kind)]] <- sqrt(alc_var(d$state, G))
  cat(sprintf("   %d points in %.1f min: integrated latent variance %.4f -> %.4f (-%.1f %%), w-weighted -%.1f %%\n",
              K, as.numeric(difftime(Sys.time(), t0, units = "mins")), h$ivar_map[1], h$ivar_map[K + 1],
              100 * (1 - h$ivar_map[K + 1] / h$ivar_map[1]), 100 * (1 - h$ivar_w0[K + 1] / h$ivar_w0[1])))
  print(round(pts[, c("step", "X", "Y", "alc", "cum_pct_ivar_map", "cum_pct_ivar_w", "mu_log10", "sd_log10_before", "p_above_cut", "dist_nearest_locality_m")], 3), row.names = FALSE)
}
write.csv(points,   out_file("alc_design_points.csv"), row.names = FALSE)
write.csv(curve,    out_file("alc_design_curve.csv"),  row.names = FALSE)
write.csv(grid_out, out_file("alc_design_grid.csv"),   row.names = FALSE)

## ---- stability: bootstrap of the localities -> covariance parameters -> criterion ------------------------------
boot <- data.frame(); boot_pts <- data.frame()
if (ALC_N_BOOT > 0) {
  cat(sprintf("\n== bootstrap stability check: %d %s draws (greedy batch repeated for %d) ==\n", ALC_N_BOOT, ALC_BOOT, ALC_BOOT_GREEDY))
  set.seed(SEED)
  Lk <- chol(alc_k(S, S, pars) + diag(1e-8, nrow(S)))                   # K_SS = t(Lk) Lk, for b* ~ GP(0, K_SS)
  boot_data <- function() switch(ALC_BOOT,
    parametric = { d <- mc; d$y_log10 <- F_loc + as.numeric(crossprod(Lk, rnorm(nrow(S)))) + rnorm(nrow(S), 0, sqrt(pars$tau2)); d },
    subsample  = mc[sort(sample.int(nrow(mc), round(ALC_SUB_FRAC * nrow(mc)))), ],
    stop("ALC_BOOT must be 'parametric' or 'subsample'"))
  for (b in seq_len(ALC_N_BOOT)) {
    t0 <- Sys.time()
    fb  <- tryCatch(fit_design(boot_data()), error = function(e) NULL)
    if (is.null(fb)) { message("  draw ", b, ": fit failed, skipped"); next }
    pb  <- fb$pars
    plb <- predict(fb$bst, data = feat(gc), gp_coords_pred = coords(gc), predict_var = FALSE, pred_latent = TRUE)
    mub <- as.numeric(plb$fixed_effect) + as.numeric(plb$random_effect_mean)
    alc_finalize(fb)
    stb <- alc_state(S, pb)                                   # the REAL design, the draw's parameters
    W_G <- alc_W(stb, G); sdb <- sqrt(alc_var(stb, G, W_G))
    row <- data.frame(draw = b, sigma2 = pb$sigma2, rho_km = pb$rho, tau2 = pb$tau2,
                      eff_range_km = matern_eff_range(pb$rho, pb$nu), nugget_share = pb$tau2 / (pb$tau2 + pb$sigma2))
    for (kind in ALC_KINDS) {
      w  <- alc_weight(kind, sdb, mub, cut)
      sc <- alc_scores(stb, G, w, G, W_G = W_G)
      d0 <- designs[[kind]]
      rk <- rank(-sc)[d0$pick]                                 # rank of each proposed cell under this draw (1 = best)
      row[[paste0("spearman_", kind)]] <- cor(sc, d0$scores0, method = "spearman")
      row[[paste0("top1_dist_m_", kind)]] <- 1000 * alc_dist(G[which.max(sc), , drop = FALSE], G[d0$pick[1], , drop = FALSE])[1, 1]
      bp <- data.frame(draw = b, weight = kind, step = seq_along(d0$pick), rank = rk, overlap_m = NA_real_)
      if (b <= ALC_BOOT_GREEDY) {                              # the draw's own greedy batch vs the proposal
        db <- alc_greedy(S, pb, C = G, k = ALC_K, strategy = "alc", kind = kind, G = G, mu = mub, cut = cut, verbose = FALSE)
        bp$overlap_m <- 1000 * apply(alc_dist(G[d0$pick, , drop = FALSE], G[db$pick, , drop = FALSE]), 1, min)
      }
      boot_pts <- rbind(boot_pts, bp)
    }
    boot <- rbind(boot, row)
    cat(sprintf("  draw %2d: sigma2 %.3f rho %.3f tau2 %.3f | spearman %s | top-1 moved %s m (%.0f s)\n", b, pb$sigma2, pb$rho, pb$tau2,
                paste(sprintf("%s %.2f", ALC_KINDS, unlist(row[paste0("spearman_", ALC_KINDS)])), collapse = ", "),
                paste(round(unlist(row[paste0("top1_dist_m_", ALC_KINDS)])), collapse = "/"),
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  write.csv(boot, out_file("alc_design_bootstrap.csv"), row.names = FALSE)
  if (nrow(boot_pts)) {
    q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
    agg <- do.call(rbind, lapply(split(boot_pts, list(boot_pts$weight, boot_pts$step), drop = TRUE), function(z)
      data.frame(weight = z$weight[1], step = z$step[1], rank_median = median(z$rank), rank_q05 = q(z$rank, .05),
                 rank_q95 = q(z$rank, .95), share_top20 = mean(z$rank <= 20), share_top1pct = mean(z$rank <= 0.01 * nrow(gc)),
                 overlap_median_m = if (all(is.na(z$overlap_m))) NA_real_ else median(z$overlap_m, na.rm = TRUE),
                 share_within_300m = if (all(is.na(z$overlap_m))) NA_real_ else mean(z$overlap_m <= 300, na.rm = TRUE))))
    agg <- agg[order(agg$weight, agg$step), ]
    write.csv(agg, out_file("alc_design_bootstrap_points.csv"), row.names = FALSE)
    cat("\nbootstrap: rank of the proposed cells under the draws (median [q05, q95]; share of draws with rank <= 20)\n")
    print(agg[, c("weight", "step", "rank_median", "rank_q05", "rank_q95", "share_top20", "share_top1pct")], row.names = FALSE)
    cat(sprintf("parameters over the draws: sigma2 %.3f [%.3f, %.3f], rho %.3f [%.3f, %.3f] km, tau2 %.3f [%.3f, %.3f]\n",
                median(boot$sigma2), q(boot$sigma2, .05), q(boot$sigma2, .95), median(boot$rho_km), q(boot$rho_km, .05),
                q(boot$rho_km, .95), median(boot$tau2), q(boot$tau2, .05), q(boot$tau2, .95)))
    cat(sprintf("Spearman(criterion, point estimate): %s\n",
                paste(sprintf("%s %.2f [%.2f, %.2f]", ALC_KINDS, sapply(ALC_KINDS, function(k) median(boot[[paste0("spearman_", k)]])),
                              sapply(ALC_KINDS, function(k) q(boot[[paste0("spearman_", k)]], .05)),
                              sapply(ALC_KINDS, function(k) q(boot[[paste0("spearman_", k)]], .95))), collapse = ", ")))
  }
}

## ---- figures -----------------------------------------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)) {
  library(ggplot2); library(patchwork)
  XLAB <- "Easting (km; NAD83 / UTM 11N)"; YLAB <- "Northing (km)"
  mt <- theme_minimal(base_size = 9.5) + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 10),
                                               plot.subtitle = element_text(size = 8, colour = "grey35"))
  loc_layer <- geom_point(data = model, aes(X / 1000, Y / 1000), inherit.aes = FALSE, size = 0.25, colour = "white", alpha = 0.55)
  pick_layer <- function(pts, fill) list(                       # proposed points, numbered in greedy order
    geom_point(data = pts, aes(X / 1000, Y / 1000), inherit.aes = FALSE, shape = 21, size = 3.2, fill = fill, colour = "black", stroke = 0.4),
    geom_text(data = pts, aes(X / 1000, Y / 1000, label = step), inherit.aes = FALSE, size = 2.1, fontface = "bold", nudge_y = 0.32))
  rmap <- function(v, name, ttl, sub = NULL, option = "viridis", trans = "identity", limits = NULL, pts = NULL, locs = TRUE) {
    p <- ggplot(data.frame(X = gc$X, Y = gc$Y, v = v), aes(X / 1000, Y / 1000, fill = v)) + geom_raster() + coord_equal() +
      scale_fill_viridis_c(option = option, name = name, trans = trans, limits = limits) +
      labs(title = ttl, subtitle = sub, x = XLAB, y = YLAB) + mt
    if (locs) p <- p + loc_layer
    if (!is.null(pts)) p <- p + pick_layer(pts, if (option == "magma") "#33DDFF" else "#EE6677")   # contrast with the palette
    p
  }
  sd_lim <- c(min(c(sd_g, unlist(grid_out[grep("^sd_after_", names(grid_out))]))), max(sd_g))
  for (kind in ALC_KINDS) {
    pts <- points[points$weight == kind, ]; cv <- curve[curve$weight == kind, ]
    p1 <- rmap(grid_out[[paste0("alc_", kind)]], "ALC", sprintf("ALC-%s: expected reduction of the integrated latent variance", kind),
               sprintf("%s | numbers = order of the %d greedy picks", ALC_WEIGHTS[[kind]], ALC_K), pts = pts)
    p2 <- if (kind == "map")
      rmap(10^mu_g, tlab("Cu (ppm)"), "Latent mean (trees + GP)", sprintf("%s, log10 scale", DESIGN_LAB), trans = "log10", pts = pts) else
      rmap(grid_out[[paste0("w_", kind)]], "w", sprintf("weight w(g) of ALC-%s", kind),
           sprintf("cutoff %.0f ppm (%s)", cut_ppm, cut_src), option = "cividis", limits = c(0, 1), pts = pts)
    p3 <- rmap(sd_g, "SD (log10)", "Latent SD before", "posterior SD of the GP part b(s), existing localities", option = "magma", limits = sd_lim)
    p4 <- rmap(grid_out[[paste0("sd_after_", kind)]], "SD (log10)", sprintf("Latent SD after the %d points", ALC_K),
               sprintf("integrated variance -%.1f %% (w-weighted -%.1f %%)", 100 - tail(cv$pct_ivar_map, 1), 100 - tail(cv$pct_ivar_w, 1)),
               option = "magma", limits = sd_lim, pts = pts)
    p <- (p1 | p2) / (p3 | p4) + plot_annotation(
      title = sprintf("%s: ALC sampling design (%s), %s, Matern %s", TARGET, kind, DESIGN_LAB, NU_LAB),
      subtitle = sprintf("sigma2 = %.3f, rho = %.2f km (eff. range %.2f km), tau2 = %.3f (nugget %.0f %%) | candidates = all %d grid cells, integration over all cells",
                         pars$sigma2, pars$rho, eff, pars$tau2, 100 * pars$tau2 / (pars$tau2 + pars$sigma2), nrow(gc)),
      theme = theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 9, colour = "grey35")))
    ggsave(fig_file(sprintf("fig_alc_design_%s.png", kind)), p, width = 12.5, height = 13, dpi = 150, bg = "white")
    cat(sprintf("fig_alc_design_%s.png written\n", kind))
  }
  ## diminishing returns: integrated variance vs number of points, one line per weight
  cl <- transform(curve, weight = factor(weight, levels = ALC_KINDS))
  pc <- ggplot(cl, aes(step, pct_ivar_w, colour = weight)) + geom_line(linewidth = 0.8) + geom_point(size = 1.4) +
    geom_line(aes(y = pct_ivar_map), linetype = "22", linewidth = 0.5) +
    scale_colour_manual(values = c(map = "#4477AA", cut = "#EE6677", rich = "#228833"), name = "design") +
    labs(title = sprintf("%s: integrated latent variance as the proposed points are added", TARGET),
         subtitle = "solid = the design's own weighting (w0), dashed = unweighted (whole map); 100 % = today's model",
         x = "proposed points added (greedy order)", y = "integrated latent variance (% of today)") +
    theme_minimal(base_size = 10) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
  ggsave(fig_file("fig_alc_design_curve.png"), pc, width = 7.5, height = 4.8, dpi = 150, bg = "white")
  cat("fig_alc_design_curve.png written\n")
  if (nrow(boot_pts)) {
    bl <- transform(boot_pts, weight = factor(weight, levels = ALC_KINDS), step = factor(step))
    pb1 <- ggplot(bl, aes(step, rank, fill = weight)) + geom_boxplot(outlier.size = 0.5, linewidth = 0.3) +
      geom_hline(yintercept = 20, linetype = "22", colour = "grey40") + scale_y_log10() +
      scale_fill_manual(values = c(map = "#4477AA", cut = "#EE6677", rich = "#228833"), name = "design") +
      labs(title = sprintf("Rank of each proposed cell under %d bootstrap refits (1 = best of %d cells)", nrow(boot), nrow(gc)),
           subtitle = sprintf("%s -> covariance parameters and latent mean refitted -> criterion recomputed on the real design",
                              if (ALC_BOOT == "parametric") "y* simulated from the fitted model at the real localities (parametric bootstrap)"
                              else sprintf("random %.0f %% of the localities without replacement", 100 * ALC_SUB_FRAC)),
           x = "proposed point (greedy order)", y = "rank (log)") + theme_minimal(base_size = 9.5) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
    bpar <- rbind(data.frame(par = "sigma2", v = boot$sigma2, est = pars$sigma2), data.frame(par = "rho (km)", v = boot$rho_km, est = pars$rho),
                  data.frame(par = "tau2", v = boot$tau2, est = pars$tau2))
    pb2 <- ggplot(bpar, aes(v)) + geom_histogram(bins = 15, fill = "#88CCEE", colour = "white") +
      geom_vline(aes(xintercept = est), colour = "#CC3311", linewidth = 0.7) + facet_wrap(~ par, scales = "free_x") +
      labs(title = "Covariance parameters over the bootstrap draws (red = full-data estimate)", x = NULL, y = "draws") +
      theme_minimal(base_size = 9.5) + theme(plot.title = element_text(face = "bold"))
    ggsave(fig_file("fig_alc_design_bootstrap.png"), pb1 / pb2 + plot_layout(heights = c(2, 1)), width = 10, height = 8, dpi = 150, bg = "white")
    cat("fig_alc_design_bootstrap.png written\n")
  }
}
cat(sprintf("\n70_alc_design done in %.1f min\n", as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
