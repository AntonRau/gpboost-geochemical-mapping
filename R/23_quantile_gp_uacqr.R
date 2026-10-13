## 23_quantile_gp_uacqr.R -- uncertainty-aware conformal intervals for the ALD quantile GP.
##
## Why: the raw ALD interval [q25(x), q75(x)] is built from the two predicted quartiles only. Far
## from data both fall back to their intercepts and ignore the GP's uncertainty, so the interval
## shrinks instead of widening (spatial CV: 47 % -> 30 % coverage). Nava & Sigrist (2026, Sec. 2.5,
## App. E) build intervals with the uncertainty-aware CQR of Rossellini et al. (2024):
##
##   C(x) = [ q25(x) - t * s25(x),  q75(x) + t * s75(x) ]
##
## s(x) = posterior SD of the latent quantile at x (large far from data), t = one constant chosen on a
## calibration set so that the interval reaches its nominal 50 % coverage there. For comparison also
## standard CQR (s = 1, constant widening) and the raw ALD interval.
##
## Split-conformal inside every outer fold, so the outer test points never touch the calibration:
##   outer training rows -> proper training (fit the two ALD GPs) + calibration (choose t)
##   random outer folds : calibration = random CAL_FRAC of the training rows
##   spatial outer folds: calibration = whole CAL_BLOCK_KM blocks (~CAL_FRAC of the rows), so t is
##                        learned on extrapolation, like the outer test blocks
## Same outer folds as 09/15 (first 10 random) and 20 (15 spatial-block repeats); likelihood = QR_LIK.
##
## Evaluation: same outer folds, pooled metrics and log10 scale as 09 / 15 / 20. The ALD GPs are fitted
## on the proper-training part only (75 % of each outer training set), so the "raw ALD" row here differs
## slightly from 09 / 20 -- compare the three methods within this script.
##
## Map (MAKE_MAP): the two ALD GPs fitted on all localities except spatial calibration blocks, t from
## those blocks, predicted on the grid of 09 -> fig11_quantile_surfaces_uacqr.png (ALD + uncertainty-
## aware CQR / Gauss, 2 x 3, shared colour scales). The raw ALD bounds stay in the grid CSV.
## RUN_CV = FALSE skips the cross-validation and only redraws the map (set it before source()).
##
## Outputs: quantile_gp_uacqr_heldout_predictions.csv (one row per model x scheme x method x point)
##          quantile_gp_uacqr_metrics.csv             (pinball, P(y<=lo), P(y<=hi), coverage, width, crossing)
##          quantile_gp_uacqr_prediction_grid.csv     (map: raw + adjusted bounds, latent SDs, t)

source("R/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")

TAU_LO <- 0.25; TAU_HI <- 0.75; NOMINAL <- TAU_HI - TAU_LO
Q_RANDOM_REPS <- 10L          # = 09 / 15 / 20 (quantile models use the first 10 random folds)
CAL_FRAC      <- 0.25         # share of the outer training rows used for calibration
CAL_BLOCK_KM  <- 2            # calibration blocks for spatial outer folds (= BLOCK_KM of 20)
INCLUDE_COV   <- TRUE         # also the quantile GP + terrain + Sentinel (= 15)
MAKE_MAP      <- TRUE         # grid surfaces + fig11_quantile_surfaces_uacqr.png (location-only model)
if (!exists("RUN_CV")) RUN_CV <- TRUE   # FALSE: skip the CV (uses the existing CSVs) and only redraw the map
if (!exists("QR_LIK")) QR_LIK <- "quantile_regression_tkc"
cat(sprintf("UA-CQR for the ALD quantile GP | likelihood = %s | calibration share %.0f %%\n",
            QR_LIK, 100 * CAL_FRAC))

feat <- function(df) as.matrix(df[, c("X_km", "Y_km")])
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

## ---- data + design matrices (intercept as in 09, standardised covariates as in 15) ------------
dat_loc <- model
dat_cov <- if (INCLUDE_COV) add_cov_localities(model) else NULL
X_int <- function(tr, te_list) c(list(tr = make_X(tr)), lapply(te_list, make_X))
X_cov <- function(tr, te_list) { st <- cov_stats(tr)
  c(list(tr = make_Xcov(tr, st$center, st$scale)), lapply(te_list, function(d) make_Xcov(d, st$center, st$scale))) }
MODELS <- list(list(name = "Quantile GP (ALD)",       grp = "loc", dat = dat_loc, Xf = X_int))
if (INCLUDE_COV)
  MODELS[[2]] <- list(name = "Quantile GP + cov (ALD)", grp = "cov", dat = dat_cov, Xf = X_cov)

## ---- outer folds -----------------------------------------------------------------------------
rs <- splits[splits$scheme == "random", ]
f_sp <- file.path(PROC_DIR, "spatial_block_folds.csv")
if (!file.exists(f_sp)) stop("run 20_spatial_cv.R once first: ", f_sp, " missing")
sp <- read.csv(f_sp)
OUTER <- c(
  lapply(head(sort(unique(rs$rep_id)), Q_RANDOM_REPS), function(r) list(scheme = "random", rep = r,
         train = rs$CLUSTER_ID[rs$rep_id == r & rs$role == "train"],
         test  = rs$CLUSTER_ID[rs$rep_id == r & rs$role == "test"])),
  lapply(sort(unique(sp$rep_id)), function(r) list(scheme = "spatial", rep = r,
         train = sp$CLUSTER_ID[sp$rep_id == r & sp$role == "train"],
         test  = sp$CLUSTER_ID[sp$rep_id == r & sp$role == "test"])))

## calibration split of the outer training rows (reproducible per fold)
cal_split <- function(tr, scheme, rep) {
  set.seed(SEED + 1000L * (scheme == "spatial") + rep)
  if (scheme == "random") return(sample(nrow(tr)) <= round(CAL_FRAC * nrow(tr)))
  blk <- paste(floor(tr$X_km / CAL_BLOCK_KM), floor(tr$Y_km / CAL_BLOCK_KM))
  ub  <- sample(unique(blk)); n_blk <- table(blk)[ub]
  take <- ub[seq_len(which(cumsum(n_blk) >= CAL_FRAC * nrow(tr))[1])]   # whole blocks up to ~CAL_FRAC
  blk %in% take
}

## ---- conformal adjustment t from calibration points (Romano et al. 2019; Rossellini et al. 2024) ---
## score = how far y lies outside [lo, hi], in units of s (UA-CQR) or absolute (CQR); t = the
## finite-sample (1 - alpha) quantile of the scores, here alpha = 0.5 (nominal 50 % interval)
t_hat <- function(y, qlo, qhi, slo = 1, shi = 1) {
  e   <- pmax((qlo - y) / slo, (y - qhi) / shi)
  lev <- min(1, ceiling((length(y) + 1) * NOMINAL) / length(y))
  as.numeric(quantile(e, lev, type = 1))
}

## ---- one fold: fit the two ALD GPs on the proper training rows, predict cal + test ---------
fit_pred <- function(m, fo) {
  tr_all <- m$dat[m$dat$CLUSTER_ID %in% fo$train, ]
  te     <- m$dat[m$dat$CLUSTER_ID %in% fo$test, ]
  ic     <- cal_split(tr_all, fo$scheme, fo$rep)
  tr <- tr_all[!ic, ]; ca <- tr_all[ic, ]
  xs <- m$Xf(tr, list(ca = ca, te = te))
  pq <- lapply(c(lo = TAU_LO, hi = TAU_HI), function(tau) {
    gp <- fitGPModel(gp_coords = feat(tr), cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
                     X = xs$tr, y = tr$y_log10, likelihood = QR_LIK,
                     likelihood_additional_param = tau)
    pr <- function(d, X) { p <- predict(gp, gp_coords_pred = feat(d), X_pred = X,
                                        predict_var = TRUE, predict_response = FALSE)
      list(q = as.numeric(p$mu), s = sqrt(pmax(as.numeric(p$var), 1e-12))) }
    list(ca = pr(ca, xs$ca), te = pr(te, xs$te))
  })
  yc <- ca$y_log10; n_c <- length(yc)
  t_cqr <- t_hat(yc, pq$lo$ca$q, pq$hi$ca$q)
  t_ua  <- t_hat(yc, pq$lo$ca$q, pq$hi$ca$q, pq$lo$ca$s, pq$hi$ca$s)
  qlo <- pq$lo$te$q; qhi <- pq$hi$te$q; slo <- pq$lo$te$s; shi <- pq$hi$te$s
  base <- data.frame(model = m$name, grp = m$grp, scheme = fo$scheme, rep = fo$rep,
                     CLUSTER_ID = te$CLUSTER_ID, y = te$y_log10, se_lo = slo, se_hi = shi,
                     n_cal = n_c)
  rbind(cbind(base, method = "raw ALD",        t = 0,     lo = qlo,               hi = qhi),
        cbind(base, method = "CQR",            t = t_cqr, lo = qlo - t_cqr,       hi = qhi + t_cqr),
        cbind(base, method = "uncertainty-aware CQR", t = t_ua, lo = qlo - t_ua * slo, hi = qhi + t_ua * shi))
}

## ---- run all folds ------------------------------------------------------------------------
t0 <- Sys.time()
if (RUN_CV) {
res <- list()
for (m in MODELS) for (fo in OUTER) {
  res[[length(res) + 1]] <- fit_pred(m, fo)
  cat(sprintf("  %-24s %-7s rep %2d done (%.1f min)\n", m$name, fo$scheme, as.integer(fo$rep),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
P <- do.call(rbind, res)
write.csv(P, file.path(OUT_DIR, "quantile_gp_uacqr_heldout_predictions.csv"), row.names = FALSE)

## ---- metrics (pooled over all held-out points of a model x scheme x method) ------------------
M <- do.call(rbind, lapply(split(P, list(P$model, P$scheme, P$method), drop = TRUE), function(d)
  data.frame(model = d$model[1], grp = d$grp[1], scheme = d$scheme[1], method = d$method[1],
             n = nrow(d), folds = length(unique(d$rep)),
             pinball_q25 = pinball(d$y, d$lo, TAU_LO), pinball_q75 = pinball(d$y, d$hi, TAU_HI),
             pinball_mean = (pinball(d$y, d$lo, TAU_LO) + pinball(d$y, d$hi, TAU_HI)) / 2,
             p_below_q25 = mean(d$y <= d$lo), p_below_q75 = mean(d$y <= d$hi),
             coverage_50 = mean(d$y >= d$lo & d$y <= d$hi),
             width_median = median(d$hi - d$lo), crossing = mean(d$lo > d$hi),
             t_median = median(tapply(d$t, d$rep, `[`, 1)))))
M$method <- factor(M$method, levels = c("raw ALD", "CQR", "uncertainty-aware CQR"))
M <- M[order(M$grp, M$scheme, M$method), ]; rownames(M) <- NULL
write.csv(M, file.path(OUT_DIR, "quantile_gp_uacqr_metrics.csv"), row.names = FALSE)
cat("\n== ALD quantile GP: raw interval vs CQR vs uncertainty-aware CQR (nominal coverage 50 %) ==\n")
print(within(M[, c("model", "scheme", "method", "pinball_mean", "p_below_q25", "p_below_q75",
                   "coverage_50", "width_median", "crossing", "t_median")],
             { pinball_mean <- round(pinball_mean, 3); p_below_q25 <- round(p_below_q25, 3)
               p_below_q75 <- round(p_below_q75, 3); coverage_50 <- round(coverage_50, 3)
               width_median <- round(width_median, 2); crossing <- round(crossing, 3)
               t_median <- round(t_median, 2) }), row.names = FALSE)
} else cat("RUN_CV = FALSE: CV skipped, existing quantile_gp_uacqr_*.csv kept\n")

## ---- map: ALD + uncertainty-aware CQR vs Gauss on the grid of 09 ------------------------------
## With RUN_CV = FALSE and an existing quantile_gp_uacqr_prediction_grid.csv only the figure is redrawn.
if (MAKE_MAP) {
  fg <- file.path(OUT_DIR, "quantile_gp_prediction_grid.csv")
  fs <- file.path(OUT_DIR, "quantile_gp_gauss_prediction_grid.csv")
  if (!file.exists(fg) || !file.exists(fs)) stop("run 09_quantile_gp.R first (grid files missing)")
  library(ggplot2); library(patchwork)
  fu <- file.path(OUT_DIR, "quantile_gp_uacqr_prediction_grid.csv")
  if (!RUN_CV && file.exists(fu)) {
    G <- read.csv(fu); t_map <- G$t[1]; cat("map redrawn from", basename(fu), "\n")
  } else {
  g <- read.csv(fg)[, c("X", "Y")]; g$X_km <- g$X / COORD_SCALE; g$Y_km <- g$Y / COORD_SCALE
  ic <- cal_split(dat_loc, "spatial", 999L)               # calibration = whole 2 km blocks (~25 %)
  tr <- dat_loc[!ic, ]; ca <- dat_loc[ic, ]
  pr <- function(gp, d) { p <- predict(gp, gp_coords_pred = feat(d), X_pred = make_X(d),
                                       predict_var = TRUE, predict_response = FALSE)
    list(q = as.numeric(p$mu), s = sqrt(pmax(as.numeric(p$var), 1e-12))) }
  fits <- lapply(c(lo = TAU_LO, hi = TAU_HI), function(tau)
    fitGPModel(gp_coords = feat(tr), cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
               X = make_X(tr), y = tr$y_log10, likelihood = QR_LIK, likelihood_additional_param = tau))
  pc <- lapply(fits, pr, d = ca); pg <- lapply(fits, pr, d = g)
  t_map <- t_hat(ca$y_log10, pc$lo$q, pc$hi$q, pc$lo$s, pc$hi$s)
  G <- data.frame(X = g$X, Y = g$Y,
                  raw_lo_log10 = pg$lo$q, raw_hi_log10 = pg$hi$q, se_lo = pg$lo$s, se_hi = pg$hi$s,
                  ua_lo_log10 = pg$lo$q - t_map * pg$lo$s, ua_hi_log10 = pg$hi$q + t_map * pg$hi$s, t = t_map)
  write.csv(G, fu, row.names = FALSE)
  }
  gs <- read.csv(fs)
  rows <- list(list(lab = "ALD + UA-CQR", lo = G$ua_lo_log10, hi = G$ua_hi_log10),
               list(lab = "Gauss", lo = gs$lo_log10, hi = gs$hi_log10))
  gx <- list(G, gs)
  qlim <- 10^range(unlist(lapply(rows, function(r) c(r$lo, r$hi))), na.rm = TRUE)
  wlim <- range(unlist(lapply(rows, function(r) r$hi - r$lo)), na.rm = TRUE)
  mt <- theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold"))
  qmap <- function(d, v, ttl) ggplot(cbind(d[, c("X", "Y")], v = 10^v), aes(X / 1000, Y / 1000, fill = v)) +
    geom_raster() + coord_equal() + labs(title = ttl, x = NULL, y = NULL) + mt +
    scale_fill_viridis_c(trans = "log10", name = "Cu (ppm)", limits = qlim)
  wmap <- function(d, v, ttl) ggplot(cbind(d[, c("X", "Y")], v = v), aes(X / 1000, Y / 1000, fill = v)) +
    geom_raster() + coord_equal() + labs(title = ttl, x = NULL, y = NULL) + mt +
    scale_fill_viridis_c(option = "magma", name = "width (log10)", limits = wlim)
  pl <- lapply(seq_along(rows), function(i) { r <- rows[[i]]; d <- gx[[i]]
    qmap(d, r$lo, paste0(r$lab, ": lower (Q25)")) | qmap(d, r$hi, paste0(r$lab, ": upper (Q75)")) |
      wmap(d, r$hi - r$lo, paste0(r$lab, ": width")) })
  p <- (pl[[1]] / pl[[2]]) + plot_layout(guides = "collect") +
    plot_annotation(title = "50 % intervals, location-only: ALD + uncertainty-aware CQR vs Gauss",
      subtitle = sprintf("UA-CQR: [Q25 - t*s25, Q75 + t*s75], t = %.2f from spatial calibration blocks; median width UA-CQR %.2f | Gauss %.2f (log10)",
                         t_map, median(G$ua_hi_log10 - G$ua_lo_log10), median(gs$hi_log10 - gs$lo_log10)),
      theme = theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 9, colour = "grey40")))
  ggsave(fig_file("fig11_quantile_surfaces_uacqr.png"), p, width = 14, height = 9.2, dpi = 150, bg = "white")
  cat(sprintf("fig11_quantile_surfaces_uacqr.png written (t = %.2f)\n", t_map))
}
cat(sprintf("\nDone in %.1f min -> %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), OUT_DIR))
