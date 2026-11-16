## 51_gauss_uacqr_map.R -- what-if: the Gauss GPBoost + cov interval with the same
## uncertainty-aware conformal calibration (UA-CQR) as the ALD models in 50.
##
##   Gauss:          [Q25, Q75] = mu -/+ 0.674 * sd          (sd incl. nugget, from the full-data fit)
##   Gauss + UA-CQR: [Q25 - t * s, Q75 + t * s]               s = posterior SD of the GP part b(s)
##
## As in the ALD map of 50: the model is fitted on all localities except the k-means calibration
## clusters (cal_split(., "kmeans"), ~25 %), t is estimated on those clusters and applied on the grid.
## t < 0 is possible (the Gauss interval over-covers) -> the bounds move inwards, most where s is large.
##
## Needs: 23_quantile_gpboost_cov.R (Gauss grid), 50_quantile_uacqr.R (ALD + UA-CQR grid),
##        gpboost_cov_config.rds (18).
## Output: quantile_gpboost_cov_gauss_uacqr_prediction_grid.csv,
##         fig11_quantile_surfaces_uacqr_gauss_gpboost_cov.png  (3 rows, shared colour scales:
##         ALD + UA-CQR | Gauss | Gauss + UA-CQR)

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
library(ggplot2); library(patchwork)

TAU_LO <- 0.25; TAU_HI <- 0.75; NOMINAL <- TAU_HI - TAU_LO
t_hat <- function(y, qlo, qhi, slo = 1, shi = 1) {            # = 50_quantile_uacqr.R
  e   <- pmax((qlo - y) / slo, (y - qhi) / shi)
  lev <- min(1, ceiling((length(y) + 1) * NOMINAL) / length(y))
  as.numeric(quantile(e, lev, type = 1))
}
coords <- function(df) as.matrix(df[, c("X_km", "Y_km")])

CFG <- load_gpb_config("gpboost_cov", list(
  params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L, min_data_in_leaf = 20L, verbose = -1L),
  nrounds = 50L, gp_cov = "matern", features = COV_FEATURES, n_pc = COV_N_PC))

## ---- data: localities with covariates, k-means calibration clusters, grid ----------------------
dc  <- add_cov_localities(model)
icc <- cal_split(dc, "kmeans")
tr  <- dc[!icc, ]; ca <- dc[icc, ]
g   <- read.csv(out_file("quantile_gp_prediction_grid.csv"))[, c("X", "Y")]
g$X_km <- g$X / COORD_SCALE; g$Y_km <- g$Y / COORD_SCALE
gc  <- add_cov_grid(g)
cat(sprintf("Gauss GPBoost + cov + UA-CQR | proper training %d, calibration %d (k-means clusters), grid %d\n",
            nrow(tr), nrow(ca), nrow(gc)))

## ---- fit on proper training (same config + fallback as 23), predict mean, total SD, latent SD ---
ctx <- gpb_feat_ctx(tr, CFG$features, CFG$n_pc)
fit <- function(cf) gpboost(data = gpb_feat(tr, ctx, CFG$features), label = tr$y_log10,
                            gp_model = make_gpb_gpm(coords(tr), cf),
                            nrounds = CFG$nrounds, params = CFG$params, verbose = 0)
bst <- if (identical(CFG$gp_cov, "matern_estimate_shape"))
         tryCatch(fit(CFG$gp_cov), error = function(e) NULL) else NULL
if (is.null(bst)) bst <- fit("matern")
pr <- function(d) {
  X  <- gpb_feat(d, ctx, CFG$features)
  pv <- predict(bst, data = X, gp_coords_pred = coords(d), predict_var = TRUE, pred_latent = FALSE)
  pl <- predict(bst, data = X, gp_coords_pred = coords(d), predict_var = TRUE, pred_latent = TRUE)
  mu <- as.numeric(pv$response_mean); sd <- sqrt(pmax(as.numeric(pv$response_var), 0))
  list(lo = mu + qnorm(TAU_LO) * sd, hi = mu + qnorm(TAU_HI) * sd,
       s = sqrt(pmax(as.numeric(pl$random_effect_cov), 1e-12)))
}
P_ca <- pr(ca); P_g <- pr(gc)
try(print(bst$get_gp_model()$get_cov_pars()), silent = TRUE)        # nugget (Error_term), GP variance, range (, shape)
try(bst$finalize(), silent = TRUE)

## ---- calibration on the k-means clusters ---------------------------------------------------------
t_ua <- t_hat(ca$y_log10, P_ca$lo, P_ca$hi, P_ca$s, P_ca$s)
cov_raw <- mean(ca$y_log10 >= P_ca$lo & ca$y_log10 <= P_ca$hi)
cov_ua  <- mean(ca$y_log10 >= P_ca$lo - t_ua * P_ca$s & ca$y_log10 <= P_ca$hi + t_ua * P_ca$s)
cat(sprintf("t = %.3f | calibration coverage: Gauss %.1f %% -> Gauss + UA-CQR %.1f %%\n",
            t_ua, 100 * cov_raw, 100 * cov_ua))
cat(sprintf("latent SD s: calibration median %.3f | grid %.3f-%.3f (median %.3f)\n",
            median(P_ca$s), min(P_g$s), max(P_g$s), median(P_g$s)))

G <- data.frame(X = g$X, Y = g$Y, raw_lo_log10 = P_g$lo, raw_hi_log10 = P_g$hi, se = P_g$s,
                ua_lo_log10 = P_g$lo - t_ua * P_g$s, ua_hi_log10 = P_g$hi + t_ua * P_g$s, t = t_ua)
G$ua_hi_log10 <- pmax(G$ua_hi_log10, G$ua_lo_log10)          # guard (only bites if t << 0)
write.csv(G, out_file("quantile_gpboost_cov_gauss_uacqr_prediction_grid.csv"), row.names = FALSE)

## ---- figure: ALD + UA-CQR | Gauss | Gauss + UA-CQR, shared scales ----------------------------------
key <- paste(G$X, G$Y)
A  <- read.csv(out_file("quantile_gpboost_cov_uacqr_prediction_grid.csv")); A <- A[match(key, paste(A$X, A$Y)), ]
S  <- read.csv(out_file("quantile_gpboost_cov_prediction_grid.csv"));       S <- S[match(key, paste(S$X, S$Y)), ]
rows <- list(list(lab = "ALD + UA-CQR",          lo = A$ua_lo_log10, hi = A$ua_hi_log10),
             list(lab = "Gauss",                 lo = S$lo_log10,    hi = S$hi_log10),
             list(lab = "Gauss + UA-CQR",        lo = G$ua_lo_log10, hi = G$ua_hi_log10))
qlim <- 10^range(unlist(lapply(rows, function(r) c(r$lo, r$hi))), na.rm = TRUE)
wlim <- range(unlist(lapply(rows, function(r) r$hi - r$lo)), na.rm = TRUE)
mt <- theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold"))
qmap <- function(v, ttl) ggplot(data.frame(X = G$X, Y = G$Y, v = 10^v), aes(X / 1000, Y / 1000, fill = v)) +
  geom_raster() + coord_equal() + labs(title = ttl, x = NULL, y = NULL) + mt +
  scale_fill_viridis_c(trans = "log10", name = tlab("Cu (ppm)"), limits = qlim)
wmap <- function(v, ttl) ggplot(data.frame(X = G$X, Y = G$Y, v = v), aes(X / 1000, Y / 1000, fill = v)) +
  geom_raster() + coord_equal() + labs(title = ttl, x = NULL, y = NULL) + mt +
  scale_fill_viridis_c(option = "magma", name = "width (log10)", limits = wlim)
pl <- lapply(rows, function(r) qmap(r$lo, paste0(r$lab, ": lower (Q25)")) |
                               qmap(r$hi, paste0(r$lab, ": upper (Q75)")) |
                               wmap(r$hi - r$lo, paste0(r$lab, ": width")))
mw <- vapply(rows, function(r) median(r$hi - r$lo, na.rm = TRUE), 0)
p <- (pl[[1]] / pl[[2]] / pl[[3]]) + plot_layout(guides = "collect") +
  plot_annotation(
    title = paste0("50 % intervals, GPBoost + terrain + ", SPEC_LABEL, ": ALD + UA-CQR vs Gauss vs Gauss + UA-CQR"),
    subtitle = sprintf("Gauss + UA-CQR: [Q25 - t*s, Q75 + t*s], s = posterior SD of the GP part, t = %.2f from k-means calibration clusters | median width %.2f / %.2f / %.2f (log10)",
                       t_ua, mw[1], mw[2], mw[3]),
    theme = theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 9, colour = "grey40")))
ggsave(fig_file("fig11_quantile_surfaces_uacqr_gauss_gpboost_cov.png"), p, width = 14, height = 13.5, dpi = 150, bg = "white")
cat("fig11_quantile_surfaces_uacqr_gauss_gpboost_cov.png written\n")
