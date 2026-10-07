## 20_spatial_cv.R -- a SECOND way to score the models: spatially buffered block CV,
## reported SIDE BY SIDE with the usual random 80/20 CV. Random CV is optimistic under
## spatial autocorrelation (held-out points sit next to training points); block CV holds
## out contiguous blocks with a buffer, so it measures prediction into UN-SAMPLED ground.
##
## To keep the comparison controlled, EVERY model is scored here with the SAME simple
## configuration under BOTH schemes (no per-fold tuning), so the honest quantity is the
## random->spatial *gap*. (The main pipeline's bars use the tuned configs; absolute numbers
## here may differ slightly.) Mean-prediction models only: GP, GP (est. shape), IDW,
## GPBoost, GP+cov, GPBoost+cov (+ the covariate ones only if 12_extract_covariates has run).
##
## Spatial-fold parameters (NB: the fitted GP range is ~0.3 km, so blocks a few x that are
## quasi-independent; the buffer removes near-duplicate pairs across block edges).
## Outputs: spatial_cv_metrics.csv (model x scheme), spatial_block_folds.csv (the folds),
##   figures/ fig_spatial_cv_rmse.png, fig_spatial_cv_mae.png (random vs spatial per model),
##            fig_spatial_cv_folds.png (one fold: blocks + buffer),
##            fig_spatial_cv_distance.png (held-out -> nearest-train distance, random vs spatial)

source("R/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/idw.R")
source("functions/covariates.R")
source("functions/spatial_folds.R")

BLOCK_KM <- 2; BUFFER_KM <- 0.5; TEST_FRAC <- 0.20; SPATIAL_REPS <- 15L
NROUNDS  <- 50L
QPARAMS  <- list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L,
                 min_data_in_leaf = 20L, verbose = -1L)
feat <- function(df) as.matrix(df[, c("X_km", "Y_km")])
make_gpm <- function(coords) GPModel(gp_coords = coords, cov_function = "matern",
                                     cov_fct_shape = MATERN_SHAPE, likelihood = "gaussian")

## ---- model registry: each returns predicted ppm at the held-out rows -------
have_cov <- file.exists(file.path(PROC_DIR, "covariates_at_localities.csv"))
mc <- if (have_cov) add_cov_localities(model) else NULL

pred_gp <- function(tr, te) {
  gp <- fit_gp(feat(tr), tr$y_log10, make_X(tr))
  10^as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = make_X(te),
                        predict_var = FALSE, predict_response = TRUE)$mu)
}
## GP with ESTIMATED Matern shape (model 08). One stable marginal-likelihood fit per
## fold -- not the unstable interleaved/tuned case -- so nu is well-identified here.
## Robust: if a holed spatial fold makes the estimate fail, fall back to fixed 3/2.
pred_gp_est <- function(tr, te) {
  gp <- tryCatch(
    fitGPModel(gp_coords = feat(tr), cov_function = "matern_estimate_shape",
               X = make_X(tr), y = tr$y_log10, likelihood = "gaussian"),
    error = function(e) fit_gp(feat(tr), tr$y_log10, make_X(tr)))
  10^as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = make_X(te),
                        predict_var = FALSE, predict_response = TRUE)$mu)
}
pred_idw <- function(tr, te) idw_predict(feat(tr), tr$cu_ppm, feat(te))$pred
pred_gpboost <- function(tr, te) {
  bst <- gpboost(data = feat(tr), label = tr$y_log10, gp_model = make_gpm(feat(tr)),
                 nrounds = NROUNDS, params = QPARAMS, verbose = 0)
  on.exit(try(bst$finalize(), silent = TRUE), add = TRUE)
  10^as.numeric(predict(bst, data = feat(te), gp_coords_pred = feat(te),
                        predict_var = FALSE, pred_latent = FALSE)$response_mean)
}
pred_gp_cov <- function(tr, te) {
  st <- cov_stats(tr)
  gp <- fit_gp(feat(tr), tr$y_log10, make_Xcov(tr, st$center, st$scale))
  10^as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = make_Xcov(te, st$center, st$scale),
                        predict_var = FALSE, predict_response = TRUE)$mu)
}
pred_gpboost_cov <- function(tr, te) {
  bst <- gpboost(data = feat_cov(tr), label = tr$y_log10, gp_model = make_gpm(feat(tr)),
                 nrounds = NROUNDS, params = QPARAMS, verbose = 0)
  on.exit(try(bst$finalize(), silent = TRUE), add = TRUE)
  10^as.numeric(predict(bst, data = feat_cov(te), gp_coords_pred = feat(te),
                        predict_var = FALSE, pred_latent = FALSE)$response_mean)
}
MODELS <- list(
  list(name = "GP",             dat = model, fn = pred_gp),
  list(name = "GP (est. shape)", dat = model, fn = pred_gp_est),
  list(name = "IDW",            dat = model, fn = pred_idw),
  list(name = "GPBoost",        dat = model, fn = pred_gpboost))
if (have_cov) MODELS <- c(MODELS, list(
  list(name = "GP + cov",      dat = mc, fn = pred_gp_cov),
  list(name = "GPBoost + cov", dat = mc, fn = pred_gpboost_cov)))

## ---- fold sources ----------------------------------------------------------
folds_random  <- splits[splits$scheme == "random", c("rep_id", "CLUSTER_ID", "role")]
folds_spatial <- make_spatial_folds(model, BLOCK_KM, BUFFER_KM, TEST_FRAC, SPATIAL_REPS, SEED)
write.csv(folds_spatial, file.path(PROC_DIR, "spatial_block_folds.csv"), row.names = FALSE)
cat(sprintf("Spatial folds: %d repeats, block %g km, buffer %g km; mean test n = %.0f, train n = %.0f\n",
            SPATIAL_REPS, BLOCK_KM, BUFFER_KM,
            mean(tapply(folds_spatial$role, folds_spatial$rep_id, function(x) sum(x == "test"))),
            mean(tapply(folds_spatial$role, folds_spatial$rep_id, function(x) sum(x == "train")))))

run_cv <- function(folds, dat, fn) {
  pa <- data.frame()
  for (r in sort(unique(folds$rep_id))) {
    fr <- folds[folds$rep_id == r, ]
    tr <- dat[dat$CLUSTER_ID %in% fr$CLUSTER_ID[fr$role == "train"], ]
    te <- dat[dat$CLUSTER_ID %in% fr$CLUSTER_ID[fr$role == "test"],  ]
    if (nrow(te) == 0 || nrow(tr) < 20) next
    pa <- rbind(pa, data.frame(observed_ppm = te$cu_ppm, predicted_ppm = fn(tr, te)))
  }
  pa
}

## ---- score every model under both schemes ----------------------------------
res <- data.frame()
for (m in MODELS) for (sc in c("random", "spatial")) {
  folds <- if (sc == "random") folds_random else folds_spatial
  pa <- run_cv(folds, m$dat, m$fn)
  mm <- metrics(pa$observed_ppm, pa$predicted_ppm)
  mae_log10 <- mean(abs(log10(pa$predicted_ppm) - log10(pa$observed_ppm)))
  res <- rbind(res, data.frame(model = m$name, scheme = sc, n = nrow(pa),
               rmse_log10 = mm$rmse_log10, mae_log10 = mae_log10, mae_ppm = mm$mae_ppm, r2 = mm$r2))
  cat(sprintf("  %-14s %-8s: RMSE(log10) = %.3f | MAE(log10) = %.3f  (n=%d)\n",
              m$name, sc, mm$rmse_log10, mae_log10, nrow(pa)))
}
write.csv(res, file.path(OUT_DIR, "spatial_cv_metrics.csv"), row.names = FALSE)

## ---- figures ---------------------------------------------------------------
## CV-scheme colours: a DISTINCT pair (teal / purple), NOT the blue/orange used in the
## diagnostics bars for the Matern shape source -- so the same two colours never carry two
## meanings across the figure suite. (The folds map keeps the conventional train=blue/test=orange.)
SC_PAL <- c(`random 80/20` = "#44AA99", `spatial block + buffer` = "#AA4499")
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  FIG <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
  base_theme <- theme_minimal(base_size = 10.5) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom",
          plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 9, colour = "#6b6b6b"))
  relabel <- function(x) factor(x, levels = c("random", "spatial"),
                                labels = c("random 80/20", "spatial block + buffer"))

  ## (1 + 2) grouped bars: RMSE and MAE, random vs spatial per model.
  ## Split by data group so a bar never mixes location-only with covariate models.
  metric_bar <- function(metric, ttl, ylab, file, models) {
    d <- res[res$model %in% models, c("model", "scheme", metric)]
    if (!nrow(d)) return(invisible())
    ord <- d$model[d$scheme == "random"][order(d[d$scheme == "random", metric])]
    d$model <- factor(d$model, levels = rev(ord)); d$scheme <- relabel(d$scheme)
    p <- ggplot(d, aes(model, .data[[metric]], fill = scheme)) +
      geom_col(position = position_dodge(width = .72), width = .66) +
      geom_text(aes(label = sprintf("%.3f", .data[[metric]])),
                position = position_dodge(width = .72), hjust = -0.12, size = 2.8, colour = "#222222") +
      scale_fill_manual(values = SC_PAL, name = NULL) +
      coord_flip(clip = "off") + ylim(0, max(d[[metric]]) * 1.14) +
      labs(title = ttl,
           subtitle = sprintf("block %g km, buffer %g km, %d repeats; higher under spatial CV = optimism of random CV",
                              BLOCK_KM, BUFFER_KM, SPATIAL_REPS),
           x = NULL, y = ylab) +
      base_theme + theme(panel.grid.major.y = element_blank())
    ggsave(file.path(FIG, file), p, width = 8.5, height = 4.8, dpi = 150)
    cat(file, "written\n")
  }
  LOC_M <- c("GP", "GP (est. shape)", "IDW", "GPBoost")   # coordinates only
  COV_M <- c("GP + cov", "GPBoost + cov")                 # terrain + Sentinel
  metric_bar("rmse_log10", "Random vs. spatial-block CV (RMSE) -- location-only models",
             "Pooled RMSE (log10, lower is better)", "fig_spatial_cv_rmse_loconly.png", LOC_M)
  metric_bar("mae_log10",  "Random vs. spatial-block CV (MAE) -- location-only models",
             "Pooled MAE (log10, lower is better)",  "fig_spatial_cv_mae_loconly.png",  LOC_M)
  if (any(COV_M %in% res$model)) {
    metric_bar("rmse_log10", "Random vs. spatial-block CV (RMSE) -- covariate models",
               "Pooled RMSE (log10, lower is better)", "fig_spatial_cv_rmse_cov.png", COV_M)
    metric_bar("mae_log10",  "Random vs. spatial-block CV (MAE) -- covariate models",
               "Pooled MAE (log10, lower is better)",  "fig_spatial_cv_mae_cov.png",  COV_M)
  }

  ## (3) map of one spatial fold -- shows the blocks and the buffer
  r0 <- folds_spatial[folds_spatial$rep_id == 0, ]
  d0 <- model[, c("CLUSTER_ID", "X_km", "Y_km")]
  d0$role <- "buffer (dropped)"
  d0$role[d0$CLUSTER_ID %in% r0$CLUSTER_ID[r0$role == "train"]] <- "train"
  d0$role[d0$CLUSTER_ID %in% r0$CLUSTER_ID[r0$role == "test"]]  <- "test"
  d0$role <- factor(d0$role, levels = c("train", "buffer (dropped)", "test"))
  pm <- ggplot(d0, aes(X_km, Y_km, colour = role)) +
    geom_vline(xintercept = seq(floor(min(d0$X_km) / BLOCK_KM) * BLOCK_KM,
                                max(d0$X_km), by = BLOCK_KM), colour = "grey88", linewidth = .3) +
    geom_hline(yintercept = seq(floor(min(d0$Y_km) / BLOCK_KM) * BLOCK_KM,
                                max(d0$Y_km), by = BLOCK_KM), colour = "grey88", linewidth = .3) +
    geom_point(size = .8) + coord_equal() +
    scale_colour_manual(values = c("train" = "#0072B2", "buffer (dropped)" = "grey70",
                                   "test" = "#E69F00"), name = NULL) +
    labs(title = "One spatial-block fold (repeat 0)",
         subtitle = sprintf("test = whole %g km blocks; grey = training points dropped within %g km of test",
                            BLOCK_KM, BUFFER_KM),
         x = "Easting (km)", y = "Northing (km)") + base_theme
  ggsave(file.path(FIG, "fig_spatial_cv_folds.png"), pm, width = 7, height = 6, dpi = 150)
  cat("fig_spatial_cv_folds.png written\n")

  ## (4) distance from each held-out point to its nearest TRAINING point, by scheme
  ##     -- this is WHY spatial CV is harder: test points sit farther from training.
  ntd <- function(folds) {
    v <- c()
    for (r in unique(folds$rep_id)) {
      f  <- folds[folds$rep_id == r, ]
      tr <- as.matrix(model[model$CLUSTER_ID %in% f$CLUSTER_ID[f$role == "train"], c("X_km", "Y_km")])
      te <- as.matrix(model[model$CLUSTER_ID %in% f$CLUSTER_ID[f$role == "test"],  c("X_km", "Y_km")])
      if (nrow(tr) && nrow(te)) v <- c(v, FNN::knnx.dist(tr, te, k = 1)[, 1])
    }
    v * 1000
  }
  dd <- rbind(data.frame(scheme = relabel("random"),  dist_m = ntd(folds_random)),
              data.frame(scheme = relabel("spatial"), dist_m = ntd(folds_spatial)))
  med <- tapply(dd$dist_m, dd$scheme, median)
  pd <- ggplot(dd, aes(dist_m, fill = scheme, colour = scheme)) +
    geom_density(alpha = .35, linewidth = .5) +
    scale_fill_manual(values = SC_PAL, name = NULL) + scale_colour_manual(values = SC_PAL, name = NULL) +
    labs(title = "Distance from held-out points to the nearest training point",
         subtitle = sprintf("median: random %.0f m vs spatial %.0f m -- spatial CV truly extrapolates",
                            med[1], med[2]),
         x = "Distance to nearest training locality (m)", y = "density") + base_theme
  ggsave(file.path(FIG, "fig_spatial_cv_distance.png"), pd, width = 8, height = 4.6, dpi = 150)
  cat("fig_spatial_cv_distance.png written\n")
}

cat("\n== random vs spatial CV (pooled, log10) ==\n")
w <- reshape(res[, c("model", "scheme", "rmse_log10", "mae_log10")],
             idvar = "model", timevar = "scheme", direction = "wide")
print(w, row.names = FALSE)
