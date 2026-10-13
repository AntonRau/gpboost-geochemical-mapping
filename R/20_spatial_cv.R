## 20_spatial_cv.R -- a SECOND way to score the models: spatially buffered block CV,
## reported SIDE BY SIDE with the usual random 80/20 CV. Random CV is optimistic under
## spatial autocorrelation (held-out points sit next to training points); block CV holds
## out contiguous blocks with a buffer, so it measures prediction into UN-SAMPLED ground.
##
## Every model is fitted here EXACTLY as in the main pipeline, so the "random 80/20" bars
## reproduce the main RMSE bars (checked at the end against the main held-out CSVs):
##   GP / GP (est. shape) / IDW / GP + cov : same fit code as 04 / 08 / 07 / 13 (no tuning).
##   GPBoost / GPBoost + cov / boosted element models: NESTED CV (functions/tuning.R). In every
##     outer fold the booster is tuned on that fold's TRAINING rows only; for spatial folds the
##     inner tuning folds are 2 km blocks as well. The GP covariance type and (for + cov) the
##     FEATURES set come from the configs 10 / 14 / 22 saved; their hyperparameters are not used.
##     Random-scheme fold configs are shared with 10 / 14 / 22 (output/nested_tuning/), so the
##     random bars reproduce the main pipeline.
## Mean-prediction models (+ the covariate ones if 12 has run, + the co-located-elements models
## of 22 if 22 has run: GP + elements, boosting without GP, GPBoost + elements; and their quantile
## versions in the quantile section). For the elements the features are KNOWN at the held-out
## (sampled) points, so spatial CV there means "far from other samples", not "unsampled ground".
##
## Buffer: by default (BUFFER_KM = "auto") the EFFECTIVE range of the fitted location-only GP
## (distance where the latent Matern correlation drops to 0.05) -- a fixed 0.5 km sat INSIDE
## the correlation range, so test and train were not actually decorrelated.
## Outputs: spatial_cv_metrics.csv (model x scheme), spatial_block_folds.csv (the folds),
##   figures/ fig_spatial_cv_{rmse,mae}_{loconly,cov}.png (random vs spatial per model),
##            fig_spatial_cv_folds.png (one fold: blocks + buffer),
##            fig_spatial_cv_distance.png (held-out -> nearest-train distance, random vs spatial)

source("R/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/idw.R")
source("functions/covariates.R")
source("functions/spatial_folds.R")
source("functions/elements.R")
source("functions/tuning.R")

BLOCK_KM <- 2; BUFFER_KM <- "auto"; TEST_FRAC <- 0.20; SPATIAL_REPS <- 15L
EFF_LEVEL <- 0.05                      # "auto" buffer: latent correlation level
IDW_K <- 12L; IDW_POWER <- 2           # = 07_idw.R (demo policy)
feat <- function(df) as.matrix(df[, c("X_km", "Y_km")])

## ---- buffer from the fitted GP range ---------------------------------------
if (identical(BUFFER_KM, "auto")) {
  BUFFER_KM <- tryCatch({
    cp  <- fit_gp(feat(model), model$y_log10, make_X(model))$get_cov_pars()
    if (is.matrix(cp)) cp <- cp[1, ]
    rho <- as.numeric(cp[grepl("range", names(cp), ignore.case = TRUE)][1])
    er  <- matern_eff_range(rho, MATERN_SHAPE, EFF_LEVEL)
    cat(sprintf("GP range rho = %.3f km (nu = %.1f) -> effective range (corr %.2f) = %.2f km\n",
                rho, MATERN_SHAPE, EFF_LEVEL, er))
    round(er, 2)
  }, error = function(e) { message("auto buffer failed (", conditionMessage(e), ") -> 0.5 km"); 0.5 })
}
if (BLOCK_KM < BUFFER_KM) message("NB: block (", BLOCK_KM, " km) smaller than buffer (", BUFFER_KM, " km)")

## ---- GPBoost configs of 10 / 14: GP covariance type + FEATURES (hyperparameters: nested) ----
FALLBACK <- list(params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L,
                               min_data_in_leaf = 20L, verbose = -1L),
                 nrounds = 50L, gp_cov = "matern", features = "pca", n_pc = 3L)
CFG_GPB     <- load_gpb_config("gpboost",     FALLBACK)
CFG_GPB_COV <- load_gpb_config("gpboost_cov", FALLBACK)
for (nm in c("CFG_GPB", "CFG_GPB_COV")) { cf <- get(nm)
  cat(sprintf("%-11s: nrounds=%d, gp_cov=%s%s | %s\n", nm, cf$nrounds, cf$gp_cov,
      if (nm == "CFG_GPB_COV") sprintf(", features=%s (n_pc=%d)", cf$features, cf$n_pc) else "",
      paste(sprintf("%s=%s", names(cf$params), unlist(cf$params)), collapse = ", "))) }

## ---- model registry: each returns predicted ppm at the held-out rows -------
have_cov <- file.exists(file.path(PROC_DIR, "covariates_at_localities.csv"))
mc <- if (have_cov) add_cov_localities(model) else NULL
## co-located elements (22): only once 22 has run -- its tuned configs are re-used here
have_el <- file.exists(RAW_CSV) &&
  all(file.exists(file.path(OUT_DIR, c("gpboost_elements_config.rds", "boost_elements_config.rds"))))
if (have_el) {
  EL <- elements_data(model); mel <- EL$me
  CFG_GPB_EL <- load_gpb_config("gpboost_elements", FALLBACK)
  CFG_BST_EL <- load_gpb_config("boost_elements",   FALLBACK)
  have_krig  <- RUN_KRIG && file.exists(file.path(OUT_DIR, "krig_elements_config.rds"))   # 00_setup.R
  if (have_krig) CFG_KRG_EL <- load_gpb_config("krig_elements", FALLBACK)
  cat(sprintf("Elements models: %d elements | GPBoost nrounds=%d | boosting nrounds=%d\n",
              length(EL$ELEM), CFG_GPB_EL$nrounds, CFG_BST_EL$nrounds))
} else message("22_gpboost_elements has not run (no *_elements_config.rds) -> elements models skipped")
N_FALLBACK <- c(gp_est = 0L, gpboost = 0L)          # folds where nu-estimation had to fall back

## ---- nested tuning: the current outer fold (set by run_cv / run_cv_q) ------
CUR <- list(scheme = "random", rep = 0L)
fold_cfg <- function(name, tr, tune_fun) nested_cfg(name, CUR$scheme, CUR$rep, tr$CLUSTER_ID, tune_fun)
ifolds   <- function(tr) inner_folds(tr, CUR$scheme)       # inner spatial blocks for spatial folds
cfg_gpb <- function(tr) { cf <- fold_cfg("gpboost", tr, function()
    tune_gpb(feat(tr), tr$y_log10, gp_coords = feat(tr), gp_cov = CFG_GPB$gp_cov, folds = ifolds(tr)))
  cf$gp_cov <- CFG_GPB$gp_cov; cf }
cfg_gpb_cov <- function(tr, ctx) { cf <- fold_cfg("gpboost_cov", tr, function()
    tune_gpb(gpb_feat(tr, ctx, CFG_GPB_COV$features), tr$y_log10, gp_coords = feat(tr),
             gp_cov = CFG_GPB_COV$gp_cov, folds = ifolds(tr)))
  cf$gp_cov <- CFG_GPB_COV$gp_cov; cf }
cfg_gpb_el <- function(tr) { cf <- fold_cfg("gpboost_elements", tr, function()
    tune_gpb(EL$ftree(tr), tr$y_log10, gp_coords = feat(tr), gp_cov = CFG_GPB_EL$gp_cov, folds = ifolds(tr)))
  cf$gp_cov <- CFG_GPB_EL$gp_cov; cf }
cfg_bst_el <- function(tr) { cf <- fold_cfg("boost_elements", tr, function()
    tune_gpb(EL$ftree(tr), tr$y_log10, folds = ifolds(tr)))
  cf$params$objective <- "regression"; cf }

pred_gp <- function(tr, te) {                                           # = 04
  gp <- fit_gp(feat(tr), tr$y_log10, make_X(tr))
  10^as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = make_X(te),
                        predict_var = FALSE, predict_response = TRUE)$mu)
}
pred_gp_est <- function(tr, te) {                                       # = 08
  gp <- tryCatch(
    fitGPModel(gp_coords = feat(tr), cov_function = "matern_estimate_shape",
               X = make_X(tr), y = tr$y_log10, likelihood = "gaussian"),
    error = function(e) { N_FALLBACK[["gp_est"]] <<- N_FALLBACK[["gp_est"]] + 1L
                          fit_gp(feat(tr), tr$y_log10, make_X(tr)) })
  mu <- as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = make_X(te),
                           predict_var = FALSE, predict_response = TRUE)$mu)
  if (!all(is.finite(mu))) {                                            # silent failure -> 3/2
    N_FALLBACK[["gp_est"]] <<- N_FALLBACK[["gp_est"]] + 1L
    gp <- fit_gp(feat(tr), tr$y_log10, make_X(tr))
    mu <- as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = make_X(te),
                             predict_var = FALSE, predict_response = TRUE)$mu)
  }
  10^mu
}
pred_idw <- function(tr, te)                                            # = 07 (scale-free weights)
  idw_predict(feat(tr), tr$cu_ppm, feat(te), k = IDW_K, power = IDW_POWER, log_space = TRUE)$pred

## GPBoost with the saved config. If nu-estimation breaks on a holed (spatial) fold -- an
## error OR non-finite predictions, which matern_estimate_shape can return silently -- refit
## that fold with fixed nu = 3/2 and count it.
gpb_predict <- function(Xtr, ytr, cotr, Xte, cote, cfg) {
  run <- function(gp_cov) {
    bst <- gpboost(data = Xtr, label = ytr, gp_model = make_gpb_gpm(cotr, gp_cov),
                   nrounds = cfg$nrounds, params = cfg$params, verbose = 0)
    on.exit(try(bst$finalize(), silent = TRUE), add = TRUE)
    as.numeric(predict(bst, data = Xte, gp_coords_pred = cote,
                       predict_var = FALSE, pred_latent = FALSE)$response_mean)
  }
  if (!identical(cfg$gp_cov, "matern_estimate_shape")) return(10^run("matern"))
  mu <- tryCatch(run(cfg$gp_cov), error = function(e) NA_real_)
  if (!all(is.finite(mu))) { N_FALLBACK[["gpboost"]] <<- N_FALLBACK[["gpboost"]] + 1L; mu <- run("matern") }
  10^mu
}
pred_gpboost <- function(tr, te)                                        # = 10 (nested)
  gpb_predict(feat(tr), tr$y_log10, feat(tr), feat(te), feat(te), cfg_gpb(tr))
pred_gp_cov <- function(tr, te) {                                       # = 13
  st <- cov_stats(tr)
  gp <- fit_gp(feat(tr), tr$y_log10, make_Xcov(tr, st$center, st$scale))
  10^as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = make_Xcov(te, st$center, st$scale),
                        predict_var = FALSE, predict_response = TRUE)$mu)
}
pred_gpboost_cov <- function(tr, te) {                                  # = 14 (same FEATURES)
  ctx <- gpb_feat_ctx(tr, CFG_GPB_COV$features, CFG_GPB_COV$n_pc)        # PCA on the training fold
  gpb_predict(gpb_feat(tr, ctx, CFG_GPB_COV$features), tr$y_log10, feat(tr),
              gpb_feat(te, ctx, CFG_GPB_COV$features), feat(te), cfg_gpb_cov(tr, ctx))
}
## co-located elements (= 22). NB the elements are KNOWN at the held-out points (they are
## sampled localities) -- spatial CV here tests prediction AWAY FROM OTHER SAMPLES, not mapping.
pred_gplin_el <- function(tr, te) { st <- EL$lin_stats(tr)
  gp <- fit_gp(feat(tr), tr$y_log10, EL$Xlin(tr, st))
  10^as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = EL$Xlin(te, st),
                        predict_var = FALSE, predict_response = TRUE)$mu) }
## cfg: the OUTER fold's nested config (passed explicitly for the inner conformal refits)
pred_boost_el <- function(tr, te, cfg = cfg_bst_el(tr)) {
  b <- gpboost(data = EL$ftree(tr), label = tr$y_log10, nrounds = cfg$nrounds,
               params = cfg$params, verbose = 0)
  on.exit(try(b$finalize(), silent = TRUE), add = TRUE)
  10^pred_vec(predict(b, data = EL$ftree(te))) }
pred_gpboost_el <- function(tr, te, cfg = cfg_gpb_el(tr))
  gpb_predict(EL$ftree(tr), tr$y_log10, feat(tr), EL$ftree(te), feat(te), cfg)
## + kriged neighbour Cu feature (RUN_KRIG, off; full-data config, NOT nested). LOO on the training fold, kriged from training Cu at the test
## points). Under spatial CV the test points are far from training Cu -> the feature flattens to
## the mean, so this shows how much of the gain is "neighbour Cu" vs the elements themselves.
pred_krig_el <- function(tr, te) {
  kf <- krige_feature(tr, te)
  b  <- gpboost(data = cbind(EL$ftree(tr), krig_cu = kf$tr), label = tr$y_log10,
                nrounds = CFG_KRG_EL$nrounds, params = CFG_KRG_EL$params, verbose = 0)
  on.exit(try(b$finalize(), silent = TRUE), add = TRUE)
  10^pred_vec(predict(b, data = cbind(EL$ftree(te), krig_cu = kf$te))) }
## main-pipeline held-out predictions, for the consistency check at the end
MODELS <- list(
  list(name = "GP",              dat = model, fn = pred_gp,      main = "gp_random_heldout_predictions.csv"),
  list(name = "GP (est. shape)", dat = model, fn = pred_gp_est,  main = "gp_maternshape_heldout_predictions.csv"),
  list(name = "IDW",             dat = model, fn = pred_idw,     main = "idw_random_heldout_predictions.csv"),
  list(name = "GPBoost",         dat = model, fn = pred_gpboost, main = "gpboost_heldout_predictions.csv"))
if (have_cov) MODELS <- c(MODELS, list(
  list(name = "GP + cov",      dat = mc, fn = pred_gp_cov,      main = "gp_cov_heldout_predictions.csv"),
  list(name = "GPBoost + cov", dat = mc, fn = pred_gpboost_cov, main = "gpboost_cov_heldout_predictions.csv")))
if (have_el) MODELS <- c(MODELS, list(
  list(name = "GP + elements (linear)",      dat = mel, fn = pred_gplin_el,   main = "elements_gplin_heldout_predictions.csv"),
  list(name = "Boosting + elements (no GP)", dat = mel, fn = pred_boost_el,   main = "elements_boost_heldout_predictions.csv"),
  list(name = "GPBoost + elements",          dat = mel, fn = pred_gpboost_el, main = "elements_gpboost_heldout_predictions.csv")))
if (have_el && have_krig) MODELS <- c(MODELS, list(
  list(name = "Boosting + elements + kriged Cu", dat = mel, fn = pred_krig_el, main = "elements_krig_heldout_predictions.csv")))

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
    CUR <<- list(scheme = if ("scheme" %in% names(folds)) folds$scheme[1] else "random", rep = r)            # -> nested fold configs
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
if (anyNA(res$rmse_log10))
  warning("NA metric for: ", paste(unique(res$model[is.na(res$rmse_log10)]), collapse = ", "),
          " -- non-finite predictions remained")
if (any(N_FALLBACK > 0))
  message(sprintf("nu-estimation fell back to fixed 3/2 in %d GP (est. shape) and %d GPBoost folds",
                  N_FALLBACK[["gp_est"]], N_FALLBACK[["gpboost"]]))

## ---- consistency: random-scheme RMSE here vs the main pipeline's held-out CSV ----
cat("\n== random 80/20 here vs main pipeline (pooled RMSE log10) ==\n")
for (m in MODELS) {
  f <- file.path(OUT_DIR, m$main); if (!file.exists(f)) next
  pm <- read.csv(f); main <- sqrt(mean((log10(pm$predicted_ppm) - log10(pm$observed_ppm))^2))
  here <- res$rmse_log10[res$model == m$name & res$scheme == "random"]
  cat(sprintf("  %-16s main %.3f | here %.3f | diff %+.4f%s\n", m$name, main, here, here - main,
              if (abs(here - main) > 0.002) "   <-- MISMATCH (main script re-run since? config changed?)" else ""))
}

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
    ggsave(fig_file(file), p, width = 8.5, height = 4.8, dpi = 150)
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

  EL_M <- c("GP", "GP + elements (linear)", "Boosting + elements (no GP)", "GPBoost + elements",
            if (RUN_KRIG) "Boosting + elements + kriged Cu")
  if (any(EL_M[-1] %in% res$model)) {
    metric_bar("rmse_log10", "Random vs. spatial-block CV (RMSE) -- elements (GP = coords only)",
               "Pooled RMSE (log10, lower is better)", "fig_spatial_cv_rmse_elements.png", EL_M)
    metric_bar("mae_log10",  "Random vs. spatial-block CV (MAE) -- elements (GP = coords only)",
               "Pooled MAE (log10, lower is better)",  "fig_spatial_cv_mae_elements.png",  EL_M)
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
  ggsave(fig_file("fig_spatial_cv_folds.png"), pm, width = 7, height = 6, dpi = 150)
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
  ggsave(fig_file("fig_spatial_cv_distance.png"), pd, width = 8, height = 4.6, dpi = 150)
  cat("fig_spatial_cv_distance.png written\n")
}

cat("\n== random vs spatial CV (pooled, log10) ==\n")
w <- reshape(res[, c("model", "scheme", "rmse_log10", "mae_log10")],
             idvar = "model", timevar = "scheme", direction = "wide")
print(w, row.names = FALSE)

## ===========================================================================
## QUANTILE MODELS under random vs spatial CV -- do the intervals stay CALIBRATED when we
## extrapolate? (The scorecard in 19 only covers random CV = interpolation.)
##   Quantile GP (ALD)    = 09 (fixed Matern 3/2, intercept, asymmetric Laplace, latent q)
##   GP (Gauss)           = 04 fit, q = mu + qnorm(tau) * predictive SD (incl. nugget)
##   GPBoost (Gauss)      = 10 config, same Gaussian quantiles
##   (+ the three covariate twins if 12 has run)
## Random scheme uses the first Q_RANDOM_REPS folds (= CV_REPS of 09/11/15/16), so the
## random rows reproduce the 19 scorecard. ALD fits are the slow part (~5 s each).
## Outputs: spatial_cv_quantile_metrics.csv, figures/fig_spatial_cv_quantile_{loconly,cov}.png
## ===========================================================================
RUN_QUANTILE  <- TRUE
Q_RANDOM_REPS <- 10L
TAU_Q <- c(lo = 0.25, hi = 0.75)
if (RUN_QUANTILE) {
  pinb <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))
  gq   <- function(mu, sd) list(lo = mu + qnorm(TAU_Q[["lo"]]) * sd, hi = mu + qnorm(TAU_Q[["hi"]]) * sd)
  ## ALD quantile GP (= 09 / 15)
  q_ald <- function(Xf) function(tr, te) {
    xs <- Xf(tr, te)
    lapply(TAU_Q, function(tau) {
      gp <- fitGPModel(gp_coords = feat(tr), cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
                       X = xs$tr, y = tr$y_log10, likelihood = QR_LIK,   # QR_LIK: 00_setup.R
                       likelihood_additional_param = tau)
      as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = xs$te,
                         predict_var = FALSE, predict_response = FALSE)$mu) })
  }
  ## Gaussian GP (= 04 / 13) -> normal quantiles
  q_gpg <- function(Xf) function(tr, te) {
    xs <- Xf(tr, te); gp <- fit_gp(feat(tr), tr$y_log10, xs$tr)
    p  <- predict(gp, gp_coords_pred = feat(te), X_pred = xs$te, predict_var = TRUE, predict_response = TRUE)
    gq(as.numeric(p$mu), sqrt(pmax(as.numeric(p$var), 0)))
  }
  X_int <- function(tr, te) list(tr = make_X(tr), te = make_X(te))
  X_cov <- function(tr, te) { st <- cov_stats(tr)
    list(tr = make_Xcov(tr, st$center, st$scale), te = make_Xcov(te, st$center, st$scale)) }
  ## GPBoost (Gaussian) -> normal quantiles; same nu fallback as gpb_predict
  gpb_q <- function(Xtr, ytr, cotr, Xte, cote, cfg) {
    run <- function(gp_cov) {
      bst <- gpboost(data = Xtr, label = ytr, gp_model = make_gpb_gpm(cotr, gp_cov),
                     nrounds = cfg$nrounds, params = cfg$params, verbose = 0)
      on.exit(try(bst$finalize(), silent = TRUE), add = TRUE)
      predict(bst, data = Xte, gp_coords_pred = cote, predict_var = TRUE, pred_latent = FALSE)
    }
    ok <- function(p) !is.null(p) && all(is.finite(p$response_mean)) && all(is.finite(p$response_var))
    p <- if (identical(cfg$gp_cov, "matern_estimate_shape"))
           tryCatch(run(cfg$gp_cov), error = function(e) NULL) else run("matern")
    if (!ok(p)) p <- run("matern")
    gq(as.numeric(p$response_mean), sqrt(pmax(as.numeric(p$response_var), 0)))
  }
  q_gpb     <- function(tr, te) gpb_q(feat(tr), tr$y_log10, feat(tr), feat(te), feat(te), cfg_gpb(tr))
  q_gpb_cov <- function(tr, te) {
    ctx <- gpb_feat_ctx(tr, CFG_GPB_COV$features, CFG_GPB_COV$n_pc)
    gpb_q(gpb_feat(tr, ctx, CFG_GPB_COV$features), tr$y_log10, feat(tr),
          gpb_feat(te, ctx, CFG_GPB_COV$features), feat(te), cfg_gpb_cov(tr, ctx))
  }
  QMODELS <- list(
    list(name = "Quantile GP (ALD)", grp = "loc", dat = model, fn = q_ald(X_int)),
    list(name = "GP (Gauss)",        grp = "loc", dat = model, fn = q_gpg(X_int)),
    list(name = "GPBoost (Gauss)",   grp = "loc", dat = model, fn = q_gpb))
  if (have_cov) QMODELS <- c(QMODELS, list(
    list(name = "Quantile GP + cov (ALD)", grp = "cov", dat = mc, fn = q_ald(X_cov)),
    list(name = "GP + cov (Gauss)",        grp = "cov", dat = mc, fn = q_gpg(X_cov)),
    list(name = "GPBoost + cov (Gauss)",   grp = "cov", dat = mc, fn = q_gpb_cov)))

  ## ---- co-located elements (= the quantile section of 22) ------------------------
  ## conformal: inner random CONF_K-fold split of the TRAINING fold (as in 22) -> calibrated for
  ## interpolation; under spatial CV this tests whether that calibration survives extrapolation.
  CONF_K <- 5L
  if (have_el) {
    X_el  <- function(tr, te) { st <- EL$lin_stats(tr); list(tr = EL$Xlin(tr, st), te = EL$Xlin(te, st)) }
    q_gpb_el <- function(tr, te) gpb_q(EL$ftree(tr), tr$y_log10, feat(tr), EL$ftree(te), feat(te), cfg_gpb_el(tr))
    qb_par <- function(tau, params) { p <- params; p$objective <- "quantile"; p$alpha <- tau; p }
    ## nested: tree params of the fold's boosting config, nrounds per tau by inner CV (inner
    ## spatial blocks for spatial folds) on the fold's training rows
    cfg_qb_el <- function(tr) { cb <- cfg_bst_el(tr)
      fold_cfg("qboost_elements", tr, function() list(params = cb$params,
        nrounds = vapply(TAU_Q, function(tau) tune_nrounds_q(EL$ftree(tr), tr$y_log10, cb$params, tau,
                                                              folds = ifolds(tr)), integer(1)))) }
    q_qboost_el <- function(tr, te) { cq <- cfg_qb_el(tr)
      setNames(lapply(names(TAU_Q), function(nm) {
        b <- gpboost(data = EL$ftree(tr), label = tr$y_log10, nrounds = cq$nrounds[[nm]],
                     params = qb_par(TAU_Q[[nm]], cq$params), verbose = 0)
        on.exit(try(b$finalize(), silent = TRUE), add = TRUE)
        pred_vec(predict(b, data = EL$ftree(te))) }), names(TAU_Q)) }
    ## conformal: the OUTER fold's config is tuned once and re-used for the inner refits
    q_conf <- function(pred_ppm, cfg_fun) function(tr, te) {
      cf <- cfg_fun(tr)
      mu <- log10(pred_ppm(tr, te, cf))
      set.seed(SEED + nrow(tr)); k <- sample(rep_len(seq_len(CONF_K), nrow(tr)))
      r  <- unlist(lapply(seq_len(CONF_K), function(j) {
        a <- tr[k != j, ]; b <- tr[k == j, ]; b$y_log10 - log10(pred_ppm(a, b, cf)) }))
      list(lo = mu + unname(quantile(r, TAU_Q[["lo"]])), hi = mu + unname(quantile(r, TAU_Q[["hi"]])))
    }
    QMODELS <- c(QMODELS, list(
      list(name = "GP + elements (Gauss)",               grp = "el", dat = mel, fn = q_gpg(X_el)),
      list(name = "GPBoost + elements (Gauss)",          grp = "el", dat = mel, fn = q_gpb_el),
      list(name = "Boosting + elements (quantile loss)", grp = "el", dat = mel, fn = q_qboost_el),
      list(name = "Boosting + elements (conformal)",     grp = "el", dat = mel, fn = q_conf(pred_boost_el, cfg_bst_el)),
      list(name = "GPBoost + elements (conformal)",      grp = "el", dat = mel, fn = q_conf(pred_gpboost_el, cfg_gpb_el))))
  }

  run_cv_q <- function(folds, dat, fn) {
    out <- data.frame()
    for (r in sort(unique(folds$rep_id))) {
      CUR <<- list(scheme = if ("scheme" %in% names(folds)) folds$scheme[1] else "random", rep = r)
      fr <- folds[folds$rep_id == r, ]
      tr <- dat[dat$CLUSTER_ID %in% fr$CLUSTER_ID[fr$role == "train"], ]
      te <- dat[dat$CLUSTER_ID %in% fr$CLUSTER_ID[fr$role == "test"],  ]
      if (nrow(te) == 0 || nrow(tr) < 20) next
      q <- tryCatch(fn(tr, te), error = function(e) { message("  fold ", r, ": ", conditionMessage(e)); NULL })
      if (is.null(q)) next
      out <- rbind(out, data.frame(rep_id = r, y = te$y_log10, lo = q$lo, hi = q$hi))
    }
    out
  }
  fr_random_q <- folds_random[folds_random$rep_id %in% head(sort(unique(folds_random$rep_id)), Q_RANDOM_REPS), ]
  qres <- data.frame()
  cat("\n== quantile models: random vs spatial CV ==\n")
  for (m in QMODELS) for (sc in c("random", "spatial")) {
    t0 <- Sys.time()
    d  <- run_cv_q(if (sc == "random") fr_random_q else folds_spatial, m$dat, m$fn)
    if (!nrow(d)) next
    qres <- rbind(qres, data.frame(model = m$name, grp = m$grp, scheme = sc, n = nrow(d),
      folds = length(unique(d$rep_id)),
      pinball_q25 = pinb(d$y, d$lo, TAU_Q[["lo"]]), pinball_q75 = pinb(d$y, d$hi, TAU_Q[["hi"]]),
      pinball_mean = mean(c(pinb(d$y, d$lo, TAU_Q[["lo"]]), pinb(d$y, d$hi, TAU_Q[["hi"]]))),
      p_below_q25 = mean(d$y <= d$lo), p_below_q75 = mean(d$y <= d$hi),
      coverage_50 = mean(d$y >= d$lo & d$y <= d$hi), width_median = median(d$hi - d$lo),
      crossing = mean(d$hi < d$lo)))
    r <- qres[nrow(qres), ]
    cat(sprintf("  %-24s %-7s: pinball %.4f | P(y<=Q25) %.3f P(y<=Q75) %.3f cover %.3f | width %.3f  (%.0fs)\n",
                m$name, sc, r$pinball_mean, r$p_below_q25, r$p_below_q75, r$coverage_50, r$width_median,
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  write.csv(qres, file.path(OUT_DIR, "spatial_cv_quantile_metrics.csv"), row.names = FALSE)

  if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE) && nrow(qres)) {
    library(ggplot2); library(patchwork)
    qfig <- function(sub, file, grouplab) {
      if (!nrow(sub)) return(invisible())
      sub$scheme <- relabel(sub$scheme)
      ord <- unique(sub$model[order(-sub$pinball_mean)])
      sub$model <- factor(sub$model, levels = ord)
      pa <- ggplot(sub, aes(model, pinball_mean, fill = scheme)) +
        geom_col(position = position_dodge(width = .72), width = .66) +
        geom_text(aes(label = sprintf("%.3f", pinball_mean)), position = position_dodge(width = .72),
                  hjust = -0.12, size = 2.8, colour = "#222222") +
        scale_fill_manual(values = SC_PAL, guide = "none") + coord_flip(clip = "off") +
        ylim(0, max(sub$pinball_mean) * 1.18) +
        labs(title = "Accuracy: mean pinball (tau 0.25/0.75)", x = NULL, y = "Pinball loss (log10)") +
        base_theme + theme(panel.grid.major.y = element_blank())
      cl <- do.call(rbind, lapply(seq_len(nrow(sub)), function(i) { r <- sub[i, ]
        data.frame(model = r$model, scheme = r$scheme, n = r$n,
                   what = c("P(y <= Q25)", "P(y <= Q75)", "P(Q25 <= y <= Q75)"),
                   nominal = c(.25, .75, .50), emp = c(r$p_below_q25, r$p_below_q75, r$coverage_50)) }))
      cl$what <- factor(cl$what, levels = c("P(y <= Q25)", "P(y <= Q75)", "P(Q25 <= y <= Q75)"))
      cl$se <- sqrt(cl$emp * (1 - cl$emp) / cl$n)
      pd <- position_dodge(width = .55)
      pb <- ggplot(cl, aes(100 * emp, model, colour = scheme)) +
        geom_vline(aes(xintercept = 100 * nominal), linetype = "dashed", colour = "#6b6b6b") +
        geom_errorbarh(aes(xmin = 100 * (emp - 2 * se), xmax = 100 * (emp + 2 * se)),
                       height = .2, position = pd) +
        geom_point(size = 2.4, position = pd) +
        scale_colour_manual(values = SC_PAL, name = NULL) + facet_wrap(~ what, scales = "free_x") +
        labs(title = "Calibration: empirical vs nominal (dashed)",
             subtitle = "% of held-out observations, +- 2 binomial SE", x = "%", y = NULL) +
        base_theme + theme(panel.spacing.x = unit(1.2, "lines"))
      ggsave(fig_file(file),
             (pa / pb) + plot_layout(heights = c(1, 1.3), guides = "collect") +
               plot_annotation(title = sprintf("Quantile models under random vs spatial-block CV -- %s", grouplab),
                 subtitle = sprintf("random: %d repeats; spatial: block %g km, buffer %g km, %d repeats",
                                    Q_RANDOM_REPS, BLOCK_KM, BUFFER_KM, SPATIAL_REPS),
                 theme = theme(plot.title = element_text(face = "bold", size = 12),
                               plot.subtitle = element_text(size = 9, colour = "#6b6b6b"))) &
               theme(legend.position = "bottom"),
             width = 11, height = 0.55 * length(ord) * 2 + 4.5, dpi = 150)
      cat(file, "written\n")
    }
    qfig(qres[qres$grp == "loc", ], "fig_spatial_cv_quantile_loconly.png", "location-only models")
    qfig(qres[qres$grp == "cov", ], "fig_spatial_cv_quantile_cov.png",     "covariate models")
    if (any(qres$grp == "el")) {
      ref <- qres[qres$model == "GP (Gauss)", ]; ref$model <- "GP, coords only (Gauss)"; ref$grp <- "el"
      qfig(rbind(qres[qres$grp == "el", ], ref), "fig_spatial_cv_quantile_elements.png",
           "co-located elements (GP coords-only as reference)")
    }
  }
}
