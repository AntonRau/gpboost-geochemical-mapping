## 30_elements.R -- where GPBoost SHOULD beat the GP: informative features.
## Terrain / Sentinel carry ~no Cu signal (|r| < 0.2), so the trees in 15/18 learn nothing
## (early stopping keeps 2-7 rounds). The co-located E-spec ELEMENTS (V, Ni, Fe, Ag, ...;
## Spearman up to ~0.4) are a real test: do boosted trees + GP exploit them better than a
## linear mean + GP?
##
## ASSUMPTION: like every covariate model, the features must be KNOWN at the prediction point.
## Terrain / Sentinel are rasters (known everywhere -> maps). The elements are only measured
## where a sample was taken, so these models predict Cu for SAMPLED locations whose Cu is not
## (yet) known -- the held-out localities in CV keep their element values.
## Use case: predict Cu from a multi-element assay of the SAME sample (e.g. where Cu is
## missing / unreliable, or from a cheaper multi-element screen). NOT a mapping model: the
## elements exist only at the 902 localities -> no grid surface, CV only. Same random 10-fold CV.
##
##   GP                      intercept + Matern GP                          (= 12, reference)
##   GP + elements (linear)  standardised log10 elements in the mean + Matern GP
##   Boosting (no GP)        trees on coords + elements, NO random effect   (plain boosting)
##   GPBoost + elements      trees on coords + elements + Matern GP (GP = kriging of the
##                           neighbouring Cu residuals, ADDED on top of the trees)
##   Boosting + elements + kriged Cu   (only if RUN_KRIG, 00_setup.R; off by default)
##                           trees on coords + elements + a "kriged neighbour Cu" feature: Cu at the
##                           point kriged from the SURROUNDING training Cu (leave-one-out for training
##                           rows -> the point's own Cu never enters). Unlike GPBoost, the trees can
##                           combine neighbour Cu and elements NON-linearly (functions/elements.R)
## Boosting vs GPBoost shows what the GP adds on top of the elements; GP + elements vs GPBoost
## shows what the TREES (nonlinearity / interactions) add over a linear mean.
##
## Elements: every (PPM|PCT)_S column except Cu with >= 90 % finite values at the modelled
## localities and >= 3 distinct values (E-spec is semi-quantitative: few discrete steps).
## 0 = below detection: kept as 0 for the trees (monotone-invariant), half the smallest
## positive value before log10 for the linear mean. Standardisation on the training fold only.
## NESTED CV (functions/tuning.R): every outer fold is scored with boosters tuned on that fold's
## training rows only (cached in output/nested_tuning/, re-used by 40). The tuning on ALL
## localities (tune_one) is used only for the full-data SHAP values and as the 40 switch.
##
## Outputs: elements_models_metrics.csv, elements_{gplin,boost,gpboost}_heldout_predictions.csv,
##          elements_gpboost_shap_{importance,values}.csv (TreeSHAP), elements_used.csv,
##          figures/fig_elements_models.png (RMSE/MAE bars + GPBoost mean |SHAP|)
##          + the QUANTILE section at the end (Gauss / quantile-loss boosting / conformal),
##            elements_quantile_*_heldout_predictions.csv -> scorecard in 61

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/elements.R")
source("functions/tuning.R")

GP_COV  <- "matern"     # fixed nu = 3/2 (stable; matern_estimate_shape gave silent NaNs in CV)
NUM_TRY <- NUM_TRY_NESTED   # random-search budget (functions/tuning.R), full-data fits
FIG <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

## ---- elements at the modelled localities (functions/elements.R, shared with 40) ----
E <- elements_data(model)
me <- E$me; ELEM <- E$ELEM; SYM <- E$SYM; ftree <- E$ftree; lin_stats <- E$lin_stats; Xlin <- E$Xlin
coords <- function(df) as.matrix(df[, c("X_km", "Y_km")])
write.csv(data.frame(column = ELEM, element = SYM, finite_share = round(colMeans(is.finite(as.matrix(me[, ELEM]))), 3)),
          out_file("elements_used.csv"), row.names = FALSE)
cat(sprintf("Elements used (%d): %s\n", length(ELEM), paste(SYM, collapse = ", ")))
make_gpm <- function(co) make_gpb_gpm(co, GP_COV)

## ---- tune both boosters (with and without GP) -----------------------------
param_grid <- PARAM_GRID                          # functions/tuning.R
FALLBACK <- list(params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L,
                               min_data_in_leaf = 20L), nrounds = 100L)
tune_one <- function(with_gp, X = ftree(me)) {
  cat(sprintf("Tuning booster %s GP (random search, %d combos)...\n", if (with_gp) "WITH" else "WITHOUT", NUM_TRY))
  extra <- if (with_gp) list() else list(objective = "regression")
  tr <- try({
    d <- gpb.Dataset(data = X, label = me$y_log10)
    args <- list(param_grid = param_grid, num_try_random = NUM_TRY, data = d,
                 nrounds = 1000L, early_stopping_rounds = 20L, nfold = INNER_K,
                 metric = "l2", verbose_eval = 0L, cv_seed = SEED)
    if (with_gp) args$gp_model <- make_gpm(coords(me))
    do.call(gpb.grid.search.tune.parameters, args)
  }, silent = TRUE)
  out <- if (inherits(tr, "try-error")) { message("  tuner failed -> fallback config: ", tr); FALLBACK }
         else list(params = tr$best_params, nrounds = max(1L, tr$best_iter))
  out$params <- c(out$params, extra, list(verbose = -1L))
  cat(sprintf("  -> nrounds=%d | %s\n", out$nrounds,
              paste(sprintf("%s=%s", names(out$params), unlist(out$params)), collapse = ", ")))
  out
}
## REUSE_FULL_TUNING = TRUE: re-use the saved full-data configs instead of the NUM_TRY-combo searches on all
## localities. They only drive the full-data fits (SHAP values); the CV scores use the nested
## per-fold configs and are not affected.
if (!exists("REUSE_FULL_TUNING")) REUSE_FULL_TUNING <- TRUE
reuse_cfg <- function(name, with_gp) {
  f <- out_file(paste0(name, "_config.rds"))
  z <- if (REUSE_FULL_TUNING && file.exists(f)) readRDS(f) else NULL
  if (!is.null(z) && !is.null(z$params) && !is.null(z$nrounds) && identical(z$tune_tag, TUNE_TAG) &&
      (!with_gp || identical(z$gp_cov, GP_COV))) {
    cat("Re-using the saved full-data config (REUSE_FULL_TUNING = TRUE):", f, "\n")
    return(list(params = z$params, nrounds = z$nrounds))
  }
  tune_one(with_gp)
}
CFG_GPB  <- reuse_cfg("gpboost_elements", TRUE)
CFG_BST  <- reuse_cfg("boost_elements",   FALSE)
save_gpb_config("gpboost_elements", params = CFG_GPB$params, nrounds = CFG_GPB$nrounds, gp_cov = GP_COV)
save_gpb_config("boost_elements",   params = CFG_BST$params, nrounds = CFG_BST$nrounds)   # -> 40 (k-means CV)

## nested CV: the fold's own configs, tuned on its training rows only (shared cache with 40)
cfg_gpb_fold <- function(r, tr) nested_cfg("gpboost_elements", "random", r, tr$CLUSTER_ID,
  function() tune_gpb(ftree(tr), tr$y_log10, gp_coords = coords(tr), gp_cov = GP_COV))
cfg_bst_fold <- function(r, tr) { cf <- nested_cfg("boost_elements", "random", r, tr$CLUSTER_ID,
  function() tune_gpb(ftree(tr), tr$y_log10)); cf$params$objective <- "regression"; cf }
## kriged-neighbour-Cu variant (RUN_KRIG, off): tuned on ALL localities, NOT nested
if (RUN_KRIG) {
  fkrig  <- function(df, kf) cbind(ftree(df), krig_cu = kf)
  KF_ALL <- krige_feature(me, me[0, ])$tr
  cat(sprintf(tlab("Kriged neighbour Cu (LOO): cor with observed log10 Cu = %.3f\n"), cor(KF_ALL, me$y_log10)))
  CFG_KRG <- tune_one(FALSE, fkrig(me, KF_ALL))
  save_gpb_config("krig_elements",    params = CFG_KRG$params, nrounds = CFG_KRG$nrounds)   # -> 40 (k-means CV)
}


## ---- CV on the same random 10-fold CV ---------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
P <- list(gplin = data.frame(), boost = data.frame(), gpboost = data.frame())
if (RUN_KRIG) P$krig <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- me$CLUSTER_ID %in% ids_test; tr <- me[!it, ]; te <- me[it, ]
  base <- data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID, observed_ppm = te$y_ppm)
  cfg_g <- cfg_gpb_fold(r, tr); cfg_b <- cfg_bst_fold(r, tr)
  ## GP + elements (linear mean)
  st <- lin_stats(tr)
  gp <- fit_gp(coords(tr), tr$y_log10, Xlin(tr, st))
  mu <- as.numeric(predict(gp, gp_coords_pred = coords(te), X_pred = Xlin(te, st),
                           predict_var = FALSE, predict_response = TRUE)$mu)
  P$gplin <- rbind(P$gplin, cbind(base, predicted_ppm = 10^mu))
  ## boosting without GP
  b <- gpboost(data = ftree(tr), label = tr$y_log10, nrounds = cfg_b$nrounds,
               params = cfg_b$params, verbose = 0)
  P$boost <- rbind(P$boost, cbind(base, predicted_ppm = 10^pred_vec(predict(b, data = ftree(te)))))
  try(b$finalize(), silent = TRUE)
  ## GPBoost with elements
  g <- gpboost(data = ftree(tr), label = tr$y_log10, gp_model = make_gpm(coords(tr)),
               nrounds = cfg_g$nrounds, params = cfg_g$params, verbose = 0)
  pg <- predict(g, data = ftree(te), gp_coords_pred = coords(te), predict_var = FALSE, pred_latent = FALSE)
  P$gpboost <- rbind(P$gpboost, cbind(base, predicted_ppm = 10^as.numeric(pg$response_mean)))
  try(g$finalize(), silent = TRUE)
  ## boosting with elements + kriged neighbour Cu (feature built from the TRAINING Cu only)
  if (RUN_KRIG) {
    kf <- krige_feature(tr, te)
    k  <- gpboost(data = fkrig(tr, kf$tr), label = tr$y_log10, nrounds = CFG_KRG$nrounds,
                  params = CFG_KRG$params, verbose = 0)
    P$krig <- rbind(P$krig, cbind(base, predicted_ppm = 10^pred_vec(predict(k, data = fkrig(te, kf$te)))))
    try(k$finalize(), silent = TRUE)
  }
  invisible(gc(FALSE))
  cat(sprintf("repeat %2d done\n", r))
}
for (k in names(P))
  write.csv(P[[k]], out_file(sprintf("elements_%s_heldout_predictions.csv", k)), row.names = FALSE)

## ---- metrics (+ references from the main pipeline, same folds) -------------
score <- function(d, name) { e <- log10(d$predicted_ppm) - log10(d$observed_ppm)
  data.frame(model = name, n = nrow(d), rmse_log10 = sqrt(mean(e^2)), mae_log10 = mean(abs(e))) }
res <- rbind(score(P$gplin, "GP + elements (linear)"), score(P$boost, "Boosting + elements (no GP)"),
             score(P$gpboost, "GPBoost + elements"))
if (RUN_KRIG) res <- rbind(res, score(P$krig, "Boosting + elements + kriged Cu"))
for (ref in list(c("GP (coords only)", "gp_random_heldout_predictions.csv"),
                 c("GPBoost (coords only)", "gpboost_heldout_predictions.csv"),
                 c("Linear + elements (no GP)", "elements_linear_heldout_predictions.csv"),   # 19
                 c("RF + elements (no GP)", "elements_rf_heldout_predictions.csv"),           # 19c
                 c("RF + GP + elements", "elements_rfgp_heldout_predictions.csv")))           # 19c
  if (file.exists(out_file(ref[2]))) res <- rbind(res, score(read.csv(out_file(ref[2])), ref[1]))
write.csv(res, out_file("elements_models_metrics.csv"), row.names = FALSE)
cat(tlab("\n== Cu from co-located elements: pooled held-out error (log10, 10 random folds) ==\n"))
print(transform(res[order(res$rmse_log10), ], rmse_log10 = round(rmse_log10, 3), mae_log10 = round(mae_log10, 3)),
      row.names = FALSE)

## ---- full-data GPBoost -> SHAP values ----------------------------------------
## TreeSHAP per locality and feature (+ the GP posterior mean b(s) as its own term):
## elements_gpboost_shap_{importance,values}.csv -> importance panel below, dependence plots in 61
gf  <- gpboost(data = ftree(me), label = me$y_log10, gp_model = make_gpm(coords(me)),
               nrounds = CFG_GPB$nrounds, params = CFG_GPB$params, verbose = 0)
imp <- write_shap(shap_gpb(gf, ftree(me), coords(me)), me$CLUSTER_ID, "elements_gpboost")
try({ cat("\nGP covariance (full-data GPBoost):\n"); print(gf$get_gp_model()$get_cov_pars()) }, silent = TRUE)
if (RUN_KRIG) {
  kfull <- gpboost(data = fkrig(me, KF_ALL), label = me$y_log10, nrounds = CFG_KRG$nrounds,
                   params = CFG_KRG$params, verbose = 0)
  write_shap(shap_gpb(kfull, fkrig(me, KF_ALL)), me$CLUSTER_ID, "elements_krig", top_print = 10)
}

## ---- figure ----------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)) {
  library(ggplot2); library(patchwork)
  th <- theme_minimal(base_size = 10.5) + theme(panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(), plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 9, colour = "#6b6b6b"), plot.title.position = "plot")
  grp <- ifelse(grepl("coords only", res$model), "coordinates only (reference)", "coordinates + elements")
  GPAL <- c(`coordinates only (reference)` = "#BBBBBB", `coordinates + elements` = "#009E73")
  mbar <- function(m, ttl) {
    d <- res; d$grp <- grp; d <- d[order(-d[[m]]), ]; d$model <- factor(d$model, levels = d$model)
    ggplot(d, aes(model, .data[[m]], fill = grp)) + geom_col(width = .68) +
      geom_text(aes(label = sprintf("%.3f", .data[[m]])), hjust = -0.12, size = 3, colour = "#222222") +
      scale_fill_manual(values = GPAL, name = NULL) + coord_flip(clip = "off") +
      ylim(0, max(d[[m]]) * 1.15) + labs(title = ttl, x = NULL, y = "log10") + th +
      theme(legend.position = "bottom")
  }
  im <- head(imp, 15); im$Feature <- factor(im$Feature, levels = rev(im$Feature))
  pim <- ggplot(im, aes(Feature, mean_abs_shap, fill = term)) + geom_col(width = .68) +
    geom_text(aes(label = sprintf("%.3f", mean_abs_shap)), hjust = -0.15, size = 2.9) +
    scale_fill_manual(values = c(trees = "#009E73", GP = "#9a9a9a"), guide = "none") +
    coord_flip(clip = "off") + ylim(0, max(im$mean_abs_shap) * 1.2) +
    labs(title = "GPBoost + elements: importance",
         subtitle = tlab("mean |SHAP| (log10 Cu), top 15; grey = GP posterior mean b(s)"),
         x = NULL, y = tlab("mean |SHAP| (log10 Cu)")) + th
  p <- ((mbar("rmse_log10", "Pooled RMSE (log10)") / mbar("mae_log10", "Pooled MAE (log10)")) | pim) +
    plot_layout(widths = c(1.4, 1), guides = "collect") & theme(legend.position = "bottom")
  ggsave(fig_file("fig_elements_models.png"),
         p + plot_annotation(title = tlab("Predicting Cu from co-located E-spec elements (10 random folds)"),
               subtitle = "NOT a mapping model (elements only at sampled localities); grey = coordinates-only references",
               theme = theme(plot.title = element_text(face = "bold", size = 12),
                             plot.subtitle = element_text(size = 9, colour = "#6b6b6b"))),
         width = 12.5, height = 7, dpi = 150)
  cat("fig_elements_models.png written\n")
}

## ===========================================================================
## QUANTILES (tau = 0.25 / 0.75) with the elements -- does the mean-model gain carry over?
## Same first Q_REPS random folds as every other quantile model (20/22/21/23 -> scorecard in 61).
##   GP + elements (Gauss)           q = mu + qnorm(tau) * predictive SD (incl. nugget)
##   GPBoost + elements (Gauss)      same, from the Gaussian GPBoost
##   Boosting + elements (quantile)  trees with the pinball (quantile) loss, one booster per tau,
##                                   NO GP (stable: no Laplace approximation). Tree params = the fold's
##                                   boosting config; nrounds per tau by inner CV on the fold's training rows
##   Boosting / GPBoost + elements (conformal)
##                                   q = mu + empirical tau-quantile of OUT-OF-FOLD residuals from an
##                                   inner INNER_K-fold split of the TRAINING fold only (no test leakage);
##                                   distribution-free, so it absorbs the skew the Gauss version misses
## The covariates (elements) are assumed KNOWN at the prediction point -- see the header.
## Outputs: elements_quantile_<model>_heldout_predictions.csv (read by 61 -> scorecard "elements")
## ===========================================================================
RUN_QUANTILE <- TRUE
Q_REPS <- 10L
TAU_Q  <- c(lo = 0.25, hi = 0.75)
if (RUN_QUANTILE) {
  ## ---- mean / variance predictors reused by the quantile methods --------------
  fit_gplin <- function(tr, te, var = FALSE) {
    st <- lin_stats(tr); gp <- fit_gp(coords(tr), tr$y_log10, Xlin(tr, st))
    p  <- predict(gp, gp_coords_pred = coords(te), X_pred = Xlin(te, st),
                  predict_var = var, predict_response = TRUE)
    list(mu = as.numeric(p$mu), var = if (var) as.numeric(p$var) else NULL)
  }
  ## cfg = the outer fold's nested config (also used for the inner conformal refits)
  fit_boost <- function(tr, te, var = FALSE, cfg = CFG_BST) {
    b <- gpboost(data = ftree(tr), label = tr$y_log10, nrounds = cfg$nrounds,
                 params = cfg$params, verbose = 0)
    on.exit(try(b$finalize(), silent = TRUE), add = TRUE)
    list(mu = pred_vec(predict(b, data = ftree(te))), var = NULL)
  }
  fit_gpboost <- function(tr, te, var = FALSE, cfg = CFG_GPB) {
    g <- gpboost(data = ftree(tr), label = tr$y_log10, gp_model = make_gpm(coords(tr)),
                 nrounds = cfg$nrounds, params = cfg$params, verbose = 0)
    on.exit(try(g$finalize(), silent = TRUE), add = TRUE)
    p <- predict(g, data = ftree(te), gp_coords_pred = coords(te), predict_var = var, pred_latent = FALSE)
    list(mu = as.numeric(p$response_mean), var = if (var) as.numeric(p$response_var) else NULL)
  }
  gauss_q <- function(f) { sd <- sqrt(pmax(f$var, 0))
    list(lo = f$mu + qnorm(TAU_Q[["lo"]]) * sd, hi = f$mu + qnorm(TAU_Q[["hi"]]) * sd) }
  ## out-of-fold residuals inside the TRAINING fold (CV+ style conformal calibration)
  ## inner folds = same scheme as the outer folds (random here; functions/cv_folds.R)
  oof_resid <- function(tr, fitter, scheme = "random") {
    unlist(lapply(inner_folds(tr, scheme), function(i) {
      a <- tr[-i, ]; b <- tr[i, ]; b$y_log10 - fitter(a, b)$mu }))
  }
  conf_q <- function(mu, r) list(lo = mu + unname(quantile(r, TAU_Q[["lo"]])),
                                 hi = mu + unname(quantile(r, TAU_Q[["hi"]])))

  ## ---- quantile boosting: trees AND rounds tuned per tau on the pinball loss, by inner CV on
  ##      the fold's training rows (nested; tune_qboost in functions/tuning.R) ------------------
  cfg_qb_fold <- function(r, tr, cfg_b = NULL) nested_cfg("qboost_elements_q", "random", r, tr$CLUSTER_ID,
    function() tune_qboost(ftree(tr), tr$y_log10, TAU_Q))
  fit_qboost <- function(tr, te, cfg) setNames(lapply(names(TAU_Q), function(nm) {
    b <- gpboost(data = ftree(tr), label = tr$y_log10, nrounds = cfg[[nm]]$nrounds,
                 params = cfg[[nm]]$params, verbose = 0)
    on.exit(try(b$finalize(), silent = TRUE), add = TRUE)
    pred_vec(predict(b, data = ftree(te))) }), names(TAU_Q))

  ## ---- CV on the first Q_REPS random folds -----------------------------------
  QM <- c(gplin_gauss = "GP + elements (Gauss)", gpboost_gauss = "GPBoost + elements (Gauss)",
          qboost = "Boosting + elements (quantile loss)",
          boost_conf = "Boosting + elements (conformal)", gpboost_conf = "GPBoost + elements (conformal)")
  QMETH <- c(gplin_gauss = "gaussian", gpboost_gauss = "gaussian", qboost = "quantile_loss",
             boost_conf = "conformal", gpboost_conf = "conformal")
  QP <- setNames(replicate(length(QM), data.frame(), simplify = FALSE), names(QM))
  qreps <- head(reps, Q_REPS)
  cat(sprintf("\nQuantile CV with elements: %d folds (inner %d-fold conformal calibration)...\n",
              length(qreps), INNER_K))
  for (r in qreps) {
    t0 <- Sys.time()
    ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
    it <- me$CLUSTER_ID %in% ids_test; tr <- me[!it, ]; te <- me[it, ]
    add <- function(key, q) QP[[key]] <<- rbind(QP[[key]], data.frame(repeat_id = r,
      CLUSTER_ID = te$CLUSTER_ID, observed_ppm = te$y_ppm, observed_log10 = te$y_log10,
      qlo_log10 = q$lo, qhi_log10 = q$hi, method = QMETH[[key]]))
    cfg_g <- cfg_gpb_fold(r, tr); cfg_b <- cfg_bst_fold(r, tr)        # nested (cached from above)
    fb  <- function(a, b, var = FALSE) fit_boost(a, b, var, cfg_b)
    fgb <- function(a, b, var = FALSE) fit_gpboost(a, b, var, cfg_g)
    f_gl <- fit_gplin(tr, te, var = TRUE); add("gplin_gauss",   gauss_q(f_gl))
    f_gb <- fgb(tr, te, var = TRUE);       add("gpboost_gauss", gauss_q(f_gb))
    add("qboost", fit_qboost(tr, te, cfg_qb_fold(r, tr, cfg_b)))
    f_b  <- fb(tr, te)
    add("boost_conf",   conf_q(f_b$mu,  oof_resid(tr, fb)))
    add("gpboost_conf", conf_q(f_gb$mu, oof_resid(tr, fgb)))
    invisible(gc(FALSE))
    cat(sprintf("  repeat %2d done (%.0fs)\n", r, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  pinb <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))
  qsum <- do.call(rbind, lapply(names(QM), function(k) { d <- QP[[k]]
    write.csv(d, out_file(sprintf("elements_quantile_%s_heldout_predictions.csv", k)), row.names = FALSE)
    y <- d$observed_log10
    data.frame(model = QM[[k]], pinball_mean = mean(c(pinb(y, d$qlo_log10, .25), pinb(y, d$qhi_log10, .75))),
               p_below_q25 = mean(y <= d$qlo_log10), p_below_q75 = mean(y <= d$qhi_log10),
               coverage_50 = mean(y >= d$qlo_log10 & y <= d$qhi_log10),
               width_median = median(d$qhi_log10 - d$qlo_log10), crossing = mean(d$qhi_log10 < d$qlo_log10)) }))
  cat("\n== quantiles with co-located elements (first", length(qreps), "folds) ==\n")
  qs <- qsum; qs[, -1] <- round(qs[, -1], 3); print(qs[order(qs$pinball_mean), ], row.names = FALSE)
  cat("  reference (coords only): Quantile GP (ALD) ~0.186, GP (Gauss) ~0.186 -- see the 61 scorecard\n")
}
