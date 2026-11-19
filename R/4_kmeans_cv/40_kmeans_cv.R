## 40_kmeans_cv.R -- a SECOND way to score the models: k-means (spatial cluster) CV, reported
## SIDE BY SIDE with random 10-fold CV. Random CV is optimistic under spatial autocorrelation
## (held-out points sit next to training points); k-means CV clusters the coordinates into 10
## groups and holds out one whole cluster per fold, so it measures prediction into areas
## without training data. Both schemes: functions/cv_folds.R (no buffer).
##
## Every model is fitted here EXACTLY as in the main pipeline, so the "random" bars reproduce the
## main RMSE bars (checked at the end against the main held-out CSVs):
##   GP / GP (est. shape) / IDW / GP + cov : same fit code as 12 / 14 / 10 / 16 (no tuning).
##   Linear (coords) / Linear + cov / Linear + elements: linear models WITHOUT GP (= 19, fit_lin).
##   Boosting (coords) / Boosting + cov: trees WITHOUT GP on the features of GPBoost / GPBoost + cov
##     (= 19b), nested like GPBoost; quantiles by quantile-loss boosting and residual conformal.
##   RF / RF + GP (coords, + cov, + elements): random forest without GP and with a GP on its out-of-bag
##     residuals (= 19c, functions/rf.R), nested (inner folds of the same scheme: random in random folds,
##     k-means in k-means folds); quantiles by QRF / Gauss (RF + GP) and residual conformal.
## KM_ONLY (regex, set before source(), e.g. KM_ONLY <- "^(Quantile )?[Ll]inear"): refit only the models whose name
## matches and merge their rows into the existing kmeans_cv_*metrics.csv (all other rows kept).
##   GPBoost / GPBoost + cov / boosted element models: NESTED CV (functions/tuning.R). In every
##     outer fold the booster is tuned on that fold's TRAINING rows only, with inner folds of the
##     SAME scheme (random inner folds in random folds, k-means clusters of the training data in
##     k-means folds). The GP covariance type and (for + cov) the FEATURES set come from the configs
##     15 / 18 / 30 saved; their hyperparameters are not used. Random-scheme fold configs are shared
##     with 15 / 18 / 30 (output/nested_tuning/), so the random bars reproduce the main pipeline.
## Mean-prediction models (+ the covariate ones if 03 has run, + the co-located-elements models
## of 30 if 30 has run: GP + elements, boosting without GP, GPBoost + elements; and their quantile
## versions in the quantile section). For the elements the features are KNOWN at the held-out
## (sampled) points, so k-means CV there means "far from other samples", not "unsampled ground".
##
## Outputs: kmeans_cv_metrics.csv (model x scheme), kmeans_cv_quantile_metrics.csv,
##   kmeans_cv_heldout_predictions.csv (model, scheme, rep_id, CLUSTER_ID, observed_ppm, predicted_ppm) and
##   kmeans_cv_quantile_heldout_predictions.csv (model, grp, scheme, rep_id, CLUSTER_ID, y, lo, hi; log10):
##   every held-out prediction behind the two tables, for paired tests between models and runs,
##   figures/ fig_kmeans_cv_{rmse,mae}_{loconly,cov,elements}.png (random vs k-means per model),
##            fig_kmeans_cv_folds.png (the 10 k-means folds),
##            fig_kmeans_cv_distance.png (held-out -> nearest-train distance, random vs k-means),
##            fig_kmeans_cv_quantile_{loconly,cov,elements}.png

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/idw.R")
source("functions/covariates.R")
source("functions/elements.R")
source("functions/tuning.R")
source("functions/rf.R")

IDW_K <- 12L; IDW_POWER <- 2           # = 10_idw.R (demo policy)
feat <- function(df) as.matrix(df[, c("X_km", "Y_km")])
if (!exists("KM_ONLY")) KM_ONLY <- NULL      # regex: refit only these models, merge into the CSVs

## ---- GPBoost configs of 15 / 18: GP covariance type + FEATURES (hyperparameters: nested) ----
FALLBACK <- list(params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L,
                               min_data_in_leaf = 20L, verbose = -1L),
                 nrounds = 50L, gp_cov = "matern", features = COV_FEATURES, n_pc = COV_N_PC)
CFG_GPB     <- load_gpb_config("gpboost",     FALLBACK)
CFG_GPB_COV <- load_gpb_config("gpboost_cov", FALLBACK)
## GPBoost + cov (all): trees on all 24 covariates (18 with FEATURES = "all"; design model of stage 7).
## Scored only once 18 has written its config, so the default pipeline is unchanged.
CFG_GPB_COVALL <- if (file.exists(out_file("gpboost_covall_config.rds")))
  load_gpb_config("gpboost_covall", c(FALLBACK, list(features = "all"))) else NULL
for (nm in c("CFG_GPB", "CFG_GPB_COV", if (!is.null(CFG_GPB_COVALL)) "CFG_GPB_COVALL")) { cf <- get(nm)
  cat(sprintf("%-14s: nrounds=%d, gp_cov=%s%s | %s\n", nm, cf$nrounds, cf$gp_cov,
      if (nm != "CFG_GPB") sprintf(", features=%s (n_pc=%d)", cf$features, cf$n_pc) else "",
      paste(sprintf("%s=%s", names(cf$params), unlist(cf$params)), collapse = ", "))) }

## ---- model registry: each returns predicted ppm at the held-out rows -------
have_cov <- file.exists(.cov_loc_path())
mc <- if (have_cov) add_cov_localities(model) else NULL
## co-located elements (30): only once 30 has run -- its tuned configs are re-used here
have_el <- file.exists(RAW_CSV) &&
  all(file.exists(out_file(c("gpboost_elements_config.rds", "boost_elements_config.rds"))))
if (have_el) {
  EL <- elements_data(model); mel <- EL$me
  CFG_GPB_EL <- load_gpb_config("gpboost_elements", FALLBACK)
  CFG_BST_EL <- load_gpb_config("boost_elements",   FALLBACK)
  have_krig  <- RUN_KRIG && file.exists(out_file("krig_elements_config.rds"))   # 00_setup.R
  if (have_krig) CFG_KRG_EL <- load_gpb_config("krig_elements", FALLBACK)
  cat(sprintf("Elements models: %d elements | GPBoost nrounds=%d | boosting nrounds=%d\n",
              length(EL$ELEM), CFG_GPB_EL$nrounds, CFG_BST_EL$nrounds))
} else message("30_elements has not run (no *_elements_config.rds) -> elements models skipped")
N_FALLBACK <- c(gp_est = 0L, gpboost = 0L)          # folds where nu-estimation had to fall back

## ---- nested tuning: the current outer fold (set by run_cv / run_cv_q) ------
CUR <- list(scheme = "random", rep = 0L)
fold_cfg <- function(name, tr, tune_fun) nested_cfg(name, CUR$scheme, CUR$rep, tr$CLUSTER_ID, tune_fun)
## inner folds of the SAME scheme; NULL for random = INNER_K-fold random CV inside the tuner, exactly
## as in 15 / 18 / 30, so the random fold configs are shared with the main pipeline
ifolds   <- function(tr) if (identical(CUR$scheme, "random")) NULL else inner_folds(tr, CUR$scheme)
cfg_gpb <- function(tr) { cf <- fold_cfg("gpboost", tr, function()
    tune_gpb(feat(tr), tr$y_log10, gp_coords = feat(tr), gp_cov = CFG_GPB$gp_cov, folds = ifolds(tr)))
  cf$gp_cov <- CFG_GPB$gp_cov; cf }
cfg_gpb_cov <- function(tr, ctx) { cf <- fold_cfg("gpboost_cov", tr, function()
    tune_gpb(gpb_feat(tr, ctx, CFG_GPB_COV$features), tr$y_log10, gp_coords = feat(tr),
             gp_cov = CFG_GPB_COV$gp_cov, folds = ifolds(tr)))
  cf$gp_cov <- CFG_GPB_COV$gp_cov; cf }
cfg_gpb_covall <- function(tr) { cf <- fold_cfg("gpboost_covall", tr, function()
    tune_gpb(gpb_feat(tr, list(), "all"), tr$y_log10, gp_coords = feat(tr),
             gp_cov = CFG_GPB_COVALL$gp_cov, folds = ifolds(tr)))
  cf$gp_cov <- CFG_GPB_COVALL$gp_cov; cf }
cfg_gpb_el <- function(tr) { cf <- fold_cfg("gpboost_elements", tr, function()
    tune_gpb(EL$ftree(tr), tr$y_log10, gp_coords = feat(tr), gp_cov = CFG_GPB_EL$gp_cov, folds = ifolds(tr)))
  cf$gp_cov <- CFG_GPB_EL$gp_cov; cf }
cfg_bst_el <- function(tr) { cf <- fold_cfg("boost_elements", tr, function()
    tune_gpb(EL$ftree(tr), tr$y_log10, folds = ifolds(tr)))
  cf$params$objective <- "regression"; cf }

pred_gp <- function(tr, te) {                                           # = 12
  gp <- fit_gp(feat(tr), tr$y_log10, make_X(tr))
  10^as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = make_X(te),
                        predict_var = FALSE, predict_response = TRUE)$mu)
}
pred_gp_est <- function(tr, te) {                                       # = 14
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
pred_idw <- function(tr, te)                                            # = 10 (scale-free weights)
  idw_predict(feat(tr), tr$y_ppm, feat(te), k = IDW_K, power = IDW_POWER, log_space = TRUE)$pred

## GPBoost with the saved config. If nu-estimation breaks on a holed (k-means) fold -- an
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
pred_gpboost <- function(tr, te)                                        # = 15 (nested)
  gpb_predict(feat(tr), tr$y_log10, feat(tr), feat(te), feat(te), cfg_gpb(tr))
pred_gp_cov <- function(tr, te) {                                       # = 16
  st <- cov_stats(tr)
  gp <- fit_gp(feat(tr), tr$y_log10, make_Xcov(tr, st$center, st$scale))
  10^as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = make_Xcov(te, st$center, st$scale),
                        predict_var = FALSE, predict_response = TRUE)$mu)
}
pred_gpboost_cov <- function(tr, te) {                                  # = 18 (same FEATURES)
  ctx <- gpb_feat_ctx(tr, CFG_GPB_COV$features, CFG_GPB_COV$n_pc)        # PCA on the training fold
  gpb_predict(gpb_feat(tr, ctx, CFG_GPB_COV$features), tr$y_log10, feat(tr),
              gpb_feat(te, ctx, CFG_GPB_COV$features), feat(te), cfg_gpb_cov(tr, ctx))
}
pred_gpboost_covall <- function(tr, te)                               # = 18 with FEATURES = "all"
  gpb_predict(gpb_feat(tr, list(), "all"), tr$y_log10, feat(tr),
              gpb_feat(te, list(), "all"), feat(te), cfg_gpb_covall(tr))
## co-located elements (= 30). NB the elements are KNOWN at the held-out points (they are
## sampled localities) -- k-means CV here tests prediction AWAY FROM OTHER SAMPLES, not mapping.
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
## points). Under k-means CV the test points are far from training Cu -> the feature flattens to
## the mean, so this shows how much of the gain is "neighbour Cu" vs the elements themselves.
pred_krig_el <- function(tr, te) {
  kf <- krige_feature(tr, te)
  b  <- gpboost(data = cbind(EL$ftree(tr), krig_cu = kf$tr), label = tr$y_log10,
                nrounds = CFG_KRG_EL$nrounds, params = CFG_KRG_EL$params, verbose = 0)
  on.exit(try(b$finalize(), silent = TRUE), add = TRUE)
  10^pred_vec(predict(b, data = cbind(EL$ftree(te), krig_cu = kf$te))) }
## linear models WITHOUT GP (= 19): designs with training-fold standardisation
XD_trend <- function(tr, te) { st <- coord_stats(tr); list(tr = make_Xtrend(tr, st), te = make_Xtrend(te, st)) }
XD_cov   <- function(tr, te) { st <- cov_stats(tr)
  list(tr = make_Xcov(tr, st$center, st$scale), te = make_Xcov(te, st$center, st$scale)) }
XD_el    <- function(tr, te) { st <- EL$lin_stats(tr); list(tr = EL$Xlin(tr, st), te = EL$Xlin(te, st)) }
pred_lin_x <- function(Xf) function(tr, te) { xs <- Xf(tr, te); 10^pred_lin(fit_lin(xs$tr, tr$y_log10), xs$te)$mu }
## boosting WITHOUT GP (= 19b): same features as GPBoost / GPBoost + cov, nested per fold
FX_NOGP <- list(coords = nogp_features("coords"),
                cov    = nogp_features("cov", CFG_GPB_COV$features, CFG_GPB_COV$n_pc))
cfg_bng  <- function(key) function(tr) fold_cfg(paste0("boost_", key), tr,
  function() tune_boost_nogp(FX_NOGP[[key]], tr, folds = ifolds(tr)))
pred_bng <- function(key) function(tr, te, cfg = cfg_bng(key)(tr)) 10^pred_boost_nogp(FX_NOGP[[key]], tr, te, cfg)
## random forests WITHOUT / WITH GP (= 19c): one nested tuning per fold (cache rf_<key>, shared with 19c)
FX_RF <- list(coords = rf_features("coords"),
              cov    = rf_features("cov", CFG_GPB_COV$features, CFG_GPB_COV$n_pc))
if (have_el) FX_RF$elements <- rf_features("elements", el = EL)
cfg_rf     <- function(key) function(tr) fold_cfg(paste0("rf_", key), tr,
  function() tune_rf(FX_RF[[key]], tr, RF_TAU, folds = rf_folds(tr, CUR$scheme)))    # inner folds of the same scheme
pred_rf_k   <- function(key) function(tr, te, cfg = cfg_rf(key)(tr)) 10^pred_rf(FX_RF[[key]], tr, te, cfg)
pred_rfgp_k <- function(key) function(tr, te, cfg = cfg_rf(key)(tr)) 10^pred_rfgp(FX_RF[[key]], tr, te, cfg)
## main-pipeline held-out predictions, for the consistency check at the end
MODELS <- list(
  list(name = "GP",              dat = model, fn = pred_gp,      main = "gp_random_heldout_predictions.csv"),
  list(name = "GP (est. shape)", dat = model, fn = pred_gp_est,  main = "gp_maternshape_heldout_predictions.csv"),
  list(name = "IDW",             dat = model, fn = pred_idw,     main = "idw_random_heldout_predictions.csv"),
  list(name = "GPBoost",         dat = model, fn = pred_gpboost, main = "gpboost_heldout_predictions.csv"),
  list(name = "Linear (coords)", dat = model, fn = pred_lin_x(XD_trend), main = "linear_heldout_predictions.csv"),
  list(name = "Boosting (coords, no GP)", dat = model, fn = pred_bng("coords"), main = "boost_heldout_predictions.csv"),
  list(name = "RF (coords, no GP)", dat = model, fn = pred_rf_k("coords"),   main = "rf_heldout_predictions.csv"),
  list(name = "RF + GP (coords)",   dat = model, fn = pred_rfgp_k("coords"), main = "rfgp_heldout_predictions.csv"))
if (!is.null(FIX_NU)) MODELS <- Filter(function(m) m$name != "GP (est. shape)", MODELS)   # nu fixed: = "GP"
if (have_cov) MODELS <- c(MODELS, list(
  list(name = "GP + cov",      dat = mc, fn = pred_gp_cov,      main = "gp_cov_heldout_predictions.csv"),
  list(name = "GPBoost + cov", dat = mc, fn = pred_gpboost_cov, main = "gpboost_cov_heldout_predictions.csv"),
  list(name = "Linear + cov",  dat = mc, fn = pred_lin_x(XD_cov), main = "linear_cov_heldout_predictions.csv"),
  list(name = "Boosting + cov (no GP)", dat = mc, fn = pred_bng("cov"), main = "boost_cov_heldout_predictions.csv"),
  list(name = "RF + cov (no GP)", dat = mc, fn = pred_rf_k("cov"),   main = "rf_cov_heldout_predictions.csv"),
  list(name = "RF + GP + cov",    dat = mc, fn = pred_rfgp_k("cov"), main = "rfgp_cov_heldout_predictions.csv")))
if (have_cov && !is.null(CFG_GPB_COVALL)) MODELS <- c(MODELS, list(
  list(name = "GPBoost + cov (all)", dat = mc, fn = pred_gpboost_covall, main = "gpboost_covall_heldout_predictions.csv")))
if (have_el) MODELS <- c(MODELS, list(
  list(name = "GP + elements (linear)",      dat = mel, fn = pred_gplin_el,   main = "elements_gplin_heldout_predictions.csv"),
  list(name = "Boosting + elements (no GP)", dat = mel, fn = pred_boost_el,   main = "elements_boost_heldout_predictions.csv"),
  list(name = "GPBoost + elements",          dat = mel, fn = pred_gpboost_el, main = "elements_gpboost_heldout_predictions.csv"),
  list(name = "Linear + elements",           dat = mel, fn = pred_lin_x(XD_el), main = "elements_linear_heldout_predictions.csv"),
  list(name = "RF + elements (no GP)",       dat = mel, fn = pred_rf_k("elements"),   main = "elements_rf_heldout_predictions.csv"),
  list(name = "RF + GP + elements",          dat = mel, fn = pred_rfgp_k("elements"), main = "elements_rfgp_heldout_predictions.csv")))
if (have_el && have_krig) MODELS <- c(MODELS, list(
  list(name = "Boosting + elements + kriged Cu", dat = mel, fn = pred_krig_el, main = "elements_krig_heldout_predictions.csv")))
if (!is.null(KM_ONLY)) MODELS <- Filter(function(m) grepl(KM_ONLY, m$name), MODELS)

## ---- fold sources ----------------------------------------------------------
## both from functions/cv_folds.R via 02_load_data.R (data/processed/cv_folds.csv)
folds_random <- scheme_folds(splits, "random")
folds_kmeans <- scheme_folds(splits, "kmeans")
SCHEMES <- c("random", "kmeans")
fold_n <- tapply(folds_kmeans$role == "test", folds_kmeans$rep_id, sum)
cat(sprintf("k-means folds: %d clusters, test n per fold %d-%d (median %.0f)\n",
            length(fold_n), min(fold_n), max(fold_n), median(fold_n)))

run_cv <- function(folds, dat, fn) {
  pa <- data.frame()
  for (r in sort(unique(folds$rep_id))) {
    CUR <<- list(scheme = folds$scheme[1], rep = r)                    # -> nested fold configs
    fr <- folds[folds$rep_id == r, ]
    tr <- dat[dat$CLUSTER_ID %in% fr$CLUSTER_ID[fr$role == "train"], ]
    te <- dat[dat$CLUSTER_ID %in% fr$CLUSTER_ID[fr$role == "test"],  ]
    if (nrow(te) == 0 || nrow(tr) < 20) next
    pa <- rbind(pa, data.frame(rep_id = r, CLUSTER_ID = te$CLUSTER_ID, observed_ppm = te$y_ppm, predicted_ppm = fn(tr, te)))
  }
  pa
}
## write a per-locality table of this run's models; with KM_ONLY the other models' rows of an existing file are kept
write_heldout <- function(d, file) {
  if (!nrow(d)) return(invisible())
  if (!is.null(KM_ONLY) && file.exists(out_file(file))) {
    d0 <- read.csv(out_file(file), stringsAsFactors = FALSE); d <- rbind(d0[!d0$model %in% d$model, names(d)], d) }
  write.csv(d, out_file(file), row.names = FALSE)
}

## ---- score every model under both schemes ----------------------------------
res <- data.frame(); held <- data.frame()
for (m in MODELS) for (sc in SCHEMES) {
  folds <- scheme_folds(splits, sc)
  pa <- run_cv(folds, m$dat, m$fn)
  if (nrow(pa)) held <- rbind(held, cbind(model = m$name, scheme = sc, pa, stringsAsFactors = FALSE))
  mm <- metrics(pa$observed_ppm, pa$predicted_ppm)
  mae_log10 <- mean(abs(log10(pa$predicted_ppm) - log10(pa$observed_ppm)))
  res <- rbind(res, data.frame(model = m$name, scheme = sc, n = nrow(pa),
               rmse_log10 = mm$rmse_log10, mae_log10 = mae_log10, mae_ppm = mm$mae_ppm, r2 = mm$r2))
  cat(sprintf("  %-14s %-8s: RMSE(log10) = %.3f | MAE(log10) = %.3f  (n=%d)\n",
              m$name, sc, mm$rmse_log10, mae_log10, nrow(pa)))
}
if (!is.null(KM_ONLY) && nrow(res) && file.exists(out_file("kmeans_cv_metrics.csv"))) {   # keep the other models' rows
  r0 <- read.csv(out_file("kmeans_cv_metrics.csv")); res <- rbind(r0[!r0$model %in% res$model, names(res)], res) }
write.csv(res, out_file("kmeans_cv_metrics.csv"), row.names = FALSE)
write_heldout(held, "kmeans_cv_heldout_predictions.csv")
if (anyNA(res$rmse_log10))
  warning("NA metric for: ", paste(unique(res$model[is.na(res$rmse_log10)]), collapse = ", "),
          " -- non-finite predictions remained")
if (any(N_FALLBACK > 0))
  message(sprintf("nu-estimation fell back to fixed 3/2 in %d GP (est. shape) and %d GPBoost folds",
                  N_FALLBACK[["gp_est"]], N_FALLBACK[["gpboost"]]))

## ---- consistency: random-scheme RMSE here vs the main pipeline's held-out CSV ----
cat("\n== random 10-fold here vs main pipeline (pooled RMSE log10) ==\n")
for (m in MODELS) {
  f <- out_file(m$main); if (!file.exists(f)) next
  pm <- read.csv(f); main <- sqrt(mean((log10(pm$predicted_ppm) - log10(pm$observed_ppm))^2))
  here <- res$rmse_log10[res$model == m$name & res$scheme == "random"]
  cat(sprintf("  %-16s main %.3f | here %.3f | diff %+.4f%s\n", m$name, main, here, here - main,
              if (abs(here - main) > 0.002) "   <-- MISMATCH (main script re-run since? config changed?)" else ""))
}

## ---- figures ---------------------------------------------------------------
## CV-scheme colours: a DISTINCT pair (teal / purple), NOT the blue/orange used in the
## diagnostics bars for the Matern shape source -- so the same two colours never carry two
## meanings across the figure suite. (The folds map keeps the conventional train=blue/test=orange.)
SC_PAL <- c(`random 10-fold` = "#44AA99", `k-means 10-fold` = "#AA4499")
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  FIG <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
  base_theme <- theme_minimal(base_size = 10.5) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom",
          plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 9, colour = "#6b6b6b"))
  relabel <- function(x) factor(x, levels = c("random", "kmeans"),
                                labels = c("random 10-fold", "k-means 10-fold"))

  ## (1 + 2) grouped bars: RMSE and MAE, random vs k-means per model.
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
           subtitle = "10 k-means clusters of the coordinates, one held out per fold; higher under k-means CV = optimism of random CV",
           x = NULL, y = ylab) +
      base_theme + theme(panel.grid.major.y = element_blank())
    ggsave(fig_file(file), p, width = 8.5, height = 1.8 + 0.42 * length(unique(d$model)), dpi = 150)
    cat(file, "written\n")
  }
  LOC_M <- c("GP", "GP (est. shape)", "IDW", "GPBoost", "Linear (coords)", "Boosting (coords, no GP)",
             "RF (coords, no GP)", "RF + GP (coords)")                                           # coordinates only
  COV_M <- c("GP + cov", "GPBoost + cov", "GPBoost + cov (all)", "Linear + cov", "Boosting + cov (no GP)",
             "RF + cov (no GP)", "RF + GP + cov")                                                # terrain + Sentinel
  metric_bar("rmse_log10", "Random vs. k-means CV (RMSE) -- location-only models",
             "Pooled RMSE (log10, lower is better)", "fig_kmeans_cv_rmse_loconly.png", LOC_M)
  metric_bar("mae_log10",  "Random vs. k-means CV (MAE) -- location-only models",
             "Pooled MAE (log10, lower is better)",  "fig_kmeans_cv_mae_loconly.png",  LOC_M)
  if (any(COV_M %in% res$model)) {
    metric_bar("rmse_log10", "Random vs. k-means CV (RMSE) -- covariate models",
               "Pooled RMSE (log10, lower is better)", "fig_kmeans_cv_rmse_cov.png", COV_M)
    metric_bar("mae_log10",  "Random vs. k-means CV (MAE) -- covariate models",
               "Pooled MAE (log10, lower is better)",  "fig_kmeans_cv_mae_cov.png",  COV_M)
  }

  EL_M <- c("GP", "GP + elements (linear)", "Boosting + elements (no GP)", "GPBoost + elements", "Linear + elements",
            "RF + elements (no GP)", "RF + GP + elements",
            if (RUN_KRIG) "Boosting + elements + kriged Cu")
  if (any(EL_M[-1] %in% res$model)) {
    metric_bar("rmse_log10", "Random vs. k-means CV (RMSE) -- elements (GP = coords only)",
               "Pooled RMSE (log10, lower is better)", "fig_kmeans_cv_rmse_elements.png", EL_M)
    metric_bar("mae_log10",  "Random vs. k-means CV (MAE) -- elements (GP = coords only)",
               "Pooled MAE (log10, lower is better)",  "fig_kmeans_cv_mae_elements.png",  EL_M)
  }

  ## (3) map of the 10 k-means folds (each cluster = the test set of one fold)
  d0 <- model[, c("CLUSTER_ID", "X_km", "Y_km")]
  ft <- folds_kmeans[folds_kmeans$role == "test", ]
  d0$fold <- factor(ft$rep_id[match(d0$CLUSTER_ID, ft$CLUSTER_ID)] + 1L)
  cen <- aggregate(cbind(X_km, Y_km) ~ fold, d0, mean)
  FOLD_PAL <- c("#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE",
                "#AA3377", "#BBBBBB", "#EE7733", "#0077BB", "#009988")
  pm <- ggplot(d0, aes(X_km, Y_km, colour = fold)) +
    geom_point(size = .8) +
    geom_label(data = cen, aes(label = fold), size = 3, fill = "white", label.size = .2,
               show.legend = FALSE) +
    coord_equal() + scale_colour_manual(values = FOLD_PAL, name = "fold") +
    labs(title = "k-means CV: the 10 folds",
         subtitle = "k-means on the coordinates; each cluster is held out once (no buffer)",
         x = "Easting (km)", y = "Northing (km)") + base_theme +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.5)))
  ggsave(fig_file("fig_kmeans_cv_folds.png"), pm, width = 7, height = 6.4, dpi = 150)
  cat("fig_kmeans_cv_folds.png written\n")

  ## (4) distance from each held-out point to its nearest TRAINING point, by scheme
  ##     -- this is WHY k-means CV is harder: test points sit farther from training.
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
              data.frame(scheme = relabel("kmeans"),  dist_m = ntd(folds_kmeans)))
  med <- tapply(dd$dist_m, dd$scheme, median)
  pd <- ggplot(dd, aes(dist_m, fill = scheme, colour = scheme)) +
    geom_density(alpha = .35, linewidth = .5) +
    scale_fill_manual(values = SC_PAL, name = NULL) + scale_colour_manual(values = SC_PAL, name = NULL) +
    labs(title = "Distance from held-out points to the nearest training point",
         subtitle = sprintf("median: random %.0f m vs k-means %.0f m -- k-means CV extrapolates",
                            med[1], med[2]),
         x = "Distance to nearest training locality (m)", y = "density") + base_theme
  ggsave(fig_file("fig_kmeans_cv_distance.png"), pd, width = 8, height = 4.6, dpi = 150)
  cat("fig_kmeans_cv_distance.png written\n")
}

cat("\n== random vs k-means CV (pooled, log10) ==\n")
w <- reshape(res[, c("model", "scheme", "rmse_log10", "mae_log10")],
             idvar = "model", timevar = "scheme", direction = "wide")
print(w, row.names = FALSE)

## ===========================================================================
## QUANTILE MODELS under random vs k-means CV -- do the intervals stay CALIBRATED when we
## extrapolate? (The scorecard in 61 only covers random CV = interpolation.)
##   Quantile GP (ALD)    = 20 (fixed Matern 3/2, intercept, asymmetric Laplace, latent q)
##   GP (Gauss)           = 12 fit, q = mu + qnorm(tau) * predictive SD (incl. nugget)
##   GPBoost (Gauss)      = 15 config, same Gaussian quantiles
##   (+ the three covariate twins if 03 has run)
## Random scheme uses the first Q_RANDOM_REPS folds (= CV_REPS of 20/22/21/23 = all 10), so the
## random rows reproduce the 61 scorecard. ALD fits are the slow part (~5 s each).
## Outputs: kmeans_cv_quantile_metrics.csv, figures/fig_kmeans_cv_quantile_{loconly,cov,elements}.png
## ===========================================================================
RUN_QUANTILE  <- TRUE
Q_RANDOM_REPS <- 10L
TAU_Q <- c(lo = 0.25, hi = 0.75)
if (RUN_QUANTILE) {
  pinb <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))
  gq   <- function(mu, sd) list(lo = mu + qnorm(TAU_Q[["lo"]]) * sd, hi = mu + qnorm(TAU_Q[["hi"]]) * sd)
  ## ALD quantile GP (= 20 / 21)
  q_ald <- function(Xf) function(tr, te) {
    xs <- Xf(tr, te)
    lapply(TAU_Q, function(tau) {
      gp <- fitGPModel(gp_coords = feat(tr), cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
                       X = xs$tr, y = tr$y_log10, likelihood = QR_LIK,   # QR_LIK: 00_setup.R
                       likelihood_additional_param = tau)
      as.numeric(predict(gp, gp_coords_pred = feat(te), X_pred = xs$te,
                         predict_var = FALSE, predict_response = FALSE)$mu) })
  }
  ## Gaussian GP (= 12 / 16) -> normal quantiles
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
  q_gpb_covall <- function(tr, te) gpb_q(gpb_feat(tr, list(), "all"), tr$y_log10, feat(tr),
                                         gpb_feat(te, list(), "all"), feat(te), cfg_gpb_covall(tr))
  q_gpb_cov <- function(tr, te) {
    ctx <- gpb_feat_ctx(tr, CFG_GPB_COV$features, CFG_GPB_COV$n_pc)
    gpb_q(gpb_feat(tr, ctx, CFG_GPB_COV$features), tr$y_log10, feat(tr),
          gpb_feat(te, ctx, CFG_GPB_COV$features), feat(te), cfg_gpb_cov(tr, ctx))
  }
  ## residual conformal: the OUTER fold's config is tuned once and re-used for the inner refits
  ## (inner folds of the same scheme as the outer fold)
  q_conf <- function(pred_ppm, cfg_fun) function(tr, te) {
    cf <- cfg_fun(tr)
    mu <- log10(pred_ppm(tr, te, cf))
    r  <- unlist(lapply(inner_folds(tr, CUR$scheme), function(i) {
      a <- tr[-i, ]; b <- tr[i, ]; b$y_log10 - log10(pred_ppm(a, b, cf)) }))
    list(lo = mu + unname(quantile(r, TAU_Q[["lo"]])), hi = mu + unname(quantile(r, TAU_Q[["hi"]])))
  }
  ## boosting WITHOUT GP (= 19b): quantile-loss boosters per tau, tuned on the pinball loss
  q_qbng <- function(key) function(tr, te) {
    cq <- fold_cfg(paste0("qboost_", key, "_q"), tr, function() tune_qboost_nogp(FX_NOGP[[key]], tr, TAU_Q, folds = ifolds(tr)))
    pred_qboost_nogp(FX_NOGP[[key]], tr, te, cq) }
  ## random forests (= 19c): QRF (config per tau), RF + GP Gauss quantiles, conformal for both
  q_qrf    <- function(key) function(tr, te) pred_qrf(FX_RF[[key]], tr, te, cfg_rf(key)(tr), TAU_Q)
  q_rfgp_g <- function(key) function(tr, te) { g <- pred_rfgp(FX_RF[[key]], tr, te, cfg_rf(key)(tr), var = TRUE)
    gq(g$mu, g$sd) }
  rf_q <- function(key, lab, labgp, grp, dat) list(
    list(name = paste(lab, "(QRF)"),         grp = grp, dat = dat, fn = q_qrf(key)),
    list(name = paste(lab, "(conformal)"),   grp = grp, dat = dat, fn = q_conf(pred_rf_k(key), cfg_rf(key))),
    list(name = paste(labgp, "(Gauss)"),     grp = grp, dat = dat, fn = q_rfgp_g(key)),
    list(name = paste(labgp, "(conformal)"), grp = grp, dat = dat, fn = q_conf(pred_rfgp_k(key), cfg_rf(key))))
  ## linear models WITHOUT GP (= 19): ALD linear quantile regression and Gauss quantiles
  q_lin_ald <- function(Xf) function(tr, te) { xs <- Xf(tr, te)
    lapply(TAU_Q, function(tau) pred_lin_q(fit_lin(xs$tr, tr$y_log10, QR_LIK, tau), xs$te)) }
  q_lin_g   <- function(Xf) function(tr, te) { xs <- Xf(tr, te)
    p <- pred_lin(fit_lin(xs$tr, tr$y_log10), xs$te); gq(p$mu, p$sd) }
  QMODELS <- c(list(
    list(name = "Quantile linear (ALD)", grp = "loc", dat = model, fn = q_lin_ald(XD_trend)),
    list(name = "Linear (Gauss)",        grp = "loc", dat = model, fn = q_lin_g(XD_trend)),
    list(name = "Boosting (quantile loss)", grp = "loc", dat = model, fn = q_qbng("coords")),
    list(name = "Boosting (conformal)",     grp = "loc", dat = model, fn = q_conf(pred_bng("coords"), cfg_bng("coords"))),
    list(name = "Quantile GP (ALD)", grp = "loc", dat = model, fn = q_ald(X_int)),
    list(name = "GP (Gauss)",        grp = "loc", dat = model, fn = q_gpg(X_int)),
    list(name = "GPBoost (Gauss)",   grp = "loc", dat = model, fn = q_gpb)),
    rf_q("coords", "RF", "RF + GP", "loc", model))
  if (have_cov) QMODELS <- c(QMODELS, list(
    list(name = "Quantile GP + cov (ALD)", grp = "cov", dat = mc, fn = q_ald(X_cov)),
    list(name = "GP + cov (Gauss)",        grp = "cov", dat = mc, fn = q_gpg(X_cov)),
    list(name = "GPBoost + cov (Gauss)",   grp = "cov", dat = mc, fn = q_gpb_cov),
    list(name = "Quantile linear + cov (ALD)", grp = "cov", dat = mc, fn = q_lin_ald(XD_cov)),
    list(name = "Linear + cov (Gauss)",        grp = "cov", dat = mc, fn = q_lin_g(XD_cov)),
    list(name = "Boosting + cov (quantile loss)", grp = "cov", dat = mc, fn = q_qbng("cov")),
    list(name = "Boosting + cov (conformal)",     grp = "cov", dat = mc, fn = q_conf(pred_bng("cov"), cfg_bng("cov")))),
    rf_q("cov", "RF + cov", "RF + GP + cov", "cov", mc))
  if (have_cov && !is.null(CFG_GPB_COVALL)) QMODELS <- c(QMODELS, list(
    list(name = "GPBoost + cov (all) (Gauss)", grp = "cov", dat = mc, fn = q_gpb_covall)))

  ## ---- co-located elements (= the quantile section of 30) ------------------------
  ## conformal: out-of-fold residuals from inner folds of the TRAINING fold, SAME scheme as the
  ## outer fold (random -> random INNER_K-fold as in 30; k-means -> k-means clusters of the training
  ## data), so under k-means CV the residuals are also extrapolation residuals.
  if (have_el) {
    X_el  <- function(tr, te) { st <- EL$lin_stats(tr); list(tr = EL$Xlin(tr, st), te = EL$Xlin(te, st)) }
    q_gpb_el <- function(tr, te) gpb_q(EL$ftree(tr), tr$y_log10, feat(tr), EL$ftree(te), feat(te), cfg_gpb_el(tr))
    ## nested: trees AND rounds tuned per tau on the pinball loss (tune_qboost), inner folds of the
    ## same scheme as the outer fold, on the fold's training rows (cache shared with 30)
    cfg_qb_el <- function(tr) fold_cfg("qboost_elements_q", tr, function()
      tune_qboost(EL$ftree(tr), tr$y_log10, TAU_Q, folds = ifolds(tr)))
    q_qboost_el <- function(tr, te) { cq <- cfg_qb_el(tr)
      setNames(lapply(names(TAU_Q), function(nm) {
        b <- gpboost(data = EL$ftree(tr), label = tr$y_log10, nrounds = cq[[nm]]$nrounds,
                     params = cq[[nm]]$params, verbose = 0)
        on.exit(try(b$finalize(), silent = TRUE), add = TRUE)
        pred_vec(predict(b, data = EL$ftree(te))) }), names(TAU_Q)) }
    QMODELS <- c(QMODELS, list(
      list(name = "GP + elements (Gauss)",               grp = "el", dat = mel, fn = q_gpg(X_el)),
      list(name = "GPBoost + elements (Gauss)",          grp = "el", dat = mel, fn = q_gpb_el),
      list(name = "Boosting + elements (quantile loss)", grp = "el", dat = mel, fn = q_qboost_el),
      list(name = "Boosting + elements (conformal)",     grp = "el", dat = mel, fn = q_conf(pred_boost_el, cfg_bst_el)),
      list(name = "GPBoost + elements (conformal)",      grp = "el", dat = mel, fn = q_conf(pred_gpboost_el, cfg_gpb_el)),
      list(name = "Quantile linear + elements (ALD)",    grp = "el", dat = mel, fn = q_lin_ald(XD_el)),
      list(name = "Linear + elements (Gauss)",           grp = "el", dat = mel, fn = q_lin_g(XD_el))),
      rf_q("elements", "RF + elements", "RF + GP + elements", "el", mel))
  }
  if (!is.null(KM_ONLY)) QMODELS <- Filter(function(m) grepl(KM_ONLY, m$name), QMODELS)

  run_cv_q <- function(folds, dat, fn) {
    out <- data.frame()
    for (r in sort(unique(folds$rep_id))) {
      CUR <<- list(scheme = folds$scheme[1], rep = r)
      fr <- folds[folds$rep_id == r, ]
      tr <- dat[dat$CLUSTER_ID %in% fr$CLUSTER_ID[fr$role == "train"], ]
      te <- dat[dat$CLUSTER_ID %in% fr$CLUSTER_ID[fr$role == "test"],  ]
      if (nrow(te) == 0 || nrow(tr) < 20) next
      q <- tryCatch(fn(tr, te), error = function(e) { message("  fold ", r, ": ", conditionMessage(e)); NULL })
      if (is.null(q)) next
      out <- rbind(out, data.frame(rep_id = r, CLUSTER_ID = te$CLUSTER_ID, y = te$y_log10, lo = q$lo, hi = q$hi))
    }
    out
  }
  fr_random_q <- folds_random[folds_random$rep_id %in% head(sort(unique(folds_random$rep_id)), Q_RANDOM_REPS), ]
  qres <- data.frame(); qheld <- data.frame()
  cat("\n== quantile models: random vs k-means CV ==\n")
  for (m in QMODELS) for (sc in SCHEMES) {
    t0 <- Sys.time()
    d  <- run_cv_q(if (sc == "random") fr_random_q else folds_kmeans, m$dat, m$fn)
    if (!nrow(d)) next
    qheld <- rbind(qheld, cbind(model = m$name, grp = m$grp, scheme = sc, d, stringsAsFactors = FALSE))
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
  if (!is.null(KM_ONLY) && nrow(qres) && file.exists(out_file("kmeans_cv_quantile_metrics.csv"))) {   # keep the other rows
    q0 <- read.csv(out_file("kmeans_cv_quantile_metrics.csv")); qres <- rbind(q0[!q0$model %in% qres$model, names(qres)], qres) }
  if (nrow(qres)) write.csv(qres, out_file("kmeans_cv_quantile_metrics.csv"), row.names = FALSE)
  write_heldout(qheld, "kmeans_cv_quantile_heldout_predictions.csv")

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
               plot_annotation(title = sprintf("Quantile models under random vs k-means CV -- %s", grouplab),
                 subtitle = sprintf("random: %d folds; k-means: %d clusters of the coordinates, one held out per fold",
                                    length(unique(fr_random_q$rep_id)), length(unique(folds_kmeans$rep_id))),
                 theme = theme(plot.title = element_text(face = "bold", size = 12),
                               plot.subtitle = element_text(size = 9, colour = "#6b6b6b"))) &
               theme(legend.position = "bottom"),
             width = 11, height = 0.55 * length(ord) * 2 + 4.5, dpi = 150)
      cat(file, "written\n")
    }
    qfig(qres[qres$grp == "loc", ], "fig_kmeans_cv_quantile_loconly.png", "location-only models")
    qfig(qres[qres$grp == "cov", ], "fig_kmeans_cv_quantile_cov.png",     "covariate models")
    if (any(qres$grp == "el")) {
      ref <- qres[qres$model == "GP (Gauss)", ]; ref$model <- "GP, coords only (Gauss)"; ref$grp <- "el"
      qfig(rbind(qres[qres$grp == "el", ], ref), "fig_kmeans_cv_quantile_elements.png",
           "co-located elements (GP coords-only as reference)")
    }
  }
}

suppressWarnings(rm(KM_ONLY, envir = globalenv()))   # KM_ONLY applies to this run only
