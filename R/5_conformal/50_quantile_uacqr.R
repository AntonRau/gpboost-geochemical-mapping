## 50_quantile_uacqr.R -- uncertainty-aware conformal intervals for the ALD quantile GP
## and the ALD quantile GPBoost (location only, + terrain/Sentinel covariates, + co-located elements).
##
## Why: the raw ALD interval [q25(x), q75(x)] is built from the two predicted quartiles only. Far
## from data both fall back to their intercepts and ignore the GP's uncertainty, so the interval
## shrinks instead of widening (extrapolation: coverage falls far below 50 %). Nava & Sigrist (2026, Sec. 2.5,
## App. E) build intervals with the uncertainty-aware CQR of Rossellini et al. (2024):
##
##   C(x) = [ q25(x) - t * s25(x),  q75(x) + t * s75(x) ]
##
## s(x) = posterior SD of the latent quantile at x (large far from data), t = one constant chosen on a
## calibration set so that the interval reaches its nominal 50 % coverage there. For comparison also
## standard CQR (s = 1, constant widening) and the raw ALD interval.
##
## Calibration inside every outer fold, so the outer test points never touch it (CAL_METHOD):
##   "cvplus" (default since 19 Nov 2026): cross-conformal calibration (CV+, Barber et al. 2021). The quantile
##            models are fitted to ALL training rows of the outer fold, as every other model of the pipeline;
##            the training rows are split into the INNER_K inner folds of the outer fold's scheme (random folds,
##            or k-means clusters of the training coordinates), each inner fold is left out once, the models
##            are refitted on the others and score it; t = conformal quantile of all training-row scores.
##            Quantile GPBoost: the boosting settings are tuned once per outer fold and quartile on all
##            training rows and reused for the inner refits (as for the map t). Cost: 1 + INNER_K fits per
##            fold instead of 1, small next to the tuning (NUM_TRY_QGPB x INNER_K boosting fits per quartile).
##   "split"  (until 19 Nov 2026): outer training rows -> proper training (fit, 1 - CAL_FRAC) + calibration
##            (t, CAL_FRAC = 25 %); calibration = whole inner folds of the same scheme (cal_split() in
##            functions/cv_folds.R), so under k-means only 2-4 clusters fixed t.
## Same outer folds as 20/21 (random 10-fold) and 40 (k-means 10-fold); likelihood = QR_LIK.
##
## Quantile GPBoost (ALD): trees (coordinates, or coordinates + 3 in-fold covariate PCs as in 18/23)
## + Matern GP with the same QR_LIK likelihood, one booster per tau (nu: QGB_SHAPE, estimated by default). As in 22/23 the GP covariance
## is estimated once (here: intercept ALD GP on the proper training rows of the fold) and then held
## fixed while the trees are boosted. The boosting settings (learning rate, depth, leaves, min data,
## L2, bagging AND the number of rounds) are TUNED per fold and per tau (tune_qgpb in functions/tuning.R):
## random search over PARAM_GRID on the pinball loss of the latent quantile, by inner CV on the PROPER
## TRAINING rows only (inner folds of the outer fold's scheme), so neither the calibration rows nor the
## outer test rows are used for tuning; cached in nested_tuning/qgpb_<grp>_<tau>_*. s = posterior SD of the
## GP part only (the trees carry no uncertainty), so UA-CQR widens where the GP is uncertain.
##
## Co-located elements (INCLUDE_ELEMENTS, family "elements"): the ALD counterparts of 30 --
##   Quantile GP + elements (ALD)      intercept + standardised log10 elements (as GP + elements in 30)
##   Quantile GPBoost + elements (ALD) trees on coordinates + raw elements (as GPBoost + elements in 30)
## The elements are known at every held-out point (CV only, no map); for them k-means CV means
## "far from other samples", not unsampled ground.
##
## Linear models WITHOUT GP (INCLUDE_LINEAR, family "lin"): ALD linear quantile regression (= 19, fit_lin) on
##   the coordinates trend / + cov / + elements. They have no latent uncertainty, so s = 1 and
##   uncertainty-aware CQR coincides with CQR (both rows are written).
##
## RUN_FAMILIES selects what is (re)fitted: "gp", "gpboost" (location + cov), "elements" and / or "lin";
## e.g. RUN_FAMILIES <- "elements" before source() adds the element rows to the existing CSVs
## without refitting the other models.
##
## Evaluation: same outer folds, pooled metrics and log10 scale as 20 / 21 / 40. With CAL_METHOD = "split" the ALD
## GPs are fitted on the proper-training part only (75 % of each outer training set), so the "raw ALD" row then
## differs slightly from 20 / 40; with "cvplus" they use all training rows. The CSVs carry the column cal.
##
## Maps (MAKE_MAP): ALD + uncertainty-aware CQR vs Gauss, 2 x 3, for the quantile GP, GPBoost and
## GPBoost + cov (MAP_T_METHOD = "cross", default: fitted on all localities, t by leave-one-cluster-out
## cross-conformal calibration over the k-means clusters; see the map section; shared colour scales).
## The raw ALD bounds stay in the grid CSVs.
## RUN_CV = FALSE skips the cross-validation and only draws the maps. RUN_MODELS (regex on the model names, with
## RUN_FAMILIES) refits only those models; the rows of the others are kept. MAKE_MAP = FALSE skips the maps;
## MAP_AFTER_CV = FALSE makes a map only if its grid CSV is missing (its t is cross-conformal anyway).
## OUTER_SUBSET (indices into the 20 outer folds) restricts the CV, for test runs only. N_WORKERS > 1 runs the
## model x fold jobs in parallel (single-threaded gpboost per worker; progress in
## results/5_conformal/quantile_uacqr_progress.log; a crashed worker only costs its job). Finished
## jobs are cached in results/5_conformal/_jobs_<settings>/ until the run completes, so an aborted
## run resumes. RUN_CV, RUN_FAMILIES, MAP_FAMILIES, MAP_T_METHOD, N_CAL_SPLITS, MAP_REFIT and
## N_WORKERS can be set before source(); they apply to that run only (removed at the end).
## MAP_FAMILIES (default all) selects the maps: any of "gp", "gpboost", "gpboost_cov".
## MAP_T_METHOD: "cross" (default) = leave-one-cluster-out cross-conformal t, map from a full-data fit;
##   "splits" = median t over N_CAL_SPLITS k-means calibration splits (N_CAL_SPLITS = 1: the single split
##   used up to 1 Nov), map from the fit of split 1.
## MAP_REFIT = TRUE recomputes the map grids (and t) although the grid CSVs exist; with RUN_CV <- FALSE this
## redoes only the maps (R/tools/uacqr_maps.sh runs that on Euler, one job per element).
##
## Outputs: quantile_gp_uacqr_heldout_predictions.csv (one row per model x scheme x method x point)
##          quantile_gp_uacqr_metrics.csv             (pinball, P(y<=lo), P(y<=hi), coverage, width, crossing)
##          quantile_gp_uacqr_prediction_grid.csv, quantile_gpboost_uacqr_prediction_grid.csv
##                                                    (maps: raw + adjusted bounds, latent SDs, t, t_method,
##                                                     t_boot05 / t_boot95 = 90 % cluster-bootstrap interval of t)
##          <family>_uacqr_map_scores.csv             ("cross": one conformity score per locality)
##          <family>_uacqr_map_t.csv                  (t, bootstrap interval, leave-one-cluster-out range, per cluster)
##          <family>_uacqr_map_t_splits.csv           ("splits": the per-split t behind the map t)

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/elements.R")
source("functions/tuning.R")          # tune_qgpb, tune_folds, nested_cfg

TAU_LO <- 0.25; TAU_HI <- 0.75; NOMINAL <- TAU_HI - TAU_LO
Q_RANDOM_REPS <- 10L          # = 20 / 21 / 40 (all 10 random folds)
## CAL_FRAC (share of the outer training rows used for calibration) and cal_split(): functions/cv_folds.R
INCLUDE_COV   <- TRUE         # also the quantile GP + terrain + Sentinel (= 21)
if (!exists("MAKE_MAP")) MAKE_MAP <- TRUE   # grid surfaces + fig11_quantile_surfaces_uacqr.png (location-only model)
INCLUDE_GPBOOST <- TRUE       # also the ALD quantile GPBoost (+ cov if INCLUDE_COV)
INCLUDE_ELEMENTS <- TRUE      # also the ALD quantile GP / GPBoost with the co-located elements (family "elements")
if (!exists("RUN_FAMILIES")) RUN_FAMILIES <- c("gp", "gpboost", "elements", "lin")   # model families (re)fitted in this run
QGB_SHAPE   <- if (is.null(FIX_NU)) "estimate" else "fixed"     # quantile GPBoost Matern smoothness nu: "estimate" (matern_estimate_shape in the
                              #   one-off ALD GP g0, then held fixed while boosting) | "fixed" (nu = MATERN_SHAPE)
NU_RANGE    <- c(0.5, 2.5)    # the estimated nu is clamped to this range (a near-zero nu crashed gpboost in 22)
QGB_SNAP_NU <- TRUE           # ... and snapped to the nearest half-integer (0.5 / 1.5 / 2.5): closed-form Matern
                              #   kernels; any other nu needs the Bessel kernel, which is slow and rebuilt every
                              #   boosting round. nu_hat (raw) and nu_used are logged in quantile_gpboost_uacqr_shape.csv
## quantile GPBoost boosting settings: tuned per fold and tau (tune_qgpb), nothing fixed
if (!exists("N_WORKERS")) N_WORKERS <- 1L   # > 1: folds in parallel (e.g. N_WORKERS <- parallel::detectCores() - 1)
if (!exists("RUN_CV")) RUN_CV <- TRUE   # FALSE: skip the CV (uses the existing CSVs) and only redraw the map
if (!exists("CAL_METHOD")) CAL_METHOD <- "cvplus"   # calibration of the CV: "cvplus" (inner refits) | "split" (75 / 25)
CAL_METHOD <- match.arg(CAL_METHOD, c("cvplus", "split"))
if (!exists("RUN_MODELS")) RUN_MODELS <- NULL      # regex on the model names: refit only these
if (!exists("MAP_AFTER_CV")) MAP_AFTER_CV <- TRUE  # FALSE: a map is (re)made only if its grid CSV is missing
if (!exists("OUTER_SUBSET")) OUTER_SUBSET <- NULL  # test runs: indices of the outer folds to run
if (!exists("MAP_T_METHOD")) MAP_T_METHOD <- "cross"   # map t: "cross" (leave-one-cluster-out cross-conformal) | "splits"
if (!exists("N_CAL_SPLITS")) N_CAL_SPLITS <- 10L   # "splits" only: map t = median over this many k-means calibration splits
N_BOOT_T <- 2000L                                  # cluster-bootstrap replicates for the interval of the map t
if (!exists("MAP_REFIT")) MAP_REFIT <- FALSE   # TRUE: refit the map models and recompute t even if the grid CSVs exist
                                               #   (maps only, without the CV: RUN_CV <- FALSE; MAP_REFIT <- TRUE; source(...), or R/tools/uacqr_maps.sh)
if (!exists("QR_LIK")) QR_LIK <- "quantile_regression_tkc"
cat(sprintf("UA-CQR for the ALD quantile GP | likelihood = %s | calibration of the CV: %s\n", QR_LIK,
            if (CAL_METHOD == "cvplus") sprintf("cross-conformal, %d inner folds of the training rows", INNER_K) else
              sprintf("split, %.0f %% of the training rows", 100 * CAL_FRAC)))

feat <- function(df) as.matrix(df[, c("X_km", "Y_km")])
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

## ---- data + design matrices (intercept as in 20, standardised covariates as in 21) ------------
dat_loc <- model
dat_cov <- if (INCLUDE_COV) add_cov_localities(model) else NULL
X_int <- function(tr, te_list) c(list(tr = make_X(tr)), lapply(te_list, make_X))
X_cov <- function(tr, te_list) { st <- cov_stats(tr)
  c(list(tr = make_Xcov(tr, st$center, st$scale)), lapply(te_list, function(d) make_Xcov(d, st$center, st$scale))) }
MODELS <- list(list(name = "Quantile GP (ALD)", grp = "loc", fam = "gp", dat = dat_loc, Xf = X_int))
if (INCLUDE_COV) MODELS <- c(MODELS, list(
  list(name = "Quantile GP + cov (ALD)", grp = "cov", fam = "gp", dat = dat_cov, Xf = X_cov)))
if (INCLUDE_GPBOOST) {          # booster features: ctx() fitted on the proper training rows
  MODELS <- c(MODELS, list(list(name = "Quantile GPBoost (ALD)", grp = "loc", fam = "gpboost",
    dat = dat_loc, ctx = function(tr) list(), Ff = function(d, ctx) feat(d))))
  if (INCLUDE_COV) MODELS <- c(MODELS, list(list(name = "Quantile GPBoost + cov (ALD)", grp = "cov",
    fam = "gpboost", dat = dat_cov, ctx = function(tr) gpb_feat_ctx(tr, COV_FEATURES, COV_N_PC),   # the run's tree features
    Ff = function(d, ctx) gpb_feat(d, ctx, COV_FEATURES))))
}
if (INCLUDE_ELEMENTS && file.exists(RAW_CSV)) {   # elements as in 30 (functions/elements.R)
  EL <- elements_data(model)
  X_el <- function(tr, te_list) { st <- EL$lin_stats(tr)
    c(list(tr = EL$Xlin(tr, st)), lapply(te_list, function(d) EL$Xlin(d, st))) }
  MODELS <- c(MODELS, list(
    list(name = "Quantile GP + elements (ALD)", grp = "el", fam = "gp", run = "elements",
         dat = EL$me, Xf = X_el),
    list(name = "Quantile GPBoost + elements (ALD)", grp = "el", fam = "gpboost", run = "elements",
         dat = EL$me, ctx = function(tr) list(), Ff = function(d, ctx) EL$ftree(d))))
}
INCLUDE_LINEAR <- TRUE        # linear quantile regression without GP (family "lin", = 19)
if (INCLUDE_LINEAR) {
  X_trend <- function(tr, te_list) { st <- coord_stats(tr)
    c(list(tr = make_Xtrend(tr, st)), lapply(te_list, make_Xtrend, st = st)) }
  MODELS <- c(MODELS, list(list(name = "Quantile linear (ALD)", grp = "loc", fam = "lin", dat = dat_loc, Xf = X_trend)))
  if (INCLUDE_COV) MODELS <- c(MODELS, list(
    list(name = "Quantile linear + cov (ALD)", grp = "cov", fam = "lin", dat = dat_cov, Xf = X_cov)))
  if (INCLUDE_ELEMENTS && file.exists(RAW_CSV)) MODELS <- c(MODELS, list(
    list(name = "Quantile linear + elements (ALD)", grp = "el", fam = "lin", dat = EL$me, Xf = X_el)))
}
## family used by RUN_FAMILIES: "elements" for the GP / GPBoost element models, else the model type
MODELS <- Filter(function(m) (if (is.null(m$run)) m$fam else m$run) %in% RUN_FAMILIES, MODELS)
if (!is.null(RUN_MODELS)) MODELS <- Filter(function(m) grepl(RUN_MODELS, m$name), MODELS)
cat("models:", paste(vapply(MODELS, `[[`, "", "name"), collapse = " | "), "\n")

## ---- outer folds -----------------------------------------------------------------------------
## both schemes from functions/cv_folds.R (via 02_load_data.R): random and k-means 10-fold
rs <- scheme_folds(splits, "random"); km <- scheme_folds(splits, "kmeans")
OUTER <- c(
  lapply(head(sort(unique(rs$rep_id)), Q_RANDOM_REPS), function(r) list(scheme = "random", rep = r,
         train = rs$CLUSTER_ID[rs$rep_id == r & rs$role == "train"],
         test  = rs$CLUSTER_ID[rs$rep_id == r & rs$role == "test"])),
  lapply(sort(unique(km$rep_id)), function(r) list(scheme = "kmeans", rep = r,
         train = km$CLUSTER_ID[km$rep_id == r & km$role == "train"],
         test  = km$CLUSTER_ID[km$rep_id == r & km$role == "test"])))
## calibration split of the outer training rows: cal_split(df, scheme) in functions/cv_folds.R
## (whole inner folds of the same scheme, reproducible per fold)

if (!is.null(OUTER_SUBSET)) OUTER <- OUTER[OUTER_SUBSET]       # test runs only
cat(sprintf("outer folds: %d\n", length(OUTER)))

## ---- conformal adjustment t from calibration points (Romano et al. 2019; Rossellini et al. 2024) ---
## score = how far y lies outside [lo, hi], in units of s (UA-CQR) or absolute (CQR); t = the
## finite-sample (1 - alpha) quantile of the scores, here alpha = 0.5 (nominal 50 % interval)
t_of_scores <- function(e) {                       # the same quantile, from precomputed scores
  lev <- min(1, ceiling((length(e) + 1) * NOMINAL) / length(e))
  as.numeric(quantile(e, lev, type = 1))
}
t_hat <- function(y, qlo, qhi, slo = 1, shi = 1) {
  e   <- pmax((qlo - y) / slo, (y - qhi) / shi)
  lev <- min(1, ceiling((length(y) + 1) * NOMINAL) / length(y))
  as.numeric(quantile(e, lev, type = 1))
}

## ---- quartiles of one model: latent q and posterior SD s on the calibration + test rows ------
## linear quantile regression (no GP): q = X beta, no latent uncertainty -> s = 1 (UA-CQR = CQR)
lin_quartiles <- function(m, tr, ca, te) {
  xs <- m$Xf(tr, list(ca = ca, te = te))
  lapply(c(lo = TAU_LO, hi = TAU_HI), function(tau) {
    f  <- fit_lin(xs$tr, tr$y_log10, QR_LIK, tau)
    pr <- function(X) list(q = pred_lin_q(f, X), s = rep(1, nrow(X)))
    list(ca = pr(xs$ca), te = pr(xs$te))
  })
}
## quantile GP: two ALD GPs (intercept or linear covariates), latent posterior mean and SD
gp_quartiles <- function(m, tr, ca, te) {
  xs <- m$Xf(tr, list(ca = ca, te = te))
  lapply(c(lo = TAU_LO, hi = TAU_HI), function(tau) {
    gp <- fitGPModel(gp_coords = feat(tr), cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
                     X = xs$tr, y = tr$y_log10, likelihood = QR_LIK,
                     likelihood_additional_param = tau)
    pr <- function(d, X) { p <- predict(gp, gp_coords_pred = feat(d), X_pred = X,
                                        predict_var = TRUE, predict_response = FALSE)
      list(q = as.numeric(p$mu), s = sqrt(pmax(as.numeric(p$var), 1e-12))) }
    list(ca = pr(ca, xs$ca), te = pr(te, xs$te))
  })
}
## quantile GPBoost: GP covariance from an intercept ALD GP g0 on the proper training rows, then frozen;
## q = trees + GP posterior mean (latent), s = posterior SD of the GP part.
## QGB_SHAPE = "estimate": g0 uses cov_function = "matern_estimate_shape", so variance, range AND the
## smoothness nu are estimated once; the booster's GP is then a Matern with that nu (cov_fct_shape),
## held fixed together with variance and range (train_gp_model_cov_pars = FALSE); nu is clamped to
## NU_RANGE and (QGB_SNAP_NU) snapped to the nearest half-integer. If the shape estimate fails, the
## fold falls back to nu = MATERN_SHAPE (logged as "fallback").
SHAPE_LOG <- data.frame()
## cfg_override = list(lo = <cfg>, hi = <cfg>) skips the tuning and boosts with those settings (map step:
## the settings tuned on the first calibration split are reused for the other splits); the settings used
## are returned as $lo$cfg / $hi$cfg.
## tune_only = "lo" or "hi": only the tuning of that quartile (cached by nested_cfg), no boosting / prediction --
## the CV+ prefill below runs the two quartiles of every fold as separate parallel jobs.
gpb_quartiles <- function(m, tr, ca, te, tag = list(model = m$name, scheme = NA, rep = NA), cfg_override = NULL,
                          tune_only = NULL) {
  ctx <- m$ctx(tr)
  nms <- if (is.null(tune_only)) c("lo", "hi") else tune_only
  setNames(lapply(nms, function(nm) { tau <- if (nm == "lo") TAU_LO else TAU_HI
    fit_g0 <- function(cf) {
      args <- list(gp_coords = feat(tr), cov_function = cf, X = make_X(tr), y = tr$y_log10,
                   likelihood = QR_LIK, likelihood_additional_param = tau)
      if (cf == "matern") args$cov_fct_shape <- MATERN_SHAPE
      do.call(fitGPModel, args)
    }
    nu_hat <- NA_real_; status <- "fixed"; nu <- MATERN_SHAPE
    use_nu <- function(h) { v <- min(max(h, NU_RANGE[1]), NU_RANGE[2])
      if (QGB_SNAP_NU) c(0.5, 1.5, 2.5)[which.min(abs(c(0.5, 1.5, 2.5) - v))] else v }
    g0 <- NULL
    if (QGB_SHAPE == "estimate") {
      g0 <- tryCatch(fit_g0("matern_estimate_shape"), error = function(e) NULL)
      cp <- if (!is.null(g0)) g0$get_cov_pars() else NULL
      if (is.matrix(cp)) cp <- cp[1, ]
      nu_hat <- if (!is.null(cp)) as.numeric(cp[grepl("shape|smooth", names(cp), ignore.case = TRUE)][1]) else NA_real_
      if (is.finite(nu_hat)) {
        nu <- use_nu(nu_hat); status <- "estimated"
        cp <- as.numeric(cp[!grepl("shape|smooth", names(cp), ignore.case = TRUE)])      # variance, range
      } else { g0 <- NULL; status <- "fallback" }
    }
    if (is.null(g0)) { g0 <- fit_g0("matern"); cp <- g0$get_cov_pars(); if (is.matrix(cp)) cp <- cp[1, ]
                       cp <- as.numeric(cp) }
    SHAPE_LOG <<- rbind(SHAPE_LOG, data.frame(model = tag$model, scheme = tag$scheme, rep = tag$rep,
                        tau = tau, nu_hat = nu_hat, nu_used = nu, status = status))
    gpm <- GPModel(gp_coords = feat(tr), cov_function = "matern", cov_fct_shape = nu,
                   likelihood = QR_LIK, likelihood_additional_param = tau)
    gpm$set_optim_params(params = list(init_cov_pars = cp))
    ## boosting settings tuned on the proper training rows (pinball loss, inner folds of the scheme)
    rep_id <- if (is.na(tag$rep)) 99L else tag$rep                         # 99 = map fit
    cfg <- if (!is.null(cfg_override)) cfg_override[[nm]] else
      nested_cfg(sprintf("qgpb_%s_%s_%s", m$grp, nm, sub("^quantile_regression_?", "", QR_LIK)),
                 tag$scheme, rep_id, tr$CLUSTER_ID,
                 function() tune_qgpb(m$Ff(tr, ctx), tr$y_log10, feat(tr), tau, nu, cp,
                                      folds = tune_folds(tr, tag$scheme)))
    if (!is.null(tune_only)) return(list(cfg = cfg))
    prm <- cfg$params; if (!is.null(TUNE_THREADS)) prm$num_threads <- TUNE_THREADS
    bst <- gpboost(data = m$Ff(tr, ctx), label = tr$y_log10, gp_model = gpm,
                   nrounds = cfg$nrounds, params = prm, verbose = 0)
    pr <- function(d) { p <- predict(bst, data = m$Ff(d, ctx), gp_coords_pred = feat(d),
                                     predict_var = TRUE, pred_latent = TRUE)
      list(q = as.numeric(p$fixed_effect + p$random_effect_mean),
           s = sqrt(pmax(as.numeric(p$random_effect_cov), 1e-12))) }
    out <- list(ca = pr(ca), te = pr(te), cfg = cfg)
    try(bst$finalize(), silent = TRUE); rm(bst, g0); invisible(gc(FALSE))   # free the C++ handles
    out
  }), nms)
}
write_shape_log <- function() if (nrow(SHAPE_LOG)) {
  f <- out_file("quantile_gpboost_uacqr_shape.csv")
  L <- SHAPE_LOG
  if (file.exists(f)) { L0 <- read.csv(f); L0 <- L0[L0$scheme %in% c("random", "kmeans", "map"), ]   # keep entries not refitted in this run
    L <- rbind(L0[!paste(L0$model, L0$scheme) %in% paste(L$model, L$scheme), names(L)], L) }
  write.csv(L, f, row.names = FALSE)
  s <- L[L$scheme %in% unique(SHAPE_LOG$scheme), ]
  cat(sprintf("quantile GPBoost nu (QGB_SHAPE = %s): raw estimate median %.2f (range %.2f-%.2f); nu used: %s | %s\n",
      QGB_SHAPE, median(s$nu_hat, na.rm = TRUE), min(s$nu_hat, na.rm = TRUE), max(s$nu_hat, na.rm = TRUE),
      paste(names(table(s$nu_used)), table(s$nu_used), sep = " x", collapse = ", "),
      paste(names(table(s$status)), table(s$status), sep = " ", collapse = ", ")))
}

## ---- one fold: quartile models, calibration scores, intervals at the outer test rows -------------
quartiles_of <- function(m, tr, ca, te, tag, cfg = NULL)
  if (m$fam == "gpboost") gpb_quartiles(m, tr, ca, te, tag, cfg) else
  if (m$fam == "lin") lin_quartiles(m, tr, ca, te) else gp_quartiles(m, tr, ca, te)
fit_pred <- function(m, fo) {
  tr_all <- m$dat[m$dat$CLUSTER_ID %in% fo$train, ]
  te     <- m$dat[m$dat$CLUSTER_ID %in% fo$test, ]
  tag    <- list(model = m$name, scheme = fo$scheme, rep = fo$rep)
  if (CAL_METHOD == "split") {          # fit on the proper training rows, scores on the calibration rows
    ic <- cal_split(tr_all, fo$scheme); ca <- tr_all[ic, ]
    pq <- quartiles_of(m, tr_all[!ic, ], ca, te, tag)
    yc <- ca$y_log10
    cal <- list(lo = pq$lo$ca, hi = pq$hi$ca); tst <- list(lo = pq$lo$te, hi = pq$hi$te)
  } else {                              # CV+: final fit on ALL training rows, scores from the inner refits
    full <- quartiles_of(m, tr_all, te[1, , drop = FALSE], te, tag)          # gpboost: tuned here (or cached)
    cfg  <- if (m$fam == "gpboost") list(lo = full$lo$cfg, hi = full$hi$cfg) else NULL
    n    <- nrow(tr_all)
    cal  <- list(lo = list(q = rep(NA_real_, n), s = rep(NA_real_, n)), hi = list(q = rep(NA_real_, n), s = rep(NA_real_, n)))
    for (ev in inner_folds(tr_all, fo$scheme)) {   # inner folds of the outer fold's scheme (as for the tuning)
      qj <- quartiles_of(m, tr_all[-ev, , drop = FALSE], tr_all[ev, , drop = FALSE], tr_all[ev[1], , drop = FALSE],
                         list(model = m$name, scheme = "inner", rep = fo$rep), cfg)   # same boosting settings
      for (nm in c("lo", "hi")) { cal[[nm]]$q[ev] <- qj[[nm]]$ca$q; cal[[nm]]$s[ev] <- qj[[nm]]$ca$s }
      rm(qj); invisible(gc(FALSE))
    }
    if (anyNA(cal$lo$q) || anyNA(cal$hi$q)) stop("CV+: training rows without a calibration score")
    yc  <- tr_all$y_log10
    tst <- list(lo = full$lo$te, hi = full$hi$te)
  }
  n_c   <- length(yc)
  t_cqr <- t_hat(yc, cal$lo$q, cal$hi$q)
  t_ua  <- t_hat(yc, cal$lo$q, cal$hi$q, cal$lo$s, cal$hi$s)
  qlo <- tst$lo$q; qhi <- tst$hi$q; slo <- tst$lo$s; shi <- tst$hi$s
  base <- data.frame(model = m$name, grp = m$grp, scheme = fo$scheme, rep = fo$rep,
                     CLUSTER_ID = te$CLUSTER_ID, y = te$y_log10, se_lo = slo, se_hi = shi,
                     n_cal = n_c, cal = CAL_METHOD)
  rbind(cbind(base, method = "raw ALD",        t = 0,     lo = qlo,               hi = qhi),
        cbind(base, method = "CQR",            t = t_cqr, lo = qlo - t_cqr,       hi = qhi + t_cqr),
        cbind(base, method = "uncertainty-aware CQR", t = t_ua, lo = qlo - t_ua * slo, hi = qhi + t_ua * shi))
}

## ---- run all folds ------------------------------------------------------------------------
t0 <- Sys.time()
if (RUN_CV) {
## one job = one model x one outer fold; returns its predictions + its nu-log rows.
## Every finished job is saved in JOB_DIR (named after the settings), so an aborted or crashed run
## resumes where it stopped; the folder is removed when all jobs are done.
JOBS <- expand.grid(f = seq_along(OUTER), m = seq_along(MODELS))
run_job <- function(i) {
  SHAPE_LOG <<- data.frame()
  m <- MODELS[[JOBS$m[i]]]; fo <- OUTER[[JOBS$f[i]]]; t1 <- Sys.time()
  r <- tryCatch(fit_pred(m, fo), error = function(e) structure(conditionMessage(e), class = "failed"))
  msg <- sprintf("  %-34s %-7s rep %2d %s (%.1f min)", m$name, fo$scheme, as.integer(fo$rep),
                 if (inherits(r, "failed")) paste("FAILED:", r) else "done",
                 as.numeric(difftime(Sys.time(), t1, units = "mins")))
  list(P = if (inherits(r, "failed")) NULL else r,
       log = if (nrow(SHAPE_LOG)) SHAPE_LOG[SHAPE_LOG$scheme != "inner", , drop = FALSE] else SHAPE_LOG, msg = msg)
}
settings_id <- function() { f <- tempfile(); writeLines(c(QR_LIK, QGB_SHAPE, QGB_SNAP_NU, NU_RANGE, "qgpb-tuned",
  NUM_TRY_NESTED, NUM_TRY_QGPB, unlist(PARAM_GRID), CAL_FRAC, CAL_METHOD, INNER_K, CV_K, "kmeans",
  TAU_LO, TAU_HI, Q_RANDOM_REPS), f); substr(unname(tools::md5sum(f)), 1, 8) }
JOB_DIR <- file.path(dirname(out_file("quantile_gp_uacqr_metrics.csv")), paste0("_jobs_", settings_id()))
dir.create(JOB_DIR, showWarnings = FALSE, recursive = TRUE)
job_file <- function(i) file.path(JOB_DIR, sprintf("%s_%s_rep%02d.rds",
  gsub("[^A-Za-z0-9]+", "_", MODELS[[JOBS$m[i]]]$name), OUTER[[JOBS$f[i]]]$scheme, as.integer(OUTER[[JOBS$f[i]]]$rep)))
job_marker <- function(i) sub("\\.rds$", ".started", job_file(i))
run_job_cached <- function(i, plog = NULL) {          # marker while running -> result file when done
  f <- job_file(i); if (file.exists(f)) return(readRDS(f))
  cat("", file = job_marker(i)); out <- run_job(i); saveRDS(out, f); unlink(job_marker(i))
  if (!is.null(plog)) cat(out$msg, "\n", file = plog, append = TRUE)
  out
}
## parallel workers with the session's settings (the same set-up as the CV loop below)
start_workers <- function(n_w) {
  library(parallel); cl <- NULL
  while (is.null(cl) && n_w >= 1) {
    cl <- tryCatch(makeCluster(n_w, setup_strategy = "sequential", setup_timeout = 600),
                   error = function(e) { message("cluster start-up with ", n_w, " workers failed (", conditionMessage(e), ")"); NULL })
    if (is.null(cl)) n_w <- n_w %/% 2L
  }
  if (is.null(cl)) return(NULL)
  root <- getwd()
  clusterCall(cl, function(root, fix_nu, target, out_suffix, gp_approx) { Sys.setenv(OMP_NUM_THREADS = "1"); setwd(root)
    assign("FIX_NU", fix_nu, envir = globalenv()); assign("TARGET", target, envir = globalenv())
    assign("OUT_SUFFIX", out_suffix, envir = globalenv()); assign("GP_APPROX", gp_approx, envir = globalenv())
    suppressMessages(suppressWarnings(capture.output(source("R/0_data/02_load_data.R")))); invisible(NULL) },
    root, FIX_NU, TARGET, if (exists("OUT_SUFFIX")) OUT_SUFFIX else "", if (exists("GP_APPROX")) GP_APPROX else "none")
  clusterExport(cl, setdiff(ls(globalenv(), all.names = TRUE), c("cl", ".Random.seed")))
  cl
}
## CV+: the boosting settings of quantile GPBoost (one tuning per outer fold and quartile, on all training rows)
## are tuned first, one job per model x fold x quartile, so the two quartiles of a fold run in parallel; they
## land in the nested_cfg cache, which the CV jobs below read. If this step fails, the CV jobs tune what is missing.
if (CAL_METHOD == "cvplus" && N_WORKERS > 1 && length(todo_gb <- which(vapply(MODELS, function(m) m$fam == "gpboost", TRUE)))) {
  TJ <- expand.grid(f = seq_along(OUTER), m = todo_gb, nm = c("lo", "hi"), stringsAsFactors = FALSE)
  TJ <- TJ[!file.exists(vapply(seq_len(nrow(TJ)), function(i) {        # folds whose CV job is done need no tuning
    file.path(JOB_DIR, sprintf("%s_%s_rep%02d.rds", gsub("[^A-Za-z0-9]+", "_", MODELS[[TJ$m[i]]]$name),
                               OUTER[[TJ$f[i]]]$scheme, as.integer(OUTER[[TJ$f[i]]]$rep))) }, "")), , drop = FALSE]
  tune_job <- function(i) {
    m <- MODELS[[TJ$m[i]]]; fo <- OUTER[[TJ$f[i]]]; t1 <- Sys.time()
    tr_all <- m$dat[m$dat$CLUSTER_ID %in% fo$train, ]
    r <- tryCatch({ gpb_quartiles(m, tr_all, NULL, NULL, list(model = m$name, scheme = fo$scheme, rep = fo$rep),
                                  tune_only = TJ$nm[i]); "tuned" }, error = function(e) paste("FAILED:", conditionMessage(e)))
    sprintf("  tuning %-30s %-7s rep %2d %s: %s (%.1f min)", m$name, fo$scheme, as.integer(fo$rep), TJ$nm[i], r,
            as.numeric(difftime(Sys.time(), t1, units = "mins")))
  }
  if (nrow(TJ)) {
    plog <- out_file("quantile_uacqr_progress.log")
    cat(sprintf("%s CV+ tuning of quantile GPBoost: %d jobs on %d workers\n", format(Sys.time()), nrow(TJ),
                min(N_WORKERS, nrow(TJ))), file = plog, append = TRUE)
    cat(sprintf("CV+ tuning of quantile GPBoost: %d jobs (fold x quartile) on %d workers -- progress in %s\n",
                nrow(TJ), min(N_WORKERS, nrow(TJ)), plog))
    TUNE_THREADS <- 1L
    cl <- start_workers(min(N_WORKERS, nrow(TJ)))
    if (is.null(cl)) message("no worker for the tuning -> the CV jobs tune themselves") else {
      msgs <- tryCatch(parLapplyLB(cl, seq_len(nrow(TJ)), function(i) { msg <- tune_job(i)
                         cat(msg, "\n", file = plog, append = TRUE); msg }, chunk.size = 1L),
                       error = function(e) { message("tuning cluster stopped (", conditionMessage(e), ") -> the CV jobs tune what is missing"); NULL })
      try(stopCluster(cl), silent = TRUE)
      if (!is.null(msgs)) cat(unlist(msgs), sep = "\n")
    }
  }
}
todo <- function() which(!file.exists(vapply(seq_len(nrow(JOBS)), job_file, "")))
n_cached <- nrow(JOBS) - length(todo())
if (n_cached) cat(sprintf("%d of %d jobs already done (resumed from %s)\n", n_cached, nrow(JOBS), basename(JOB_DIR)))
if (N_WORKERS > 1) {
  ## parallel over jobs (PSOCK cluster, works on Windows). Every worker runs gpboost single-threaded
  ## (OMP_NUM_THREADS = 1, num_threads = 1): no oversubscription, and run-to-run reproducible fits.
  ## A crashed worker (R process killed by a C++ error) takes the whole cluster down; the loop then
  ## starts a fresh cluster for the remaining jobs. A job whose R process died twice is skipped.
  library(parallel)
  plog <- out_file("quantile_uacqr_progress.log")
  cat(sprintf("%s\n", format(Sys.time())), file = plog, append = n_cached > 0)
  cat(sprintf("%d jobs on %d workers -- progress in %s\n", length(todo()), N_WORKERS, plog))
  TUNE_THREADS <- 1L                  # one thread per worker for the tuning AND the fits (exported)
  attempts <- integer(nrow(JOBS)); round <- 0L
  while (length(jobs <- setdiff(todo(), which(attempts >= 2))) && round < 25L) {
    round <- round + 1L
    ## workers are started one after another (setup_strategy = "sequential"): with many workers the
    ## default parallel start-up times out on a cluster node ("x of 64 workers failed to connect");
    ## if the start-up still fails, retry with half the workers instead of stopping the pipeline
    n_w <- min(N_WORKERS, length(jobs)); cl <- NULL
    while (is.null(cl) && n_w >= 1) {
      cl <- tryCatch(makeCluster(n_w, setup_strategy = "sequential", setup_timeout = 600),
                     error = function(e) { message("cluster start-up with ", n_w, " workers failed (",
                                                   conditionMessage(e), ")"); NULL })
      if (is.null(cl)) n_w <- n_w %/% 2L
    }
    if (is.null(cl)) stop("could not start any worker")
    ok <- tryCatch({
      root <- getwd()
      clusterCall(cl, function(root, fix_nu, target, out_suffix, gp_approx) { Sys.setenv(OMP_NUM_THREADS = "1"); setwd(root)
        assign("FIX_NU", fix_nu, envir = globalenv())            # same nu, target + output folder as the master
        assign("TARGET", target, envir = globalenv())
        assign("OUT_SUFFIX", out_suffix, envir = globalenv())
        assign("GP_APPROX", gp_approx, envir = globalenv())
        suppressMessages(suppressWarnings(capture.output(source("R/0_data/02_load_data.R")))); invisible(NULL) },
        root, FIX_NU, TARGET, if (exists("OUT_SUFFIX")) OUT_SUFFIX else "", if (exists("GP_APPROX")) GP_APPROX else "none")
      clusterExport(cl, setdiff(ls(globalenv(), all.names = TRUE), c("cl", ".Random.seed")))
      ## chunk.size = 1: one job per dispatch. The default (2 x workers chunks of consecutive jobs, each chunk
      ## worked off by ONE worker) put the 20 slow Quantile GPBoost + cov folds into 8 chunks of 2-3: 8 busy
      ## workers, the others idle (AVIRIS run of 11 Nov: CV 46 h, slowest single fold 17-19 h)
      parLapplyLB(cl, jobs, function(i) { run_job_cached(i, plog); NULL }, chunk.size = 1L); TRUE
    }, error = function(e) { message("cluster stopped (", conditionMessage(e), ")"); FALSE },
       finally = try(stopCluster(cl), silent = TRUE))
    if (!ok) {                                        # jobs that were running when the cluster died
      died <- jobs[file.exists(vapply(jobs, job_marker, "")) & !file.exists(vapply(jobs, job_file, ""))]
      attempts[died] <- attempts[died] + 1L
      for (i in died) { unlink(job_marker(i)); if (attempts[i] >= 2) {
        cat(sprintf("  %-34s %-7s rep %2d CRASHED twice (R process died) -> skipped\n", MODELS[[JOBS$m[i]]]$name,
                    OUTER[[JOBS$f[i]]]$scheme, as.integer(OUTER[[JOBS$f[i]]]$rep)), file = plog, append = TRUE) } }
      cat(sprintf("  restarting the cluster for %d remaining job(s)\n", length(setdiff(todo(), which(attempts >= 2)))))
    }
  }
  res <- lapply(seq_len(nrow(JOBS)), function(i) if (file.exists(job_file(i))) readRDS(job_file(i)) else
    list(P = NULL, log = data.frame(), msg = sprintf("  %-34s %-7s rep %2d CRASHED (R process died twice)",
      MODELS[[JOBS$m[i]]]$name, OUTER[[JOBS$f[i]]]$scheme, as.integer(OUTER[[JOBS$f[i]]]$rep))))
  for (r in res) cat(r$msg, "\n")
  TUNE_THREADS <- NULL                # back to all cores for the map fits in this session
} else {
  res <- lapply(seq_len(nrow(JOBS)), function(i) { out <- run_job_cached(i); cat(out$msg, "\n"); out })
}
unlink(JOB_DIR, recursive = TRUE)
SHAPE_LOG <- do.call(rbind, c(list(data.frame()), lapply(res, `[[`, "log")))
P <- do.call(rbind, lapply(res, `[[`, "P"))
cat(sprintf("CV done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
fp <- out_file("quantile_gp_uacqr_heldout_predictions.csv")
if (file.exists(fp)) {                        # keep the rows of models not refitted in this run
  P0 <- read.csv(fp); P0 <- P0[P0$scheme %in% c("random", "kmeans"), ]   # drop results of the old fold design
  if (!"cal" %in% names(P0)) P0$cal <- rep("split", nrow(P0))        # rows from before CAL_METHOD
  P <- rbind(P0[!P0$model %in% vapply(MODELS, `[[`, "", "name"), names(P)], P)
}
write.csv(P, fp, row.names = FALSE)
write_shape_log()

## ---- metrics (pooled over all held-out points of a model x scheme x method) ------------------
M <- do.call(rbind, lapply(split(P, list(P$model, P$scheme, P$method), drop = TRUE), function(d)
  data.frame(model = d$model[1], grp = d$grp[1], scheme = d$scheme[1], method = d$method[1], cal = d$cal[1],
             n = nrow(d), folds = length(unique(d$rep)),
             pinball_q25 = pinball(d$y, d$lo, TAU_LO), pinball_q75 = pinball(d$y, d$hi, TAU_HI),
             pinball_mean = (pinball(d$y, d$lo, TAU_LO) + pinball(d$y, d$hi, TAU_HI)) / 2,
             p_below_q25 = mean(d$y <= d$lo), p_below_q75 = mean(d$y <= d$hi),
             coverage_50 = mean(d$y >= d$lo & d$y <= d$hi),
             width_median = median(d$hi - d$lo), crossing = mean(d$lo > d$hi),
             t_median = median(tapply(d$t, d$rep, `[`, 1)))))
M$method <- factor(M$method, levels = c("raw ALD", "CQR", "uncertainty-aware CQR"))
M <- M[order(M$grp, M$model, M$scheme, M$method), ]; rownames(M) <- NULL
write.csv(M, out_file("quantile_gp_uacqr_metrics.csv"), row.names = FALSE)
cat("\n== ALD quantile GP / GPBoost: raw interval vs CQR vs uncertainty-aware CQR (nominal coverage 50 %) ==\n")
print(within(M[, c("model", "scheme", "method", "cal", "pinball_mean", "p_below_q25", "p_below_q75",
                   "coverage_50", "width_median", "crossing", "t_median")],
             { pinball_mean <- round(pinball_mean, 3); p_below_q25 <- round(p_below_q25, 3)
               p_below_q75 <- round(p_below_q75, 3); coverage_50 <- round(coverage_50, 3)
               width_median <- round(width_median, 2); crossing <- round(crossing, 3)
               t_median <- round(t_median, 2) }), row.names = FALSE)
} else cat("RUN_CV = FALSE: CV skipped, existing quantile_gp_uacqr_*.csv kept\n")

## ---- maps: ALD + uncertainty-aware CQR vs Gauss on the grid of 20 / 22 ------------------------
## One figure per family in MAP_FAMILIES, same layout and the same colour scales for both:
##   gp      : quantile GP (ALD) + UA-CQR  vs  Gauss GP        -> fig11_quantile_surfaces_uacqr.png
##   gpboost : quantile GPBoost (ALD) + UA-CQR vs Gauss GPBoost -> fig11_quantile_surfaces_uacqr_gpboost.png
##   gpboost_cov : the same with covariates (trees on coords + 3 PCs, as in 23)
##                                                      -> fig11_quantile_surfaces_uacqr_gpboost_cov.png
## t for the map. A single calibration split holds out only 2-4 of the INNER_K k-means clusters, so its t
## depends on which clusters were drawn (Quantile GPBoost + cov, Cu: -0.02 for the split used up to
## 1 Nov, -0.06 to 0.95 across the ten CV folds). Default MAP_T_METHOD = "cross": leave-one-cluster-out
## cross-conformal calibration (CV+ style, Barber et al. 2021). The localities are cut into the INNER_K
## k-means clusters of cal_split(); for each cluster the ALD models are fitted on all other clusters and
## the cluster's localities get their UA-CQR score; t = conformal quantile of all pooled scores (every
## locality once, from a model that did not see its cluster: the extrapolation situation of the map, no
## random draw). The map itself comes from a fit on ALL localities. The 90 % cluster-bootstrap interval of
## t (clusters resampled, N_BOOT_T times) shows how well ~10 spatial blocks pin t down; it is written to
## the grid CSV and <family>_uacqr_map_t.csv. The boosting settings of the map fits are read from the
## cache nested_tuning/qgpb_*_map_rep99.rds if it exists (any training ids), else tuned once on all
## localities, and reused for the cluster fits (no tuning per cluster).
## MAP_T_METHOD = "splits": t = median over N_CAL_SPLITS repeated calibration splits (seeds inner_seed
## + 1 .. + N), grid from the fit of split 1. A family is refitted only if its grid CSV is missing, MAP_REFIT
## is TRUE or it was refitted in this run (RUN_CV and in RUN_FAMILIES); otherwise the figure is redrawn
## from the CSV.
if (!exists("MAP_FAMILIES")) MAP_FAMILIES <- c("gp", "gpboost", "gpboost_cov")   # default: all maps
if (MAKE_MAP) {
  library(ggplot2); library(patchwork)
  MAPS <- list(
    gp      = list(ald = "Quantile GP (ALD)", gauss = "quantile_gp_gauss_prediction_grid.csv",
                   gauss_lab = "Gauss GP", ua = "quantile_gp_uacqr_prediction_grid.csv",
                   fig = "fig11_quantile_surfaces_uacqr.png", src = "20_quantile_gp.R", scope = "location-only",
                   family = "gp"),
    gpboost = list(ald = "Quantile GPBoost (ALD)", gauss = "quantile_gpboost_prediction_grid.csv",
                   gauss_lab = "Gauss GPBoost", ua = "quantile_gpboost_uacqr_prediction_grid.csv",
                   fig = "fig11_quantile_surfaces_uacqr_gpboost.png", src = "22_quantile_gpboost.R",
                   scope = "location-only", family = "gpboost"),
    gpboost_cov = list(ald = "Quantile GPBoost + cov (ALD)", gauss = "quantile_gpboost_cov_prediction_grid.csv",
                   gauss_lab = "Gauss GPBoost + cov", ua = "quantile_gpboost_cov_uacqr_prediction_grid.csv",
                   fig = "fig11_quantile_surfaces_uacqr_gpboost_cov.png", src = "23_quantile_gpboost_cov.R",
                   scope = paste0("terrain + ", SPEC_LABEL, " covariates"), family = "gpboost"))
  MAPS <- MAPS[intersect(MAP_FAMILIES, names(MAPS))]
  if (!INCLUDE_COV) MAPS$gpboost_cov <- NULL
  fg <- out_file("quantile_gp_prediction_grid.csv")                 # the 100 m grid of 20 (= 22)
  if (!file.exists(fg)) stop("run 20_quantile_gp.R first (grid file missing)")
  g <- read.csv(fg)[, c("X", "Y")]; g$X_km <- g$X / COORD_SCALE; g$Y_km <- g$Y / COORD_SCALE
  gc_cov <- if (INCLUDE_COV) add_cov_grid(g) else NULL
  fam_data <- function(fam) if (fam == "gpboost_cov") dat_cov else dat_loc
  fam_grid <- function(fam) if (fam == "gpboost_cov") gc_cov else g
  gpb_spec <- function(fam) if (fam == "gpboost_cov")
    list(grp = "cov", ctx = function(tr) gpb_feat_ctx(tr, COV_FEATURES, COV_N_PC), Ff = function(d, ctx) gpb_feat(d, ctx, COV_FEATURES)) else
    list(grp = "loc", ctx = function(tr) list(), Ff = function(d, ctx) feat(d))
  ## boosting settings of an earlier map fit (cache of nested_cfg, any training ids), or NULL
  cached_map_cfg <- function(fam) {
    if (fam == "gp") return(NULL)
    lik <- sub("^quantile_regression_?", "", QR_LIK)
    fs <- file.path(NEST_DIR, sprintf("qgpb_%s_%s_%s_map_rep99.rds", gpb_spec(fam)$grp, c("lo", "hi"), lik))
    if (!all(file.exists(fs))) return(NULL)
    setNames(lapply(fs, function(f) readRDS(f)$cfg), c("lo", "hi"))
  }
  ## ALD quartiles of family fam fitted on the rows tr: latent q and posterior s at the rows of nd
  quartiles_at <- function(fam, tr, nd, tag_rep = NA, cfg_override = NULL) {
    if (fam != "gp") {
      pq <- gpb_quartiles(gpb_spec(fam), tr, nd[1, , drop = FALSE], nd,
                          list(model = MAPS[[fam]]$ald, scheme = "map", rep = tag_rep), cfg_override)
      return(list(lo = pq$lo$te, hi = pq$hi$te, cfg = list(lo = pq$lo$cfg, hi = pq$hi$cfg)))
    }
    pr <- function(gp, d) { p <- predict(gp, gp_coords_pred = feat(d), X_pred = make_X(d),
                                         predict_var = TRUE, predict_response = FALSE)
      list(q = as.numeric(p$mu), s = sqrt(pmax(as.numeric(p$var), 1e-12))) }
    c(lapply(c(lo = TAU_LO, hi = TAU_HI), function(tau) {
      gp <- fitGPModel(gp_coords = feat(tr), cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
                       X = make_X(tr), y = tr$y_log10, likelihood = QR_LIK, likelihood_additional_param = tau)
      out <- pr(gp, nd); rm(gp); out }), list(cfg = NULL))
  }
  ## latent quartiles + posterior SDs on calibration rows and grid, per family, for calibration split r
  ## (r = 1 is the split cal_split() draws by default; cfg_override reuses the boosting settings of split 1)
  map_quartiles <- function(fam, r = 1L, cfg_override = NULL) {
    ic <- cal_split(dat_loc, "kmeans", seed = inner_seed(dat_loc) + r)   # calibration = whole k-means clusters
    tr <- dat_loc[!ic, ]; ca <- dat_loc[ic, ]
    tag <- function(model) list(model = model, scheme = "map", rep = if (r == 1L) NA else r)   # rep NA -> cache rep99 (split 1)
    if (fam == "gpboost_cov") {                                      # covariates at localities + grid
      dc <- dat_cov; icc <- cal_split(dc, "kmeans", seed = inner_seed(dc) + r)
      m <- list(grp = "cov", ctx = function(tr) gpb_feat_ctx(tr, COV_FEATURES, COV_N_PC), Ff = function(d, ctx) gpb_feat(d, ctx, COV_FEATURES))
      pq <- gpb_quartiles(m, dc[!icc, ], dc[icc, ], gc_cov, tag("Quantile GPBoost + cov (ALD)"), cfg_override)
      return(list(lo = list(ca = pq$lo$ca, g = pq$lo$te), hi = list(ca = pq$hi$ca, g = pq$hi$te),
                  y_ca = dc$y_log10[icc], cfg = list(lo = pq$lo$cfg, hi = pq$hi$cfg)))
    }
    if (fam == "gpboost") {
      m <- list(grp = "loc", ctx = function(tr) list(), Ff = function(d, ctx) feat(d))
      pq <- gpb_quartiles(m, tr, ca, g, tag("Quantile GPBoost (ALD)"), cfg_override)
      return(list(lo = list(ca = pq$lo$ca, g = pq$lo$te), hi = list(ca = pq$hi$ca, g = pq$hi$te),
                  y_ca = ca$y_log10, cfg = list(lo = pq$lo$cfg, hi = pq$hi$cfg)))
    }
    pr <- function(gp, d) { p <- predict(gp, gp_coords_pred = feat(d), X_pred = make_X(d),
                                         predict_var = TRUE, predict_response = FALSE)
      list(q = as.numeric(p$mu), s = sqrt(pmax(as.numeric(p$var), 1e-12))) }
    c(lapply(c(lo = TAU_LO, hi = TAU_HI), function(tau) {
      gp <- fitGPModel(gp_coords = feat(tr), cov_function = "matern", cov_fct_shape = MATERN_SHAPE,
                       X = make_X(tr), y = tr$y_log10, likelihood = QR_LIK, likelihood_additional_param = tau)
      list(ca = pr(gp, ca), g = pr(gp, g)) }), list(y_ca = ca$y_log10))
  }
  for (fam in names(MAPS)) {
    mp <- MAPS[[fam]]; fu <- out_file(mp$ua); fs <- out_file(mp$gauss)
    if (!file.exists(fs)) { message("map ", fam, ": ", mp$gauss, " missing -> run ", mp$src, "; skipped")
      MAPS[[fam]] <- NULL; next }
    if (file.exists(fu) && !MAP_REFIT && !(MAP_AFTER_CV && RUN_CV && mp$family %in% RUN_FAMILIES)) {
      G <- read.csv(fu); cat("map", fam, ": redrawn from", basename(fu), "\n")
    } else if (MAP_T_METHOD == "cross") {
      d <- fam_data(fam); y <- d$y_log10
      cl <- inner_folds(d, "kmeans", INNER_K, inner_seed(d) + 1L)       # the k-means clusters of cal_split()
      cfg <- cached_map_cfg(fam)
      cat(sprintf("  map %s: full-data fit (%d localities)%s\n", fam, nrow(d),
                  if (!is.null(cfg)) ", cached boosting settings" else ""))
      full <- quartiles_at(fam, d, fam_grid(fam), NA, cfg)               # the map: all localities
      if (is.null(cfg)) cfg <- full$cfg
      e <- rep(NA_real_, nrow(d)); cid <- integer(nrow(d)); S <- NULL
      for (j in seq_along(cl)) {                                         # leave one k-means cluster out
        ev <- cl[[j]]
        qj <- quartiles_at(fam, d[-ev, ], d[ev, ], 100L + j, cfg)
        e[ev] <- pmax((qj$lo$q - y[ev]) / qj$lo$s, (y[ev] - qj$hi$q) / qj$hi$s); cid[ev] <- j
        S <- rbind(S, data.frame(CLUSTER_ID = d$CLUSTER_ID[ev], cluster = j, y_log10 = y[ev],
                                 q_lo = qj$lo$q, q_hi = qj$hi$q, s_lo = qj$lo$s, s_hi = qj$hi$s, e = e[ev]))
        cat(sprintf("  map %s: cluster %2d/%d (%3d localities) scored, cluster t = %.2f\n",
                    fam, j, length(cl), length(ev), t_of_scores(e[ev])))
        rm(qj); invisible(gc(FALSE))
      }
      t_map <- t_of_scores(e)
      set.seed(SEED)
      tb <- replicate(N_BOOT_T, t_of_scores(unlist(lapply(sample(seq_along(cl), replace = TRUE), function(j) e[cid == j]))))
      t_loo <- vapply(seq_along(cl), function(j) t_of_scores(e[cid != j]), 0)
      cat(sprintf("  map %s: t = %.2f (cross-conformal, %d clusters; 90 %% cluster bootstrap %.2f to %.2f; leave-one-cluster-out %.2f to %.2f)\n",
                  fam, t_map, length(cl), quantile(tb, 0.05), quantile(tb, 0.95), min(t_loo), max(t_loo)))
      write.csv(S, out_file(sub("_prediction_grid\\.csv$", "_map_scores.csv", mp$ua)), row.names = FALSE)
      write.csv(data.frame(family = fam, model = mp$ald, method = "cross-conformal", n = nrow(d), n_clusters = length(cl),
                           t = t_map, t_boot05 = unname(quantile(tb, 0.05)), t_boot95 = unname(quantile(tb, 0.95)),
                           t_loo_min = min(t_loo), t_loo_max = max(t_loo),
                           cluster = seq_along(cl), cluster_size = lengths(cl),
                           t_cluster = vapply(seq_along(cl), function(j) t_of_scores(e[cid == j]), 0), t_without_cluster = t_loo),
                out_file(sub("_prediction_grid\\.csv$", "_map_t.csv", mp$ua)), row.names = FALSE)
      G <- data.frame(X = g$X, Y = g$Y,
                      raw_lo_log10 = full$lo$q, raw_hi_log10 = full$hi$q, se_lo = full$lo$s, se_hi = full$hi$s,
                      ua_lo_log10 = full$lo$q - t_map * full$lo$s, ua_hi_log10 = full$hi$q + t_map * full$hi$s,
                      t = t_map, t_method = "cross-conformal", t_boot05 = unname(quantile(tb, 0.05)),
                      t_boot95 = unname(quantile(tb, 0.95)), n_cal_splits = NA_integer_)
      write.csv(G, fu, row.names = FALSE)
      rm(full, S); invisible(gc(FALSE))
    } else {                                                             # MAP_T_METHOD = "splits"
      ts <- rep(NA_real_, N_CAL_SPLITS); n_ca <- integer(N_CAL_SPLITS); pq <- NULL; cfg1 <- NULL
      for (r in seq_len(N_CAL_SPLITS)) {                             # repeated k-means calibration splits
        pr_r <- map_quartiles(fam, r, cfg1)
        if (r == 1L) { pq <- pr_r; cfg1 <- pr_r$cfg }                # grid quartiles + SDs: fit of split 1
        ts[r] <- t_hat(pr_r$y_ca, pr_r$lo$ca$q, pr_r$hi$ca$q, pr_r$lo$ca$s, pr_r$hi$ca$s)
        n_ca[r] <- length(pr_r$y_ca)
        cat(sprintf("  map %s: calibration split %d/%d (%d rows): t = %.2f\n", fam, r, N_CAL_SPLITS, n_ca[r], ts[r]))
        rm(pr_r); invisible(gc(FALSE))
      }
      t_map <- median(ts)
      cat(sprintf("  map %s: t = %.2f = median of %d splits (range %.2f to %.2f; split 1: %.2f)\n",
                  fam, t_map, N_CAL_SPLITS, min(ts), max(ts), ts[1]))
      write.csv(data.frame(family = fam, model = mp$ald, split = seq_len(N_CAL_SPLITS),
                           seed = inner_seed(dat_loc) + seq_len(N_CAL_SPLITS), n_cal = n_ca, t = round(ts, 4)),
                out_file(sub("_prediction_grid\\.csv$", "_map_t_splits.csv", mp$ua)), row.names = FALSE)
      G <- data.frame(X = g$X, Y = g$Y,
                      raw_lo_log10 = pq$lo$g$q, raw_hi_log10 = pq$hi$g$q, se_lo = pq$lo$g$s, se_hi = pq$hi$g$s,
                      ua_lo_log10 = pq$lo$g$q - t_map * pq$lo$g$s, ua_hi_log10 = pq$hi$g$q + t_map * pq$hi$g$s,
                      t = t_map, t_method = "median over calibration splits", t_boot05 = NA_real_, t_boot95 = NA_real_,
                      n_cal_splits = N_CAL_SPLITS)
      write.csv(G, fu, row.names = FALSE)
    }
    gs <- read.csv(fs); gs <- gs[match(paste(G$X, G$Y), paste(gs$X, gs$Y)), ]   # same cells, same order
    MAPS[[fam]]$rows <- list(list(lab = "ALD + UA-CQR", d = G, lo = G$ua_lo_log10, hi = G$ua_hi_log10),
                             list(lab = mp$gauss_lab, d = gs, lo = gs$lo_log10, hi = gs$hi_log10))
    MAPS[[fam]]$t <- G$t[1]
    MAPS[[fam]]$tlab <- if (is.null(G$t_method)) "from one k-means calibration split" else             # old grid CSVs
      if (G$t_method[1] == "cross-conformal") sprintf("leave-one-cluster-out cross-conformal (90%% cluster bootstrap %.2f to %.2f)", G$t_boot05[1], G$t_boot95[1]) else
      sprintf("median over %d k-means calibration splits", G$n_cal_splits[1])
  }
  ## shared colour scales across all maps drawn here
  allr <- unlist(lapply(MAPS, `[[`, "rows"), recursive = FALSE)
  qlim <- 10^range(unlist(lapply(allr, function(r) c(r$lo, r$hi))), na.rm = TRUE)
  wlim <- range(unlist(lapply(allr, function(r) r$hi - r$lo)), na.rm = TRUE)
  mt <- theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold"))
  qmap <- function(d, v, ttl) ggplot(cbind(d[, c("X", "Y")], v = 10^v), aes(X / 1000, Y / 1000, fill = v)) +
    geom_raster() + coord_equal() + labs(title = ttl, x = NULL, y = NULL) + mt +
    scale_fill_viridis_c(trans = "log10", name = tlab("Cu (ppm)"), limits = qlim)
  wmap <- function(d, v, ttl) ggplot(cbind(d[, c("X", "Y")], v = v), aes(X / 1000, Y / 1000, fill = v)) +
    geom_raster() + coord_equal() + labs(title = ttl, x = NULL, y = NULL) + mt +
    scale_fill_viridis_c(option = "magma", name = "width (log10)", limits = wlim)
  write_shape_log()
  for (fam in names(MAPS)) {
    mp <- MAPS[[fam]]; rows <- mp$rows
    pl <- lapply(rows, function(r)
      qmap(r$d, r$lo, paste0(r$lab, ": lower (Q25)")) | qmap(r$d, r$hi, paste0(r$lab, ": upper (Q75)")) |
        wmap(r$d, r$hi - r$lo, paste0(r$lab, ": width")))
    p <- (pl[[1]] / pl[[2]]) + plot_layout(guides = "collect") +
      plot_annotation(title = sprintf("50 %% intervals, %s: %s + uncertainty-aware CQR vs %s",
                                      mp$scope, mp$ald, mp$gauss_lab),
        subtitle = sprintf("UA-CQR: [Q25 - t*s25, Q75 + t*s75], t = %.2f = %s; median width UA-CQR %.2f | %s %.2f (log10)",
                           mp$t, mp$tlab,
                           median(rows[[1]]$hi - rows[[1]]$lo), mp$gauss_lab,
                           median(rows[[2]]$hi - rows[[2]]$lo, na.rm = TRUE)),
        theme = theme(plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(size = 9, colour = "grey40")))
    ggsave(fig_file(mp$fig), p, width = 14, height = 9.2, dpi = 150, bg = "white")
    cat(sprintf("%s written (t = %.2f)\n", mp$fig, mp$t))
  }
}
cat(sprintf("\nDone in %.1f min -> %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), OUT_DIR))
## switches set before source() apply to this run only: drop them so the next source() or
## run_all.R uses the defaults again (a leftover RUN_CV <- FALSE would silently skip the CV)
suppressWarnings(rm(list = intersect(c("RUN_CV", "RUN_FAMILIES", "MAP_FAMILIES", "MAP_T_METHOD", "N_CAL_SPLITS", "MAP_REFIT", "N_WORKERS"), ls(globalenv())),
                    envir = globalenv()))
