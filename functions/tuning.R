## tuning.R -- NESTED cross-validation for the boosted models.
##
## Every reported CV score must come from a model whose hyperparameters were chosen WITHOUT
## the held-out points. So for each OUTER fold (random or k-means, functions/cv_folds.R) the
## booster is tuned again on that fold's TRAINING rows only (inner CV), and the outer test rows
## are then predicted with that fold's own configuration:
##
##   outer fold r:  training rows --(inner CV: random search over PARAM_GRID)--> config_r
##                  config_r fitted on the training rows --> predict the outer test rows
##
## Inner folds = SAME SCHEME as the outer folds (inner_folds() in cv_folds.R): random INNER_K-fold
## inside random folds, k-means INNER_K clusters of the training coordinates inside k-means folds.
## The configs tuned on ALL localities (15/18/30) are kept only for the full-data fits
## (prediction grids, feature importance), never for scoring.
##
## nested_cfg() caches each fold's config under output/nested_tuning/<model>_<scheme>_rep<rr>.rds
## together with the training IDs and the fold version (NEST_VERSION) it was tuned with.
## 15/22, 18/23, 30 and 40 share the same outer folds, so a fold is tuned once and re-used.
## Changed training rows or a new NEST_VERSION -> automatic re-tune; NESTED_RETUNE <- TRUE forces
## a fresh tuning everywhere.
## Needs cv_folds.R (INNER_K, inner_folds), gp_helpers.R (make_gpb_gpm), 00_setup.R (OUT_DIR, SEED).

if (!exists("inner_folds")) source("functions/cv_folds.R")

PARAM_GRID <- list(
  learning_rate    = c(0.01, 0.05, 0.10),
  max_depth        = c(2L, 3L, 5L),
  num_leaves       = c(7L, 15L, 31L),
  min_data_in_leaf = c(10L, 20L, 50L),
  lambda_l2        = c(0, 1, 10),
  bagging_fraction = c(0.7, 1.0))
## Search budget = random-search combinations per tuning (of the 3^5 * 2 = 486 in PARAM_GRID), used by
## EVERY tuning: nested per-fold (mean + quantile models) and the full-data fits of 15 / 18 / 30.
## Set before source() to change it, e.g. NUM_TRY_NESTED <- 100L (default) or NUM_TRY_QGPB <- 20L.
if (!exists("NUM_TRY_NESTED")) NUM_TRY_NESTED <- as.integer(Sys.getenv("NUM_TRY_NESTED", "100"))   # env: test runs
if (!exists("NUM_TRY_QGPB"))   NUM_TRY_QGPB   <- NUM_TRY_NESTED   # ALD quantile GPBoost (slow: Laplace
                               #   approximation in every boosting round) -- the expensive part of the pipeline
## the cache and the saved full-data configs remember the fold design AND the budget they were tuned
## with; a change of INNER_K, NUM_TRY_NESTED or NUM_TRY_QGPB re-tunes automatically
TUNE_TAG     <- paste0(sprintf("k%d-try%d-q%d", INNER_K, NUM_TRY_NESTED, NUM_TRY_QGPB),
                       if (exists("GP_APPROX") && !identical(GP_APPROX, "none")) sprintf("-%s%d", GP_APPROX, GP_NUM_NEIGHBORS) else "")
NEST_VERSION <- paste0("same-scheme-", TUNE_TAG)
NEST_DIR       <- file.path(OUT_DIR, "nested_tuning")
if (!exists("NESTED_RETUNE")) NESTED_RETUNE <- FALSE
if (!exists("TUNE_THREADS"))  TUNE_THREADS  <- NULL   # NULL = GPBoost default (all cores); 1 in the parallel prefill workers
TUNE_FALLBACK  <- list(params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L,
                                     min_data_in_leaf = 20L), nrounds = 50L)

## one random-search tuning on (X, y); returns list(params, nrounds, score, gp_cov_tuned).
## The SAME tuner serves every boosted model (mean and quantile): PARAM_GRID x NUM_TRY_NESTED random
## combinations, nrounds by early stopping, inner folds of the outer fold's scheme.
##   gp_coords = NULL, gpm_fun = NULL -> plain boosting; gp_coords -> GPBoost with a Gaussian Matern
##                GP of type gp_cov; gpm_fun -> GPBoost with the GPModel it returns (ALD quantile GP)
##   metric     "l2" for the mean models, "quantile" (pinball loss at alpha = tau) for quantile models
##   extra      settings that DEFINE the model (not tuned): objective/alpha of a quantile booster,
##              train_gp_model_cov_pars = FALSE for a frozen GP; used in every candidate and returned
##              in params, so the fit uses exactly what was tuned
## If the tuner fails or returns a non-finite score with matern_estimate_shape (silent NaNs on
## holed folds), the TUNING is repeated with fixed nu (MATERN_SHAPE); the fit itself keeps gp_cov.
## TUNE_FALLBACK is used only if the tuning itself fails (reported in the log).
tune_gpb <- function(X, y, gp_coords = NULL, gp_cov = "matern", folds = NULL,
                     num_try = NUM_TRY_NESTED, seed = SEED, nrounds_max = 1000L,
                     metric = "l2", extra = list(), gpm_fun = NULL, early_stop = 20L) {
  run <- function(cov) {
    args <- list(param_grid = PARAM_GRID, num_try_random = num_try,
                 data = gpb.Dataset(data = X, label = y), nrounds = nrounds_max,
                 early_stopping_rounds = early_stop, metric = metric, verbose_eval = 0L, cv_seed = seed)
    if (is.null(folds)) args$nfold <- INNER_K else args$folds <- folds
    p <- extra; if (!is.null(TUNE_THREADS)) p$num_threads <- TUNE_THREADS
    if (length(p)) args$params <- p
    if (!is.null(gpm_fun)) args$gp_model <- gpm_fun() else
      if (!is.null(gp_coords)) args$gp_model <- make_gpb_gpm(gp_coords, cov)
    tr <- try(do.call(gpb.grid.search.tune.parameters, args), silent = TRUE)
    if (inherits(tr, "try-error") || is.null(tr$best_params) || !length(tr$best_params) ||
        !is.finite(tr$best_score)) return(NULL)
    list(params = tr$best_params, nrounds = max(1L, as.integer(tr$best_iter)),
         score = tr$best_score, gp_cov_tuned = if (is.null(gpm_fun)) cov else "frozen")
  }
  out <- run(gp_cov)
  if (is.null(out) && is.null(gpm_fun) && !is.null(gp_coords) && !identical(gp_cov, "matern")) out <- run("matern")
  if (is.null(out)) { message("  inner tuning failed -> fallback config")
    out <- c(TUNE_FALLBACK, list(score = NA_real_, gp_cov_tuned = NA_character_)) }
  out$params <- c(out$params, extra, list(verbose = -1L))
  out
}

## quantile-loss boosting (no GP), e.g. Boosting + elements (quantile loss): trees AND rounds tuned
## separately for every tau on the pinball loss -> list(lo = cfg, hi = cfg), each list(params, nrounds)
tune_qboost <- function(X, y, taus, folds = NULL)
  lapply(taus, function(tau) tune_gpb(X, y, folds = folds, metric = "quantile", nrounds_max = 2000L,
                                      early_stop = 50L, extra = list(objective = "quantile", alpha = tau)))

## ALD quantile GPBoost (likelihood QR_LIK, one booster per tau): the GP covariance is estimated
## beforehand (cp, nu) and held fixed while boosting; trees AND rounds are tuned on the pinball loss
## of the latent quantile (fixed effect + GP posterior mean) at the inner validation folds
tune_qgpb <- function(X, y, coords, tau, nu, cp, folds = NULL, nrounds_max = 500L)
  tune_gpb(X, y, folds = folds, metric = "quantile", nrounds_max = nrounds_max, num_try = NUM_TRY_QGPB,
           extra = list(alpha = tau, train_gp_model_cov_pars = FALSE),
           gpm_fun = function() {
             g <- GPModel(gp_coords = coords, cov_function = "matern", cov_fct_shape = nu,
                          likelihood = QR_LIK, likelihood_additional_param = tau)
             if (!is.null(cp)) g$set_optim_params(params = list(init_cov_pars = cp))
             g })

## ---- boosting WITHOUT GP on the coordinates ("coords") or coordinates + covariate PCs ("cov") ----------
## features as GPBoost / GPBoost + cov (15 / 18; PCA of the covariates fitted on the training rows), but
## no random effect: what the GP adds on top of the trees. Shared by 19b, 40 and nested_prefill.
## nogp_features(key, features, n_pc) -> list(ctx(tr), X(df, ctx))
nogp_features <- function(key, features = "pca", n_pc = 3L) {
  xy <- function(d) as.matrix(d[, c("X_km", "Y_km")])
  if (identical(key, "coords")) list(ctx = function(tr) NULL, X = function(d, ctx) xy(d))
  else list(ctx = function(tr) gpb_feat_ctx(tr, features, n_pc), X = function(d, ctx) gpb_feat(d, ctx, features))
}
## mean booster (L2), nested: tuned on the training rows with the outer fold's inner folds
tune_boost_nogp <- function(fx, tr, folds = NULL) { ctx <- fx$ctx(tr)
  tune_gpb(fx$X(tr, ctx), tr$y_log10, folds = folds, extra = list(objective = "regression")) }
## fit on tr with cfg, predict log10 Cu at df (ctx refitted on tr: the inner refits of the conformal
## intervals get their own PCA)
pred_boost_nogp <- function(fx, tr, df, cfg) { ctx <- fx$ctx(tr)
  b <- gpboost(data = fx$X(tr, ctx), label = tr$y_log10, nrounds = cfg$nrounds, params = cfg$params, verbose = 0)
  on.exit(try(b$finalize(), silent = TRUE), add = TRUE)
  p <- predict(b, data = fx$X(df, ctx)); as.numeric(if (is.list(p)) p[[1]] else p) }
## quantile-loss boosters per tau: cq = tune_qboost(...) on the same features
tune_qboost_nogp <- function(fx, tr, taus, folds = NULL) { ctx <- fx$ctx(tr)
  tune_qboost(fx$X(tr, ctx), tr$y_log10, taus, folds = folds) }
pred_qboost_nogp <- function(fx, tr, df, cq) { ctx <- fx$ctx(tr)
  lapply(cq, function(cf) {
    b <- gpboost(data = fx$X(tr, ctx), label = tr$y_log10, nrounds = cf$nrounds, params = cf$params, verbose = 0)
    on.exit(try(b$finalize(), silent = TRUE), add = TRUE)
    p <- predict(b, data = fx$X(df, ctx)); as.numeric(if (is.list(p)) p[[1]] else p) }) }

## inner folds for a tuning on rows tr: NULL (= INNER_K random folds inside the tuner) for random
## outer folds, k-means clusters of tr otherwise ("kmeans" and the k-means map calibration)
tune_folds <- function(tr, scheme) if (identical(scheme, "random")) NULL else inner_folds(tr, "kmeans")

## a stored fold config is re-used only if it was tuned on exactly the same training IDs with the current settings
## (NEST_VERSION), and -- random forests -- validated on inner folds: forest configs validated on the out-of-bag
## predictions (random folds and full-data fits before 19 Nov 2026) are re-tuned. Used by nested_cfg and
## nested_prefill.R.
cache_ok <- function(z, train_ids) identical(z$train_ids, sort(train_ids)) && identical(z$version, NEST_VERSION) &&
  !identical(z$cfg$validation, "oob")

## per-fold cache: returns tune_fun()'s result for (model, scheme, rep), re-using a stored one (cache_ok)
nested_cfg <- function(model, scheme, rep, train_ids, tune_fun) {
  dir.create(NEST_DIR, showWarnings = FALSE, recursive = TRUE)
  f   <- file.path(NEST_DIR, sprintf("%s_%s_rep%02d.rds", model, scheme, as.integer(rep)))
  ids <- sort(train_ids)
  if (!NESTED_RETUNE && file.exists(f)) {
    c0 <- readRDS(f)
    if (cache_ok(c0, ids)) return(c0$cfg)
  }
  t0  <- Sys.time()
  cfg <- tune_fun()
  saveRDS(list(cfg = cfg, train_ids = ids, model = model, scheme = scheme, rep = rep,
               version = NEST_VERSION, time = Sys.time()), f)
  info <- if (!is.null(cfg$mean$mtry))                          # random forest (functions/rf.R)
    sprintf("mtry=%d node=%d (%s)", as.integer(cfg$mean$mtry), as.integer(cfg$mean$min.node.size), cfg$validation)
  else paste0("nrounds=", paste(if (!is.null(cfg$nrounds)) cfg$nrounds else
                                  vapply(cfg, function(z) as.numeric(z$nrounds), 0), collapse = "/"))
  cat(sprintf("    [nested] %s %s rep %d tuned in %.0fs: %s\n", model, scheme, as.integer(rep),
              as.numeric(difftime(Sys.time(), t0, units = "secs")), info))
  cfg
}

## summary of all cached fold configs (nrounds, learning rate, depth, ... per model/scheme/fold)
nested_summary <- function() {
  fs <- list.files(NEST_DIR, pattern = "\\.rds$", full.names = TRUE)
  if (!length(fs)) return(data.frame())
  do.call(rbind, lapply(fs, function(f) { z <- readRDS(f); p <- z$cfg$params
    g <- function(nm) if (!is.null(p[[nm]])) as.numeric(p[[nm]]) else NA_real_
    data.frame(model = z$model, scheme = z$scheme, rep = z$rep,
               nrounds = paste(z$cfg$nrounds, collapse = "/"),
               learning_rate = g("learning_rate"), max_depth = g("max_depth"),
               num_leaves = g("num_leaves"), min_data_in_leaf = g("min_data_in_leaf"),
               lambda_l2 = g("lambda_l2"), n_train = length(z$train_ids),
               gp_cov_tuned = if (is.null(z$cfg$gp_cov_tuned)) NA_character_ else z$cfg$gp_cov_tuned) }))
}
