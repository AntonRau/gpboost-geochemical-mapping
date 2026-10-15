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
NUM_TRY_NESTED <- 10L          # random-search combinations per inner tuning
NEST_VERSION   <- "cv10-same-scheme"   # fold design of the cache (old caches are re-tuned)
NEST_DIR       <- file.path(OUT_DIR, "nested_tuning")
if (!exists("NESTED_RETUNE")) NESTED_RETUNE <- FALSE
if (!exists("TUNE_THREADS"))  TUNE_THREADS  <- NULL   # NULL = GPBoost default (all cores); 1 in the parallel prefill workers
TUNE_FALLBACK  <- list(params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L,
                                     min_data_in_leaf = 20L), nrounds = 50L)

## one random-search tuning on (X, y); returns list(params, nrounds, score, gp_cov_tuned).
## gp_coords = NULL -> plain boosting; otherwise GPBoost with a Matern GP of type gp_cov.
## If the tuner fails or returns a non-finite score with matern_estimate_shape (silent NaNs on
## holed folds), the TUNING is repeated with fixed nu = 3/2; the fit itself keeps gp_cov.
tune_gpb <- function(X, y, gp_coords = NULL, gp_cov = "matern", folds = NULL,
                     num_try = NUM_TRY_NESTED, seed = SEED, nrounds_max = 1000L) {
  run <- function(cov) {
    args <- list(param_grid = PARAM_GRID, num_try_random = num_try,
                 data = gpb.Dataset(data = X, label = y), nrounds = nrounds_max,
                 early_stopping_rounds = 20L, metric = "l2", verbose_eval = 0L, cv_seed = seed)
    if (is.null(folds)) args$nfold <- INNER_K else args$folds <- folds
    if (!is.null(TUNE_THREADS)) args$params <- list(num_threads = TUNE_THREADS)
    if (!is.null(gp_coords)) args$gp_model <- make_gpb_gpm(gp_coords, cov)
    tr <- try(do.call(gpb.grid.search.tune.parameters, args), silent = TRUE)
    if (inherits(tr, "try-error") || is.null(tr$best_params) || !length(tr$best_params) ||
        !is.finite(tr$best_score)) return(NULL)
    list(params = tr$best_params, nrounds = max(1L, as.integer(tr$best_iter)),
         score = tr$best_score, gp_cov_tuned = cov)
  }
  out <- run(gp_cov)
  if (is.null(out) && !is.null(gp_coords) && !identical(gp_cov, "matern")) out <- run("matern")
  if (is.null(out)) { message("  inner tuning failed -> fallback config")
    out <- c(TUNE_FALLBACK, list(score = NA_real_, gp_cov_tuned = NA_character_)) }
  out$params <- c(out$params, list(verbose = -1L))
  out
}

## nrounds of a quantile-loss booster (objective "quantile", alpha = tau) by inner CV
tune_nrounds_q <- function(X, y, params, tau, folds = NULL, nrounds_max = 2000L, default = 300L) {
  p <- params; p$objective <- "quantile"; p$alpha <- tau; p$metric <- "quantile"
  if (!is.null(TUNE_THREADS)) p$num_threads <- TUNE_THREADS
  args <- list(params = p, data = gpb.Dataset(data = X, label = y), nrounds = nrounds_max,
               early_stopping_rounds = 50L, verbose = 0)
  if (is.null(folds)) args$nfold <- INNER_K else args$folds <- folds
  cv <- tryCatch(do.call(gpb.cv, args), error = function(e) NULL)
  n  <- if (!is.null(cv) && length(cv$best_iter) && is.finite(cv$best_iter) && cv$best_iter > 0) cv$best_iter else default
  as.integer(n)
}

## per-fold cache: returns tune_fun()'s result for (model, scheme, rep), re-using a stored one
## only if it was tuned on exactly the same training IDs
nested_cfg <- function(model, scheme, rep, train_ids, tune_fun) {
  dir.create(NEST_DIR, showWarnings = FALSE, recursive = TRUE)
  f   <- file.path(NEST_DIR, sprintf("%s_%s_rep%02d.rds", model, scheme, as.integer(rep)))
  ids <- sort(train_ids)
  if (!NESTED_RETUNE && file.exists(f)) {
    c0 <- readRDS(f)
    if (identical(c0$train_ids, ids) && identical(c0$version, NEST_VERSION)) return(c0$cfg)
  }
  t0  <- Sys.time()
  cfg <- tune_fun()
  saveRDS(list(cfg = cfg, train_ids = ids, model = model, scheme = scheme, rep = rep,
               version = NEST_VERSION, time = Sys.time()), f)
  cat(sprintf("    [nested] %s %s rep %d tuned in %.0fs: nrounds=%s\n", model, scheme, as.integer(rep),
              as.numeric(difftime(Sys.time(), t0, units = "secs")),
              paste(cfg$nrounds, collapse = "/")))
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
