## 71_alc_benchmark.R -- does the ALC design really learn faster? A retrospective (pool-based) test on
## the existing localities: part of them is hidden, then added back in batches chosen by each strategy,
## with the model refitted after every batch. The learning curves (metric vs number of added samples)
## compare the strategies on the same starting sets.
##
## Scenarios (BENCH_SCENARIOS), each repeated for BENCH_SEEDS seeds:
##   clusters   BENCH_DROP_K random k-means clusters (of the 10 CV clusters, functions/cv_folds.R) are
##              hidden = expanding the survey into unsampled areas
##   random50   a random 50 % of the localities is hidden = densifying everywhere
## The hidden localities are split at random into a POOL (share BENCH_POOL_FRAC: the candidates a
## strategy may pick) and a fixed TEST set (the rest; never picked, so every strategy is scored on the
## same points -- scoring on the remaining pool would favour the strategy that removes the hardest
## points first). BENCH_POOL_FRAC <- 1 scores on the remaining pool instead.
## Strategies (BENCH_STRATEGIES): alc_map, alc_cut, alc_rich (functions/alc.R, greedy within a batch),
##   alm (largest posterior latent variance), random, maximin (farthest from the sampled points).
## Model: GPBoost + cov (all 24) with the tree settings of the full-data config (gpboost_covall; fallback
##   gpboost_cov), refitted on the current training set after every batch (trees AND the GP covariance
##   parameters re-estimated, no re-tuning). nu fixed (FIX_NU).
## Metrics at every step, on the TEST set (log10 scale): rmse, mae, misclass (side of the cutoff c),
##   brier (P(y > c) from the Gaussian predictive), cover50 / pinball50 (Gauss 50 % interval, incl. nugget);
##   on the GRID: ivar_map / ivar_cut / ivar_rich (integrated latent variance, unweighted / weighted as
##   in 70), exp_misclass (mean of w_cut = expected share of cells on the wrong side of c).
## Cutoff c: ALC_CUTOFF_PPM or the 90th percentile of ALL localities of the element (as in 70).
##
## Run one job:   FIX_NU <- 0.5; TARGET <- "Cu"; BENCH_SCENARIO <- "clusters"; BENCH_SEED <- 1L
##                BENCH_STRATEGY <- "alc_map"; source("R/7_design/71_alc_benchmark.R")
## Everything in one R session (hours):  BENCH_ALL <- TRUE; source("R/7_design/71_alc_benchmark.R")
## On Euler (one Slurm array task per element x scenario x seed x strategy):  bash R/tools/alc.sh bench
## Settings: BENCH_BATCH 10, BENCH_BUDGET 200 (capped by the pool size), BENCH_DROP_K 3,
##   BENCH_POOL_FRAC 2/3, BENCH_SEEDS 1:5, BENCH_SCENARIOS, BENCH_STRATEGIES, ALC_CUTOFF_PPM
## Output: results/7_design/alc_bench_<scenario>_s<seed>_<strategy>.csv (one row per step)
##         -> 72_alc_benchmark_figures.R aggregates them into learning curves

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/build_grid.R")
source("functions/alc.R")

if (!exists("BENCH_SCENARIOS"))  BENCH_SCENARIOS  <- c("clusters", "random50")
if (!exists("BENCH_STRATEGIES")) BENCH_STRATEGIES <- c("alc_map", "alc_cut", "alc_rich", "alm", "random", "maximin")
if (!exists("BENCH_SEEDS"))      BENCH_SEEDS      <- 1:5
if (!exists("BENCH_BATCH"))      BENCH_BATCH      <- 10L
if (!exists("BENCH_BUDGET"))     BENCH_BUDGET     <- 200L
if (!exists("BENCH_DROP_K"))     BENCH_DROP_K     <- 3L
if (!exists("BENCH_POOL_FRAC"))  BENCH_POOL_FRAC  <- 2 / 3
if (!exists("BENCH_ALL"))        BENCH_ALL        <- FALSE
if (!exists("ALC_CUTOFF_PPM"))   ALC_CUTOFF_PPM   <- NULL
if (!exists("ALC_MODEL"))        ALC_MODEL        <- "gpboost_covall"
ALC_FEATURES <- "all"
coords <- function(df) as.matrix(df[, c("X_km", "Y_km")])
feat   <- function(df) gpb_feat(df, list(), ALC_FEATURES)

## ---- data, model config, cutoff -------------------------------------------------------------------------
mc <- add_cov_localities(model)
gc <- add_cov_grid(build_grid(GRID_M)); G <- coords(gc); Xg <- feat(gc)
FALLBACK <- list(params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L, min_data_in_leaf = 20L,
                               verbose = -1L), nrounds = 50L, gp_cov = "matern", features = ALC_FEATURES)
CFG <- if (file.exists(out_file(paste0(ALC_MODEL, "_config.rds")))) load_gpb_config(ALC_MODEL, FALLBACK) else {
  warning(ALC_MODEL, "_config.rds not found -> tuned params of gpboost_cov on all 24 covariates")
  load_gpb_config("gpboost_cov", FALLBACK) }
cut_ppm <- if (!is.null(ALC_CUTOFF_PPM)) as.numeric(ALC_CUTOFF_PPM) else unname(quantile(model$y_ppm, 0.9))
cut <- log10(cut_ppm)
cat(sprintf("Benchmark: GPBoost + cov (all), nrounds = %d | cutoff %.1f ppm (log10 %.3f) | %d localities, %d grid cells\n",
            CFG$nrounds, cut_ppm, cut, nrow(mc), nrow(gc)))
km_test <- scheme_folds(splits, "kmeans"); km_test <- km_test[km_test$role == "test", ]   # cluster of every locality

## ---- one starting split: list(train, pool, test) = row indices of mc -------------------------------------------
bench_split <- function(scenario, seed) {
  set.seed(SEED + 1000L * seed)
  hidden <- switch(scenario,
    clusters = { cl <- sample(sort(unique(km_test$rep_id)), BENCH_DROP_K)
                 mc$CLUSTER_ID %in% km_test$CLUSTER_ID[km_test$rep_id %in% cl] },
    random50 = { h <- logical(nrow(mc)); h[sample.int(nrow(mc), round(nrow(mc) / 2))] <- TRUE; h },
    stop("unknown scenario ", scenario))
  ih   <- which(hidden)
  pool <- if (BENCH_POOL_FRAC >= 1) ih else sort(sample(ih, round(BENCH_POOL_FRAC * length(ih))))
  list(train = which(!hidden), pool = pool, test = setdiff(ih, pool))
}

## ---- model pieces ----------------------------------------------------------------------------------------------
fit_bench <- function(d) alc_fit(feat(d), d$y_log10, coords(d), CFG, MATERN_SHAPE)      # list(bst, gpm, pars)
latent_grid <- function(bst, pars, TR) {                      # latent mean (trees + GP) and SD on the grid
  p  <- predict(bst, data = Xg, gp_coords_pred = G, predict_var = FALSE, pred_latent = TRUE)
  st <- alc_state(coords(TR), pars)
  list(mu = as.numeric(p$fixed_effect) + as.numeric(p$random_effect_mean), sd = sqrt(alc_var(st, G)))
}
score <- function(bst, pars, lat, TR, POOL, TE, step, n_added, strategy, scenario, seed) {
  w_cut <- alc_weight("cut", lat$sd, lat$mu, cut); w_rich <- alc_weight("rich", lat$sd, lat$mu, cut)
  row <- data.frame(target = TARGET, scenario = scenario, seed = seed, strategy = strategy, step = step,
                    n_train = nrow(TR), n_added = n_added, n_pool = nrow(POOL), n_test = nrow(TE),
                    sigma2 = pars$sigma2, rho_km = pars$rho, tau2 = pars$tau2,
                    ivar_map = mean(lat$sd^2), ivar_cut = sum(w_cut * lat$sd^2) / sum(w_cut),
                    ivar_rich = sum(w_rich * lat$sd^2) / sum(w_rich), exp_misclass = mean(w_cut),
                    rmse = NA_real_, mae = NA_real_, misclass = NA_real_, brier = NA_real_, cover50 = NA_real_, pinball50 = NA_real_,
                    secs = NA_real_)
  if (nrow(TE)) {                                              # test set: predictive (response) mean and SD
    pv <- predict(bst, data = feat(TE), gp_coords_pred = coords(TE), predict_var = TRUE, pred_latent = FALSE)
    mu <- as.numeric(pv$response_mean); sdt <- sqrt(pmax(as.numeric(pv$response_var), 1e-12)); y <- TE$y_log10
    lo <- mu + qnorm(0.25) * sdt; hi <- mu + qnorm(0.75) * sdt
    row$rmse      <- sqrt(mean((mu - y)^2)); row$mae <- mean(abs(mu - y))
    row$misclass  <- mean((mu > cut) != (y > cut))
    row$brier     <- mean((pnorm((mu - cut) / sdt) - (y > cut))^2)
    row$cover50   <- mean(y >= lo & y <= hi)
    row$pinball50 <- (alc_pinball(y, lo, 0.25) + alc_pinball(y, hi, 0.75)) / 2
  }
  row
}
select_batch <- function(pars, lat, TR, POOL, m, strategy) {
  if (strategy == "random") return(sample.int(nrow(POOL), m))
  if (startsWith(strategy, "alc_"))
    return(alc_greedy(coords(TR), pars, coords(POOL), m, "alc", sub("^alc_", "", strategy), G = G, mu = lat$mu, cut = cut,
                      verbose = FALSE)$pick)
  alc_greedy(coords(TR), pars, coords(POOL), m, strategy, track_grid = FALSE, verbose = FALSE)$pick
}

## ---- one strategy on one split ---------------------------------------------------------------------------------
run_bench <- function(scenario, seed, strategy) {
  sp <- bench_split(scenario, seed)
  TR <- mc[sp$train, ]; POOL <- mc[sp$pool, ]; TE <- mc[sp$test, ]
  budget <- min(BENCH_BUDGET, nrow(POOL))
  cat(sprintf("\n== %s | %s seed %d | %s: start %d, pool %d, test %d, budget %d (batches of %d) ==\n",
              TARGET, scenario, seed, strategy, nrow(TR), nrow(POOL), nrow(TE), budget, BENCH_BATCH))
  set.seed(SEED + 1000L * seed + match(strategy, BENCH_STRATEGIES, nomatch = 99L))
  res <- data.frame(); step <- 0L; n_added <- 0L
  repeat {
    t0   <- Sys.time()
    fit  <- fit_bench(TR); bst <- fit$bst; pars <- fit$pars
    lat  <- latent_grid(bst, pars, TR)
    if (BENCH_POOL_FRAC >= 1) TE <- POOL                       # score on the remaining pool
    row  <- score(bst, pars, lat, TR, POOL, TE, step, n_added, strategy, scenario, seed)
    alc_finalize(fit)
    done <- n_added >= budget || nrow(POOL) == 0
    if (!done) { m <- min(BENCH_BATCH, budget - n_added, nrow(POOL)); pk <- select_batch(pars, lat, TR, POOL, m, strategy) }
    row$secs <- as.numeric(difftime(Sys.time(), t0, units = "secs")); res <- rbind(res, row)
    cat(sprintf("  step %2d: n = %3d (+%3d)  rmse %.3f  misclass %.3f  pinball50 %.4f  ivar_map %.4f  (%.0f s)\n",
                step, nrow(TR), n_added, row$rmse, row$misclass, row$pinball50, row$ivar_map, row$secs))
    if (done) break
    TR <- rbind(TR, POOL[pk, ]); POOL <- POOL[-pk, ]
    n_added <- n_added + m; step <- step + 1L
  }
  f <- out_file(sprintf("alc_bench_%s_s%d_%s.csv", scenario, seed, strategy))
  write.csv(res, f, row.names = FALSE); cat("written:", f, "\n")
  invisible(res)
}

## ---- run ----------------------------------------------------------------------------------------------------
t_all <- Sys.time()
if (BENCH_ALL) {
  for (sc in BENCH_SCENARIOS) for (sd in BENCH_SEEDS) for (stg in BENCH_STRATEGIES) run_bench(sc, sd, stg)
} else {
  if (!exists("BENCH_SCENARIO")) BENCH_SCENARIO <- BENCH_SCENARIOS[1]
  if (!exists("BENCH_SEED"))     BENCH_SEED     <- BENCH_SEEDS[1]
  if (!exists("BENCH_STRATEGY")) BENCH_STRATEGY <- BENCH_STRATEGIES[1]
  run_bench(BENCH_SCENARIO, as.integer(BENCH_SEED), BENCH_STRATEGY)
}
cat(sprintf("71_alc_benchmark done in %.1f min\n", as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
