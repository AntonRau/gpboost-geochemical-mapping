## nested_prefill.R -- tune the NESTED-CV folds IN PARALLEL (optional speed-up).
##
## Nested CV tunes the booster once per outer fold (functions/tuning.R). The folds are
## independent, but one GPBoost fit on ~720 points cannot keep many cores busy, so the scripts
## run far below full CPU. This script farms the fold tunings out to N_WORKERS R processes (one
## thread each) and writes the SAME cache files output/nested_tuning/<model>_<scheme>_rep<rr>.rds
## that 15 / 22 / 18 / 23 / 40 / 30 read. Those scripts (or run_all.R) then find the folds already
## tuned and only do the quick fits. Results are identical in method: same training rows, same
## tuning call, same seeds as in the scripts.
##
## Can run in a SECOND R session while run_all.R is running: a fold already in the cache is
## skipped; if both happen to tune the same fold at the same time it is merely tuned twice.
## Progress: output/nested_tuning/_prefill_progress.log (one line per finished fold).
##
## Run from the project root:  source("R/tools/nested_prefill.R")

## Settings can be set BEFORE source() to override the defaults, e.g. for a second helper session
## that works from the other end of the queue:
##   N_WORKERS <- 2L; PREFILL_MODELS <- c("boost_elements", "gpboost"); PREFILL_REVERSE <- TRUE
##   source("R/tools/nested_prefill.R")
if (!exists("N_WORKERS"))       N_WORKERS  <- max(1L, parallel::detectCores(logical = FALSE) - 1L)
if (!exists("DO_RANDOM"))       DO_RANDOM  <- TRUE
if (!exists("DO_KMEANS"))       DO_KMEANS  <- TRUE
## models with a tuned booster; order = queue order (GP models first: they are the slow ones)
if (!exists("PREFILL_MODELS"))  PREFILL_MODELS  <- c("gpboost_cov", "gpboost_elements", "gpboost", "boost_elements",
                                                     "boost_coords", "boost_cov",   # boost_*: no GP (19b / 30 / 40)
                                                     "rf_coords", "rf_cov", "rf_elements")   # rf_*: 19c / 40
## "gpboost_covall" (18 with FEATURES = "all", trees on all 24 covariates; stage 7 design model) is not in the
## default queue: PREFILL_MODELS <- "gpboost_covall" tunes its folds (R/tools/alc.sh tune)
if (!exists("PREFILL_REVERSE")) PREFILL_REVERSE <- FALSE   # TRUE: folds of each model from the last rep down

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/elements.R")
source("functions/tuning.R")
source("functions/rf.R")

## ---- the GP covariance type / FEATURES each model's scripts use (from the saved configs) ----
FB  <- list(gp_cov = "matern", features = COV_FEATURES, n_pc = COV_N_PC)   # the run's tree features (00_setup.R)
CF  <- list(gpboost          = load_gpb_config("gpboost",          FB),
            gpboost_cov      = load_gpb_config("gpboost_cov",      FB),
            gpboost_covall   = load_gpb_config("gpboost_covall",   c(FB, list(features = "all"))),
            gpboost_elements = load_gpb_config("gpboost_elements", FB))
mc  <- if (file.exists(.cov_loc_path())) add_cov_localities(model) else NULL
EL  <- if (file.exists(RAW_CSV)) elements_data(model) else NULL
DAT <- list(gpboost = model, gpboost_cov = mc, gpboost_covall = mc, gpboost_elements = EL$me, boost_elements = EL$me,
            boost_coords = model, boost_cov = mc, rf_coords = model, rf_cov = mc, rf_elements = EL$me)
FX_NOGP <- list(coords = nogp_features("coords"),
                cov    = nogp_features("cov", CF$gpboost_cov$features, CF$gpboost_cov$n_pc))
FX_RF <- list(coords = rf_features("coords"),
              cov    = rf_features("cov", CF$gpboost_cov$features, CF$gpboost_cov$n_pc),
              elements = if (!is.null(EL)) rf_features("elements", el = EL))
qname <- function(m) paste0(sub("^boost_", "qboost_", m), "_q")      # quantile-loss cache of a boost_* model

## ---- outer folds: random 10-fold (as 15/18/30) and k-means 10-fold (as 40), functions/cv_folds.R ----
rs <- scheme_folds(splits, "random")
FOLDS <- list()
for (sc in c(if (DO_RANDOM) "random", if (DO_KMEANS) "kmeans")) {
  fs <- scheme_folds(splits, sc)
  for (r in sort(unique(fs$rep_id)))
    FOLDS[[length(FOLDS) + 1]] <- list(scheme = sc, rep = r,
                                       train = fs$CLUSTER_ID[fs$rep_id == r & fs$role == "train"])
}
Q_REPS_RANDOM <- 10L                                             # quantile models: random folds used (all 10)
rand_reps <- sort(unique(rs$rep_id))

## ---- job list: one job per (model, fold) not yet in the cache --------------------------------
train_rows <- function(dat, fo) dat[dat$CLUSTER_ID %in% fo$train, ]
cached <- function(m, fo, ids) {                                 # same check as nested_cfg (cache_ok, tuning.R)
  f <- file.path(NEST_DIR, sprintf("%s_%s_rep%02d.rds", m, fo$scheme, as.integer(fo$rep)))
  file.exists(f) && cache_ok(readRDS(f), ids)
}
JOBS <- list()
for (m in PREFILL_MODELS) {
  if (is.null(DAT[[m]])) next
  for (fo in if (PREFILL_REVERSE) rev(FOLDS) else FOLDS) {
    ids <- train_rows(DAT[[m]], fo)$CLUSTER_ID
    q   <- startsWith(m, "boost_") && (fo$scheme == "kmeans" || fo$rep %in% head(rand_reps, Q_REPS_RANDOM))
    if (cached(m, fo, ids) && (!q || cached(qname(m), fo, ids))) next
    JOBS[[length(JOBS) + 1]] <- list(model = m, scheme = fo$scheme, rep = fo$rep, ids = ids, qboost = q)
  }
}
## run_all is working through 15's random folds right now -> put those last
key <- vapply(JOBS, function(j) j$model == "gpboost" && j$scheme == "random", logical(1))
JOBS <- c(JOBS[!key], JOBS[key])
cat(sprintf("Nested prefill: %d fold tunings to do on %d workers (%d physical cores)\n",
            length(JOBS), N_WORKERS, parallel::detectCores(logical = FALSE)))
print(table(model = vapply(JOBS, `[[`, "", "model"), scheme = vapply(JOBS, `[[`, "", "scheme")))
if (!length(JOBS)) { cat("Nothing to do -- all folds are cached.\n") } else {

## ---- one job = the exact tuning call of the scripts, for one fold ---------------------------
run_job <- function(j) {
  feat <- function(df) as.matrix(df[, c("X_km", "Y_km")])
  tr   <- DAT[[j$model]][DAT[[j$model]]$CLUSTER_ID %in% j$ids, ]
  fl   <- if (j$scheme == "random") NULL else inner_folds(tr, j$scheme)   # NULL = random INNER_K-fold (= 15/18/30)
  t0   <- Sys.time()
  tune <- switch(j$model,
    gpboost          = function() tune_gpb(feat(tr), tr$y_log10, gp_coords = feat(tr),
                                           gp_cov = CF$gpboost$gp_cov, folds = fl),
    gpboost_cov      = function() { ctx <- gpb_feat_ctx(tr, CF$gpboost_cov$features, CF$gpboost_cov$n_pc)
                                    tune_gpb(gpb_feat(tr, ctx, CF$gpboost_cov$features), tr$y_log10,
                                             gp_coords = feat(tr), gp_cov = CF$gpboost_cov$gp_cov, folds = fl) },
    gpboost_covall   = function() tune_gpb(gpb_feat(tr, list(), "all"), tr$y_log10, gp_coords = feat(tr),
                                           gp_cov = CF$gpboost_covall$gp_cov, folds = fl),
    gpboost_elements = function() tune_gpb(EL$ftree(tr), tr$y_log10, gp_coords = feat(tr),
                                           gp_cov = CF$gpboost_elements$gp_cov, folds = fl),
    boost_elements   = function() tune_gpb(EL$ftree(tr), tr$y_log10, folds = fl),
    boost_coords     = function() tune_boost_nogp(FX_NOGP$coords, tr, folds = fl),
    boost_cov        = function() tune_boost_nogp(FX_NOGP$cov,    tr, folds = fl),
    rf_coords        = function() tune_rf(FX_RF$coords,   tr, RF_TAU, folds = rf_folds(tr, j$scheme)),    # mean + QRF configs in one
    rf_cov           = function() tune_rf(FX_RF$cov,      tr, RF_TAU, folds = rf_folds(tr, j$scheme)),
    rf_elements      = function() tune_rf(FX_RF$elements, tr, RF_TAU, folds = rf_folds(tr, j$scheme)))
  cf <- nested_cfg(j$model, j$scheme, j$rep, tr$CLUSTER_ID, tune)
  if (isTRUE(j$qboost)) {                               # quantile-loss boosting (19b / 30 / 40): own tuning per tau
    taus <- c(lo = 0.25, hi = 0.75)
    nested_cfg(qname(j$model), j$scheme, j$rep, tr$CLUSTER_ID, switch(j$model,
      boost_elements = function() tune_qboost(EL$ftree(tr), tr$y_log10, taus, folds = fl),
      boost_coords   = function() tune_qboost_nogp(FX_NOGP$coords, tr, taus, folds = fl),
      boost_cov      = function() tune_qboost_nogp(FX_NOGP$cov,    tr, taus, folds = fl)))
  }
  line <- sprintf("%s  %-16s %-7s rep %2d  %s  (%.0f s)", format(Sys.time(), "%H:%M:%S"),
                  j$model, j$scheme, as.integer(j$rep),
                  if (startsWith(j$model, "rf_")) sprintf("mtry=%d node=%d", as.integer(cf$mean$mtry), as.integer(cf$mean$min.node.size))
                  else paste0("nrounds=", paste(cf$nrounds, collapse = "/")),
                  as.numeric(difftime(Sys.time(), t0, units = "secs")))
  cat(line, "\n", file = file.path(NEST_DIR, "_prefill_progress.log"), append = TRUE)
  line
}

## ---- workers: one thread each, same project + helpers ---------------------------------------
dir.create(NEST_DIR, showWarnings = FALSE, recursive = TRUE)
## start the workers one after another (as in 50): with many workers the default parallel start-up
## can time out on a cluster node; if it still fails, retry with half the workers
cl <- NULL; n_w <- N_WORKERS
while (is.null(cl) && n_w >= 1) {
  cl <- tryCatch(parallel::makeCluster(n_w, setup_strategy = "sequential", setup_timeout = 600),
                 error = function(e) { message("cluster start-up with ", n_w, " workers failed (",
                                               conditionMessage(e), ")"); NULL })
  if (is.null(cl)) n_w <- n_w %/% 2L
}
if (is.null(cl)) stop("could not start any worker")
cat(sprintf("%d workers running\n", length(cl)))
proj <- getwd()
parallel::clusterExport(cl, c("proj", "TARGET", "FIX_NU", "OUT_SUFFIX", "INNER_K", "NUM_TRY_NESTED", "NUM_TRY_QGPB", "GP_APPROX", "GP_NUM_NEIGHBORS"))   # same nu (+ output folder), inner folds and search budget as this session
parallel::clusterEvalQ(cl, {
  Sys.setenv(OMP_NUM_THREADS = "1")                     # before gpboost loads: one thread per worker
  setwd(proj)
  suppressMessages({ source("R/0_data/02_load_data.R"); source("functions/gp_helpers.R")
                     source("functions/covariates.R"); source("functions/elements.R") })
  TUNE_THREADS <- 1L; RF_THREADS <- 1L
  source("functions/tuning.R"); source("functions/rf.R")
  NULL })
parallel::clusterExport(cl, c("DAT", "CF", "EL", "FX_NOGP", "FX_RF", "qname", "run_job"))
t_all <- Sys.time()
## chunk.size = 1: one fold per dispatch (the default hands out chunks of consecutive folds, each worked off by ONE
## worker, so slow folds of the same model queue behind each other while other workers are idle)
res <- tryCatch(parallel::parLapplyLB(cl, JOBS, function(j)
  tryCatch(run_job(j), error = function(e) paste("FAILED", j$model, j$scheme, j$rep, conditionMessage(e))),
  chunk.size = 1L),
  finally = parallel::stopCluster(cl))
cat(unlist(res), sep = "\n")
cat(sprintf("\nNested prefill done: %d folds in %.1f h\n", length(JOBS),
            as.numeric(difftime(Sys.time(), t_all, units = "hours"))))
}
