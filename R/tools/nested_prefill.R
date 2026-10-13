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
if (!exists("DO_SPATIAL"))      DO_SPATIAL <- TRUE
## models with a tuned booster; order = queue order (GP models first: they are the slow ones)
if (!exists("PREFILL_MODELS"))  PREFILL_MODELS  <- c("gpboost_cov", "gpboost_elements", "gpboost", "boost_elements")
if (!exists("PREFILL_REVERSE")) PREFILL_REVERSE <- FALSE   # TRUE: folds of each model from the last rep down

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/spatial_folds.R")
source("functions/elements.R")
source("functions/tuning.R")

## ---- the GP covariance type / FEATURES each model's scripts use (from the saved configs) ----
FB  <- list(gp_cov = "matern", features = "pca", n_pc = 3L)
CF  <- list(gpboost          = load_gpb_config("gpboost",          FB),
            gpboost_cov      = load_gpb_config("gpboost_cov",      FB),
            gpboost_elements = load_gpb_config("gpboost_elements", FB))
mc  <- if (file.exists(file.path(PROC_DIR, "covariates_at_localities.csv"))) add_cov_localities(model) else NULL
EL  <- if (file.exists(RAW_CSV)) elements_data(model) else NULL
DAT <- list(gpboost = model, gpboost_cov = mc, gpboost_elements = EL$me, boost_elements = EL$me)

## ---- outer folds: the 20 random folds (as 15/18/30) and the 15 spatial folds (as 40) ----------
rs <- splits[splits$scheme == "random", ]
FOLDS <- list()
if (DO_RANDOM) for (r in sort(unique(rs$rep_id)))
  FOLDS[[length(FOLDS) + 1]] <- list(scheme = "random", rep = r,
                                     test = rs$CLUSTER_ID[rs$rep_id == r & rs$role == "test"])
if (DO_SPATIAL) {
  f_sp <- file.path(PROC_DIR, "spatial_block_folds.csv")         # written by 40 (same buffer)
  if (!file.exists(f_sp)) stop("run 40_spatial_cv.R once (or set DO_SPATIAL <- FALSE): ", f_sp, " missing")
  sp <- read.csv(f_sp)
  for (r in sort(unique(sp$rep_id)))
    FOLDS[[length(FOLDS) + 1]] <- list(scheme = "spatial", rep = r,
                                       train = sp$CLUSTER_ID[sp$rep_id == r & sp$role == "train"])
}
Q_REPS_RANDOM <- 10L                                             # quantile models: first 10 random folds
rand_reps <- sort(unique(rs$rep_id))

## ---- job list: one job per (model, fold) not yet in the cache --------------------------------
train_rows <- function(dat, fo) if (fo$scheme == "random") dat[!dat$CLUSTER_ID %in% fo$test, ] else
                                                          dat[dat$CLUSTER_ID %in% fo$train, ]
cached <- function(m, fo, ids) {
  f <- file.path(NEST_DIR, sprintf("%s_%s_rep%02d.rds", m, fo$scheme, as.integer(fo$rep)))
  file.exists(f) && identical(readRDS(f)$train_ids, sort(ids))
}
JOBS <- list()
for (m in PREFILL_MODELS) {
  if (is.null(DAT[[m]])) next
  for (fo in if (PREFILL_REVERSE) rev(FOLDS) else FOLDS) {
    ids <- train_rows(DAT[[m]], fo)$CLUSTER_ID
    q   <- m == "boost_elements" && (fo$scheme == "spatial" || fo$rep %in% head(rand_reps, Q_REPS_RANDOM))
    if (cached(m, fo, ids) && (!q || cached("qboost_elements", fo, ids))) next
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
  fl   <- inner_folds(tr, j$scheme)                     # NULL for random folds (= 15/18/30)
  t0   <- Sys.time()
  tune <- switch(j$model,
    gpboost          = function() tune_gpb(feat(tr), tr$y_log10, gp_coords = feat(tr),
                                           gp_cov = CF$gpboost$gp_cov, folds = fl),
    gpboost_cov      = function() { ctx <- gpb_feat_ctx(tr, CF$gpboost_cov$features, CF$gpboost_cov$n_pc)
                                    tune_gpb(gpb_feat(tr, ctx, CF$gpboost_cov$features), tr$y_log10,
                                             gp_coords = feat(tr), gp_cov = CF$gpboost_cov$gp_cov, folds = fl) },
    gpboost_elements = function() tune_gpb(EL$ftree(tr), tr$y_log10, gp_coords = feat(tr),
                                           gp_cov = CF$gpboost_elements$gp_cov, folds = fl),
    boost_elements   = function() tune_gpb(EL$ftree(tr), tr$y_log10, folds = fl))
  cf <- nested_cfg(j$model, j$scheme, j$rep, tr$CLUSTER_ID, tune)
  if (isTRUE(j$qboost)) {                               # quantile-loss boosting (30 / 40), uses the boosting config
    cb <- cf; cb$params$objective <- "regression"
    nested_cfg("qboost_elements", j$scheme, j$rep, tr$CLUSTER_ID, function() list(params = cb$params,
      nrounds = vapply(c(lo = 0.25, hi = 0.75), function(tau)
        tune_nrounds_q(EL$ftree(tr), tr$y_log10, cb$params, tau, folds = fl), integer(1))))
  }
  line <- sprintf("%s  %-16s %-7s rep %2d  nrounds=%s  (%.0f s)", format(Sys.time(), "%H:%M:%S"),
                  j$model, j$scheme, as.integer(j$rep), paste(cf$nrounds, collapse = "/"),
                  as.numeric(difftime(Sys.time(), t0, units = "secs")))
  cat(line, "\n", file = file.path(NEST_DIR, "_prefill_progress.log"), append = TRUE)
  line
}

## ---- workers: one thread each, same project + helpers ---------------------------------------
dir.create(NEST_DIR, showWarnings = FALSE, recursive = TRUE)
cl <- parallel::makeCluster(N_WORKERS)
proj <- getwd()
parallel::clusterExport(cl, "proj")
parallel::clusterEvalQ(cl, {
  Sys.setenv(OMP_NUM_THREADS = "1")                     # before gpboost loads: one thread per worker
  setwd(proj)
  suppressMessages({ source("R/0_data/02_load_data.R"); source("functions/gp_helpers.R")
                     source("functions/covariates.R"); source("functions/elements.R") })
  TUNE_THREADS <- 1L
  source("functions/tuning.R")
  NULL })
parallel::clusterExport(cl, c("DAT", "CF", "EL", "run_job"))
t_all <- Sys.time()
res <- tryCatch(parallel::parLapplyLB(cl, JOBS, function(j)
  tryCatch(run_job(j), error = function(e) paste("FAILED", j$model, j$scheme, j$rep, conditionMessage(e)))),
  finally = parallel::stopCluster(cl))
cat(unlist(res), sep = "\n")
cat(sprintf("\nNested prefill done: %d folds in %.1f h\n", length(JOBS),
            as.numeric(difftime(Sys.time(), t_all, units = "hours"))))
}
