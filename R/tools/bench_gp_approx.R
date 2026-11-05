## bench_gp_approx.R -- run time of the GP steps of the pipeline: exact GP vs Vecchia approximation.
##
## A TEST run, not for the report numbers: its own output folder (OUT_SUFFIX, 00_setup.R) with its own
## tuning cache, and a short tuning budget (NUM_TRY_NESTED = 10 instead of 100 random combinations).
## Only the scripts that fit a GP run, in the order of run_all.R:
##   prefill  nested tuning of GPBoost, GPBoost + cov, GPBoost + elements (60 folds, N_WORKERS in parallel)
##   11 12 13 GP fit / random CV / grid      15 GPBoost      16 GP + cov      18 GPBoost + cov
##   19c      RF + GP (the forest is tuned here, single-threaded, as in both variants)
##   20 22 21 23  quantile GP / GPBoost (location, + cov)    30 element models (GP + el., GPBoost + el., RF + GP + el.)
##   40       k-means CV of the GP models only (KM_ONLY)     50 UA-CQR of the quantile GP / GPBoost models + maps
## Not run: 01 / 03 data preparation (shared data/processed, read only), 10 IDW (its held-out CSV, which 12
## compares with, is copied from the main run), 19 linear, 19b boosting without GP, 19d grids, figures.
## GP_APPROX switches EVERY Matern GP (wrappers in functions/gp_helpers.R), including the workers of the
## prefill and of 50; the Vecchia runs use GP_NUM_NEIGHBORS neighbours.
##
## Settings (set before source()): GP_APPROX ("none" | "vecchia"), OUT_SUFFIX (required, e.g. "bench_vecchia"),
## NUM_TRY_NESTED (default 10), N_WORKERS, GP_NUM_NEIGHBORS (30), TARGET ("Cu"), FIX_NU (0.5).
## Output: output_nu12_<OUT_SUFFIX>/<TARGET>/results/bench_step_times.csv (one row per step, rewritten after
## every step, so a time-out keeps the finished steps), plus the per-fold times in
## nested_tuning/_prefill_progress.log and results/5_conformal/quantile_uacqr_progress.log.
## BENCH_COMPARE <- TRUE; source("R/tools/bench_gp_approx.R") puts the two variants side by side
## (R/tools/bench_gp_approx.sh does this when both are done).
## Usage on Euler: sbatch R/tools/bench_gp_approx.sh  (runs both variants in one job, same node)

if (!exists("TARGET"))         TARGET         <- "Cu"
if (!exists("FIX_NU"))         FIX_NU         <- 0.5
if (!exists("BENCH_COMPARE"))  BENCH_COMPARE  <- FALSE

## ---- comparison of the two variants (after both runs) -------------------------------------------
bench_compare <- function(target = TARGET, nu_dir = "output_nu12", sfx = c(exact = "bench_exact", vecchia = "bench_vecchia")) {
  d <- function(s, ...) file.path(getwd(), paste0(nu_dir, "_", s), target, ...)
  rd <- function(f) if (file.exists(f)) read.csv(f) else NULL
  st <- lapply(sfx, function(s) rd(d(s, "results", "bench_step_times.csv")))
  if (any(vapply(st, is.null, logical(1)))) stop("bench_step_times.csv missing for: ", paste(names(st)[vapply(st, is.null, logical(1))], collapse = ", "))
  m <- merge(st$exact[, c("step", "label", "minutes", "status")], st$vecchia[, c("step", "minutes", "status")],
             by = "step", suffixes = c("_exact", "_vecchia"), all = TRUE, sort = FALSE)
  m <- m[order(match(m$step, st$exact$step)), ]
  m <- rbind(m, data.frame(step = "total", label = "all steps", minutes_exact = sum(m$minutes_exact, na.rm = TRUE),
                           status_exact = "", minutes_vecchia = sum(m$minutes_vecchia, na.rm = TRUE), status_vecchia = ""))
  m$ratio_vecchia_exact <- round(m$minutes_vecchia / m$minutes_exact, 2)
  m$minutes_exact <- round(m$minutes_exact, 1); m$minutes_vecchia <- round(m$minutes_vecchia, 1)

  ## per-fold times of the two parallel stages, mean per model and scheme
  parse <- function(f, re, unit) {
    if (!file.exists(f)) return(NULL)
    x <- readLines(f); r <- regmatches(x, regexec(re, x, perl = TRUE)); r <- r[lengths(r) == 5]
    if (!length(r)) return(NULL)
    data.frame(model = trimws(vapply(r, `[`, "", 2)), scheme = vapply(r, `[`, "", 3),
               minutes = as.numeric(vapply(r, `[`, "", 5)) / unit)
  }
  folds <- lapply(sfx, function(s) rbind(
    parse(d(s, "nested_tuning", "_prefill_progress.log"),
          "^\\S+\\s+(\\S+)\\s+(random|kmeans)\\s+rep\\s+(\\d+).*\\(([0-9.]+) s\\)", 60),
    parse(d(s, "results", "5_conformal", "quantile_uacqr_progress.log"),
          "^\\s+(.+?)\\s+(random|kmeans)\\s+rep\\s+(\\d+) done \\(([0-9.]+) min\\)", 1)))
  fm <- NULL
  if (!is.null(folds$exact) && !is.null(folds$vecchia)) {
    ag <- lapply(folds, function(z) aggregate(minutes ~ model + scheme, z, function(v) c(mean = mean(v), n = length(v))))
    ag <- lapply(ag, function(z) data.frame(model = z$model, scheme = z$scheme, mean_min = z$minutes[, "mean"], n = z$minutes[, "n"]))
    fm <- merge(ag$exact, ag$vecchia, by = c("model", "scheme"), suffixes = c("_exact", "_vecchia"))
    fm$ratio_vecchia_exact <- round(fm$mean_min_vecchia / fm$mean_min_exact, 2)
    fm$mean_min_exact <- round(fm$mean_min_exact, 2); fm$mean_min_vecchia <- round(fm$mean_min_vecchia, 2)
  }

  ## do the two variants give the same answers? CV RMSE of the GP models, both schemes
  km <- lapply(sfx, function(s) rd(d(s, "results", "4_kmeans_cv", "kmeans_cv_metrics.csv")))
  acc <- NULL
  if (!any(vapply(km, is.null, logical(1)))) {
    acc <- merge(km$exact[, c("model", "scheme", "rmse_log10")], km$vecchia[, c("model", "scheme", "rmse_log10")],
                 by = c("model", "scheme"), suffixes = c("_exact", "_vecchia"))
    acc$diff <- round(acc$rmse_log10_vecchia - acc$rmse_log10_exact, 4)
  }
  out <- d(sfx[["vecchia"]], "results")
  write.csv(m, file.path(out, "bench_compare_steps.csv"), row.names = FALSE)
  if (!is.null(fm))  write.csv(fm,  file.path(out, "bench_compare_folds.csv"), row.names = FALSE)
  if (!is.null(acc)) write.csv(acc, file.path(out, "bench_compare_rmse.csv"), row.names = FALSE)
  cat("\n== Run time per step (minutes), exact GP vs Vecchia ==\n"); print(m, row.names = FALSE)
  if (!is.null(fm))  { cat("\n== Mean time per fold (minutes), parallel stages ==\n"); print(fm, row.names = FALSE) }
  if (!is.null(acc)) { cat("\n== CV RMSE (log10), exact vs Vecchia ==\n"); print(acc, row.names = FALSE) }
  cat(sprintf("\nWritten to %s/bench_compare_*.csv\n", out))
  invisible(list(steps = m, folds = fm, rmse = acc))
}
if (isTRUE(BENCH_COMPARE)) { bench_compare(); rm(BENCH_COMPARE) } else {

## ---- one variant -----------------------------------------------------------------------------
if (!exists("GP_APPROX"))  stop("set GP_APPROX (\"none\" or \"vecchia\") before source()")
if (!exists("OUT_SUFFIX") || !nzchar(OUT_SUFFIX)) stop("set OUT_SUFFIX before source(): the test run needs its own output folder")
if (!exists("NUM_TRY_NESTED"))   NUM_TRY_NESTED   <- 10L
if (!exists("GP_NUM_NEIGHBORS")) GP_NUM_NEIGHBORS <- 30L
if (!exists("N_WORKERS"))        N_WORKERS        <- max(1L, parallel::detectCores(logical = FALSE) - 1L)
.BENCH <- list(TARGET = TARGET, FIX_NU = FIX_NU, GP_APPROX = GP_APPROX, GP_NUM_NEIGHBORS = GP_NUM_NEIGHBORS,
               OUT_SUFFIX = OUT_SUFFIX, NUM_TRY_NESTED = NUM_TRY_NESTED, N_WORKERS = N_WORKERS,
               RF_THREADS = 1L)                    # forests single-threaded, like the GPs (OMP_NUM_THREADS = 1)
list2env(.BENCH, globalenv())
source("R/0_data/00_setup.R")
if (!grepl(paste0("_", OUT_SUFFIX), OUT_BASE, fixed = TRUE)) stop("output folder ", OUT_BASE, " is not the test folder")
.BENCH$file <- file.path(RES_ROOT, "bench_step_times.csv")
dir.create(RES_ROOT, showWarnings = FALSE, recursive = TRUE)
.BENCH$host <- Sys.info()[["nodename"]]
.BENCH$cpu  <- tryCatch(sub(".*:\\s*", "", grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1]),
                        error = function(e) NA_character_)
cat(sprintf("[bench] GP_APPROX = %s (%d neighbours), %d tuning combinations, %d workers, %s on %s (%s), gpboost %s\n",
            GP_APPROX, GP_NUM_NEIGHBORS, NUM_TRY_NESTED, N_WORKERS, TARGET, .BENCH$host, .BENCH$cpu,
            as.character(utils::packageVersion("gpboost"))))

## 12 compares the GP with IDW on the same folds: take IDW's held-out predictions from the main run
.idw <- file.path(PROJECT_ROOT, sub(paste0("_", OUT_SUFFIX, "$"), "", basename(OUT_BASE)), TARGET,
                  "results", "1_mean", "idw_random_heldout_predictions.csv")

.BENCH$steps <- list(
  list(id = "prefill", label = "nested tuning GPBoost / + cov / + elements (parallel)", pre = function()
         assign("PREFILL_MODELS", c("gpboost_cov", "gpboost_elements", "gpboost"), envir = globalenv()),
       path = "R/tools/nested_prefill.R"),
  list(id = "11",  label = "GP fit on all localities",        path = "R/1_mean/11_gp_fit.R"),
  list(id = "12",  label = "GP random CV",                    path = "R/1_mean/12_gp_cv.R", pre = function() {
         if (file.exists(.idw)) file.copy(.idw, out_file(basename(.idw)), overwrite = TRUE)
         else source("R/1_mean/10_idw.R", local = FALSE) }),
  list(id = "13",  label = "GP prediction grid",              path = "R/1_mean/13_gp_grid.R"),
  list(id = "15",  label = "GPBoost",                         path = "R/1_mean/15_gpboost.R"),
  list(id = "16",  label = "GP + cov",                        path = "R/1_mean/16_gp_cov.R"),
  list(id = "18",  label = "GPBoost + cov",                   path = "R/1_mean/18_gpboost_cov.R"),
  list(id = "19c", label = "RF + GP (with RF)",               path = "R/1_mean/19c_rf.R"),
  list(id = "20",  label = "Quantile GP (ALD) + Gauss",       path = "R/2_quantile/20_quantile_gp.R"),
  list(id = "22",  label = "Quantile GPBoost",                path = "R/2_quantile/22_quantile_gpboost.R"),
  list(id = "21",  label = "Quantile GP + cov",               path = "R/2_quantile/21_quantile_gp_cov.R"),
  list(id = "23",  label = "Quantile GPBoost + cov",          path = "R/2_quantile/23_quantile_gpboost_cov.R"),
  list(id = "30",  label = "element models",                  path = "R/3_elements/30_elements.R"),
  list(id = "40",  label = "k-means CV, GP models only",      path = "R/4_kmeans_cv/40_kmeans_cv.R", pre = function()
         assign("KM_ONLY", "^(Quantile )?(GP|RF \\+ GP)", envir = globalenv())),
  list(id = "50",  label = "UA-CQR quantile GP / GPBoost + maps (parallel)", path = "R/5_conformal/50_quantile_uacqr.R",
       pre = function() assign("RUN_FAMILIES", c("gp", "gpboost", "elements"), envir = globalenv())))
.BENCH$times <- data.frame()

for (.s in .BENCH$steps) {
  list2env(.BENCH[c("TARGET", "FIX_NU", "GP_APPROX", "GP_NUM_NEIGHBORS", "OUT_SUFFIX", "NUM_TRY_NESTED",
                    "N_WORKERS", "RF_THREADS")], globalenv())       # scripts may remove their per-run settings
  cat("\n", strrep("=", 70), sprintf("\n  >> [bench %s] %s  %s   (%s)\n", GP_APPROX, .s$id, .s$label, .s$path),
      strrep("=", 70), "\n", sep = "")
  .t0 <- Sys.time()
  .st <- tryCatch({ if (!is.null(.s$pre)) .s$pre(); source(.s$path, local = FALSE); "ok" },
                  error = function(e) paste("FAILED:", conditionMessage(e)))
  .t1 <- Sys.time()
  .BENCH$times <- rbind(.BENCH$times, data.frame(
    variant = if (identical(.BENCH$GP_APPROX, "none")) "exact" else .BENCH$GP_APPROX,
    gp_approx = .BENCH$GP_APPROX, num_neighbors = .BENCH$GP_NUM_NEIGHBORS, num_try = .BENCH$NUM_TRY_NESTED,
    workers = .BENCH$N_WORKERS, step = .s$id, label = .s$label, script = .s$path,
    minutes = as.numeric(difftime(.t1, .t0, units = "mins")), status = .st,
    started = format(.t0, "%Y-%m-%d %H:%M:%S"), finished = format(.t1, "%Y-%m-%d %H:%M:%S"),
    host = .BENCH$host, cpu = .BENCH$cpu))
  write.csv(.BENCH$times, .BENCH$file, row.names = FALSE)
  cat(sprintf("   [bench %s] %s %s in %.1f min\n", .BENCH$GP_APPROX, .s$id, .st, tail(.BENCH$times$minutes, 1)))
}
cat(sprintf("\n[bench %s] all steps done in %.1f min -> %s\n", .BENCH$GP_APPROX, sum(.BENCH$times$minutes), .BENCH$file))
print(.BENCH$times[, c("step", "label", "minutes", "status")], row.names = FALSE)
}
