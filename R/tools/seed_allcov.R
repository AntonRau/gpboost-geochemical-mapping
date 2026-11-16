## seed_allcov.R -- give an all-covariates run (COV_FEATURES = "all" -> output[_nu..][_aviris]_allcov/<TARGET>/) the
## tuning cache and the results of every model that does NOT depend on the tree features, copied from the "pca"
## run of the SAME sensor in output[_nu..][_aviris]/<TARGET>/:
##   1. location-only models, element models and the linear + cov models' inputs: nested_tuning/* and
##      results/{1_mean,2_quantile,3_elements}/* whose file name does not contain "cov" (same rule and same
##      reasons as seed_aviris_from_sentinel.R: identical folds, features and TUNE_TAG in both runs)
##   2. GPBoost + cov: in an all-covariates run this IS the model "GPBoost + cov (all)" of the "pca" run (18 with
##      FEATURES = "all": same features, same tuning call, same folds), so its fold configs
##      nested_tuning/gpboost_covall_<scheme>_repNN.rds are copied as gpboost_cov_<scheme>_repNN.rds and its
##      full-data config results/1_mean/gpboost_covall_config.rds as gpboost_cov_config.rds. If they do not exist,
##      the run tunes GPBoost + cov itself.
## Not copied: every other tree + cov cache (boost_cov, qboost_cov, rf_cov, qgpb_cov: tuned on the 3 covariate
## PCs, re-tuned by the run on all covariates), log files, the k-means CV and UA-CQR tables, stage 7, figures.
## Existing files in the destination are kept (newer file wins for the plain copies).
##
## Usage (project root):  FIX_NU <- 0.5; SPECTRAL_SOURCE <- "aviris"; TARGET <- "Cu"; source("R/tools/seed_allcov.R")
##        several targets:  for (TARGET in c("Cu", "Fe")) source("R/tools/seed_allcov.R")
## SPECTRAL_SOURCE: variable or environment variable, default "sentinel". Dry run: SEED_DRY_RUN <- TRUE.

if (!exists("TARGET")) TARGET <- "Cu"
if (!exists("FIX_NU"))  FIX_NU <- NULL
if (!exists("SEED_DRY_RUN")) SEED_DRY_RUN <- FALSE
.src    <- tolower(if (exists("SPECTRAL_SOURCE")) SPECTRAL_SOURCE else Sys.getenv("SPECTRAL_SOURCE", "sentinel"))
nu_lab  <- if (is.null(FIX_NU)) "" else paste0("_nu", gsub("[^0-9]", "", unname(c("0.5" = "1/2", "1.5" = "3/2", "2.5" = "5/2")[as.character(FIX_NU)])))
base    <- paste0("output", nu_lab, if (identical(.src, "aviris")) "_aviris" else "")
src_dir <- file.path(getwd(), base, TARGET)
dst_dir <- file.path(getwd(), paste0(base, "_allcov"), TARGET)
if (!dir.exists(src_dir)) stop("\"pca\" run not found: ", src_dir)
cat(sprintf("seed %s  <-  %s\n", dst_dir, src_dir))

seed_folder <- function(rel) {
  from <- file.path(src_dir, rel); to <- file.path(dst_dir, rel)
  if (!dir.exists(from)) return(c(copied = 0L, skipped = 0L, kept = 0L))
  dir.create(to, showWarnings = FALSE, recursive = TRUE)
  files <- list.files(from, full.names = FALSE, recursive = FALSE)
  files <- files[!dir.exists(file.path(from, files))]
  dep   <- grepl("cov", files, ignore.case = TRUE) | grepl("\\.log$", files)   # covariate models, logs: never copied
  n <- c(copied = 0L, skipped = sum(dep), kept = 0L)
  for (f in files[!dep]) {
    a <- file.path(from, f); b <- file.path(to, f)
    if (file.exists(b) && file.mtime(b) >= file.mtime(a)) { n["kept"] <- n["kept"] + 1L; next }
    if (!SEED_DRY_RUN) file.copy(a, b, overwrite = TRUE, copy.date = TRUE)
    n["copied"] <- n["copied"] + 1L
  }
  cat(sprintf("  %-22s copied %3d | kept newer %3d | skipped (covariate models, logs) %3d%s\n", rel,
              n["copied"], n["kept"], n["skipped"], if (SEED_DRY_RUN) "  [dry run]" else ""))
  n
}
tot <- Reduce(`+`, lapply(c("nested_tuning", "results/1_mean", "results/2_quantile", "results/3_elements"), seed_folder))

## GPBoost + cov (all) of the "pca" run -> GPBoost + cov of the all-covariates run
n_fold <- 0L
ff <- list.files(file.path(src_dir, "nested_tuning"), "^gpboost_covall_(random|kmeans)_rep[0-9]+\\.rds$")
for (f in ff) {
  b <- file.path(dst_dir, "nested_tuning", sub("^gpboost_covall_", "gpboost_cov_", f))
  if (file.exists(b)) next
  if (!SEED_DRY_RUN) { z <- readRDS(file.path(src_dir, "nested_tuning", f)); z$model <- "gpboost_cov"; saveRDS(z, b) }
  n_fold <- n_fold + 1L
}
f_cfg <- file.path(src_dir, "results", "1_mean", "gpboost_covall_config.rds")
t_cfg <- file.path(dst_dir, "results", "1_mean", "gpboost_cov_config.rds")
has_cfg <- file.exists(f_cfg) && identical(readRDS(f_cfg)$features, "all")
if (has_cfg && !file.exists(t_cfg) && !SEED_DRY_RUN) file.copy(f_cfg, t_cfg, copy.date = TRUE)
cat(sprintf("  GPBoost + cov (all) -> GPBoost + cov: %d fold configs copied (%d found), full-data config %s%s\n",
            n_fold, length(ff), if (has_cfg) "in place" else "not found", if (SEED_DRY_RUN) "  [dry run]" else ""))
if (!length(ff)) cat("  (no gpboost_covall fold configs in the \"pca\" run: the all-covariates run tunes GPBoost + cov itself)\n")
cat(sprintf("done: %d files copied, %d kept, %d covariate-model / log files left out\n", tot["copied"], tot["kept"], tot["skipped"]))
