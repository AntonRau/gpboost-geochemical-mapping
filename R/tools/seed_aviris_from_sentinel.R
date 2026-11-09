## seed_aviris_from_sentinel.R -- give an AVIRIS run (SPECTRAL_SOURCE = "aviris" -> output[_nu..]_aviris/<TARGET>/)
## the tuning cache and the results of every model that does NOT depend on the spectral covariates -- the
## location-only models (GP, IDW, GPBoost, linear, boosting, RF, their quantile versions) and the element models --
## copied from the Sentinel run in output[_nu..]/<TARGET>/. These models are identical in both runs (same folds,
## same features, same TUNE_TAG), so run_all.R then re-tunes only the *_cov models and 40 / 50 / 61 still find all
## models in one folder for the paired comparison.
##
## Copied: nested_tuning/* and results/{1_mean,2_quantile,3_elements}/* whose file name does not contain "cov".
## Not copied: anything with "cov" (gpboost_cov, boost_cov, rf_cov, rfgp_cov, qboost_cov, qgpb_cov, quantile_*_cov,
## linear_cov, gp_cov ...), the k-means CV and UA-CQR summaries (40 / 50 write one table over all models and are
## re-run), stage 7 and the figures. Existing files in the destination are kept when they are newer.
##
## Usage (project root):  FIX_NU <- 0.5; TARGET <- "Cu"; source("R/tools/seed_aviris_from_sentinel.R")
##        several targets:  for (TARGET in c("Cu", "Fe")) source("R/tools/seed_aviris_from_sentinel.R")
## Dry run: SEED_DRY_RUN <- TRUE (lists the files, copies nothing).

if (!exists("TARGET")) TARGET <- "Cu"
if (!exists("FIX_NU"))  FIX_NU <- NULL
if (!exists("SEED_DRY_RUN")) SEED_DRY_RUN <- FALSE
nu_lab  <- if (is.null(FIX_NU)) "" else paste0("_nu", gsub("[^0-9]", "", unname(c("0.5" = "1/2", "1.5" = "3/2", "2.5" = "5/2")[as.character(FIX_NU)])))
src_dir <- file.path(getwd(), paste0("output", nu_lab), TARGET)
dst_dir <- file.path(getwd(), paste0("output", nu_lab, "_aviris"), TARGET)
if (!dir.exists(src_dir)) stop("Sentinel run not found: ", src_dir)
cat(sprintf("seed %s  <-  %s\n", dst_dir, src_dir))

seed_folder <- function(rel) {
  from <- file.path(src_dir, rel); to <- file.path(dst_dir, rel)
  if (!dir.exists(from)) return(c(copied = 0L, skipped = 0L, kept = 0L))
  dir.create(to, showWarnings = FALSE, recursive = TRUE)
  files <- list.files(from, full.names = FALSE, recursive = FALSE)
  files <- files[!dir.exists(file.path(from, files))]
  dep   <- grepl("cov", files, ignore.case = TRUE)              # spectral-covariate models: never copied
  n <- c(copied = 0L, skipped = sum(dep), kept = 0L)
  for (f in files[!dep]) {
    a <- file.path(from, f); b <- file.path(to, f)
    if (file.exists(b) && file.mtime(b) >= file.mtime(a)) { n["kept"] <- n["kept"] + 1L; next }
    if (!SEED_DRY_RUN) file.copy(a, b, overwrite = TRUE, copy.date = TRUE)
    n["copied"] <- n["copied"] + 1L
  }
  cat(sprintf("  %-22s copied %3d | kept newer %3d | skipped (covariate models) %3d%s\n", rel,
              n["copied"], n["kept"], n["skipped"], if (SEED_DRY_RUN) "  [dry run]" else ""))
  n
}
tot <- Reduce(`+`, lapply(c("nested_tuning", "results/1_mean", "results/2_quantile", "results/3_elements"), seed_folder))
cat(sprintf("done: %d files copied, %d kept, %d covariate-model files left for the AVIRIS run to re-tune\n",
            tot["copied"], tot["kept"], tot["skipped"]))
