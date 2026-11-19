## seed_seamfix.R -- give a seam-corrected AVIRIS run (AVIRIS_SEAMFIX = TRUE -> output[_nu..]_aviris_seamfix[_allcov]/<TARGET>/)
## the tuning cache and the results of every model WITHOUT spectral covariates -- location-only and element models --
## copied from the uncorrected AVIRIS run of the same design (output[_nu..]_aviris[_allcov]/<TARGET>/). These models are
## identical in both runs (same folds, features and TUNE_TAG), so run_all.R then re-tunes only the covariate models.
##
## Copied: nested_tuning/* and results/{1_mean,2_quantile,3_elements}/* whose file name does not contain "cov"
## (the rule of seed_aviris_from_sentinel.R and seed_allcov.R). Never copied: anything with "cov" (gpboost_cov,
## boost_cov, rf_cov, rfgp_cov, qboost_cov, qgpb_cov, quantile_*_cov, linear_cov, gp_cov ...: tuned or fitted on the
## uncorrected covariates), logs, the k-means CV and UA-CQR tables (40 / 50 are re-run), stage 7 and the figures.
## Existing files in the destination are kept when they are newer.
##
## Usage (project root):  FIX_NU <- 0.5; COV_FEATURES <- "all"; TARGET <- "Cu"; source("R/tools/seed_seamfix.R")
##        several targets:  for (TARGET in c("Cu", "Fe")) source("R/tools/seed_seamfix.R")
## COV_FEATURES: variable or environment variable, default "pca". Dry run: SEED_DRY_RUN <- TRUE.

if (!exists("TARGET")) TARGET <- "Cu"
if (!exists("FIX_NU"))  FIX_NU <- NULL
if (!exists("SEED_DRY_RUN")) SEED_DRY_RUN <- FALSE
.feat   <- tolower(if (exists("COV_FEATURES")) COV_FEATURES else Sys.getenv("COV_FEATURES", "pca"))
nu_lab  <- if (is.null(FIX_NU)) "" else paste0("_nu", gsub("[^0-9]", "", unname(c("0.5" = "1/2", "1.5" = "3/2", "2.5" = "5/2")[as.character(FIX_NU)])))
.allcov <- if (identical(.feat, "all")) "_allcov" else ""
src_dir <- file.path(getwd(), paste0("output", nu_lab, "_aviris", .allcov), TARGET)
dst_dir <- file.path(getwd(), paste0("output", nu_lab, "_aviris_seamfix", .allcov), TARGET)
if (!dir.exists(src_dir)) stop("uncorrected AVIRIS run not found: ", src_dir)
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
cat(sprintf("done: %d files copied, %d kept, %d covariate-model / log files left for the seam-corrected run to re-tune\n",
            tot["copied"], tot["kept"], tot["skipped"]))
