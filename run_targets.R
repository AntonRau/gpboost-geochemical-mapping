## run_targets.R -- the whole pipeline for SEVERAL elements, then the cross-target comparison.
## Open the RStudio project first (working directory = project root), then source("run_targets.R").
##
## Every element runs as its OWN fresh R process (Rscript): TARGET <- "<el>"; source("run_all.R").
## Nothing (configs, caches, objects) can leak from one element into the next, a failure stops only
## that element, and each one writes to its own folders (00_setup.R):
##   data/processed/<el>/            model.csv, audit.csv, cv_folds.csv, correlation tables
##   output[_nu..]/<el>/results/     CSV / RDS by stage
##   output[_nu..]/<el>/figures/     PNG by stage
##   output[_nu..]/<el>/nested_tuning/
##   output[_nu..]/<el>/run_all.log  console log of that run
## Then R/6_figures/63_compare_targets.R writes output[_nu..]/_comparison/ (all elements side by side).
##
## Settings (set BEFORE source(), all optional):
##   TARGETS_RUN <- c("Fe", "Ni")    elements to run (default all four, Cu first)
##   FIX_NU, NUM_TRY_NESTED, NUM_TRY_QGPB, INNER_K, GP_APPROX, GP_NUM_NEIGHBORS, SPECTRAL_SOURCE, OUT_SUFFIX and the RUN_* toggles
##                                   of run_all.R are passed on to every element run
## The elements run one after another: the nested tuning already uses all cores, so parallel runs
## would only compete for them.

if (!file.exists("R/0_data/00_setup.R"))
  stop("Working directory is not the project root. Open the .Rproj first.")
if (!exists("TARGETS_RUN")) TARGETS_RUN <- c("Cu", "Fe", "Ca", "Ni")
PASS_ON <- c("FIX_NU", "NUM_TRY_NESTED", "NUM_TRY_QGPB", "INNER_K", "GP_APPROX", "GP_NUM_NEIGHBORS", "SPECTRAL_SOURCE", "OUT_SUFFIX",
             "RUN_COV_MODELS", "RUN_ELEMENTS", "RUN_KMEANS_CV", "RUN_CONFORMAL", "RUN_FIGURES", "RUN_GEOVALID")
settings <- unlist(lapply(intersect(PASS_ON, ls(globalenv())), function(v)
  sprintf("%s <- %s", v, paste(deparse(get(v, envir = globalenv())), collapse = " "))))
out_base <- "output"                                       # = OUT_BASE of 00_setup.R
if (exists("FIX_NU") && !is.null(FIX_NU)) {
  nu_lab <- unname(c("0.5" = "1/2", "1.5" = "3/2", "2.5" = "5/2")[as.character(FIX_NU)])
  if (is.na(nu_lab)) nu_lab <- format(FIX_NU)
  out_base <- paste0("output_nu", gsub("[^0-9]", "", nu_lab))
}
## same suffix logic as 00_setup.R: an AVIRIS run lives in output[_nu..]_aviris[_<OUT_SUFFIX>]
sfx <- if (exists("OUT_SUFFIX")) OUT_SUFFIX else Sys.getenv("OUT_SUFFIX", "")
if (identical(tolower(if (exists("SPECTRAL_SOURCE")) SPECTRAL_SOURCE else Sys.getenv("SPECTRAL_SOURCE", "sentinel")), "aviris") &&
    !grepl("aviris", sfx)) sfx <- if (nzchar(sfx)) paste0("aviris_", sfx) else "aviris"
if (nzchar(sfx)) out_base <- paste0(out_base, "_", sfx)
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

status <- data.frame()
t_all  <- Sys.time()
for (el in TARGETS_RUN) {
  dir.create(file.path(out_base, el), showWarnings = FALSE, recursive = TRUE)
  log <- file.path(out_base, el, "run_all.log")
  job <- tempfile(sprintf("run_%s_", el), fileext = ".R")
  writeLines(c(sprintf("TARGET <- %s", deparse(el)), settings, 'source("run_all.R")'), job)
  cat(sprintf("[%s] %s started  (log: %s)\n", format(Sys.time(), "%H:%M"), el, log))
  t0 <- Sys.time()
  rc <- system2(rscript, shQuote(job), stdout = log, stderr = log)
  h  <- as.numeric(difftime(Sys.time(), t0, units = "hours"))
  status <- rbind(status, data.frame(target = el, ok = identical(as.integer(rc), 0L), hours = round(h, 2)))
  cat(sprintf("[%s] %s %s after %.2f h\n", format(Sys.time(), "%H:%M"), el,
              if (identical(as.integer(rc), 0L)) "finished" else "FAILED (see the log)", h))
}
print(status, row.names = FALSE)

## cross-target comparison of whatever has finished
TARGETS_CMP <- TARGETS_RUN
source("R/6_figures/63_compare_targets.R")
cat(sprintf("\nAll targets done in %.1f h.\n", as.numeric(difftime(Sys.time(), t_all, units = "hours"))))
