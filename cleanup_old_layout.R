## cleanup_old_layout.R -- ONE-OFF: removes the flat R/*.R scripts of the old layout after the
## restructuring into stage folders (R/0_data, R/1_mean, ...). Run once from the project root:
##   source("cleanup_old_layout.R")
## Uses "git rm" when the project is a git repository (so the commit shows the moves as renames),
## otherwise deletes the files. Output files are moved automatically by 00_setup.R. The script
## deletes itself at the end.

old <- c(
  "R/00_setup.R", "R/01_prepare.R", "R/02_load_data.R", "R/03_fit_gp.R", "R/04_cv_evaluate.R",
  "R/05_predict_grid.R", "R/06_cv_covariates.R", "R/07_idw.R", "R/08_matern_shape.R",
  "R/09_quantile_gp.R", "R/09b_nested_prefill.R", "R/10_gpboost.R", "R/11_gpboost_quantile.R",
  "R/12_extract_covariates.R", "R/13_gp_cov.R", "R/13b_gp_cov_maternshape.R",
  "R/14_gpboost_cov.R", "R/15_quantile_gp_cov.R", "R/16_gpboost_quantile_cov.R",
  "R/17_gp_kernelcov.R", "R/18_plot.R", "R/19_diagnostics.R", "R/20_spatial_cv.R",
  "R/21_geologic_validation.R", "R/22_gpboost_elements.R", "R/23_quantile_gp_uacqr.R")
if (!file.exists("R/0_data/00_setup.R")) stop("new layout not found -- run from the project root")
old <- old[file.exists(old)]
use_git <- nzchar(Sys.which("git")) && dir.exists(".git")
for (f in old) {
  ok <- use_git && system2("git", c("rm", "-q", "--cached", shQuote(f)), stdout = FALSE, stderr = FALSE) == 0
  file.remove(f)
}
cat(sprintf("removed %d old script(s)%s\n", length(old), if (use_git) " (git: staged as deletions)" else ""))
if (use_git) system2("git", c("add", "-A", "R", "functions", "run_all.R", "README.md"))
source("R/0_data/00_setup.R")   # moves the existing output files into output/results|figures/<stage>/
file.remove("cleanup_old_layout.R")
