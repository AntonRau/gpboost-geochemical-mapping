## compare_elcov.R -- element models WITHOUT vs WITH the covariates (ELEMENTS_COV run, R/tools/elcov_run.sh).
## Per sensor, element, model and CV scheme: pooled held-out RMSE (log10) of both runs and the paired difference
## (same localities, same folds; t-test on the squared-error differences with the standard error clustered by
## fold, K - 1 degrees of freedom). The same for the 50 % intervals with the mean pinball loss of Q25 / Q75.
## Reads step 40's per-locality tables kmeans_cv_heldout_predictions.csv and
## kmeans_cv_quantile_heldout_predictions.csv from
##   <prefix>[_aviris]/<el>/          elements only (40 writes them since 16 Nov; k40_* jobs of allcov_run.sh);
##                                    if missing there, from <prefix>[_aviris]_allcov/<el>/ (same element models)
##   <prefix>[_aviris]_elcov/<el>/    elements + covariates
## and the SHAP importance of GPBoost + elements (+ covariates) written by 30.
##
## Usage (project root):  Rscript R/tools/compare_elcov.R
##   in R: OUT_PREFIX <- "output_nu12"; ELCOV_SUFFIX <- "elcov"; source("R/tools/compare_elcov.R")
## Output: printed tables + <prefix>_comparison/elements_vs_elements_cov.csv

if (!exists("OUT_PREFIX"))   OUT_PREFIX   <- "output_nu12"
if (!exists("ELCOV_SUFFIX")) ELCOV_SUFFIX <- "elcov"
if (!exists("BASE_SUFFIX"))  BASE_SUFFIX  <- c("", "allcov")     # elements-only folders, first one that has the file
options(width = 200)

.folder <- function(sensor, suffix) paste0(OUT_PREFIX, if (sensor == "aviris") "_aviris", if (nzchar(suffix)) paste0("_", suffix))
.find <- function(sensor, el, suffixes, file) {
  for (s in suffixes) { f <- file.path(.folder(sensor, s), el, "results", "4_kmeans_cv", file); if (file.exists(f)) return(f) }
  NULL
}
## paired comparison of two per-locality loss tables (columns model, scheme, rep_id, CLUSTER_ID, loss)
.paired <- function(a, b) {
  key <- c("model", "scheme", "rep_id", "CLUSTER_ID")
  d <- merge(a[, c(key, "loss")], b[, c(key, "loss")], by = key, suffixes = c("_el", "_elcov"))
  do.call(rbind, lapply(split(d, list(d$model, d$scheme), drop = TRUE), function(g) {
    z <- g$loss_elcov - g$loss_el
    S <- tapply(z, g$rep_id, sum); n <- tapply(z, g$rep_id, length); K <- length(S); N <- sum(n); m <- sum(S) / N
    se <- sqrt(K / (K - 1) * sum((S - n * m)^2)) / N
    data.frame(model = g$model[1], scheme = g$scheme[1], n = N, folds = K,
               loss_el = mean(g$loss_el), loss_elcov = mean(g$loss_elcov),
               t = m / se, p = 2 * pt(-abs(m / se), K - 1))
  }))
}
pinball <- function(y, q, tau) ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y))

out <- data.frame()
for (sensor in c("sentinel", "aviris")) for (el in list.dirs(.folder(sensor, ELCOV_SUFFIX), recursive = FALSE, full.names = FALSE)) {
  ## ---- mean models: squared error on log10 ----
  fb <- .find(sensor, el, BASE_SUFFIX, "kmeans_cv_heldout_predictions.csv")
  fc <- .find(sensor, el, ELCOV_SUFFIX, "kmeans_cv_heldout_predictions.csv")
  if (is.null(fc)) { cat(sprintf("%s %s: no results in %s yet\n", sensor, el, .folder(sensor, ELCOV_SUFFIX))); next }
  if (is.null(fb)) { cat(sprintf("%s %s: no elements-only kmeans_cv_heldout_predictions.csv (re-run 40 there: k40_* jobs)\n", sensor, el)); next }
  sq <- function(f) { d <- read.csv(f, stringsAsFactors = FALSE); d <- d[grepl("elements", d$model), ]
    d$loss <- (log10(d$predicted_ppm) - log10(d$observed_ppm))^2; d }
  r <- .paired(sq(fb), sq(fc))
  r <- data.frame(sensor = sensor, element = el, kind = "mean (RMSE log10)", r[, c("model", "scheme", "n", "folds")],
                  elements = sqrt(r$loss_el), elements_cov = sqrt(r$loss_elcov), diff = sqrt(r$loss_elcov) - sqrt(r$loss_el),
                  t = r$t, p = r$p)
  ## ---- 50 % intervals: mean pinball loss of Q25 and Q75 ----
  qb <- .find(sensor, el, BASE_SUFFIX, "kmeans_cv_quantile_heldout_predictions.csv")
  qc <- .find(sensor, el, ELCOV_SUFFIX, "kmeans_cv_quantile_heldout_predictions.csv")
  if (!is.null(qb) && !is.null(qc)) {
    pb <- function(f) { d <- read.csv(f, stringsAsFactors = FALSE); d <- d[grepl("elements", d$model), ]
      d$loss <- (pinball(d$y, d$lo, 0.25) + pinball(d$y, d$hi, 0.75)) / 2; d }
    q <- .paired(pb(qb), pb(qc))
    r <- rbind(r, data.frame(sensor = sensor, element = el, kind = "interval (pinball)", q[, c("model", "scheme", "n", "folds")],
                             elements = q$loss_el, elements_cov = q$loss_elcov, diff = q$loss_elcov - q$loss_el, t = q$t, p = q$p))
  }
  r <- r[order(r$kind != "mean (RMSE log10)", r$model, r$scheme != "random"), ]
  cat(sprintf("\n== %s, %s: elements only (%s) vs elements + covariates (%s) ==\n", el, sensor,
              sub("/.*", "", fb), .folder(sensor, ELCOV_SUFFIX)))
  print(transform(r[, -(1:2)], elements = round(elements, 4), elements_cov = round(elements_cov, 4), diff = round(diff, 4),
                  t = round(t, 2), p = signif(p, 2)), row.names = FALSE)
  ## ---- SHAP of GPBoost + elements + covariates: how much of the prediction comes from the covariates ----
  fs <- file.path(.folder(sensor, ELCOV_SUFFIX), el, "results", "3_elements", "elements_gpboost_shap_importance.csv")
  if (file.exists(fs)) { s <- read.csv(fs, stringsAsFactors = FALSE)
    us <- if (file.exists(sub("gpboost_shap_importance", "used", fs))) read.csv(sub("gpboost_shap_importance", "used", fs))$element else character(0)
    grp <- ifelse(s$term == "GP", "GP b(s)", ifelse(s$Feature %in% c("X_km", "Y_km"), "coordinates",
                  ifelse(s$Feature %in% us, "elements", "covariates")))
    sh <- tapply(s$mean_abs_shap, grp, sum); sh <- sh / sum(sh)
    cat("   mean |SHAP| shares, GPBoost + elements + covariates: ",
        paste(sprintf("%s %.1f %%", names(sh), 100 * sh), collapse = " | "), "\n", sep = "")
    cv <- s[grp == "covariates" & s$mean_abs_shap > 0, ]
    if (nrow(cv)) cat("   covariates used by the trees: ", paste(sprintf("%s (%.4f)", head(cv$Feature, 8), head(cv$mean_abs_shap, 8)), collapse = ", "), "\n", sep = "")
    else cat("   no covariate is used by the trees\n")
  }
  out <- rbind(out, r)
}
if (nrow(out)) { dir.create(paste0(OUT_PREFIX, "_comparison"), showWarnings = FALSE)
  f <- file.path(paste0(OUT_PREFIX, "_comparison"), if (ELCOV_SUFFIX == "elcov") "elements_vs_elements_cov.csv" else paste0("elements_vs_", ELCOV_SUFFIX, ".csv"))
  write.csv(out, f, row.names = FALSE); cat("\n->", f, "\n") }
