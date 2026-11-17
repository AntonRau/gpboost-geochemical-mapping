## compare_sensors.R -- the mean models across SENSORS (Sentinel / AVIRIS) and TREE-FEATURE DESIGNS (3 PCs / all
## covariates), from the per-locality held-out predictions of step 40 (kmeans_cv_heldout_predictions.csv, both CV
## schemes). Reads only results; needs base R.
##   <prefix>/                3 PCs,          Sentinel      <prefix>_aviris/          3 PCs,          AVIRIS
##   <prefix>_allcov/         all covariates, Sentinel      <prefix>_aviris_allcov/   all covariates, AVIRIS
## A design is compared when both of its folders have the file for the element.
## Test: paired on the same held-out localities and folds, squared errors on log10, standard error clustered by
## fold, t with K - 1 degrees of freedom. No correction for multiple testing.
##
## Usage (project root):  Rscript R/tools/compare_sensors.R        in R: OUT_PREFIX <- "output_nu12"; source(...)
## Output in <prefix>_comparison/:
##   rmse_overview.csv   pooled RMSE (log10) of every model, per element and CV scheme, one column per folder
##   paired_tests.csv    every paired test: comparison, element, scheme, model, the two RMSEs, difference, p

if (!exists("OUT_PREFIX")) OUT_PREFIX <- "output_nu12"
OUT_CMP <- paste0(OUT_PREFIX, "_comparison"); dir.create(OUT_CMP, showWarnings = FALSE)
FOLD <- c(sentinel_3pc = OUT_PREFIX, aviris_3pc = paste0(OUT_PREFIX, "_aviris"),
          sentinel_allcov = paste0(OUT_PREFIX, "_allcov"), aviris_allcov = paste0(OUT_PREFIX, "_aviris_allcov"))
ELS <- intersect(c("Cu", "Fe"), list.dirs(OUT_PREFIX, recursive = FALSE, full.names = FALSE))
rd <- function(key, el) { f <- file.path(FOLD[[key]], el, "results", "4_kmeans_cv", "kmeans_cv_heldout_predictions.csv")
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f, stringsAsFactors = FALSE); d$e <- (log10(d$predicted_ppm) - log10(d$observed_ppm))^2; d }
pk <- function(d, model, scheme) d[d$model == model & d$scheme == scheme, ]
cmp <- function(x, y) {                                # x - y; NULL if a model is missing
  if (!nrow(x) || !nrow(y)) return(NULL)
  m <- merge(x[, c("rep_id", "CLUSTER_ID", "e")], y[, c("rep_id", "CLUSTER_ID", "e")], by = c("rep_id", "CLUSTER_ID"))
  stopifnot(nrow(m) == nrow(x), nrow(m) == nrow(y)); z <- m$e.x - m$e.y
  S <- tapply(z, m$rep_id, sum); n <- tapply(z, m$rep_id, length); K <- length(S); N <- sum(n); mu <- sum(S) / N
  se <- sqrt(K / (K - 1) * sum((S - n * mu)^2)) / N
  data.frame(rmse_first = sqrt(mean(m$e.x)), rmse_second = sqrt(mean(m$e.y)), diff = sqrt(mean(m$e.x)) - sqrt(mean(m$e.y)),
             t = mu / se, p = 2 * pt(-abs(mu / se), K - 1), folds = K, n = N) }
## covariate models and the same model without covariates
COV  <- c("GP + cov", "Linear + cov", "GPBoost + cov", "Boosting + cov (no GP)", "RF + cov (no GP)", "RF + GP + cov")
LOCV <- c("GP", "Linear (coords)", "GPBoost", "Boosting (coords, no GP)", "RF (coords, no GP)", "RF + GP (coords)")
TREE <- COV[3:6]                                       # only these depend on the tree-feature design

tests <- data.frame(); over <- data.frame()
add <- function(comparison, el, sc, model, r) if (!is.null(r)) tests <<- rbind(tests, data.frame(comparison, element = el, scheme = sc, model, r))
for (el in ELS) {
  D <- lapply(setNames(names(FOLD), names(FOLD)), rd, el = el); have <- names(D)[!sapply(D, is.null)]
  if (!length(have)) next
  for (sc in c("random", "kmeans")) {
    mods <- unique(unlist(lapply(D[have], function(d) unique(d$model))))
    o <- data.frame(element = el, scheme = sc, model = mods)
    for (k in names(FOLD)) o[[k]] <- if (k %in% have) sapply(mods, function(m) { x <- pk(D[[k]], m, sc); if (nrow(x)) sqrt(mean(x$e)) else NA }) else NA
    over <- rbind(over, o)
    for (des in c("3pc", "allcov")) { s <- paste0("sentinel_", des); a <- paste0("aviris_", des); lab <- c("3pc" = "3 PCs", allcov = "all covariates")[[des]]
      if (all(c(s, a) %in% have)) for (m in if (des == "3pc") COV else TREE)
        add(sprintf("AVIRIS vs Sentinel (%s)", lab), el, sc, m, cmp(pk(D[[a]], m, sc), pk(D[[s]], m, sc)))
      for (k in intersect(c(s, a), have)) { sens <- if (k == s) "Sentinel" else "AVIRIS"
        for (i in seq_along(COV)) if (des == "3pc" || COV[i] %in% TREE) {
          add(sprintf("%s, %s: + cov vs the same model without covariates", sens, lab), el, sc, COV[i], cmp(pk(D[[k]], COV[i], sc), pk(D[[k]], LOCV[i], sc)))
          if (COV[i] != "GP + cov") add(sprintf("%s, %s: + cov vs the location-only GP", sens, lab), el, sc, COV[i], cmp(pk(D[[k]], COV[i], sc), pk(D[[k]], "GP", sc)))
        } } }
    for (sens in c("sentinel", "aviris")) if (all(paste0(sens, c("_3pc", "_allcov")) %in% have)) for (m in TREE)
      add(sprintf("%s: all covariates vs 3 PCs", if (sens == "sentinel") "Sentinel" else "AVIRIS"), el, sc, m,
          cmp(pk(D[[paste0(sens, "_allcov")]], m, sc), pk(D[[paste0(sens, "_3pc")]], m, sc)))
  }
}
if (!nrow(over)) stop("no kmeans_cv_heldout_predictions.csv found under ", OUT_PREFIX, "* (step 40 writes it)")
write.csv(over, file.path(OUT_CMP, "rmse_overview.csv"), row.names = FALSE)
if (nrow(tests)) { tests$sig <- ifelse(tests$p < 0.01, "**", ifelse(tests$p < 0.05, "*", ""))
  write.csv(tests, file.path(OUT_CMP, "paired_tests.csv"), row.names = FALSE) }

options(width = 200)
cat("\n== Pooled RMSE (log10) of the covariate models and the location-only GP ==\n")
o <- over[over$model %in% c("GP", COV), ]; o$scheme <- factor(o$scheme, c("random", "kmeans")); o$model <- factor(o$model, c("GP", COV))
print(cbind(o[order(o$element, o$scheme, o$model), 1:3], round(o[order(o$element, o$scheme, o$model), names(FOLD)], 4)), row.names = FALSE)
if (nrow(tests)) {
  show <- function(d) print(transform(d[, c("comparison", "element", "scheme", "model", "rmse_first", "rmse_second", "diff", "p")],
    rmse_first = round(rmse_first, 4), rmse_second = round(rmse_second, 4), diff = round(diff, 4), p = signif(p, 2)), row.names = FALSE)
  cat("\n== Sensors and designs: paired tests with p < 0.05 (first minus second; negative = first is better) ==\n")
  show(tests[tests$p < 0.05 & grepl("^AVIRIS vs Sentinel|all covariates vs 3 PCs", tests$comparison), ])
  cat("\n== Covariate models significantly better than the location-only GP ==\n")
  g <- tests[tests$p < 0.05 & tests$diff < 0 & (grepl("location-only GP", tests$comparison) | (tests$model == "GP + cov" & grepl("same model", tests$comparison))), ]
  if (nrow(g)) show(g) else cat("none\n")
  cat(sprintf("\n%d tests in paired_tests.csv, %d with p < 0.05 (no correction for multiple testing)\n", nrow(tests), sum(tests$p < 0.05))) }
cat("\n->", file.path(OUT_CMP, "rmse_overview.csv"), "|", file.path(OUT_CMP, "paired_tests.csv"), "\n")
