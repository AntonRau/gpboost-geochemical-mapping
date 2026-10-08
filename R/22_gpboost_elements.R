## 22_gpboost_elements.R -- where GPBoost SHOULD beat the GP: informative features.
## Terrain / Sentinel carry ~no Cu signal (|r| < 0.2), so the trees in 10/14 learn nothing
## (early stopping keeps 2-7 rounds). The co-located E-spec ELEMENTS (V, Ni, Fe, Ag, ...;
## Spearman up to ~0.4) are a real test: do boosted trees + GP exploit them better than a
## linear mean + GP?
##
## Use case: predict Cu from a multi-element assay of the SAME sample (e.g. where Cu is
## missing / unreliable, or from a cheaper multi-element screen). NOT a mapping model: the
## elements exist only at the 902 localities -> no grid surface, CV only. Same 20 random folds.
##
##   GP                      intercept + Matern GP                          (= 04, reference)
##   GP + elements (linear)  standardised log10 elements in the mean + Matern GP
##   Boosting (no GP)        trees on coords + elements, NO random effect   (plain boosting)
##   GPBoost + elements      trees on coords + elements + Matern GP
## Boosting vs GPBoost shows what the GP adds on top of the elements; GP + elements vs GPBoost
## shows what the TREES (nonlinearity / interactions) add over a linear mean.
##
## Elements: every (PPM|PCT)_S column except Cu with >= 90 % finite values at the modelled
## localities and >= 3 distinct values (E-spec is semi-quantitative: few discrete steps).
## 0 = below detection: kept as 0 for the trees (monotone-invariant), half the smallest
## positive value before log10 for the linear mean. Standardisation on the training fold only.
## Tuning like 10/14 (grid search on all localities -> the same mild optimism, stated there).
##
## Outputs: elements_models_metrics.csv, elements_{gplin,boost,gpboost}_heldout_predictions.csv,
##          elements_gpboost_importance.csv, elements_used.csv,
##          figures/fig_elements_models.png (RMSE/MAE bars + GPBoost importance)

source("R/02_load_data.R")
source("functions/gp_helpers.R")

GP_COV  <- "matern"     # fixed nu = 3/2 (stable; matern_estimate_shape gave silent NaNs in CV)
NUM_TRY <- 25L
FIG <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

## ---- elements at the modelled localities ----------------------------------
esp  <- utils::read.csv(RAW_CSV, check.names = FALSE)
cand <- setdiff(grep("(PPM|PCT)_S$", names(esp), value = TRUE), "CUPPM_S")
me   <- merge(model, esp[, c("CLUSTER_ID", cand)], by = "CLUSTER_ID", sort = FALSE)
me   <- me[order(me$CLUSTER_ID), ]
for (c in cand) me[[c]] <- suppressWarnings(as.numeric(me[[c]]))
keep <- vapply(cand, function(c) { x <- me[[c]]
  mean(is.finite(x)) >= 0.90 && length(unique(x[is.finite(x)])) >= 3 }, logical(1))
ELEM <- cand[keep]
esym <- function(col) { p <- sub("(PPM|PCT)_S$", "", col)
  if (nchar(p) == 1) p else paste0(substr(p, 1, 1), tolower(substring(p, 2))) }
SYM  <- setNames(vapply(ELEM, esym, ""), ELEM)
write.csv(data.frame(column = ELEM, element = SYM, finite_share = round(colMeans(is.finite(as.matrix(me[, ELEM]))), 3)),
          file.path(OUT_DIR, "elements_used.csv"), row.names = FALSE)
cat(sprintf("Elements used (%d): %s\n", length(ELEM), paste(SYM, collapse = ", ")))

## feature matrices
coords <- function(df) as.matrix(df[, c("X_km", "Y_km")])
ftree  <- function(df) { X <- cbind(coords(df), as.matrix(df[, ELEM])); colnames(X) <- c("X_km", "Y_km", SYM); X }
half_min <- vapply(ELEM, function(c) { x <- me[[c]]; mp <- suppressWarnings(min(x[x > 0 & is.finite(x)]))
  if (is.finite(mp)) mp / 2 else 1 }, numeric(1))
Llog <- function(df) { Z <- as.matrix(df[, ELEM])
  for (j in seq_along(ELEM)) Z[, j] <- log10(pmax(Z[, j], half_min[j]))
  Z }
lin_stats <- function(tr) { Z <- Llog(tr)
  list(center = colMeans(Z, na.rm = TRUE), scale = pmax(apply(Z, 2, sd, na.rm = TRUE), 1e-8)) }
Xlin <- function(df, st) { Z <- sweep(sweep(Llog(df), 2, st$center, "-"), 2, st$scale, "/")
  Z[!is.finite(Z)] <- 0; X <- cbind(intercept = 1, Z); storage.mode(X) <- "double"; X }
make_gpm <- function(co) make_gpb_gpm(co, GP_COV)

## ---- tune both boosters (with and without GP) -----------------------------
param_grid <- list(learning_rate = c(0.01, 0.05, 0.10), max_depth = c(2L, 3L, 5L),
                   num_leaves = c(7L, 15L, 31L), min_data_in_leaf = c(10L, 20L, 50L),
                   lambda_l2 = c(0, 1, 10), bagging_fraction = c(0.7, 1.0))
FALLBACK <- list(params = list(learning_rate = 0.05, max_depth = 3L, num_leaves = 7L,
                               min_data_in_leaf = 20L), nrounds = 100L)
tune_one <- function(with_gp) {
  cat(sprintf("Tuning booster %s GP (random search, %d combos)...\n", if (with_gp) "WITH" else "WITHOUT", NUM_TRY))
  extra <- if (with_gp) list() else list(objective = "regression")
  tr <- try({
    d <- gpb.Dataset(data = ftree(me), label = me$y_log10)
    args <- list(param_grid = param_grid, num_try_random = NUM_TRY, data = d,
                 nrounds = 1000L, early_stopping_rounds = 20L, nfold = 5L,
                 metric = "l2", verbose_eval = 0L, cv_seed = SEED)
    if (with_gp) args$gp_model <- make_gpm(coords(me))
    do.call(gpb.grid.search.tune.parameters, args)
  }, silent = TRUE)
  out <- if (inherits(tr, "try-error")) { message("  tuner failed -> fallback config: ", tr); FALLBACK }
         else list(params = tr$best_params, nrounds = max(1L, tr$best_iter))
  out$params <- c(out$params, extra, list(verbose = -1L))
  cat(sprintf("  -> nrounds=%d | %s\n", out$nrounds,
              paste(sprintf("%s=%s", names(out$params), unlist(out$params)), collapse = ", ")))
  out
}
CFG_GPB  <- tune_one(TRUE)
CFG_BST  <- tune_one(FALSE)
save_gpb_config("gpboost_elements", params = CFG_GPB$params, nrounds = CFG_GPB$nrounds, gp_cov = GP_COV)

pred_vec <- function(p) as.numeric(if (is.list(p)) (if (!is.null(p$response_mean)) p$response_mean else p[[1]]) else p)

## ---- CV on the same 20 random folds ---------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
P <- list(gplin = data.frame(), boost = data.frame(), gpboost = data.frame())
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- me$CLUSTER_ID %in% ids_test; tr <- me[!it, ]; te <- me[it, ]
  base <- data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID, observed_ppm = te$cu_ppm)
  ## GP + elements (linear mean)
  st <- lin_stats(tr)
  gp <- fit_gp(coords(tr), tr$y_log10, Xlin(tr, st))
  mu <- as.numeric(predict(gp, gp_coords_pred = coords(te), X_pred = Xlin(te, st),
                           predict_var = FALSE, predict_response = TRUE)$mu)
  P$gplin <- rbind(P$gplin, cbind(base, predicted_ppm = 10^mu))
  ## boosting without GP
  b <- gpboost(data = ftree(tr), label = tr$y_log10, nrounds = CFG_BST$nrounds,
               params = CFG_BST$params, verbose = 0)
  P$boost <- rbind(P$boost, cbind(base, predicted_ppm = 10^pred_vec(predict(b, data = ftree(te)))))
  try(b$finalize(), silent = TRUE)
  ## GPBoost with elements
  g <- gpboost(data = ftree(tr), label = tr$y_log10, gp_model = make_gpm(coords(tr)),
               nrounds = CFG_GPB$nrounds, params = CFG_GPB$params, verbose = 0)
  pg <- predict(g, data = ftree(te), gp_coords_pred = coords(te), predict_var = FALSE, pred_latent = FALSE)
  P$gpboost <- rbind(P$gpboost, cbind(base, predicted_ppm = 10^as.numeric(pg$response_mean)))
  try(g$finalize(), silent = TRUE); invisible(gc(FALSE))
  cat(sprintf("repeat %2d done\n", r))
}
for (k in names(P))
  write.csv(P[[k]], file.path(OUT_DIR, sprintf("elements_%s_heldout_predictions.csv", k)), row.names = FALSE)

## ---- metrics (+ references from the main pipeline, same folds) -------------
score <- function(d, name) { e <- log10(d$predicted_ppm) - log10(d$observed_ppm)
  data.frame(model = name, n = nrow(d), rmse_log10 = sqrt(mean(e^2)), mae_log10 = mean(abs(e))) }
res <- rbind(score(P$gplin, "GP + elements (linear)"), score(P$boost, "Boosting + elements (no GP)"),
             score(P$gpboost, "GPBoost + elements"))
for (ref in list(c("GP (coords only)", "gp_random_heldout_predictions.csv"),
                 c("GPBoost (coords only)", "gpboost_heldout_predictions.csv")))
  if (file.exists(file.path(OUT_DIR, ref[2]))) res <- rbind(res, score(read.csv(file.path(OUT_DIR, ref[2])), ref[1]))
write.csv(res, file.path(OUT_DIR, "elements_models_metrics.csv"), row.names = FALSE)
cat("\n== Cu from co-located elements: pooled held-out error (log10, 20 folds) ==\n")
print(transform(res[order(res$rmse_log10), ], rmse_log10 = round(rmse_log10, 3), mae_log10 = round(mae_log10, 3)),
      row.names = FALSE)

## ---- full-data GPBoost -> importance ---------------------------------------
gf  <- gpboost(data = ftree(me), label = me$y_log10, gp_model = make_gpm(coords(me)),
               nrounds = CFG_GPB$nrounds, params = CFG_GPB$params, verbose = 0)
imp <- gpb.importance(gf, percentage = TRUE)
write.csv(imp, file.path(OUT_DIR, "elements_gpboost_importance.csv"), row.names = FALSE)
cat("\n== GPBoost + elements: feature importance (Gain %) ==\n"); print(head(imp, 15))
try({ cat("\nGP covariance (full-data GPBoost):\n"); print(gf$get_gp_model()$get_cov_pars()) }, silent = TRUE)

## ---- figure ----------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)) {
  library(ggplot2); library(patchwork)
  th <- theme_minimal(base_size = 10.5) + theme(panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(), plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 9, colour = "#6b6b6b"), plot.title.position = "plot")
  grp <- ifelse(grepl("coords only", res$model), "coordinates only (reference)", "coordinates + elements")
  GPAL <- c(`coordinates only (reference)` = "#BBBBBB", `coordinates + elements` = "#009E73")
  mbar <- function(m, ttl) {
    d <- res; d$grp <- grp; d <- d[order(-d[[m]]), ]; d$model <- factor(d$model, levels = d$model)
    ggplot(d, aes(model, .data[[m]], fill = grp)) + geom_col(width = .68) +
      geom_text(aes(label = sprintf("%.3f", .data[[m]])), hjust = -0.12, size = 3, colour = "#222222") +
      scale_fill_manual(values = GPAL, name = NULL) + coord_flip(clip = "off") +
      ylim(0, max(d[[m]]) * 1.15) + labs(title = ttl, x = NULL, y = "log10") + th +
      theme(legend.position = "bottom")
  }
  gcol <- intersect(c("Gain", "gain"), names(imp))[1]
  im <- head(imp[order(-imp[[gcol]]), ], 15); im$Feature <- factor(im$Feature, levels = rev(im$Feature))
  if (max(im[[gcol]]) <= 1) im[[gcol]] <- 100 * im[[gcol]]
  pim <- ggplot(im, aes(Feature, .data[[gcol]])) + geom_col(fill = "#009E73", width = .68) +
    geom_text(aes(label = sprintf("%.1f", .data[[gcol]])), hjust = -0.15, size = 2.9) +
    coord_flip(clip = "off") + ylim(0, max(im[[gcol]]) * 1.15) +
    labs(title = "GPBoost + elements: importance", subtitle = "Gain (%), top 15", x = NULL, y = "Gain (%)") + th
  p <- ((mbar("rmse_log10", "Pooled RMSE (log10)") / mbar("mae_log10", "Pooled MAE (log10)")) | pim) +
    plot_layout(widths = c(1.4, 1), guides = "collect") & theme(legend.position = "bottom")
  ggsave(file.path(FIG, "fig_elements_models.png"),
         p + plot_annotation(title = "Predicting Cu from co-located E-spec elements (20 random folds)",
               subtitle = "NOT a mapping model (elements only at sampled localities); grey = coordinates-only references",
               theme = theme(plot.title = element_text(face = "bold", size = 12),
                             plot.subtitle = element_text(size = 9, colour = "#6b6b6b"))),
         width = 12.5, height = 7, dpi = 150)
  cat("fig_elements_models.png written\n")
}
