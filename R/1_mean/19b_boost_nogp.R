## 19b_boost_nogp.R -- boosting WITHOUT a GP, the counterpart of GPBoost (15) and GPBoost + cov (18):
## the same trees on the same features, but no random effect, so the difference to GPBoost is exactly
## what the GP adds on top of the trees (as "Boosting + elements (no GP)" does for the elements, 30).
##   Boosting (coords)  trees on the coordinates (X_km, Y_km)
##   Boosting + cov     trees on the coordinates + the covariate PCs of 18 (PCA fitted on the training rows)
## Per random fold (the 10 folds of 12 / 15 / 18), everything NESTED on the fold's training rows:
##   mean           L2 boosting, hyperparameters + rounds tuned (tune_boost_nogp, cache boost_<key>)
##   quantile loss  one booster per tau, trees + rounds tuned on the pinball loss (cache qboost_<key>_q)
##   conformal      mean prediction + quartiles of out-of-fold residuals (inner random folds of the
##                  training rows, refitted with the fold's tuned config)
## No Gauss interval: without a GP the booster has no predictive variance.
## k-means CV and the same models there: 40 (shares the random-fold caches).
##
## Outputs: boost_heldout_predictions.csv, boost_cov_heldout_predictions.csv          (point predictions)
##          quantile_boost{,_cov}_qloss_heldout_predictions.csv                       (quantile loss)
##          quantile_boost{,_cov}_conf_heldout_predictions.csv                        (residual conformal)

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/tuning.R")

TAU <- c(lo = 0.25, hi = 0.75)
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))
CFG_COV <- load_gpb_config("gpboost_cov", list(features = "pca", n_pc = 3L))     # same features as 18

SETS <- list(list(key = "coords", lab = "Boosting (coords)", dat = model, fx = nogp_features("coords"),
                  f_mean = "boost_heldout_predictions.csv",
                  f_ql = "quantile_boost_qloss_heldout_predictions.csv", f_cf = "quantile_boost_conf_heldout_predictions.csv"))
if (file.exists(file.path(PROC_DIR, "covariates_at_localities.csv")))
  SETS <- c(SETS, list(list(key = "cov", lab = "Boosting + cov", dat = add_cov_localities(model),
                  fx = nogp_features("cov", CFG_COV$features, CFG_COV$n_pc),
                  f_mean = "boost_cov_heldout_predictions.csv",
                  f_ql = "quantile_boost_cov_qloss_heldout_predictions.csv",
                  f_cf = "quantile_boost_cov_conf_heldout_predictions.csv")))

random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
SUM <- data.frame()
for (s in SETS) {
  pm <- data.frame(); pq <- data.frame(); pc <- data.frame()
  for (r in reps) {
    t0 <- Sys.time()
    ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
    it <- s$dat$CLUSTER_ID %in% ids_test; tr <- s$dat[!it, ]; te <- s$dat[it, ]
    ## nested configs (random scheme: INNER_K random inner folds inside the tuner; shared with 40)
    cf <- nested_cfg(paste0("boost_", s$key), "random", r, tr$CLUSTER_ID, function() tune_boost_nogp(s$fx, tr))
    cq <- nested_cfg(paste0("qboost_", s$key, "_q"), "random", r, tr$CLUSTER_ID,
                     function() tune_qboost_nogp(s$fx, tr, TAU))
    mu <- pred_boost_nogp(s$fx, tr, te, cf)
    q  <- pred_qboost_nogp(s$fx, tr, te, cq)
    res <- unlist(lapply(inner_folds(tr, "random"), function(i)                     # out-of-fold residuals
      tr$y_log10[i] - pred_boost_nogp(s$fx, tr[-i, ], tr[i, ], cf)))
    id <- data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID, observed_ppm = te$cu_ppm)
    pm <- rbind(pm, cbind(id, predicted_ppm = 10^mu))
    pq <- rbind(pq, cbind(id, observed_log10 = te$y_log10, qlo_log10 = q$lo, qhi_log10 = q$hi, method = "quantile_loss"))
    pc <- rbind(pc, cbind(id, observed_log10 = te$y_log10,
                          qlo_log10 = mu + unname(quantile(res, TAU[["lo"]])),
                          qhi_log10 = mu + unname(quantile(res, TAU[["hi"]])), method = "conformal"))
    cat(sprintf("%-18s repeat %2d done (%.0fs)\n", s$lab, r, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  write.csv(pm, out_file(s$f_mean), row.names = FALSE)
  write.csv(pq, out_file(s$f_ql),   row.names = FALSE)
  write.csv(pc, out_file(s$f_cf),   row.names = FALSE)
  e  <- log10(pm$predicted_ppm) - log10(pm$observed_ppm)
  sc <- function(p) c(pinball = mean(c(pinball(p$observed_log10, p$qlo_log10, TAU[["lo"]]),
                                       pinball(p$observed_log10, p$qhi_log10, TAU[["hi"]]))),
                      coverage = mean(p$observed_log10 >= p$qlo_log10 & p$observed_log10 <= p$qhi_log10))
  a <- sc(pq); b <- sc(pc)
  SUM <- rbind(SUM, data.frame(model = s$lab, rmse_log10 = sqrt(mean(e^2)), mae_log10 = mean(abs(e)),
                               pinball_qloss = a[["pinball"]], coverage_qloss = a[["coverage"]],
                               pinball_conf = b[["pinball"]], coverage_conf = b[["coverage"]]))
}
cat("\n== boosting without GP: random 10-fold CV (pooled, log10) ==\n")
print(within(SUM, { rmse_log10 <- round(rmse_log10, 3); mae_log10 <- round(mae_log10, 3)
  pinball_qloss <- round(pinball_qloss, 4); coverage_qloss <- round(coverage_qloss, 3)
  pinball_conf <- round(pinball_conf, 4); coverage_conf <- round(coverage_conf, 3) }), row.names = FALSE)
