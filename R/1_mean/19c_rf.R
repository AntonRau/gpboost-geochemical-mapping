## 19c_rf.R -- random forests WITHOUT and WITH a GP (functions/rf.R): a second tree baseline next to
## boosting (19b) and GPBoost (15 / 18 / 30), on the same three feature sets
##   RF (coords)        RF + GP (coords)        coordinates
##   RF + cov           RF + GP + cov           coordinates + covariate PCs of 18 (PCA on the training rows)
##   RF + elements      RF + GP + elements      coordinates + co-located elements (only if the raw E-spec
##                                              table exists; as in 30, NOT a mapping model)
## RF + GP = residual kriging: Matern GP on the forest's out-of-bag residuals, prediction = RF + kriged
## residual. Per random fold (the 10 folds of 12 / 15 / 18 / 30), everything NESTED on the fold's
## training rows: forest config tuned on INNER_K random inner folds (tune_rf + rf_folds, cache rf_<key>, shared with 40).
##   mean       RF and RF + GP
##   quantiles  RF: quantile regression forest (QRF, config tuned on the pinball loss per tau)
##              RF + GP: Gauss (q = mu + qnorm(tau) * residual-GP SD)
##              both: residual conformal (quartiles of out-of-fold residuals, inner random folds of the
##              training rows, refitted with the fold's tuned config)
## k-means CV of the same models: 40.
##
## Outputs (random CV, log10 / ppm):
##   rf{,_cov}_heldout_predictions.csv, rfgp{,_cov}_heldout_predictions.csv,
##   elements_rf_heldout_predictions.csv, elements_rfgp_heldout_predictions.csv          (point predictions)
##   quantile_rf{,_cov}_{qrf,conf}_heldout_predictions.csv, quantile_rfgp{,_cov}_{gauss,conf}_...,
##   elements_quantile_rf_{qrf,conf}_..., elements_quantile_rfgp_{gauss,conf}_...           (quartiles)

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/elements.R")
source("functions/tuning.R")
source("functions/rf.R")

TAU <- RF_TAU
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))
CFG_COV <- load_gpb_config("gpboost_cov", list(features = COV_FEATURES, n_pc = COV_N_PC))     # same features as 18 / 19b

SETS <- list(list(key = "coords", lab = "RF (coords)", labgp = "RF + GP (coords)", dat = model, fx = rf_features("coords"), pre = "", suf = ""))
if (file.exists(.cov_loc_path()))
  SETS <- c(SETS, list(list(key = "cov", lab = "RF + cov", labgp = "RF + GP + cov", dat = add_cov_localities(model),
                            fx = rf_features("cov", CFG_COV$features, CFG_COV$n_pc), pre = "", suf = "_cov")))
if (file.exists(RAW_CSV)) { EL <- elements_data(model)
  SETS <- c(SETS, list(list(key = "elements", lab = "RF + elements", labgp = "RF + GP + elements", dat = EL$me,
                            fx = rf_features("elements", el = EL), pre = "elements_", suf = ""))) }
fname <- function(s, what) paste0(s$pre, what, s$suf, "_heldout_predictions.csv")
qfile <- function(s, what, m) paste0(s$pre, "quantile_", what, s$suf, "_", m, "_heldout_predictions.csv")

random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
SUM <- data.frame(); CFGS <- data.frame()
for (s in SETS) {
  P <- list()
  for (r in reps) {
    t0 <- Sys.time()
    ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
    it <- s$dat$CLUSTER_ID %in% ids_test; tr <- s$dat[!it, ]; te <- s$dat[it, ]
    cf <- nested_cfg(paste0("rf_", s$key), "random", r, tr$CLUSTER_ID, function() tune_rf(s$fx, tr, TAU, folds = rf_folds(tr, "random")))
    CFGS <- rbind(CFGS, do.call(rbind, lapply(c("mean", "lo", "hi"), function(k)
      data.frame(model = s$lab, rep = r, target = k, cf[[k]][c("mtry", "min.node.size", "sample.fraction", "score")]))))
    mu  <- pred_rf(s$fx, tr, te, cf)
    g   <- pred_rfgp(s$fx, tr, te, cf, var = TRUE)
    q   <- pred_qrf(s$fx, tr, te, cf, TAU)
    ## out-of-fold residuals of RF and RF + GP (inner random folds of the training rows, same config)
    inn <- inner_folds(tr, "random")
    res_rf <- unlist(lapply(inn, function(i) tr$y_log10[i] - pred_rf(s$fx, tr[-i, ], tr[i, ], cf)))
    res_gp <- unlist(lapply(inn, function(i) tr$y_log10[i] - pred_rfgp(s$fx, tr[-i, ], tr[i, ], cf)))
    id  <- data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID, observed_ppm = te$y_ppm)
    iq  <- cbind(id, observed_log10 = te$y_log10)
    cq  <- function(m, r0) cbind(iq, qlo_log10 = m + unname(quantile(r0, TAU[["lo"]])),
                                 qhi_log10 = m + unname(quantile(r0, TAU[["hi"]])), method = "conformal")
    new <- list(
      rf      = cbind(id, predicted_ppm = 10^mu),
      rfgp    = cbind(id, predicted_ppm = 10^g$mu),
      qrf     = cbind(iq, qlo_log10 = q$lo, qhi_log10 = q$hi, method = "qrf"),
      rf_conf = cq(mu, res_rf),
      gauss   = cbind(iq, qlo_log10 = g$mu + qnorm(TAU[["lo"]]) * g$sd, qhi_log10 = g$mu + qnorm(TAU[["hi"]]) * g$sd,
                      mu_log10 = g$mu, sd_log10 = g$sd, method = "gaussian"),
      gp_conf = cq(g$mu, res_gp))
    P <- if (length(P)) Map(rbind, P, new) else new
    cat(sprintf("%-14s repeat %2d done (%.0fs)\n", s$lab, r, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  write.csv(P$rf,      out_file(fname(s, "rf")),   row.names = FALSE)
  write.csv(P$rfgp,    out_file(fname(s, "rfgp")), row.names = FALSE)
  write.csv(P$qrf,     out_file(qfile(s, "rf", "qrf")),     row.names = FALSE)
  write.csv(P$rf_conf, out_file(qfile(s, "rf", "conf")),    row.names = FALSE)
  write.csv(P$gauss,   out_file(qfile(s, "rfgp", "gauss")), row.names = FALSE)
  write.csv(P$gp_conf, out_file(qfile(s, "rfgp", "conf")),  row.names = FALSE)
  err <- function(p) { e <- log10(p$predicted_ppm) - log10(p$observed_ppm); c(sqrt(mean(e^2)), mean(abs(e))) }
  sc  <- function(p) c(pinball = mean(c(pinball(p$observed_log10, p$qlo_log10, TAU[["lo"]]),
                                         pinball(p$observed_log10, p$qhi_log10, TAU[["hi"]]))),
                       coverage = mean(p$observed_log10 >= p$qlo_log10 & p$observed_log10 <= p$qhi_log10))
  a <- sc(P$qrf); b <- sc(P$rf_conf); c_ <- sc(P$gauss); d <- sc(P$gp_conf)
  SUM <- rbind(SUM,
    data.frame(model = s$lab, rmse_log10 = err(P$rf)[1], mae_log10 = err(P$rf)[2],
               q_method = c("QRF", "conformal"), pinball = c(a[[1]], b[[1]]), coverage = c(a[[2]], b[[2]])),
    data.frame(model = s$labgp, rmse_log10 = err(P$rfgp)[1], mae_log10 = err(P$rfgp)[2],
               q_method = c("Gauss", "conformal"), pinball = c(c_[[1]], d[[1]]), coverage = c(c_[[2]], d[[2]])))
}
write.csv(CFGS, out_file("rf_nested_configs.csv"), row.names = FALSE)
cat("\n== random forests with / without GP: random 10-fold CV (pooled, log10) ==\n")
SUM[, -c(1, 4)] <- round(SUM[, -c(1, 4)], 4)
print(SUM, row.names = FALSE)
cat("\nTuned forest configs (median over folds):\n")
print(aggregate(cbind(mtry, min.node.size, sample.fraction) ~ model + target, CFGS, median), row.names = FALSE)
