## 19_linear.R -- baseline: the linear models WITHOUT a GP, y = X beta + eps (GPBoost, no random
## effect; fit_lin() in functions/gp_helpers.R). Three designs, each the mean of its GP twin:
##   Linear (coords)    intercept + standardised coordinates (linear trend surface)
##   Linear + cov       intercept + standardised terrain + Sentinel covariates  (mean of GP + cov, 16)
##   Linear + elements  intercept + standardised log10 elements                 (mean of GP + elements, 30)
## Each design is fitted twice per fold:
##   Gaussian likelihood -> point prediction (RMSE / MAE) and Gauss quantiles mu -/+ 0.674 * sd
##   ALD likelihood (QR_LIK, tau = 0.25 / 0.75) -> linear quantile regression
## Same random 10-fold CV as 12 / 16 / 20 / 30 (functions/cv_folds.R); k-means CV and the
## conformal calibration of these models: 40 and 50. Standardisation from the training fold only.
##
## Outputs (random CV):
##   linear_heldout_predictions.csv, linear_cov_heldout_predictions.csv,
##   elements_linear_heldout_predictions.csv                         (point predictions, ppm)
##   quantile_linear{,_cov}_heldout_predictions.csv                   (ALD quartiles)
##   quantile_linear{,_cov}_gauss_heldout_predictions.csv             (Gauss quartiles)
##   elements_quantile_linear_{ald,gauss}_heldout_predictions.csv
##   linear_coefficients.csv   full-data coefficients (Gaussian, tau 0.25, tau 0.75) per design

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")
source("functions/covariates.R")
source("functions/elements.R")

TAU <- c(lo = 0.25, hi = 0.75)
pinball <- function(y, q, tau) mean(ifelse(y >= q, tau * (y - q), (1 - tau) * (q - y)))

## ---- the three designs: data + design-matrix builder X(tr, df) (stats from tr) ----------------
DESIGNS <- list(list(key = "coords", lab = "Linear (coords)", dat = model,
  X = function(tr, df) make_Xtrend(df, coord_stats(tr)),
  f_mean = "linear_heldout_predictions.csv", f_ald = "quantile_linear_heldout_predictions.csv",
  f_gauss = "quantile_linear_gauss_heldout_predictions.csv"))
if (file.exists(file.path(PROC_DIR, "covariates_at_localities.csv")))
  DESIGNS <- c(DESIGNS, list(list(key = "cov", lab = "Linear + cov", dat = add_cov_localities(model),
    X = function(tr, df) { st <- cov_stats(tr); make_Xcov(df, st$center, st$scale) },
    f_mean = "linear_cov_heldout_predictions.csv", f_ald = "quantile_linear_cov_heldout_predictions.csv",
    f_gauss = "quantile_linear_cov_gauss_heldout_predictions.csv")))
if (file.exists(RAW_CSV)) {
  EL <- elements_data(model)
  DESIGNS <- c(DESIGNS, list(list(key = "elements", lab = "Linear + elements", dat = EL$me,
    X = function(tr, df) EL$Xlin(df, EL$lin_stats(tr)),
    f_mean = "elements_linear_heldout_predictions.csv", f_ald = "elements_quantile_linear_ald_heldout_predictions.csv",
    f_gauss = "elements_quantile_linear_gauss_heldout_predictions.csv")))
}

## ---- random 10-fold CV --------------------------------------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
SUM <- data.frame(); COEF <- data.frame()
for (d in DESIGNS) {
  pm <- data.frame(); pa <- data.frame(); pg <- data.frame()
  for (r in reps) {
    ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
    it <- d$dat$CLUSTER_ID %in% ids_test
    tr <- d$dat[!it, ]; te <- d$dat[it, ]
    Xtr <- d$X(tr, tr); Xte <- d$X(tr, te)
    g  <- pred_lin(fit_lin(Xtr, tr$y_log10), Xte)                                   # Gaussian
    q  <- lapply(TAU, function(tau) pred_lin_q(fit_lin(Xtr, tr$y_log10, QR_LIK, tau), Xte))   # ALD
    id <- data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID, observed_ppm = te$cu_ppm)
    pm <- rbind(pm, cbind(id, predicted_ppm = 10^g$mu))
    pg <- rbind(pg, cbind(id, observed_log10 = te$y_log10,
                          qlo_log10 = g$mu + qnorm(TAU[["lo"]]) * g$sd, qhi_log10 = g$mu + qnorm(TAU[["hi"]]) * g$sd,
                          mu_log10 = g$mu, sd_log10 = g$sd, method = "gaussian"))
    pa <- rbind(pa, cbind(id, observed_log10 = te$y_log10, qlo_log10 = q$lo, qhi_log10 = q$hi, method = "ald"))
  }
  write.csv(pm, out_file(d$f_mean),  row.names = FALSE)
  write.csv(pa, out_file(d$f_ald),   row.names = FALSE)
  write.csv(pg, out_file(d$f_gauss), row.names = FALSE)
  e <- log10(pm$predicted_ppm) - log10(pm$observed_ppm)
  sc <- function(p) c(pinball = mean(c(pinball(p$observed_log10, p$qlo_log10, TAU[["lo"]]),
                                       pinball(p$observed_log10, p$qhi_log10, TAU[["hi"]]))),
                      coverage = mean(p$observed_log10 >= p$qlo_log10 & p$observed_log10 <= p$qhi_log10),
                      crossing = mean(p$qhi_log10 < p$qlo_log10))
  sa <- sc(pa); sg <- sc(pg)
  SUM <- rbind(SUM, data.frame(model = d$lab, n = nrow(pm), rmse_log10 = sqrt(mean(e^2)), mae_log10 = mean(abs(e)),
    pinball_ald = sa[["pinball"]], coverage_ald = sa[["coverage"]], crossing_ald = sa[["crossing"]],
    pinball_gauss = sg[["pinball"]], coverage_gauss = sg[["coverage"]]))
  ## full-data coefficients (standardised design)
  X <- d$X(d$dat, d$dat)
  cf <- function(f) tryCatch(as.numeric(f$get_coef()), error = function(e) rep(NA_real_, ncol(X)))
  COEF <- rbind(COEF, data.frame(model = d$lab, term = colnames(X),
    gaussian = cf(fit_lin(X, d$dat$y_log10)),
    q25 = cf(fit_lin(X, d$dat$y_log10, QR_LIK, TAU[["lo"]])),
    q75 = cf(fit_lin(X, d$dat$y_log10, QR_LIK, TAU[["hi"]]))))
  cat(sprintf("%-18s RMSE %.3f | MAE %.3f | ALD: pinball %.4f, coverage %.3f | Gauss: pinball %.4f, coverage %.3f\n",
              d$lab, SUM$rmse_log10[nrow(SUM)], SUM$mae_log10[nrow(SUM)], sa[["pinball"]], sa[["coverage"]],
              sg[["pinball"]], sg[["coverage"]]))
}
write.csv(COEF, out_file("linear_coefficients.csv"), row.names = FALSE)
cat("\n== linear models without GP: random 10-fold CV (pooled, log10) ==\n")
print(within(SUM, { rmse_log10 <- round(rmse_log10, 3); mae_log10 <- round(mae_log10, 3)
  pinball_ald <- round(pinball_ald, 4); coverage_ald <- round(coverage_ald, 3); crossing_ald <- round(crossing_ald, 3)
  pinball_gauss <- round(pinball_gauss, 4); coverage_gauss <- round(coverage_gauss, 3) }), row.names = FALSE)
