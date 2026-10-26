## 14_gp_maternshape.R -- estimate the Matern smoothness nu from the data instead of
## fixing it at 3/2 (supervisor's suggestion). Uses cov_function="matern_estimate_shape".
## Reports the estimated shape + covariance parameters, and the pooled CV RMSE on the
## SAME random 10-fold CV, so it is directly comparable to the fixed-3/2 GP (0.627).

source("R/0_data/02_load_data.R")
source("functions/gp_helpers.R")

coords <- as.matrix(model[, c("X_km", "Y_km")])

## ---- full-data fit: what smoothness does the data prefer? ------------------
cat(sprintf("Fitting GP with estimated Matern shape (all %d localities)...\n", nrow(model)))
gp_es <- fitGPModel(gp_coords = coords, cov_function = "matern_estimate_shape",
                    X = make_X(model), y = model$y_log10, likelihood = "gaussian")
cat("\n== estimated covariance parameters (including the shape nu) ==\n")
print(summary(gp_es, std_err = TRUE))
cp <- gp_es$get_cov_pars()
cat("\nget_cov_pars():\n"); print(cp)
cat("\nCompare: fixed model uses nu = 1.5 (Matern 3/2).\n")

## record the estimated smoothness for the diagnostics figure labels
cpv    <- if (is.matrix(cp)) cp[1, ] else cp
nu_est <- as.numeric(cpv[grepl("shape|smooth", names(cpv), ignore.case = TRUE)][1])
record_shape("gpest", "estimated", nu_est)

## ---- CV on the same random folds ------------------------------------------
random_splits <- splits[splits$scheme == "random", ]
reps <- sort(unique(random_splits$rep_id))
pred_all <- data.frame()
for (r in reps) {
  ids_test <- random_splits$CLUSTER_ID[random_splits$rep_id == r & random_splits$role == "test"]
  it <- model$CLUSTER_ID %in% ids_test
  tr <- model[!it, ]; te <- model[it, ]
  gp <- fitGPModel(gp_coords = as.matrix(tr[, c("X_km", "Y_km")]),
                   cov_function = "matern_estimate_shape",
                   X = make_X(tr), y = tr$y_log10, likelihood = "gaussian")
  pr <- predict(gp, gp_coords_pred = as.matrix(te[, c("X_km", "Y_km")]),
                X_pred = make_X(te), predict_var = FALSE, predict_response = TRUE)
  pred_all <- rbind(pred_all, data.frame(repeat_id = r, CLUSTER_ID = te$CLUSTER_ID,
                    observed_ppm = te$y_ppm, predicted_ppm = 10^pr$mu))
  cat(sprintf("repeat %2d done\n", r))
}
write.csv(pred_all, out_file("gp_maternshape_heldout_predictions.csv"), row.names = FALSE)
m <- metrics(pred_all$observed_ppm, pred_all$predicted_ppm)
cat("\n== Matern-estimate-shape GP: POOLED over all hold-out events ==\n")
print(round(m[, c("n", "rmse_log10", "rmse_ppm", "mae_ppm", "r2")], 3))
cat(sprintf("\nReference: fixed Matern 3/2 GP pooled RMSE(log10) = 0.627.\n"))
cat("If the estimated-shape RMSE is essentially the same, 3/2 is adequate.\n")
