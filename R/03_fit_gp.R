## 03_fit_gp.R -- one GP on ALL eligible localities (parameter estimation).
## Shows the estimated covariance parameters (variance, range, nugget) and beta.

source("R/02_load_data.R")
source("functions/gp_helpers.R")

coords <- as.matrix(model[, c("X_km", "Y_km")])
y      <- model$y_log10

## Start: linear mean = intercept only. Later: make_X(model, c("s2_07", ...)).
X <- make_X(model)

gp <- fit_gp(coords, y, X)

cat("\n===== summary(gp) =====\n")
summary(gp, std_err = TRUE)       # sigma^2 (marginal variance), range, nugget, beta +- SE

cat("\n===== estimated covariance parameters (with std. errors) =====\n")
print(gp$get_cov_pars(std_err = TRUE))

saveRDS(gp, file.path(OUT_DIR, "gp_fit_full_intercept.rds"))
cat("\nModel saved ->", file.path(OUT_DIR, "gp_fit_full_intercept.rds"), "\n")
