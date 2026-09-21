## gp_helpers.R -- error metrics (matching the demo) and a GP fit wrapper.

## Error metrics on the ppm and log10 scales.
## truth, pred: vectors in ppm (linear scale, > 0).
metrics <- function(truth, pred) {
  err   <- pred - truth
  denom <- sum((truth - mean(truth))^2)
  data.frame(
    n          = length(truth),
    mae_ppm    = mean(abs(err)),
    rmse_ppm   = sqrt(mean(err^2)),
    bias_ppm   = mean(err),
    r2         = if (denom > 0) 1 - sum(err^2) / denom else NA_real_,
    rmse_log10 = sqrt(mean((log10(pred) - log10(truth))^2))
  )
}

## A GP with a linear mean (X %*% beta) plus a Matern GP on the coordinates:
##   y = X beta + f(coords) + eps,   f ~ GP(0, Matern),  eps ~ N(0, nugget)
## coords: matrix (n x 2) in km; y: log10 target; X: design matrix INCLUDING intercept.
fit_gp <- function(coords, y, X, shape = MATERN_SHAPE) {
  fitGPModel(
    gp_coords     = coords,
    cov_function  = "matern",
    cov_fct_shape = shape,
    X             = X,
    y             = y,
    likelihood    = "gaussian"
  )
  ## Standard errors are no longer passed here; use std_err = TRUE in
  ## summary() / get_cov_pars() / get_coef() (gpboost >= 1.5).
}

## Design matrix for the linear mean. Intercept only to start;
## add columns (e.g. Sentinel indices) later via cols.
make_X <- function(df, cols = character(0)) {
  X <- cbind(intercept = 1, as.matrix(df[, cols, drop = FALSE]))
  storage.mode(X) <- "double"
  X
}
