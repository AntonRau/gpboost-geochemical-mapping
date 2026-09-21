## gp_helpers.R -- Metriken (identisch zur IDW-Demo) und ein GP-Fit-Wrapper.

## Fehlermetriken auf ppm- und log10-Skala.
## truth, pred: Vektoren in ppm (lineare Skala, > 0).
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

## Ein GP mit linearem Mittelwert (X %*% beta) + Matern-GP auf den Koordinaten:
##   y = X beta + f(coords) + eps,   f ~ GP(0, Matern),  eps ~ N(0, nugget)
## coords: Matrix (n x 2) in km; y: log10-Ziel; X: Design-Matrix INKL. Intercept.
fit_gp <- function(coords, y, X, shape = MATERN_SHAPE) {
  fitGPModel(
    gp_coords     = coords,
    cov_function  = "matern",
    cov_fct_shape = shape,
    X             = X,
    y             = y,
    likelihood    = "gaussian",
    params        = list(std_dev = TRUE)   # -> Standardfehler fuer beta & Kov.-Params
  )
}

## Design-Matrix fuer den linearen Mittelwert. Erst nur Intercept;
## spaeter Spalten (z.B. Sentinel-Indizes) via cols ergaenzen.
make_X <- function(df, cols = character(0)) {
  X <- cbind(intercept = 1, as.matrix(df[, cols, drop = FALSE]))
  storage.mode(X) <- "double"
  X
}
