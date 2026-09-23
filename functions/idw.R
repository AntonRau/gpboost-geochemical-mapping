## idw.R -- inverse-distance weighting from first principles, matching the IDW demo.
##   Prediction in log10 space, k nearest neighbours, inverse-power weights,
##   geometric back-transform (10^mean_log10). Demo policy: k = 12, power = 2.
## Returns list(pred = ppm predictions, nearest = distance to nearest sample,
##              in the coordinate units passed in).
if (!requireNamespace("FNN", quietly = TRUE))
  stop("FNN missing -> install.packages('FNN')")

idw_predict <- function(train_xy, train_y, query_xy,
                        k = 12, power = 2, log_space = TRUE) {
  train_xy <- as.matrix(train_xy); query_xy <- as.matrix(query_xy)
  train_y  <- as.numeric(train_y)
  if (length(train_y) == 0 || k < 1 || power <= 0)
    stop("Need training data, positive k, and positive power.")
  if (log_space && any(train_y <= 0)) stop("Log IDW needs positive values.")
  k  <- min(as.integer(k), length(train_y))
  nn <- FNN::get.knnx(train_xy, query_xy, k = k)      # $nn.dist (asc), $nn.index
  z  <- if (log_space) log10(train_y) else train_y
  D  <- nn$nn.dist                                     # nq x k
  Z  <- matrix(z[nn$nn.index], nrow = nrow(D))         # neighbour targets, nq x k
  out   <- numeric(nrow(D))
  exact <- D[, 1] == 0                                 # query coincides with a sample
  out[exact] <- Z[exact, 1]
  if (any(!exact)) {
    d  <- D[!exact, , drop = FALSE]
    w  <- (d[, 1] / d)^power                           # (d1/di)^power (scale-free)
    zz <- Z[!exact, , drop = FALSE]
    out[!exact] <- rowSums(w * zz) / rowSums(w)
  }
  list(pred = if (log_space) 10^out else out, nearest = D[, 1])
}
