## cv_folds.R -- the cross-validation folds of the whole pipeline (outer AND inner).
##
## Two schemes, both K-fold (every locality is held out exactly once):
##   "random"  random CV_K-fold                                   -> interpolation
##   "kmeans"  k-means on the coordinates (X_km, Y_km) into CV_K clusters; each cluster is one
##             test fold, all other localities train (no buffer)  -> extrapolation to new areas
##
## SAME SCHEME INSIDE: everything that is estimated on a fold's training data uses the same
## kind of split as the outer fold (random inside random, k-means inside k-means):
##   inner_folds()  tuning of the boosted models (nested CV), nrounds of quantile boosting and the
##                  out-of-fold residuals of the residual-conformal intervals: INNER_K folds
##   cal_split()    proper-training / calibration split of the conformal (UA-)CQR, ~CAL_FRAC of the
##                  rows: random rows inside random folds, whole k-means clusters of the training
##                  data inside k-means folds
##
## make_cv_folds(df) returns data.frame(scheme, rep_id, CLUSTER_ID, role) with rep_id = 0..K-1 and
## role in {"test", "train"} (the same long format the pipeline used before).
## Needs columns CLUSTER_ID, X_km, Y_km and SEED (00_setup.R).

CV_K     <- 10L     # outer folds (both schemes)
if (!exists("INNER_K")) INNER_K <- 10L   # inner folds (same scheme as the outer fold); set before source() to change
CAL_FRAC <- 0.25    # share of a training fold used for conformal calibration
KM_NSTART <- 50L    # k-means restarts (stable clusters)

## fold label 1..k for every row of df
fold_groups <- function(df, scheme, k, seed) {
  set.seed(seed)
  if (identical(scheme, "random")) return(sample(rep_len(seq_len(k), nrow(df))))
  if (!identical(scheme, "kmeans")) stop("unknown CV scheme: ", scheme)
  xy <- as.matrix(df[, c("X_km", "Y_km")])
  km <- stats::kmeans(xy, centers = k, nstart = KM_NSTART, iter.max = 100L)
  ## relabel clusters west -> east (stable, readable fold numbers)
  ord <- order(km$centers[, 1], km$centers[, 2])
  match(km$cluster, ord)
}

## outer folds of both schemes in long format
make_cv_folds <- function(df, k = CV_K, seed = SEED, schemes = c("random", "kmeans")) {
  do.call(rbind, lapply(schemes, function(sc) {
    g <- fold_groups(df, sc, k, seed)
    do.call(rbind, lapply(seq_len(k), function(j)
      data.frame(scheme = sc, rep_id = j - 1L, CLUSTER_ID = df$CLUSTER_ID,
                 role = ifelse(g == j, "test", "train"), stringsAsFactors = FALSE)))
  }))
}

## inner folds on a training fold: list of TEST index vectors (rows of df), same scheme as the
## outer fold. The seed depends on the training-set size, so the folds are reproducible per fold.
inner_seed <- function(df) SEED + nrow(df)
inner_folds <- function(df, scheme, k = INNER_K, seed = inner_seed(df)) {
  g <- fold_groups(df, scheme, min(k, nrow(df)), seed)
  f <- lapply(sort(unique(g)), function(j) which(g == j))
  f[lengths(f) > 0]
}

## conformal calibration split of a training fold: TRUE = calibration row.
##   random: a random CAL_FRAC of the rows
##   kmeans: whole k-means clusters of the training coordinates (INNER_K clusters, as the inner
##           folds); clusters are visited in random order and one is added only if it brings the
##           calibration share closer to CAL_FRAC (the clusters differ a lot in size)
cal_split <- function(df, scheme, frac = CAL_FRAC, k = INNER_K, seed = inner_seed(df) + 1L) {
  n <- nrow(df); target <- frac * n
  if (identical(scheme, "random")) { set.seed(seed); return(sample(n) <= round(target)) }
  f <- inner_folds(df, scheme, k, seed)
  set.seed(seed)
  cal <- logical(n); m <- 0
  for (j in sample(seq_along(f))) {
    if (abs(m + length(f[[j]]) - target) < abs(m - target)) { cal[f[[j]]] <- TRUE; m <- m + length(f[[j]]) }
  }
  cal
}

## the folds of one scheme in the shape the scripts loop over
scheme_folds <- function(splits, scheme) splits[splits$scheme == scheme, ]
