## spatial_folds.R -- spatially buffered block cross-validation folds.
##
## Random 80/20 CV is optimistic for spatially autocorrelated data: a held-out point almost
## always has a training neighbour nearby, so the model is really interpolating, not
## extrapolating. Spatial block CV holds out whole CONTIGUOUS BLOCKS and adds a BUFFER
## (drops training points within buffer_km of the test set) so train and test are spatially
## separated -- a fairer estimate of prediction into un-sampled ground.
##
## make_spatial_folds(df, ...) tiles the area into square blocks of BLOCK_KM; for each
## repeat it randomly accumulates whole blocks into the TEST set until >= test_frac of the
## points are held out, then keeps as TRAIN only the non-test points that are FARTHER than
## buffer_km from every test point. Returns data.frame(scheme, rep_id, CLUSTER_ID, role)
## with role in {"test","train"}; buffered-out points are simply omitted from that repeat.
## Needs columns CLUSTER_ID, X_km, Y_km and the FNN package.

make_spatial_folds <- function(df, block_km = 2, buffer_km = 0.5, test_frac = 0.2,
                               reps = 15L, seed = 42L) {
  stopifnot(all(c("CLUSTER_ID", "X_km", "Y_km") %in% names(df)))
  if (!requireNamespace("FNN", quietly = TRUE)) stop("FNN missing")
  xy    <- as.matrix(df[, c("X_km", "Y_km")])
  block <- paste(floor(df$X_km / block_km), floor(df$Y_km / block_km), sep = "_")
  ublk  <- unique(block); n <- nrow(df)
  set.seed(seed)
  out <- vector("list", reps)
  for (r in seq_len(reps)) {
    bl <- sample(ublk)                       # random block order for this repeat
    test_blocks <- character(0)
    for (b in bl) {                          # accumulate whole blocks until >= test_frac pts
      test_blocks <- c(test_blocks, b)
      if (sum(block %in% test_blocks) >= test_frac * n) break
    }
    is_test <- block %in% test_blocks
    cand    <- which(!is_test)               # training candidates = everything not in test
    d       <- FNN::knnx.dist(xy[is_test, , drop = FALSE], xy[cand, , drop = FALSE], k = 1)[, 1]
    train_i <- cand[d > buffer_km]           # ... kept only beyond the buffer
    role <- rep(NA_character_, n); role[is_test] <- "test"; role[train_i] <- "train"
    keep <- !is.na(role)
    out[[r]] <- data.frame(scheme = "spatial", rep_id = r - 1L,
                           CLUSTER_ID = df$CLUSTER_ID[keep], role = role[keep],
                           stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
