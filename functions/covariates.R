## covariates.R -- shared loader/merger for the *_cov.R models (Option B).
## Reads the two tables written by R/0_data/03_extract_covariates.R and provides:
##   COV_TERRAIN, COV_SENTINEL, COV_ALL   column-name vectors
##   add_cov_localities(df)   merge covariates onto a locality df (by CLUSTER_ID)
##   add_cov_grid(g)          merge covariates onto a build_grid() df (by X,Y)
##   make_Xcov(df, center, scale)  design matrix: intercept + standardised covariates
##                                 (NA -> 0 = the training mean); for the GP linear mean
##   feat_cov(df)             matrix of coords + RAW covariates; for the boosters
##                                 (LightGBM handles scale and missing values itself)
## Standardisation stats (center/scale) are always estimated on the TRAINING fold and
## reused on the held-out / grid rows -- no leakage.

COV_TERRAIN  <- c("elevation", "slope", "northness", "eastness", "tpi", "tri", "roughness")
COV_SENTINEL <- sprintf("s2_%02d", 1:12)        # the 12 Sentinel-2 index bands
COV_PCA      <- sprintf("pca_%02d", 1:5)         # the 5 provided Sentinel-2 PCA bands

.cov_loc_path  <- function() file.path(PROC_DIR, "covariates_at_localities.csv")
.cov_grid_path <- function() file.path(PROC_DIR, "covariates_at_grid.csv")

## Include the provided Sentinel PCA stack in the covariate set when (a) requested and (b)
## actually present in the covariate table (i.e. 03_extract_covariates.R was run with PCA).
## Set COV_USE_PCA <- FALSE before sourcing a model script to drop it again. COV_ALL is
## resolved once here, so every *_cov model (16-18, 21, 23) picks up the same set consistently.
if (!exists("COV_USE_PCA")) COV_USE_PCA <- TRUE
.cov_has_pca <- function() {
  if (!exists("PROC_DIR") || !file.exists(.cov_loc_path())) return(FALSE)
  hdr <- tryCatch(names(utils::read.csv(.cov_loc_path(), nrows = 1, check.names = FALSE)),
                  error = function(e) character(0))
  all(COV_PCA %in% hdr)
}
COV_ALL <- c(COV_TERRAIN, COV_SENTINEL, if (isTRUE(COV_USE_PCA) && .cov_has_pca()) COV_PCA)
if (isTRUE(COV_USE_PCA) && !.cov_has_pca())
  message("covariates.R: Sentinel PCA bands not in covariates_at_localities.csv ",
          "-> using terrain + Sentinel only. Re-run 03_extract_covariates.R to add them.")

.read_cov <- function(path) {
  if (!file.exists(path))
    stop("Missing ", basename(path), ". Run R/0_data/03_extract_covariates.R first ",
         "(it needs the 'terra' package).")
  utils::read.csv(path, check.names = FALSE)
}

## merge covariates onto a locality data.frame (must have CLUSTER_ID)
add_cov_localities <- function(df) {
  cov <- .read_cov(.cov_loc_path())
  out <- merge(df, cov[, c("CLUSTER_ID", COV_ALL)], by = "CLUSTER_ID",
               all.x = TRUE, sort = FALSE)
  out[order(out$CLUSTER_ID), ]
}

## merge covariates onto a grid data.frame (must have X, Y as written by build_grid()).
## join on rounded coordinates so float formatting in the CSV cannot break the match.
add_cov_grid <- function(g) {
  cov <- .read_cov(.cov_grid_path())
  key <- function(x, y) paste(round(x, 3), round(y, 3), sep = "_")
  g$.k   <- key(g$X, g$Y)
  cov$.k <- key(cov$X, cov$Y)
  mm <- match(g$.k, cov$.k)
  if (anyNA(mm))
    stop(sum(is.na(mm)), " grid cells have no covariate row. Re-run ",
         "R/0_data/03_extract_covariates.R with the current GRID_M (", GRID_M, " m).")
  out <- cbind(g, cov[mm, COV_ALL, drop = FALSE])
  out$.k <- NULL
  out
}

## training-fold standardisation stats
cov_stats <- function(tr, cols = COV_ALL) {
  ctr <- colMeans(tr[, cols, drop = FALSE], na.rm = TRUE)
  sdv <- apply(tr[, cols, drop = FALSE], 2, sd, na.rm = TRUE)
  sdv[sdv == 0 | is.na(sdv)] <- 1
  list(center = ctr, scale = sdv)
}

## design matrix for the GP linear mean: intercept + standardised covariates, NA -> 0
make_Xcov <- function(df, center, scale, cols = COV_ALL) {
  Z <- as.matrix(df[, cols, drop = FALSE])
  Z <- sweep(Z, 2, center[cols], "-")
  Z <- sweep(Z, 2, scale[cols],  "/")
  Z[is.na(Z)] <- 0
  X <- cbind(intercept = 1, Z)
  storage.mode(X) <- "double"
  X
}

## feature matrix for the boosters: coordinates + RAW covariates (NAs kept for LightGBM)
feat_cov <- function(df, cols = COV_ALL) {
  as.matrix(df[, c("X_km", "Y_km", cols), drop = FALSE])
}

## ---- booster feature sets for GPBoost + covariates (shared by 18 and 40) ------------
## features: "all" (coords + COV_ALL) | "pca" (coords + first n_pc PCs of the standardised
## covariates, PCA fitted on the TRAINING fold) | "elevation" | "coords".
.cov_Z <- function(df, st) {
  Z <- as.matrix(df[, COV_ALL, drop = FALSE])
  Z <- sweep(Z, 2, st$center[COV_ALL], "-"); Z <- sweep(Z, 2, st$scale[COV_ALL], "/")
  Z[is.na(Z)] <- 0; Z
}
gpb_feat_ctx <- function(tr, features = "pca", n_pc = 3L) {   # training context (PCA only)
  if (!identical(features, "pca")) return(list())
  st  <- cov_stats(tr)
  rot <- prcomp(.cov_Z(tr, st), center = FALSE, scale. = FALSE)$rotation[
           , seq_len(min(n_pc, length(COV_ALL))), drop = FALSE]
  list(st = st, rot = rot)
}
gpb_feat <- function(df, ctx = list(), features = "pca") {
  co <- as.matrix(df[, c("X_km", "Y_km")])
  switch(features,
    coords    = co,
    all       = as.matrix(df[, c("X_km", "Y_km", COV_ALL)]),
    elevation = cbind(co, elevation = df$elevation),
    pca       = cbind(co, .cov_Z(df, ctx$st) %*% ctx$rot),
    stop("unknown features: ", features))
}
