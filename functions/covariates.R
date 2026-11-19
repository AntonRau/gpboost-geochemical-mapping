## covariates.R -- shared loader/merger for the *_cov.R models (Option B).
## Reads the two tables written by R/0_data/03_extract_covariates.R and provides:
##   COV_TERRAIN, COV_SPECTRAL, COV_ALL   column-name vectors (COV_SPECTRAL = Sentinel or AVIRIS, see below)
##   add_cov_localities(df)   merge covariates onto a locality df (by CLUSTER_ID)
##   add_cov_grid(g)          merge covariates onto a build_grid() df (by X,Y)
##   make_Xcov(df, center, scale)  design matrix: intercept + standardised covariates
##                                 (NA -> 0 = the training mean); for the GP linear mean
##   feat_cov(df)             matrix of coords + RAW covariates; for the boosters
##                                 (LightGBM handles scale and missing values itself)
##   cov_desc(cols), cov_group(cols), COV_GROUPS   labels of the covariates for tables and figures
## Standardisation stats (center/scale) are always estimated on the TRAINING fold and
## reused on the held-out / grid rows -- no leakage.
##
## SPECTRAL_SOURCE (00_setup.R; "sentinel" default, or "aviris") picks the spectral covariate set and the
## covariate tables; the terrain set is the same for both:
##   "sentinel": data/processed/covariates_at_*.csv          s2_01..s2_12 (+ pca_01..05 if COV_USE_PCA)
##   "aviris"  : data/processed/covariates_aviris_at_*.csv   av_pc_01.. (shape PCs) + 9 AVIRIS indices
##               (functions/spectral_aviris.R); results of such a run go to output[_nu..]_aviris/
## The AVIRIS columns are read from the header of the table (so AV_N_PC of the extraction decides), with the
## nominal list as fallback before the table exists.

if (!exists("SPECTRAL_SOURCE")) SPECTRAL_SOURCE <- "sentinel"     # normally set by 00_setup.R
if (!exists("COV_FEATURES"))    COV_FEATURES    <- "pca"          # tree features of the + cov tree models (00_setup.R)
if (!exists("COV_N_PC"))        COV_N_PC        <- 3L

COV_TERRAIN  <- c("elevation", "slope", "northness", "eastness", "tpi", "tri", "roughness")
COV_SENTINEL <- sprintf("s2_%02d", 1:12)        # the 12 Sentinel-2 index bands
COV_PCA      <- sprintf("pca_%02d", 1:5)         # the 5 provided Sentinel-2 PCA bands
COV_AVIRIS_IDX <- c("av_albedo", "av_ndvi", "av_ferric_ratio", "av_cai",     # AVIRIS indices (spectral_aviris.R)
                    "av_fe3_900", "av_kaol_2165", "av_aloh_2200", "av_mgoh_2250", "av_carb_2335")
COV_AVIRIS_PC_NOMINAL <- sprintf("av_pc_%02d", seq_len(if (exists("AV_N_PC")) AV_N_PC else 10L))

if (!exists("AVIRIS_SEAMFIX"))  AVIRIS_SEAMFIX  <- tolower(Sys.getenv("AVIRIS_SEAMFIX", "")) %in% c("1", "true", "yes")
## AVIRIS_SEAMFIX (00_setup.R): the seam-corrected AVIRIS tables covariates_aviris_seamfix_at_*.csv (R/tools/aviris_seam_fix.R)
.cov_tag       <- if (identical(SPECTRAL_SOURCE, "aviris")) (if (isTRUE(AVIRIS_SEAMFIX)) "_aviris_seamfix" else "_aviris") else ""
.cov_loc_path  <- function() file.path(PROC_DIR, paste0("covariates", .cov_tag, "_at_localities.csv"))
.cov_grid_path <- function() file.path(PROC_DIR, paste0("covariates", .cov_tag, "_at_grid.csv"))
.cov_header    <- function() {
  if (!exists("PROC_DIR") || !file.exists(.cov_loc_path())) return(character(0))
  tryCatch(names(utils::read.csv(.cov_loc_path(), nrows = 1, check.names = FALSE)), error = function(e) character(0))
}

## Include the provided Sentinel PCA stack in the covariate set when (a) requested and (b)
## actually present in the covariate table (i.e. 03_extract_covariates.R was run with PCA).
## Set COV_USE_PCA <- FALSE before sourcing a model script to drop it again. COV_ALL is
## resolved once here, so every *_cov model (16-19, 21, 23, 40, 50, 70) picks up the same set consistently.
if (!exists("COV_USE_PCA")) COV_USE_PCA <- TRUE
.cov_has_pca <- function() all(COV_PCA %in% .cov_header())

if (identical(SPECTRAL_SOURCE, "aviris")) {
  .hdr <- .cov_header()
  COV_AVIRIS_PC <- grep("^av_pc_[0-9]+$", .hdr, value = TRUE)
  if (!length(COV_AVIRIS_PC)) COV_AVIRIS_PC <- COV_AVIRIS_PC_NOMINAL
  COV_SPECTRAL  <- c(COV_AVIRIS_PC, intersect(COV_AVIRIS_IDX, if (length(.hdr)) .hdr else COV_AVIRIS_IDX))
  rm(.hdr)
} else {
  COV_AVIRIS_PC <- character(0)
  COV_SPECTRAL  <- c(COV_SENTINEL, if (isTRUE(COV_USE_PCA) && .cov_has_pca()) COV_PCA)
  if (isTRUE(COV_USE_PCA) && !.cov_has_pca())
    message("covariates.R: Sentinel PCA bands not in covariates_at_localities.csv ",
            "-> using terrain + Sentinel only. Re-run 03_extract_covariates.R to add them.")
}
COV_ALL <- c(COV_TERRAIN, COV_SPECTRAL)

## ---- labels ----------------------------------------------------------------------------------------
COV_DESC <- c(
  elevation = "Elevation", slope = "Slope (deg)", northness = "Northness cos(aspect)",
  eastness = "Eastness sin(aspect)", tpi = "TPI (topographic position)",
  tri = "TRI (terrain ruggedness)", roughness = "Roughness",
  ## Sentinel bands by WHAT THEY MEASURE (feature_dictionary.json / raw README), not s2_01..s2_12
  s2_01 = "Iron Oxide Ratio", s2_02 = "Ferric Iron", s2_03 = "Ferrous Iron",
  s2_04 = "Mafic Index", s2_05 = "Ferric Oxides (B11/B8)", s2_06 = "Clay/Kaolinite/AlOH",
  s2_07 = "Gossan", s2_08 = "Carbonate Index", s2_09 = "Chlorite Index",
  s2_10 = "Hydroxyl Alteration Proxy", s2_11 = "Biotite/Chlorite/Amphibole", s2_12 = "NDVI",
  ## PCA labels interpreted from each PC's correlation with the named indices (the provider
  ## ships no loadings; signs are arbitrary). PC1/2 = iron-oxide axes, PC3 = gossan/alteration.
  pca_01 = "PCA-1 (iron-oxide/ferric)", pca_02 = "PCA-2 (iron-oxide/chlorite)",
  pca_03 = "PCA-3 (gossan/alteration)", pca_04 = "PCA-4 (residual/mixed)",
  pca_05 = "PCA-5 (mafic vs clay)",
  ## AVIRIS-5 (functions/spectral_aviris.R); av_pc_k -> "AVIRIS spectral-shape PC k" (brightness-normalised spectrum;
  ## "shape" here is the form of the reflectance curve, NOT the Matern shape parameter nu of the GP kernel)
  av_albedo = "AVIRIS albedo (mean reflectance)", av_ndvi = "AVIRIS NDVI",
  av_ferric_ratio = "Ferric iron ratio R650/R450", av_cai = "Cellulose absorption index (dry vegetation)",
  av_fe3_900 = "Ferric Fe band depth 0.90 um",
  av_kaol_2165 = "Kaolinite/alunite depth 2.165 um", av_aloh_2200 = "Al-OH depth 2.20 um (sericite/kaolinite)",
  av_mgoh_2250 = "Mg-OH/chlorite/epidote depth 2.25 um", av_carb_2335 = "Carbonate/Mg-OH depth 2.335 um")
cov_desc <- function(cols) {
  out <- unname(COV_DESC[cols])
  pcs <- grepl("^av_pc_[0-9]+$", cols)
  out[pcs] <- sprintf("AVIRIS spectral-shape PC %d", as.integer(sub("av_pc_", "", cols[pcs])))
  ifelse(is.na(out), cols, out)
}
cov_group <- function(cols) ifelse(cols %in% COV_TERRAIN, "Terrain",
                            ifelse(cols %in% COV_PCA, "Sentinel PCA",
                            ifelse(cols %in% COV_SENTINEL, "Sentinel index",
                            ifelse(grepl("^av_pc_", cols), "AVIRIS PC", "AVIRIS index"))))
COV_GROUPS <- if (identical(SPECTRAL_SOURCE, "aviris")) c("Terrain", "AVIRIS index", "AVIRIS PC") else
                                                         c("Terrain", "Sentinel index", "Sentinel PCA")

.read_cov <- function(path) {
  if (!file.exists(path))
    stop("Missing ", basename(path), ". Run R/0_data/03_extract_covariates.R first ",
         "(it needs the 'terra' package", if (identical(SPECTRAL_SOURCE, "aviris")) " and the AVIRIS mosaic" else "", ").")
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
## The run's design is COV_FEATURES / COV_N_PC (00_setup.R): 18 saves it in gpboost_cov_config.rds and 19b / 19c /
## 19d / 23 / 40 / 51 read it from there, 50 and the fallbacks use COV_FEATURES directly. Both must agree, else a
## run would mix models with different tree features in one folder.
if (exists("out_file") && file.exists(out_file("gpboost_cov_config.rds")) &&
    !identical(readRDS(out_file("gpboost_cov_config.rds"))$features, COV_FEATURES))
  stop("gpboost_cov_config.rds in ", dirname(out_file("gpboost_cov_config.rds")), " was written with features = \"",
       readRDS(out_file("gpboost_cov_config.rds"))$features, "\", but this run has COV_FEATURES = \"", COV_FEATURES,
       "\". Set COV_FEATURES to match the folder (output..._allcov <-> \"all\").")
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
