## 00b_extract_covariates.R -- build the COVARIATE tables used by the *_cov.R models.
## Two deliverables, both keyed so the model scripts can merge them without any
## raster code of their own (terra is needed ONLY here):
##   data/processed/covariates_at_localities.csv   (one row per CLUSTER_ID, 902 localities)
##   data/processed/covariates_at_grid.csv         (one row per build_grid(GRID_M) cell)
##
## Covariates (19):
##   TERRAIN (7) -- derived from the DEM with terra::terrain():
##     elevation, slope(deg), northness=cos(aspect), eastness=sin(aspect), tpi, tri, roughness
##   SENTINEL (12) -- s2_01..s2_12, the declared index bands 1..12 of the Indices raster
##     (band 13 = NDWI is dropped, exactly as the demo did; band 7 == "Gossan" is asserted).
##
## WHERE THE RASTERS COME FROM (the canonical demo copy under 2_data/):
##   DEM      : <demo>/data/raw/topographic derivatives/golconda_dem.tif
##              CRS = NAD83(CSRS)/UTM 11N (+CGVD2013 height), ~9.1 m. We warp it to
##              EPSG:26911 (our project CRS; the NAD83(CSRS)->NAD83 shift is sub-metre)
##              and derive the terrain stack on that grid.
##   SENTINEL : <demo>/data/raw/sentinel2 multispectral derivatives/..._Indices.tif
##              CRS = WGS84, 13 bands; we sample bands 1..12 at the points (reprojected
##              to WGS84). golconda_slope_30m.tif is NOT used -- slope is re-derived from
##              the DEM so the whole terrain set is internally consistent.
##
## Localities are the 902 modelling sites (data/processed/copper_model.csv, EPSG:26911 X/Y).
## Grid cells come from build_grid(GRID_M) -- so re-run this if you change GRID_M.
##
## Paths can be overridden before source()ing (used by the cloud smoke-test):
##   COV_DEM_PATH, COV_IND_PATH  -> explicit raster files
##   COV_WRITE (default TRUE)     -> set FALSE to return tables without writing CSVs

source("R/02_load_data.R")           # -> model (902 localities), PROC_DIR, GRID_M, COORD_SCALE
source("functions/build_grid.R")     # -> build_grid()

if (!requireNamespace("terra", quietly = TRUE))
  stop("Package 'terra' is required for covariate extraction. install.packages('terra')")
suppressPackageStartupMessages(library(terra))

if (!exists("COV_WRITE")) COV_WRITE <- TRUE

## ---- locate the rasters ---------------------------------------------------
if (!exists("COV_DEM_PATH")) {
  topo_dir <- file.path(DEMO_DIR, "data", "raw", "topographic derivatives")
  COV_DEM_PATH <- file.path(topo_dir, "golconda_dem.tif")
}
if (!exists("COV_IND_PATH")) {
  sent_dir <- file.path(DEMO_DIR, "data", "raw", "sentinel2 multispectral derivatives")
  cand <- list.files(sent_dir, pattern = "Indices\\.tif$", full.names = TRUE)
  if (!length(cand)) stop("No *_Indices.tif found in: ", sent_dir)
  COV_IND_PATH <- cand[1]
}
for (p in c(COV_DEM_PATH, COV_IND_PATH))
  if (!file.exists(p)) stop("Raster not found: ", p)
cat("DEM :", COV_DEM_PATH, "\n")
cat("IND :", COV_IND_PATH, "\n")

## ---- terrain stack on the project grid (EPSG:26911) -----------------------
TERR_CRS <- "EPSG:26911"
dem <- terra::rast(COV_DEM_PATH)[[1]]
dem <- terra::project(dem, TERR_CRS, method = "bilinear")   # warp off the compound CRS
names(dem) <- "elevation"

tr <- terra::terrain(dem, v = c("slope", "aspect", "TPI", "TRI", "roughness"),
                     unit = "degrees", neighbors = 8)
northness <- cos(tr[["aspect"]] * pi / 180); names(northness) <- "northness"
eastness  <- sin(tr[["aspect"]] * pi / 180); names(eastness)  <- "eastness"
topo <- c(dem, tr[["slope"]], northness, eastness,
          tr[["TPI"]], tr[["TRI"]], tr[["roughness"]])
names(topo) <- c("elevation", "slope", "northness", "eastness", "tpi", "tri", "roughness")
TERRAIN_COLS <- names(topo)

## ---- sentinel index bands 1..12 -------------------------------------------
ind <- terra::rast(COV_IND_PATH)
if (terra::nlyr(ind) < 12) stop("Indices raster has <12 bands: ", terra::nlyr(ind))
## sanity: band 7 is the Gossan index (same check the demo notebook makes)
b7 <- tryCatch(names(ind)[7], error = function(e) NA_character_)
if (!is.na(b7) && !grepl("gossan", b7, ignore.case = TRUE))
  warning("Band 7 is '", b7, "', expected 'Gossan'. Band order may differ from the demo.")
ind <- ind[[1:12]]
SENTINEL_COLS <- sprintf("s2_%02d", 1:12)
names(ind) <- SENTINEL_COLS

## ---- generic extractor: points given as EPSG:26911 X/Y (metres) ------------
extract_cov <- function(X, Y) {
  pv       <- terra::vect(cbind(X, Y), type = "points", crs = TERR_CRS)
  topo_df  <- terra::extract(topo, pv, ID = FALSE)                     # already 26911
  pv_wgs   <- terra::project(pv, terra::crs(ind))
  sent_df  <- terra::extract(ind, pv_wgs, ID = FALSE)
  cbind(topo_df, sent_df)
}

## ---- localities -----------------------------------------------------------
loc <- extract_cov(model$X, model$Y)
loc <- cbind(CLUSTER_ID = model$CLUSTER_ID, loc)
n_na_loc <- colSums(is.na(loc[, c(TERRAIN_COLS, SENTINEL_COLS)]))
cat("\n== covariates at", nrow(loc), "localities ==\n")
cat("NAs per column:\n"); print(n_na_loc)

## cross-check sentinel against the demo's pre-extracted file, if present
chk_path <- file.path(PROC_DIR, "sentinel_indices_at_localities.csv")
if (file.exists(chk_path)) {
  old <- utils::read.csv(chk_path, check.names = FALSE)
  mg  <- merge(loc[, c("CLUSTER_ID", SENTINEL_COLS)],
               old[, c("CLUSTER_ID", SENTINEL_COLS)], by = "CLUSTER_ID",
               suffixes = c("_new", "_old"))
  cors <- sapply(SENTINEL_COLS, function(c)
    suppressWarnings(cor(mg[[paste0(c, "_new")]], mg[[paste0(c, "_old")]],
                         use = "complete.obs")))
  cat("\nSentinel re-extraction vs demo file (Pearson r, should be ~1.00):\n")
  print(round(cors, 4))
}

## ---- grid -----------------------------------------------------------------
g   <- build_grid(GRID_M)
gc  <- extract_cov(g$X, g$Y)
grd <- cbind(X = g$X, Y = g$Y, gc)
cat("\n== covariates at", nrow(grd), "grid cells (", GRID_M, "m ) ==\n")
cat("NAs per column:\n")
print(colSums(is.na(grd[, c(TERRAIN_COLS, SENTINEL_COLS)])))

## ---- write ----------------------------------------------------------------
if (isTRUE(COV_WRITE)) {
  write.csv(loc, file.path(PROC_DIR, "covariates_at_localities.csv"), row.names = FALSE)
  write.csv(grd, file.path(PROC_DIR, "covariates_at_grid.csv"),        row.names = FALSE)
  cat("\nWrote data/processed/covariates_at_localities.csv and covariates_at_grid.csv\n")
}
## expose for the model scripts / tests
COV_LOCALITIES <- loc
COV_GRID       <- grd
