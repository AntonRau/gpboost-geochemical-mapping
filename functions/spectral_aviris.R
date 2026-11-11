## spectral_aviris.R -- AVIRIS-5 hyperspectral mosaic -> spectral covariates (SPECTRAL_SOURCE = "aviris").
## Used by R/0_data/03_extract_covariates.R (and 04_inspect_aviris.R). Nothing here is target-specific.
##
## Source: 2_data/AVIRIS5_Golconda/**/AVIRIS5_GeoFrame_mosaic.tif -- 424 reflectance bands (380-2500 nm, ~5 nm),
## Float32, 10.7 m, EPSG:26911 (= project CRS), NoData -9999, mosaic of the two L2A scenes of 2025-08-08,
## wavelength centres + FWHM in the ENVI metadata domain (AVIRIS5_GeoFrame_mosaic_processing.txt).
##
## Pipeline (all at the native 10.7 m; the covariate TABLES are sampled from the result at the very end):
##   1. good bands  : AV_WL_RANGE minus the water-vapour / O2-A windows minus constant, fill (-0.01) or mostly-NoData bands
##   2. masks       : NoData; vegetation (NDVI > AV_NDVI_MAX) and water (NDWI > AV_NDWI_MIN) -> spectral features NA
##   3. shape       : every spectrum divided by its mean reflectance over the good bands (= albedo), which removes
##                    brightness / illumination and leaves the absorption features (the partners' "shape PCs"; this is
##                    the SPECTRAL shape of the reflectance curve -- not the Matern shape parameter nu of the GP kernel)
##   4. PCA         : prcomp on a regular sample of AV_N_SAMPLE unmasked pixels; AV_N_PC scores kept; loadings,
##                    explained variance and the fit are written to data/processed/aviris/ (reproducible, unlike
##                    the provider's Sentinel PCA). Label-free, so no target leakage; the in-fold PCA of the
##                    boosters (gpb_feat_ctx, features = "pca") still sits on top of these covariates.
##   5. indices     : albedo, NDVI, ferric ratio R650/R450, cellulose absorption index (dry vegetation) and
##                    continuum-removed band depths at the diagnostic
##                    wavelengths (ferric Fe 0.90, kaolinite/alunite 2.165, Al-OH 2.20, Mg-OH/chlorite 2.25,
##                    carbonate 2.335 um); window means of +-AV_HALF_NM nm, so single noisy bands do not matter
##   6. raster      : aviris_features_10m.tif (AV_N_PC + 9 layers, cached; re-made when fit or index definitions change)
##   7. tables      : localities = mean over an AV_BUFFER_M buffer (the 25 m clustering radius of a locality);
##                    grid = area-weighted mean over each GRID_M cell (terra::resample "average")
## Column names: av_pc_01.. (COV_AVIRIS_PC) and the 9 index names (COV_AVIRIS_IDX, functions/covariates.R).
## Settings can be set before source(): AVIRIS_PATH, AV_N_PC, AV_N_SAMPLE, AV_NDVI_MAX, AV_NDWI_MIN, AV_BUFFER_M, AV_REFIT.

if (!exists("AV_N_PC"))     AV_N_PC     <- 10L          # shape PCs kept as covariates
if (!exists("AV_N_SAMPLE")) AV_N_SAMPLE <- 60000L       # pixels (regular sample) for the PCA fit
if (!exists("AV_NDVI_MAX")) AV_NDVI_MAX <- 0.30         # NDVI above = vegetation -> spectral features NA
if (!exists("AV_NDWI_MIN")) AV_NDWI_MIN <- 0.15         # NDWI (green vs NIR) above = open water -> spectral features NA
if (!exists("AV_BUFFER_M")) AV_BUFFER_M <- 25           # locality support: mean within this radius (m)
if (!exists("AV_WL_RANGE")) AV_WL_RANGE <- c(420, 2450) # usable spectral range (nm)
if (!exists("AV_HALF_NM"))  AV_HALF_NM  <- 10           # half-width of the band windows for the indices (nm)
if (!exists("AV_REFIT"))    AV_REFIT    <- FALSE        # TRUE: re-fit the PCA and re-make the feature raster
## bands dropped a priori (nm): the two water-vapour windows -- in the delivered L2A mosaic the retrieval fills
## 1328-1460 and 1769-1960 nm with the constant -0.01 and the first bands after each window are noisy -- and the
## O2-A absorption at 760 nm, whose atmospheric residual otherwise shows up in the shape PCs. Bands that are
## constant / fill in the pixel sample (sd < AV_SD_MIN or median <= 0) are dropped as well (aviris_good_bands).
AV_WV_WINDOWS <- rbind(c(1320, 1470), c(1760, 2000), c(755, 775))
AV_SD_MIN     <- 1e-4                                   # reflectance units; a fill band has sd ~ 1e-8
AV_CRS <- "EPSG:26911"

av_cache_dir <- function() { d <- file.path(PROC_DIR, "aviris"); dir.create(d, showWarnings = FALSE, recursive = TRUE); d }

## ---- the mosaic ------------------------------------------------------------------------------------
aviris_path <- function() {
  if (exists("AVIRIS_PATH")) return(AVIRIS_PATH)
  root <- file.path(PROJECT_ROOT, "..", "..", "2_data", "AVIRIS5_Golconda")     # the delivery is nested one level
  cand <- list.files(root, pattern = "^AVIRIS5_GeoFrame_mosaic\\.tif$", recursive = TRUE, full.names = TRUE)
  if (!length(cand)) stop("AVIRIS5_GeoFrame_mosaic.tif not found under ", normalizePath(root, mustWork = FALSE),
                          " (set AVIRIS_PATH before source())")
  normalizePath(cand[1])
}

## wavelength centres (nm) and FWHM: ENVI metadata domain -> default metadata -> band names -> nominal grid
aviris_wavelengths <- function(r, path = aviris_path()) {
  nl <- terra::nlyr(r)
  envi_list <- function(txt, key) {                       # numbers inside the braces of  key = { ... }
    if (!length(txt)) return(numeric(0))
    i <- grep(paste0(key, "\\s*=\\s*\\{"), txt, ignore.case = TRUE)
    if (!length(i)) return(numeric(0))
    j <- i[1]; while (!grepl("\\}", txt[j]) && j < length(txt)) j <- j + 1
    s <- paste(txt[i[1]:j], collapse = " "); s <- sub(".*\\{", "", s); s <- sub("\\}.*", "", s)
    suppressWarnings(as.numeric(trimws(strsplit(s, ",")[[1]])))
  }
  per_band <- function(txt, key) {                        # one "key=number" line per band
    m <- regmatches(txt, regexec(paste0("^\\s*", key, "\\s*=\\s*(-?[0-9.]+)\\s*$"), txt, ignore.case = TRUE))
    suppressWarnings(as.numeric(vapply(m, function(z) if (length(z) == 2) z[2] else NA_character_, "")[!vapply(m, function(z) length(z) < 2, TRUE)]))
  }
  from_names <- function(x) vapply(x, function(s) {
    m <- regmatches(s, gregexpr("[0-9]{3,4}(\\.[0-9]+)?(?=\\s*nm)", s, perl = TRUE))[[1]]
    if (!length(m)) m <- regmatches(s, gregexpr("[0-9]{3,4}\\.[0-9]+", s))[[1]]
    if (!length(m)) { m <- regmatches(s, gregexpr("[0-9]{3,4}", s))[[1]]
                      m <- m[as.numeric(m) >= 350 & as.numeric(m) <= 2600] }
    if (length(m)) as.numeric(tail(m, 1)) else NA_real_ }, numeric(1), USE.NAMES = FALSE)
  ## terra::describe() prefixes every option with "-", so "-mdd ENVI" cannot be passed through it; sf::gdal_utils()
  ## hands the options to gdalinfo unchanged and prints every metadata domain with "-mdd all"
  envi_txt <- if (requireNamespace("sf", quietly = TRUE))
    tryCatch(strsplit(sf::gdal_utils("info", path, options = c("-mdd", "all"), quiet = TRUE), "\n")[[1]],
             error = function(e) character(0)) else character(0)
  if (!length(envi_txt)) {
    envi <- tryCatch(terra::metags(r, domain = "ENVI"), error = function(e) NULL)
    if (!is.null(envi) && NROW(envi)) envi_txt <- paste(envi$name, "=", envi$value) }
  wl <- envi_list(envi_txt, "wavelength"); fwhm <- envi_list(envi_txt, "fwhm"); src <- "file metadata (gdalinfo -mdd all)"
  if (length(wl) != nl) {                                  # per-band form:  wavelength=381.12  under every band
    wl <- per_band(envi_txt, "wavelength"); fwhm <- per_band(envi_txt, "fwhm"); src <- "file metadata (per band)" }
  if (length(wl) != nl) {
    meta <- tryCatch(terra::describe(path, meta = TRUE), error = function(e) character(0))
    wl <- envi_list(meta, "wavelength"); fwhm <- envi_list(meta, "fwhm"); src <- "default metadata" }
  if (length(wl) != nl) { wl <- suppressWarnings(from_names(names(r))); fwhm <- numeric(0); src <- "band names" }
  if (length(wl) != nl || anyNA(wl)) {
    ## nominal AVIRIS-5 grid: bands 15 / 35 / 55 = 451.25 / 551.32 / 651.62 nm (processing notes) -> 5.009 nm
    wl <- 451.25 + (seq_len(nl) - 15) * 5.009; fwhm <- numeric(0); src <- "NOMINAL (not read from the file!)" }
  if (max(wl) < 10) wl <- wl * 1000                        # micrometres -> nm
  if (length(fwhm) != nl) fwhm <- rep(NA_real_, nl)
  list(wl = wl, fwhm = fwhm, source = src)
}

## usable bands: inside AV_WL_RANGE, outside the dropped windows, not constant / fill / mostly NoData
aviris_good_bands <- function(wl, band_sd = NULL, share_na = NULL, band_med = NULL) {
  good <- wl >= AV_WL_RANGE[1] & wl <= AV_WL_RANGE[2]
  for (k in seq_len(nrow(AV_WV_WINDOWS))) good <- good & !(wl > AV_WV_WINDOWS[k, 1] & wl < AV_WV_WINDOWS[k, 2])
  if (!is.null(band_sd))  good <- good & is.finite(band_sd) & band_sd >= AV_SD_MIN
  if (!is.null(band_med)) good <- good & is.finite(band_med) & band_med > 0
  if (!is.null(share_na)) good <- good & share_na < 0.5
  good
}

## ---- indices ---------------------------------------------------------------------------------------
## band-depth definitions: centre, left shoulder, right shoulder (nm); the depth is 1 - R(centre) / continuum,
## continuum = straight line between the two shoulder means (classic continuum removal at one feature)
## Both shoulders must lie OUTSIDE the neighbouring absorption bands, otherwise the depth of one mineral is the
## depth of its neighbour with the sign flipped (the first version had 2210 and 2215 nm inside the 2.2 um Al-OH
## trough; 99 % of the "kaolinite depths" came out negative and anti-correlated with alteration).
AV_DEPTH_DEF <- list(
  av_fe3_900   = c(900,  760,  1050),   # ferric iron crystal-field absorption (hematite, goethite, jarosite)
  av_kaol_2165 = c(2165, 2120, 2260),   # kaolinite / alunite 2.16-2.17 um (same hull as the Al-OH doublet)
  av_aloh_2200 = c(2205, 2140, 2260),   # Al-OH: sericite / muscovite / kaolinite / alunite
  av_mgoh_2250 = c(2255, 2235, 2285),   # Mg-OH / chlorite / epidote 2.25-2.26 um, shoulders clear of 2.2 and 2.33
  av_carb_2335 = c(2335, 2280, 2390))   # carbonate (calcite, dolomite) and Mg-OH (chlorite, talc)
## CAI = 0.5 (R2000 + R2200) - R2100 (Nagler et al. 2000; Daughtry 2001; reflectance 0-1 units): the cellulose / lignin
## absorption at 2.09-2.10 um of DRY plant material (sagebrush, litter), which NDVI cannot see. Positive = dry
## vegetation, soils and rocks near or below 0. Kept on every pixel with data (like albedo and NDVI): it describes
## cover, so the trees can discount it, rather than masking on a guessed threshold. Caveat: a deep 2.2 um Al-OH band
## also lowers CAI (the 2.2 shoulder sits in that band), so CAI and the Al-OH depth are not independent.
AV_INDEX_NAMES <- c("av_albedo", "av_ndvi", "av_ferric_ratio", "av_cai", names(AV_DEPTH_DEF))

.bw_idx <- function(wl, centre, half = AV_HALF_NM, good = rep(TRUE, length(wl))) {
  i <- which(abs(wl - centre) <= half & good)
  if (!length(i)) i <- which(good)[which.min(abs(wl[good] - centre))]
  i
}
.band_mean <- function(X, i) if (length(i) == 1) X[, i] else rowMeans(X[, i, drop = FALSE])

## X: matrix (pixels x all bands, NA for NoData); returns pixels x length(AV_INDEX_NAMES)
aviris_indices <- function(X, wl, good) {
  bm <- function(nm) .band_mean(X, .bw_idx(wl, nm, good = good))
  r450 <- bm(450); r650 <- bm(650); r660 <- bm(660); r850 <- bm(850)
  r2010 <- bm(2010); r2100 <- bm(2100); r2200 <- bm(2200)      # 2010: the first good band after the 1760-2000 window
  out <- cbind(av_albedo = rowMeans(X[, good, drop = FALSE]),
               av_ndvi   = (r850 - r660) / (r850 + r660),
               av_ferric_ratio = r650 / r450,
               av_cai    = 0.5 * (r2010 + r2200) - r2100)
  for (nm in names(AV_DEPTH_DEF)) { d <- AV_DEPTH_DEF[[nm]]
    Rc <- bm(d[1]); Rl <- bm(d[2]); Rr <- bm(d[3])
    cont <- Rl + (Rr - Rl) * (d[1] - d[2]) / (d[3] - d[2])
    out <- cbind(out, 1 - Rc / cont); colnames(out)[ncol(out)] <- nm }
  out
}
.aviris_water <- function(X, wl, good) {                    # NDWI (McFeeters, green vs NIR) > AV_NDWI_MIN -> open water
  r560 <- .band_mean(X, .bw_idx(wl, 560, good = good)); r860 <- .band_mean(X, .bw_idx(wl, 860, good = good))
  (r560 - r860) / (r560 + r860) > AV_NDWI_MIN
}

## is the cached fit still valid for the current file, wavelengths, band windows and settings? (no fitting)
aviris_fit_current <- function(path = aviris_path()) {
  f_rds <- file.path(av_cache_dir(), "aviris_fit.rds")
  if (!file.exists(f_rds)) return(FALSE)
  fit <- readRDS(f_rds); wl <- aviris_wavelengths(terra::rast(path), path)$wl
  identical(fit$n_pc, as.integer(AV_N_PC)) && identical(fit$ndvi_max, AV_NDVI_MAX) &&
    identical(basename(fit$path), basename(path)) && isTRUE(all.equal(fit$wl, wl)) &&
    identical(fit$windows, AV_WV_WINDOWS) && identical(fit$wl_range, AV_WL_RANGE)
}
## are the covariate tables older than the cached fit / feature raster?
aviris_tables_current <- function(files) {
  f_rds <- file.path(av_cache_dir(), "aviris_fit.rds"); f_tif <- file.path(av_cache_dir(), "aviris_features_10m.tif")
  all(file.exists(files)) && all(file.exists(c(f_rds, f_tif))) &&
    min(file.mtime(files)) >= max(file.mtime(f_rds), file.mtime(f_tif))
}

## ---- PCA fit on a pixel sample -------------------------------------------------------------------------
## Returns the fit (and caches it as aviris_fit.rds + the loadings / variance CSVs in data/processed/aviris/).
aviris_fit <- function(r = NULL, path = aviris_path(), refit = AV_REFIT) {
  f_rds <- file.path(av_cache_dir(), "aviris_fit.rds")
  if (is.null(r)) r <- terra::rast(path)
  wlx <- aviris_wavelengths(r, path); wl <- wlx$wl
  if (!refit && file.exists(f_rds)) { fit <- readRDS(f_rds)
    same <- identical(fit$n_pc, as.integer(AV_N_PC)) && identical(fit$ndvi_max, AV_NDVI_MAX) &&
            identical(basename(fit$path), basename(path)) && isTRUE(all.equal(fit$wl, wl)) &&
            identical(fit$windows, AV_WV_WINDOWS) && identical(fit$wl_range, AV_WL_RANGE)
    if (same) { fit$path <- path; cat("AVIRIS PCA fit re-used:", f_rds, "\n"); return(fit) }
    cat("AVIRIS PCA fit in the cache was made with other wavelengths / band windows / settings -> re-fitted\n") }
  cat(sprintf("AVIRIS : %s\n         %d bands, %.1f m, %d x %d px; wavelengths %.0f-%.0f nm from %s\n", path,
              terra::nlyr(r), mean(terra::res(r)), ncol(r), nrow(r), min(wl), max(wl), wlx$source))
  set.seed(if (exists("SEED")) SEED else 42L)
  S <- terra::spatSample(r, size = AV_N_SAMPLE, method = "regular", as.df = TRUE, warn = FALSE)
  X <- as.matrix(S); X[X < -1] <- NA                       # -9999 NoData that is not flagged in the file
  band_sd <- apply(X, 2, stats::sd, na.rm = TRUE); share_na <- colMeans(is.na(X))
  band_med <- apply(X, 2, stats::median, na.rm = TRUE)
  good <- aviris_good_bands(wl, band_sd, share_na, band_med)
  ok   <- stats::complete.cases(X[, good, drop = FALSE])
  idx  <- aviris_indices(X, wl, good)
  veg  <- idx[, "av_ndvi"] > AV_NDVI_MAX; wat <- .aviris_water(X, wl, good)
  keep <- ok & !(veg %in% TRUE) & !(wat %in% TRUE)
  cat(sprintf("         sample %d px: %d with data, %d vegetation (NDVI > %.2f), %d water -> PCA on %d px, %d good bands\n",
              nrow(X), sum(ok), sum(veg, na.rm = TRUE), AV_NDVI_MAX, sum(wat, na.rm = TRUE), sum(keep), sum(good)))
  Z  <- X[keep, good, drop = FALSE]; Z <- Z / rowMeans(Z)   # shape normalisation
  pc <- stats::prcomp(Z, center = TRUE, scale. = FALSE, rank. = AV_N_PC)
  ev <- pc$sdev^2 / sum(pc$sdev^2)
  fit <- list(path = path, wl = wl, fwhm = wlx$fwhm, good = good, center = pc$center,
              rotation = pc$rotation[, seq_len(AV_N_PC), drop = FALSE], sdev = pc$sdev, ev = ev,
              n_pc = as.integer(AV_N_PC), n_sample = nrow(X), n_fit = sum(keep), ndvi_max = AV_NDVI_MAX,
              windows = AV_WV_WINDOWS, wl_range = AV_WL_RANGE, wl_source = wlx$source,
              band_sd = band_sd, band_med = band_med, share_na = share_na, fitted = Sys.time())
  saveRDS(fit, f_rds)
  write.csv(data.frame(band = which(good), wavelength_nm = wl[good], fwhm_nm = wlx$fwhm[good], center = pc$center,
                       round(fit$rotation, 6)), file.path(av_cache_dir(), "aviris_pca_loadings.csv"), row.names = FALSE)
  write.csv(data.frame(pc = seq_along(ev), sdev = pc$sdev, prop_var = ev, cum_var = cumsum(ev)),
            file.path(av_cache_dir(), "aviris_pca_variance.csv"), row.names = FALSE)
  write.csv(data.frame(band = seq_along(wl), wavelength_nm = wl, fwhm_nm = wlx$fwhm, good = good,
                       sd = band_sd, median = band_med, share_na = share_na), file.path(av_cache_dir(), "aviris_bands.csv"), row.names = FALSE)
  cat(sprintf("         %d shape PCs explain %.1f %% of the shape variance (PC1 %.1f %%); loadings -> aviris_pca_loadings.csv\n",
              AV_N_PC, 100 * sum(ev[seq_len(AV_N_PC)]), 100 * ev[1]))
  fit
}

## ---- feature raster at 10.7 m ----------------------------------------------------------------------------
## pixel -> (av_pc_01.., indices); PCs, ferric ratio and depths are NA on vegetation / water / NoData,
## albedo, NDVI and CAI are kept everywhere there is data
aviris_feature_fun <- function(fit) {
  pc_names <- sprintf("av_pc_%02d", seq_len(fit$n_pc))
  function(model, newdata, ...) {
    X <- as.matrix(newdata); X[X < -1] <- NA
    out <- matrix(NA_real_, nrow(X), fit$n_pc + length(AV_INDEX_NAMES), dimnames = list(NULL, c(pc_names, AV_INDEX_NAMES)))
    ok <- stats::complete.cases(X[, fit$good, drop = FALSE])
    if (!any(ok)) return(out)
    idx <- aviris_indices(X[ok, , drop = FALSE], fit$wl, fit$good)
    Z   <- X[ok, fit$good, drop = FALSE]; Z <- Z / rowMeans(Z)
    sc  <- sweep(Z, 2, fit$center, "-") %*% fit$rotation
    mask <- (idx[, "av_ndvi"] > fit$ndvi_max) %in% TRUE | .aviris_water(X[ok, , drop = FALSE], fit$wl, fit$good) %in% TRUE
    sc[mask, ] <- NA; idx[mask, setdiff(AV_INDEX_NAMES, c("av_albedo", "av_ndvi", "av_cai"))] <- NA
    out[ok, ] <- cbind(sc, idx)
    out
  }
}
.av_feature_def <- function(fit) list(depth_def = AV_DEPTH_DEF, index_names = AV_INDEX_NAMES, half_nm = AV_HALF_NM,
                                      ndwi_min = AV_NDWI_MIN, n_pc = fit$n_pc, fitted = fit$fitted)
## is the cached feature raster still valid for this fit and the current index definitions?
aviris_features_current <- function(fit) {
  f_tif <- file.path(av_cache_dir(), "aviris_features_10m.tif"); f_def <- paste0(f_tif, ".def.rds")
  file.exists(f_tif) && file.exists(f_def) && identical(readRDS(f_def), .av_feature_def(fit))
}
aviris_features <- function(fit, r = NULL, path = fit$path, refit = AV_REFIT) {
  f_tif <- file.path(av_cache_dir(), "aviris_features_10m.tif"); f_def <- paste0(f_tif, ".def.rds")
  lyr_names <- c(sprintf("av_pc_%02d", seq_len(fit$n_pc)), AV_INDEX_NAMES)
  if (!refit && aviris_features_current(fit)) {
    f <- terra::rast(f_tif)
    if (terra::nlyr(f) == length(lyr_names)) { names(f) <- lyr_names
      cat("AVIRIS feature raster re-used:", f_tif, "\n"); return(f) } }
  if (file.exists(f_tif)) cat("AVIRIS feature raster in the cache was made with another fit / other index definitions -> re-made\n")
  if (is.null(r)) r <- terra::rast(path)
  cat("Computing the AVIRIS feature raster (one pass over the mosaic) ->", f_tif, "\n")
  tmp  <- tempfile(fileext = ".tif")
  feat <- terra::predict(r, model = fit, fun = aviris_feature_fun(fit), na.rm = FALSE, filename = tmp,
                         overwrite = TRUE, wopt = list(datatype = "FLT4S"))
  names(feat) <- c(sprintf("av_pc_%02d", seq_len(fit$n_pc)), AV_INDEX_NAMES)   # layer names into the file
  terra::writeRaster(feat, f_tif, overwrite = TRUE, datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
  rm(feat); unlink(tmp)
  saveRDS(.av_feature_def(fit), f_def)
  terra::rast(f_tif)
}

## the cached feature raster WITHOUT the mosaic (a machine that got only data/processed/aviris/, e.g. Euler):
## checked against the cached fit and the current index definitions, else an error that says what to copy
aviris_cached_features <- function() {
  f_rds <- file.path(av_cache_dir(), "aviris_fit.rds"); f_tif <- file.path(av_cache_dir(), "aviris_features_10m.tif")
  if (!file.exists(f_rds) || !file.exists(f_tif))
    stop("AVIRIS mosaic not found and no cached fit / feature raster in ", av_cache_dir(),
         " -- copy data/processed/aviris/ (aviris_fit.rds, aviris_features_10m.tif + .def.rds) from the PC")
  fit <- readRDS(f_rds)
  if (!aviris_features_current(fit))
    stop("AVIRIS mosaic not found and the cached feature raster was made with other index definitions than ",
         "this code -- re-run 03 on the PC and copy data/processed/aviris/ again")
  f <- terra::rast(f_tif); names(f) <- c(sprintf("av_pc_%02d", seq_len(fit$n_pc)), AV_INDEX_NAMES)
  cat(sprintf("AVIRIS mosaic not on this machine -> cached feature raster (%d layers, fitted %s)\n",
              terra::nlyr(f), format(fit$fitted, "%Y-%m-%d %H:%M")))
  f
}

## ---- sampling into the covariate tables -------------------------------------------------------------------
## localities: mean of the 10.7 m features within AV_BUFFER_M (X, Y in EPSG:26911); plus n_av_px = valid pixels
aviris_at_points <- function(feat, X, Y, buffer_m = AV_BUFFER_M) {
  pv <- terra::vect(cbind(X, Y), type = "points", crs = AV_CRS)
  if (!identical(terra::crs(pv, describe = TRUE)$code, terra::crs(feat, describe = TRUE)$code)) pv <- terra::project(pv, terra::crs(feat))
  pb <- terra::buffer(pv, buffer_m)
  out <- terra::extract(feat, pb, fun = mean, na.rm = TRUE, ID = FALSE)
  out[] <- lapply(out, function(v) { v[is.nan(v)] <- NA; v })
  out$n_av_px <- terra::extract(feat[[1]], pb, fun = function(v, ...) sum(!is.na(v)), ID = FALSE)[, 1]
  out
}
## grid: area-weighted mean of the features over each GRID_M cell of build_grid() (cells aligned to GRID_M)
aviris_at_grid <- function(feat, g, spacing_m = GRID_M) {
  tmpl <- terra::rast(xmin = min(g$X) - spacing_m / 2, xmax = max(g$X) + spacing_m / 2,
                      ymin = min(g$Y) - spacing_m / 2, ymax = max(g$Y) + spacing_m / 2,
                      resolution = spacing_m, crs = AV_CRS)
  f_cell <- terra::resample(feat, tmpl, method = "average")
  out <- terra::extract(f_cell, terra::vect(cbind(g$X, g$Y), type = "points", crs = AV_CRS), ID = FALSE)
  out[] <- lapply(out, function(v) { v[is.nan(v)] <- NA; v })
  out
}
