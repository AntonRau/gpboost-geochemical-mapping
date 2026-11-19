## 03_extract_covariates.R -- build the COVARIATE tables used by the *_cov.R models.
## Two deliverables, both keyed so the model scripts can merge them without any
## raster code of their own (terra is needed ONLY here):
##   data/processed/covariates[_aviris]_at_localities.csv   (one row per CLUSTER_ID, ALL localities of the
##                                                           quadrangle: shared by every TARGET)
##   data/processed/covariates[_aviris]_at_grid.csv         (one row per build_grid(GRID_M) cell)
##
## Covariates = TERRAIN (7, same for both sources) + SPECTRAL (SPECTRAL_SOURCE, 00_setup.R):
##   TERRAIN (7)           -- derived from the DEM with terra::terrain():
##                            elevation, slope(deg), northness=cos(aspect), eastness=sin(aspect), tpi, tri, roughness
##   SENTINEL (12 + 5)     -- s2_01..s2_12, the declared index bands 1..12 of the Indices raster (band 13 = NDWI is
##                            dropped, exactly as the demo did; band 7 == "Gossan" is asserted) + pca_01..05, the
##                            provider's PCA bands; sampled at the point / cell centre      -> covariates_at_*.csv
##   AVIRIS (AV_N_PC + 8)  -- av_pc_01.. shape PCs of the 424-band AVIRIS-5 mosaic + albedo, NDVI, ferric ratio and
##                            5 band depths (functions/spectral_aviris.R); mean over a 25 m buffer at the localities,
##                            area-weighted mean over the 100 m cell on the grid    -> covariates_aviris_at_*.csv
##                            (AVIRIS_SEAMFIX: covariates_aviris_seamfix_at_*.csv, made by R/tools/aviris_seam_fix.R
##                            from these; this script only reads them)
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
##   AVIRIS   : 2_data/AVIRIS5_Golconda/**/AVIRIS5_GeoFrame_mosaic.tif, 10.7 m, EPSG:26911 (see spectral_aviris.R)
##
## Localities = all localities inside the quadrangle (data/processed/localities.csv, 01_prepare.R,
## EPSG:26911 X/Y), so the covariate tables serve every target. They are extracted ONCE: a later run
## (another TARGET) re-uses them if they cover all localities; COV_REEXTRACT <- TRUE forces a new
## extraction. Grid cells come from build_grid(GRID_M) -- so re-extract if you change GRID_M.
## The correlation part (covariates / co-located elements vs log10 TARGET) is target-specific:
##   data/processed/<TARGET>/covariate_correlations[_aviris].csv, element_correlations.csv
##   figures/0_data/fig_covariate_correlation.png, fig_predictor_contrast.png   (in the run's output folder)
##
## Paths can be overridden before source()ing (used by the cloud smoke-test):
##   COV_DEM_PATH, COV_IND_PATH, COV_PCA_PATH, AVIRIS_PATH  -> explicit raster files
##   COV_WRITE (default TRUE)     -> set FALSE to return tables without writing CSVs

source("R/0_data/02_load_data.R")           # -> model (TARGET localities), PROC_DIR, GRID_M, COORD_SCALE, SPECTRAL_SOURCE
source("functions/build_grid.R")     # -> build_grid()
source("functions/covariates.R")     # -> COV_TERRAIN, COV_SPECTRAL, .cov_loc_path(), cov_desc(), cov_group()
if (SPECTRAL_SOURCE == "aviris") source("functions/spectral_aviris.R")

TERRAIN_COLS <- COV_TERRAIN
LOC_F <- .cov_loc_path()
GRD_F <- .cov_grid_path()
LOCS  <- if (file.exists(file.path(PROC_DIR, "localities.csv")))
  utils::read.csv(file.path(PROC_DIR, "localities.csv")) else model[, c("CLUSTER_ID", "X", "Y")]
if (!exists("COV_REEXTRACT")) COV_REEXTRACT <- FALSE
if (!exists("COV_WRITE")) COV_WRITE <- TRUE
## the grid must match build_grid() on THIS machine: the quadrangle mask depends on the PROJ version
## (NAD83 -> WGS84 transform), so a covariate grid extracted elsewhere can miss a boundary cell
grid_ok <- function() {
  if (!file.exists(GRD_F)) return(FALSE)
  key <- function(x, y) paste(round(x, 3), round(y, 3), sep = "_")
  g <- build_grid(GRID_M); gr <- utils::read.csv(GRD_F)
  ok <- all(key(g$X, g$Y) %in% key(gr$X, gr$Y))
  if (!ok) cat("Covariate grid does not match build_grid() here (PROJ / GRID_M differs) -> re-extract\n")
  ok
}
need_extract <- COV_REEXTRACT || !file.exists(LOC_F) || !grid_ok() ||
  !all(LOCS$CLUSTER_ID %in% utils::read.csv(LOC_F)$CLUSTER_ID)
## AVIRIS: the tables are also stale when the cached PCA fit no longer matches the mosaic's wavelengths, the band
## windows or AV_N_PC / AV_NDVI_MAX (-> 03 re-fits and re-extracts by itself), or when they predate the fit / raster
## (needs the mosaic; on a machine without it -- Euler gets only the tables and data/processed/aviris/ -- the tables
## are trusted as they are)
if (!need_extract && SPECTRAL_SOURCE == "aviris") {
  .mosaic <- tryCatch(aviris_path(), error = function(e) NA_character_)
  if (is.na(.mosaic)) {
    cat("AVIRIS mosaic not available on this machine -> the extracted covariate tables are used as they are\n")
  } else {
    .fit_ok <- aviris_fit_current(.mosaic)
    .fea_ok <- .fit_ok && aviris_features_current(readRDS(file.path(av_cache_dir(), "aviris_fit.rds")))
    if (!.fit_ok || !.fea_ok || !aviris_tables_current(c(LOC_F, GRD_F))) {
      cat("AVIRIS fit / feature raster / tables are outdated for the current wavelengths, band windows or index definitions",
          "-> re-fit / re-make / re-extract as needed\n")
      need_extract <- TRUE }
  }
}
## AVIRIS_SEAMFIX (00_setup.R): the seam-corrected tables are made by R/tools/aviris_seam_fix.R from the uncorrected ones,
## never by this script -- an extraction here would write UNCORRECTED values under the seamfix name
if (need_extract && SPECTRAL_SOURCE == "aviris" && isTRUE(AVIRIS_SEAMFIX))
  stop(basename(LOC_F), " / ", basename(GRD_F), " are missing or out of date for this machine (grid, fit or feature ",
       "raster). Make the uncorrected AVIRIS tables first (03 with AVIRIS_SEAMFIX unset), then run ",
       "Rscript R/tools/aviris_seam_fix.R on THIS machine.")
if (!need_extract) {
  loc <- utils::read.csv(LOC_F, check.names = FALSE); grd <- utils::read.csv(GRD_F, check.names = FALSE)
  cat(sprintf("%s covariates already extracted for all %d localities + %d grid cells -> re-used (COV_REEXTRACT <- TRUE to redo)\n",
              SPEC_LABEL, nrow(loc), nrow(grd)))
} else {

if (!requireNamespace("terra", quietly = TRUE))
  stop("Package 'terra' is required for covariate extraction. install.packages('terra')")
suppressPackageStartupMessages(library(terra))

## ---- terrain stack on the project grid (EPSG:26911) -----------------------
if (!exists("COV_DEM_PATH")) {
  topo_dir <- file.path(DEMO_DIR, "data", "raw", "topographic derivatives")
  COV_DEM_PATH <- file.path(topo_dir, "golconda_dem.tif")
}
if (!file.exists(COV_DEM_PATH)) stop("Raster not found: ", COV_DEM_PATH)
cat("DEM :", COV_DEM_PATH, "\n")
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
extract_terrain <- function(X, Y) {
  pv <- terra::vect(cbind(X, Y), type = "points", crs = TERR_CRS)
  terra::extract(topo, pv, ID = FALSE)                                 # already 26911
}

if (SPECTRAL_SOURCE == "sentinel") {
## ==== SENTINEL: index bands 1..12 + the provided PCA bands, sampled at the point ===========================
if (!exists("COV_IND_PATH")) {
  sent_dir <- file.path(DEMO_DIR, "data", "raw", "sentinel2 multispectral derivatives")
  cand <- list.files(sent_dir, pattern = "Indices\\.tif$", full.names = TRUE)
  if (!length(cand)) stop("No *_Indices.tif found in: ", sent_dir)
  COV_IND_PATH <- cand[1]
}
if (!file.exists(COV_IND_PATH)) stop("Raster not found: ", COV_IND_PATH)
cat("IND :", COV_IND_PATH, "\n")
ind <- terra::rast(COV_IND_PATH)
if (terra::nlyr(ind) < 12) stop("Indices raster has <12 bands: ", terra::nlyr(ind))
## sanity: band 7 is the Gossan index (same check the demo notebook makes)
b7 <- tryCatch(names(ind)[7], error = function(e) NA_character_)
if (!is.na(b7) && !grepl("gossan", b7, ignore.case = TRUE))
  warning("Band 7 is '", b7, "', expected 'Gossan'. Band order may differ from the demo.")
ind <- ind[[1:12]]
names(ind) <- COV_SENTINEL

## the 5 provided PCA bands (optional)
if (!exists("COV_PCA_PATH")) {
  candp <- list.files(dirname(COV_IND_PATH), pattern = "PCA_transformed\\.tif$", full.names = TRUE)
  COV_PCA_PATH <- if (length(candp)) candp[1] else NA_character_
}
pca <- NULL
if (!is.na(COV_PCA_PATH) && file.exists(COV_PCA_PATH)) {
  pca <- terra::rast(COV_PCA_PATH)
  if (terra::nlyr(pca) >= 5) { pca <- pca[[1:5]]; names(pca) <- COV_PCA
    cat("PCA :", COV_PCA_PATH, "(", terra::nlyr(pca), "bands )\n")
  } else { warning("PCA raster has <5 bands; skipping."); pca <- NULL }
} else cat("PCA : not found next to the Indices raster -> Sentinel PCA covariates skipped.\n")

extract_spectral <- function(X, Y, what = "points") {
  pv  <- terra::vect(cbind(X, Y), type = "points", crs = TERR_CRS)
  out <- terra::extract(ind, terra::project(pv, terra::crs(ind)), ID = FALSE)
  if (!is.null(pca))
    out <- cbind(out, terra::extract(pca, terra::project(pv, terra::crs(pca)), ID = FALSE))
  out
}
SPECTRAL_COLS <- c(COV_SENTINEL, if (!is.null(pca)) COV_PCA)

} else {
## ==== AVIRIS: shape PCs + indices of the hyperspectral mosaic (functions/spectral_aviris.R) ===============
## fit (cached) -> feature raster at 10.7 m (cached) -> 25 m buffer means at the localities, cell means on the grid
## without the mosaic (Euler gets only data/processed/aviris/): extract from the cached feature raster -- needed
## there because build_grid() keeps one boundary cell more under Euler's PROJ (14 573 vs 14 572 cells)
.mosaic <- tryCatch(aviris_path(), error = function(e) NA_character_)
if (is.na(.mosaic)) {
  av_feat <- aviris_cached_features()
} else {
  av_r    <- terra::rast(.mosaic)
  av_fit  <- aviris_fit(av_r)
  av_feat <- aviris_features(av_fit, av_r)
}
SPECTRAL_COLS <- names(av_feat)
stopifnot("spectral_aviris.R and covariates.R disagree on the AVIRIS index names" =
            setequal(setdiff(SPECTRAL_COLS, grep("^av_pc_", SPECTRAL_COLS, value = TRUE)), COV_AVIRIS_IDX))
extract_spectral <- function(X, Y, what = c("points", "grid")) {
  what <- match.arg(what)
  if (what == "points") aviris_at_points(av_feat, X, Y) else aviris_at_grid(av_feat, data.frame(X = X, Y = Y))
}
}

## ---- localities (all of the quadrangle) -------------------------------------
loc <- cbind(extract_terrain(LOCS$X, LOCS$Y), extract_spectral(LOCS$X, LOCS$Y, "points"))
loc <- cbind(CLUSTER_ID = LOCS$CLUSTER_ID, loc)
rep_cols <- intersect(c(TERRAIN_COLS, SPECTRAL_COLS), names(loc))
n_na_loc <- colSums(is.na(loc[, rep_cols]))
cat("\n== covariates at", nrow(loc), "localities ==\n")
cat("NAs per column:\n"); print(n_na_loc)
if ("n_av_px" %in% names(loc))
  cat(sprintf("AVIRIS pixels per %d m buffer: median %d, %d localities with none (NoData / outside / all vegetation)\n",
              AV_BUFFER_M, as.integer(median(loc$n_av_px)), sum(loc$n_av_px == 0)))

## cross-check sentinel against the demo's pre-extracted file, if present
chk_path <- file.path(PROC_DIR, "sentinel_indices_at_localities.csv")
if (SPECTRAL_SOURCE == "sentinel" && file.exists(chk_path)) {
  old <- utils::read.csv(chk_path, check.names = FALSE)
  mg  <- merge(loc[, c("CLUSTER_ID", COV_SENTINEL)],
               old[, c("CLUSTER_ID", COV_SENTINEL)], by = "CLUSTER_ID",
               suffixes = c("_new", "_old"))
  cors <- sapply(COV_SENTINEL, function(c)
    suppressWarnings(cor(mg[[paste0(c, "_new")]], mg[[paste0(c, "_old")]],
                         use = "complete.obs")))
  cat("\nSentinel re-extraction vs demo file (Pearson r, should be ~1.00):\n")
  print(round(cors, 4))
}

## ---- grid -----------------------------------------------------------------
g   <- build_grid(GRID_M)
grd <- cbind(X = g$X, Y = g$Y, extract_terrain(g$X, g$Y), extract_spectral(g$X, g$Y, "grid"))
cat("\n== covariates at", nrow(grd), "grid cells (", GRID_M, "m ) ==\n")
cat("NAs per column:\n")
print(colSums(is.na(grd[, intersect(c(TERRAIN_COLS, SPECTRAL_COLS), names(grd))])))

## ---- write ----------------------------------------------------------------
if (isTRUE(COV_WRITE)) {
  write.csv(loc, LOC_F, row.names = FALSE)
  write.csv(grd, GRD_F, row.names = FALSE)
  cat("\nWrote", basename(LOC_F), "and", basename(GRD_F), "in data/processed/\n")
}
}   # end of the extraction (need_extract)

## the column set of THIS run (covariates.R resolved COV_SPECTRAL from the table header, which may have been
## written just now -> re-source so COV_ALL is current for the correlation part and for callers)
source("functions/covariates.R")

## ---- covariate vs TARGET: correlation analysis + table figure -------------
## Pearson + Spearman of each covariate against log10(TARGET), at the TARGET's localities.
## Covariates are labelled by WHAT THEY MEASURE (cov_desc(), functions/covariates.R), not s2_01 / av_pc_01.
## Writes covariate_correlations[_aviris].csv and a rendered table figure.
cud      <- merge(loc, model[, c("CLUSTER_ID", "y_log10")], by = "CLUSTER_ID")
cov_cols <- intersect(COV_ALL, names(cud))
.cor <- function(c, method) suppressWarnings(
  stats::cor(cud[[c]], cud$y_log10, use = "complete.obs", method = method))
cor_df <- data.frame(
  covariate    = cov_cols,
  description  = cov_desc(cov_cols),
  group        = cov_group(cov_cols),
  pearson_r    = round(vapply(cov_cols, .cor, 0, method = "pearson"), 4),
  spearman_rho = round(vapply(cov_cols, .cor, 0, method = "spearman"), 4),
  stringsAsFactors = FALSE)
cor_df$r2 <- round(cor_df$pearson_r^2, 4)
cor_df    <- cor_df[order(-abs(cor_df$pearson_r)), ]
cat(tlab("\n== covariate vs log10(Cu) correlation at"), nrow(cud), "localities ==\n")
print(cor_df[, c("description", "group", "pearson_r", "r2", "spearman_rho")], row.names = FALSE)
cat(sprintf(tlab("Strongest |r| = %.3f (%s).\n"), abs(cor_df$pearson_r[1]), cor_df$description[1]))
if (isTRUE(COV_WRITE))
  write.csv(cor_df, file.path(TPROC_DIR, paste0("covariate_correlations", .cov_tag, ".csv")), row.names = FALSE)

## table figure: one coloured cell per Pearson r (+ r^2 and Spearman columns), grouped
if (isTRUE(COV_WRITE) && requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  FIGDIR <- file.path(OUT_DIR, "figures"); dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)
  d <- cor_df
  d$description <- factor(d$description, levels = rev(d$description))
  d$group       <- factor(d$group, levels = COV_GROUPS)
  M <- max(abs(d$pearson_r))
  p <- ggplot(d, aes(y = description)) +
    geom_tile(aes(x = "r", fill = pearson_r), colour = "white", width = .9, height = .9) +
    geom_text(aes(x = "r",        label = sprintf("%+.3f", pearson_r)),    size = 3) +
    geom_text(aes(x = "r^2",      label = sprintf("%.3f",  r2)),           size = 3, colour = "#333333") +
    geom_text(aes(x = "Spearman", label = sprintf("%+.3f", spearman_rho)), size = 3, colour = "#333333") +
    scale_fill_gradient2(name = "Pearson r", low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-M, M)) +
    scale_x_discrete(position = "top", limits = c("r", "r^2", "Spearman")) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") +
    labs(title = sprintf(tlab("Covariate correlation with log10(Cu) at %d localities"), nrow(cud)),
         subtitle = sprintf("Pearson r coloured; max |r| = %.2f (strongest: %s)", M, cor_df$description[1]),
         x = NULL, y = NULL) +
    theme_minimal(base_size = 10.5) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold"),
          axis.ticks = element_blank(), strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "#6b6b6b", size = 9))
  tryCatch({
    ggsave(fig_file("fig_covariate_correlation.png"), p, width = 8.5, height = 5.5 + 0.17 * nrow(d), dpi = 150)
    cat("fig_covariate_correlation.png written ->", fig_file("fig_covariate_correlation.png"), "\n")
  }, error = function(e) message("could NOT write fig_covariate_correlation.png (",
       conditionMessage(e), ") -- is it open in a viewer or mid-OneDrive-sync?"))
}

## ---- co-located geochemical elements vs TARGET (the CONTRAST) -------------
## The raw E-spec table carries ~30 other elements measured at the SAME samples. These are
## NOT rasters (only exist at the 902 localities -> usable off-sample only via cokriging), but
## they correlate with Cu far more strongly than any terrain/spectral covariate. Metric:
## Spearman rho (rank-based -> robust to the heavy skew and the below-detection zeros).
ESPEC_PATH <- if (exists("COV_ESPEC_PATH")) COV_ESPEC_PATH else if (file.exists(RAW_CSV)) RAW_CSV else
  file.path(DEMO_DIR, "data", "raw", "golconda_espec_locality_25m.csv")
if (file.exists(ESPEC_PATH)) {
  esp       <- utils::read.csv(ESPEC_PATH, check.names = FALSE)
  elem_cols <- setdiff(grep("(PPM|PCT)_S$", names(esp), value = TRUE), TG$col)   # all but the target
  em        <- merge(esp[, c("CLUSTER_ID", elem_cols)], model[, c("CLUSTER_ID", "y_log10")],
                     by = "CLUSTER_ID")
  esym <- function(col) { p <- sub("(PPM|PCT)_S$", "", col)
    if (nchar(p) == 1) p else paste0(substr(p, 1, 1), tolower(substring(p, 2))) }
  sub0 <- function(x) { mp <- suppressWarnings(min(x[x > 0 & is.finite(x)]))
    if (is.finite(mp)) x[x == 0] <- mp / 2; x }        # below-detection 0 -> half min positive
  el_rows <- lapply(elem_cols, function(c) {
    x <- suppressWarnings(as.numeric(em[[c]])); y <- em$y_log10
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 100 || stats::sd(x[ok]) == 0) return(NULL)
    data.frame(element = esym(c), column = c, n = sum(ok),
               spearman_rho  = round(suppressWarnings(cor(x[ok], y[ok], method = "spearman")), 4),
               pearson_log_r = round(suppressWarnings(cor(log10(sub0(x[ok])), y[ok])), 4),
               stringsAsFactors = FALSE)
  })
  elem_df <- do.call(rbind, el_rows)
  elem_df <- elem_df[order(-abs(elem_df$spearman_rho)), ]
  cat(tlab("\n== co-located geochemical elements vs log10(Cu), by |Spearman rho| ==\n"))
  print(utils::head(elem_df[, c("element", "n", "spearman_rho", "pearson_log_r")], 12), row.names = FALSE)
  if (isTRUE(COV_WRITE))
    write.csv(elem_df, file.path(TPROC_DIR, "element_correlations.csv"), row.names = FALSE)

  ## combined CONTRAST figure: top elements vs ALL terrain/spectral covariates, one Spearman scale
  if (isTRUE(COV_WRITE) && requireNamespace("ggplot2", quietly = TRUE)) {
    library(ggplot2)
    FIGDIR <- file.path(OUT_DIR, "figures"); dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)
    topel <- utils::head(elem_df, 15)
    comb  <- rbind(
      data.frame(label = topel$element,       group = "Geochemical element (co-located)",
                 rho = topel$spearman_rho, stringsAsFactors = FALSE),
      data.frame(label = cor_df$description,   group = cor_df$group,
                 rho = cor_df$spearman_rho, stringsAsFactors = FALSE))
    comb$group <- factor(comb$group, levels = c("Geochemical element (co-located)", setdiff(COV_GROUPS, "Terrain"), "Terrain"))
    comb <- comb[order(comb$group, -abs(comb$rho)), ]
    comb$label <- factor(comb$label, levels = rev(unique(comb$label)))
    Mc <- max(abs(comb$rho))
    pc <- ggplot(comb, aes(x = "rho", y = label, fill = rho)) +
      geom_tile(colour = "white", width = .9, height = .9) +
      geom_text(aes(label = sprintf("%+.3f", rho)), size = 3) +
      scale_fill_gradient2(name = "Spearman rho", low = "#2166AC", mid = "white", high = "#B2182B",
                           midpoint = 0, limits = c(-Mc, Mc)) +
      scale_x_discrete(position = "top") +
      facet_grid(group ~ ., scales = "free_y", space = "free_y") +
      labs(title = sprintf(tlab("Predictor correlation with log10(Cu) at %d localities (Spearman rho)"), nrow(em)),
           subtitle = paste0(sprintf("Co-located elements reach |rho| up to %.2f; terrain/%s max %.2f.",
             max(abs(topel$spearman_rho)), SPEC_LABEL, max(abs(cor_df$spearman_rho))),
             "  NB elements are co-located samples (no raster) -> off-sample only via cokriging;\n",
             sprintf("terrain/%s covariates are wall-to-wall.", SPEC_LABEL)),
           x = NULL, y = NULL) +
      theme_minimal(base_size = 10.5) +
      theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks = element_blank(),
            strip.text = element_text(face = "bold", size = 8), plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(colour = "#6b6b6b", size = 8.5))
    tryCatch({
      ggsave(fig_file("fig_predictor_contrast.png"), pc, width = 8.5, height = 7 + 0.17 * nrow(comb), dpi = 150)
      cat("fig_predictor_contrast.png written ->", fig_file("fig_predictor_contrast.png"), "\n")
    }, error = function(e) message("could NOT write fig_predictor_contrast.png (",
         conditionMessage(e), ") -- is it open in a viewer or mid-OneDrive-sync?"))
  }
} else {
  cat("\nE-spec raw table not found (", ESPEC_PATH, ") -- skipping element correlation.\n")
}

## expose for the model scripts / tests
COV_LOCALITIES <- loc
COV_GRID       <- grd
