## 03_extract_covariates.R -- build the COVARIATE tables used by the *_cov.R models.
## Two deliverables, both keyed so the model scripts can merge them without any
## raster code of their own (terra is needed ONLY here):
##   data/processed/covariates_at_localities.csv   (one row per CLUSTER_ID, ALL localities of the
##                                                  quadrangle: shared by every TARGET)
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
## Localities = all localities inside the quadrangle (data/processed/localities.csv, 01_prepare.R,
## EPSG:26911 X/Y), so the covariate tables serve every target. They are extracted ONCE: a later run
## (another TARGET) re-uses them if they cover all localities; COV_REEXTRACT <- TRUE forces a new
## extraction. Grid cells come from build_grid(GRID_M) -- so re-extract if you change GRID_M.
## The correlation part (covariates / co-located elements vs log10 TARGET) is target-specific:
##   data/processed/<TARGET>/covariate_correlations.csv, element_correlations.csv
##   figures/0_data/fig_covariate_correlation.png, fig_predictor_contrast.png
##
## Paths can be overridden before source()ing (used by the cloud smoke-test):
##   COV_DEM_PATH, COV_IND_PATH  -> explicit raster files
##   COV_WRITE (default TRUE)     -> set FALSE to return tables without writing CSVs

source("R/0_data/02_load_data.R")           # -> model (TARGET localities), PROC_DIR, GRID_M, COORD_SCALE
source("functions/build_grid.R")     # -> build_grid()

TERRAIN_COLS  <- c("elevation", "slope", "northness", "eastness", "tpi", "tri", "roughness")
SENTINEL_COLS <- sprintf("s2_%02d", 1:12)
PCA_COLS      <- sprintf("pca_%02d", 1:5)
LOC_F <- file.path(PROC_DIR, "covariates_at_localities.csv")
GRD_F <- file.path(PROC_DIR, "covariates_at_grid.csv")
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
if (!need_extract) {
  loc <- utils::read.csv(LOC_F, check.names = FALSE); grd <- utils::read.csv(GRD_F, check.names = FALSE)
  cat(sprintf("Covariates already extracted for all %d localities + %d grid cells -> re-used (COV_REEXTRACT <- TRUE to redo)\n",
              nrow(loc), nrow(grd)))
} else {

if (!requireNamespace("terra", quietly = TRUE))
  stop("Package 'terra' is required for covariate extraction. install.packages('terra')")
suppressPackageStartupMessages(library(terra))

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

## ---- sentinel PCA stack: the 5 provided PCA bands (optional) ---------------
PCA_COLS <- sprintf("pca_%02d", 1:5)
if (!exists("COV_PCA_PATH")) {
  candp <- list.files(dirname(COV_IND_PATH), pattern = "PCA_transformed\\.tif$", full.names = TRUE)
  COV_PCA_PATH <- if (length(candp)) candp[1] else NA_character_
}
pca <- NULL
if (!is.na(COV_PCA_PATH) && file.exists(COV_PCA_PATH)) {
  pca <- terra::rast(COV_PCA_PATH)
  if (terra::nlyr(pca) >= 5) { pca <- pca[[1:5]]; names(pca) <- PCA_COLS
    cat("PCA :", COV_PCA_PATH, "(", terra::nlyr(pca), "bands )\n")
  } else { warning("PCA raster has <5 bands; skipping."); pca <- NULL }
} else cat("PCA : not found next to the Indices raster -> Sentinel PCA covariates skipped.\n")

## ---- generic extractor: points given as EPSG:26911 X/Y (metres) ------------
extract_cov <- function(X, Y) {
  pv       <- terra::vect(cbind(X, Y), type = "points", crs = TERR_CRS)
  topo_df  <- terra::extract(topo, pv, ID = FALSE)                     # already 26911
  sent_df  <- terra::extract(ind, terra::project(pv, terra::crs(ind)), ID = FALSE)
  out      <- cbind(topo_df, sent_df)
  if (!is.null(pca))
    out <- cbind(out, terra::extract(pca, terra::project(pv, terra::crs(pca)), ID = FALSE))
  out
}

## ---- localities (all of the quadrangle) -------------------------------------
loc <- extract_cov(LOCS$X, LOCS$Y)
loc <- cbind(CLUSTER_ID = LOCS$CLUSTER_ID, loc)
rep_cols <- intersect(c(TERRAIN_COLS, SENTINEL_COLS, PCA_COLS), names(loc))
n_na_loc <- colSums(is.na(loc[, rep_cols]))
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
print(colSums(is.na(grd[, intersect(c(TERRAIN_COLS, SENTINEL_COLS, PCA_COLS), names(grd))])))

## ---- write ----------------------------------------------------------------
if (isTRUE(COV_WRITE)) {
  write.csv(loc, file.path(PROC_DIR, "covariates_at_localities.csv"), row.names = FALSE)
  write.csv(grd, file.path(PROC_DIR, "covariates_at_grid.csv"),        row.names = FALSE)
  cat("\nWrote data/processed/covariates_at_localities.csv and covariates_at_grid.csv\n")
}
}   # end of the extraction (need_extract)
## ---- covariate vs TARGET: correlation analysis + table figure -------------
## Pearson + Spearman of each covariate against log10(TARGET), at the TARGET's localities.
## Sentinel bands are labelled by WHAT THEY MEASURE (feature_dictionary.json / raw README),
## not s2_01..s2_12. Writes covariate_cu_correlations.csv and a rendered table figure.
COV_DESC <- c(
  elevation = "Elevation", slope = "Slope (deg)", northness = "Northness cos(aspect)",
  eastness = "Eastness sin(aspect)", tpi = "TPI (topographic position)",
  tri = "TRI (terrain ruggedness)", roughness = "Roughness",
  s2_01 = "Iron Oxide Ratio", s2_02 = "Ferric Iron", s2_03 = "Ferrous Iron",
  s2_04 = "Mafic Index", s2_05 = "Ferric Oxides (B11/B8)", s2_06 = "Clay/Kaolinite/AlOH",
  s2_07 = "Gossan", s2_08 = "Carbonate Index", s2_09 = "Chlorite Index",
  s2_10 = "Hydroxyl Alteration Proxy", s2_11 = "Biotite/Chlorite/Amphibole", s2_12 = "NDVI",
  ## PCA labels interpreted from each PC's correlation with the named indices (the provider
  ## ships no loadings; signs are arbitrary). PC1/2 = iron-oxide axes, PC3 = gossan/alteration.
  pca_01 = "PCA-1 (iron-oxide/ferric)", pca_02 = "PCA-2 (iron-oxide/chlorite)",
  pca_03 = "PCA-3 (gossan/alteration)", pca_04 = "PCA-4 (residual/mixed)",
  pca_05 = "PCA-5 (mafic vs clay)")

cud      <- merge(loc, model[, c("CLUSTER_ID", "y_log10")], by = "CLUSTER_ID")
cov_cols <- intersect(c(TERRAIN_COLS, SENTINEL_COLS, PCA_COLS), names(cud))
.cor <- function(c, method) suppressWarnings(
  stats::cor(cud[[c]], cud$y_log10, use = "complete.obs", method = method))
cov_grp <- function(c) if (c %in% TERRAIN_COLS) "Terrain" else
  if (c %in% PCA_COLS) "Sentinel PCA" else "Sentinel index"
cor_df <- data.frame(
  covariate    = cov_cols,
  description  = unname(COV_DESC[cov_cols]),
  group        = vapply(cov_cols, cov_grp, ""),
  pearson_r    = round(vapply(cov_cols, .cor, 0, method = "pearson"), 4),
  spearman_rho = round(vapply(cov_cols, .cor, 0, method = "spearman"), 4),
  stringsAsFactors = FALSE)
cor_df$r2 <- round(cor_df$pearson_r^2, 4)
cor_df    <- cor_df[order(-abs(cor_df$pearson_r)), ]
cat(tlab("\n== covariate vs log10(Cu) correlation at"), nrow(cud), "localities ==\n")
print(cor_df[, c("description", "group", "pearson_r", "r2", "spearman_rho")], row.names = FALSE)
cat(sprintf(tlab("Strongest |r| = %.3f (%s); all others weaker -> little/no linear Cu signal.\n"),
            abs(cor_df$pearson_r[1]), cor_df$description[1]))
if (isTRUE(COV_WRITE))
  write.csv(cor_df, file.path(TPROC_DIR, "covariate_correlations.csv"), row.names = FALSE)

## table figure: one coloured cell per Pearson r (+ r^2 and Spearman columns), grouped
if (isTRUE(COV_WRITE) && requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  FIGDIR <- file.path(OUT_DIR, "figures"); dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)
  d <- cor_df
  d$description <- factor(d$description, levels = rev(d$description))
  d$group       <- factor(d$group, levels = c("Terrain", "Sentinel index", "Sentinel PCA"))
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
         subtitle = sprintf("Pearson r coloured; all |r| <= %.2f -> essentially no linear signal (strongest: %s)",
                            M, cor_df$description[1]),
         x = NULL, y = NULL) +
    theme_minimal(base_size = 10.5) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold"),
          axis.ticks = element_blank(), strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "#6b6b6b", size = 9))
  tryCatch({
    ggsave(fig_file("fig_covariate_correlation.png"), p, width = 8.5, height = 7, dpi = 150)
    cat("fig_covariate_correlation.png written ->", fig_file("fig_covariate_correlation.png"), "\n")
  }, error = function(e) message("could NOT write fig_covariate_correlation.png (",
       conditionMessage(e), ") -- is it open in a viewer or mid-OneDrive-sync?"))
}

## ---- co-located geochemical elements vs TARGET (the CONTRAST) -------------
## The raw E-spec table carries ~30 other elements measured at the SAME samples. These are
## NOT rasters (only exist at the 902 localities -> usable off-sample only via cokriging), but
## they correlate with Cu far more strongly than any terrain/Sentinel covariate. Metric:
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

  ## combined CONTRAST figure: top elements vs ALL terrain/Sentinel covariates, one Spearman scale
  if (isTRUE(COV_WRITE) && requireNamespace("ggplot2", quietly = TRUE)) {
    library(ggplot2)
    FIGDIR <- file.path(OUT_DIR, "figures"); dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)
    topel <- utils::head(elem_df, 15)
    comb  <- rbind(
      data.frame(label = topel$element,       group = "Geochemical element (co-located)",
                 rho = topel$spearman_rho, stringsAsFactors = FALSE),
      data.frame(label = cor_df$description,   group = cor_df$group,
                 rho = cor_df$spearman_rho, stringsAsFactors = FALSE))
    comb$group <- factor(comb$group,
      levels = c("Geochemical element (co-located)", "Sentinel index", "Sentinel PCA", "Terrain"))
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
           subtitle = paste0(sprintf("Co-located elements reach |rho| up to %.2f; terrain/Sentinel max ~ %.2f.",
             max(abs(topel$spearman_rho)), max(abs(cor_df$spearman_rho))),
             "  NB elements are co-located samples (no raster) -> off-sample only via cokriging;\n",
             "terrain/Sentinel are wall-to-wall but near-zero signal."),
           x = NULL, y = NULL) +
      theme_minimal(base_size = 10.5) +
      theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks = element_blank(),
            strip.text = element_text(face = "bold", size = 8), plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(colour = "#6b6b6b", size = 8.5))
    tryCatch({
      ggsave(fig_file("fig_predictor_contrast.png"), pc, width = 8.5, height = 10.5, dpi = 150)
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
