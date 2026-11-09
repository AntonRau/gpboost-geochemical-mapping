## 04_inspect_aviris.R -- first look at the AVIRIS-5 hyperspectral mosaic (2_data/AVIRIS5_Golconda).
## Read-only inspection, no modelling: what is in the file, which bands are usable, does it cover the
## localities and the 100 m grid, how does it look. Everything goes to data/processed/aviris/ (shared by
## all targets, like the covariate tables):
##   summary.txt            gdalinfo-style description (CRS, extent, resolution, data type, NoData, metadata)
##   band_summary.csv       one row per band: wavelength (if the file carries it), min/median/max, sd,
##                          share NA / zero / negative on a pixel sample, flag "bad" (water-vapour windows,
##                          constant or mostly-NA bands)
##   locality_coverage.csv  one row per locality: inside extent?, NoData at the point?, n valid pixels in a
##                          25 m buffer, distance to the nearest NoData pixel (mosaic edges / gaps)
##   grid_coverage.csv      the build_grid(GRID_M) cells with a flag whether the mosaic has data there
##   quicklook_rgb.png      true-colour quicklook (~640 / 550 / 460 nm) + localities, and the NoData mask
##   spectra_examples.png   reflectance spectra at 12 random localities (bad bands shaded)
## Paths: AVIRIS_PATH (default <project>/../../2_data/AVIRIS5_Golconda/AVIRIS5_GeoFrame_mosaic.tif).
## Needs terra (>= 1.7) and, for the figures, ggplot2 is NOT needed (base graphics).
## Run from the project root:  source("R/0_data/04_inspect_aviris.R")

source("R/0_data/00_setup.R")
source("functions/build_grid.R")
if (!requireNamespace("terra", quietly = TRUE)) stop("Package 'terra' is required. install.packages('terra')")
suppressPackageStartupMessages(library(terra))

if (!exists("AVIRIS_PATH"))
  AVIRIS_PATH <- normalizePath(file.path(PROJECT_ROOT, "..", "..", "2_data", "AVIRIS5_Golconda",
                                         "AVIRIS5_GeoFrame_mosaic.tif"), mustWork = FALSE)
if (!file.exists(AVIRIS_PATH)) stop("AVIRIS mosaic not found: ", AVIRIS_PATH,
                                     "\n(OneDrive: make the folder available offline first)")
if (!exists("AVIRIS_N_SAMPLE")) AVIRIS_N_SAMPLE <- 20000L     # pixels for the per-band statistics
OUTD <- file.path(PROC_DIR, "aviris"); dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
cat("AVIRIS :", AVIRIS_PATH, sprintf("(%.2f GB)\n", file.size(AVIRIS_PATH) / 1e9))

## ---- 1. header / metadata ------------------------------------------------------------------------
r <- terra::rast(AVIRIS_PATH)
desc <- terra::describe(AVIRIS_PATH)                 # gdalinfo output (CRS, extent, per-band NoData etc.)
meta <- tryCatch(terra::describe(AVIRIS_PATH, meta = TRUE), error = function(e) character(0))
hdr <- c(
  sprintf("file        : %s", AVIRIS_PATH),
  sprintf("bands       : %d", terra::nlyr(r)),
  sprintf("size        : %d cols x %d rows = %.2f M pixels", ncol(r), nrow(r), ncell(r) / 1e6),
  sprintf("resolution  : %s", paste(signif(terra::res(r), 6), collapse = " x ")),
  sprintf("extent      : %s", paste(sprintf("%.6f", as.vector(terra::ext(r))), collapse = ", ")),
  sprintf("crs         : %s", terra::crs(r, describe = TRUE)$name),
  sprintf("epsg        : %s", terra::crs(r, describe = TRUE)$code),
  sprintf("datatype    : %s", paste(unique(terra::datatype(r, bylyr = TRUE)), collapse = ", ")),
  sprintf("NoData      : %s", paste(unique(terra::NAflag(r)), collapse = ", ")),
  sprintf("band names  : %s ... %s", paste(head(names(r), 3), collapse = " | "), paste(tail(names(r), 2), collapse = " | ")))
writeLines(c(hdr, "", "---- gdalinfo ----", desc, "", "---- metadata ----", meta), file.path(OUTD, "summary.txt"))
cat(paste(hdr, collapse = "\n"), "\n")

## wavelengths: from the band names ("B123 (1234.5 nm)", "wavelength_1234", ...) or the metadata
## a number followed by "nm" wins; else a decimal number; else the last 3-4 digit number in 350..2600
wl_from <- function(x) vapply(x, function(s) {
  m <- regmatches(s, gregexpr("[0-9]{3,4}(\\.[0-9]+)?(?=\\s*nm)", s, perl = TRUE))[[1]]
  if (!length(m)) m <- regmatches(s, gregexpr("[0-9]{3,4}\\.[0-9]+", s))[[1]]
  if (!length(m)) { m <- regmatches(s, gregexpr("[0-9]{3,4}", s))[[1]]
                    m <- m[as.numeric(m) >= 350 & as.numeric(m) <= 2600] }
  if (length(m)) as.numeric(tail(m, 1)) else NA_real_ }, numeric(1), USE.NAMES = FALSE)
wl <- suppressWarnings(wl_from(names(r)))
if (all(is.na(wl)) && length(meta)) {
  mw <- grep("wavelength", meta, ignore.case = TRUE, value = TRUE)
  if (length(mw) == terra::nlyr(r)) wl <- wl_from(sub(".*=", "", mw))
}
if (all(is.na(wl))) {
  ## AVIRIS-5 nominal grid: 380-2500 nm at 5 nm (only a fallback -- check summary.txt / the processing notes)
  wl <- seq(380, by = 5, length.out = terra::nlyr(r))
  cat("!! no wavelengths found in band names / metadata -> nominal 380 + 5 nm * (band - 1) assumed\n")
} else if (max(wl, na.rm = TRUE) < 10) wl <- wl * 1000              # micrometres -> nm
cat(sprintf("wavelengths : %.0f .. %.0f nm, median step %.1f nm\n", min(wl, na.rm = TRUE), max(wl, na.rm = TRUE),
            median(diff(wl), na.rm = TRUE)))

## ---- 2. per-band statistics on a pixel sample ------------------------------------------------------
set.seed(SEED)
## "regular" = one strided GDAL read of all bands (fast); "random" would read 20,000 separate blocks x 425 bands
smp <- terra::spatSample(r, size = AVIRIS_N_SAMPLE, method = "regular", as.df = TRUE, warn = FALSE)
valid_px <- rowSums(is.na(smp)) < ncol(smp)              # pixel has at least one non-NA band
cat(sprintf("pixel sample: %d drawn, %.1f %% have data (rest = NoData / outside the mosaic)\n",
            nrow(smp), 100 * mean(valid_px)))
smp <- smp[valid_px, , drop = FALSE]
q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
bs <- data.frame(band = seq_len(ncol(smp)), name = names(r), wavelength_nm = wl,
                 share_na = colMeans(is.na(smp)), share_zero = colMeans(smp == 0, na.rm = TRUE),
                 share_neg = colMeans(smp < 0, na.rm = TRUE),
                 min = apply(smp, 2, min, na.rm = TRUE), q05 = apply(smp, 2, q, .05), median = apply(smp, 2, q, .5),
                 q95 = apply(smp, 2, q, .95), max = apply(smp, 2, max, na.rm = TRUE),
                 sd = apply(smp, 2, sd, na.rm = TRUE), stringsAsFactors = FALSE)
## candidate bad bands: atmospheric water-vapour windows, detector edges, constant or mostly-NA bands
in_wv  <- (bs$wavelength_nm > 1340 & bs$wavelength_nm < 1460) | (bs$wavelength_nm > 1790 & bs$wavelength_nm < 1960)
edge   <- bs$wavelength_nm < 400 | bs$wavelength_nm > 2450
flat   <- is.na(bs$sd) | bs$sd == 0 | bs$share_na > 0.5
noisy  <- bs$sd > 3 * median(bs$sd[!in_wv & !edge], na.rm = TRUE)      # water-vapour residuals are very noisy
noisy[is.na(noisy)] <- FALSE
bs$bad <- in_wv | edge | flat | noisy
bs$why <- ifelse(in_wv, "water vapour", ifelse(edge, "edge", ifelse(flat, "constant/NA", ifelse(noisy, "noisy", ""))))
write.csv(bs, file.path(OUTD, "band_summary.csv"), row.names = FALSE)
cat(sprintf("bands flagged bad: %d of %d (%s)\n", sum(bs$bad), nrow(bs),
            paste(sprintf("%s: %d", names(table(bs$why[bs$bad])), table(bs$why[bs$bad])), collapse = ", ")))
cat(sprintf("value range of the good bands: %.4f .. %.4f (median of medians %.4f) -> %s\n",
            min(bs$q05[!bs$bad]), max(bs$q95[!bs$bad]), median(bs$median[!bs$bad]),
            if (max(bs$q95[!bs$bad]) <= 1.5) "looks like reflectance 0..1" else
            if (max(bs$q95[!bs$bad]) <= 15000) "looks like scaled reflectance (x 10000?) or radiance" else "check units"))

## ---- 3. coverage of the localities and the grid -------------------------------------------------
locs <- utils::read.csv(file.path(PROC_DIR, "localities.csv"))
pv   <- terra::project(terra::vect(locs[, c("X", "Y")], geom = c("X", "Y"), crs = "EPSG:26911"), terra::crs(r))
ref  <- r[[which(!bs$bad)[which.min(abs(bs$wavelength_nm[!bs$bad] - 1650))]]]     # one clean SWIR band
inside <- terra::is.related(pv, terra::as.polygons(terra::ext(r), crs = terra::crs(r)), "intersects")
v_pt   <- terra::extract(ref, pv, ID = FALSE)[, 1]
buf25  <- terra::extract(ref, terra::buffer(pv, 25), fun = function(x) sum(!is.na(x)), ID = FALSE)[, 1]
## distance to the nearest NoData / outside pixel (on a ~30 m mask, so it is cheap)
res_m  <- if (terra::is.lonlat(r)) mean(terra::res(r)) * 111320 * mean(c(cos(mean(as.vector(terra::ext(r))[3:4]) * pi / 180), 1)) else mean(terra::res(r))
cat(sprintf("pixel size  : ~%.1f m\n", res_m))
msk    <- terra::aggregate(is.na(ref), fact = max(1L, round(30 / res_m)), fun = "max", na.rm = TRUE)
dist_nd <- tryCatch({
  d <- terra::distance(terra::classify(msk, cbind(0, NA)))      # distance of every data cell to the nearest NoData cell
  terra::extract(d, pv, ID = FALSE)[, 1] }, error = function(e) rep(NA_real_, nrow(locs)))
cov <- data.frame(CLUSTER_ID = locs$CLUSTER_ID, inside_extent = inside, nodata_at_point = is.na(v_pt),
                  n_valid_px_25m = buf25, dist_to_nodata_m = round(dist_nd))
write.csv(cov, file.path(OUTD, "locality_coverage.csv"), row.names = FALSE)
cat(sprintf("localities: %d | inside extent %d | NoData at the point %d | < 25 m from a NoData pixel %d\n",
            nrow(cov), sum(cov$inside_extent), sum(cov$nodata_at_point), sum(cov$dist_to_nodata_m < 25, na.rm = TRUE)))

g  <- build_grid(GRID_M)
gv <- terra::project(terra::vect(g[, c("X", "Y")], geom = c("X", "Y"), crs = "EPSG:26911"), terra::crs(r))
g$has_data <- !is.na(terra::extract(ref, gv, ID = FALSE)[, 1])
write.csv(g[, c("X", "Y", "has_data")], file.path(OUTD, "grid_coverage.csv"), row.names = FALSE)
cat(sprintf("grid (%d m): %d cells, %d with data (%.1f %%)\n", GRID_M, nrow(g), sum(g$has_data), 100 * mean(g$has_data)))

## ---- 4. quicklook: true colour + NoData mask, localities overlaid -------------------------------
pick <- function(nm) which.min(abs(bs$wavelength_nm - nm))
fact <- max(1L, floor(ncol(r) / 700))
rgb  <- terra::aggregate(r[[c(pick(640), pick(550), pick(460))]], fact = fact, fun = "mean", na.rm = TRUE)
png(file.path(OUTD, "quicklook_rgb.png"), width = 1600, height = 1000, res = 130)
par(mfrow = c(1, 2), mar = c(2, 2, 3, 1))
terra::plotRGB(rgb, r = 1, g = 2, b = 3, stretch = "lin", main = sprintf("AVIRIS-5 mosaic, ~%.0f/%.0f/%.0f nm (aggregated x%d)",
               bs$wavelength_nm[pick(640)], bs$wavelength_nm[pick(550)], bs$wavelength_nm[pick(460)], fact), axes = TRUE)
terra::points(pv, pch = 20, cex = .4, col = "yellow")
terra::plot(msk, main = "NoData / outside the mosaic (1 = no data)", col = c("grey90", "firebrick"), legend = FALSE)
terra::points(pv, pch = 20, cex = .4, col = "black")
dev.off()

## ---- 5. example spectra at 12 random localities -------------------------------------------------
set.seed(SEED)
ex  <- sample(which(!cov$nodata_at_point), min(12L, sum(!cov$nodata_at_point)))
spc <- terra::extract(r, pv[ex], ID = FALSE)
png(file.path(OUTD, "spectra_examples.png"), width = 1400, height = 800, res = 130)
par(mar = c(4, 4, 3, 1))
matplot(wl, t(as.matrix(spc)), type = "l", lty = 1, lwd = 1, col = hcl.colors(length(ex), "Dark 3"),
        xlab = "wavelength (nm)", ylab = "value (reflectance?)", main = sprintf("AVIRIS-5 spectra at %d localities (grey = flagged bands)", length(ex)))
bad_runs <- rle(bs$bad); ends <- cumsum(bad_runs$lengths); starts <- ends - bad_runs$lengths + 1
for (i in which(bad_runs$values)) rect(wl[starts[i]], par("usr")[3], wl[ends[i]], par("usr")[4], col = adjustcolor("grey50", .25), border = NA)
abline(v = c(900, 2200, 2335), lty = 3, col = "grey40")              # ferric Fe, Al-OH (sericite/kaolinite), carbonate / Mg-OH
dev.off()
cat("\nWrote", OUTD, ": summary.txt, band_summary.csv, locality_coverage.csv, grid_coverage.csv, quicklook_rgb.png, spectra_examples.png\n")
