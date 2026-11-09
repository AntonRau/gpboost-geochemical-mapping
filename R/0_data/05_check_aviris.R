## 05_check_aviris.R -- does the AVIRIS covariate set measure what it claims? Checks of the extraction, the shape
## PCA and the mineral indices, no modelling. Needs 03 (SPECTRAL_SOURCE = "aviris") to have run; reads the cached fit,
## the feature raster, both covariate tables (AVIRIS + Sentinel) and the held-out interpretation shapefiles.
## The shapefiles are used ONLY to see whether an index behaves like the mineral it is named after (carbonate depth
## high on limestone units, Al-OH / ferric depth high in mapped alteration) -- a check of the data, not a model choice.
##
## Outputs (output[_nu..]_aviris/<TARGET>/results/0_data/, figures/0_data/):
##   aviris_check_cross_sensor.csv   Sentinel index vs analogous AVIRIS index at the localities (Pearson, Spearman):
##                                   NDVI and the iron-oxide ratio must agree (~0.8); the SWIR pairs are different quantities
##   aviris_check_units.csv          median of every AVIRIS index and PC per geologic map unit (100 m cells)
##   aviris_check_alteration.csv     medians inside alteration polygons / near alteration points / near mining features
##                                   vs background, with Wilcoxon p-values
##   aviris_check_pca.csv            explained variance + the wavelength of the largest |loading| of every PC
##   fig_aviris_loadings.png         loading spectra of PC1-6 with the diagnostic wavelengths
##   fig_aviris_continuum.png        SWIR spectra with the two-point continua of the band depths at example localities
##   fig_aviris_pc_maps.png          shape PCs 1/2/3 as RGB + PC1, PC2, PC3 maps (layout of the partners' example)
##   fig_aviris_index_maps.png       the 8 index maps
##   fig_aviris_units.png            carbonate and Al-OH depth by map unit (boxplots) and vs alteration / background
## Run: FIX_NU <- 0.5; SPECTRAL_SOURCE <- "aviris"; source("R/0_data/05_check_aviris.R")

if (!exists("SPECTRAL_SOURCE") || SPECTRAL_SOURCE != "aviris") SPECTRAL_SOURCE <- "aviris"
source("R/0_data/02_load_data.R")
source("functions/build_grid.R")
source("functions/covariates.R")
source("functions/spectral_aviris.R")
suppressPackageStartupMessages({ library(terra); library(sf) })

fit  <- aviris_fit()                                      # cached (re-fits only if stale)
feat <- aviris_features(fit)                              # cached feature raster at 10.7 m
r    <- terra::rast(aviris_path())
av   <- utils::read.csv(.cov_loc_path(), check.names = FALSE)
grd  <- utils::read.csv(.cov_grid_path(), check.names = FALSE)
locs <- utils::read.csv(file.path(PROC_DIR, "localities.csv"))
sen_f <- file.path(PROC_DIR, "covariates_at_localities.csv")
sen  <- if (file.exists(sen_f)) utils::read.csv(sen_f, check.names = FALSE) else NULL
IDX  <- COV_AVIRIS_IDX; PCS <- COV_AVIRIS_PC
DEPTHS <- names(AV_DEPTH_DEF)
cat(sprintf("fit: %d good bands, %d PCs (%.1f %% of the shape variance), wavelengths from %s\n",
            sum(fit$good), fit$n_pc, 100 * sum(fit$ev[seq_len(fit$n_pc)]), fit$wl_source))

## ---- 1. cross-sensor check at the localities --------------------------------------------------------
if (!is.null(sen)) {
  m <- merge(sen, av, by = "CLUSTER_ID", suffixes = c("", ".av"))
  pairs <- rbind(
    c("s2_12", "av_ndvi",         "same quantity"),   c("s2_01", "av_ferric_ratio", "same quantity (red/blue ratio)"),
    c("s2_02", "av_ferric_ratio", "related (VIS ratio)"), c("s2_02", "av_fe3_900", "different (VIS ratio vs 0.9 um band)"),
    c("s2_05", "av_fe3_900",      "different"),       c("s2_06", "av_aloh_2200",    "related (SWIR1/SWIR2 vs 2.2 um band)"),
    c("s2_06", "av_kaol_2165",    "related"),         c("s2_10", "av_aloh_2200",    "related"),
    c("s2_08", "av_carb_2335",    "related"),         c("s2_09", "av_mgoh_2250",    "related"),
    c("s2_11", "av_carb_2335",    "related"),         c("s2_07", "av_fe3_900",      "related (gossan)"),
    c("s2_04", "av_albedo",       "different"))
  cs <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    x <- m[[pairs[i, 1]]]; y <- m[[pairs[i, 2]]]; ok <- is.finite(x) & is.finite(y)
    data.frame(sentinel = pairs[i, 1], sentinel_desc = cov_desc(pairs[i, 1]), aviris = pairs[i, 2], relation = pairs[i, 3],
               n = sum(ok), pearson = round(cor(x[ok], y[ok]), 3), spearman = round(cor(x[ok], y[ok], method = "spearman"), 3)) }))
  terr_same <- all(vapply(COV_TERRAIN, function(c) isTRUE(all.equal(m[[c]], m[[paste0(c, ".av")]])), TRUE))
  cat("\n== Sentinel vs AVIRIS at", nrow(m), "localities (terrain identical in both tables:", terr_same, ") ==\n")
  print(cs[, c("sentinel_desc", "aviris", "relation", "pearson", "spearman")], row.names = FALSE)
  write.csv(cs, out_file("aviris_check_cross_sensor.csv"), row.names = FALSE)
}

## ---- 1b. dry vegetation: CAI distribution and its relation to the other indices --------------------
if ("av_cai" %in% names(av)) {
  ok <- stats::complete.cases(av[, c("av_cai", "av_ndvi", "av_aloh_2200", "av_albedo")])
  cat(sprintf("\n== CAI (dry vegetation) at the localities: quantiles 5/25/50/75/95 %% = %s | share > 0: %.2f\n",
              paste(sprintf("%.4f", quantile(av$av_cai, c(.05, .25, .5, .75, .95), na.rm = TRUE)), collapse = " "), mean(av$av_cai > 0, na.rm = TRUE)))
  cat(sprintf("   cor(CAI, NDVI) = %.2f | cor(CAI, Al-OH depth) = %.2f | cor(CAI, albedo) = %.2f | CAI at locality 947 (dry-vegetation example) = %s\n",
              cor(av$av_cai[ok], av$av_ndvi[ok]), cor(av$av_cai[ok], av$av_aloh_2200[ok]), cor(av$av_cai[ok], av$av_albedo[ok]),
              if (947 %in% av$CLUSTER_ID) sprintf("%.4f", av$av_cai[av$CLUSTER_ID == 947]) else "n/a"))
}

## ---- 2. PCA summary -----------------------------------------------------------------------------
wl_good <- fit$wl[fit$good]
pca_df <- data.frame(pc = seq_len(fit$n_pc), prop_var = round(fit$ev[seq_len(fit$n_pc)], 4),
                     cum_var = round(cumsum(fit$ev)[seq_len(fit$n_pc)], 4),
                     peak_nm = vapply(seq_len(fit$n_pc), function(k) wl_good[which.max(abs(fit$rotation[, k]))], 0),
                     slope_corr = vapply(seq_len(fit$n_pc), function(k) round(cor(wl_good, fit$rotation[, k]), 2), 0))
ok <- stats::complete.cases(av[, c(PCS, DEPTHS)])
for (d in DEPTHS) pca_df[[paste0("cor_", d)]] <- vapply(seq_len(fit$n_pc), function(k) round(cor(av[ok, PCS[k]], av[ok, d]), 2), 0)
cat("\n== shape PCs: variance, where the loading peaks, correlation with the band depths at the localities ==\n")
print(pca_df, row.names = FALSE)
write.csv(pca_df, out_file("aviris_check_pca.csv"), row.names = FALSE)

## ---- 3. geology: indices by map unit and at alteration / mining features ---------------------------------
SHP_DIR <- if (nzchar(Sys.getenv("GEO_SHP_DIR"))) Sys.getenv("GEO_SHP_DIR") else {
  base <- normalizePath(file.path(PROJECT_ROOT, "..", "..", "2_data"), mustWork = FALSE)
  hit  <- if (dir.exists(base)) list.dirs(base, recursive = TRUE) else character(0)
  hit  <- hit[grepl("interpretation shapefiles$", hit)]; if (length(hit)) hit[1] else "" }
units <- alt <- NULL
if (nzchar(SHP_DIR) && dir.exists(SHP_DIR)) {
  rd <- function(n) { p <- file.path(SHP_DIR, paste0(n, ".shp")); if (file.exists(p)) sf::st_transform(sf::st_zm(sf::st_read(p, quiet = TRUE), drop = TRUE), 26911) else NULL }
  gp <- rd("GeoPolys"); ov <- rd("OverlayPolys"); ap <- rd("AlterationPoints"); mn <- rd("Mining")
  pts <- sf::st_as_sf(grd, coords = c("X", "Y"), crs = 26911, remove = FALSE)
  if (!is.null(gp)) {
    j <- sf::st_join(pts, gp[, "Symbol"], join = sf::st_intersects, left = TRUE)
    j <- j[!duplicated(paste(j$X, j$Y)), ]
    v <- sf::st_drop_geometry(j)
    units <- aggregate(v[, c(IDX, PCS)], by = list(unit = v$Symbol), FUN = median, na.rm = TRUE)
    units$n_cells <- as.vector(table(v$Symbol)[units$unit])
    units <- units[order(-units$av_carb_2335), c("unit", "n_cells", IDX, PCS)]
    units[, c(IDX, PCS)] <- round(units[, c(IDX, PCS)], 4)
    cat("\n== median index per geologic map unit (100 m cells), sorted by carbonate depth ==\n")
    print(units[units$n_cells >= 15, c("unit", "n_cells", DEPTHS, "av_albedo")], row.names = FALSE)
    write.csv(units, out_file("aviris_check_units.csv"), row.names = FALSE)
  }
  in_ov <- if (!is.null(ov)) lengths(sf::st_intersects(pts, ov)) > 0 else rep(FALSE, nrow(pts))
  d_ap  <- if (!is.null(ap)) as.numeric(apply(sf::st_distance(pts, ap), 1, min)) else rep(Inf, nrow(pts))
  d_mn  <- if (!is.null(mn)) as.numeric(apply(sf::st_distance(pts, mn), 1, min)) else rep(Inf, nrow(pts))
  bg <- !in_ov & d_ap > 300 & d_mn > 300
  groups <- list("inside alteration polygons" = in_ov, "<= 150 m of an alteration point" = d_ap <= 150,
                 "<= 150 m of a mining feature" = d_mn <= 150, "background (> 300 m from all)" = bg)
  alt <- do.call(rbind, lapply(names(groups), function(gn) { sel <- groups[[gn]]
    data.frame(group = gn, n_cells = sum(sel), t(round(apply(grd[sel, IDX], 2, median, na.rm = TRUE), 4))) }))
  pv <- vapply(IDX, function(c) wilcox.test(grd[[c]][in_ov], grd[[c]][bg])$p.value, 0)
  alt <- rbind(alt, data.frame(group = "p (alteration polygons vs background, Wilcoxon)", n_cells = NA, t(signif(pv, 2))))
  cat("\n== median index: mapped alteration / mining vs background (100 m cells) ==\n")
  print(alt[, c("group", "n_cells", DEPTHS, "av_ferric_ratio", "av_albedo")], row.names = FALSE)
  write.csv(alt, out_file("aviris_check_alteration.csv"), row.names = FALSE)
} else cat("\ninterpretation shapefiles not found (set GEO_SHP_DIR) -> geology check skipped\n")

## ---- 4. figures -------------------------------------------------------------------------------------
## 4a loading spectra
png(fig_file("fig_aviris_loadings.png"), width = 1600, height = 1100, res = 140)
par(mfrow = c(3, 2), mar = c(3.5, 3.5, 2, 1), mgp = c(2.2, .7, 0))
for (k in 1:min(6, fit$n_pc)) {
  plot(wl_good, fit$rotation[, k], type = "l", lwd = 1.3, xlab = "wavelength (nm)", ylab = "loading",
       main = sprintf("spectral-shape PC %d  (%.1f %% of variance)", k, 100 * fit$ev[k]))
  abline(h = 0, col = "grey60"); abline(v = c(900, 2165, 2205, 2255, 2335), lty = 3, col = "firebrick")
  for (w in seq_len(nrow(AV_WV_WINDOWS))) rect(AV_WV_WINDOWS[w, 1], par("usr")[3], AV_WV_WINDOWS[w, 2], par("usr")[4], col = adjustcolor("grey50", .2), border = NA)
}
dev.off()

## 4b continuum removal at example localities: the 3 deepest Al-OH, 3 deepest carbonate, 2 shallowest of each
pick <- function(col, n, decreasing) { o <- order(av[[col]], decreasing = decreasing, na.last = NA); av$CLUSTER_ID[o[seq_len(n)]] }
ex <- unique(c(pick("av_aloh_2200", 3, TRUE), pick("av_carb_2335", 3, TRUE), pick("av_aloh_2200", 1, FALSE), pick("av_carb_2335", 1, FALSE)))
pv <- terra::vect(as.matrix(locs[match(ex, locs$CLUSTER_ID), c("X", "Y")]), type = "points", crs = AV_CRS)
spc <- as.matrix(terra::extract(r, terra::buffer(pv, AV_BUFFER_M), fun = mean, na.rm = TRUE, ID = FALSE)); spc[spc < -1] <- NA
sw  <- fit$wl >= 2000 & fit$wl <= 2450 & fit$good
png(fig_file("fig_aviris_continuum.png"), width = 1800, height = 1100, res = 140)
par(mfrow = c(2, 4), mar = c(3.5, 3.5, 2.5, 1), mgp = c(2.2, .7, 0))
for (i in seq_along(ex)) {
  y <- spc[i, ]; plot(fit$wl[sw], y[sw], type = "l", lwd = 1.4, xlab = "wavelength (nm)", ylab = "reflectance",
       main = sprintf("locality %d: Al-OH %.3f, carb %.3f", ex[i], av$av_aloh_2200[av$CLUSTER_ID == ex[i]], av$av_carb_2335[av$CLUSTER_ID == ex[i]]), cex.main = .9)
  for (d in c("av_kaol_2165", "av_aloh_2200", "av_mgoh_2250", "av_carb_2335")) { def <- AV_DEPTH_DEF[[d]]
    bm <- function(nm) mean(y[.bw_idx(fit$wl, nm, good = fit$good)], na.rm = TRUE)
    segments(def[2], bm(def[2]), def[3], bm(def[3]), col = "firebrick", lwd = 1.2)
    points(c(def[2], def[3]), c(bm(def[2]), bm(def[3])), pch = 19, col = "firebrick", cex = .6)
    points(def[1], bm(def[1]), pch = 1, col = "navy", cex = .9) }
}
dev.off()

## 4c PC maps in the layout of the partners' example (RGB of PC1-3 with 2-98 % stretch, then PC1, PC2, PC3)
st <- function(x) { q <- terra::global(x, fun = quantile, probs = c(.02, .98), na.rm = TRUE); terra::clamp((x - q[[1]]) / (q[[2]] - q[[1]]), 0, 1) }
png(fig_file("fig_aviris_pc_maps.png"), width = 2400, height = 900, res = 130)
par(mfrow = c(1, 4), mar = c(2.5, 2.5, 2.5, 4))
terra::plotRGB(c(st(feat[["av_pc_01"]]), st(feat[["av_pc_02"]]), st(feat[["av_pc_03"]])) * 255, main = "spectral-shape PCs 1 / 2 / 3 (RGB, 2-98 % stretch)", axes = TRUE)
for (k in 1:3) terra::plot(feat[[sprintf("av_pc_%02d", k)]], main = sprintf("spectral-shape PC %d", k), col = hcl.colors(64, "RdBu", rev = TRUE),
                           range = unlist(terra::global(feat[[sprintf("av_pc_%02d", k)]], fun = quantile, probs = c(.02, .98), na.rm = TRUE)))
dev.off()

## 4d index maps
png(fig_file("fig_aviris_index_maps.png"), width = 2400, height = 1900, res = 130)
par(mfrow = c(3, 3), mar = c(2.5, 2.5, 2.5, 4))
for (c in IDX) terra::plot(feat[[c]], main = cov_desc(c), col = hcl.colors(64, "viridis"),
                           range = unlist(terra::global(feat[[c]], fun = quantile, probs = c(.02, .98), na.rm = TRUE)))
dev.off()

## 4e depths by map unit and vs alteration
if (!is.null(units)) {
  big <- units$unit[units$n_cells >= 15]
  vv <- v[v$Symbol %in% big, ]; vv$Symbol <- factor(vv$Symbol, levels = units$unit[units$unit %in% big])
  png(fig_file("fig_aviris_units.png"), width = 2000, height = 1300, res = 140)
  par(mfrow = c(2, 2), mar = c(5, 4, 2.5, 1), mgp = c(2.5, .7, 0))
  boxplot(av_carb_2335 ~ Symbol, vv, las = 2, outline = FALSE, main = "carbonate / Mg-OH depth 2.335 um by map unit (100 m cells)", xlab = "", ylab = "depth", col = "grey90")
  boxplot(av_aloh_2200 ~ Symbol, vv, las = 2, outline = FALSE, main = "Al-OH depth 2.20 um by map unit", xlab = "", ylab = "depth", col = "grey90")
  gl <- factor(ifelse(in_ov, "alteration\npolygons", ifelse(d_ap <= 150, "near alteration\npoint", ifelse(d_mn <= 150, "near mining\nfeature", ifelse(bg, "background", NA)))),
               levels = c("background", "near mining\nfeature", "near alteration\npoint", "alteration\npolygons"))
  boxplot(grd$av_aloh_2200 ~ gl, outline = FALSE, main = "Al-OH depth: alteration vs background", xlab = "", ylab = "depth", col = "grey90")
  boxplot(grd$av_fe3_900 ~ gl, outline = FALSE, main = "ferric Fe depth 0.90 um: alteration vs background", xlab = "", ylab = "depth", col = "grey90")
  dev.off()
}
cat("\nWrote aviris_check_*.csv ->", dirname(out_file("aviris_check_pca.csv")), "\n      fig_aviris_*.png ->", dirname(fig_file("fig_aviris_loadings.png")), "\n")
