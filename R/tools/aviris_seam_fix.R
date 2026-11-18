## aviris_seam_fix.R -- seam-corrected AVIRIS covariates (method and settings: functions/aviris_seam.R).
## Run from the project root:   Rscript R/tools/aviris_seam_fix.R
## Needs terra and the cached feature raster of 03 (data/processed/aviris/aviris_features_10m.tif); NOT the mosaic,
## gpboost or 00_setup.R. About one minute.
##
## Writes (the existing covariates_aviris_at_*.csv and the feature raster are not changed):
##   data/processed/aviris/aviris_features_10m_seamfix.tif        corrected feature raster (cached)
##   data/processed/aviris/aviris_seam_{trace,layers,profiles}.csv seam per row, step per layer, cross-track profiles
##   data/processed/aviris/aviris_seam_tables.csv                  step across the seam in the tables, before / after
##   data/processed/aviris/fig_aviris_seam.png                     maps and column medians, before / after
##   data/processed/covariates_aviris_seamfix_at_localities.csv    the tables of 03 with the AFFECTED columns
##   data/processed/covariates_aviris_seamfix_at_grid.csv          re-extracted from the corrected raster (same
##                                                                 supports: 25 m buffer mean / 100 m cell mean)
## The models do not read the seamfix tables yet: that needs a switch in 00_setup.R / covariates.R / 03.

suppressPackageStartupMessages(library(terra))
if (!exists("PROC_DIR")) PROC_DIR <- file.path(getwd(), "data", "processed")
source("functions/spectral_aviris.R")     # aviris_at_points(), aviris_at_grid(), AV_BUFFER_M
source("functions/aviris_seam.R")

f_feat <- file.path(PROC_DIR, "aviris", "aviris_features_10m.tif")
f_loc  <- file.path(PROC_DIR, "covariates_aviris_at_localities.csv")
f_grd  <- file.path(PROC_DIR, "covariates_aviris_at_grid.csv")
for (f in c(f_feat, f_loc, f_grd, file.path(PROC_DIR, "localities.csv")))
  if (!file.exists(f)) stop("Missing ", f, " -- run R/0_data/03_extract_covariates.R with SPECTRAL_SOURCE = \"aviris\" first")

feat <- terra::rast(f_feat)
fx   <- aviris_seam_fix(feat)
tab  <- utils::read.csv(file.path(PROC_DIR, "aviris", "aviris_seam_layers.csv"))
aff  <- tab$layer[tab$affected]
if (!length(aff)) stop("No affected layer -> nothing to correct")

## ---- tables: the affected columns from the corrected raster, everything else as extracted by 03 ---------
loc  <- utils::read.csv(f_loc, check.names = FALSE); grd <- utils::read.csv(f_grd, check.names = FALSE)
LOCS <- utils::read.csv(file.path(PROC_DIR, "localities.csv"))
LOCS <- LOCS[match(loc$CLUSTER_ID, LOCS$CLUSTER_ID), ]
stopifnot("localities.csv does not cover the covariate table" = !anyNA(LOCS$CLUSTER_ID))
spacing <- min(diff(sort(unique(grd$X))))
## check of the extraction path: the same call on the UNCORRECTED raster must give the table of 03
chk_loc <- aviris_at_points(feat[[aff]], LOCS$X, LOCS$Y); chk_grd <- aviris_at_grid(feat[[aff]], grd[, c("X", "Y")], spacing)
dev <- vapply(aff, function(k) max(abs(chk_loc[[k]] - loc[[k]]), abs(chk_grd[[k]] - grd[[k]]), na.rm = TRUE) / tab$sd[tab$layer == k], 0)
cat("Extraction check (uncorrected raster vs the tables of 03), max |difference| in SD:\n"); print(signif(dev, 2))
if (any(dev > 1e-4)) warning("The re-extraction does not reproduce the tables of 03 (other terra version or settings?) -- ",
                             "re-run 03 on this machine before using the seamfix tables")
new_loc <- aviris_at_points(fx[[aff]], LOCS$X, LOCS$Y); new_grd <- aviris_at_grid(fx[[aff]], grd[, c("X", "Y")], spacing)
loc_fx <- loc; grd_fx <- grd
for (k in aff) { loc_fx[[k]] <- new_loc[[k]]; grd_fx[[k]] <- new_grd[[k]] }
utils::write.csv(loc_fx, file.path(PROC_DIR, "covariates_aviris_seamfix_at_localities.csv"), row.names = FALSE)
utils::write.csv(grd_fx, file.path(PROC_DIR, "covariates_aviris_seamfix_at_grid.csv"), row.names = FALSE)

## ---- step across the seam in the grid table: neighbouring cells west / east of the seam, in SDs over the grid ----
tr <- utils::read.csv(file.path(PROC_DIR, "aviris", "aviris_seam_trace.csv"))
xs <- sort(unique(grd$X)); xw <- max(xs[xs < stats::median(tr$x)]); xe <- min(xs[xs > stats::median(tr$x)])
grid_step <- function(g, k) { w <- g[g$X == xw, c("Y", k)]; e <- g[g$X == xe, c("Y", k)]
  d <- e[[k]][match(w$Y, e$Y)] - w[[k]]
  c(step_sd = stats::median(d, na.rm = TRUE) / stats::sd(g[[k]], na.rm = TRUE), same_sign = mean(sign(d) == sign(stats::median(d, na.rm = TRUE)), na.rm = TRUE)) }
cols <- intersect(tab$layer, names(grd))
gs <- data.frame(layer = cols, affected = cols %in% aff,
                 t(vapply(cols, function(k) c(before = grid_step(grd, k), after = grid_step(grd_fx, k)), numeric(4))),
                 cor_grid = vapply(cols, function(k) stats::cor(grd[[k]], grd_fx[[k]], use = "complete.obs"), 0),
                 cor_localities = vapply(cols, function(k) stats::cor(loc[[k]], loc_fx[[k]], use = "complete.obs"), 0),
                 row.names = NULL)
utils::write.csv(gs, file.path(PROC_DIR, "aviris", "aviris_seam_tables.csv"), row.names = FALSE)
cat(sprintf("\nGrid cells at X = %.0f vs %.0f m (west / east of the seam): median step in SD, share of rows with that sign\n", xw, xe))
print(data.frame(gs[, 1:2], round(gs[, -(1:2)], 3))[gs$affected | abs(gs$before.step_sd) > 0.15, ], row.names = FALSE)

## ---- figure: maps (2-98 % stretch of the uncorrected layer) and column medians, before / after ------------
f_png <- file.path(PROC_DIR, "aviris", "fig_aviris_seam.png")
tryCatch({
grDevices::png(f_png, width = 420 * length(aff), height = 1500, res = 120)
graphics::par(mfrow = c(3, length(aff)), mar = c(3, 3, 2.5, 1), mgp = c(1.8, 0.6, 0))
pal <- grDevices::hcl.colors(64, "Blue-Red 3")
zl  <- lapply(aff, function(k) as.numeric(terra::global(feat[[k]], stats::quantile, probs = c(0.02, 0.98), na.rm = TRUE)))
names(zl) <- aff
for (v in 1:2) for (k in aff) {
  r <- terra::aggregate(if (v == 1) feat[[k]] else fx[[k]], 3, na.rm = TRUE)
  terra::plot(terra::clamp(r, zl[[k]][1], zl[[k]][2]), col = pal, range = zl[[k]], legend = FALSE, axes = FALSE, mar = NA,
              main = paste(k, if (v == 1) "before" else "after"))
}
for (k in aff) {
  a <- terra::as.matrix(feat[[k]], wide = TRUE); b <- terra::as.matrix(fx[[k]], wide = TRUE); a[!is.finite(a)] <- NA
  x <- terra::xFromCol(feat, seq_len(ncol(a))) / 1000; s <- tab$sd[tab$layer == k]; m <- stats::median(a, na.rm = TRUE)
  cm <- function(z) { v <- apply(z, 2, stats::median, na.rm = TRUE); v[colSums(is.finite(z)) < 300] <- NA; (v - m) / s }
  graphics::plot(x, cm(a), type = "l", col = "grey45", ylim = c(-2, 2), xlab = "Easting (km)", ylab = "column median (SD)", main = k)
  graphics::lines(x, cm(b), col = "#B2182B"); graphics::abline(v = stats::median(tr$x) / 1000, lty = 3)
  graphics::legend("bottomleft", c("before", "after"), col = c("grey45", "#B2182B"), lwd = 1, bty = "n", cex = 0.8)
}
invisible(grDevices::dev.off())
}, error = function(e) { try(grDevices::dev.off(), silent = TRUE)
  message("could NOT draw fig_aviris_seam.png (", conditionMessage(e), ") -- the tables are written") })
cat("\nWrote covariates_aviris_seamfix_at_{localities,grid}.csv in data/processed/ and", f_png, "\n")
