## aviris_seam.R -- the flight-line seam of the AVIRIS-5 mosaic: detection and correction on the feature raster.
##
## The mosaic joins two flight lines of 2025-08-08 (AV520250808t191101 scene 001 in the west, AV520250808t194226
## scene 014 in the east; 014 on top, "no blending, radiometric matching" -- AVIRIS5_GeoFrame_mosaic_processing.txt).
## Their boundary runs north-south near easting 461.6 km and wanders by about 10 pixels along the track. Across it
## the spectral SHAPE differs by 1-3 % (atmospheric residuals next to the water-vapour windows plus a smooth tilt).
## That is negligible for the first shape PCs and most band depths, but it dominates the weak components (PC 7, 8,
## 10 = 0.4 / 0.2 / 0.1 % of the shape variance) and shifts the 0.9 um ferric depth. Inside each line the same offset
## varies smoothly across the track, so a constant shift per line is not enough.
##
## aviris_seam_fix(feat) works on the 10.7 m feature raster of spectral_aviris.R (no mosaic needed -> runs on Euler):
##   1. step statistic  D_k(c): for layer k and the boundary east of column c, the median over the rows of
##                      (mean of the AV_SEAM_W pixels east) - (mean of the AV_SEAM_W pixels west)
##   2. seam column     the boundary with the largest |D| relative to the same layer's other columns
##   3. affected layers step at the seam > AV_SEAM_RATIO x the layer's largest step at any other column
##                      (override: AV_SEAM_LAYERS); every other layer is returned unchanged
##   4. trace           seam position in every row (matched filter over the affected layers, running median of
##                      AV_SEAM_SMOOTH rows) -> flight line of every pixel (1 = west, 2 = east)
##   5. cross-track     per affected layer and line: column medians within AV_SEAM_BLOCKS along-track blocks, each
##                      minus its block level; median over the blocks (= what is common to the whole line, local
##                      geology drops out); polynomial of degree AV_SEAM_DEG in the column -> subtracted. The
##                      2 x AV_SEAM_W columns next to the seam weigh AV_SEAM_EDGE_W times more, so that the fit is
##                      tight where the two lines are matched (the profiles are steepest at the swath edge)
##   6. level           the step that remains between the two sides of the traced seam is removed
##   7. buffer          pixels within AV_SEAM_BUF columns of the traced seam -> NA in the affected layers (mixed zone)
##   The mean of every corrected layer is kept, so only the cross-track pattern changes.
## Assumption of step 5: what both halves of a flight line share as a smooth function of the cross-track position is
## acquisition, not geology. A real smooth east-west trend that is coherent over the whole 14 km of a line is removed
## with it (in the affected layers only). The proper fix needs the two scenes separately (overlap -> per-band gains).
##
## Cached as data/processed/aviris/aviris_features_10m_seamfix.tif with aviris_seam_trace.csv (seam per row),
## aviris_seam_layers.csv (step before / after per layer) and aviris_seam_profiles.csv (cross-track profiles).
## Settings can be set before source(): AV_SEAM_W, AV_SEAM_RATIO, AV_SEAM_DEG, AV_SEAM_BLOCKS, AV_SEAM_EDGE_W,
## AV_SEAM_BUF, AV_SEAM_SMOOTH, AV_SEAM_SEARCH, AV_SEAM_LAYERS, AV_SEAM_REDO.

if (!exists("AV_SEAM_W"))      AV_SEAM_W      <- 12L    # pixels on each side for the step statistic (~130 m)
if (!exists("AV_SEAM_RATIO"))  AV_SEAM_RATIO  <- 1.5    # affected = step at the seam above this x the largest other step
if (!exists("AV_SEAM_DEG"))    AV_SEAM_DEG    <- 4L     # degree of the cross-track polynomial per flight line
if (!exists("AV_SEAM_BLOCKS")) AV_SEAM_BLOCKS <- 8L     # along-track blocks for the cross-track profile
if (!exists("AV_SEAM_EDGE_W")) AV_SEAM_EDGE_W <- 20     # weight factor of the columns next to the seam in the fit
if (!exists("AV_SEAM_BUF"))    AV_SEAM_BUF    <- 1L     # columns on each side of the traced seam set to NA
if (!exists("AV_SEAM_SMOOTH")) AV_SEAM_SMOOTH <- 41L    # running median (rows, odd) of the traced seam column
if (!exists("AV_SEAM_SEARCH")) AV_SEAM_SEARCH <- 20L    # the trace searches the seam column +- this many columns
if (!exists("AV_SEAM_LAYERS")) AV_SEAM_LAYERS <- NULL   # NULL = decide by AV_SEAM_RATIO; or a character vector
if (!exists("AV_SEAM_REDO"))   AV_SEAM_REDO   <- FALSE  # TRUE: ignore the cached corrected raster

## ---- helpers on matrices (rows = raster rows, north to south; columns = raster columns, west to east) -------
.av_rowcumsum <- function(a) {                              # H x (W + 1); column j + 1 = sum of columns 1..j
  out <- matrix(0, nrow(a), ncol(a) + 1L)
  for (j in seq_len(ncol(a))) out[, j + 1L] <- out[, j] + a[, j]
  out
}
.av_cums <- function(a) { ok <- is.finite(a); a[!ok] <- 0; list(s = .av_rowcumsum(a), n = .av_rowcumsum(ok * 1)) }
## row-wise (mean of the w columns east of boundary cc) - (mean of the w columns west of it), gap columns skipped
## on both sides; cc = one boundary for all rows or one per row; NA where a window has < 3/4 of its pixels
.av_row_step <- function(cu, cc, w, gap = 0L) {
  H <- nrow(cu$s); W <- ncol(cu$s) - 1L; i <- seq_len(H); cc <- rep_len(as.integer(cc), H)
  ok <- !is.na(cc) & cc - gap - w >= 0L & cc + gap + w <= W
  ix <- function(j) cbind(i[ok], j[ok] + 1L)
  nr <- cu$n[ix(cc + gap + w)] - cu$n[ix(cc + gap)]; nl <- cu$n[ix(cc - gap)] - cu$n[ix(cc - gap - w)]
  d  <- (cu$s[ix(cc + gap + w)] - cu$s[ix(cc + gap)]) / nr - (cu$s[ix(cc - gap)] - cu$s[ix(cc - gap - w)]) / nl
  d[nr < 0.75 * w | nl < 0.75 * w] <- NA
  out <- rep(NA_real_, H); out[ok] <- d
  out
}
## D(c) for every straight column boundary c (between columns c and c + 1); NA with fewer than min_rows rows
.av_step_profile <- function(cu, w, min_rows = 300L) {
  W <- ncol(cu$s) - 1L; out <- rep(NA_real_, W)
  for (cc in w:(W - w)) { d <- .av_row_step(cu, cc, w); if (sum(is.finite(d)) >= min_rows) out[cc] <- stats::median(d, na.rm = TRUE) }
  out
}
.av_fill_smooth <- function(v, k) {                         # NA -> interpolated, then running median of k rows
  i <- seq_along(v); ok <- is.finite(v)
  v <- stats::approx(i[ok], v[ok], xout = i, rule = 2)$y
  as.integer(round(stats::runmed(v, k, endrule = "median")))
}

## ---- 1-4: seam column, affected layers, trace ---------------------------------------------------------------
## M: named list of matrices (one per layer). Returns the layer table, the seam column per row and the line mask.
aviris_seam_detect <- function(M, w = AV_SEAM_W, ratio = AV_SEAM_RATIO, layers = AV_SEAM_LAYERS,
                               search = AV_SEAM_SEARCH, smooth = AV_SEAM_SMOOTH) {
  H <- nrow(M[[1]]); W <- ncol(M[[1]])
  sdv <- vapply(M, stats::sd, 0, na.rm = TRUE)
  CU  <- lapply(M, .av_cums)
  D   <- vapply(names(M), function(k) .av_step_profile(CU[[k]], w) / sdv[[k]], numeric(W))    # W x layers, in SDs
  ## seam column: the boundary whose step stands out most against the layer's other columns (robust z-score)
  Z  <- apply(D, 2, function(d) abs(d - stats::median(d, na.rm = TRUE)) / stats::mad(d, na.rm = TRUE))
  c0 <- which.max(apply(Z, 1, function(z) if (all(is.na(z))) NA else max(z, na.rm = TRUE)))
  near <- abs(seq_len(W) - c0) <= search; far <- abs(seq_len(W) - c0) > 2L * search
  tab <- do.call(rbind, lapply(names(M), function(k) { d <- D[, k]
    js <- which(near)[which.max(abs(d[near]))]; jo <- which(far)[which.max(abs(d[far]))]
    data.frame(layer = k, sd = sdv[[k]], step_sd = d[js], step_col = js, other_sd = d[jo], other_col = jo,
               ratio = abs(d[js]) / abs(d[jo]), stringsAsFactors = FALSE) }))
  tab$affected <- if (is.null(layers)) tab$ratio > ratio else tab$layer %in% layers
  if (!any(tab$affected)) return(list(table = tab, c0 = c0, seam = NULL, line = NULL, D = D))
  ## trace: per row the boundary (c0 +- search) that maximises the step summed over the affected layers, each
  ## weighted by its standardised step (matched filter); weak rows dropped, then running median along the track
  aff  <- tab$layer[tab$affected]; wt <- tab$step_sd[tab$affected] / tab$sd[tab$affected]
  cand <- max(w, c0 - search):min(W - w, c0 + search)
  Tm   <- vapply(cand, function(cc) {
    Reduce(`+`, Map(function(k, g) g * .av_row_step(CU[[k]], cc, w), aff, wt)) }, numeric(H))   # H x candidates
  best <- apply(Tm, 1, function(t) if (all(is.na(t))) NA_integer_ else cand[which.max(t)])
  peak <- apply(Tm, 1, function(t) if (all(is.na(t))) NA_real_ else max(t, na.rm = TRUE))
  best[!is.finite(peak) | peak < 0.5 * stats::median(peak, na.rm = TRUE)] <- NA
  seam <- .av_fill_smooth(best, smooth)                    # last column of the western line, per row
  line <- matrix(1L, H, W); line[col(line) > seam[row(line)]] <- 2L
  list(table = tab, c0 = c0, seam = seam, seam_raw = best, line = line, D = D)
}

## ---- 5: cross-track profile of one layer within one flight line ------------------------------------------------
.av_xtrack <- function(a, in_line, side, n_blocks = AV_SEAM_BLOCKS, deg = AV_SEAM_DEG, min_px = 50L,
                       edge_w = AV_SEAM_EDGE_W, edge_n = 2L * AV_SEAM_W) {   # side: 1 = seam at the east end, 2 = west end
  H <- nrow(a); W <- ncol(a); a[!in_line] <- NA
  blk <- cut(seq_len(H), n_blocks, labels = FALSE)
  d <- t(vapply(seq_len(n_blocks), function(b) {
    ab <- a[blk == b, , drop = FALSE]
    m  <- apply(ab, 2, stats::median, na.rm = TRUE); m[colSums(is.finite(ab)) < min_px] <- NA
    m - stats::median(m, na.rm = TRUE) }, numeric(W)))                                        # blocks x columns
  nb <- colSums(is.finite(d)); p <- apply(d, 2, stats::median, na.rm = TRUE); p[nb < ceiling(n_blocks / 2)] <- NA
  cols <- which(is.finite(p)); df <- data.frame(cc = cols, p = p[cols], wt = nb[cols])
  edge <- if (side == 1L) cols > max(cols) - edge_n else cols < min(cols) + edge_n
  df$wt[edge] <- df$wt[edge] * edge_w
  fit  <- stats::lm(p ~ stats::poly(cc, deg), data = df, weights = wt)
  out  <- abs(stats::residuals(fit)) > 3 * stats::mad(stats::residuals(fit)) & !edge   # one robust step: columns far off
  if (any(out) && sum(!out) > 10 * deg) fit <- stats::lm(p ~ stats::poly(cc, deg), data = df[!out, ], weights = wt)
  rng  <- range(which(colSums(in_line) > 0)); cc <- rng[1]:rng[2]
  f <- rep(0, W)                                           # evaluated inside the fitted columns only (no extrapolation)
  f[cc] <- stats::predict(fit, data.frame(cc = pmin(pmax(cc, min(cols)), max(cols))))
  list(profile = p, fit = f)
}

## ---- 5-7 for one layer ------------------------------------------------------------------------------------
.av_seam_correct_layer <- function(a, det, w = AV_SEAM_W, buf = AV_SEAM_BUF) {
  m0 <- mean(a, na.rm = TRUE); prof <- list()
  for (s in 1:2) { x <- .av_xtrack(a, det$line == s, s); prof[[s]] <- x
    a <- a - (det$line == s) * matrix(x$fit, nrow(a), ncol(a), byrow = TRUE) }
  delta <- stats::median(.av_row_step(.av_cums(a), det$seam, w, gap = buf), na.rm = TRUE)     # east minus west
  a[det$line == 2L] <- a[det$line == 2L] - delta
  if (buf > 0L) a[abs(col(a) - (det$seam[row(a)] + 0.5)) < buf + 0.5] <- NA
  a <- a + (m0 - mean(a, na.rm = TRUE))
  list(a = a, delta = delta, profile = prof)
}

## ---- the corrected feature raster (cached) ----------------------------------------------------------------------
.av_seam_def <- function() list(w = AV_SEAM_W, ratio = AV_SEAM_RATIO, deg = AV_SEAM_DEG, blocks = AV_SEAM_BLOCKS,
                                edge_w = AV_SEAM_EDGE_W, buf = AV_SEAM_BUF, smooth = AV_SEAM_SMOOTH, search = AV_SEAM_SEARCH, layers = AV_SEAM_LAYERS)
aviris_seam_fix <- function(feat, dir = dirname(terra::sources(feat)[1]), redo = AV_SEAM_REDO) {
  src   <- terra::sources(feat)[1]
  f_tif <- file.path(dir, "aviris_features_10m_seamfix.tif"); f_def <- paste0(f_tif, ".def.rds")
  if (!redo && file.exists(f_tif) && file.exists(f_def) && file.exists(src) &&
      identical(readRDS(f_def), .av_seam_def()) && file.mtime(f_tif) >= file.mtime(src)) {
    out <- terra::rast(f_tif); names(out) <- names(feat)
    cat("AVIRIS seam-corrected feature raster re-used:", f_tif, "\n"); return(out) }
  cat("AVIRIS seam: detecting on", terra::nlyr(feat), "layers ...\n")
  M <- lapply(seq_len(terra::nlyr(feat)), function(k) terra::as.matrix(feat[[k]], wide = TRUE)); names(M) <- names(feat)
  M <- lapply(M, function(a) { a[!is.finite(a)] <- NA; a })
  det <- aviris_seam_detect(M)
  tab <- det$table
  if (is.null(det$seam)) { cat("AVIRIS seam: no layer exceeds AV_SEAM_RATIO -> feature raster unchanged\n"); return(feat) }
  xs <- terra::xFromCol(feat, det$c0) + terra::xres(feat) / 2
  cat(sprintf("AVIRIS seam: column %d (easting %.0f m), traced columns %d-%d; affected: %s\n", det$c0, xs,
              min(det$seam), max(det$seam), paste(tab$layer[tab$affected], collapse = ", ")))
  prof <- list(); tab$level_shift <- NA_real_
  for (k in tab$layer[tab$affected]) {
    r <- .av_seam_correct_layer(M[[k]], det); M[[k]] <- r$a
    tab$level_shift[tab$layer == k] <- r$delta
    prof[[k]] <- do.call(rbind, lapply(1:2, function(s) data.frame(layer = k, line = s, col = seq_len(ncol(r$a)),
      x = terra::xFromCol(feat, seq_len(ncol(r$a))), profile = r$profile[[s]]$profile,
      fit = ifelse(colSums(det$line == s) > 0, r$profile[[s]]$fit, NA))))
  }
  ## the same statistics after the correction, along the TRACED seam (gap = buffer) and at the other columns
  after <- vapply(tab$layer, function(k) { cu <- .av_cums(M[[k]])
    c(stats::median(.av_row_step(cu, det$seam, AV_SEAM_W, gap = AV_SEAM_BUF), na.rm = TRUE) / tab$sd[tab$layer == k],
      max(abs((.av_step_profile(cu, AV_SEAM_W) / tab$sd[tab$layer == k])[abs(seq_len(ncol(M[[k]])) - det$c0) > 2L * AV_SEAM_SEARCH]),
          na.rm = TRUE)) }, numeric(2))
  tab$step_sd_after <- after[1, ]; tab$other_sd_after <- after[2, ]
  out <- terra::rast(feat)                                   # same grid, values from the matrices
  out <- terra::rast(lapply(names(M), function(k) { r <- terra::rast(out, nlyrs = 1); terra::values(r) <- as.vector(t(M[[k]])); r }))
  names(out) <- names(M)
  terra::writeRaster(out, f_tif, overwrite = TRUE, datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
  saveRDS(.av_seam_def(), f_def)
  utils::write.csv(data.frame(row = seq_along(det$seam), y = terra::yFromRow(feat, seq_along(det$seam)),
                              seam_col = det$seam, seam_col_raw = det$seam_raw,
                              x = terra::xFromCol(feat, det$seam) + terra::xres(feat) / 2),
                   file.path(dir, "aviris_seam_trace.csv"), row.names = FALSE)
  utils::write.csv(tab, file.path(dir, "aviris_seam_layers.csv"), row.names = FALSE)
  utils::write.csv(do.call(rbind, prof), file.path(dir, "aviris_seam_profiles.csv"), row.names = FALSE)
  print(data.frame(layer = tab$layer, step_sd = round(tab$step_sd, 2), other_sd = round(tab$other_sd, 2),
                   ratio = round(tab$ratio, 1), affected = tab$affected, step_sd_after = round(tab$step_sd_after, 2)),
        row.names = FALSE)
  cat("AVIRIS seam-corrected feature raster ->", f_tif, "\n")
  out <- terra::rast(f_tif); names(out) <- names(M)
  out
}
