## 62_geologic_validation.R -- INDEPENDENT geologic validation of the predicted copper surface.
## Overlays the model's predicted Cu grid with the case-study "interpretation shapefiles"
## (mining features, alteration points, rock contacts). The data provider marks these as
## INDEPENDENT qualitative validation -- NOT predictors; never used in fitting or selection.
## Question: do predicted Cu highs coincide with mapped mineralisation / alteration?
##
## Two outputs in output/<TARGET>/figures/:
##   fig_geologic_validation.png   predicted Cu surface + mining/alteration/rock-contact overlay
##   fig_geologic_validation_quant.png  predicted Cu at mining / alteration points vs the whole grid
## Needs sf + ggplot2 (+ patchwork, FNN). The predicted surface is taken from output/:
## GEO_SURFACE picks the model (default "gpboost_cov" = GPBoost + terrain + Sentinel, the map
## shown in the summary); if its grid is missing, the next one in the list is used.
## The shapefiles folder is auto-located under 2_data/, or set GEO_SHP_DIR. Every read is
## guarded, so a missing layer is skipped, not fatal.

source("R/0_data/02_load_data.R")                       # -> OUT_DIR, PROC_DIR, GRID_M, PROJECT_ROOT, model
for (pkg in c("sf", "ggplot2"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop(pkg, " required -> install.packages('", pkg, "')")
library(sf); library(ggplot2)
CRS_PROJ <- 26911L
FIG <- file.path(OUT_DIR, "figures"); dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

## ---- predicted surface (GEO_SURFACE first, then the others as fallback) ----
## set GEO_SURFACE <- "gp" (or "gpboost", "idw") before source() for another model
if (!exists("GEO_SURFACE")) GEO_SURFACE <- "gpboost_cov"
surf_spec <- list(
  gpboost_cov = list(f = "gpboost_cov_prediction_grid.csv", col = "gpboost_cov_ppm",
                     lab = "GPBoost + terrain + Sentinel"),
  gp          = list(f = "gp_prediction_grid.csv",      col = "gp_ppm",      lab = sprintf("GP (Matern %s)", NU_LAB)),
  gpboost     = list(f = "gpboost_prediction_grid.csv", col = "gpboost_ppm", lab = "GPBoost"),
  idw         = list(f = "idw_prediction_grid.csv",     col = "idw_ppm",     lab = "IDW"))
surf_spec <- surf_spec[c(intersect(GEO_SURFACE, names(surf_spec)), setdiff(names(surf_spec), GEO_SURFACE))]
surf <- NULL; SURF_LAB <- NA_character_
for (s in surf_spec) {
  p <- out_file(s$f)
  if (file.exists(p)) { g <- read.csv(p)
    if (s$col %in% names(g)) { g$ppm <- g[[s$col]]; surf <- g; SURF_LAB <- s$lab; break } }
}
if (is.null(surf)) stop("No predicted-surface grid in ", OUT_DIR, " -- run 18 / 13 / 15 / 10 first.")
cat("Validation surface:", SURF_LAB, "(", nrow(surf), "cells )\n")

## ---- locate + read the interpretation shapefiles --------------------------
SHP_DIR <- if (nzchar(Sys.getenv("GEO_SHP_DIR"))) Sys.getenv("GEO_SHP_DIR") else {
  base <- normalizePath(file.path(PROJECT_ROOT, "..", "..", "2_data"), mustWork = FALSE)
  hit  <- if (dir.exists(base)) list.dirs(base, recursive = TRUE) else character(0)
  hit  <- hit[grepl("interpretation shapefiles$", hit)]
  if (length(hit)) hit[1] else ""
}
have_shp <- nzchar(SHP_DIR) && dir.exists(SHP_DIR)
if (have_shp) cat("Shapefiles:", SHP_DIR, "\n") else
  message("interpretation shapefiles folder not found; set GEO_SHP_DIR. Surface-only figure.")

grid_bbox <- sf::st_bbox(c(xmin = min(surf$X) - 500, ymin = min(surf$Y) - 500,
                           xmax = max(surf$X) + 500, ymax = max(surf$Y) + 500), crs = CRS_PROJ)
## Keep whole features that INTERSECT the grid bbox (do NOT st_crop -- clipping lines at the
## bbox edge yields mixed GEOMETRYCOLLECTIONs that st_coordinates/as.data.frame choke on).
bbox_poly <- sf::st_as_sfc(grid_bbox)
read_layer <- function(name) {
  if (!have_shp) return(NULL)
  p <- file.path(SHP_DIR, paste0(name, ".shp")); if (!file.exists(p)) return(NULL)
  tryCatch({
    x <- sf::st_transform(sf::st_zm(sf::st_read(p, quiet = TRUE), drop = TRUE), CRS_PROJ)
    keep <- lengths(suppressWarnings(sf::st_intersects(x, bbox_poly))) > 0
    x <- x[keep, ]
    if (!nrow(x)) NULL else x
  }, error = function(e) { message("skip ", name, ": ", conditionMessage(e)); NULL })
}
mining <- read_layer("Mining")            # mines / prospects (points)
alter  <- read_layer("AlterationPoints")  # hydrothermal alteration (points)
rockln <- read_layer("RockLines")         # geologic contacts (lines)
cat(sprintf("features cropped to grid: mining=%s, alteration=%s, rock-contacts=%s\n",
            if (is.null(mining)) "-" else nrow(mining),
            if (is.null(alter))  "-" else nrow(alter),
            if (is.null(rockln)) "-" else nrow(rockln)))

## ---- (1) overlay map (cartesian in km; geometry extracted to data frames) --
GEOCOL <- c("Rock contact" = "grey70", "Alteration point" = "#E69F00", "Mining feature" = "#D55E00")
present_labels <- c(if (!is.null(rockln)) "Rock contact",
                    if (!is.null(alter))  "Alteration point",
                    if (!is.null(mining)) "Mining feature")
## extract uniform geometry first (a mixed sfc_GEOMETRY breaks st_coordinates)
.geom <- function(x, type) {
  g <- sf::st_geometry(x)
  g <- tryCatch(suppressWarnings(sf::st_collection_extract(g, type)), error = function(e) g)
  g[!sf::st_is_empty(g)]
}
pts_df  <- function(x) as.data.frame(sf::st_coordinates(sf::st_centroid(.geom(x, "POINT"))))
line_df <- function(x) { m <- as.data.frame(sf::st_coordinates(.geom(x, "LINESTRING")))
  gc <- grep("^L", names(m), value = TRUE)
  m$grp <- if (length(gc)) do.call(paste, c(m[gc], sep = "_")) else "1"; m }
pmap <- ggplot() +
  geom_raster(data = surf, aes(X / 1000, Y / 1000, fill = ppm))   # regular 100 m grid; no tile seams
if (!is.null(rockln)) pmap <- pmap + geom_path(data = line_df(rockln),
  aes(X / 1000, Y / 1000, group = grp, colour = "Rock contact"), linewidth = .2)
if (!is.null(alter))  pmap <- pmap + geom_point(data = pts_df(alter),
  aes(X / 1000, Y / 1000, colour = "Alteration point"), shape = 17, size = .9)
if (!is.null(mining)) pmap <- pmap + geom_point(data = pts_df(mining),
  aes(X / 1000, Y / 1000, colour = "Mining feature"), shape = 4, size = 1.4, stroke = .7)
pmap <- pmap +
  scale_fill_viridis_c(trans = "log10", name = tlab("Cu (ppm)"),
    breaks = c(1, 10, 100, 1000, 10000), labels = c("1", "10", "100", "1k", "10k"))
if (length(present_labels))
  pmap <- pmap + scale_colour_manual(values = GEOCOL, name = NULL, limits = present_labels) +
    guides(colour = guide_legend(override.aes = list(linewidth = 1, size = 2)))
pmap <- pmap +
  coord_equal() +
  labs(title = sprintf(tlab("Predicted Cu (%s) vs mapped geology"), SURF_LAB),
       subtitle = "Independent validation: the interpretation shapefiles are NOT predictors (withheld from fitting).\nDo the predicted highs sit on known mineralisation?",
       x = "Easting (km; EPSG:26911)", y = "Northing (km)") +
  theme_minimal(base_size = 10.5) +
  theme(panel.grid = element_blank(), legend.position = "right",
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 9, colour = "#6b6b6b"))
ggsave(fig_file("fig_geologic_validation.png"), pmap, width = 9, height = 7.5, dpi = 150, bg = "white")
cat("fig_geologic_validation.png written\n")

## ---- (2) quantitative check: predicted Cu AT mapped features vs everywhere --
## nearest grid-cell predicted ppm for each mining / alteration point, vs the whole grid.
if (requireNamespace("FNN", quietly = TRUE) && (!is.null(mining) || !is.null(alter))) {
  gxy <- as.matrix(surf[, c("X", "Y")])
  at_feature <- function(x) {
    if (is.null(x) || !nrow(x)) return(numeric(0))
    xy <- sf::st_coordinates(sf::st_centroid(.geom(x, "POINT")))[, 1:2, drop = FALSE]
    surf$ppm[FNN::get.knnx(gxy, xy, k = 1)$nn.index[, 1]]
  }
  dens <- rbind(
    data.frame(where = "whole grid", ppm = surf$ppm),
    if (!is.null(mining)) data.frame(where = "at mining features", ppm = at_feature(mining)),
    if (!is.null(alter))  data.frame(where = "at alteration points", ppm = at_feature(alter)))
  dens <- dens[is.finite(dens$ppm) & dens$ppm > 0, ]
  lev  <- intersect(c("whole grid", "at mining features", "at alteration points"), unique(dens$where))
  dens$where <- factor(dens$where, levels = lev)
  med <- tapply(dens$ppm, dens$where, median)
  cat(tlab("\n== median predicted Cu (ppm) ==\n")); print(round(med, 1))
  DCOL <- c("whole grid" = "grey70", "at mining features" = "#D55E00", "at alteration points" = "#E69F00")
  pq <- ggplot(dens, aes(ppm, fill = where, colour = where)) +
    geom_density(alpha = .35, linewidth = .5) + scale_x_log10() +
    scale_fill_manual(values = DCOL, name = NULL) + scale_colour_manual(values = DCOL, name = NULL) +
    labs(title = sprintf(tlab("Predicted Cu (%s) at mapped features vs the whole grid"), SURF_LAB),
         subtitle = sprintf("median: grid %.0f ppm%s%s -- features shifted right = predictions agree with geology",
            med[["whole grid"]],
            if ("at mining features" %in% lev) sprintf(" | mining %.0f", med[["at mining features"]]) else "",
            if ("at alteration points" %in% lev) sprintf(" | alteration %.0f", med[["at alteration points"]]) else ""),
         x = tlab("Predicted Cu (ppm, log scale)"), y = "density") +
    theme_minimal(base_size = 10.5) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 9, colour = "#6b6b6b"))
  ggsave(fig_file("fig_geologic_validation_quant.png"), pq, width = 8.5, height = 5, dpi = 150, bg = "white")
  cat("fig_geologic_validation_quant.png written\n")
}
cat("\nGeologic validation done ->", FIG, "\n")
