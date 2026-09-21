## build_grid.R -- baut ein regelmaessiges Vorhersage-Grid mit Abstand spacing_m
## (Meter), maskiert auf die nominale 7.5'-Quadrangle. Braucht sf (CRS-Transform).
## Ersetzt das fixe 100 m-Grid der Demo -> Aufloesung ueber GRID_M steuerbar.

WGS84_BOX <- c(west = -117.500, south = 40.875, east = -117.375, north = 41.000)

## projizierte (EPSG:26911) Bounding-Box der AOI: WGS84-Rand dicht abtasten,
## nach UTM transformieren, min/max nehmen.
.aoi_utm_bounds <- function() {
  b <- WGS84_BOX
  t <- seq(0, 1, length.out = 201)
  lon <- c(b["west"] + (b["east"] - b["west"]) * t, rep(b["east"], length(t)),
           b["east"] - (b["east"] - b["west"]) * t, rep(b["west"], length(t)))
  lat <- c(rep(b["south"], length(t)), b["south"] + (b["north"] - b["south"]) * t,
           rep(b["north"], length(t)), b["north"] - (b["north"] - b["south"]) * t)
  p  <- sf::st_as_sf(data.frame(lon, lat), coords = c("lon", "lat"), crs = 4326)
  xy <- sf::st_coordinates(sf::st_transform(p, 26911))
  c(xmin = min(xy[, 1]), ymin = min(xy[, 2]),
    xmax = max(xy[, 1]), ymax = max(xy[, 2]))
}

## Grid der Zellmittelpunkte, auf die AOI maskiert. Gibt X, Y (m) + X_km, Y_km.
build_grid <- function(spacing_m = GRID_M) {
  if (!requireNamespace("sf", quietly = TRUE))
    stop("sf fehlt -> install.packages('sf')")
  g  <- spacing_m
  bb <- .aoi_utm_bounds()
  left   <- floor(bb["xmin"] / g) * g; right <- ceiling(bb["xmax"] / g) * g
  bottom <- floor(bb["ymin"] / g) * g; top   <- ceiling(bb["ymax"] / g) * g
  gx <- seq(left + g / 2, right, by =  g)
  gy <- seq(top  - g / 2, bottom, by = -g)
  cells <- expand.grid(X = gx, Y = gy)
  ## Maske: Zellmittelpunkte nach WGS84 zurueck, innerhalb der Box behalten
  p  <- sf::st_as_sf(cells, coords = c("X", "Y"), crs = 26911, remove = FALSE)
  ll <- sf::st_coordinates(sf::st_transform(p, 4326))
  keep <- ll[, 1] >= WGS84_BOX["west"]  & ll[, 1] <= WGS84_BOX["east"] &
          ll[, 2] >= WGS84_BOX["south"] & ll[, 2] <= WGS84_BOX["north"]
  out <- cells[keep, , drop = FALSE]
  out$X_km <- out$X / COORD_SCALE
  out$Y_km <- out$Y / COORD_SCALE
  rownames(out) <- NULL
  out
}
