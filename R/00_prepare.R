## 00_prepare.R -- reproduce the target FROM THE RAW CSV (data/raw/) and
## verify the reproduction against the demo. Writes data/processed/copper_model.csv.
## Afterwards all scripts read this reproduced file.

source("R/00_setup.R")
if (!requireNamespace("sf", quietly = TRUE))
  stop("sf missing -> install.packages('sf')  (for the CRS transform)")
if (!file.exists(RAW_CSV))
  stop("Raw CSV not found: ", RAW_CSV)

raw <- read.csv(RAW_CSV, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(raw) == 956, !anyDuplicated(raw$CLUSTER_ID))

## Target + qualifier (exactly the demo policy: positive, unqualified, finite)
cu <- suppressWarnings(as.numeric(raw$CUPPM_S))
q  <- toupper(trimws(as.character(raw$CUPPM_SQ)))

## inside_quadrangle: X,Y (EPSG:26911) -> WGS84, test the nominal 7.5' box
pts <- sf::st_as_sf(data.frame(X = raw$X, Y = raw$Y),
                    coords = c("X", "Y"), crs = 26911)
ll  <- sf::st_coordinates(sf::st_transform(pts, 4326))
inside <- ll[, 1] >= -117.500 & ll[, 1] <= -117.375 &
          ll[, 2] >=   40.875 & ll[, 2] <=   41.000

eligible <- (q == "") & is.finite(cu) & (cu > 0) & inside
mdl <- data.frame(
  CLUSTER_ID   = raw$CLUSTER_ID[eligible],
  X            = raw$X[eligible],
  Y            = raw$Y[eligible],
  cu_ppm       = cu[eligible],
  log10_cu_ppm = log10(cu[eligible])
)
mdl <- mdl[order(mdl$CLUSTER_ID), ]
cat(sprintf("Reproduced from raw data: %d eligible localities (expected 902).\n",
            nrow(mdl)))

## --- Verification against the demo -----------------------------------------
demo <- read.csv(file.path(DEMO_DIR, "data/processed/copper_model.csv"),
                 check.names = FALSE)
demo <- demo[order(demo$CLUSTER_ID), ]
extra   <- setdiff(mdl$CLUSTER_ID, demo$CLUSTER_ID)
missing <- setdiff(demo$CLUSTER_ID, mdl$CLUSTER_ID)
if (length(extra) || length(missing)) {
  cat("DIFF vs demo -> extra:", extra, "| missing:", missing, "\n")
  cat("  (boundary points -> check the CRS transform sf vs pyproj.)\n")
}
stopifnot(
  "same count"        = nrow(mdl) == nrow(demo),
  "same CLUSTER_IDs"  = identical(as.integer(mdl$CLUSTER_ID), as.integer(demo$CLUSTER_ID)),
  "same cu_ppm"       = max(abs(mdl$cu_ppm - demo$cu_ppm)) < 1e-6,
  "same X"            = max(abs(mdl$X - demo$X)) < 1e-6,
  "same Y"            = max(abs(mdl$Y - demo$Y)) < 1e-6
)
cat("VERIFIED: reproduction from raw data == demo copper_model.csv\n")

## --- Save (versioned in the repo under data/processed/) --------------------
write.csv(mdl, file.path(PROC_DIR, "copper_model.csv"), row.names = FALSE)
cat("Saved ->", file.path(PROC_DIR, "copper_model.csv"), "\n")
