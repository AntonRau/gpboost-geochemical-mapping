## 00_prepare.R -- reproduziert das Ziel AUS DER ROH-CSV (Case-Study) und
## verifiziert die Reproduktion gegen die Demo. Erzeugt data/copper_model.csv.
## Danach lesen alle Skripte dieses reproduzierte File (statt der Demo-Datei).

source("R/00_setup.R")
if (!requireNamespace("sf", quietly = TRUE))
  stop("sf fehlt -> install.packages('sf')  (fuer den CRS-Transform)")
if (!file.exists(RAW_CSV))
  stop("Roh-CSV nicht gefunden: ", RAW_CSV)

raw <- read.csv(RAW_CSV, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(raw) == 956, !anyDuplicated(raw$CLUSTER_ID))

## Ziel + Qualifier (exakt die Demo-Policy: positiv, unqualifiziert, endlich)
cu <- suppressWarnings(as.numeric(raw$CUPPM_S))
q  <- toupper(trimws(as.character(raw$CUPPM_SQ)))

## inside_quadrangle: X,Y (EPSG:26911) -> WGS84, nominale 7.5'-Box pruefen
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
cat(sprintf("Aus Rohdaten reproduziert: %d eligible Lokalitaeten (erwartet 902).\n",
            nrow(mdl)))

## --- Verifikation gegen die Demo -------------------------------------------
demo <- read.csv(file.path(DATA_DIR, "data/processed/copper_model.csv"),
                 check.names = FALSE)
demo <- demo[order(demo$CLUSTER_ID), ]
extra   <- setdiff(mdl$CLUSTER_ID, demo$CLUSTER_ID)
missing <- setdiff(demo$CLUSTER_ID, mdl$CLUSTER_ID)
if (length(extra) || length(missing)) {
  cat("DIFF zur Demo -> zusaetzlich:", extra, "| fehlend:", missing, "\n")
  cat("  (Randpunkte -> CRS-Transform sf vs. pyproj pruefen.)\n")
}
stopifnot(
  "gleiche Anzahl"      = nrow(mdl) == nrow(demo),
  "gleiche CLUSTER_IDs" = identical(as.integer(mdl$CLUSTER_ID), as.integer(demo$CLUSTER_ID)),
  "gleiche cu_ppm"      = max(abs(mdl$cu_ppm - demo$cu_ppm)) < 1e-6,
  "gleiche X"           = max(abs(mdl$X - demo$X)) < 1e-6,
  "gleiche Y"           = max(abs(mdl$Y - demo$Y)) < 1e-6
)
cat("VERIFIZIERT: Reproduktion aus Rohdaten == Demo copper_model.csv\n")

## --- speichern (versioniert im Repo unter data/) ---------------------------
write.csv(mdl, file.path(PREP_DIR, "copper_model.csv"), row.names = FALSE)
cat("Gespeichert ->", file.path(PREP_DIR, "copper_model.csv"), "\n")
