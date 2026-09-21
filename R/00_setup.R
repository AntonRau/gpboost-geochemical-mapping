## 00_setup.R -- Pakete, Pfade, globale Konstanten.
## Zuerst ausfuehren (oder wird von den anderen Skripten via source() geladen).

suppressPackageStartupMessages({
  library(gpboost)
})

## --- Pfade ------------------------------------------------------------------
## Projekt-Root = Ordner der .Rproj-Datei. RStudio setzt das Arbeitsverzeichnis
## beim Oeffnen des Projekts dorthin. Die Daten liegen AUSSERHALB des Repos,
## im Nachbarordner 2_data/ -> deshalb relativer Pfad mit ../../.
PROJECT_ROOT <- getwd()
DATA_DIR <- normalizePath(
  file.path(PROJECT_ROOT, "..", "..", "2_data", "golconda_idw_demo"),
  mustWork = FALSE
)
OUT_DIR <- file.path(PROJECT_ROOT, "output")   # unsere eigenen Ergebnisse
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

if (!dir.exists(DATA_DIR)) {
  stop("DATA_DIR nicht gefunden: ", DATA_DIR,
       "\n-> Projekt ueber die .Rproj-Datei oeffnen, damit getwd() stimmt.")
}

## --- Konstanten (identisch zur IDW-Demo, fuer fairen Vergleich) -------------
SEED         <- 42L      # gleicher Seed wie in der Demo
MATERN_SHAPE <- 1.5      # Matern 3/2; Alternativen: 0.5 (exponentiell), 2.5
COORD_SCALE  <- 1000     # Meter -> Kilometer (bessere Kondition der Range-Params)

set.seed(SEED)
