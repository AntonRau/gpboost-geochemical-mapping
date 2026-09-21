## 00_setup.R -- Pakete, Pfade, globale Konstanten.
## Zuerst ausfuehren (oder wird von den anderen Skripten via source() geladen).

suppressPackageStartupMessages({
  library(gpboost)
})

## --- Pfade ------------------------------------------------------------------
## Projekt-Root = Ordner der .Rproj-Datei. RStudio setzt das Arbeitsverzeichnis
## beim Oeffnen des Projekts dorthin. Alle Daten liegen jetzt IM Repo unter data/.
PROJECT_ROOT <- getwd()

RAW_DIR  <- file.path(PROJECT_ROOT, "data", "raw")        # rohe Case-Study-Daten
RAW_CSV  <- file.path(RAW_DIR, "golconda_espec_locality_25m.csv")
PROC_DIR <- file.path(PROJECT_ROOT, "data", "processed")  # prozessierte Eingaben
OUT_DIR  <- file.path(PROJECT_ROOT, "output")             # generierte Ergebnisse

## Nur fuer die einmalige Verifikation in 00_prepare.R (Original-Demo-Datei, extern).
DEMO_DIR <- normalizePath(
  file.path(PROJECT_ROOT, "..", "..", "2_data", "golconda_idw_demo"),
  mustWork = FALSE)

dir.create(PROC_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)

## --- Konstanten (identisch zur IDW-Demo, fuer fairen Vergleich) -------------
SEED         <- 42L      # gleicher Seed wie in der Demo
MATERN_SHAPE <- 1.5      # Matern 3/2; Alternativen: 0.5 (exponentiell), 2.5
COORD_SCALE  <- 1000     # Meter -> Kilometer (bessere Kondition der Range-Params)
GRID_M       <- 100      # Aufloesung des Vorhersage-Grids in Metern (04_predict_grid.R)

set.seed(SEED)
