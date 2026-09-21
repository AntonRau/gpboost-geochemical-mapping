## 00_setup.R -- Pakete, Pfade, globale Konstanten.
## Zuerst ausfuehren (oder wird von den anderen Skripten via source() geladen).

suppressPackageStartupMessages({
  library(gpboost)
})

## --- Pfade ------------------------------------------------------------------
## Projekt-Root = Ordner der .Rproj-Datei. RStudio setzt das Arbeitsverzeichnis
## beim Oeffnen des Projekts dorthin.
PROJECT_ROOT <- getwd()

## ROHDATEN aus dem Case-Study-Bundle (2_data/gpboost-case-study_GolcondaQuadrangle/).
RAW_DIR <- normalizePath(
  file.path(PROJECT_ROOT, "..", "..", "2_data", "gpboost-case-study_GolcondaQuadrangle"),
  mustWork = FALSE)
RAW_CSV <- file.path(RAW_DIR, "golconda_espec_locality_25m.csv")

## DEMO-Artefakte: nur noch Folds, Grid und IDW-Baseline (nicht das Ziel!).
DATA_DIR <- normalizePath(
  file.path(PROJECT_ROOT, "..", "..", "2_data", "golconda_idw_demo"),
  mustWork = FALSE)

## Unsere reproduzierten, versionierten Eingaben (aus 00_prepare.R).
PREP_DIR <- file.path(PROJECT_ROOT, "data")
OUT_DIR  <- file.path(PROJECT_ROOT, "output")   # generierte Ergebnisse
dir.create(PREP_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)

if (!dir.exists(DATA_DIR)) {
  stop("DATA_DIR nicht gefunden: ", DATA_DIR,
       "\n-> Projekt ueber die .Rproj-Datei oeffnen, damit getwd() stimmt.")
}

## --- Konstanten (identisch zur IDW-Demo, fuer fairen Vergleich) -------------
SEED         <- 42L      # gleicher Seed wie in der Demo
MATERN_SHAPE <- 1.5      # Matern 3/2; Alternativen: 0.5 (exponentiell), 2.5
COORD_SCALE  <- 1000     # Meter -> Kilometer (bessere Kondition der Range-Params)

set.seed(SEED)
