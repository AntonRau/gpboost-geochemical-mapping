## 01_load_data.R -- Daten einlesen, nach km umskalieren, Folds vorbereiten.
## Alle Eingaben aus data/processed/ (siehe 00_prepare.R fuer copper_model.csv).

source("R/00_setup.R")

read_csv <- function(p) utils::read.csv(p, check.names = FALSE,
                                        stringsAsFactors = FALSE)

## Ziel + Koordinaten: unser aus den Rohdaten reproduziertes File (R/00_prepare.R).
prepared <- file.path(PROC_DIR, "copper_model.csv")
if (!file.exists(prepared))
  stop("Erst R/00_prepare.R laufen lassen (reproduziert data/processed/copper_model.csv).")
model <- read_csv(prepared)
model$X_km    <- model$X / COORD_SCALE
model$Y_km    <- model$Y / COORD_SCALE
model$y_log10 <- model$log10_cu_ppm   # Ziel = log10(Cu ppm), schon vorhanden(cu_ppm = kupferkonzentration, unsere zielvariable)

## Fold-Zugehoerigkeit: EXAKT dieselben Splits wie IDW (fairer Vergleich).
## Hinweis: die Spalte "repeat" ist in R ein reserviertes Wort -> umbenennen.
splits <- read_csv(file.path(PROC_DIR, "split_membership.csv"))
names(splits)[names(splits) == "repeat"] <- "rep_id"

## Vorhersage-Grid (100 m) inkl. IDW-Vorhersage zum spaeteren Vergleich
grid <- read_csv(file.path(PROC_DIR, "prediction_grid.csv"))
grid$X_km <- grid$X / COORD_SCALE
grid$Y_km <- grid$Y / COORD_SCALE

## Optionale Kovariaten (Sentinel-Indizes) fuer den linearen Mittelwert.
sentinel <- read_csv(file.path(PROC_DIR, "sentinel_indices_at_localities.csv"))

cat(sprintf("Lokalitaeten: %d | Grid-Zellen: %d | Split-Zeilen: %d\n",
            nrow(model), nrow(grid), nrow(splits)))
cat(sprintf("Schemata in splits: %s\n",
            paste(unique(splits$scheme), collapse = ", ")))
