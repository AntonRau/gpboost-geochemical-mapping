## 01_load_data.R -- Daten einlesen, nach km umskalieren, Folds vorbereiten.

source("R/00_setup.R")

read_csv <- function(p) utils::read.csv(p, check.names = FALSE,
                                        stringsAsFactors = FALSE)

## Eligible Lokalitaeten (Ziel + Koordinaten): UNSER aus den Rohdaten reproduziertes
## File (R/00_prepare.R), nicht mehr die Demo-Datei.
prepared <- file.path(PREP_DIR, "copper_model.csv")
if (!file.exists(prepared))
  stop("Erst R/00_prepare.R laufen lassen (reproduziert data/copper_model.csv aus den Rohdaten).")
model <- read_csv(prepared)
model$X_km    <- model$X / COORD_SCALE
model$Y_km    <- model$Y / COORD_SCALE
model$y_log10 <- model$log10_cu_ppm   # Ziel = log10(Cu ppm), schon vorhanden

## Fold-Zugehoerigkeit: EXAKT dieselben Splits wie IDW (fairer Vergleich).
## Hinweis: die Spalte "repeat" ist in R ein reserviertes Wort -> umbenennen.
splits <- read_csv(file.path(DATA_DIR, "outputs/split_membership.csv"))
names(splits)[names(splits) == "repeat"] <- "rep_id"

## Vorhersage-Grid (100 m) inkl. IDW-Vorhersage zum spaeteren Vergleich
grid <- read_csv(file.path(DATA_DIR, "outputs/prediction_grid.csv"))
grid$X_km <- grid$X / COORD_SCALE
grid$Y_km <- grid$Y / COORD_SCALE

## Optionale Kovariaten (Sentinel-Indizes) fuer den linearen Mittelwert.
## Join ueber CLUSTER_ID -- erst spaeter genutzt, wenn wir X erweitern.
sentinel <- read_csv(file.path(DATA_DIR,
                     "data/processed/sentinel_indices_at_localities.csv"))

cat(sprintf("Lokalitaeten: %d | Grid-Zellen: %d | Split-Zeilen: %d\n",
            nrow(model), nrow(grid), nrow(splits)))
cat(sprintf("Schemata in splits: %s\n",
            paste(unique(splits$scheme), collapse = ", ")))
