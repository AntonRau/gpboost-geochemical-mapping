# Data

Selbst-enthaltene Eingaben der Pipeline (alles im Repo).

## raw/
- `golconda_espec_locality_25m.csv` — rohe E-spec-Lokalitaetstabelle (956 Zeilen) aus der
  GPBoost-Golconda-Case-Study; Quelle des Kupfer-Ziels.
- `README_source.md` — die Datendokumentation der Case-Study (unveraendert uebernommen).

## processed/
- `copper_model.csv` — 902 eligible Kupfer-Lokalitaeten, aus `raw/` reproduziert durch
  `R/00_prepare.R` (bitgenau gegen die Original-IDW-Demo verifiziert).
- `split_membership.csv` — die 20 random 80/20 CV-Folds (Seed 42); wiederverwendet, damit
  GP/BLR auf identischen Splits mit IDW verglichen werden.
- `prediction_grid.csv` — das 100 m-Vorhersage-Grid (inkl. IDW-Vorhersage zum Vergleich).
- `pooled_metrics.csv` — die IDW-Baseline-Metriken.
- `sentinel_indices_at_localities.csv` — 12 Sentinel-2-Index-Kovariaten je Lokalitaet.

`copper_model.csv` wird von `R/00_prepare.R` regeneriert; die uebrigen sind fixe Artefakte
aus der IDW-Demo (die Folds sind in R nicht reproduzierbar, da sie aus NumPys PCG64-RNG
stammen).
