## 02_load_data.R -- read data, rescale to km, build the CV folds (random + k-means, 10 each).
## Target inputs from data/processed/<TARGET>/ (01_prepare.R), shared ones from data/processed/.

source("R/0_data/00_setup.R")

read_csv <- function(p) utils::read.csv(p, check.names = FALSE,
                                        stringsAsFactors = FALSE)

## Target + coordinates: our file reproduced from the raw data (R/0_data/01_prepare.R).
## Columns: CLUSTER_ID, X, Y, y_ppm (target in ppm), y_log10 = log10(y_ppm).
prepared <- file.path(TPROC_DIR, "model.csv")
if (!file.exists(prepared))
  stop(sprintf("Run R/0_data/01_prepare.R first (TARGET = %s -> data/processed/%s/model.csv).", TARGET, TARGET))
model <- read_csv(prepared)
model$X_km    <- model$X / COORD_SCALE
model$Y_km    <- model$Y / COORD_SCALE

## Fold membership (functions/cv_folds.R): random 10-fold and k-means 10-fold CV, the SAME folds
## for every model. The folds are drawn ONCE on all localities of the quadrangle
## (data/processed/localities.csv) and then restricted to this target's localities, so a locality
## sits in the same fold for every element (Cu, Fe, Ca, Ni -> paired comparison across targets).
## Written to data/processed/<TARGET>/cv_folds.csv for reference.
source("functions/cv_folds.R")
loc_file <- file.path(PROC_DIR, "localities.csv")
fold_locs <- if (file.exists(loc_file)) read_csv(loc_file) else {
  warning("data/processed/localities.csv missing (run 01_prepare.R) -> folds on this target's localities only")
  model[, c("CLUSTER_ID", "X", "Y")] }
fold_locs$X_km <- fold_locs$X / COORD_SCALE; fold_locs$Y_km <- fold_locs$Y / COORD_SCALE
stopifnot("every modelled locality is in localities.csv" = all(model$CLUSTER_ID %in% fold_locs$CLUSTER_ID))
splits <- make_cv_folds(fold_locs)
splits <- splits[splits$CLUSTER_ID %in% model$CLUSTER_ID, ]
write.csv(splits, file.path(TPROC_DIR, "cv_folds.csv"), row.names = FALSE)

## The 20 random 80/20 splits of the IDW demo (copper): only for the one-off check in 10_idw.R that
## our IDW reproduces the demo. Note: the column "repeat" is a reserved word in R -> rename.
splits_demo <- NULL
if (TARGET == "Cu" && file.exists(file.path(PROC_DIR, "split_membership.csv"))) {
  splits_demo <- read_csv(file.path(PROC_DIR, "split_membership.csv"))
  names(splits_demo)[names(splits_demo) == "repeat"] <- "rep_id"
}

## Prediction grid (100 m) incl. IDW prediction for later comparison
grid <- read_csv(file.path(PROC_DIR, "prediction_grid.csv"))
grid$X_km <- grid$X / COORD_SCALE
grid$Y_km <- grid$Y / COORD_SCALE

## Optional covariates (Sentinel indices) for the linear mean.
sentinel <- read_csv(file.path(PROC_DIR, "sentinel_indices_at_localities.csv"))

cat(sprintf("%s localities: %d | grid cells: %d | split rows: %d\n",
            TARGET, nrow(model), nrow(grid), nrow(splits)))
cat(sprintf("CV folds: %s (%d folds each)\n",
            paste(unique(splits$scheme), collapse = ", "), CV_K))
