## 02_load_data.R -- read data, rescale to km, build the CV folds (random + k-means, 10 each).
## All inputs from data/processed/ (see 01_prepare.R for copper_model.csv).

source("R/0_data/00_setup.R")

read_csv <- function(p) utils::read.csv(p, check.names = FALSE,
                                        stringsAsFactors = FALSE)

## Target + coordinates: our file reproduced from the raw data (R/0_data/01_prepare.R).
prepared <- file.path(PROC_DIR, "copper_model.csv")
if (!file.exists(prepared))
  stop("Run R/0_data/01_prepare.R first (reproduces data/processed/copper_model.csv).")
model <- read_csv(prepared)
model$X_km    <- model$X / COORD_SCALE
model$Y_km    <- model$Y / COORD_SCALE
model$y_log10 <- model$log10_cu_ppm   # target = log10(Cu ppm), already present

## Fold membership (functions/cv_folds.R): random 10-fold and k-means 10-fold CV, the SAME folds
## for every model. Written to data/processed/cv_folds.csv for reference.
source("functions/cv_folds.R")
splits <- make_cv_folds(model)
write.csv(splits, file.path(PROC_DIR, "cv_folds.csv"), row.names = FALSE)

## The 20 random 80/20 splits of the IDW demo: only for the one-off check in 10_idw.R that our
## IDW reproduces the demo. Note: the column "repeat" is a reserved word in R -> rename.
splits_demo <- read_csv(file.path(PROC_DIR, "split_membership.csv"))
names(splits_demo)[names(splits_demo) == "repeat"] <- "rep_id"

## Prediction grid (100 m) incl. IDW prediction for later comparison
grid <- read_csv(file.path(PROC_DIR, "prediction_grid.csv"))
grid$X_km <- grid$X / COORD_SCALE
grid$Y_km <- grid$Y / COORD_SCALE

## Optional covariates (Sentinel indices) for the linear mean.
sentinel <- read_csv(file.path(PROC_DIR, "sentinel_indices_at_localities.csv"))

cat(sprintf("Localities: %d | grid cells: %d | split rows: %d\n",
            nrow(model), nrow(grid), nrow(splits)))
cat(sprintf("CV folds: %s (%d folds each)\n",
            paste(unique(splits$scheme), collapse = ", "), CV_K))
