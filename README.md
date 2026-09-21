# Semester Project: Gaussian Process (linear mean) with GPBoost

Spatial prediction of copper (Cu, ppm) in the Golconda quadrangle (Nevada) with a
Gaussian process regression model — a **Matérn GP on the coordinates plus a linear
fixed-effects mean** — fitted with [GPBoost](https://github.com/fabsig/GPBoost) in R:

```
y = X β + f(s) + ε ,   f ~ GP(0, Matérn) ,   ε ~ N(0, τ²)
```

It reuses the exact data and cross-validation folds of the earlier IDW demo, so the
GP is directly comparable to that baseline — and additionally delivers **predictive
variance**, which IDW cannot.

## Layout

```
R/
  00_setup.R        # packages, paths, constants (seed 42, Matérn shape, km scaling)
  01_load_data.R    # read copper_model / split_membership / prediction_grid (+ Sentinel)
  02_fit_gp.R       # single GP fit on all localities -> covariance params + β
  03_cv_evaluate.R  # GP on the 20 random folds -> metrics vs. IDW_log10
  04_predict_grid.R # GP on the 100 m grid -> prediction + SD, written to output/
functions/
  gp_helpers.R      # metrics() (matching the demo), fit_gp(), make_X()
output/             # generated results (git-ignored)
```

## Data location

The data live **outside** this repo, in the sibling folder `../../2_data/golconda_idw_demo/`
(the IDW demo). `00_setup.R` resolves `DATA_DIR` relative to the project root, so open the
project via its `.Rproj` file (RStudio then sets the working directory correctly).

Key inputs used:
- `data/processed/copper_model.csv` — 902 eligible localities, `X`, `Y`, `cu_ppm`, `log10_cu_ppm`
- `outputs/split_membership.csv` — the same train/test folds as IDW (`scheme`, `repeat`, `role`)
- `outputs/prediction_grid.csv` — the 100 m query grid (with IDW predictions for comparison)
- `data/processed/sentinel_indices_at_localities.csv` — optional covariates for `X`

## Run order

```r
# in RStudio, project opened via the .Rproj file:
source("R/02_fit_gp.R")       # inspect estimated range / nugget / variance
source("R/03_cv_evaluate.R")  # GP vs. IDW on identical folds
source("R/04_predict_grid.R") # prediction surface + uncertainty
```

Requires `gpboost` (`install.packages("gpboost")`). CRS is EPSG:26911 (NAD83 / UTM 11N),
coordinates scaled to km inside the code for better-conditioned range parameters.
