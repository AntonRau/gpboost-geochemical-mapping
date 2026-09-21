# Semester Project: Gaussian Process (linear mean) with GPBoost

Spatial prediction of copper (Cu, ppm) in the Golconda quadrangle (Nevada) with a
Gaussian process regression model — a **Matérn GP on the coordinates plus a linear
fixed-effects mean** — fitted with [GPBoost](https://github.com/fabsig/GPBoost) in R:

```
y = X β + f(s) + ε ,   f ~ GP(0, Matérn) ,   ε ~ N(0, τ²)
```

It reuses the exact cross-validation folds of the earlier IDW demo, so the GP is
directly comparable to that baseline — and additionally delivers **predictive
variance**, which IDW cannot.

## Layout

```
R/
  00_setup.R         # packages, paths, constants (seed 42, Matérn shape, km scaling)
  00_prepare.R       # reproduce target from data/raw/ -> data/processed/ (verified = demo)
  01_load_data.R     # read processed inputs; scale to km
  02_fit_gp.R        # single GP fit on all localities -> covariance params + β
  03_cv_evaluate.R   # GP on the 20 random folds -> pooled metrics vs. IDW_log10
  05_cv_covariates.R # same CV with the 12 Sentinel indices in the mean
  04_predict_grid.R  # GP on the 100 m grid -> prediction + SD, written to output/
  06_plot.R          # prediction, uncertainty and GP-IDW difference maps
  07_bayes_linreg.R  # textbook weight-space model: Bayesian linear regression (trend + RFF)
functions/
  gp_helpers.R       # metrics() (matching the demo), fit_gp(), make_X()
data/
  raw/               # raw case-study CSV (source of the target)
  processed/         # reproduced copper_model.csv + folds, grid, IDW baseline, Sentinel
output/              # generated results (git-ignored)
```

## Data (in-repo)

All inputs live in `data/` (see `data/README.md`):

- `data/raw/golconda_espec_locality_25m.csv` — raw E-spec table (956 localities), source of the target.
- `data/processed/copper_model.csv` — 902 eligible localities, reproduced from raw by `00_prepare.R` and verified bit-for-bit against the demo.
- `data/processed/split_membership.csv` — the same train/test folds as IDW (`scheme`, `repeat`, `role`).
- `data/processed/prediction_grid.csv` — the 100 m query grid (with IDW predictions).
- `data/processed/pooled_metrics.csv` — the IDW baseline metrics.
- `data/processed/sentinel_indices_at_localities.csv` — optional covariates for `X`.

Paths resolve relative to the project root, so open the project via its `.Rproj` file
(RStudio then sets the working directory correctly). The one-time verification in
`00_prepare.R` also reads the original demo file from `../../2_data/golconda_idw_demo/`.

## Run order

```r
# in RStudio, project opened via the .Rproj file:
source("R/00_prepare.R")      # reproduce + verify target from raw (needs sf)
source("R/02_fit_gp.R")       # inspect estimated range / nugget / variance
source("R/03_cv_evaluate.R")  # GP vs. IDW on identical folds
source("R/04_predict_grid.R") # prediction surface + uncertainty
source("R/06_plot.R")         # maps (needs ggplot2)
source("R/05_cv_covariates.R")# optional: Sentinel covariates (no gain here)
source("R/07_bayes_linreg.R") # optional: weight-space model (BLR trend + RFF ~ GP)
```

Requires `gpboost` (`install.packages("gpboost")`); `00_prepare.R` needs `sf`, `06_plot.R`
needs `ggplot2`. CRS is EPSG:26911 (NAD83 / UTM 11N), coordinates scaled to km inside the
code for better-conditioned range parameters.
