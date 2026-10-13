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

Scripts are numbered 00–22 in run order (no gaps). `00_setup` and `02_load_data`
are infrastructure sourced by the others; the rest are pipeline steps.

```
R/
  00_setup.R               # packages, paths, constants (seed 42, Matérn shape, km scaling)
  01_prepare.R             # reproduce target from data/raw/ -> data/processed/ (verified = demo)
  02_load_data.R           # read processed inputs; scale to km (sourced by every model script)
  03_fit_gp.R              # single GP fit on all localities -> covariance params + β
  04_cv_evaluate.R         # GP on the 20 random folds -> pooled metrics vs. IDW_log10
  05_predict_grid.R        # GP on the 100 m grid -> prediction + SD, written to output/
  06_cv_covariates.R       # (optional) same CV with the 12 Sentinel indices in the mean
  07_idw.R                 # native IDW baseline (reproduces the demo), + grid
  08_matern_shape.R        # GP with estimated Matérn smoothness ν
  09_quantile_gp.R         # quantile-regression GP (τ 0.25/0.75, IQR + posterior SE)
  10_gpboost.R             # GPBoost: boosted trees on coordinates + Matérn GP
  11_gpboost_quantile.R    # quantile GPBoost (boosted mean × asymmetric-Laplace GP)
  12_extract_covariates.R  # terrain (DEM) + 12 Sentinel indices + 5 Sentinel PCA bands at
                           #   localities + grid (needs terra); also the covariate/element-vs-Cu
                           #   correlation tables + the predictor-contrast figure
  13_gp_cov.R              # GP + covariates in the linear mean
  13b_gp_cov_maternshape.R # same, Matern smoothness estimated (matern_estimate_shape)
  14_gpboost_cov.R         # GPBoost + covariates (FEATURES toggle: all/pca/elevation/coords)
  15_quantile_gp_cov.R     # quantile GP + covariates
  16_gpboost_quantile_cov.R# quantile GPBoost + covariates
  17_gp_kernelcov.R        # GP with covariates in mean + ARD kernel (off: RUN_ARD <- FALSE)
  18_plot.R                # GP prediction / uncertainty / GP−IDW difference maps
  19_diagnostics.R         # full figure suite (cross-model registry + per-model + comparison bars)
  20_spatial_cv.R          # second evaluation: spatially buffered block CV vs random CV
                           #   (mean models + quantile calibration under extrapolation)
  21_geologic_validation.R # overlay predicted Cu with the independent interpretation shapefiles
  22_gpboost_elements.R    # Cu from co-located E-spec elements: GP+linear vs boosting vs GPBoost (CV only)
  23_quantile_gp_uacqr.R   # ALD quantile GP intervals: raw vs CQR vs uncertainty-aware CQR (Nava & Sigrist 2026)
functions/
  gp_helpers.R             # metrics(), fit_gp(), make_X(), resolve_matern_shape()
  build_grid.R             # regular prediction grid at GRID_M metres, masked to the quadrangle
  idw.R                    # native inverse-distance-weighting predictor
  covariates.R             # terrain + Sentinel (+ PCA) covariates: load/merge, standardise, X
  spatial_folds.R          # spatially buffered block cross-validation folds
  tuning.R                 # nested CV: booster tuned inside every outer fold (inner random folds,
                           #   or inner 2 km blocks for spatial folds); per-fold cache output/nested_tuning/
data/
  raw/                     # raw case-study CSV (source of the target)
  processed/               # reproduced copper_model.csv + folds, grid, IDW baseline, covariates
output/                    # generated results incl. output/figures/ (git-ignored)
                           #   figures sorted into topic subfolders: 01_data, 02_model_comparison,
                           #   03_gp, 04_gpboost, 05_quantile, 06_spatial_cv, 07_elements,
                           #   08_geologic_validation (mapping: FIG_GROUPS in R/00_setup.R)
run_all.R                  # one entry point that runs the whole pipeline in order
```

## Data (in-repo)

All inputs live in `data/` (see `data/README.md`):

- `data/raw/golconda_espec_locality_25m.csv` — raw E-spec table (956 localities), source of the target.
- `data/processed/copper_model.csv` — 902 eligible localities, reproduced from raw by `01_prepare.R` and verified bit-for-bit against the demo.
- `data/processed/split_membership.csv` — the same train/test folds as IDW (`scheme`, `repeat`, `role`).
- `data/processed/prediction_grid.csv` — the 100 m query grid (with IDW predictions).
- `data/processed/pooled_metrics.csv` — the IDW baseline metrics.
- `data/processed/sentinel_indices_at_localities.csv` — optional covariates for `X`.
- `data/processed/covariate_cu_correlations.csv` — Pearson/Spearman of each terrain + Sentinel
  covariate vs log10(Cu), written by `12_extract_covariates.R`.
- `data/processed/element_cu_correlations.csv` — Spearman (+ log-Pearson) of the co-located
  geochemical elements vs log10(Cu), written by `12_extract_covariates.R`.

Two figures accompany the covariate analysis (in `output/figures/`, written by `12`):
`fig_covariate_cu_correlation.png` (terrain + Sentinel vs Cu, Sentinel bands labelled by what they
measure, not `s2_01..s2_12`) and `fig_cu_predictor_contrast.png` (the strong co-located elements
V/Ni/Fe/Ag… vs the near-zero terrain/Sentinel covariates, Spearman, one scale).

Paths resolve relative to the project root, so open the project via its `.Rproj` file
(RStudio then sets the working directory correctly). The one-time verification in
`01_prepare.R` also reads the original demo file from `../../2_data/golconda_idw_demo/`.

## Run order

Open the project via its `.Rproj` file, then run the whole pipeline with one call:

```r
source("run_all.R")   # runs 01 -> 19 in order; toggles at the top switch groups on/off
```

`run_all.R` has four toggles: `RUN_COVARIATES` (the Sentinel-mean check, step 06),
`RUN_EXTRA` (Matérn-shape / quantile / GPBoost, steps 08–11), `RUN_COV_MODELS` (the
covariate models, steps 12–17), and `RUN_FIGURES` (plots, steps 18–19). Individual
scripts can also be `source()`d on their own — each one re-sources `02_load_data.R`.

Requires `gpboost` (`install.packages("gpboost")`); `01_prepare.R` and the grid need `sf`,
the figures need `ggplot2` + `patchwork`, and `12_extract_covariates.R` needs `terra`. CRS
is EPSG:26911 (NAD83 / UTM 11N), coordinates scaled to km inside the code for
better-conditioned range parameters.
