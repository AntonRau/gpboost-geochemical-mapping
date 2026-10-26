# Semester Project: Gaussian Process (linear mean) with GPBoost

Spatial prediction of copper (Cu, ppm) in the Golconda quadrangle (Nevada) with a
Gaussian process regression model — a **Matérn GP on the coordinates plus a linear
fixed-effects mean** — fitted with [GPBoost](https://github.com/fabsig/GPBoost) in R:

```
y = X β + f(s) + ε ,   f ~ GP(0, Matérn) ,   ε ~ N(0, τ²)
```

Every model is scored on the same folds (`functions/cv_folds.R`): **random 10-fold CV**
(interpolation) and **k-means 10-fold CV** (k-means on the coordinates into 10 clusters, one
cluster held out per fold = extrapolation into areas without training data). Everything
estimated inside a fold — nested hyperparameter tuning, out-of-fold residuals and the conformal
calibration split — uses inner folds of the **same scheme** (random inside random, k-means
clusters of the training data inside k-means). `10_idw.R` still checks once that the native IDW
reproduces the IDW demo on the demo's own 80/20 splits.

## Layout

The folders of `R/` are the pipeline stages, numbered in run order; the two-digit prefix of a
script starts with its stage number (stage 2 = scripts 20-23). `00_setup` and `02_load_data` are
infrastructure sourced by every other script.

```
R/
  0_data/
    00_setup.R                 # packages, paths, constants (seed 42, Matérn 3/2, km scaling, QR_LIK),
                               #   output layout: out_file() / fig_file()
    01_prepare.R               # reproduce target from data/raw/ -> data/processed/ (verified = demo)
    02_load_data.R             # read processed inputs; scale to km
    03_extract_covariates.R    # terrain (DEM) + 12 Sentinel indices + 5 Sentinel PCA bands at localities
                               #   + grid (needs terra); covariate/element-vs-Cu correlation tables
  1_mean/                      # mean prediction of log10 Cu (Results 1)
    10_idw.R                   # native IDW baseline (reproduces the demo) + grid
    11_gp_fit.R                # GP (Matérn 3/2) on all localities -> covariance parameters + β
    12_gp_cv.R                 # GP on the random 10-fold CV
    13_gp_grid.R               # GP prediction + SD on the 100 m grid
    14_gp_maternshape.R        # GP with estimated Matérn smoothness ν
    15_gpboost.R               # GPBoost: boosted trees on the coordinates + Matérn GP (nested CV)
    16_gp_cov.R                # GP + terrain/Sentinel covariates in the linear mean
    17_gp_cov_maternshape.R    # same, Matérn smoothness estimated
    18_gpboost_cov.R           # GPBoost + covariates (FEATURES toggle: all/pca/elevation/coords)
    19_linear.R                # linear models WITHOUT GP (coords trend / + cov / + elements): mean, Gauss + ALD quantiles
    19b_boost_nogp.R           # boosting WITHOUT GP (coords, + cov): mean, quantile-loss boosting, residual conformal
    19c_rf.R                   # random forest WITHOUT GP and RF + GP (GP on the OOB residuals), coords / + cov / + elements:
                               #   mean, quantile regression forest / Gauss, residual conformal (nested CV)
  2_quantile/                  # quartiles Q25/Q75 (Results 2)
    20_quantile_gp.R           # ALD quantile GP + Gauss reference (intervals, posterior SE, grids)
    21_quantile_gp_cov.R       # same + covariates
    22_quantile_gpboost.R      # quantile GPBoost (Gaussian predictive quantiles; ALD option)
    23_quantile_gpboost_cov.R  # same + covariates
  3_elements/
    30_elements.R              # Cu from co-located E-spec elements: GP+linear vs boosting vs GPBoost (CV only)
  4_kmeans_cv/
    40_kmeans_cv.R             # k-means CV vs random CV, all mean + quantile models
  5_conformal/
    50_quantile_uacqr.R        # ALD quantile GP / GPBoost: raw vs CQR vs uncertainty-aware CQR
                               #   (Nava & Sigrist 2026; needs 20)
  6_figures/
    60_gp_maps.R               # GP prediction / uncertainty / GP−IDW difference maps
    61_diagnostics.R           # full figure suite (cross-model + per-model + comparison figures)
    62_geologic_validation.R   # predicted Cu vs the independent interpretation shapefiles
  tools/
    nested_prefill.R           # optional: fill the nested-CV tuning cache in parallel sessions
  archive/                     # not part of the pipeline / report
    cv_sentinel_mean.R         # early GP + Sentinel-indices-in-the-mean check
    gp_kernelcov_ard.R         # GP with covariates in mean + ARD kernel (runs only if RUN_ARD)
    spatial_folds.R            # the former spatially buffered block CV (replaced by k-means CV)
functions/
  gp_helpers.R                 # metrics(), fit_gp(), make_X(), resolve_matern_shape(), GPBoost configs, SHAP (shap_gpb / write_shap)
  build_grid.R                 # regular prediction grid at GRID_M metres, masked to the quadrangle
  idw.R                        # native inverse-distance-weighting predictor
  covariates.R                 # terrain + Sentinel (+ PCA) covariates: load/merge, standardise, X
  elements.R                   # co-located E-spec elements as features
  cv_folds.R                   # outer folds (random / k-means 10-fold), inner folds + calibration split of the same scheme
  tuning.R                     # nested CV: booster tuned inside every outer fold; cache in output/nested_tuning/
  rf.R                         # random forests (ranger): tuning, QRF, RF + GP residual kriging
data/
  raw/                         # raw case-study CSV (source of the target)
  processed/                   # copper_model.csv, folds, grid, IDW baseline, covariates
output/                        # generated, git-ignored; sorted by stage (mapping in R/0_data/00_setup.R)
  results/<stage>/             #   CSV / RDS, e.g. results/1_mean/gp_prediction_grid.csv
  figures/<stage>/             #   PNG,       e.g. figures/2_quantile/fig_quantile_scorecard_loconly.png
  nested_tuning/               #   cache of the nested-CV tuning
run_all.R                      # one entry point that runs the whole pipeline in order
```

Scripts write and read results only through `out_file("<name>")` and `fig_file("<name>")`;
the file name decides the stage folder. Files from an older layout are moved automatically
(`organize_output()` in `00_setup.R`).

## Data (in-repo)

All inputs live in `data/` (see `data/README.md`):

- `data/raw/golconda_espec_locality_25m.csv` — raw E-spec table (956 localities), source of the target.
- `data/processed/copper_model.csv` — 902 eligible localities, reproduced from raw by `01_prepare.R` and verified bit-for-bit against the demo.
- `data/processed/cv_folds.csv` — the CV folds of every model (`scheme` = random / kmeans, `rep_id`, `role`), written by `02_load_data.R`.
- `data/processed/split_membership.csv` — the IDW demo's 20 random 80/20 splits (only for the IDW check in `10_idw.R`).
- `data/processed/prediction_grid.csv` — the 100 m query grid (with IDW predictions).
- `data/processed/pooled_metrics.csv` — the IDW baseline metrics.
- `data/processed/sentinel_indices_at_localities.csv` — optional covariates for `X`.
- `data/processed/covariate_cu_correlations.csv` — Pearson/Spearman of each terrain + Sentinel
  covariate vs log10(Cu), written by `03_extract_covariates.R`.
- `data/processed/element_cu_correlations.csv` — Spearman (+ log-Pearson) of the co-located
  geochemical elements vs log10(Cu), written by `03_extract_covariates.R`.

Two figures accompany the covariate analysis (in `output/figures/0_data/`, written by `03`):
`fig_covariate_cu_correlation.png` (terrain + Sentinel vs Cu, Sentinel bands labelled by what they
measure, not `s2_01..s2_12`) and `fig_cu_predictor_contrast.png` (the strong co-located elements
V/Ni/Fe/Ag… vs the near-zero terrain/Sentinel covariates, Spearman, one scale).

Paths resolve relative to the project root, so open the project via its `.Rproj` file
(RStudio then sets the working directory correctly). The one-time verification in
`R/0_data/01_prepare.R` also reads the original demo file from `../../2_data/golconda_idw_demo/`.

## Feature attribution (SHAP)

The GPBoost models (15, 18, 30) explain their full-data fit with SHAP values (TreeSHAP,
`predict(..., predcontrib = TRUE)`) instead of LightGBM's split gain. For every locality the tree
prediction splits exactly into a baseline plus one SHAP value per feature (log10 Cu); the GP
posterior mean b(s) is reported as its own term next to them. Written as
`<model>_shap_importance.csv` (mean |SHAP| per term) and `<model>_shap_values.csv` (per locality);
`61_diagnostics.R` draws the importance bars (`fig12_gpboost_importance[_cov].png`) and the
dependence plots (`fig12_gpboost_shap_dependence[_cov].png`, `fig_elements_shap_dependence.png`).

## Run order

Open the project via its `.Rproj` file, then run the whole pipeline with one call:

```r
source("run_all.R")   # stages 0 -> 6 in order; toggles at the top skip whole stages
```

`run_all.R` has six toggles, each settable before `source()`: `RUN_COV_MODELS` (covariate
extraction and all covariate models), `RUN_ELEMENTS` (stage 3), `RUN_KMEANS_CV` (stage 4),
`RUN_CONFORMAL` (stage 5), `RUN_FIGURES` (stage 6) and `RUN_GEOVALID` (the geologic overlay). Individual scripts can also be `source()`d on their own from
the project root, e.g. `source("R/2_quantile/20_quantile_gp.R")`; each one re-sources
`R/0_data/02_load_data.R`. A few scripts have switches that can be set before `source()`, e.g.
`RUN_FAMILIES <- "gpboost"` for `50_quantile_uacqr.R` or `GEO_SURFACE <- "gp"` for
`62_geologic_validation.R`.

Requires `gpboost` and `ranger` (`install.packages(c("gpboost", "ranger"))`); `01_prepare.R` and the grid need `sf`,
the figures need `ggplot2` + `patchwork`, and `03_extract_covariates.R` needs `terra`. CRS
is EPSG:26911 (NAD83 / UTM 11N), coordinates scaled to km inside the code for
better-conditioned range parameters.
