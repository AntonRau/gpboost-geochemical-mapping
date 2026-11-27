# Semester Project: Gaussian Process (linear mean) with GPBoost

Spatial prediction of copper (Cu, ppm) — and with the same pipeline iron (Fe), calcium (Ca) and
nickel (Ni), one run per element (`TARGET`, see *Several elements*) — in the Golconda quadrangle (Nevada) with a
Gaussian process regression model — a **Matérn GP on the coordinates plus a linear
fixed-effects mean** — fitted with [GPBoost](https://github.com/fabsig/GPBoost) in R:

```
y = X β + f(s) + ε ,   f ~ GP(0, Matérn) ,   ε ~ N(0, τ²)
```

**Where the results are and what they show: `RESULTS.md`** (result folders, which file answers which question,
findings so far).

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
    03_extract_covariates.R    # terrain (DEM) + spectral covariates at localities + grid (needs terra):
                               #   SPECTRAL_SOURCE = "sentinel" (12 indices + 5 PCA bands) | "aviris" (AVIRIS-5 spectral-shape PCs
                               #   + band depths, functions/spectral_aviris.R); covariate/element-vs-Cu correlation tables
    04_inspect_aviris.R        # first look at the AVIRIS-5 mosaic: header, bands, coverage, quicklook (not in run_all)
    05_check_aviris.R          # checks of the AVIRIS covariates: Sentinel cross-check, PCA, indices vs mapped geology (not in run_all)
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
                               #   mean, quantile regression forest / Gauss, residual conformal (nested CV; forest settings
                               #   validated on inner folds of the same scheme, as for boosting, since 19 Nov 2026)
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
                               #   (CV: cross-conformal t from 10 inner refits, CAL_METHOD = "cvplus", since 19 Nov 2026)
                               #   (Nava & Sigrist 2026; needs 20)
  6_figures/
    60_gp_maps.R               # GP prediction / uncertainty / GP−IDW difference maps
    61_diagnostics.R           # full figure suite (cross-model + per-model + comparison figures)
    63_compare_targets.R       # all elements side by side -> output/_comparison/
    62_geologic_validation.R   # predicted Cu vs the independent interpretation shapefiles
  7_design/                    # where to sample next: active learning (not run by run_all.R; see below)
    70_alc_design.R            # ALC sampling design: 3 weightings x 20 points, maps, bootstrap stability
    71_alc_benchmark.R         # retrospective benchmark of the strategies on hidden localities (one job per combo)
    72_alc_benchmark_figures.R # learning curves + summary of 71
    73_alc_campaign.R          # campaign-size curves: samples needed for a given reduction of the map variance
    74_alc_simulation.R        # simulation study: strategies scored against simulated truths (candidates anywhere)
    75_alc_simulation_figures.R # summaries + figures of 74 (called by 74)
  tools/
    nested_prefill.R           # optional: fill the nested-CV tuning cache in parallel sessions
    rf_innercv_run.sh          # Euler: re-tune the random forests on inner folds and redo 19c / 19d / 40 in every run folder
    uacqr_cvplus_run.sh        # Euler: step 50 with the cross-conformal calibration of the CV in every run folder
    alc.sh                     # Euler: tune the design model, run 70 - 75 as Slurm jobs
    seed_aviris_from_sentinel.R # copy cache + results of the non-covariate models into the AVIRIS run folder
    aviris_run.sh              # Euler: the AVIRIS run for Cu + Fe (seed + 03, then one Slurm job per element, Run C settings)
    seed_allcov.R              # copy cache + results of the models that do not depend on the tree features into an all-covariates run folder
    allcov_run.sh              # Euler: the all-covariates design (COV_FEATURES = "all") for both sensors, Cu + Fe
    elcov_run.sh               # Euler: the element models with the covariates added (ELEMENTS_COV), both sensors, Cu + Fe
    seamfix_rest_run.sh        # Euler: the 3-PC design and the element models + covariates with the seam-corrected AVIRIS tables, Cu + Fe
    compare_elcov.R            # elements only vs elements + covariates: paired tests per model and CV scheme, SHAP shares
    compare_sensors.R          # Sentinel vs AVIRIS, 3 PCs vs all covariates, covariates vs location only: RMSE overview + paired tests
    compare_alc_sensors.R      # stage 7 with both design models: GP parameters, designs, stability, campaign size, map
                               # (the three compare_* tools write to <prefix>_comparison/, see RESULTS.md)
  archive/                     # not part of the pipeline / report
    cv_sentinel_mean.R         # early GP + Sentinel-indices-in-the-mean check
    gp_kernelcov_ard.R         # GP with covariates in mean + ARD kernel (runs only if RUN_ARD)
    spatial_folds.R            # the former spatially buffered block CV (replaced by k-means CV)
functions/
  gp_helpers.R                 # metrics(), fit_gp(), make_X(), resolve_matern_shape(), GPBoost configs, SHAP (shap_gpb / write_shap)
  alc.R                        # stage 7: GP posterior covariance, ALC criterion (3 weights), greedy batch, ALM / maximin / random;
                               #   dense engine (alc_dense_*) for long campaigns and simulations; alc_grid_design(): the
                               #   conventional regular survey grid as reference design
  build_grid.R                 # regular prediction grid at GRID_M metres, masked to the quadrangle
  idw.R                        # native inverse-distance-weighting predictor
  covariates.R                 # terrain + spectral covariates (Sentinel or AVIRIS, SPECTRAL_SOURCE): load/merge, standardise, X, labels
  spectral_aviris.R            # AVIRIS-5 mosaic -> good bands, shape-normalised PCA, band-depth indices, feature raster, buffer / cell means
  elements.R                   # co-located E-spec elements as features
  cv_folds.R                   # outer folds (random / k-means 10-fold), inner folds + calibration split of the same scheme
  tuning.R                     # nested CV: booster tuned inside every outer fold; cache in output/<TARGET>/nested_tuning/
  rf.R                         # random forests (ranger): tuning, QRF, RF + GP residual kriging
data/
  raw/                         # raw case-study CSV (source of the target)
  processed/                   # shared: localities, grid, IDW demo files, covariates
    <TARGET>/                  #   per element: model.csv, audit.csv, cv_folds.csv, correlation tables
output/                        # generated, git-ignored (output_nu12/ etc. under FIX_NU)
  <TARGET>/                    #   one folder per element: Cu/, Fe/, Ca/, Ni/
    results/<stage>/           #     CSV / RDS, e.g. Fe/results/1_mean/gp_prediction_grid.csv
    figures/<stage>/           #     PNG,       e.g. Fe/figures/2_quantile/fig_quantile_scorecard_loconly.png
    nested_tuning/             #     cache of the nested-CV tuning
    run_all.log                #     console log (run_targets.R)
  _comparison/                 #   all elements side by side (63_compare_targets.R)
run_all.R                      # one entry point that runs the whole pipeline in order (one TARGET)
run_targets.R                  # run_all.R for several elements (fresh R process each) + 63
```

Scripts write and read results only through `out_file("<name>")` and `fig_file("<name>")`;
the file name decides the stage folder. Files from an older layout are moved automatically
(`organize_output()` in `00_setup.R`).

## Data (in-repo)

All inputs live in `data/` (see `data/README.md`):

- `data/raw/golconda_espec_locality_25m.csv` — raw E-spec table (956 localities), source of the target.
- `data/processed/<TARGET>/model.csv` — the eligible localities of the element (`CLUSTER_ID, X, Y, y_ppm, y_log10`;
  Cu 902, Fe 919, Ca 877, Ni 908), reproduced from raw by `01_prepare.R` (Cu verified bit-for-bit against the
  demo); `audit.csv` says for all 956 localities why each is kept or dropped. Fe and Ca are reported in
  percent and converted to ppm (1 % = 10,000 ppm), so `y_log10 = log10(ppm)` for every element.
- `data/processed/localities.csv` — all 948 localities inside the quadrangle (shared by the elements).
- `data/processed/<TARGET>/cv_folds.csv` — the CV folds of every model (`scheme` = random / kmeans, `rep_id`,
  `role`), written by `02_load_data.R`. The folds are drawn once on `localities.csv` and restricted to the
  element's localities, so a locality is in the same fold for every element.
- `data/processed/split_membership.csv` — the IDW demo's 20 random 80/20 splits (only for the IDW check in `10_idw.R`).
- `data/processed/prediction_grid.csv` — the 100 m query grid (with IDW predictions).
- `data/processed/pooled_metrics.csv` — the IDW baseline metrics.
- `data/processed/sentinel_indices_at_localities.csv` — optional covariates for `X`.
- `data/processed/covariates_at_localities.csv`, `covariates_at_grid.csv` — terrain + Sentinel covariates
  at all localities / grid cells, extracted once by `03_extract_covariates.R` and re-used by every element
  (`COV_REEXTRACT <- TRUE` forces a new extraction).
- `data/processed/<TARGET>/covariate_correlations.csv` — Pearson/Spearman of each terrain + Sentinel
  covariate vs log10(TARGET), written by `03_extract_covariates.R`.
- `data/processed/<TARGET>/element_correlations.csv` — Spearman (+ log-Pearson) of the co-located
  geochemical elements (all but the target) vs log10(TARGET), written by `03_extract_covariates.R`.

Two figures accompany the covariate analysis (in `output/<TARGET>/figures/0_data/`, written by `03`):
`fig_covariate_correlation.png` (terrain + Sentinel vs the target, Sentinel bands labelled by what they
measure, not `s2_01..s2_12`) and `fig_predictor_contrast.png` (the co-located elements vs the
terrain/Sentinel covariates, Spearman, one scale).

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
The default `+ cov` model only sees 3 covariate PCs, so its SHAP figures do not show single covariates. If
GPBoost + cov (all) was run (18 with `FEATURES <- "all"`, trees on every covariate), 61 also writes
`fig12_gpboost_{perf,surface,importance,shap_dependence}_covall.png`, with the covariates labelled by what
they measure and one dependence panel per covariate the trees use (up to 9).

## Stage 7: where to sample next (active learning)

`R/7_design/` answers the partners' question "where should the next samples go?" objectively. The
criterion is **ALC** (Cohn 1996; Seo et al. 2000; Gramacy 2020 ch. 6): the expected reduction of the
integrated latent variance of the GP part b(s) over the whole 100 m grid when one more sample is taken
at s. Because the posterior covariance of a Gaussian GP depends on the locations only, the gain of a
future sample is known before its assay exists, and a batch of 20 points is planned greedily (each chosen
point joins the design as a pseudo-observation). Three weightings of the grid cells give three designs:
`map` (w = 1, the best map everywhere), `cut` (w = P(wrong side of a cutoff c), delineation) and `rich`
(w = P(above c), rich ground). Design model: **GPBoost + cov (all)** = `18_gpboost_cov.R` with
`FEATURES <- "all"` (trees on all 24 covariates, model stem `gpboost_covall`, own config / cache / outputs,
scored by 40 as "GPBoost + cov (all)"). Cutoff: `ALC_CUTOFF_PPM`, default the 90th percentile of the
element's localities until the partners name a geological value. Candidates = all grid cells (replicates
allowed), integration = all cells (exact, blockwise; `functions/alc.R`).

```r
FIX_NU <- 0.5; TARGET <- "Cu"; FEATURES <- "all"; source("R/1_mean/18_gpboost_cov.R")   # tune the design model (nested CV)
FIX_NU <- 0.5; TARGET <- "Cu"; source("R/7_design/70_alc_design.R")                      # the 3 designs (+ bootstrap stability)
FIX_NU <- 0.5; TARGET <- "Cu"; BENCH_ALL <- TRUE; source("R/7_design/71_alc_benchmark.R")   # retrospective benchmark (hours)
FIX_NU <- 0.5; TARGET <- "Cu"; source("R/7_design/72_alc_benchmark_figures.R")           # learning curves
```

On Euler: `bash R/tools/alc.sh tune`, then `design` and `bench` (array of 120 jobs: Cu / Fe x 2 scenarios
x 5 seeds x 6 strategies), then `figs`. One ALC pass over the full grid is a 14,573 x 14,573 posterior
covariance (blockwise; ~210 s with a single-threaded BLAS such as R's reference BLAS on Euler and Windows).
On Linux the passes are split over `ALC_CORES` forked R workers (`alc.sh` sets it to the job's cores and
the BLAS / OpenMP threads to 1), ~30 s with 8 workers. So the design script with its 50 bootstrap draws
belongs on the cluster; a laptop run of the proposal alone is fine with `ALC_N_BOOT <- 0`. Outputs: `output[_nu12]/<TARGET>/results/7_design/alc_*.csv`,
`figures/7_design/fig_alc_*.png`.

Two follow-ups use only the outputs of 70 (`alc_design_pars.csv`, `alc_design_grid.csv`) and a second, "dense"
engine of `functions/alc.R` that keeps the posterior covariance of the whole grid in memory (1.7 GB for the 100 m
grid) and updates it point by point: a greedy step costs 0.3 s instead of a 30 - 200 s pass, with identical designs.

- **`73_alc_campaign.R`: how many samples does it take?** The designs of 70 continued to 1,500 points (ALC-map,
  ALM, maximin, random) and 200 points (cut, rich): mean latent variance of the map after n samples, the samples
  needed for a 5 / 10 / 25 / 50 % reduction, and the same on the predictive scale (latent + tau2), where the nugget
  is a floor. Exact expectations under the fitted model, no simulation and no model fit (under an hour on a laptop).
  `ALC_CUTOFF_PPM <- <ppm>` evaluates another cutoff without rerunning 70; the first 20 rows per design in
  `alc_campaign_points.csv` are then the cut / rich designs for it. `CAMP_REPLOT <- TRUE` redraws the figures
  from the CSVs of an earlier run in a minute.
- **The conventional survey as reference (in 73 and 74):** stations on a regular square lattice over the whole
  quadrangle (`alc_grid_design()`), laid out without a model. `grid` ignores the existing samples; `grid_infill`
  leaves out every station that has an existing sample within half the grid spacing (the best a regular grid can
  do with the data at hand). Lattices of different sizes are not nested, so 73 evaluates one lattice per size
  (`CAMP_GRID_N`, 20 ... 1,500 stations) and origin (`CAMP_N_GRID <- 10`): `alc_campaign_grid.csv`,
  `alc_campaign_grid_vs_alc.csv` (reduction of the grid next to ALC-map / maximin / random at the same n, and
  the ALC samples that reach the grid's reduction on the map, cut and rich objectives), `fig_alc_campaign_grid.png`.
  An earlier campaign gets the grids from `CAMP_REPLOT <- TRUE` (nothing else is recomputed; Euler:
  `bash R/tools/alc.sh grid`), an earlier simulation from `SIM_ADD <- c("grid", "grid_infill")` (only these are
  simulated and merged into `alc_sim_<world>.csv`; Euler: `bash R/tools/alc.sh sim_grid`; `alc_sim_paired_grid.csv` and `fig_alc_sim_vs_grid_<world>.png`
  compare every strategy with the grid). In 74 the lattice of 200 stations is sampled in random order over the
  batches, so only its last point is the complete grid.
- **`74_alc_simulation.R`: do the designs deliver on a known truth?** Strategies may sample any grid cell and are
  scored against a simulated latent field, in batches of 20 up to 200 samples. World "conditional": the truth is a
  draw from the posterior given the real assays (parameters known). World "refit": a synthetic field, the GP is
  refitted by maximum likelihood before every batch (`SIM_TRUE_NU <- 1.5` makes the truth smoother than the model
  assumes). All strategies see the same field and assay noise, so the comparison with random is paired
  (`75_alc_simulation_figures.R`, called at the end). Runs on the 200 m grid by default.

```r
FIX_NU <- 0.5; TARGET <- "Cu"; source("R/7_design/73_alc_campaign.R")      # campaign-size curves
FIX_NU <- 0.5; TARGET <- "Cu"; source("R/7_design/74_alc_simulation.R")    # simulation study + figures
```

On Euler: `bash R/tools/alc.sh campaign` and `bash R/tools/alc.sh sim` (about an hour each, 8 cores).

## Spectral covariates: Sentinel-2 or AVIRIS-5 (SPECTRAL_SOURCE)

`SPECTRAL_SOURCE` (00_setup.R; `"sentinel"` default, `"aviris"`) picks the remote-sensing product behind the `+ cov`
models; the 7 terrain covariates, the location-only models and the element models are the same in both. With
`"aviris"` the 424-band AVIRIS-5 mosaic (`2_data/AVIRIS5_Golconda/`, 10.7 m, EPSG:26911, 2025-08-08) is turned into
covariates by `functions/spectral_aviris.R`: water-vapour and edge bands dropped, vegetation (NDVI) and water (NDWI)
masked, every spectrum divided by its mean reflectance ("shape"), a PCA fitted on a regular sample of the mosaic
(`AV_N_PC` = 10 scores kept, loadings archived in `data/processed/aviris/`), plus albedo, NDVI, a ferric ratio, the
cellulose absorption index (dry vegetation) and continuum-removed band depths at 0.90, 2.165, 2.20, 2.25 and 2.335 um. The features are computed at 10.7 m and then
averaged over a 25 m buffer at each locality and over each 100 m cell of the grid (`covariates_aviris_at_*.csv`).
Everything of such a run goes to `output[_nu..]_aviris/`, so the Sentinel results stay untouched and the two can be
compared model by model.

```r
FIX_NU <- 0.5; SPECTRAL_SOURCE <- "aviris"; source("R/0_data/04_inspect_aviris.R")    # optional: look at the mosaic first
FIX_NU <- 0.5; SPECTRAL_SOURCE <- "aviris"; source("R/0_data/03_extract_covariates.R") # fit + feature raster + tables (minutes)
FIX_NU <- 0.5; SPECTRAL_SOURCE <- "aviris"; TARGET <- "Cu"; source("run_all.R")        # the whole pipeline with AVIRIS covariates
```

`R/0_data/05_check_aviris.R` verifies the covariate set before any model run: the AVIRIS NDVI and iron-oxide ratio
must agree with the independent Sentinel indices at the localities (r ≈ 0.8), the spectral-shape PCs are compared with the
band depths, and every depth is tabulated by geologic map unit and inside / outside the mapped alteration (the
held-out shapefiles are used only to check that an index behaves like its mineral, never for model choices).

Before the first AVIRIS run, `R/tools/seed_aviris_from_sentinel.R` copies the tuning cache and the results of the
models that do not see the spectral covariates (location-only and element models, identical in both runs) from
`output[_nu..]/<TARGET>/` into `output[_nu..]_aviris/<TARGET>/`, so only the `*_cov` models are re-tuned:

```r
FIX_NU <- 0.5; TARGET <- "Cu"; source("R/tools/seed_aviris_from_sentinel.R")
```

On Euler: `export SPECTRAL_SOURCE=aviris` before the Slurm scripts (the parallel workers read it from the environment).
The full AVIRIS run for Cu and Fe with the Run C settings (nu = 1/2, 100 tuning draws, 64 cores per element) is
`bash R/tools/aviris_run.sh` from the project root: a prep job seeds both targets and extracts the covariate tables
for Euler's grid (the mosaic is not needed there: 03 falls back to the cached feature raster in
`data/processed/aviris/`, copied from the PC), then one job per element runs step 50 in the background next to
`nested_prefill.R` + `run_all.R`, and the step-50 maps and the figures at the end. Logs in `logs/aviris_*`.

## Tree features of the covariate models (COV_FEATURES)

`COV_FEATURES` (00_setup.R, set before `source()` or as environment variable) decides what the trees of every
`+ cov` tree model see next to the coordinates: GPBoost + cov (18), Boosting + cov (19b), RF and RF + GP + cov (19c),
their grids (19d) and quantile versions (23, 40, 50, 51).

| `COV_FEATURES` | Tree features | Results in |
|---|---|---|
| `"pca"` (default) | the first 3 principal components of the standardised covariates (PCA on the training rows) | `output[_nu..]/`, `output[_nu..]_aviris/` |
| `"all"` | every covariate itself (24 with Sentinel, 26 with AVIRIS) | `output[_nu..]_allcov/`, `output[_nu..]_aviris_allcov/` |

The linear `+ cov` models (16, 19, 21) always use all covariates and do not depend on it. The two designs never share
a folder: `functions/covariates.R` stops if the saved `gpboost_cov_config.rds` of a folder was written with the other
design. Why it matters: the 3 PCs keep the directions of largest variance of the covariates, which carry no signal for
Cu or Fe, while single AVIRIS covariates do (GPBoost with all covariates: Cu k-means RMSE 0.677 vs 0.697 with 3 PCs).

```r
FIX_NU <- 0.5; SPECTRAL_SOURCE <- "aviris"; COV_FEATURES <- "all"; TARGET <- "Cu"
source("R/tools/seed_allcov.R")    # location-only / element models and GPBoost + cov (all) from the "pca" run
source("run_all.R")                # -> output_nu12_aviris_allcov/Cu/
```

On Euler `bash R/tools/allcov_run.sh` runs the design for both sensors and Cu + Fe (one job per sensor and element,
Run C settings; logs in `logs/allcov_*`) and re-runs 40 in the "pca" folders, so that every folder has the held-out
k-means predictions (`kmeans_cv_heldout_predictions.csv`, `kmeans_cv_quantile_heldout_predictions.csv`) for paired
tests between sensors and designs.

## Elements and covariates together (ELEMENTS_COV)

The element models (19, 19c, 30, 40, 50) use the coordinates and the co-located E-spec elements only. With
`ELEMENTS_COV <- TRUE` (or the environment variable) `elements_data()` (functions/elements.R) adds every terrain +
spectral covariate of the run's sensor to their features: raw for the trees, standardised for the linear means. No
other script changes, so every element model becomes "elements + covariates"; they keep their names and file names,
and the run must write to its own folder, `OUT_SUFFIX <- "elcov"` -> `output[_nu..][_aviris]_elcov/`
(`elements_data()` stops if switch and folder disagree). It answers whether the covariates add anything once the
chemistry of the same sample is known; like all element models it applies at sampled points only.

```r
FIX_NU <- 0.5; SPECTRAL_SOURCE <- "aviris"; OUT_SUFFIX <- "elcov"; ELEMENTS_COV <- TRUE; TARGET <- "Fe"
source("R/3_elements/30_elements.R")                           # random CV, SHAP of GPBoost + elements (+ covariates)
KM_ONLY <- "elements|^GP$|^GP [(]Gauss[)]$"                    # all six element models + the GP as reference
source("R/4_kmeans_cv/40_kmeans_cv.R")                         # random + k-means CV, mean models and intervals
```

In a new folder 40 needs the GP reference in `KM_ONLY` (its last figure compares the element intervals with
"GP (Gauss)"). On Euler: `bash R/tools/elcov_run.sh` (one job per sensor and element; logs in `logs/elcov_*`), then
`Rscript R/tools/compare_elcov.R` for the paired comparison with the element models without covariates.

## Several elements (TARGET)

`TARGET` (00_setup.R) picks the modelled element: `Cu` (default), `Fe`, `Ca` or `Ni`. Everything
target-specific goes to its own folders, `data/processed/<TARGET>/` and `output/<TARGET>/` (results,
figures, tuning cache), so the elements never overwrite each other. In the co-located elements models
the target is removed from the features and the other elements (incl. Cu) are used.

```r
TARGET <- "Fe"; source("run_all.R")             # one element
source("run_targets.R")                         # Cu, Fe, Ca, Ni one after another + comparison
TARGETS_RUN <- c("Fe", "Ni"); source("run_targets.R")   # a subset
```

`run_targets.R` starts every element as a fresh R process (`Rscript`), logs it to
`output/<TARGET>/run_all.log`, passes on `FIX_NU`, `NUM_TRY_*`, `INNER_K`, `GP_APPROX` and the
`RUN_*` toggles, and finally runs `R/6_figures/63_compare_targets.R`, which writes
`output/_comparison/` (pooled RMSE, k-means vs random CV and the quantile scorecard per model and
element; the figures use errors relative to each element's sd of log10 values).
A results folder from before this layout (`output/results`, `figures`, `nested_tuning`) is moved
to `output/Cu/` automatically.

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
