# Results: where everything is and what it shows

State: 17 Nov 2026. All runs below: Matérn ν = 1/2, 100 tuning draws per fold, random 10-fold CV (interpolation)
and k-means 10-fold CV (extrapolation into unsampled areas), Cu and Fe, run on Euler. Errors are RMSE on the
log10 scale; lower is better. How the pipeline works and what every file contains: `README.md`.

## 1. Result folders

Each folder is one complete run of the pipeline. The folder name says which covariates the models saw.

| Folder | Spectral covariates | What the tree models see | Purpose |
|---|---|---|---|
| `output_nu12/` | Sentinel-2 (24 with terrain) | coordinates + 3 PCs of the covariates | reference run; also Ca and Ni; sampling design (stage 7) |
| `output_nu12_aviris/` | AVIRIS (26 with terrain) | coordinates + 3 PCs of the covariates | first AVIRIS run; sampling design with AVIRIS |
| `output_nu12_allcov/` | Sentinel-2 | coordinates + every covariate | all-covariates design |
| `output_nu12_aviris_allcov/` | AVIRIS | coordinates + every covariate | all-covariates design |
| `output_nu12_elcov/` | Sentinel-2 | co-located elements + every covariate | do covariates help once the chemistry is known? |
| `output_nu12_aviris_elcov/` | AVIRIS | co-located elements + every covariate | same question with AVIRIS |
| `output_nu12_comparison/` | | | comparisons between the folders above (section 3) |

- Model names do not repeat the folder's design. "GPBoost + cov" in an `_allcov` folder is the model with every
  covariate; "RF + elements" in an `_elcov` folder is elements + covariates. Models without covariates
  (GP, GPBoost, RF on coordinates; element models) are identical in the 3-PC and `_allcov` folders.
- `output_nu12/` and `output_nu12_aviris/` also hold "GPBoost + cov (all)", the first all-covariates model (15 Nov).
- `output/`, `output_nu32/`, `_old_Cu_run/`: earlier Cu-only runs in the old layout. Not used here.
- `_archives/`: the archives downloaded from Euler.
- All `output*` folders are generated and git-ignored. On Euler the same folders are in the project folder.

## 2. Inside a result folder

`<element>/results/<stage>/` holds tables, `<element>/figures/<stage>/` figures, `<element>/nested_tuning/` the
cached tuning results of every fold.

| Stage | Content |
|---|---|
| `0_data` (figures only) | overview of the data, CV folds, covariates |
| `1_mean` | mean models under random CV, prediction grids for the maps, SHAP of GPBoost |
| `2_quantile` | quantile (interval) models under random CV |
| `3_elements` | models that use the co-located elements |
| `4_kmeans_cv` | every model under random and k-means CV: `kmeans_cv_metrics.csv`, `kmeans_cv_quantile_metrics.csv`, and the prediction for every held-out locality (`*_heldout_predictions.csv`) |
| `5_conformal` | conformal 50 % intervals (UA-CQR): CV scores `quantile_gp_uacqr_metrics.csv`, interval maps |
| `7_design` | where to sample next (ALC): designs, stability, benchmark, campaign size, simulation study |

## 3. Which file answers which question

| Question | File in `output_nu12_comparison/` | Made by |
|---|---|---|
| How good is each model, per sensor and design? | `rmse_overview.csv` | `R/tools/compare_sensors.R` |
| Is AVIRIS better than Sentinel? All covariates better than 3 PCs? Covariates better than location only? | `paired_tests.csv` | `R/tools/compare_sensors.R` |
| Do covariates add anything once the elements of the sample are known? | `elements_vs_elements_cov.csv` | `R/tools/compare_elcov.R` |
| Does the sensor change where we would sample next? | `alc_sensors.csv`, `alc_designs_sentinel_vs_aviris.png` | `R/tools/compare_alc_sensors.R` |

Each script is run from the project root (`Rscript R/tools/compare_sensors.R`) and only reads results. The tests
are paired on the same held-out localities, with the standard error clustered by fold (9 degrees of freedom) and
no correction for multiple testing.

Other things to look up, per folder and element: maps in `figures/1_mean/` and `figures/5_conformal/`; SHAP in
`results/1_mean/gpboost_cov*_shap_importance.csv` and the `fig12_*` figures, with the SHAP dependence of every
covariate of the all-covariates GPBoost in `figures/1_mean/fig12_gpboost_shap_dependence_all_covall.png`
(`output_nu12/` for Sentinel, `output_nu12_aviris/` for AVIRIS); the proposed sample points in
`results/7_design/alc_design_points.csv` and `figures/7_design/`.

## 4. Findings so far

Mean models with every covariate in the trees, RMSE random / k-means CV:

| Model | Cu, Sentinel | Cu, AVIRIS | Fe, Sentinel | Fe, AVIRIS |
|---|---|---|---|---|
| GPBoost + cov | 0.633 / 0.689 | 0.628 / 0.677 | 0.529 / 0.554 | 0.524 / 0.550 |
| Boosting + cov | 0.663 / 0.700 | 0.658 / 0.684 | 0.539 / 0.548 | 0.542 / 0.551 |
| RF + cov | 0.671 / 0.703 | 0.661 / 0.686 | 0.537 / 0.547 | 0.534 / 0.541 |
| RF + GP + cov | 0.643 / 0.697 | 0.644 / 0.683 | 0.528 / 0.547 | 0.529 / 0.541 |
| GP, location only | 0.628 / 0.689 | same | 0.526 / 0.549 | same |
| RF + GP + elements (best element model) | 0.495 / 0.556 | same | 0.322 / 0.350 | same |

- Sensors: with every covariate in the trees, AVIRIS is better than Sentinel for Cu under k-means CV in all four
  tree models (0.012–0.017; significant for GPBoost, p = 0.035, and Boosting, p = 0.003). For Fe there is only a
  hint (forests 0.006, p = 0.05). Under random CV the differences are smaller (one of eight significant).
- Design: giving the trees every covariate instead of 3 PCs helps with AVIRIS (Cu, k-means CV: 0.020–0.033) and
  not with Sentinel. In the 3-PC design neither sensor is consistently better.
- Against location only: AVIRIS GPBoost + cov for Cu under k-means CV is the only covariate model that beats the
  location-only GP (0.677 vs 0.689, p = 0.049). The gain from covariates is in extrapolation, and it is small.
- Elements: once the chemistry of the same sample is known, the covariates of either sensor add nothing (0 of 48
  comparisons significantly better, 19 significantly worse).
- Sampling design: the map design (unsampled ground, about 1.2 km from samples and from each other) is the same
  for both sensors. The cutoff designs differ: with AVIRIS, 8 of the 20 Cu cut points lie more than 1 km from
  every Sentinel point, most of them in sparsely sampled ground, and these designs are less stable (best point
  within 300 m in 42–52 % of the refits, against 80–88 %).

## 5. Still open

- All-covariates run: conformal intervals, maps and figures are still running on Euler (`_allcov` folders).
- The cutoff for the cut / rich sampling designs is the 90th percentile of the localities, a placeholder.
