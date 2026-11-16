#!/bin/bash -l
## elcov_run.sh -- the ELEMENT models with the covariates added (ELEMENTS_COV = TRUE, functions/elements.R) on Euler,
## for both sensors (Sentinel, AVIRIS) and Cu + Fe: do the terrain + spectral covariates add anything once the
## chemistry of the same sample is known? All six element mean models (Linear, GP, Boosting, GPBoost, RF, RF + GP,
## each + elements) and their intervals of 30 / 40, random and k-means CV, same settings as every other run
## (FIX_NU = 0.5, 100 tuning draws, INNER_K = 10). The covariates enter as all single covariates (24 / 26).
## Results: output_nu12_elcov/<el>/ (Sentinel) and output_nu12_aviris_elcov/<el>/ (AVIRIS). In these folders the
## models keep their names ("GPBoost + elements", files elements_*): the folder says that the covariates are in.
## Nothing else is written; other runs can go on in parallel (own folders, own PSOCK ports).
##
## Usage, from the project root on Euler:
##   bash R/tools/elcov_run.sh                         1 job per sensor x element (4)
##   SOURCES="aviris" ELEMENTS="Fe" bash R/tools/elcov_run.sh     a subset
##   CPUS=48 bash R/tools/elcov_run.sh                 more cores per job (default 24: 20 slow GPBoost folds + 2 workers for the rest)
## Logs: logs/elcov_<sensor>_<el>_<job>.log
##
## Each job: 1. nested_prefill for gpboost_elements, boost_elements, rf_elements (20 folds each, CPUS - 2 workers,
##              one thread each; GPBoost + elements took up to 13 h per fold without the covariates)
##           2. 30 (random CV of GP / Boosting / GPBoost + elements, full-data fit + SHAP, intervals)
##           3. 40 with KM_ONLY = the element models + the GP as reference (40's interval figure needs "GP (Gauss)"):
##              all six models and their intervals under random and k-means CV, with
##              kmeans_cv_heldout_predictions.csv for the paired tests against the runs without covariates
## Re-submitting after a time-out resumes from the cached folds.
## Afterwards: Rscript R/tools/compare_elcov.R   (elements only vs elements + covariates, paired, both CV schemes)

SRCS=(${SOURCES:-sentinel aviris})
ELS=(${ELEMENTS:-Cu Fe})
CPUS="${CPUS:-24}"
MODS="stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake"
base_of() { if [ "$1" = aviris ]; then echo output_nu12_aviris; else echo output_nu12; fi; }
tag_of()  { if [ "$1" = aviris ]; then echo _aviris; fi; }

if [ -z "$SLURM_JOB_ID" ]; then                      # ---- submit mode ----
  SELF="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
  cd "$(dirname "$SELF")/../.." || exit 1
  mkdir -p logs
  miss=0
  [ -f data/raw/golconda_espec_locality_25m.csv ] || { echo "missing: data/raw/golconda_espec_locality_25m.csv (the elements)"; miss=1; }
  for src in "${SRCS[@]}"; do
    case "$src" in sentinel|aviris) ;; *) echo "unknown sensor: $src (sentinel | aviris)"; miss=1 ;; esac
    f="data/processed/covariates$(tag_of "$src")_at_localities.csv"; [ -f "$f" ] || { echo "missing: $f"; miss=1; }
  done
  for el in "${ELS[@]}"; do [ -f "data/processed/$el/model.csv" ] || { echo "missing: data/processed/$el/model.csv (01_prepare.R)"; miss=1; }; done
  [ $miss -eq 0 ] || { echo "-> nothing submitted"; exit 1; }
  for src in "${SRCS[@]}"; do for el in "${ELS[@]}"; do
    J=$(sbatch --parsable --job-name="ec_${src:0:2}_$el" --output="logs/elcov_${src}_${el}_%j.log" \
               --time=72:00:00 --ntasks=1 --cpus-per-task=$CPUS --mem-per-cpu=5G "$SELF" run "$src" "$el")
    echo "$src $el: job $J -> $(base_of "$src")_elcov/$el"
  done; done
  squeue -u "$USER"
  exit 0
fi

## ---- job mode (working directory = project root, where the jobs were submitted) ----
[ "$1" = run ] || { echo "usage: bash R/tools/elcov_run.sh   (submits itself; job mode: run <sensor> <el>)"; exit 1; }
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
module load $MODS
export R_LIBS_USER="$HOME/R/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
SRC="$2"; EL="$3"
export SPECTRAL_SOURCE="$SRC" OUT_SUFFIX=elcov ELEMENTS_COV=TRUE   # 00_setup.R / elements.R; the workers inherit all three
unset COV_FEATURES                                                # the element models take every covariate themselves
NCPU="${SLURM_CPUS_PER_TASK:-24}"
NW=$(( NCPU - 2 )); [ $NW -lt 1 ] && NW=1
PORT0=$(( 20000 + (SLURM_JOB_ID % 10000) * 3 ))
R0="FIX_NU <- 0.5; TARGET <- '$EL'"
ts() { date "+%Y-%m-%d %H:%M:%S"; }
echo "[elcov $SRC $EL] start $(ts) on $(hostname), $NCPU cores, $NW prefill workers -> $(base_of "$SRC")_elcov/$EL"

echo "[elcov $SRC $EL] prefill $(ts)"
R_PARALLEL_PORT=$PORT0 Rscript -e "$R0; N_WORKERS <- ${NW}L; PREFILL_MODELS <- c('gpboost_elements', 'boost_elements', 'rf_elements'); source('R/tools/nested_prefill.R')"; RCP=$?
RC30=99; RC40=99
if [ $RCP -eq 0 ]; then
  echo "[elcov $SRC $EL] step 30 $(ts) ($NCPU threads)"
  OMP_NUM_THREADS=$NCPU Rscript -e "$R0; TUNE_THREADS <- ${NCPU}L; source('R/3_elements/30_elements.R')"; RC30=$?
else
  echo "[elcov $SRC $EL] prefill FAILED (rc $RCP) -> 30 and 40 skipped (they would tune the folds one after another)"
fi
if [ $RC30 -eq 0 ]; then
  echo "[elcov $SRC $EL] step 40, element models $(ts)"
  OMP_NUM_THREADS=$NCPU Rscript -e "$R0; KM_ONLY <- 'elements|^GP\$|^GP [(]Gauss[)]\$'; TUNE_THREADS <- ${NCPU}L; RF_THREADS <- ${NCPU}L; source('R/4_kmeans_cv/40_kmeans_cv.R')"; RC40=$?
fi
echo "[elcov $SRC $EL] done $(ts) | return codes: prefill $RCP, step 30 $RC30, step 40 $RC40"
[ $RCP -eq 0 ] && [ $RC30 -eq 0 ] && [ $RC40 -eq 0 ] || exit 1
