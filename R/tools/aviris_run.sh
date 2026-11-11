#!/bin/bash -l
## aviris_run.sh -- the AVIRIS-5 covariate run (SPECTRAL_SOURCE = "aviris") on Euler for Cu and Fe, with the
## settings of the latest Sentinel run (Run C, ~/euler_el.sh, 26-31 Oct): FIX_NU = 0.5, 100 random tuning
## combinations for every booster (NUM_TRY_NESTED = NUM_TRY_QGPB = 100, the default), INNER_K = 10 (default),
## RUN_GEOVALID = FALSE, 64 cores and 5 GB per core, 96 h. Results: output_nu12_aviris/<el>/; the Sentinel
## results in output_nu12/ are only read (seed), never written.
##
## Usage, from the project root on Euler:
##   bash R/tools/aviris_run.sh              1 prep job (~15 min), then 1 job per element (Cu, Fe) after it
##   CPUS=128 bash R/tools/aviris_run.sh     more cores per element job (default 64, see below)
##   ELEMENTS="Fe" bash R/tools/aviris_run.sh   one element only
## Logs: logs/aviris_prep_<job>.log, logs/aviris_<el>_<job>.log (main), logs/aviris_<el>_50_<job>.log (step 50)
##
## prep job: copies the tuning cache and results of every model WITHOUT spectral covariates (location-only,
##   elements) from output_nu12/<el>/ (R/tools/seed_aviris_from_sentinel.R) -- identical models, so only the
##   *_cov models are tuned -- and extracts the AVIRIS covariate tables for Euler's grid (03; the mosaic is not
##   needed, the cached 10.7 m feature raster in data/processed/aviris/ is used).
## element job: everything that can run in parallel does, every worker single-threaded (as in Run C):
##   1. step 50 (UA-CQR CV; the slow part: Quantile GPBoost + cov is re-tuned, 13-17 h per fold in Run C) in
##      the background on (CPUS - 2) / 2 workers, maps postponed (MAP_FAMILIES = "none")
##   2. meanwhile nested_prefill (gpboost_cov / boost_cov / rf_cov folds, 2.6-8 h per fold in Run C) on the other
##      (CPUS - 2) / 2 workers, then run_all.R without 50, figures and the geologic overlay
##   3. when both are done: the step-50 maps (RUN_CV = FALSE; missing map grids are fitted, the cov map configuration
##      tuned with up to 16 threads; existing ones only redrawn), then the figures 60 + 61
## With 64 cores every fold that can run at the same time has its own worker (20 + 20 long folds, the short ones
## in between), so the wall time is set by the slowest folds (~1-1.5 days); more cores would mostly sit idle.
## Each R master gets its own PSOCK port (R_PARALLEL_PORT): with the same seed two masters on one node would
## otherwise pick the same port and the second cluster could not start (benchmark job 19821240).
## Re-submitting after a time-out resumes: finished prefill folds and step-50 jobs are cached, and a finished
## step-50 CV (results/5_conformal/quantile_gp_uacqr_metrics.csv) is not redone unless FORCE50=1.

ELS=(${ELEMENTS:-Cu Fe})
CPUS="${CPUS:-64}"
MODS="stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake"

if [ -z "$SLURM_JOB_ID" ]; then                      # ---- submit mode ----
  SELF="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
  cd "$(dirname "$SELF")/../.." || exit 1
  mkdir -p logs
  miss=0
  for f in data/processed/aviris/aviris_fit.rds data/processed/aviris/aviris_features_10m.tif \
           data/processed/aviris/aviris_features_10m.tif.def.rds \
           "../../2_data/golconda_idw_demo/data/raw/topographic derivatives/golconda_dem.tif"; do
    [ -f "$f" ] || { echo "missing: $f"; miss=1; }
  done
  for el in "${ELS[@]}"; do
    [ -d "output_nu12/$el/nested_tuning" ] || { echo "missing: output_nu12/$el/nested_tuning (Run C cache to seed from)"; miss=1; }
  done
  [ $miss -eq 0 ] || { echo "-> nothing submitted"; exit 1; }
  PREP=$(sbatch --parsable --job-name=aviris_prep --output="logs/aviris_prep_%j.log" --time=02:00:00 \
                --cpus-per-task=4 --mem-per-cpu=4G "$SELF" prep)
  echo "prep job $PREP"
  for el in "${ELS[@]}"; do
    J=$(sbatch --parsable --dependency=afterok:$PREP --job-name="aviris_$el" --output="logs/aviris_${el}_%j.log" \
               --time=96:00:00 --ntasks=1 --cpus-per-task=$CPUS --mem-per-cpu=5G "$SELF" element "$el")
    echo "$el job $J (starts after $PREP)"
  done
  squeue -u "$USER"
  exit 0
fi

## ---- job mode (working directory = project root, where the jobs were submitted) ----
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
module load $MODS
export R_LIBS_USER="$HOME/R/lib"
export SPECTRAL_SOURCE=aviris                        # 00_setup.R: AVIRIS covariates, output_nu12_aviris/ (workers inherit it)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NCPU="${SLURM_CPUS_PER_TASK:-64}"
ts() { date "+%Y-%m-%d %H:%M:%S"; }

case "$1" in
prep)
  echo "[aviris prep] start $(ts) on $(hostname)"
  for el in "${ELS[@]}"; do                          # as Run C: prepare the target if it is not there yet
    [ -f "data/processed/$el/model.csv" ] || Rscript -e "TARGET <- '$el'; source('R/0_data/01_prepare.R')" || exit 1
  done
  Rscript -e "FIX_NU <- 0.5; for (TARGET in c($(printf "'%s'," "${ELS[@]}" | sed 's/,$//'))) source('R/tools/seed_aviris_from_sentinel.R')" || exit 1
  for el in "${ELS[@]}"; do
    echo "[aviris prep] 03 for $el $(ts)"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; source('R/0_data/03_extract_covariates.R')" || exit 1
  done
  ## the tables must cover Euler's grid and carry the 26 covariates
  Rscript -e 'FIX_NU <- 0.5; TARGET <- "Cu"; source("R/0_data/02_load_data.R"); source("functions/build_grid.R")
              source("functions/covariates.R"); g <- add_cov_grid(build_grid(GRID_M)); l <- add_cov_localities(model)
              cat(sprintf("[aviris prep] %d covariates (7 terrain + %d spectral), grid %d cells (%d without spectral values), %d localities (%d without)\n",
                  length(COV_ALL), length(COV_SPECTRAL), nrow(g), sum(is.na(g$av_pc_01)), nrow(l), sum(is.na(l$av_pc_01))))
              stopifnot(length(COV_ALL) == 26L)' || exit 1
  echo "[aviris prep] done $(ts)" ;;

element)
  EL="$2"; OUTD="output_nu12_aviris/$EL"
  NW=$(( (NCPU - 2) / 2 )); [ $NW -lt 1 ] && NW=1
  NT=$(( NCPU < 16 ? NCPU : 16 ))
  PORT0=$(( 20000 + (SLURM_JOB_ID % 10000) * 3 ))
  R0="FIX_NU <- 0.5; TARGET <- '$EL'"
  echo "[aviris $EL] start $(ts) on $(hostname), $NCPU cores: $NW workers for step 50 + $NW for the prefill"

  ## 1. step 50 CV in the background
  PID50=""
  if [ -f "$OUTD/results/5_conformal/quantile_gp_uacqr_metrics.csv" ] && [ -z "$FORCE50" ]; then
    echo "[aviris $EL] step 50 CV already done -> skipped (FORCE50=1 to redo)"
  else
    R_PARALLEL_PORT=$(( PORT0 + 1 )) Rscript -e "$R0; N_WORKERS <- ${NW}L; MAP_FAMILIES <- 'none'; source('R/5_conformal/50_quantile_uacqr.R')" \
      > "logs/aviris_${EL}_50_${SLURM_JOB_ID}.log" 2>&1 &
    PID50=$!
    echo "[aviris $EL] step 50 running in the background (pid $PID50), log logs/aviris_${EL}_50_${SLURM_JOB_ID}.log"
  fi

  ## 2. prefill, then run_all without 50 / figures / geologic overlay; run_all is sequential, so it gets the
  ##    prefill's cores as threads (Run C: 1 thread) -- tuning budget and settings are unchanged
  echo "[aviris $EL] prefill $(ts)"
  R_PARALLEL_PORT=$PORT0 Rscript -e "$R0; N_WORKERS <- ${NW}L; source('R/tools/nested_prefill.R')"; RCP=$?
  if [ $RCP -eq 0 ]; then
    echo "[aviris $EL] run_all $(ts) ($NW threads)"
    OMP_NUM_THREADS=$NW Rscript -e "$R0; RUN_GEOVALID <- FALSE; RUN_CONFORMAL <- FALSE; RUN_FIGURES <- FALSE; TUNE_THREADS <- ${NW}L; RF_THREADS <- ${NW}L; source('run_all.R')"; RCA=$?
  else
    RCA=99; echo "[aviris $EL] prefill FAILED (rc $RCP) -> run_all skipped (it would tune the folds one after another)"
  fi

  ## 3. wait for step 50, then its maps and the figures
  RC50=0
  if [ -n "$PID50" ]; then echo "[aviris $EL] waiting for step 50 $(ts)"; wait $PID50; RC50=$?; fi
  echo "[aviris $EL] step 50 maps $(ts)"
  OMP_NUM_THREADS=$NT R_PARALLEL_PORT=$(( PORT0 + 2 )) Rscript -e "$R0; RUN_CV <- FALSE; TUNE_THREADS <- ${NT}L; source('R/5_conformal/50_quantile_uacqr.R')"; RCM=$?
  echo "[aviris $EL] figures $(ts)"
  Rscript -e "$R0; source('R/6_figures/60_gp_maps.R')"; RCF1=$?
  Rscript -e "$R0; source('R/6_figures/61_diagnostics.R')"; RCF2=$?
  echo "[aviris $EL] done $(ts) | return codes: prefill $RCP, run_all $RCA, step 50 CV $RC50, maps $RCM, figures $RCF1/$RCF2"
  [ $RCP -eq 0 ] && [ $RCA -eq 0 ] && [ $RC50 -eq 0 ] && [ $RCM -eq 0 ] && [ $RCF1 -eq 0 ] && [ $RCF2 -eq 0 ] || exit 1 ;;

*) echo "usage: bash R/tools/aviris_run.sh   (submits itself; job modes: prep | element <el>)"; exit 1 ;;
esac
