#!/bin/bash -l
## allcov_run.sh -- the ALL-COVARIATES design of the tree models (COV_FEATURES = "all", 00_setup.R) on Euler, for
## both sensors (Sentinel, AVIRIS) and Cu + Fe, with the settings of Run C / aviris_run.sh (FIX_NU = 0.5, 100 tuning
## draws, INNER_K = 10, RUN_GEOVALID = FALSE, 64 cores and 5 GB per core, 96 h). In this design the trees of
## GPBoost + cov, Boosting + cov, RF (+ GP) + cov and the quantile GPBoost + cov see every covariate instead of
## 3 covariate PCs. Results: output_nu12_allcov/<el>/ (Sentinel) and output_nu12_aviris_allcov/<el>/ (AVIRIS);
## the "pca" runs in output_nu12/ and output_nu12_aviris/ are only read (seed) -- except for the kmeans40 jobs.
##
## Usage, from the project root on Euler:
##   bash R/tools/allcov_run.sh                        1 prep job, then 1 job per sensor x element (4), + 4 kmeans40 jobs
##   SOURCES="aviris" ELEMENTS="Fe" bash R/tools/allcov_run.sh    a subset
##   CPUS=128 bash R/tools/allcov_run.sh               more cores per element job (default 64)
##   SKIP_K40=1 bash R/tools/allcov_run.sh             without the kmeans40 jobs
##   MAIN_ONLY=1 SOURCES="aviris" ELEMENTS="Fe" bash R/tools/allcov_run.sh
##                                                     only steps 2-4 of the element job (32 cores), no prep job, no step-50
##                                                     CV: for an element job whose run_all stopped while its step-50 CV
##                                                     is still running (or done). Log: logs/allcov_<sensor>_<el>_main_<job>.log
## Logs: logs/allcov_prep_<job>.log, logs/allcov_<sensor>_<el>_<job>.log (main), logs/allcov_<sensor>_<el>_50_<job>.log
##       (step 50 CV), logs/allcov_k40_<sensor>_<el>_<job>.log
##
## prep job (minutes): R/tools/seed_allcov.R copies, per sensor, the tuning cache and results of every model that does
##   not depend on the tree features (location-only, elements) from the sensor's "pca" run, and the fold configs of
##   GPBoost + cov (all) as those of GPBoost + cov -- so only Boosting + cov, RF + cov and the quantile GPBoost + cov
##   are tuned.
## element job (as aviris_run.sh, every worker single-threaded):
##   1. step 50 (UA-CQR CV; Quantile GPBoost + cov is re-tuned on all covariates) in the background on (CPUS - 2) / 2 workers
##   2. meanwhile nested_prefill (boost_cov, rf_cov folds) on the other (CPUS - 2) / 2 workers, then run_all.R without
##      50, figures and the geologic overlay
##   3. then, while the step-50 CV is still running: the step-50 maps (RUN_CV = FALSE; the cov map configuration is
##      tuned with up to 16 threads) -- they need the grids of run_all, not the CV
##   4. when the CV is done: figures 60 + 61
## kmeans40 jobs (about 1-2 h, 8 cores): re-run 40 in the "pca" folders output_nu12/ and output_nu12_aviris/. All fold
##   configs are cached, so the numbers are reproduced; new are kmeans_cv_heldout_predictions.csv and
##   kmeans_cv_quantile_heldout_predictions.csv (every held-out prediction), needed for paired tests against the
##   all-covariates runs and for GPBoost + cov (all) of those folders.
## Each R master gets its own PSOCK port (R_PARALLEL_PORT), as in aviris_run.sh. Re-submitting after a time-out
## resumes: finished folds are cached, and a finished step-50 CV is not redone unless FORCE50=1.

SRCS=(${SOURCES:-sentinel aviris})
ELS=(${ELEMENTS:-Cu Fe})
CPUS_USER="$CPUS"; CPUS="${CPUS:-64}"
MODS="stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake"
base_of() { if [ "$1" = aviris ]; then echo output_nu12_aviris; else echo output_nu12; fi; }   # the "pca" run of a sensor
tag_of()  { if [ "$1" = aviris ]; then echo _aviris; fi; }                                     # covariate table tag

if [ -z "$SLURM_JOB_ID" ]; then                      # ---- submit mode ----
  SELF="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
  cd "$(dirname "$SELF")/../.." || exit 1
  mkdir -p logs
  miss=0
  for src in "${SRCS[@]}"; do
    case "$src" in sentinel|aviris) ;; *) echo "unknown sensor: $src (sentinel | aviris)"; miss=1 ;; esac
    for f in "data/processed/covariates$(tag_of "$src")_at_localities.csv" "data/processed/covariates$(tag_of "$src")_at_grid.csv"; do
      [ -f "$f" ] || { echo "missing: $f"; miss=1; }
    done
    for el in "${ELS[@]}"; do
      [ -d "$(base_of "$src")/$el/nested_tuning" ] || { echo "missing: $(base_of "$src")/$el/nested_tuning (the \"pca\" run to seed from)"; miss=1; }
    done
  done
  [ $miss -eq 0 ] || { echo "-> nothing submitted"; exit 1; }
  if [ -n "$MAIN_ONLY" ]; then                       # the main half only; nothing is seeded, the step-50 CV is not touched
    for src in "${SRCS[@]}"; do for el in "${ELS[@]}"; do
      J=$(sbatch --parsable --job-name="am_${src:0:2}_$el" --output="logs/allcov_${src}_${el}_main_%j.log" \
                 --time=48:00:00 --ntasks=1 --cpus-per-task="${CPUS_USER:-32}" --mem-per-cpu=5G "$SELF" element "$src" "$el" main)
      echo "$src $el: main-half job $J (prefill, run_all, step-50 maps, figures; no step-50 CV)"
    done; done
    squeue -u "$USER"
    exit 0
  fi
  PREP=$(sbatch --parsable --job-name=allcov_prep --output="logs/allcov_prep_%j.log" --time=01:00:00 \
                --cpus-per-task=2 --mem-per-cpu=4G "$SELF" prep)
  echo "prep job $PREP"
  for src in "${SRCS[@]}"; do for el in "${ELS[@]}"; do
    J=$(sbatch --parsable --dependency=afterok:$PREP --job-name="ac_${src:0:2}_$el" --output="logs/allcov_${src}_${el}_%j.log" \
               --time=96:00:00 --ntasks=1 --cpus-per-task=$CPUS --mem-per-cpu=5G "$SELF" element "$src" "$el")
    echo "$src $el: job $J (starts after $PREP)"
    if [ -z "$SKIP_K40" ]; then
      K=$(sbatch --parsable --job-name="k40_${src:0:2}_$el" --output="logs/allcov_k40_${src}_${el}_%j.log" \
                 --time=12:00:00 --ntasks=1 --cpus-per-task=8 --mem-per-cpu=4G "$SELF" kmeans40 "$src" "$el")
      echo "$src $el: kmeans40 job $K (\"pca\" folder $(base_of "$src")/$el)"
    fi
  done; done
  squeue -u "$USER"
  exit 0
fi

## ---- job mode (working directory = project root, where the jobs were submitted) ----
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
module load $MODS
export R_LIBS_USER="$HOME/R/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NCPU="${SLURM_CPUS_PER_TASK:-64}"
ts() { date "+%Y-%m-%d %H:%M:%S"; }

case "$1" in
prep)
  export COV_FEATURES=all                            # 00_setup.R: output..._allcov/ (workers inherit it)
  echo "[allcov prep] start $(ts) on $(hostname)"
  for src in "${SRCS[@]}"; do
    SPECTRAL_SOURCE="$src" Rscript -e "FIX_NU <- 0.5; for (TARGET in c($(printf "'%s'," "${ELS[@]}" | sed 's/,$//'))) source('R/tools/seed_allcov.R')" || exit 1
    for el in "${ELS[@]}"; do                        # the run folder, the design and the seeded GPBoost + cov
      SPECTRAL_SOURCE="$src" Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; source('R/0_data/02_load_data.R'); source('functions/covariates.R')
        n <- length(list.files(file.path(OUT_DIR, 'nested_tuning'), '^gpboost_cov_(random|kmeans)_rep'))
        f <- out_file('gpboost_cov_config.rds')
        cat(sprintf('[allcov prep] %s %s -> %s | COV_FEATURES = %s, %d covariates | GPBoost + cov fold configs seeded: %d / 20 | full-data config: %s\n',
            SPECTRAL_SOURCE, TARGET, file.path(basename(OUT_BASE), TARGET), COV_FEATURES, length(COV_ALL), n,
            if (file.exists(f)) paste('features =', readRDS(f)\$features) else 'none (18 tunes it)'))
        stopifnot(grepl('_allcov\$', basename(OUT_BASE)), identical(COV_FEATURES, 'all'))" || exit 1
    done
  done
  echo "[allcov prep] done $(ts)" ;;

element)
  SRC="$2"; EL="$3"; MAIN="$4"                       # MAIN = "main": steps 2-4 only (MAIN_ONLY=1)
  export SPECTRAL_SOURCE="$SRC" COV_FEATURES=all     # 00_setup.R: sensor + all-covariates design (workers inherit both)
  OUTD="$(base_of "$SRC")_allcov/$EL"; L="logs/allcov_${SRC}_${EL}"
  NW=$(( (NCPU - 2) / 2 )); [ "$MAIN" = main ] && NW=$(( NCPU - 2 )); [ $NW -lt 1 ] && NW=1
  NT=$(( NW < 16 ? NW : 16 ))
  PORT0=$(( 20000 + (SLURM_JOB_ID % 10000) * 3 ))
  R0="FIX_NU <- 0.5; TARGET <- '$EL'"
  if [ "$MAIN" = main ]; then echo "[allcov $SRC $EL] start $(ts) on $(hostname), $NCPU cores, main half only ($NW threads) -> $OUTD"
  else echo "[allcov $SRC $EL] start $(ts) on $(hostname), $NCPU cores: $NW workers for step 50 + $NW for the prefill -> $OUTD"; fi

  ## 1. step 50 CV in the background
  PID50=""
  if [ "$MAIN" = main ]; then
    echo "[allcov $SRC $EL] main half only: the step 50 CV is left to the other job"
  elif [ -f "$OUTD/results/5_conformal/quantile_gp_uacqr_metrics.csv" ] && [ -z "$FORCE50" ]; then
    echo "[allcov $SRC $EL] step 50 CV already done -> skipped (FORCE50=1 to redo)"
  else
    R_PARALLEL_PORT=$(( PORT0 + 1 )) Rscript -e "$R0; N_WORKERS <- ${NW}L; MAP_FAMILIES <- 'none'; source('R/5_conformal/50_quantile_uacqr.R')" \
      > "${L}_50_${SLURM_JOB_ID}.log" 2>&1 &
    PID50=$!
    echo "[allcov $SRC $EL] step 50 CV running in the background (pid $PID50), log ${L}_50_${SLURM_JOB_ID}.log"
  fi

  ## 2. prefill, then run_all without 50 / figures / geologic overlay (run_all is sequential: the prefill's cores as threads)
  echo "[allcov $SRC $EL] prefill $(ts)"
  R_PARALLEL_PORT=$PORT0 Rscript -e "$R0; N_WORKERS <- ${NW}L; source('R/tools/nested_prefill.R')"; RCP=$?
  if [ $RCP -eq 0 ]; then
    echo "[allcov $SRC $EL] run_all $(ts) ($NW threads)"
    OMP_NUM_THREADS=$NW Rscript -e "$R0; RUN_GEOVALID <- FALSE; RUN_CONFORMAL <- FALSE; RUN_FIGURES <- FALSE; TUNE_THREADS <- ${NW}L; RF_THREADS <- ${NW}L; source('run_all.R')"; RCA=$?
  else
    RCA=99; echo "[allcov $SRC $EL] prefill FAILED (rc $RCP) -> run_all skipped (it would tune the folds one after another)"
  fi

  ## 3. step-50 maps next to the still running CV (they need the grids of run_all, not the CV)
  RCM=99
  if [ $RCA -eq 0 ]; then
    echo "[allcov $SRC $EL] step 50 maps $(ts) ($NT threads)"
    OMP_NUM_THREADS=$NT R_PARALLEL_PORT=$(( PORT0 + 2 )) Rscript -e "$R0; RUN_CV <- FALSE; TUNE_THREADS <- ${NT}L; source('R/5_conformal/50_quantile_uacqr.R')"; RCM=$?
  else
    echo "[allcov $SRC $EL] run_all not finished (rc $RCA) -> step 50 maps skipped"
  fi

  ## 4. wait for the step-50 CV, then the figures
  RC50=0
  if [ -n "$PID50" ]; then echo "[allcov $SRC $EL] waiting for the step 50 CV $(ts)"; wait $PID50; RC50=$?; fi
  if [ "$MAIN" = main ] && [ ! -f "$OUTD/results/5_conformal/quantile_gp_uacqr_metrics.csv" ]; then
    RCF1=0; RCF2=0; echo "[allcov $SRC $EL] step 50 CV not finished yet -> figures left to the job that runs it"
  else
    echo "[allcov $SRC $EL] figures $(ts)"
    Rscript -e "$R0; source('R/6_figures/60_gp_maps.R')"; RCF1=$?
    Rscript -e "$R0; source('R/6_figures/61_diagnostics.R')"; RCF2=$?
  fi
  echo "[allcov $SRC $EL] done $(ts) | return codes: prefill $RCP, run_all $RCA, step 50 CV $RC50, maps $RCM, figures $RCF1/$RCF2"
  [ $RCP -eq 0 ] && [ $RCA -eq 0 ] && [ $RC50 -eq 0 ] && [ $RCM -eq 0 ] && [ $RCF1 -eq 0 ] && [ $RCF2 -eq 0 ] || exit 1 ;;

kmeans40)                                            # the "pca" folder of a sensor: 40 again, for the held-out predictions
  SRC="$2"; EL="$3"
  export SPECTRAL_SOURCE="$SRC"; unset COV_FEATURES
  echo "[allcov k40 $SRC $EL] start $(ts) on $(hostname), $NCPU threads -> $(base_of "$SRC")/$EL"
  OMP_NUM_THREADS=$NCPU Rscript -e "FIX_NU <- 0.5; TARGET <- '$EL'; TUNE_THREADS <- ${NCPU}L; RF_THREADS <- ${NCPU}L; source('R/4_kmeans_cv/40_kmeans_cv.R')"; RC=$?
  echo "[allcov k40 $SRC $EL] done $(ts), rc $RC"; exit $RC ;;

*) echo "usage: bash R/tools/allcov_run.sh   (submits itself; job modes: prep | element <sensor> <el> | kmeans40 <sensor> <el>)"; exit 1 ;;
esac
