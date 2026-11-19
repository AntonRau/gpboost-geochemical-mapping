#!/bin/bash -l
## rf_innercv_run.sh -- re-tune the RANDOM FORESTS (RF, quantile forest, RF + GP) on inner folds of the same scheme
## as the outer fold, as the boosted models are tuned (functions/rf.R, since 19 Nov 2026; before, random folds and the
## full-data fits were validated on the out-of-bag predictions), and redo the steps that use the forest configs, in
## every run folder the paper reads, for Cu and Fe. Settings as in all other runs (FIX_NU = 0.5; tuning draws and
## INNER_K from 00_setup.R, so NEST_VERSION and every other cached config stay valid).
##
## Each job (one run folder x one element):
##   1. nested_prefill.R for the forests only: the random-fold configs are re-tuned (out-of-bag configs fail
##      cache_ok in functions/tuning.R); the k-means configs were already tuned on inner folds and are kept
##   2. 19c_rf.R         random CV of the forests (held-out predictions, quartiles)        -- not in the elcov folders
##   3. 19d_mean_grids.R full-data fits and 100 m grids (forest config re-tuned on random inner folds; the other
##                       models' grids are refitted from their cached configs)              -- not in the elcov folders
##   4. 40_kmeans_cv.R   with KM_ONLY = "^RF": only the forest models and their intervals, both schemes, merged into
##                       the existing kmeans_cv_*.csv (all other models' rows kept)
## Nothing else is touched (GP, GPBoost, boosting, linear models, step 50, stage 7).
## Then one small job (after all element jobs): R/tools/compare_sensors.R, R/tools/compare_elcov.R, and an archive
## results_rfcv.tgz of every file written since the submission (to copy back to the PC).
##
## Run folders (RUNS, default all seven):
##   s2_pca        output_nu12/                        Sentinel-2, trees on 3 PCs              (Appendix C)
##   av_pca        output_nu12_aviris/                 AVIRIS-5 uncorrected, 3 PCs             (Appendix C)
##   s2_all        output_nu12_allcov/                 Sentinel-2, all covariates              (main text)
##   av_all        output_nu12_aviris_allcov/          AVIRIS-5 uncorrected, all covariates    (Appendix C)
##   av_seam_all   output_nu12_aviris_seamfix_allcov/  AVIRIS-5 seam-corrected, all covariates (main text)
##   s2_elcov      output_nu12_elcov/                  Sentinel-2, elements + covariates       (4.1)
##   av_elcov      output_nu12_aviris_elcov/           AVIRIS-5 uncorrected, elements + cov.   (4.1)
##
## Usage, from the project root on Euler:
##   bash R/tools/rf_innercv_run.sh                                     14 jobs + 1 compare job
##   RUNS="s2_all av_seam_all" ELEMENTS="Cu" bash R/tools/rf_innercv_run.sh   a subset
##   CPUS=48 bash R/tools/rf_innercv_run.sh                             cores per job (default 32)
## av_seam_all is skipped while a job of the seam-corrected run is in the queue (names acs_ / a50s_ / ams_ of
## allcov_run.sh), so the two never write the same folder; FORCE=1 submits it anyway. Submit it again later with
## RUNS="av_seam_all".
## Logs: logs/rfcv_<run>_<el>_<job>.log, logs/rfcv_compare_<job>.log

RUNS_ALL="s2_pca av_pca s2_all av_all av_seam_all s2_elcov av_elcov"
RS=(${RUNS:-$RUNS_ALL})
ELS=(${ELEMENTS:-Cu Fe})
CPUS="${CPUS:-32}"
MODS="stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake"
folder_of() { case "$1" in
  s2_pca) echo output_nu12 ;;           av_pca) echo output_nu12_aviris ;;
  s2_all) echo output_nu12_allcov ;;    av_all) echo output_nu12_aviris_allcov ;;
  av_seam_all) echo output_nu12_aviris_seamfix_allcov ;;
  s2_elcov) echo output_nu12_elcov ;;   av_elcov) echo output_nu12_aviris_elcov ;;
  *) echo "" ;; esac; }
## the environment of a run folder (00_setup.R / elements.R read it; the parallel workers inherit it)
set_env() {
  unset COV_FEATURES AVIRIS_SEAMFIX OUT_SUFFIX ELEMENTS_COV
  case "$1" in s2_*) export SPECTRAL_SOURCE=sentinel ;; av_*) export SPECTRAL_SOURCE=aviris ;; esac
  case "$1" in *_all) export COV_FEATURES=all ;; esac
  case "$1" in av_seam_all) export AVIRIS_SEAMFIX=1 ;; esac
  case "$1" in *_elcov) export OUT_SUFFIX=elcov ELEMENTS_COV=TRUE ;; esac
}

if [ -z "$SLURM_JOB_ID" ]; then                      # ---- submit mode ----
  SELF="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
  cd "$(dirname "$SELF")/../.." || exit 1
  mkdir -p logs
  STAMP="logs/rfcv_submitted_$(date +%Y%m%d_%H%M%S)"; touch "$STAMP"
  BUSY=$(squeue -u "$USER" -h -o "%j" 2>/dev/null | grep -E '^(acs_|a50s_|ams_)' | tr '\n' ' ')
  miss=0; TODO=()
  for r in "${RS[@]}"; do
    d=$(folder_of "$r"); [ -n "$d" ] || { echo "unknown run: $r ($RUNS_ALL)"; miss=1; continue; }
    if [ "$r" = av_seam_all ] && [ -n "$BUSY" ] && [ -z "$FORCE" ]; then
      echo "av_seam_all skipped: jobs of the seam-corrected run are in the queue ($BUSY); later: RUNS=\"av_seam_all\" bash $0"
      continue
    fi
    for el in "${ELS[@]}"; do
      [ -d "$d/$el/nested_tuning" ] || { echo "missing: $d/$el/nested_tuning"; miss=1; }
      [ -f "$d/$el/results/4_kmeans_cv/kmeans_cv_metrics.csv" ] || { echo "missing: $d/$el/results/4_kmeans_cv/kmeans_cv_metrics.csv (40 never ran there)"; miss=1; }
    done
    TODO+=("$r")
  done
  [ $miss -eq 0 ] || { echo "-> nothing submitted"; exit 1; }
  [ ${#TODO[@]} -gt 0 ] || { echo "-> nothing to submit"; exit 0; }
  JOBS=""
  for r in "${TODO[@]}"; do for el in "${ELS[@]}"; do
    J=$(sbatch --parsable --job-name="rfcv_${r}_$el" --output="logs/rfcv_${r}_${el}_%j.log" \
               --time=08:00:00 --ntasks=1 --cpus-per-task=$CPUS --mem-per-cpu=4G "$SELF" run "$r" "$el")
    echo "$r $el: job $J -> $(folder_of "$r")/$el"
    JOBS="$JOBS:$J"
  done; done
  C=$(sbatch --parsable --dependency=afterok$JOBS --job-name="rfcv_compare" --output="logs/rfcv_compare_%j.log" \
             --time=01:00:00 --cpus-per-task=2 --mem-per-cpu=4G --export=ALL,RFCV_STAMP="$STAMP" "$SELF" compare)
  echo "compare job $C (after all element jobs): compare_sensors.R, compare_elcov.R, results_rfcv.tgz"
  squeue -u "$USER"
  exit 0
fi

## ---- job mode (working directory = project root, where the jobs were submitted) ----
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
module load $MODS
export R_LIBS_USER="$HOME/R/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NCPU="${SLURM_CPUS_PER_TASK:-32}"
ts() { date "+%Y-%m-%d %H:%M:%S"; }

case "$1" in
run)
  RUN="$2"; EL="$3"; set_env "$RUN"
  OUTD="$(folder_of "$RUN")/$EL"
  NW=$(( NCPU - 2 )); [ $NW -lt 1 ] && NW=1
  PORT0=$(( 20000 + (SLURM_JOB_ID % 10000) * 3 ))
  R0="FIX_NU <- 0.5; TARGET <- '$EL'"
  case "$RUN" in *_elcov) PM="'rf_elements'"; PAT='^rf_elements_'; MAIN=0 ;;
                 *)       PM="'rf_coords', 'rf_cov', 'rf_elements'"; PAT='^rf_'; MAIN=1 ;; esac
  echo "[rfcv $RUN $EL] start $(ts) on $(hostname), $NCPU cores -> $OUTD (SPECTRAL_SOURCE=$SPECTRAL_SOURCE COV_FEATURES=${COV_FEATURES:-pca} AVIRIS_SEAMFIX=${AVIRIS_SEAMFIX:-} OUT_SUFFIX=${OUT_SUFFIX:-})"

  ## 0. the environment must point to this run folder (00_setup.R builds the folder name from it)
  Rscript -e "$R0; source('R/0_data/00_setup.R'); cat('[rfcv] results folder:', basename(OUT_BASE), '\n')
    stopifnot(basename(OUT_BASE) == '$(folder_of "$RUN")')" || { echo "[rfcv $RUN $EL] wrong results folder -> stop"; exit 1; }
  ## 1. forest fold configs on inner folds, in parallel
  echo "[rfcv $RUN $EL] prefill $(ts) ($NW workers)"
  R_PARALLEL_PORT=$PORT0 Rscript -e "$R0; N_WORKERS <- ${NW}L; PREFILL_MODELS <- c($PM); source('R/tools/nested_prefill.R')"; RCP=$?
  RC19C=0; RC19D=0; RC40=99
  if [ $RCP -ne 0 ]; then
    echo "[rfcv $RUN $EL] prefill FAILED (rc $RCP) -> 19c / 19d / 40 skipped (they would tune the folds one after another)"
  else
    ## 2. + 3. random CV of the forests and the full-data grids (main runs only)
    if [ $MAIN -eq 1 ]; then
      echo "[rfcv $RUN $EL] 19c $(ts)"
      OMP_NUM_THREADS=$NCPU Rscript -e "$R0; RF_THREADS <- ${NCPU}L; TUNE_THREADS <- ${NCPU}L; source('R/1_mean/19c_rf.R')"; RC19C=$?
      echo "[rfcv $RUN $EL] 19d $(ts)"
      OMP_NUM_THREADS=$NCPU Rscript -e "$R0; RF_THREADS <- ${NCPU}L; TUNE_THREADS <- ${NCPU}L; source('R/1_mean/19d_mean_grids.R')"; RC19D=$?
    fi
    ## 4. the forests under both schemes, merged into the existing kmeans_cv_*.csv
    if [ $RC19C -eq 0 ]; then
      echo "[rfcv $RUN $EL] 40, forests only $(ts)"
      OMP_NUM_THREADS=$NCPU Rscript -e "$R0; KM_ONLY <- '^RF'; RF_THREADS <- ${NCPU}L; TUNE_THREADS <- ${NCPU}L; source('R/4_kmeans_cv/40_kmeans_cv.R')"; RC40=$?
    fi
  fi
  N_OOB=$(Rscript -e "z <- list.files('$OUTD/nested_tuning', '${PAT}.*[.]rds\$', full.names = TRUE)
    cat(sum(vapply(z, function(f) identical(readRDS(f)\$cfg\$validation, 'oob'), TRUE)))" 2>/dev/null)
  echo "[rfcv $RUN $EL] done $(ts) | return codes: prefill $RCP, 19c $RC19C, 19d $RC19D, 40 $RC40 | forest configs still out-of-bag: ${N_OOB:-?}"
  [ $RCP -eq 0 ] && [ $RC19C -eq 0 ] && [ $RC19D -eq 0 ] && [ $RC40 -eq 0 ] || exit 1 ;;

compare)
  echo "[rfcv compare] start $(ts)"
  Rscript R/tools/compare_sensors.R; RC1=$?
  Rscript R/tools/compare_elcov.R;   RC2=$?
  find output_nu12* -type f -newer "$RFCV_STAMP" > logs/rfcv_files.txt 2>/dev/null
  tar -czf results_rfcv.tgz -T logs/rfcv_files.txt; RC3=$?
  echo "[rfcv compare] done $(ts) | compare_sensors $RC1, compare_elcov $RC2, archive $RC3: results_rfcv.tgz ($(wc -l < logs/rfcv_files.txt) files, list in logs/rfcv_files.txt)"
  [ $RC1 -eq 0 ] && [ $RC2 -eq 0 ] && [ $RC3 -eq 0 ] || exit 1 ;;

*) echo "usage: bash R/tools/rf_innercv_run.sh   (submits itself; job modes: run <run> <el> | compare)"; exit 1 ;;
esac
