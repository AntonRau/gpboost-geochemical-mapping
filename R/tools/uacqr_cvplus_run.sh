#!/bin/bash -l
## uacqr_cvplus_run.sh -- step 50 (calibrated quantile intervals, R/5_conformal/50_quantile_uacqr.R) again, with the
## cross-conformal calibration of the cross-validation (CAL_METHOD = "cvplus", since 19 Nov 2026): in every outer
## fold the quantile models are fitted to ALL training localities, like every other model, and t comes from the
## scores of INNER_K = 10 inner refits (inner folds of the outer fold's scheme) instead of a 25 % calibration split.
##
## Only the two models the paper reports are refitted (the rows of the others stay in the CSVs, marked cal = split):
##   Quantile GP (ALD)             coordinates only -- in output_nu12_allcov, where the paper reads it
##   Quantile GPBoost + cov (ALD)  in every run folder below
## Per job (one run folder x one element), on CPUS cores with CPUS - 2 workers:
##   1. the quantile-GPBoost boosting settings, one tuning per outer fold and quartile, all in parallel (40 jobs)
##   2. the CV jobs, one per model and outer fold (20 or 40), each with 1 + 10 fits
##   3. the map of quantile GPBoost + cov, only where its grid CSV is missing (seam-corrected run); the map t was
##      already cross-conformal
## Then one small job packs every step-50 file written since the submission into results_uacqr_cvplus.tgz.
##
## Run folders (RUNS, default all five):
##   s2_all        output_nu12_allcov/                 Sentinel-2, all covariates               (main text)
##   av_seam_all   output_nu12_aviris_seamfix_allcov/  AVIRIS-5 seam-corrected, all covariates  (main text)
##   av_all        output_nu12_aviris_allcov/          AVIRIS-5 uncorrected, all covariates     (Appendix C)
##   s2_pca        output_nu12/                        Sentinel-2, trees on 3 PCs               (Appendix C)
##   av_pca        output_nu12_aviris/                 AVIRIS-5 uncorrected, 3 PCs              (Appendix C)
##
## Usage, from the project root on Euler:
##   TEST=1 bash R/tools/uacqr_cvplus_run.sh     smoke test: Cu, s2_all, 2 outer folds, 2 tuning draws, no map;
##                                               results in output_nu12_cvplus_test_allcov/ (delete it afterwards)
##   bash R/tools/uacqr_cvplus_run.sh            10 jobs + 1 archive job
##   RUNS="av_seam_all" ELEMENTS="Cu" CPUS=64 bash R/tools/uacqr_cvplus_run.sh     a subset / more cores
## av_seam_all is skipped while a step-50 job of the seam-corrected run (a50s_) is in the queue, so the two never
## write the same folder; FORCE=1 submits it anyway.
## Logs: logs/uacqr_cvplus_<run>_<el>_<job>.log, logs/uacqr_cvplus_pack_<job>.log; progress of the workers in
## <folder>/<el>/results/5_conformal/quantile_uacqr_progress.log

RUNS_ALL="s2_all av_seam_all av_all s2_pca av_pca"
if [ -n "$TEST" ]; then RS=(test); ELS=(Cu); CPUS="${CPUS:-8}"; TLIM="03:00:00"
else RS=(${RUNS:-$RUNS_ALL}); ELS=(${ELEMENTS:-Cu Fe}); CPUS="${CPUS:-42}"; TLIM="96:00:00"; fi
MODS="stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake"
RE_GP='^Quantile GP \(ALD\)$'
RE_GB='^Quantile GPBoost \+ cov \(ALD\)$'
folder_of() { case "$1" in
  s2_all) echo output_nu12_allcov ;;   av_seam_all) echo output_nu12_aviris_seamfix_allcov ;;
  av_all) echo output_nu12_aviris_allcov ;;   s2_pca) echo output_nu12 ;;   av_pca) echo output_nu12_aviris ;;
  test) echo output_nu12_cvplus_test_allcov ;;   *) echo "" ;; esac; }
## the environment of a run folder (00_setup.R reads it; the parallel workers inherit it)
set_env() {
  unset COV_FEATURES AVIRIS_SEAMFIX OUT_SUFFIX ELEMENTS_COV
  case "$1" in av_*) export SPECTRAL_SOURCE=aviris ;; *) export SPECTRAL_SOURCE=sentinel ;; esac
  case "$1" in *_all|test) export COV_FEATURES=all ;; esac
  case "$1" in av_seam_all) export AVIRIS_SEAMFIX=1 ;; esac
  case "$1" in test) export OUT_SUFFIX=cvplus_test ;; esac
  case "$1" in s2_all|test) export RUN_MODELS_RE="$RE_GP|$RE_GB" ;; *) export RUN_MODELS_RE="$RE_GB" ;; esac
}

if [ -z "$SLURM_JOB_ID" ]; then                      # ---- submit mode ----
  SELF="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
  cd "$(dirname "$SELF")/../.." || exit 1
  mkdir -p logs
  STAMP="logs/uacqr_cvplus_submitted_$(date +%Y%m%d_%H%M%S)"; touch "$STAMP"
  BUSY=$(squeue -u "$USER" -h -o "%j" 2>/dev/null | grep -E '^a50s_' | tr '\n' ' ')
  miss=0; TODO=()
  for r in "${RS[@]}"; do
    d=$(folder_of "$r"); [ -n "$d" ] || { echo "unknown run: $r ($RUNS_ALL)"; miss=1; continue; }
    if [ "$r" = av_seam_all ] && [ -n "$BUSY" ] && [ -z "$FORCE" ]; then
      echo "av_seam_all skipped: step-50 jobs of the seam-corrected run are in the queue ($BUSY); cancel them or later: RUNS=\"av_seam_all\" bash $0"
      continue
    fi
    if [ "$r" != test ]; then for el in "${ELS[@]}"; do
      [ -d "$d/$el/results" ] || { echo "missing: $d/$el/results"; miss=1; }
    done; fi
    TODO+=("$r")
  done
  [ $miss -eq 0 ] || { echo "-> nothing submitted"; exit 1; }
  [ ${#TODO[@]} -gt 0 ] || { echo "-> nothing to submit"; exit 0; }
  JOBS=""
  for r in "${TODO[@]}"; do for el in "${ELS[@]}"; do
    J=$(sbatch --parsable --job-name="cvp_${r}_$el" --output="logs/uacqr_cvplus_${r}_${el}_%j.log" \
               --time=$TLIM --ntasks=1 --cpus-per-task=$CPUS --mem-per-cpu=5G --export=ALL,TEST="$TEST" "$SELF" run "$r" "$el")
    echo "$r $el: job $J -> $(folder_of "$r")/$el ($CPUS cores, $(( CPUS - 2 )) workers)"
    JOBS="$JOBS:$J"
  done; done
  if [ -z "$TEST" ]; then
    C=$(sbatch --parsable --dependency=afterany$JOBS --job-name="cvp_pack" --output="logs/uacqr_cvplus_pack_%j.log" \
               --time=01:00:00 --cpus-per-task=2 --mem-per-cpu=4G --export=ALL,CVP_STAMP="$STAMP" "$SELF" pack)
    echo "pack job $C (after all element jobs): results_uacqr_cvplus.tgz"
  fi
  squeue -u "$USER"
  exit 0
fi

## ---- job mode (working directory = project root, where the jobs were submitted) ----
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
module load $MODS
export R_LIBS_USER="$HOME/R/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NCPU="${SLURM_CPUS_PER_TASK:-42}"
ts() { date "+%Y-%m-%d %H:%M:%S"; }

case "$1" in
run)
  RUN="$2"; EL="$3"; set_env "$RUN"
  NW=$(( NCPU - 2 )); [ $NW -lt 1 ] && NW=1
  PORT=$(( 20000 + (SLURM_JOB_ID % 10000) * 3 ))
  R0="FIX_NU <- 0.5; TARGET <- '$EL'"
  EXTRA="MAKE_MAP <- TRUE; MAP_FAMILIES <- 'gpboost_cov'; MAP_AFTER_CV <- FALSE"
  [ "$RUN" = test ] && EXTRA="MAKE_MAP <- FALSE; OUTER_SUBSET <- c(1L, 11L); NUM_TRY_QGPB <- 2L"
  echo "[cvplus $RUN $EL] start $(ts) on $(hostname), $NCPU cores, $NW workers -> $(folder_of "$RUN")/$EL (models: $RUN_MODELS_RE)"
  Rscript -e "$R0; source('R/0_data/00_setup.R'); cat('[cvplus] results folder:', basename(OUT_BASE), '\\n')
    stopifnot(basename(OUT_BASE) == '$(folder_of "$RUN")')" || { echo "[cvplus $RUN $EL] wrong results folder -> stop"; exit 1; }
  OMP_NUM_THREADS=$NCPU R_PARALLEL_PORT=$PORT Rscript -e "$R0; RUN_FAMILIES <- c('gp', 'gpboost'); RUN_MODELS <- Sys.getenv('RUN_MODELS_RE')
    CAL_METHOD <- 'cvplus'; N_WORKERS <- ${NW}L; $EXTRA; source('R/5_conformal/50_quantile_uacqr.R')"; RC=$?
  M="$(folder_of "$RUN")/$EL/results/5_conformal/quantile_gp_uacqr_metrics.csv"
  NCV=$( [ -f "$M" ] && grep -c 'cvplus' "$M" || echo 0 )
  echo "[cvplus $RUN $EL] done $(ts) | return code $RC | metric rows with cal = cvplus: $NCV"
  [ $RC -eq 0 ] || exit 1 ;;

pack)
  echo "[cvplus pack] start $(ts)"
  for f in logs/uacqr_cvplus_*_*.log; do grep -h "\] done" "$f"; done
  find output_nu12* -path '*/results/5_conformal/*' -not -path '*/_jobs_*' -type f -newer "$CVP_STAMP" > logs/uacqr_cvplus_files.txt 2>/dev/null
  tar -czf results_uacqr_cvplus.tgz -T logs/uacqr_cvplus_files.txt; RC=$?
  echo "[cvplus pack] done $(ts) | archive $RC: results_uacqr_cvplus.tgz ($(wc -l < logs/uacqr_cvplus_files.txt) files, list in logs/uacqr_cvplus_files.txt)"
  [ $RC -eq 0 ] || exit 1 ;;

*) echo "usage: bash R/tools/uacqr_cvplus_run.sh   (submits itself; job modes: run <run> <el> | pack)"; exit 1 ;;
esac
