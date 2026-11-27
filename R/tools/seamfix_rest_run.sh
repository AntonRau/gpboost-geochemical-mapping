#!/bin/bash -l
## seamfix_rest_run.sh -- the AVIRIS-5 runs that exist only with the covariates BEFORE the correction of the seam,
## repeated with the seam-corrected covariates (AVIRIS_SEAMFIX = 1, 00_setup.R), for Cu and Fe:
##   pca     the tree models on three principal components (COV_FEATURES = "pca", the default design)
##           -> output_nu12_aviris_seamfix/<el>/          paper: Appendix C (three components against all covariates)
##   elcov   the element models with the raster covariates added (ELEMENTS_COV = TRUE, the job of R/tools/elcov_run.sh)
##           -> output_nu12_aviris_seamfix_elcov/<el>/    paper: Appendix B (covariates on top of the elements)
## Same settings as every other run (FIX_NU = 0.5, 100 tuning draws, INNER_K = 10). Only these two folders, logs/,
## output_nu12_comparison/elements_vs_seamfix_elcov.csv and the archive are written; the uncorrected runs
## output_nu12_aviris/ and output_nu12_aviris_elcov/ are only read.
##
## Usage, from the project root on Euler:
##   bash R/tools/seamfix_rest_run.sh                      pca: 1 prep job, 2 element jobs (Cu, Fe), 1 pack job
##   RUNS="pca elcov" bash R/tools/seamfix_rest_run.sh     both runs: 1 prep job, 4 element jobs, 1 pack job
##   RUNS="elcov" bash R/tools/seamfix_rest_run.sh         the element models only;  ELEMENTS="Cu"  one element
##   CPUS=64 CPUS_ELCOV=24 ...                             cores per pca / elcov job (defaults)
## Logs: logs/sfr_prep_<job>.log, logs/sfr_<run>_<el>_<job>.log, logs/sfr_pca_<el>_50_<job>.log (step 50),
##       logs/sfr_pack_<job>.log
##
## prep job (minutes, pca only): R/tools/seed_seamfix.R copies the tuning cache and the results of the models WITHOUT
##   spectral covariates (location-only, elements) from output_nu12_aviris/<el>/, so only the covariate models are tuned.
##   The corrected covariate tables data/processed/covariates_aviris_seamfix_at_*.csv must exist: they were written by
##   the prep job of  SEAMFIX=1 bash R/tools/allcov_run.sh  (R/tools/aviris_seam_fix.R).
## pca job (the job of aviris_run.sh; every parallel worker runs one thread):
##   1. step 50 in the background: only the reported model (Quantile GPBoost + cov (ALD)), calibrated on inner folds
##      (CAL_METHOD = "cvplus"), no maps. With 64 cores 40 workers: one per fold and quartile for the tuning, then
##      the 20 folds. R is started with OMP_NUM_THREADS=1 (uacqr_cvplus_run.sh started it with all cores, and every
##      worker then ran that many threads)
##   2. meanwhile nested_prefill on the other workers, then run_all.R without 50, the figures and the geologic overlay
##      (mean models with grids and SHAP, quantile models, k-means CV with the held-out predictions)
## elcov job: prefill of the element models, 30, 40 with the element models (as elcov_run.sh).
## pack job (after all element jobs, whatever their result): R/tools/compare_elcov.R for the corrected element run
##   (-> logs/sfr_compare_elcov_<job>.txt), then results_seamfix_rest.tgz with every result CSV of the two folders.
## Re-submitting after a time-out resumes: tuned folds and finished step-50 folds are cached; a finished step 50 is
## kept unless FORCE50=1. A run with jobs still in the queue is not submitted again (FORCE=1 to do so anyway).

RS=(${RUNS:-pca})
ELS=(${ELEMENTS:-Cu Fe})
CPUS="${CPUS:-64}"; CPUS_ELCOV="${CPUS_ELCOV:-24}"
MODS="stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake"
folder_of() { case "$1" in pca) echo output_nu12_aviris_seamfix ;; elcov) echo output_nu12_aviris_seamfix_elcov ;; *) echo "" ;; esac; }
has_run() { case " ${RS[*]} " in *" $1 "*) return 0 ;; esac; return 1; }

if [ -z "$SLURM_JOB_ID" ]; then                      # ---- submit mode ----
  SELF="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
  cd "$(dirname "$SELF")/../.." || exit 1
  mkdir -p logs
  miss=0
  for r in "${RS[@]}"; do [ -n "$(folder_of "$r")" ] || { echo "unknown run: $r (pca | elcov)"; miss=1; }; done
  QUEUE=$(squeue -u "$USER" -h -o "%j" 2>/dev/null)
  if [ -z "$FORCE" ]; then
    has_run pca && echo "$QUEUE" | grep -qE '^sfr_(prep|pca_)' && { echo "pca: jobs of this run are still in the queue (FORCE=1 to submit anyway)"; miss=1; }
    has_run elcov && echo "$QUEUE" | grep -qE '^sfr_ec_' && { echo "elcov: jobs of this run are still in the queue (FORCE=1 to submit anyway)"; miss=1; }
  fi
  for f in data/processed/covariates_aviris_seamfix_at_localities.csv data/processed/covariates_aviris_seamfix_at_grid.csv \
           R/tools/nested_prefill.R R/tools/compare_elcov.R; do
    [ -f "$f" ] || { echo "missing: $f"; miss=1; }
  done
  for el in "${ELS[@]}"; do
    [ -f "data/processed/$el/model.csv" ] || { echo "missing: data/processed/$el/model.csv (01_prepare.R)"; miss=1; }
  done
  if has_run pca; then
    for f in R/tools/seed_seamfix.R run_all.R R/5_conformal/50_quantile_uacqr.R; do [ -f "$f" ] || { echo "missing: $f"; miss=1; }; done
    grep -q 'CAL_METHOD' R/5_conformal/50_quantile_uacqr.R 2>/dev/null || { echo "R/5_conformal/50_quantile_uacqr.R has no CAL_METHOD (old version)"; miss=1; }
    for el in "${ELS[@]}"; do
      [ -d "output_nu12_aviris/$el/nested_tuning" ] || { echo "missing: output_nu12_aviris/$el/nested_tuning (the run to seed from)"; miss=1; }
    done
  fi
  if has_run elcov; then
    [ -f data/raw/golconda_espec_locality_25m.csv ] || { echo "missing: data/raw/golconda_espec_locality_25m.csv (the elements)"; miss=1; }
  fi
  [ $miss -eq 0 ] || { echo "-> nothing submitted"; exit 1; }
  DEP=""; JOBS=""
  if has_run pca; then
    PREP=$(sbatch --parsable --job-name=sfr_prep --output="logs/sfr_prep_%j.log" --time=01:00:00 \
                  --cpus-per-task=2 --mem-per-cpu=4G "$SELF" prep)
    echo "prep job $PREP (seed output_nu12_aviris_seamfix/ from output_nu12_aviris/)"
    DEP="--dependency=afterok:$PREP --kill-on-invalid-dep=yes"
  fi
  for r in "${RS[@]}"; do for el in "${ELS[@]}"; do
    if [ "$r" = pca ]; then
      J=$(sbatch --parsable $DEP --job-name="sfr_pca_$el" --output="logs/sfr_pca_${el}_%j.log" --time=96:00:00 \
                 --ntasks=1 --cpus-per-task=$CPUS --mem-per-cpu=5G "$SELF" pca "$el")
      echo "pca $el: job $J (starts after $PREP) -> $(folder_of pca)/$el"
    else
      J=$(sbatch --parsable --job-name="sfr_ec_$el" --output="logs/sfr_elcov_${el}_%j.log" --time=72:00:00 \
                 --ntasks=1 --cpus-per-task=$CPUS_ELCOV --mem-per-cpu=5G "$SELF" elcov "$el")
      echo "elcov $el: job $J -> $(folder_of elcov)/$el"
    fi
    JOBS="$JOBS:$J"
  done; done
  C=$(sbatch --parsable --dependency=afterany$JOBS --kill-on-invalid-dep=yes --job-name=sfr_pack --output="logs/sfr_pack_%j.log" \
             --time=00:30:00 --cpus-per-task=1 --mem-per-cpu=4G "$SELF" pack)
  echo "pack job $C (after all element jobs): results_seamfix_rest.tgz"
  squeue -u "$USER"
  exit 0
fi

## ---- job mode (working directory = project root, where the jobs were submitted) ----
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
module load $MODS
export R_LIBS_USER="$HOME/R/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset COV_FEATURES OUT_SUFFIX ELEMENTS_COV           # nothing from the submitting shell
export SPECTRAL_SOURCE=aviris AVIRIS_SEAMFIX=1       # 00_setup.R: corrected AVIRIS tables, output_nu12_aviris_seamfix*/ (workers inherit)
NCPU="${SLURM_CPUS_PER_TASK:-64}"
ts() { date "+%Y-%m-%d %H:%M:%S"; }
check_folder() {                                     # stop before anything is tuned for a wrong folder or table
  Rscript -e "FIX_NU <- 0.5; TARGET <- '$2'; source('R/0_data/02_load_data.R'); source('functions/covariates.R')
    cat(sprintf('[sfr] %s -> %s | COV_FEATURES = %s, %d covariates from %s\n', TARGET, file.path(basename(OUT_BASE), TARGET),
        COV_FEATURES, length(COV_ALL), basename(.cov_loc_path())))
    stopifnot(basename(OUT_BASE) == '$(folder_of "$1")', isTRUE(AVIRIS_SEAMFIX), identical(COV_FEATURES, 'pca'),
              grepl('_seamfix_', basename(.cov_loc_path())), file.exists(.cov_loc_path()), file.exists(.cov_grid_path()))"
}

case "$1" in
prep)
  echo "[sfr prep] start $(ts) on $(hostname)"
  Rscript -e "FIX_NU <- 0.5; for (TARGET in c($(printf "'%s'," "${ELS[@]}" | sed 's/,$//'))) source('R/tools/seed_seamfix.R')" || exit 1
  for el in "${ELS[@]}"; do check_folder pca "$el" || { echo "[sfr prep] wrong results folder or covariate table -> stop"; exit 1; }; done
  echo "[sfr prep] done $(ts)" ;;

pca)
  EL="$2"; OUTD="$(folder_of pca)/$EL"
  check_folder pca "$EL" || { echo "[sfr pca $EL] wrong results folder or covariate table -> stop"; exit 1; }
  NW50=$(( NCPU >= 64 ? 40 : (NCPU - 2) / 2 )); [ $NW50 -lt 1 ] && NW50=1   # step 50: 40 tuning jobs (fold x quartile), then 20 folds
  NWP=$(( NCPU - 2 - NW50 )); [ $NWP -lt 1 ] && NWP=1                        # prefill workers, then the threads of run_all
  PORT0=$(( 20000 + (SLURM_JOB_ID % 10000) * 3 ))
  R0="FIX_NU <- 0.5; TARGET <- '$EL'"
  RE_GB='^Quantile GPBoost \+ cov \(ALD\)$'
  echo "[sfr pca $EL] start $(ts) on $(hostname), $NCPU cores: $NW50 workers for step 50 + $NWP for the prefill -> $OUTD"

  ## 1. step 50 in the background: the reported quantile model, calibrated on inner folds, no maps; one thread per worker
  PID50=""; M="$OUTD/results/5_conformal/quantile_gp_uacqr_metrics.csv"
  if [ -f "$M" ] && grep -q cvplus "$M" && [ -z "$FORCE50" ]; then
    echo "[sfr pca $EL] step 50 already done -> skipped (FORCE50=1 to redo)"
  else
    RUN_MODELS_RE="$RE_GB" OMP_NUM_THREADS=1 R_PARALLEL_PORT=$(( PORT0 + 1 )) Rscript -e "$R0; RUN_FAMILIES <- c('gp', 'gpboost'); RUN_MODELS <- Sys.getenv('RUN_MODELS_RE')
      CAL_METHOD <- 'cvplus'; N_WORKERS <- ${NW50}L; MAKE_MAP <- FALSE; source('R/5_conformal/50_quantile_uacqr.R')" \
      > "logs/sfr_pca_${EL}_50_${SLURM_JOB_ID}.log" 2>&1 &
    PID50=$!
    echo "[sfr pca $EL] step 50 running in the background (pid $PID50), log logs/sfr_pca_${EL}_50_${SLURM_JOB_ID}.log"
  fi

  ## 2. prefill, then run_all without 50 / figures / geologic overlay (run_all is sequential: the prefill's cores as threads)
  echo "[sfr pca $EL] prefill $(ts)"
  R_PARALLEL_PORT=$PORT0 Rscript -e "$R0; N_WORKERS <- ${NWP}L; source('R/tools/nested_prefill.R')"; RCP=$?
  if [ $RCP -eq 0 ]; then
    echo "[sfr pca $EL] run_all $(ts) ($NWP threads)"
    OMP_NUM_THREADS=$NWP Rscript -e "$R0; RUN_GEOVALID <- FALSE; RUN_CONFORMAL <- FALSE; RUN_FIGURES <- FALSE; TUNE_THREADS <- ${NWP}L; RF_THREADS <- ${NWP}L; source('run_all.R')"; RCA=$?
  else
    RCA=99; echo "[sfr pca $EL] prefill FAILED (rc $RCP) -> run_all skipped (it would tune the folds one after another)"
  fi

  ## 3. wait for step 50
  RC50=0
  if [ -n "$PID50" ]; then echo "[sfr pca $EL] waiting for step 50 $(ts)"; wait $PID50; RC50=$?; fi
  NCV=0; [ -f "$M" ] && NCV=$(grep -c cvplus "$M")
  echo "[sfr pca $EL] done $(ts) | return codes: prefill $RCP, run_all $RCA, step 50 $RC50 | metric rows with cal = cvplus: $NCV"
  [ $RCP -eq 0 ] && [ $RCA -eq 0 ] && [ $RC50 -eq 0 ] || exit 1 ;;

elcov)
  EL="$2"
  export OUT_SUFFIX=elcov ELEMENTS_COV=TRUE          # 00_setup.R / elements.R; with AVIRIS_SEAMFIX: output_nu12_aviris_seamfix_elcov/
  check_folder elcov "$EL" || { echo "[sfr elcov $EL] wrong results folder or covariate table -> stop"; exit 1; }
  NW=$(( NCPU - 2 )); [ $NW -lt 1 ] && NW=1
  PORT0=$(( 20000 + (SLURM_JOB_ID % 10000) * 3 ))
  R0="FIX_NU <- 0.5; TARGET <- '$EL'"
  echo "[sfr elcov $EL] start $(ts) on $(hostname), $NCPU cores, $NW prefill workers -> $(folder_of elcov)/$EL"
  echo "[sfr elcov $EL] prefill $(ts)"
  R_PARALLEL_PORT=$PORT0 Rscript -e "$R0; N_WORKERS <- ${NW}L; PREFILL_MODELS <- c('gpboost_elements', 'boost_elements', 'rf_elements'); source('R/tools/nested_prefill.R')"; RCP=$?
  RC30=99; RC40=99
  if [ $RCP -eq 0 ]; then
    echo "[sfr elcov $EL] step 30 $(ts) ($NCPU threads)"
    OMP_NUM_THREADS=$NCPU Rscript -e "$R0; TUNE_THREADS <- ${NCPU}L; source('R/3_elements/30_elements.R')"; RC30=$?
  else
    echo "[sfr elcov $EL] prefill FAILED (rc $RCP) -> 30 and 40 skipped (they would tune the folds one after another)"
  fi
  if [ $RC30 -eq 0 ]; then
    echo "[sfr elcov $EL] step 40, element models $(ts)"
    OMP_NUM_THREADS=$NCPU Rscript -e "$R0; KM_ONLY <- 'elements|^GP\$|^GP [(]Gauss[)]\$'; TUNE_THREADS <- ${NCPU}L; RF_THREADS <- ${NCPU}L; source('R/4_kmeans_cv/40_kmeans_cv.R')"; RC40=$?
  fi
  echo "[sfr elcov $EL] done $(ts) | return codes: prefill $RCP, step 30 $RC30, step 40 $RC40"
  [ $RCP -eq 0 ] && [ $RC30 -eq 0 ] && [ $RC40 -eq 0 ] || exit 1 ;;

pack)
  echo "[sfr pack] start $(ts)"
  for f in logs/sfr_pca_*_[0-9]*.log logs/sfr_elcov_*_[0-9]*.log; do [ -f "$f" ] && grep -h "\] done" "$f"; done
  LIST="logs/sfr_files.txt"; : > "$LIST"
  if [ -d "$(folder_of elcov)" ]; then               # corrected element run against the elements-only models
    Rscript -e "ELCOV_SUFFIX <- 'seamfix_elcov'; source('R/tools/compare_elcov.R')" > "logs/sfr_compare_elcov_${SLURM_JOB_ID}.txt" 2>&1
    echo "[sfr pack] compare_elcov: return code $? -> logs/sfr_compare_elcov_${SLURM_JOB_ID}.txt"
    for f in output_nu12_comparison/elements_vs_seamfix_elcov.csv "logs/sfr_compare_elcov_${SLURM_JOB_ID}.txt"; do [ -f "$f" ] && echo "$f" >> "$LIST"; done
  fi
  for d in "$(folder_of pca)" "$(folder_of elcov)"; do
    [ -d "$d" ] && find "$d" -path '*/results/*' -name '*.csv' -not -path '*/_jobs_*' -type f >> "$LIST"
  done
  tar -czf results_seamfix_rest.tgz -T "$LIST"; RC=$?
  echo "[sfr pack] done $(ts) | archive $RC: results_seamfix_rest.tgz ($(wc -l < "$LIST") files, $(du -h results_seamfix_rest.tgz | cut -f1), list in $LIST)"
  [ $RC -eq 0 ] || exit 1 ;;

*) echo "usage: bash R/tools/seamfix_rest_run.sh   (submits itself; job modes: prep | pca <el> | elcov <el> | pack)"; exit 1 ;;
esac
