#!/bin/bash -l
## alc.sh -- stage 7 (active learning / sampling design, R/7_design) on Euler as Slurm jobs, nu = 1/2 as in Run C.
## Usage, from the project root on Euler:
##   bash R/tools/alc.sh tune     2 jobs (Cu / Fe): nested-CV tuning of the design model GPBoost + cov (all 24)
##                                = nested_prefill (parallel folds) -> 18 with FEATURES = "all" -> 40 (k-means CV, this model only)
##   bash R/tools/alc.sh design   2 jobs (Cu / Fe): 70_alc_design.R  (3 designs x 20 points + 50 bootstrap draws)
##   bash R/tools/alc.sh bench    1 array job of 120 tasks (Cu / Fe x 2 scenarios x 5 seeds x 6 strategies): 71_alc_benchmark.R
##   bash R/tools/alc.sh figs     2 jobs (Cu / Fe): 72_alc_benchmark_figures.R (after bench)
##   bash R/tools/alc.sh campaign 2 jobs (Cu / Fe): 73_alc_campaign.R  (campaign-size curves; needs the outputs of design; ~1 h)
##   bash R/tools/alc.sh sim      2 jobs (Cu / Fe): 74_alc_simulation.R (simulation study, both worlds, + figures of 75; ~1 h)
## Order: tune -> design / bench -> figs; campaign and sim any time after design. Logs: logs/alc_<mode>_<...>_<jobid>.log
## Outputs: output_nu12/<element>/results/7_design/, figures/7_design/
## Sensor: SPECTRAL_SOURCE=aviris bash R/tools/alc.sh design   runs a mode with the AVIRIS covariates (design model =
##   GPBoost + cov (all 26) of output_nu12_aviris/, which must have been tuned there: gpboost_covall_config.rds);
##   outputs in output_nu12_aviris/<element>/, logs logs/alc_<mode>_aviris_<...>. Default: sentinel.
## Settings of the scripts can be appended as R code in ALC_EXTRA, e.g.
##   ALC_EXTRA="ALC_CUTOFF_PPM <- 1000" bash R/tools/alc.sh design
##   ALC_EXTRA="ALC_CUTOFF_PPM <- 1000" bash R/tools/alc.sh campaign    (a new cutoff without rerunning design)
##   ALC_EXTRA="SIM_MODES <- 'refit'; SIM_TRUE_NU <- 1.5" bash R/tools/alc.sh sim

MODE="$1"
export SPECTRAL_SOURCE="${SPECTRAL_SOURCE:-sentinel}"   # 00_setup.R reads it; the jobs inherit it from the submitting shell
case "$SPECTRAL_SOURCE" in sentinel) TAG="" ;; aviris) TAG="_aviris" ;; *) echo "unknown SPECTRAL_SOURCE: $SPECTRAL_SOURCE (sentinel | aviris)"; exit 1 ;; esac
ELS=(Cu Fe)
SCEN=(clusters random50)
SEEDS=(1 2 3 4 5)
STRAT=(alc_map alc_cut alc_rich alm random maximin)
N_BENCH=$(( ${#ELS[@]} * ${#SCEN[@]} * ${#SEEDS[@]} * ${#STRAT[@]} ))

if [ -z "$SLURM_JOB_ID" ]; then                      # ---- submit mode ----
  cd "$(dirname "$0")/../.." || exit 1
  mkdir -p logs
  case "$MODE" in
    tune)   for el in "${ELS[@]}"; do                 # 20 folds tuned at once (one worker each; 2-13 h per fold), then 18 + 40
              sbatch --job-name="alc_tune_$el" --output="logs/alc_tune${TAG}_${el}_%j.log" --time=48:00:00 --cpus-per-task=20 --mem-per-cpu=2G "$0" tune "$el"; done ;;
    design) for el in "${ELS[@]}"; do
              sbatch --job-name="alc_design_$el" --output="logs/alc_design${TAG}_${el}_%j.log" --time=12:00:00 --cpus-per-task=8 --mem-per-cpu=2G "$0" design "$el"; done ;;
    bench)  sbatch --job-name="alc_bench" --output="logs/alc_bench${TAG}_%A_%a.log" --time=04:00:00 --cpus-per-task=4 --mem-per-cpu=2G \
                   --array=0-$(( N_BENCH - 1 )) "$0" bench ;;
    figs)   for el in "${ELS[@]}"; do
              sbatch --job-name="alc_figs_$el" --output="logs/alc_figs${TAG}_${el}_%j.log" --time=00:20:00 --cpus-per-task=1 --mem-per-cpu=4G "$0" figs "$el"; done ;;
    campaign) for el in "${ELS[@]}"; do
              sbatch --job-name="alc_campaign_$el" --output="logs/alc_campaign${TAG}_${el}_%j.log" --time=04:00:00 --cpus-per-task=8 --mem-per-cpu=2G "$0" campaign "$el"; done ;;
    sim)    for el in "${ELS[@]}"; do
              sbatch --job-name="alc_sim_$el" --output="logs/alc_sim${TAG}_${el}_%j.log" --time=06:00:00 --cpus-per-task=8 --mem-per-cpu=2G "$0" sim "$el"; done ;;
    *) echo "usage: bash R/tools/alc.sh tune|design|bench|figs|campaign|sim"; exit 1 ;;
  esac
  squeue -u "$USER"
  exit 0
fi

## ---- job mode (working directory = project root, where the jobs were submitted) ----
module load stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake
export R_LIBS_USER="$HOME/R/lib"
NCPU="${SLURM_CPUS_PER_TASK:-4}"
export OMP_NUM_THREADS="$NCPU" OPENBLAS_NUM_THREADS="$NCPU"
## design / bench / campaign / sim: the ALC passes (sim: the realisations) run in NCPU forked R workers
## (ALC_CORES, functions/alc.R), each with a single-threaded BLAS -- R's BLAS on Euler is single-threaded
## anyway, and threads x workers must not oversubscribe the node
case "$MODE" in design|bench|campaign|sim)
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 ALC_CORES="$NCPU" ;; esac
EXTRA="${ALC_EXTRA:-NULL}"                          # extra R settings, NULL = a valid no-op statement
echo "[alc $MODE] SPECTRAL_SOURCE=$SPECTRAL_SOURCE"
case "$MODE" in
  tune)
    el="$2"; echo "[alc tune] TARGET=$el on $NCPU cores, $(date)"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; N_WORKERS <- ${NCPU}L; PREFILL_MODELS <- 'gpboost_covall'; ${EXTRA}; source('R/tools/nested_prefill.R')"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; FEATURES <- 'all'; TUNE_THREADS <- ${NCPU}L; ${EXTRA}; source('R/1_mean/18_gpboost_cov.R')"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; KM_ONLY <- 'GPBoost \\\\+ cov \\\\(all\\\\)'; TUNE_THREADS <- ${NCPU}L; RF_THREADS <- ${NCPU}L; ${EXTRA}; source('R/4_kmeans_cv/40_kmeans_cv.R')" ;;
  design)
    el="$2"; echo "[alc design] TARGET=$el on $NCPU cores (ALC_CORES=$ALC_CORES), $(date)"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; ${EXTRA}; source('R/7_design/70_alc_design.R')" ;;
  bench)
    i="${SLURM_ARRAY_TASK_ID:-0}"
    ns=${#STRAT[@]}; nd=${#SEEDS[@]}; nc=${#SCEN[@]}
    st=${STRAT[$(( i % ns ))]}; i=$(( i / ns ))
    sd=${SEEDS[$(( i % nd ))]}; i=$(( i / nd ))
    sc=${SCEN[$(( i % nc ))]};  i=$(( i / nc ))
    el=${ELS[$i]}
    echo "[alc bench] TARGET=$el scenario=$sc seed=$sd strategy=$st on $NCPU cores, $(date)"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; BENCH_SCENARIO <- '$sc'; BENCH_SEED <- ${sd}L; BENCH_STRATEGY <- '$st'; ${EXTRA}; source('R/7_design/71_alc_benchmark.R')" ;;
  figs)
    el="$2"; echo "[alc figs] TARGET=$el, $(date)"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; ${EXTRA}; source('R/7_design/72_alc_benchmark_figures.R')" ;;
  campaign)
    el="$2"; echo "[alc campaign] TARGET=$el on $NCPU cores (ALC_CORES=$ALC_CORES), $(date)"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; ${EXTRA}; source('R/7_design/73_alc_campaign.R')" ;;
  sim)
    el="$2"; echo "[alc sim] TARGET=$el on $NCPU cores (ALC_CORES=$ALC_CORES), $(date)"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; ${EXTRA}; source('R/7_design/74_alc_simulation.R')" ;;
esac
echo "[alc $MODE] done $(date)"
