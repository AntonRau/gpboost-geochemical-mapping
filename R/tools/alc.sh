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
##   bash R/tools/alc.sh grid     2 jobs (Cu / Fe): adds the conventional regular grids (grid, grid_infill) to an EXISTING
##                                campaign run (73 with CAMP_REPLOT: no designs recomputed; ~10 min) -- a new campaign has them anyway
##   bash R/tools/alc.sh sim_grid 2 jobs (Cu / Fe): adds the regular grids to an EXISTING simulation, one world after the other in
##                                one job (conditional + refit, then refit with the smoother truth nu = 3/2), so the summaries of
##                                75 are written once per world and never by two jobs at a time (~15 min)
## Order: tune -> design / bench -> figs; campaign and sim any time after design. Logs: logs/alc_<mode>_<...>_<jobid>.log
## Outputs: output_nu12/<element>/results/7_design/, figures/7_design/
## Sensor: SPECTRAL_SOURCE=aviris bash R/tools/alc.sh design   runs a mode with the AVIRIS covariates (design model =
##   GPBoost + cov (all 26) of output_nu12_aviris/, which must have been tuned there: gpboost_covall_config.rds);
##   outputs in output_nu12_aviris/<element>/, logs logs/alc_<mode>_aviris_<...>. Default: sentinel.
## All-covariates / seam-corrected runs (allcov_run.sh): COV_FEATURES=all [AVIRIS_SEAMFIX=1] SPECTRAL_SOURCE=aviris
##   bash R/tools/alc.sh design   runs in output_nu12[_aviris[_seamfix]]_allcov/<element>/. There the design model is
##   that run's GPBoost + cov (trees on all covariates, tuned by allcov_run.sh), so ALC_MODEL <- "gpboost_cov" is set
##   and "tune" is refused. Logs logs/alc_<mode>_aviris_seamfix_allcov_<...>.
##   bash R/tools/alc.sh design_campaign   design, then campaign (each campaign job starts after its design job)
## Settings of the scripts can be appended as R code in ALC_EXTRA, e.g.
##   ALC_EXTRA="ALC_CUTOFF_PPM <- 1000" bash R/tools/alc.sh design
##   ALC_EXTRA="ALC_CUTOFF_PPM <- 1000" bash R/tools/alc.sh campaign    (a new cutoff without rerunning design)
##   ALC_EXTRA="SIM_MODES <- 'refit'; SIM_TRUE_NU <- 1.5" bash R/tools/alc.sh sim
## Other strategies can be added to an EXISTING simulation the same way as sim_grid adds the grids (only they are simulated,
## their rows are merged into alc_sim_<world>.csv); submit one world set at a time, 75 rewrites the summaries of all worlds:
##   ALC_EXTRA="SIM_ADD <- c('grid', 'grid_infill')" bash R/tools/alc.sh sim
##   ALC_EXTRA="SIM_ADD <- c('grid', 'grid_infill'); SIM_MODES <- 'refit'; SIM_TRUE_NU <- 1.5" bash R/tools/alc.sh sim

MODE="$1"
export SPECTRAL_SOURCE="${SPECTRAL_SOURCE:-sentinel}"   # 00_setup.R reads it; the jobs inherit it from the submitting shell
case "$SPECTRAL_SOURCE" in sentinel) TAG="" ;; aviris) TAG="_aviris" ;; *) echo "unknown SPECTRAL_SOURCE: $SPECTRAL_SOURCE (sentinel | aviris)"; exit 1 ;; esac
case "$AVIRIS_SEAMFIX" in 1|true|TRUE|yes)               # 00_setup.R: seam-corrected AVIRIS tables and folder
  [ "$SPECTRAL_SOURCE" = aviris ] || { echo "AVIRIS_SEAMFIX needs SPECTRAL_SOURCE=aviris"; exit 1; }
  export AVIRIS_SEAMFIX=1; TAG="${TAG}_seamfix" ;; esac
ALLCOV=""; [ "$COV_FEATURES" = all ] && { export COV_FEATURES; ALLCOV=1; TAG="${TAG}_allcov"; }
OUTB="output_nu12${TAG}"                                # the run folder (as 00_setup.R builds it)
ELS=(Cu Fe)
SCEN=(clusters random50)
SEEDS=(1 2 3 4 5)
STRAT=(alc_map alc_cut alc_rich alm random maximin)
N_BENCH=$(( ${#ELS[@]} * ${#SCEN[@]} * ${#SEEDS[@]} * ${#STRAT[@]} ))

if [ -z "$SLURM_JOB_ID" ]; then                      # ---- submit mode ----
  cd "$(dirname "$0")/../.." || exit 1
  mkdir -p logs
  if [ -n "$ALLCOV" ] && [ "$MODE" != tune ]; then       # the all-covariates design model must exist
    for el in "${ELS[@]}"; do f="$OUTB/$el/results/1_mean/gpboost_cov_config.rds"
      [ -f "$f" ] || { echo "missing: $f (run allcov_run.sh first) -> nothing submitted"; exit 1; }; done
  fi
  echo "[alc $MODE] $OUTB/<element>/  (SPECTRAL_SOURCE=$SPECTRAL_SOURCE${AVIRIS_SEAMFIX:+, AVIRIS_SEAMFIX=1}${ALLCOV:+, COV_FEATURES=all})"
  case "$MODE" in
    tune)   [ -n "$ALLCOV" ] && { echo "COV_FEATURES=all: the design model of $OUTB is its GPBoost + cov (tuned by allcov_run.sh), nothing to tune"; exit 1; }
            for el in "${ELS[@]}"; do                 # 20 folds tuned at once (one worker each; 2-13 h per fold), then 18 + 40
              sbatch --job-name="alc_tune_$el" --output="logs/alc_tune${TAG}_${el}_%j.log" --time=48:00:00 --cpus-per-task=20 --mem-per-cpu=2G "$0" tune "$el"; done ;;
    design) for el in "${ELS[@]}"; do
              sbatch --job-name="alc_design_$el" --output="logs/alc_design${TAG}_${el}_%j.log" --time=12:00:00 --cpus-per-task=8 --mem-per-cpu=2G "$0" design "$el"; done ;;
    bench)  sbatch --job-name="alc_bench" --output="logs/alc_bench${TAG}_%A_%a.log" --time=04:00:00 --cpus-per-task=4 --mem-per-cpu=2G \
                   --array=0-$(( N_BENCH - 1 )) "$0" bench ;;
    figs)   for el in "${ELS[@]}"; do
              sbatch --job-name="alc_figs_$el" --output="logs/alc_figs${TAG}_${el}_%j.log" --time=00:20:00 --cpus-per-task=1 --mem-per-cpu=4G "$0" figs "$el"; done ;;
    design_campaign) for el in "${ELS[@]}"; do
              D=$(sbatch --parsable --job-name="alc_design_$el" --output="logs/alc_design${TAG}_${el}_%j.log" --time=12:00:00 --cpus-per-task=8 --mem-per-cpu=2G "$0" design "$el")
              C=$(sbatch --parsable --dependency=afterok:$D --job-name="alc_campaign_$el" --output="logs/alc_campaign${TAG}_${el}_%j.log" --time=04:00:00 --cpus-per-task=8 --mem-per-cpu=2G "$0" campaign "$el")
              echo "$el: design job $D, campaign job $C (starts after $D)"; done ;;
    campaign) for el in "${ELS[@]}"; do
              sbatch --job-name="alc_campaign_$el" --output="logs/alc_campaign${TAG}_${el}_%j.log" --time=04:00:00 --cpus-per-task=8 --mem-per-cpu=2G "$0" campaign "$el"; done ;;
    sim)    for el in "${ELS[@]}"; do
              sbatch --job-name="alc_sim_$el" --output="logs/alc_sim${TAG}_${el}_%j.log" --time=06:00:00 --cpus-per-task=8 --mem-per-cpu=2G "$0" sim "$el"; done ;;
    grid)   for el in "${ELS[@]}"; do f="$OUTB/$el/results/7_design/alc_campaign_curve.csv"
              [ -f "$f" ] || { echo "missing: $f (run 'campaign' first; it computes the grids itself) -> nothing submitted"; exit 1; }; done
            for el in "${ELS[@]}"; do
              sbatch --job-name="alc_grid_$el" --output="logs/alc_grid${TAG}_${el}_%j.log" --time=01:00:00 --cpus-per-task=8 --mem-per-cpu=2G "$0" grid "$el"; done ;;
    sim_grid) for el in "${ELS[@]}"; do f="$OUTB/$el/results/7_design/alc_sim_conditional.csv"
              [ -f "$f" ] || { echo "missing: $f (run 'sim' first; it simulates the grids itself) -> nothing submitted"; exit 1; }; done
            for el in "${ELS[@]}"; do
              sbatch --job-name="alc_simgrid_$el" --output="logs/alc_simgrid${TAG}_${el}_%j.log" --time=02:00:00 --cpus-per-task=8 --mem-per-cpu=2G "$0" sim_grid "$el"; done ;;
    *) echo "usage: bash R/tools/alc.sh tune|design|bench|figs|campaign|sim|grid|sim_grid|design_campaign"; exit 1 ;;
  esac
  squeue -u "$USER"
  exit 0
fi

## ---- job mode (working directory = project root, where the jobs were submitted) ----
module load stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake
export R_LIBS_USER="$HOME/R/lib"
NCPU="${SLURM_CPUS_PER_TASK:-4}"
export OMP_NUM_THREADS="$NCPU" OPENBLAS_NUM_THREADS="$NCPU"
## design / bench / campaign / sim / grid: the ALC passes (sim: the realisations, grid: the lattices) run in NCPU forked R workers
## (ALC_CORES, functions/alc.R), each with a single-threaded BLAS -- R's BLAS on Euler is single-threaded
## anyway, and threads x workers must not oversubscribe the node
case "$MODE" in design|bench|campaign|sim|grid|sim_grid)
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 ALC_CORES="$NCPU" ;; esac
EXTRA="${ALC_EXTRA:-NULL}"                          # extra R settings, NULL = a valid no-op statement
[ -n "$ALLCOV" ] && EXTRA="ALC_MODEL <- 'gpboost_cov'; $EXTRA"   # all-covariates run: its GPBoost + cov is the design model
echo "[alc $MODE] SPECTRAL_SOURCE=$SPECTRAL_SOURCE${AVIRIS_SEAMFIX:+ AVIRIS_SEAMFIX=1}${ALLCOV:+ COV_FEATURES=all} -> $OUTB"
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
  sim_grid)
    el="$2"; echo "[alc sim_grid] TARGET=$el on $NCPU cores (ALC_CORES=$ALC_CORES), $(date)"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; SIM_ADD <- c('grid', 'grid_infill'); ${EXTRA}; source('R/7_design/74_alc_simulation.R')" &&
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; SIM_ADD <- c('grid', 'grid_infill'); SIM_MODES <- 'refit'; SIM_TRUE_NU <- 1.5; ${EXTRA}; source('R/7_design/74_alc_simulation.R')" ;;
  grid)
    el="$2"; echo "[alc grid] TARGET=$el on $NCPU cores (ALC_CORES=$ALC_CORES), $(date)"
    Rscript -e "FIX_NU <- 0.5; TARGET <- '$el'; CAMP_REPLOT <- TRUE; ${EXTRA}; source('R/7_design/73_alc_campaign.R')" ;;
esac
echo "[alc $MODE] done $(date)"
