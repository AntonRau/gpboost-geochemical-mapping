#!/bin/bash -l
## uacqr_maps.sh -- redo only the UA-CQR interval maps of R/5_conformal/50_quantile_uacqr.R on Euler,
## with t = median over N_CAL_SPLITS repeated k-means calibration splits (change of 2 Nov), as 2 parallel
## Slurm jobs (Cu / Fe), nu = 1/2 as in Run C. The CV is skipped (RUN_CV = FALSE); the boosting settings
## tuned for the map fits (nested_tuning/qgpb_*_map_rep99.rds) are reused, so no tuning runs.
## Usage, from the project root on Euler:  bash R/tools/uacqr_maps.sh
##   (submits itself twice; inside a job it runs one element)
## Logs: logs/uamap_<element>_<jobid>.log
## Outputs (output_nu12/<element>/results/5_conformal): <family>_uacqr_prediction_grid.csv (t, t_split1,
##   n_cal_splits), <family>_uacqr_map_t_splits.csv; figures/5_conformal/fig11_quantile_surfaces_uacqr*.png
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G

if [ -z "$SLURM_JOB_ID" ]; then                      # submit mode: one job per element
  cd "$(dirname "$0")/../.." || exit 1
  mkdir -p logs
  for el in Cu Fe; do
    sbatch --job-name="uamap_${el}" --output="logs/uamap_${el}_%j.log" "$0" "$el"
  done
  squeue -u "$USER"
  exit 0
fi

## job mode (working directory = project root, where the jobs were submitted)
module load stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake
export R_LIBS_USER="$HOME/R/lib"
NCPU="${SLURM_CPUS_PER_TASK:-8}"
echo "[uamap] TARGET=$1 on $NCPU cores, $(date)"
Rscript -e "FIX_NU <- 0.5; TARGET <- '$1'; RUN_CV <- FALSE; MAP_REFIT <- TRUE; N_CAL_SPLITS <- 10L; TUNE_THREADS <- ${NCPU}L; source('R/5_conformal/50_quantile_uacqr.R')"
echo "[uamap] done $(date)"
