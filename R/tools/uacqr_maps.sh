#!/bin/bash -l
## uacqr_maps.sh -- redo only the UA-CQR interval maps of R/5_conformal/50_quantile_uacqr.R on Euler
## (change of 2 Nov): t by leave-one-cluster-out cross-conformal calibration over the 10 k-means clusters,
## map from a fit on all localities. 6 parallel Slurm jobs (Cu / Fe x gp / gpboost / gpboost_cov),
## nu = 1/2 as in Run C. The CV is skipped (RUN_CV = FALSE); the boosting settings of the earlier map fits
## (nested_tuning/qgpb_*_map_rep99.rds) are reused, so no tuning runs if that cache exists.
## Usage, from the project root on Euler:  bash R/tools/uacqr_maps.sh
##   (submits itself 6 times; inside a job it runs one element / map family)
## Logs: logs/uamap_<element>_<family>_<jobid>.log
## Outputs (output_nu12/<element>/results/5_conformal): <family>_uacqr_prediction_grid.csv,
##   <family>_uacqr_map_t.csv, <family>_uacqr_map_scores.csv; figures/5_conformal/fig11_quantile_surfaces_uacqr*.png
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G

if [ -z "$SLURM_JOB_ID" ]; then                      # submit mode: one job per element x map family
  cd "$(dirname "$0")/../.." || exit 1
  mkdir -p logs
  for el in Cu Fe; do
    for fam in gp gpboost gpboost_cov; do
      sbatch --job-name="uamap_${el}_${fam}" --output="logs/uamap_${el}_${fam}_%j.log" "$0" "$el" "$fam"
    done
  done
  squeue -u "$USER"
  exit 0
fi

## job mode (working directory = project root, where the jobs were submitted)
module load stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake
export R_LIBS_USER="$HOME/R/lib"
NCPU="${SLURM_CPUS_PER_TASK:-8}"
echo "[uamap] TARGET=$1 MAP_FAMILIES=$2 on $NCPU cores, $(date)"
Rscript -e "FIX_NU <- 0.5; TARGET <- '$1'; RUN_CV <- FALSE; MAP_REFIT <- TRUE; MAP_FAMILIES <- '$2'; MAP_T_METHOD <- 'cross'; TUNE_THREADS <- ${NCPU}L; source('R/5_conformal/50_quantile_uacqr.R')"
echo "[uamap] done $(date)"
