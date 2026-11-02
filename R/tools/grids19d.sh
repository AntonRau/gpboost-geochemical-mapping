#!/bin/bash -l
## grids19d.sh -- run R/1_mean/19d_mean_grids.R on Euler as 4 parallel Slurm jobs
## (Cu / Fe x location-only / + covariates), nu = 1/2 as in Run C.
## Usage, from the project root on Euler:  bash R/tools/grids19d.sh
##   (submits itself 4 times; inside a job it runs one element / feature set)
## Logs: logs/g19d_<element>_<set>_<jobid>.log; grids: output_nu12/<element>/results/1_mean/
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G

if [ -z "$SLURM_JOB_ID" ]; then                      # submit mode: one job per element x feature set
  cd "$(dirname "$0")/../.." || exit 1
  mkdir -p logs
  for el in Cu Fe; do
    for st in coords cov; do
      sbatch --job-name="g19d_${el}_${st}" --output="logs/g19d_${el}_${st}_%j.log" "$0" "$el" "$st"
    done
  done
  squeue -u "$USER"
  exit 0
fi

## job mode (working directory = project root, where the jobs were submitted)
module load stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake
export R_LIBS_USER="$HOME/R/lib"
NCPU="${SLURM_CPUS_PER_TASK:-8}"
echo "[g19d] TARGET=$1 GRID_SETS=$2 on $NCPU cores, $(date)"
Rscript -e "FIX_NU <- 0.5; TARGET <- '$1'; GRID_SETS <- '$2'; TUNE_THREADS <- ${NCPU}L; RF_THREADS <- ${NCPU}L; source('R/1_mean/19d_mean_grids.R')"
echo "[g19d] done $(date)"
