#!/bin/bash
## grids19d.sh -- submit R/1_mean/19d_mean_grids.R as 4 parallel Slurm jobs on Euler
## (Cu / Fe x location-only / + covariates), nu = 1/2 as in Run C.
## Usage, from the project root on Euler:  bash R/tools/grids19d.sh
## Logs: logs/g19d_<element>_<set>_<jobid>.log; grids: output_nu12/<element>/results/1_mean/
cd "$(dirname "$0")/../.." || exit 1
mkdir -p logs
MODS="stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake"
NCPU=8
for el in Cu Fe; do
  for st in coords cov; do
    sbatch --time=01:30:00 --cpus-per-task=$NCPU --mem-per-cpu=2G \
      --job-name="g19d_${el}_${st}" --output="logs/g19d_${el}_${st}_%j.log" \
      --wrap="module load $MODS && export R_LIBS_USER=\$HOME/R/lib && Rscript -e 'FIX_NU <- 0.5; TARGET <- \"$el\"; GRID_SETS <- \"$st\"; TUNE_THREADS <- ${NCPU}L; RF_THREADS <- ${NCPU}L; source(\"R/1_mean/19d_mean_grids.R\")'"
  done
done
squeue -u "$USER"
