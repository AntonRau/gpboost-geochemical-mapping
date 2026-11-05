#!/bin/bash -l
## bench_gp_approx.sh -- run time of the GP steps, exact GP vs Vecchia (R/tools/bench_gp_approx.R), on Euler.
## ONE job: both variants run at the same time on the same node, each with half of the cores (one R master +
## NW single-threaded workers), so they see the same hardware. Cu, nu = 1/2, 10 random tuning combinations.
## Outputs (main results untouched): output_nu12_bench_exact/Cu/ and output_nu12_bench_vecchia/Cu/
##   results/bench_step_times.csv       minutes per step
##   output_nu12_bench_vecchia/Cu/results/bench_compare_{steps,folds,rmse}.csv   both side by side
## Logs: logs/bench_gp_approx_<job>.log (this script), logs/bench_{exact,vecchia}_<job>.log (the two runs)
## Usage, from the project root on Euler:  mkdir -p logs; sbatch R/tools/bench_gp_approx.sh
#SBATCH --job-name=bench_vecchia
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem-per-cpu=4g
#SBATCH --time=72:00:00
#SBATCH --output=logs/bench_gp_approx_%j.log

module load stack/2024-06 gcc/12.2.0 r/4.5.1 gdal/3.6.3 geos/3.9.1 proj sqlite libtiff curl udunits cmake
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
mkdir -p logs
NCPU="${SLURM_CPUS_PER_TASK:-64}"
NW=$(( NCPU / 2 - 1 ))
NN=30                                               # Vecchia neighbours
echo "[bench] start $(date) on $(hostname): $(lscpu | grep 'Model name' | sed 's/.*: *//'), $NW workers per variant"

for v in none vecchia; do
  if [ "$v" = none ]; then sfx=bench_exact; else sfx=bench_vecchia; fi
  ## the environment variables reach every worker process; the R variables are set for the master
  OUT_SUFFIX=$sfx GP_APPROX=$v GP_NUM_NEIGHBORS=$NN NUM_TRY_NESTED=10 \
    Rscript -e "TARGET <- 'Cu'; FIX_NU <- 0.5; GP_APPROX <- '$v'; GP_NUM_NEIGHBORS <- ${NN}L; NUM_TRY_NESTED <- 10L; OUT_SUFFIX <- '$sfx'; N_WORKERS <- ${NW}L; source('R/tools/bench_gp_approx.R')" \
    > "logs/bench_${sfx#bench_}_${SLURM_JOB_ID}.log" 2>&1 &
  echo "[bench] $v started (pid $!) -> logs/bench_${sfx#bench_}_${SLURM_JOB_ID}.log"
done
wait
echo "[bench] both variants done $(date)"
Rscript -e "BENCH_COMPARE <- TRUE; source('R/tools/bench_gp_approx.R')"
echo "[bench] end $(date)"
