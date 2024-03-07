#! /usr/bin/env bash
#SBATCH -J ExampleJob
#SBATCH -A VROOMANS-SL3-CPU
#SBATCH -c 24
#SBATCH --time=12:00:00
#SBATCH --array=0-4
#SBATCH -p icelake

# Exit immediatly if a command exits with a non-zero exit status
set -e

. /etc/profile.d/modules.sh
module purge
module load rhel8/default-icl

# Print every command we run to stdout
set -x

cd "/home/so462/rds/hpc-work/evo_framework" || exit

./build/evo \
  --n-generations=30000 \
  --n-threads="${SLURM_CPUS_PER_TASK}" \
  --run-name="${SLURM_JOB_NAME}_${SLURM_ARRAY_TASK_ID}" \
  --output-dir="./results"
  #--recover-run=./results/${SLURM_JOB_NAME}_${SLURM_ARRAY_TASK_ID}
