#! /usr/bin/env bash
#SBATCH -J Symmetric
#SBATCH -A VROOMANS-SL3-CPU
#SBATCH -c 32
#SBATCH --time=12:00:00
#SBATCH --array=9
#SBATCH -p sapphire

# Exit immediatly if a command exits with a non-zero exit status
set -e

. /etc/profile.d/modules.sh
module purge
module load rhel8/default-icl

# Print every command we run to stdout
set -x

cd "/home/so462/rds/hpc-work/evo-framework" || exit

n_gens=30000
n_threads=$SLURM_CPUS_PER_TASK
run_name="${SLURM_JOB_NAME}_${SLURM_ARRAY_TASK_ID}"
overwrite_params=$(cat <<-END
  {
    "morphology_database": "./databases/petal_database_320_voronoi_n1000_symmetric"
  }
END
)


if [[ $1 = "recover" ]]; then
  # Recover run
  echo "!!! Recovering"
  ./new_build/evo \
    --n-generations=$n_gens \
    --n-threads="${SLURM_CPUS_PER_TASK}" \
    --overwrite-parameters="$overwrite_params" \
    --recover-run="./results/$run_name"
else
  # Start new run
  ./new_build/evo \
    --n-generations=$n_gens \
    --n-threads="${SLURM_CPUS_PER_TASK}" \
    --overwrite-parameters="$overwrite_params" \
    --run-name="$run_name" \
    --output-dir="./results"
fi
