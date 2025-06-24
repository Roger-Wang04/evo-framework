#!/usr/bin/env bash
#
# Exit immediately if a command exits with a non-zero exit status
set -e
# Print every command we run to stdout
set -x

get_last_gen() {
  ssh cam "ls -1av ${1}/best_agent_*.json | tail -1 | grep -oP '(?<=best_agent_)[0-9]+'"
}

if [ -z "$1" ]; then
  echo "Missing positional argument (the run name)"
  exit 1
fi

HPC_USER=so462
HPC_PATH="/home/${HPC_USER}/rds/hpc-work/evo-framework"
# HPC_HOST=login-icelake.hpc.cam.ac.uk
# HPC_HOST_FULL="${HPC_USER}@${HPC_HOST}"
HPC_HOST_FULL="cam"

run_name=$1
gen=$2
run_ids=(25 26 27 28 29 30 31 32 33 34)
copy_files=(parameters.json best_agent_GEN.json population_GEN.cbor)

for run_id in "${run_ids[@]}"; do
  run_name_id="${run_name}_${run_id}"
  mkdir -p "./results/$run_name_id"

  if [[ -z $gen ]]; then
    gen=$(get_last_gen "${HPC_PATH}/results/${run_name_id}")
  fi

  echo "Copying generation $gen"

  copy_files_run=( "${copy_files[@]/GEN/$gen}" )

  # Prefix the full path to the result files
  copy_files_run=( "${copy_files_run[@]/#/"${HPC_HOST_FULL}:${HPC_PATH}/results/${run_name_id}/"}" )

  scp ${copy_files_run[*]} "./results/$run_name_id"
done
