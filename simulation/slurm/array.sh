#!/usr/bin/env bash
#SBATCH --job-name=nn-gt
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=72:00:00
#SBATCH --output=slurm-%A_%a.out

# =============================================================================
# Neural Network Models for Group Testing Data
# File: array.sh
# Last updated: December 31, 2026
#
# Description:
#   Runs data generation, one original fit, or a range of NN bootstrap
#   replicates for the dataset given by SLURM_ARRAY_TASK_ID.
# =============================================================================

# Submit from the repository root. Supply site-specific account, partition,
# time and memory options to sbatch. Load R and a C++ compiler before submission.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the repository root}"
id=${SLURM_ARRAY_TASK_ID:?Supply --array=1-500 or a subset}
[[ -f simulation/run.R ]] || { echo "Missing simulation/run.R" >&2; exit 2; }
if [[ ! $id =~ ^[1-9][0-9]{0,2}$ ]] || (( id > 500 )); then
  echo "Dataset ID must be 1-500" >&2
  exit 2
fi

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
case "${1:-}" in
  data)      [[ $# == 2 ]] || exit 2; args=(data "$2" "$id") ;;
  fit)       [[ $# == 3 ]] || exit 2; args=(fit "$2" "$3" "$id") ;;
  bootstrap) [[ $# == 4 ]] || exit 2; args=(bootstrap "$2" "$id" "$3" "$4") ;;
  *) echo "Expected data MODEL, fit MODEL METHOD, or bootstrap MODEL FIRST LAST" >&2
     exit 2 ;;
esac
exec Rscript --vanilla simulation/run.R "${args[@]}"
