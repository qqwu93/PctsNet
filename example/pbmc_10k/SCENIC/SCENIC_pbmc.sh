#!/usr/bin/env bash
#SBATCH --job-name=pbmc_10k_scenic
#SBATCH --time=80:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err

set -euo pipefail
if [[ $# -ne 3 ]]; then
  echo "Usage: sbatch SCENIC_pbmc.sh INPUT_LOOM DATABASE_DIR OUTPUT_DIR" >&2
  exit 2
fi

# Submit from the repository root with the SCENIC R environment active.
cd "${SLURM_SUBMIT_DIR:-$PWD}"
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
exec Rscript --vanilla example/pbmc_10k/SCENIC/SCENIC_pbmc.R \
  "$1" "$2" "$3" "${SLURM_CPUS_PER_TASK:-8}"
