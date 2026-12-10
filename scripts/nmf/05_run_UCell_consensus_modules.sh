#!/bin/bash

#SBATCH --job-name=UCell_NMF
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=/scratch/ssaiphoo/nmf_full/logs/ucell_%x_%j.out
#SBATCH --error=/scratch/ssaiphoo/nmf_full/logs/ucell_%x_%j.err

set -euo pipefail

PROJECT_DIR="/scratch/ssaiphoo/nmf_full"

cd "${PROJECT_DIR}"
mkdir -p "${PROJECT_DIR}/logs"

module load StdEnv/2023
module load r/4.5.0

export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5:${PROJECT_DIR}/R-library/4.5"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

 echo "========================================"
echo "UCell scoring of NMF consensus modules"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"
echo "Start time: $(date)"
echo "Project directory: ${PROJECT_DIR}"
echo "R library: ${R_LIBS_USER}"
echo "CPUs: ${SLURM_CPUS_PER_TASK}"
echo "Memory: 64G"
echo "========================================"

Rscript "${PROJECT_DIR}/scripts/run_UCell_consensus_modules.R"

echo "========================================"
echo "UCell scoring completed"
echo "End time: $(date)"
echo "========================================"
