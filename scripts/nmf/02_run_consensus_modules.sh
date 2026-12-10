#!/bin/bash

#SBATCH --job-name=nmf_consensus
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=/scratch/ssaiphoo/nmf_full/logs/consensus_%x_%j.out
#SBATCH --error=/scratch/ssaiphoo/nmf_full/logs/consensus_%x_%j.err

set -euo pipefail

# ============================================================
# 1. Project configuration
# ============================================================

PROJECT_DIR="/scratch/ssaiphoo/nmf_full"

# Dataset supplied as first command-line argument
DATASET="${1:-}"

VALID_DATASETS=(
    adult_control
    adult_injured
    adult_neo_full
    neonate_control
    neonate_injured
    all_12
)


# ============================================================
# 2. Validate dataset argument
# ============================================================

if [[ -z "${DATASET}" ]]; then
    echo "ERROR: No dataset provided."
    echo ""
    echo "Usage:"
    echo "sbatch slurm/run_consensus_modules.sh adult_control"
    exit 1
fi

if [[ ! " ${VALID_DATASETS[*]} " =~ " ${DATASET} " ]]; then
    echo "ERROR: Invalid dataset: ${DATASET}"
    echo ""
    echo "Valid datasets:"
    printf '%s\n' "${VALID_DATASETS[@]}"
    exit 1
fi


# ============================================================
# 3. Set up environment
# ============================================================

mkdir -p "${PROJECT_DIR}/logs"

cd "${PROJECT_DIR}"

module load StdEnv/2023
module load r/4.5.0

export R_LIBS_USER="$SCRATCH/nmf_full/R-library/4.5"


# ============================================================
# 4. Run consensus analysis
# ============================================================

echo "========================================"
echo "NMF Consensus Module Analysis"
echo "========================================"

echo "Dataset: ${DATASET}"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"
echo "Start time: $(date)"

echo "Project directory: ${PROJECT_DIR}"
echo "R library: ${R_LIBS_USER}"

echo "========================================"

Rscript \
    "${PROJECT_DIR}/scripts/run_consensus_modules.R" \
    "${DATASET}"


# ============================================================
# 5. Completion
# ============================================================

echo "========================================"
echo "Consensus analysis completed"
echo "Dataset: ${DATASET}"
echo "End time: $(date)"
echo "========================================"
