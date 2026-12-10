#!/bin/bash

#SBATCH --job-name=nmf_enrichment_full25423
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/scratch/ssaiphoo/nmf_full/logs/enrichment_full25423_%j.out
#SBATCH --error=/scratch/ssaiphoo/nmf_full/logs/enrichment_full25423_%j.err

set -euo pipefail

PROJECT_DIR="/scratch/ssaiphoo/nmf_full"

cd "${PROJECT_DIR}"

mkdir -p "${PROJECT_DIR}/logs"

module load StdEnv/2023
module load r/4.5.0

export R_LIBS_USER="${PROJECT_DIR}/R-library/4.5"

echo "========================================"
echo "NMF Consensus MSigDB Enrichment"
echo "Job ID: ${SLURM_JOB_ID}"
echo "Node: $(hostname)"
echo "Start time: $(date)"
echo "Project directory: ${PROJECT_DIR}"
echo "R library: ${R_LIBS_USER}"
echo "========================================"

Rscript "${PROJECT_DIR}/scripts/run_consensus_enrichment_full25423.R"

echo "========================================"
echo "Enrichment analysis completed"
echo "End time: $(date)"
echo "========================================"
