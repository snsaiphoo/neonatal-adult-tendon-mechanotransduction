#!/bin/bash
#SBATCH --job-name=nmf_modules
#SBATCH --time=12:00:00
#SBATCH --mem=200G
#SBATCH --cpus-per-task=8
#SBATCH --output=nmf_modules_%j.out
#SBATCH --error=nmf_modules_%j.err

set -euo pipefail

PROJECT_DIR="$SCRATCH/nmf_full"
cd "$PROJECT_DIR/scripts"

# Check command-line arguments
if [[ $# -ne 2 ]]; then
    echo "Usage: sbatch run_nmf_modules.sh <input_rds> <output_dir>"
    exit 1
fi

INPUT_RDS="$1"
OUTPUT_DIR="$2"

if [[ ! -f "$INPUT_RDS" ]]; then
    echo "ERROR: Input file does not exist: $INPUT_RDS"
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

module load StdEnv/2023
module load r/4.5.0

#export R_LIBS_USER="$SCRATCH/nmf_full/R-library/4.5:$HOME/R/x86_64-pc-linux-gnu-library/4.5"
export R_LIBS_USER="$HOME/R/x86_64-pc-linux-gnu-library/4.5:$SCRATCH/nmf_full/R-library/4.5"

# Limit common numerical libraries to the allocated CPU count.
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"

echo "Job started: $(date)"
echo "Host: $(hostname)"
echo "Scratch project: $PROJECT_DIR"
echo "CPUs: $SLURM_CPUS_PER_TASK"
echo "Memory request: 250G"

Rscript run_nmf_modules_fibrotc_full.R "$INPUT_RDS" "$OUTPUT_DIR"

echo "Job finished: $(date)"
