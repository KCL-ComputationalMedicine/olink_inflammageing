#!/bin/sh
#SBATCH --job-name=RF.LDSC
#SBATCH --output=/scratch/users/k1634508/Olink/stdout/metabo.LDSC/LDSC.%x.%j.stdout
#SBATCH --error=/scratch/users/k1634508/Olink/stdout/metabo.LDSC/LDSC.%x.%j.stderr
#SBATCH --mem=8G
#SBATCH --time=0-1:00
#SBATCH --array=1-85

# Exit on error, unset variable usage, or pipe failure
set -euo pipefail

# Purge any loaded modules
module purge > /dev/null 2>&1
conda activate base

# Activate conda environment with LDSC
if ! source activate ldsc; then
    echo "Error: Failed to activate ldsc environment" >&2
    exit 1
fi

# Define paths
LDSC_DIR="/users/k1634508/ldsc"
OUT_DIR="LDSC_results"
PAIR_FILE="test_set"

# Extract the filenames for this array task
file1=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$PAIR_FILE" | cut -f1)
file2=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$PAIR_FILE" | cut -f2)

# Define output file prefix
mkdir -p ${OUT_DIR}/stats/
OUT_PREFIX="${OUT_DIR}/stats/${file1}_vs_${file2}"

# Run LDSC
python "$LDSC_DIR/ldsc.py" \
  --rg "${OUT_DIR}/${file1}_ldsc.gz,${OUT_DIR}/${file2}_ldsc.gz" \
  --ref-ld-chr "${LDSC_DIR}/eur_w_ld_chr/" \
  --w-ld-chr "${LDSC_DIR}/eur_w_ld_chr/" \
  --out "${OUT_PREFIX}_ldsc"

# Deactivate environment
conda deactivate
