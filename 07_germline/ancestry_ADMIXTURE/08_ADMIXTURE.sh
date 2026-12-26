#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 24:00:00
#SBATCH --mem=40G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=admixture_k4
#SBATCH --output=/path/to/TCGA_cohort/analysis/ADMIXTURE/logs.o/admixture_k4_%j.o
#SBATCH --error=/path/to/TCGA_cohort/analysis/ADMIXTURE/logs.e/admixture_k4_%j.e

WORKDIR=/path/to/TCGA_cohort/analysis/ADMIXTURE
MERGED=${WORKDIR}/merged/HNC_1KG_merged
ADMIXTURE_DIR=${WORKDIR}/admixture_results

mkdir -p ${ADMIXTURE_DIR} \
         ${WORKDIR}/logs.o \
         ${WORKDIR}/logs.e

# Verify merged dataset exists
if [ ! -f "${MERGED}.bed" ]; then
    echo "[ERROR] Merged dataset not found: ${MERGED}.bed"
    echo "[ERROR] Make sure script 07 completed successfully"
    exit 1
fi

ADMIXTURE=/path/to/software/admixture_linux-1.4.0/admixture

# Verify admixture binary exists
if [ ! -f "${ADMIXTURE}" ]; then
    echo "[ERROR] admixture binary not found: ${ADMIXTURE}"
    exit 1
fi

echo "Running ADMIXTURE with k=4"
echo "Input: ${MERGED}.bed"
echo "SNPs: $(wc -l < ${MERGED}.bim)"
echo "Samples: $(wc -l < ${MERGED}.fam)"

# ADMIXTURE writes output files to the current working directory
# using the basename of the input .bed file
# So we cd to the output directory and pass the full path to the bed file
cd ${ADMIXTURE_DIR}

# --cv: 5-fold cross-validation
# -j8: use 8 threads
${ADMIXTURE} --cv -j8 ${MERGED}.bed 4 | tee admixture_k4.log

echo ""
echo "=========================================="
echo "ADMIXTURE complete"
echo "=========================================="

# Output files will be named after the input basename: HNC_1KG_merged.4.Q / .4.P
if [ ! -f "${ADMIXTURE_DIR}/HNC_1KG_merged.4.Q" ]; then
    echo "[ERROR] Output .Q file not found. Check admixture_k4.log for errors."
    exit 1
fi

echo "Output files:"
ls -lh ${ADMIXTURE_DIR}/HNC_1KG_merged.4.*

echo ""
echo "Cross-validation error (lower = better fit):"
grep "CV error" ${ADMIXTURE_DIR}/admixture_k4.log

echo ""
echo "To link Q rows to sample IDs:"
echo "  paste ${MERGED}.fam ${ADMIXTURE_DIR}/HNC_1KG_merged.4.Q | head"