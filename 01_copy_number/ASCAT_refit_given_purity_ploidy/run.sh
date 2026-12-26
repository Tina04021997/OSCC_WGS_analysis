#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 4:00:00
#SBATCH --mem=32G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=ascat_manual_refit
#SBATCH --array=1        
#SBATCH --output=./logs.o/ascat_refit_%A_%a.o
#SBATCH --error=./logs.e/ascat_refit_%A_%a.e

set -euo pipefail

# ---- EDIT THESE ----
RERUN_LIST=/path/to/Mutographs_cohort/analysis/RESULTS/ASCAT/RE-RUN/ascat_rerun_list.txt  
ASCAT_SCRIPT=/path/to/Mutographs_cohort/analysis/RESULTS/ASCAT/RE-RUN/ascat.r
# Directory each sample is run from (the R script uses ../../../RESULTS/RECALIBRATE/
# relative paths and writes outputs to the working directory, so this must match
# how the automatic run was laid out).
SAMPLE_DIR_TEMPLATE="/path/to/Mutographs_cohort/analysis/RESULTS/ASCAT"
# --------------------

mkdir -p ./logs.o ./logs.e
 
# NOTE: assumes NO header row. If the list has a header, change NR==idx to
# NR==idx+1 below.
LINE=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx' ${RERUN_LIST} | tr -d '\r')
 
if [[ -z "${LINE}" ]]; then
    echo "ERROR: no line ${SLURM_ARRAY_TASK_ID} in ${RERUN_LIST}" >&2
    exit 1
fi
 
SAMPLE=$(echo "${LINE}" | awk -F'\t' '{print $1}')
SEX=$(echo    "${LINE}" | awk -F'\t' '{print $2}')
PURITY=$(echo "${LINE}" | awk -F'\t' '{print $3}')
PLOIDY=$(echo "${LINE}" | awk -F'\t' '{print $4}')
 
if [[ -z "${SAMPLE}" || -z "${SEX}" || -z "${PURITY}" || -z "${PLOIDY}" ]]; then
    echo "ERROR: could not parse 4 tab-separated fields from line ${SLURM_ARRAY_TASK_ID}:" >&2
    echo "  '${LINE}'" >&2
    echo "  parsed: sample='${SAMPLE}' sex='${SEX}' purity='${PURITY}' ploidy='${PLOIDY}'" >&2
    exit 1
fi
 
SAMPLE_DIR="${SAMPLE_DIR_TEMPLATE//\{SAMPLE\}/${SAMPLE}}"
 
echo "=========================================="
echo "Array task : ${SLURM_ARRAY_TASK_ID}"
echo "Sample     : ${SAMPLE}"
echo "Sex        : ${SEX}"
echo "Purity(rho): ${PURITY}"
echo "Ploidy(psi): ${PLOIDY}"
echo "Working dir: ${SAMPLE_DIR}"
echo "=========================================="
 
if [[ ! -d "${SAMPLE_DIR}" ]]; then
    echo "ERROR: sample directory not found: ${SAMPLE_DIR}" >&2
    exit 1
fi
 
cd "${SAMPLE_DIR}"
 
# Relax -e/-u around env setup: conda's init scripts and ~/.bashrc routinely
# reference unset vars and return non-zero, which would otherwise abort the job.
set +eu
source /path/to/anaconda3/etc/profile.d/conda.sh
source ~/.bashrc
conda activate ASCAT
set -eu
 
# Fail early if activation didn't actually work, rather than dying inside R
if ! command -v Rscript >/dev/null 2>&1; then
    echo "ERROR: Rscript not found after 'conda activate ASCAT'." >&2
    exit 1
fi
echo "Using Rscript: $(command -v Rscript)"
 
Rscript ${ASCAT_SCRIPT} "${SAMPLE}" "${SEX}" "${PURITY}" "${PLOIDY}"
 
set +eu
conda deactivate
set -eu
 
echo "[$(date)] Done: ${SAMPLE}"