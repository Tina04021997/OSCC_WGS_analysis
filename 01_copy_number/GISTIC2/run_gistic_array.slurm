#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 20:00:00
#SBATCH --mem=32G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=OSCC_GISTIC2
#SBATCH --array=1-3
#SBATCH --output=./logs.o/gistic2_%A_%a.o
#SBATCH --error=./logs.e/gistic2_%A_%a.e

# ------------------------------------------------------------------
# Runs GISTIC2 separately for each of 3 OSCC cohorts:
#   1 = Mutograph_OSCC
#   2 = TCGA_OSCC
#   3 = TW_OSCC
#
# Submit all three:      sbatch run_gistic_array.slurm
# Submit just one, e.g.: sbatch --array=2 run_gistic_array.slurm
#
# NOTE: submit this script from a directory that already contains
# ./logs.o and ./logs.e, and keep it in the same folder as
# ascat_to_gistic.py.
# ------------------------------------------------------------------

set -euo pipefail

# ---- activate the conda env with pandas/numpy (base has pandas 2.2.2, numpy 1.26.4) ----
source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate base

# ---- EDIT to match the GISTIC2 install ----
GISTIC_DIR=/path/to/software/GISTIC2
MCR_ROOT=${GISTIC_DIR}/MATLAB_Compiler_Runtime/v83
REFGENE=${GISTIC_DIR}/refgenefiles/hg38.UCSC.add_miR.160920.refgene.mat 
# ---------------------------------------------

export LD_LIBRARY_PATH=${MCR_ROOT}/runtime/glnxa64:${MCR_ROOT}/bin/glnxa64:${MCR_ROOT}/sys/os/glnxa64:${LD_LIBRARY_PATH:-}
export XAPPLRESDIR=${MCR_ROOT}/X11/app-defaults
unset DISPLAY

PROJECT_ROOT=/path/to/OSCC_project
OUT_ROOT=${PROJECT_ROOT}/GISTIC2
# NOTE: don't derive this from BASH_SOURCE -- SLURM copies the submitted
# script into a per-job spool directory before executing it, so
# ${BASH_SOURCE[0]} resolves to that spool copy's path, not to where
# ascat_to_gistic.py actually lives. Hardcode it instead.
CONVERT_SCRIPT=${OUT_ROOT}/ascat_to_gistic.py

# cohort name (index 1..3, matching --array=1-3) -> ASCAT segments directory
COHORTS=("" Mutograph_OSCC TCGA_OSCC TW_OSCC)
ASCAT_DIRS=(
  ""
  "${PROJECT_ROOT}/CN_signature/Mutograph_OSCC/ASCAT_segments"
  "${PROJECT_ROOT}/CN_signature/TCGA_OSCC/ASCAT_segments"
  "${PROJECT_ROOT}/CN_signature/TW_OSCC/ASCAT_segments"
)

# LogR directories per cohort, for real (not estimated) marker counts.
# TW's are scattered across 4 batch folders -- ascat_to_gistic.py searches
# all of them in order and falls back to the density estimate per-sample
# if a sample isn't found in any of them.
LOGR_DIRS=(
  ""
  "/path/to/Mutographs_cohort/analysis/RESULTS/ASCAT"
  "/path/to/TCGA_cohort/analysis/RESULTS/ASCAT /path/to/TCGA_cohort/analysis2/ASCAT"
  "/path/to/TW_cohort/Third_cancer/batch1/RESULTS/ASCAT /path/to/TW_cohort/Third_cancer/batch2/RESULTS/ASCAT /path/to/TW_cohort/Third_cancer/batch3/RESULTS/ASCAT /path/to/TW_cohort/Third_cancer/batch4/RESULTS/ASCAT"
)

i=${SLURM_ARRAY_TASK_ID}
COHORT=${COHORTS[$i]}
ASCAT_DIR=${ASCAT_DIRS[$i]}
LOGR_DIR=${LOGR_DIRS[$i]}
COHORT_OUT=${OUT_ROOT}/${COHORT}
mkdir -p "${COHORT_OUT}"

echo "[$(date)] ================================"
echo "[$(date)] Cohort:     ${COHORT}"
echo "[$(date)] ASCAT dir:  ${ASCAT_DIR}"
echo "[$(date)] LogR dir(s):${LOGR_DIR}"
echo "[$(date)] Output dir: ${COHORT_OUT}"
echo "[$(date)] ================================"

# 1. Convert every per-sample ASCAT segment file in this cohort's folder
#    into one multi-sample GISTIC-format seg file, using real marker
#    counts from LogR where available (LOGR_DIR intentionally unquoted
#    below: TW's value is a space-separated list of 4 batch directories,
#    and word-splitting it is what lets argparse's nargs='+' pick them
#    all up as separate --logr-dir arguments).
SEG_FILE=${COHORT_OUT}/${COHORT}.gistic_seg.txt
python3 "${CONVERT_SCRIPT}" --dir "${ASCAT_DIR}" --logr-dir ${LOGR_DIR} -o "${SEG_FILE}"

# 2. Run GISTIC2
# gistic2 is a wrapper script that internally calls ./gp_gistic2_from_seg
# via a RELATIVE path -- it only resolves if the working directory is the
# GISTIC2 install dir itself. -b/-seg/-refgene below are all absolute
# paths, so cd'ing here is safe and doesn't affect them.
cd "${GISTIC_DIR}"
"${GISTIC_DIR}/gistic2" \
  -b "${COHORT_OUT}" \
  -seg "${SEG_FILE}" \
  -refgene "${REFGENE}" \
  -genegistic 1 \
  -broad 1 \
  -brlen 0.98 \
  -conf 0.95 \
  -armpeel 1 \
  -savegene 1 \
  -gcm extreme \
  -qvt 0.25 \
  -js 4 \
  -maxspace 10000 \
  -maxseg 10000 \
  -rx 1

echo "[$(date)] Done: ${COHORT}"
