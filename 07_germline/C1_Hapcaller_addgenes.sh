#!/bin/bash
# HaplotypeCaller (GVCF mode) on the driver genes missing from the gene panel
# (targets_hg38_addgenes.bed: HUWE1, USP9X, MYH9, TGFBR2, ANKRD11), one array task per normal.
# Writes to <COHORT>/gvcf_addgenes/; the existing <COHORT>/gvcf/ is not touched.
# Same tool, reference and options as A1_Hapcaller.sh. A finished sample is skipped on a rerun.
#
# Submitted by C_submit_all.sh. By hand:
#   sbatch --array=1-<number of normals> C1_Hapcaller_addgenes.sh <COHORT>
#
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 8:00:00
#SBATCH --mem=16G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=addgenes_HC
#SBATCH --output=./logs.o/addgenes_HC_%A_%a.o
#SBATCH --error=./logs.e/addgenes_HC_%A_%a.e

COHORT=${1:?usage: sbatch --array=1-N C1_Hapcaller_addgenes.sh <COHORT>}
source ${GERMLINE_WORKDIR:-/path/to/OSCC_project/germline_analysis}/C_common.sh

NORMAL_LIST=${WORKDIR}/${COHORT}/${COHORT}.txt          # sample <tab or space> normal BAM, no header
OUTDIR=${WORKDIR}/${COHORT}/gvcf_addgenes
mkdir -p ${OUTDIR}

SAMPLE=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx {print $1}' ${NORMAL_LIST} | tr -d '\r')
NORMAL_BAM=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx {print $2}' ${NORMAL_LIST} | tr -d '\r')
echo "Cohort: ${COHORT}   Sample: ${SAMPLE}   BAM: ${NORMAL_BAM}"
echo "Regions: ${ADD_BED}"; cat ${ADD_BED}
if [[ -z ${SAMPLE} || ! -s ${NORMAL_BAM} ]]; then echo "ERROR: sample or BAM missing for task ${SLURM_ARRAY_TASK_ID}"; exit 1; fi
if [[ ! -s ${ADD_BED} ]]; then echo "ERROR: ${ADD_BED} missing (run C_submit_all.sh)"; exit 1; fi

OUT=${OUTDIR}/${SAMPLE}.g.vcf.gz
if [[ -s ${OUT} && -s ${OUT}.tbi && -e ${OUT}.done ]]; then echo "already done: ${OUT}"; exit 0; fi
rm -f ${OUT} ${OUT}.tbi ${OUT}.done

source ${CONDA_SH}
conda activate evc_main
set -eo pipefail

${GATK} HaplotypeCaller \
    -R ${REF} \
    -I ${NORMAL_BAM} \
    -L ${ADD_BED} \
    -O ${OUT} \
    -ERC GVCF \
    --native-pair-hmm-threads 2

touch ${OUT}.done
echo "DONE ${SAMPLE}"
