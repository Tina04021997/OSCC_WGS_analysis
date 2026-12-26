#!/bin/bash
# HaplotypeCaller (GVCF mode) on the APOBEC3A/3B region only, one array task per normal.
# Writes to <COHORT>/gvcf_APOBEC/ so the existing gene-panel gVCFs in <COHORT>/gvcf/ are NOT touched.
#
# Submit (array size = number of lines in the normal list):
#   COHORT=NIH_OSCC
#   sbatch --array=1-$(wc -l < $WORKDIR/$COHORT/$COHORT.txt) B1_Hapcaller_APOBEC.sh $COHORT
#
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 4:00:00
#SBATCH --mem=16G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=apobec_HC
#SBATCH --output=./logs.o/apobec_HC_%A_%a.o
#SBATCH --error=./logs.e/apobec_HC_%A_%a.e

COHORT=${1:?usage: sbatch --array=1-N B1_Hapcaller_APOBEC.sh <COHORT>}
WORKDIR=/path/to/OSCC_project/germline_analysis
NORMAL_LIST=${WORKDIR}/${COHORT}/${COHORT}.txt          # sample <tab> normal BAM, no header
REF=/path/to/pipeline_resources/GRCh38_ref/GRCh38.d1.vd1.fa
GATK=/path/to/pipeline_resources/gatk-4.6.0.0/gatk
# APOBEC3A-APOBEC3B (targets_hg38_APOBEC.bed = chr22:38952240-38993304) plus ~50 kb of flank each side,
# so the same gVCF can also be used to compare read depth inside the deletion with the flanks.
REGION=chr22:38900000-39050000
OUTDIR=${WORKDIR}/${COHORT}/gvcf_APOBEC

mkdir -p ${OUTDIR}

SAMPLE=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx {print $1}' ${NORMAL_LIST} | tr -d '\r')
NORMAL_BAM=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx {print $2}' ${NORMAL_LIST} | tr -d '\r')
echo "Cohort: ${COHORT}   Sample: ${SAMPLE}   BAM: ${NORMAL_BAM}   Region: ${REGION}"
if [[ -z ${SAMPLE} || ! -s ${NORMAL_BAM} ]]; then echo "ERROR: sample or BAM missing for task ${SLURM_ARRAY_TASK_ID}"; exit 1; fi

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main
set -eo pipefail

${GATK} HaplotypeCaller \
    -R ${REF} \
    -I ${NORMAL_BAM} \
    -L ${REGION} \
    -O ${OUTDIR}/${SAMPLE}.g.vcf.gz \
    -ERC GVCF \
    --native-pair-hmm-threads 2

echo "DONE ${SAMPLE}"
