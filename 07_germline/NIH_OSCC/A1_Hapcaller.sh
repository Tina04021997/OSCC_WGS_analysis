#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 150:00:00
#SBATCH --mem=80G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=germline_call_NIH
#SBATCH --array=1-113
#SBATCH --output=./logs.o/germline_call_HC_%A_%a.o
#SBATCH --error=./logs.e/germline_call_HC_%A_%a.e

COHORT=NIH_OSCC
WORKDIR=/path/to/OSCC_project/germline_analysis
NORMAL_LIST=${WORKDIR}/${COHORT}/NIH_OSCC.txt
REF=/path/to/pipeline_resources/GRCh38_ref/GRCh38.d1.vd1.fa
GATK=/path/to/pipeline_resources/gatk-4.6.0.0/gatk
GENE_INTERVALS=${WORKDIR}/new_targets_hg38.bed

mkdir -p ${WORKDIR}/${COHORT}/gvcf ./logs.o ./logs.e

# NOTE: no header row in this file — NR==idx, not idx+1
SAMPLE=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx {print $1}' ${NORMAL_LIST} | tr -d '\r')
NORMAL_BAM=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx {print $2}' ${NORMAL_LIST} | tr -d '\r')

echo "Cohort:                        ${COHORT}"
echo "Calling germline variants for: ${SAMPLE}"
echo "Normal BAM:                    ${NORMAL_BAM}"
echo "Interval list:                 ${GENE_INTERVALS}"

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

${GATK} HaplotypeCaller \
    -R ${REF} \
    -I ${NORMAL_BAM} \
    -L ${GENE_INTERVALS} \
    -O ${WORKDIR}/${COHORT}/gvcf/${SAMPLE}.g.vcf.gz \
    -ERC GVCF \
    --native-pair-hmm-threads 4

conda deactivate