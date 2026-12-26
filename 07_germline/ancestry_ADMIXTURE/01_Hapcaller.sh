#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 12:00:00
#SBATCH --mem=80G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=germline_call_OSCC
#SBATCH --array=1-75%40
#SBATCH --output=./logs.o/germline_call_HC_%A_%a.o
#SBATCH --error=./logs.e/germline_call_HC_%A_%a.e

REF=/path/to/pipeline_resources/GRCh38_ref/GRCh38.d1.vd1.fa
GATK=/path/to/pipeline_resources/gatk-4.6.0.0/gatk
WORKDIR=/path/to/TCGA_cohort/analysis/ADMIXTURE
NORMAL_LIST=/path/to/TCGA_cohort/analysis/ADMIXTURE/normal_list.txt
HAPMAP_INTERVALS=/path/to/user_dir/Hapmap/hapmap_sites_primary.bed

mkdir -p ${WORKDIR}/gvcf ${WORKDIR}/logs.o ${WORKDIR}/logs.e

# Read this sample's info (file has a header row, so +1 offset)
SAMPLE=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx+1 {print $1}' ${NORMAL_LIST} | tr -d '\r')
NORMAL_BAM=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx+1 {print $2}' ${NORMAL_LIST} | tr -d '\r')

echo "Calling germline variants for: ${SAMPLE}"
echo "Normal BAM:                    ${NORMAL_BAM}"
echo "Interval list:                 ${HAPMAP_INTERVALS}"

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

${GATK} HaplotypeCaller \
    -R ${REF} \
    -I ${NORMAL_BAM} \
    -L ${HAPMAP_INTERVALS} \
    -O ${WORKDIR}/gvcf/${SAMPLE}.g.vcf.gz \
    -ERC GVCF

conda deactivate
