#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 120:00:00
#SBATCH --mem=120G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=Delly_geno_PON
#SBATCH --array=1-127
#SBATCH --output=./logs.o/delly_geno_PON_%A_%a.o
#SBATCH --error=./logs.e/delly_geno_PON_%A_%a.e

DELLY=/path/to/software/delly_v1.7.2_linux_x86_64bit
REF=/path/to/Mutographs_cohort/hg38_genome.fa
EXCL=/path/to/pipeline_resources/Databases/GRCh38/Delly/hg38.cen
WORKDIR=/path/to/Mutographs_cohort/analysis/RESULTS/POST/Delly
TUMOR_LIST=${WORKDIR}/tumor_list.txt
NORMAL_LIST=${WORKDIR}/normal_list.txt

# Read this tumor's info
SAMPLE=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx+1 {print $1}' ${TUMOR_LIST} | tr -d '\r')
TUMOR_BAM=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx+1 {print $2}' ${TUMOR_LIST} | tr -d '\r')

echo "Genotyping tumor: ${SAMPLE}"
echo "Tumor BAM:        ${TUMOR_BAM}"

# Build list of unique normal BAMs (deduplicated by path).
# HNC8133_2 and HNC8133_3 share the same BAM file; passing it twice would cause
# a duplicate sample name error in delly call. sort -u deduplicates by BAM path.
ALL_NORMAL_BAMS=$(tail -n +2 ${NORMAL_LIST} | awk '{print $2}' | tr -d '\r' | sort -u | tr '\n' ' ')

echo "Using $(tail -n +2 ${NORMAL_LIST} | awk '{print $2}' | tr -d '\r' | sort -u | wc -l) unique normal BAMs as PON"

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate ASCAT

# Step 3: Jointly genotype this tumor + all unique normals at this tumor's pre-filtered sites.
# Follows the official Delly workflow: one tumor's site list, all controls together.
# Tumor BAM must be listed first.
$DELLY call \
    -g ${REF} \
    -v ${WORKDIR}/bcf/${SAMPLE}.pre.bcf \
    -o ${WORKDIR}/bcf/${SAMPLE}_geno.bcf \
    -x ${EXCL} \
    -q 20 \
    -s 15 \
    ${TUMOR_BAM} ${ALL_NORMAL_BAMS}

conda deactivate

conda activate evc_main

bcftools index -f ${WORKDIR}/bcf/${SAMPLE}_geno.bcf

conda deactivate
