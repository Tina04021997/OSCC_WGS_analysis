#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 20:00:00
#SBATCH --mem=60G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=Delly_filter
#SBATCH --array=1-127
#SBATCH --output=./logs.o/delly_filter_%A_%a.o
#SBATCH --error=./logs.e/delly_filter_%A_%a.e

set -euo pipefail

DELLY=/path/to/software/delly_v1.7.2_linux_x86_64bit
WORKDIR=/path/to/Mutographs_cohort/analysis/RESULTS/POST/Delly
TUMOR_LIST=${WORKDIR}/tumor_list.txt
NORMAL_LIST=${WORKDIR}/normal_list.txt

SAMPLE=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx+1 {print $1}' ${TUMOR_LIST} | tr -d '\r')
TUMOR_BAM=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx+1 {print $2}' ${TUMOR_LIST} | tr -d '\r')

echo "Post-filtering: ${SAMPLE}"
echo "Tumor BAM:      ${TUMOR_BAM}"

source /path/to/anaconda3/etc/profile.d/conda.sh

# Extract SM tags using samtools env.
# awk-based extraction is portable and avoids grep -oP tab-handling issues in SLURM.
# Deduplicate normals by BAM path (sort -u) to match unique BAMs passed in Script 2.
conda activate samtools

TUMOR_SM=$(samtools view -H ${TUMOR_BAM} | grep "^@RG" | awk '{for(i=1;i<=NF;i++) if($i~/^SM:/) {sub("SM:","",$i); print $i; exit}}')
echo "Tumor SM tag: ${TUMOR_SM}"

# Build sample.tsv: tumor + all unique normal SM tags as control
printf "${TUMOR_SM}\ttumor\n" > ${WORKDIR}/bcf/${SAMPLE}_all_samples.tsv

tail -n +2 ${NORMAL_LIST} | awk '{print $2}' | tr -d '\r' | sort -u | while read bam; do
    SM=$(samtools view -H ${bam} | grep "^@RG" | awk '{for(i=1;i<=NF;i++) if($i~/^SM:/) {sub("SM:","",$i); print $i; exit}}')
    printf "${SM}\tcontrol\n"
done >> ${WORKDIR}/bcf/${SAMPLE}_all_samples.tsv

echo "sample.tsv contents (first 5 lines):"
head -5 ${WORKDIR}/bcf/${SAMPLE}_all_samples.tsv

conda deactivate

# Step 4: Post-filter for somatic SVs using all unique normals as PON
conda activate ASCAT

$DELLY filter -f somatic \
    -o ${WORKDIR}/bcf/${SAMPLE}.somatic.bcf \
    -s ${WORKDIR}/bcf/${SAMPLE}_all_samples.tsv \
    ${WORKDIR}/bcf/${SAMPLE}_geno.bcf

conda deactivate