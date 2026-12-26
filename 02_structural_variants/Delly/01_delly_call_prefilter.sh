#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 60:00:00
#SBATCH --mem=60G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=Delly_call
#SBATCH --array=1-127
#SBATCH --output=./logs.o/delly_call_%A_%a.o
#SBATCH --error=./logs.e/delly_call_%A_%a.e

DELLY=/path/to/software/delly_v1.7.2_linux_x86_64bit
REF=/path/to/Mutographs_cohort/hg38_genome.fa
EXCL=/path/to/pipeline_resources/Databases/GRCh38/Delly/hg38.cen
WORKDIR=/path/to/Mutographs_cohort/analysis/RESULTS/POST/Delly
TUMOR_LIST=${WORKDIR}/tumor_list.txt
NORMAL_LIST=${WORKDIR}/normal_list.txt

mkdir -p ${WORKDIR}/bcf ${WORKDIR}/logs.o ${WORKDIR}/logs.e

# NR==idx+1 skips the header line; tr -d '\r' strips Windows line endings
SAMPLE=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx+1 {print $1}' ${TUMOR_LIST} | tr -d '\r')
TUMOR_BAM=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx+1 {print $2}' ${TUMOR_LIST} | tr -d '\r')
NORMAL_BAM=$(awk -v idx=${SLURM_ARRAY_TASK_ID} 'NR==idx+1 {print $2}' ${NORMAL_LIST} | tr -d '\r')

echo "Processing tumor:  ${SAMPLE}"
echo "Tumor BAM:         ${TUMOR_BAM}"
echo "Normal BAM:        ${NORMAL_BAM}"

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate samtools

# Extract SM tags directly from BAM headers - these are the actual sample names in the BCF
TUMOR_SM=$(samtools view -H ${TUMOR_BAM} | grep "^@RG" | awk '{for(i=1;i<=NF;i++) if($i~/^SM:/) {sub("SM:","",$i); print $i; exit}}')
NORMAL_SM=$(samtools view -H ${NORMAL_BAM} | grep "^@RG" | awk '{for(i=1;i<=NF;i++) if($i~/^SM:/) {sub("SM:","",$i); print $i; exit}}')

echo "Tumor SM tag:  ${TUMOR_SM}"
echo "Normal SM tag: ${NORMAL_SM}"

conda deactivate

source /path/to/anaconda3/etc/profile.d/conda.sh
source ~/.bashrc
conda activate ASCAT

# Step 1: Initial somatic call (tumor + matched normal)
$DELLY call \
    -x ${EXCL} \
    -o ${WORKDIR}/bcf/${SAMPLE}.bcf \
    -g ${REF} \
    -q 20 \
    -s 15 \
    ${TUMOR_BAM} ${NORMAL_BAM}

# Generate per-tumor sample.tsv (tumor + its matched normal only)
printf "${TUMOR_SM}\ttumor\n${NORMAL_SM}\tcontrol\n" > ${WORKDIR}/bcf/${SAMPLE}_samples.tsv

# Step 2: Somatic pre-filter
$DELLY filter -f somatic \
    -o ${WORKDIR}/bcf/${SAMPLE}.pre.bcf \
    -s ${WORKDIR}/bcf/${SAMPLE}_samples.tsv \
    ${WORKDIR}/bcf/${SAMPLE}.bcf

conda deactivate

# Index the output BCFs for downstream steps (bcftools in evc_main)
conda activate evc_main

bcftools index -f ${WORKDIR}/bcf/${SAMPLE}.bcf
bcftools index -f ${WORKDIR}/bcf/${SAMPLE}.pre.bcf

conda deactivate