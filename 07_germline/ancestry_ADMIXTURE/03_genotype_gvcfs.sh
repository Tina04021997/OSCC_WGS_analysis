#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 48:00:00
#SBATCH --mem=80G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=genotype_gvcfs
#SBATCH --array=1-24
#SBATCH --output=./logs.o/genotype_gvcfs_%A_%a.o
#SBATCH --error=./logs.e/genotype_gvcfs_%A_%a.e

GATK=/path/to/pipeline_resources/gatk-4.6.0.0/gatk
REF=/path/to/pipeline_resources/GRCh38_ref/GRCh38.d1.vd1.fa
WORKDIR=/path/to/TCGA_cohort/analysis/ADMIXTURE

mkdir -p ${WORKDIR}/vcf_by_chr \
         ${WORKDIR}/tmp \
         ${WORKDIR}/logs.o \
         ${WORKDIR}/logs.e

# Map array task ID to chromosome
CHRS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 \
      chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 \
      chr20 chr21 chr22 chrX chrY)
CHR=${CHRS[$((SLURM_ARRAY_TASK_ID - 1))]}

echo "Genotyping chromosome: ${CHR}"

# Verify GenomicsDB workspace exists before attempting to genotype
if [ ! -d "${WORKDIR}/genomicsdb/${CHR}" ]; then
    echo "[ERROR] GenomicsDB workspace not found: ${WORKDIR}/genomicsdb/${CHR}"
    echo "[ERROR] Make sure script 01 completed successfully for this chromosome"
    exit 1
fi

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

${GATK} GenotypeGVCFs \
    -R ${REF} \
    -V gendb://${WORKDIR}/genomicsdb/${CHR} \
    -L ${CHR} \
    -O ${WORKDIR}/vcf_by_chr/${CHR}.vcf.gz \
    --tmp-dir ${WORKDIR}/tmp \
    --java-options "-Xmx70g -Xms70g"

# Index the per-chromosome VCF — required by script 04 MergeVcfs
echo "Indexing ${CHR}.vcf.gz..."
bcftools index -t ${WORKDIR}/vcf_by_chr/${CHR}.vcf.gz

echo "Done: ${CHR}"

conda deactivate
