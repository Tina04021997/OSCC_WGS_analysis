#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 24:00:00
#SBATCH --mem=40G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=merge_vcfs
#SBATCH --output=./logs.o/merge_vcfs_%j.o
#SBATCH --error=./logs.e/merge_vcfs_%j.e

GATK=/path/to/pipeline_resources/gatk-4.6.0.0/gatk
WORKDIR=/path/to/TCGA_cohort/analysis/ADMIXTURE

mkdir -p ${WORKDIR}/logs.o \
         ${WORKDIR}/logs.e \
         ${WORKDIR}/tmp

# Ordered chromosome list — MergeVcfs requires input in genome order
CHRS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 \
      chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 \
      chr20 chr21 chr22 chrX chrY)

# Verify all 24 per-chromosome VCFs and their indices exist before merging
echo "Verifying all per-chromosome VCFs are present and indexed..."
MISSING=0
for chr in "${CHRS[@]}"; do
    VCF=${WORKDIR}/vcf_by_chr/${chr}.vcf.gz
    TBI=${WORKDIR}/vcf_by_chr/${chr}.vcf.gz.tbi
    if [ ! -f "${VCF}" ]; then
        echo "[ERROR] Missing VCF: ${VCF}"
        MISSING=1
    elif [ ! -f "${TBI}" ]; then
        echo "[ERROR] Missing index: ${TBI}"
        MISSING=1
    fi
done

if [ "${MISSING}" -eq 1 ]; then
    echo "[ERROR] One or more per-chromosome VCFs or indices are missing."
    echo "[ERROR] Make sure script 02 completed successfully for all 24 chromosomes."
    exit 1
fi

echo "All 24 VCFs verified. Merging..."

# Build ordered -I arguments
I_ARGS=$(for chr in "${CHRS[@]}"; do echo "-I ${WORKDIR}/vcf_by_chr/${chr}.vcf.gz"; done | tr '\n' ' ')

${GATK} MergeVcfs \
    ${I_ARGS} \
    -O ${WORKDIR}/HNC_germline_all.vcf.gz \
    --TMP_DIR ${WORKDIR}/tmp \
    --java-options "-Xmx35g"

echo "Indexing final merged VCF..."

source /path/to/anaconda3/etc/profile.d/conda.sh
source ~/.bashrc
conda activate evc_main

bcftools index -t ${WORKDIR}/HNC_germline_all.vcf.gz

echo ""
echo "Done. Final VCF: ${WORKDIR}/HNC_germline_all.vcf.gz"
echo "Samples in VCF:"
bcftools query -l ${WORKDIR}/HNC_germline_all.vcf.gz | wc -l
