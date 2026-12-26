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
#SBATCH --job-name=genomicsdb_import
#SBATCH --array=1-24
#SBATCH --output=./logs.o/genomicsdb_import_%A_%a.o
#SBATCH --error=./logs.e/genomicsdb_import_%A_%a.e

GATK=/path/to/pipeline_resources/gatk-4.6.0.0/gatk
WORKDIR=/path/to/TCGA_cohort/analysis/ADMIXTURE
GVCF_DIR=${WORKDIR}/gvcf

mkdir -p ${WORKDIR}/genomicsdb \
         ${WORKDIR}/vcf_by_chr \
         ${WORKDIR}/tmp \
         ${WORKDIR}/logs.o \
         ${WORKDIR}/logs.e

# Map array task ID to chromosome
CHRS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 \
      chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 \
      chr20 chr21 chr22 chrX chrY)
CHR=${CHRS[$((SLURM_ARRAY_TASK_ID - 1))]}

echo "Processing chromosome: ${CHR}"

# Verify GenomicsDB workspace does not already exist (GenomicsDBImport 
# cannot overwrite an existing workspace — delete it first if rerunning)
if [ -d "${WORKDIR}/genomicsdb/${CHR}" ]; then
    echo "[ERROR] GenomicsDB workspace already exists: ${WORKDIR}/genomicsdb/${CHR}"
    echo "[ERROR] Delete it first if you want to rerun: rm -rf ${WORKDIR}/genomicsdb/${CHR}"
    exit 1
fi

# Build -V arguments for all GVCFs
# Each GVCF must be indexed (.tbi); verify at least one exists
if ! ls ${GVCF_DIR}/*.g.vcf.gz.tbi &>/dev/null; then
    echo "[ERROR] No .g.vcf.gz.tbi index files found in ${GVCF_DIR}"
    echo "[ERROR] Index your GVCFs first: for f in ${GVCF_DIR}/*.g.vcf.gz; do bcftools index -t \$f; done"
    exit 1
fi

V_ARGS=$(ls ${GVCF_DIR}/*.g.vcf.gz | awk '{print "-V "$1}' | tr '\n' ' ')
N_SAMPLES=$(ls ${GVCF_DIR}/*.g.vcf.gz | wc -l)
echo "Using ${N_SAMPLES} GVCFs as input"

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

${GATK} GenomicsDBImport \
    ${V_ARGS} \
    --genomicsdb-workspace-path ${WORKDIR}/genomicsdb/${CHR} \
    -L ${CHR} \
    --reader-threads 4 \
    --tmp-dir ${WORKDIR}/tmp \
    --java-options "-Xmx70g -Xms70g"

echo "Done: ${CHR}"

conda deactivate
