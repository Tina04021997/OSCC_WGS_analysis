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
#SBATCH --job-name=prep_1000G
#SBATCH --array=1-23
#SBATCH --output=/path/to/TCGA_cohort/analysis/ADMIXTURE/logs.o/prep_1000G_%A_%a.o
#SBATCH --error=/path/to/TCGA_cohort/analysis/ADMIXTURE/logs.e/prep_1000G_%A_%a.e

PLINK=/path/to/software/plink1.9/plink
KG_DIR=/path/to/user_dir/Databases/1000G_phase3_GRCh38
SAMPLE_LIST=${KG_DIR}/sample_lists/ALL4_samples_bcftools.txt
HNC_PRUNED=/path/to/TCGA_cohort/analysis/ADMIXTURE/plink/HNC_final_pruned
WORKDIR=/path/to/TCGA_cohort/analysis/ADMIXTURE
RENAME_FILE=${WORKDIR}/1000G_plink/chr_rename.txt

# Create output directories
mkdir -p ${WORKDIR}/1000G_plink \
         ${WORKDIR}/logs.o \
         ${WORKDIR}/logs.e

# Write chromosome rename file — task 1 creates it, all other tasks wait
# This avoids a race condition when all 23 tasks start simultaneously
if [ "${SLURM_ARRAY_TASK_ID}" -eq 1 ]; then
    for i in $(seq 1 22) X Y; do echo "chr${i} ${i}"; done > ${RENAME_FILE}
    echo "chr_rename.txt written by task 1"
else
    WAIT=0
    while [ ! -f "${RENAME_FILE}" ] && [ ${WAIT} -lt 60 ]; do
        sleep 2
        WAIT=$((WAIT + 2))
    done
    if [ ! -f "${RENAME_FILE}" ]; then
        echo "[ERROR] chr_rename.txt not found after waiting 60 seconds"
        exit 1
    fi
fi

# Map array task ID to chromosome
# 1000G GRCh38 VCF uses numeric chromosome codes WITHOUT chr prefix (14, not chr14)
# chrX is stored as X in the 1000G VCF
CHRS=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X)
CHR=${CHRS[$((SLURM_ARRAY_TASK_ID - 1))]}

VCF=${KG_DIR}/ALL.chr${CHR}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz

echo "Processing 1000G chromosome: ${CHR}"

# Verify inputs exist
if [ ! -f "${VCF}" ]; then
    echo "[ERROR] VCF not found: ${VCF}"
    exit 1
fi
if [ ! -f "${SAMPLE_LIST}" ]; then
    echo "[ERROR] Sample list not found: ${SAMPLE_LIST}"
    echo "[ERROR] Run script 05b first"
    exit 1
fi

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

# Step 1: Extract pruned SNP positions for this chromosome
# IMPORTANT: BED file must use the SAME chromosome naming as the 1000G VCF
# 1000G VCF uses numeric codes for autosomes (1-22) and "X" for chrX
# HNC bim uses PLINK internal codes: 1-22 for autosomes, 23 for chrX
# So for chrX: look for bim col1==23 but write "X" in the BED output
if [ "${CHR}" == "X" ]; then
    awk '$1==23 {print "X\t"($4-1)"\t"$4}' \
        ${HNC_PRUNED}.bim > ${WORKDIR}/1000G_plink/chr${CHR}_positions.bed
else
    awk -v chr="${CHR}" '$1==chr {print $1"\t"($4-1)"\t"$4}' \
        ${HNC_PRUNED}.bim > ${WORKDIR}/1000G_plink/chr${CHR}_positions.bed
fi

N_SITES=$(wc -l < ${WORKDIR}/1000G_plink/chr${CHR}_positions.bed)
echo "Extracting ${N_SITES} sites for chr${CHR} from 1000G VCF"

if [ "${N_SITES}" -eq 0 ]; then
    echo "[WARNING] No sites found for chr${CHR}. Skipping."
    conda deactivate
    exit 0
fi

# Step 2: Subset 1000G VCF to EUR/AFR/EAS/AMR samples and pruned positions
# -R uses numeric chromosome BED (matching 1000G VCF naming)
# -m2 -M2: biallelic sites only
# -v snps: SNPs only
bcftools view \
    -R ${WORKDIR}/1000G_plink/chr${CHR}_positions.bed \
    -S ${SAMPLE_LIST} \
    --force-samples \
    -m2 -M2 -v snps \
    ${VCF} \
    -O z -o ${WORKDIR}/1000G_plink/1KG_chr${CHR}_subset.vcf.gz \
    --threads 4

bcftools index -t ${WORKDIR}/1000G_plink/1KG_chr${CHR}_subset.vcf.gz

# Verify subset has variants
N_SUBSET=$(bcftools view -H ${WORKDIR}/1000G_plink/1KG_chr${CHR}_subset.vcf.gz | wc -l)
echo "Variants in subset VCF: ${N_SUBSET}"
if [ "${N_SUBSET}" -eq 0 ]; then
    echo "[ERROR] bcftools subset produced 0 variants for chr${CHR}"
    exit 1
fi

# Step 3: no chromosome renaming: the subset VCF already has numeric
# chromosome codes matching HNC.

# Step 4: Convert to PLINK binary format
# --set-missing-var-ids @:# assigns CHR:POS IDs to variants with missing IDs
# This ensures 1000G variant IDs match HNC variant IDs (both in CHR:POS format)
# --keep-allele-order preserves REF/ALT orientation to reduce strand flip issues
${PLINK} \
    --vcf ${WORKDIR}/1000G_plink/1KG_chr${CHR}_subset.vcf.gz \
    --double-id \
    --snps-only just-acgt \
    --set-missing-var-ids @:# \
    --keep-allele-order \
    --make-bed \
    --out ${WORKDIR}/1000G_plink/1KG_chr${CHR} \
    --threads 4

echo "chr${CHR}: $(wc -l < ${WORKDIR}/1000G_plink/1KG_chr${CHR}.bim) variants"
echo "Done: chr${CHR}"

conda deactivate