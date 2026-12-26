#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 24:00:00
#SBATCH --mem=80G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=merge_HNC_1000G
#SBATCH --output=./logs.o/merge_HNC_1000G_%j.o
#SBATCH --error=./logs.e/merge_HNC_1000G_%j.e

PLINK=/path/to/software/plink1.9/plink
WORKDIR=/path/to/TCGA_cohort/analysis/ADMIXTURE
HNC_PRUNED=${WORKDIR}/plink/HNC_final_pruned

mkdir -p ${WORKDIR}/merged \
         ${WORKDIR}/logs.o \
         ${WORKDIR}/logs.e

# Verify all 23 per-chromosome 1000G PLINK files exist
echo "Verifying per-chromosome 1000G PLINK files..."
MISSING=0
CHRS=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X)
for CHR in "${CHRS[@]}"; do
    if [ ! -f "${WORKDIR}/1000G_plink/1KG_chr${CHR}.bed" ]; then
        echo "[ERROR] Missing: 1KG_chr${CHR}.bed"
        MISSING=1
    fi
done
if [ "${MISSING}" -eq 1 ]; then
    echo "[ERROR] Some 1000G PLINK files are missing. Make sure script 06 completed."
    exit 1
fi
echo "All 23 chromosomes present."

# Step 1: Extract variant IDs from HNC pruned bim for use with --extract
# PLINK --extract needs a list of variant IDs (column 2 of bim), not the bim file itself
awk '{print $2}' ${HNC_PRUNED}.bim > ${WORKDIR}/1000G_plink/HNC_pruned_snp_ids.txt
echo "HNC pruned SNP IDs: $(wc -l < ${WORKDIR}/1000G_plink/HNC_pruned_snp_ids.txt)"

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

# Step 2: Merge all 23 per-chromosome 1000G PLINK files into one
echo "Merging 23 per-chromosome 1000G PLINK files..."
for CHR in 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X; do
    echo "${WORKDIR}/1000G_plink/1KG_chr${CHR}.bed ${WORKDIR}/1000G_plink/1KG_chr${CHR}.bim ${WORKDIR}/1000G_plink/1KG_chr${CHR}.fam"
done > ${WORKDIR}/1000G_plink/merge_list.txt

${PLINK} \
    --bfile ${WORKDIR}/1000G_plink/1KG_chr1 \
    --merge-list ${WORKDIR}/1000G_plink/merge_list.txt \
    --make-bed \
    --out ${WORKDIR}/1000G_plink/1KG_ALL \
    --threads 4

echo "1000G merged: $(wc -l < ${WORKDIR}/1000G_plink/1KG_ALL.bim) variants, $(wc -l < ${WORKDIR}/1000G_plink/1KG_ALL.fam) samples"

# Step 3: Extract only SNPs present in HNC pruned dataset
# Uses variant ID list (not bim file directly)
${PLINK} \
    --bfile ${WORKDIR}/1000G_plink/1KG_ALL \
    --extract ${WORKDIR}/1000G_plink/HNC_pruned_snp_ids.txt \
    --make-bed \
    --out ${WORKDIR}/1000G_plink/1KG_filtered \
    --threads 4

echo "1000G after SNP matching: $(wc -l < ${WORKDIR}/1000G_plink/1KG_filtered.bim) variants"

# Step 4: First merge attempt
echo "Merging HNC data with 1000G reference (attempt 1)..."
${PLINK} \
    --bfile ${HNC_PRUNED} \
    --bmerge ${WORKDIR}/1000G_plink/1KG_filtered.bed \
              ${WORKDIR}/1000G_plink/1KG_filtered.bim \
              ${WORKDIR}/1000G_plink/1KG_filtered.fam \
    --make-bed \
    --out ${WORKDIR}/merged/HNC_1KG_merged \
    --threads 4

MISSNP_1=${WORKDIR}/merged/HNC_1KG_merged-merge.missnp

# Step 5: Handle strand flip issues if they arise
if [ -f "${MISSNP_1}" ]; then
    N_MISSNP=$(wc -l < ${MISSNP_1})
    echo "[WARNING] ${N_MISSNP} strand flip issues detected. Flipping in 1000G dataset..."

    ${PLINK} \
        --bfile ${WORKDIR}/1000G_plink/1KG_filtered \
        --flip ${MISSNP_1} \
        --make-bed \
        --out ${WORKDIR}/1000G_plink/1KG_filtered_flipped \
        --threads 4

    # Move attempt 1 missnp file out of the way so we can cleanly
    # detect whether attempt 2 produces a new one
    mv ${MISSNP_1} ${WORKDIR}/merged/HNC_1KG_merged-merge.missnp.attempt1

    echo "Retrying merge after flip (attempt 2)..."
    ${PLINK} \
        --bfile ${HNC_PRUNED} \
        --bmerge ${WORKDIR}/1000G_plink/1KG_filtered_flipped.bed \
                  ${WORKDIR}/1000G_plink/1KG_filtered_flipped.bim \
                  ${WORKDIR}/1000G_plink/1KG_filtered_flipped.fam \
        --make-bed \
        --out ${WORKDIR}/merged/HNC_1KG_merged \
        --threads 4

    MISSNP_2=${WORKDIR}/merged/HNC_1KG_merged-merge.missnp

    # Step 6: If still failing after flip, exclude remaining problem SNPs
    if [ -f "${MISSNP_2}" ]; then
        N_MISSNP2=$(wc -l < ${MISSNP_2})
        echo "[WARNING] ${N_MISSNP2} SNPs still mismatching after flip. Excluding them..."

        # Exclude from BOTH datasets using the SAME missnp file
        ${PLINK} \
            --bfile ${HNC_PRUNED} \
            --exclude ${MISSNP_2} \
            --make-bed \
            --out ${WORKDIR}/plink/HNC_final_pruned_clean \
            --threads 4

        ${PLINK} \
            --bfile ${WORKDIR}/1000G_plink/1KG_filtered_flipped \
            --exclude ${MISSNP_2} \
            --make-bed \
            --out ${WORKDIR}/1000G_plink/1KG_filtered_clean \
            --threads 4

        echo "Final merge attempt (attempt 3)..."
        ${PLINK} \
            --bfile ${WORKDIR}/plink/HNC_final_pruned_clean \
            --bmerge ${WORKDIR}/1000G_plink/1KG_filtered_clean.bed \
                      ${WORKDIR}/1000G_plink/1KG_filtered_clean.bim \
                      ${WORKDIR}/1000G_plink/1KG_filtered_clean.fam \
            --make-bed \
            --out ${WORKDIR}/merged/HNC_1KG_merged \
            --threads 4
    fi
fi

# Verify final merged output exists
if [ ! -f "${WORKDIR}/merged/HNC_1KG_merged.bed" ]; then
    echo "[ERROR] Merge failed. Check logs for details."
    exit 1
fi

echo ""
echo "=========================================="
echo "Final merged dataset summary"
echo "=========================================="
echo "Total SNPs: $(wc -l < ${WORKDIR}/merged/HNC_1KG_merged.bim)"
echo "Total samples: $(wc -l < ${WORKDIR}/merged/HNC_1KG_merged.fam)"
echo "(Expected: 119 HNC + ~2001 1000G reference = ~2120 total)"
echo ""
echo "Done. Merged dataset: ${WORKDIR}/merged/HNC_1KG_merged"

conda deactivate
