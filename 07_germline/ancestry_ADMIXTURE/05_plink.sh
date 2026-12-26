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
#SBATCH --job-name=plink_filter_prune
#SBATCH --output=./logs.o/plink_filter_prune_%j.o
#SBATCH --error=./logs.e/plink_filter_prune_%j.e

PLINK=/path/to/software/plink1.9/plink
HIGH_LD=/path/to/software/plink1.9/high-LD-regions-hg38-GRCh38.txt
WORKDIR=/path/to/TCGA_cohort/analysis/ADMIXTURE
VCF=${WORKDIR}/HNC_germline_all.vcf.gz

mkdir -p ${WORKDIR}/plink \
         ${WORKDIR}/logs.o \
         ${WORKDIR}/logs.e

echo "=========================================="
echo "Step 0: Strip chr prefix from VCF"
echo "=========================================="
# PLINK 1.9 and ADMIXTURE both expect numeric chromosome codes (1,2,...,22,X,Y)
# not 'chr'-prefixed GRCh38 names. Strip the prefix before importing.
# Also strip chr prefix from the high-LD region file to match.
echo "Stripping chr prefix from VCF..."
bcftools annotate \
    --rename-chrs <(for i in $(seq 1 22) X Y; do echo "chr${i} ${i}"; done) \
    ${VCF} \
    -O z -o ${WORKDIR}/plink/HNC_germline_nochr.vcf.gz \
    --threads 4

bcftools index -t ${WORKDIR}/plink/HNC_germline_nochr.vcf.gz

echo "Stripping chr prefix from high-LD region file..."
sed 's/^chr//' ${HIGH_LD} > ${WORKDIR}/plink/high_ld_nochr.txt

echo "Done stripping chr prefix"

echo ""
echo "=========================================="
echo "Step 3a: Convert VCF to PLINK binary format"
echo "=========================================="
# --vcf: input VCF (now with numeric chromosome codes)
# --double-id: use sample name for both family ID and individual ID
# --snps-only just-acgt: keep SNPs only, drop indels and non-ACGT alleles
# --set-missing-var-ids @:#: assign variant IDs as CHR:POS where missing
# --make-bed: output binary PLINK format (.bed/.bim/.fam)
${PLINK} \
    --vcf ${WORKDIR}/plink/HNC_germline_nochr.vcf.gz \
    --double-id \
    --snps-only just-acgt \
    --set-missing-var-ids @:# \
    --make-bed \
    --out ${WORKDIR}/plink/HNC_raw \
    --threads 4

echo ""
echo "=========================================="
echo "Step 3b: Apply MAF filter and exclude high-LD regions"
echo "=========================================="
# --maf 0.01: keep variants with MAF >= 1%
# --geno 0.05: exclude SNPs with >5% missing genotypes across samples
# --mind 0.1: exclude samples with >10% missing genotypes
# --exclude range: exclude known high-LD regions
${PLINK} \
    --bfile ${WORKDIR}/plink/HNC_raw \
    --maf 0.01 \
    --geno 0.05 \
    --mind 0.1 \
    --exclude range ${WORKDIR}/plink/high_ld_nochr.txt \
    --make-bed \
    --out ${WORKDIR}/plink/HNC_filtered \
    --threads 4

echo ""
echo "=========================================="
echo "Step 4a: LD pruning - generate prune list"
echo "=========================================="
# --indep-pairwise 50 1 0.2:
#   50kb window, step size 1 variant, r2 threshold 0.2
# Matches the Mutograph paper parameters exactly
${PLINK} \
    --bfile ${WORKDIR}/plink/HNC_filtered \
    --indep-pairwise 50 1 0.2 \
    --out ${WORKDIR}/plink/HNC_pruned \
    --threads 4

echo ""
echo "=========================================="
echo "Step 4b: Extract pruned SNP set"
echo "=========================================="
${PLINK} \
    --bfile ${WORKDIR}/plink/HNC_filtered \
    --extract ${WORKDIR}/plink/HNC_pruned.prune.in \
    --make-bed \
    --out ${WORKDIR}/plink/HNC_final_pruned \
    --threads 4

echo ""
echo "=========================================="
echo "Summary"
echo "=========================================="
echo "Raw SNPs after VCF conversion:"
wc -l < ${WORKDIR}/plink/HNC_raw.bim

echo "SNPs after MAF + high-LD filtering:"
wc -l < ${WORKDIR}/plink/HNC_filtered.bim

echo "SNPs after LD pruning (final set for ADMIXTURE merge):"
wc -l < ${WORKDIR}/plink/HNC_final_pruned.bim

echo "Samples retained:"
wc -l < ${WORKDIR}/plink/HNC_final_pruned.fam

echo ""
echo "Done. Final pruned dataset: ${WORKDIR}/plink/HNC_final_pruned"
