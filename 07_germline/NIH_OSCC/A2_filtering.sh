#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 25:00:00
#SBATCH --mem=120G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=germline_joint_NIH
#SBATCH --output=./logs.o/germline_joint_%j.o
#SBATCH --error=./logs.e/germline_joint_%j.e

COHORT=NIH_OSCC
WORKDIR=/path/to/OSCC_project/germline_analysis
NORMAL_LIST=${WORKDIR}/${COHORT}/NIH_OSCC.txt
REF=/path/to/pipeline_resources/GRCh38_ref/GRCh38.d1.vd1.fa
GATK=/path/to/pipeline_resources/gatk-4.6.0.0/gatk
GENE_INTERVALS=${WORKDIR}/new_targets_hg38.bed

GVCFDIR=${WORKDIR}/${COHORT}/gvcf
GENOMICSDB=${WORKDIR}/${COHORT}/genomicsdb_germline_genes
GATK_TMPDIR=${WORKDIR}/${COHORT}/tmp_genotypegvcfs
OUTDIR=${WORKDIR}/${COHORT}/joint_vcf
SAMPLE_MAP=${WORKDIR}/${COHORT}/sample_map.tsv

mkdir -p ${OUTDIR} ${GATK_TMPDIR} ./logs.o ./logs.e

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main
set -eo pipefail   # stop at the first failing step instead of cascading (set after conda activate)

# NOTE: no header row — reads every line
# Build a sample-name-map instead of a long -V ... -V ... argument list.
# This lets GenomicsDBImport skip opening every GVCF just to read its header/
# sample name — a major source of slowdown on Lustre.
> ${SAMPLE_MAP}
while IFS=$'\t' read -r SAMPLE NORMAL_BAM; do
    SAMPLE=$(echo "${SAMPLE}" | tr -d '\r')
    echo -e "${SAMPLE}\t${GVCFDIR}/${SAMPLE}.g.vcf.gz" >> ${SAMPLE_MAP}
done < ${NORMAL_LIST}

echo "Cohort: ${COHORT}"
echo "Step 1b: sort the target BED in reference-dictionary order"
# The BED is in lexicographic order (chr1, chr10, chr11, ..., chr2, ...). GenomicsDB partitions follow the
# BED order, so GenotypeGVCFs writes an unsorted VCF and MergeVcfs fails ("input Iterators are not sorted").
SORTED_INTERVALS=${WORKDIR}/${COHORT}/targets_hg38.dictsorted.bed
${GATK} BedToIntervalList -I ${GENE_INTERVALS} -SD ${REF%.fa}.dict -O ${SORTED_INTERVALS%.bed}.interval_list
${GATK} IntervalListToBed -I ${SORTED_INTERVALS%.bed}.interval_list -O ${SORTED_INTERVALS}
# (equivalent: bedtools sort -g ${REF}.fai -i ${GENE_INTERVALS} > ${SORTED_INTERVALS})

echo "Step 2: GenomicsDBImport"
rm -rf ${GENOMICSDB}
${GATK} --java-options "-Xmx100g" GenomicsDBImport \
    --sample-name-map ${SAMPLE_MAP} \
    --genomicsdb-workspace-path ${GENOMICSDB} \
    -L ${SORTED_INTERVALS} \
    --merge-input-intervals true \
    --batch-size 50 \
    --genomicsdb-shared-posixfs-optimizations true \
    --reader-threads 4 \
    --tmp-dir ${GATK_TMPDIR}

echo "Step 3: GenotypeGVCFs"
${GATK} --java-options "-Xmx100g" GenotypeGVCFs \
    -R ${REF} \
    -V gendb://${GENOMICSDB} \
    -L ${SORTED_INTERVALS} \
    -O ${OUTDIR}/${COHORT}_germline_genes.vcf.gz \
    --tmp-dir ${GATK_TMPDIR}

echo "Step 4: Hard filtering"

${GATK} SelectVariants -R ${REF} -V ${OUTDIR}/${COHORT}_germline_genes.vcf.gz \
    --select-type-to-include SNP -O ${OUTDIR}/${COHORT}_snps.vcf.gz

${GATK} SelectVariants -R ${REF} -V ${OUTDIR}/${COHORT}_germline_genes.vcf.gz \
    --select-type-to-include INDEL -O ${OUTDIR}/${COHORT}_indels.vcf.gz

${GATK} VariantFiltration -R ${REF} -V ${OUTDIR}/${COHORT}_snps.vcf.gz \
    --filter-expression "QD < 2.0"              --filter-name "QD2" \
    --filter-expression "FS > 60.0"              --filter-name "FS60" \
    --filter-expression "MQ < 40.0"              --filter-name "MQ40" \
    --filter-expression "MQRankSum < -12.5"      --filter-name "MQRankSum-12.5" \
    --filter-expression "ReadPosRankSum < -8.0"  --filter-name "ReadPosRankSum-8" \
    --filter-expression "SOR > 3.0"              --filter-name "SOR3" \
    -O ${OUTDIR}/${COHORT}_snps.filtered.vcf.gz

${GATK} VariantFiltration -R ${REF} -V ${OUTDIR}/${COHORT}_indels.vcf.gz \
    --filter-expression "QD < 2.0"              --filter-name "QD2" \
    --filter-expression "FS > 200.0"             --filter-name "FS200" \
    --filter-expression "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20" \
    --filter-expression "SOR > 10.0"             --filter-name "SOR10" \
    -O ${OUTDIR}/${COHORT}_indels.filtered.vcf.gz

${GATK} MergeVcfs \
    -I ${OUTDIR}/${COHORT}_snps.filtered.vcf.gz \
    -I ${OUTDIR}/${COHORT}_indels.filtered.vcf.gz \
    -O ${OUTDIR}/${COHORT}_germline_genes.filtered.vcf.gz

echo "Step 5: Keep PASS variants only"

${GATK} SelectVariants \
    -R ${REF} \
    -V ${OUTDIR}/${COHORT}_germline_genes.filtered.vcf.gz \
    --exclude-filtered true \
    -O ${OUTDIR}/${COHORT}_germline_genes.PASS.vcf.gz

echo "Step 6: Genotype-level filtering"

${GATK} VariantFiltration \
    -R ${REF} \
    -V ${OUTDIR}/${COHORT}_germline_genes.PASS.vcf.gz \
    --genotype-filter-expression "GQ < 20.0" \
    --genotype-filter-name "lowGQ" \
    --genotype-filter-expression "DP < 10" \
    --genotype-filter-name "lowDP" \
    -O ${OUTDIR}/${COHORT}_germline_genes.final.PASS.vcf.gz

conda deactivate

echo "Done:"
echo "  PASS-only variants: ${OUTDIR}/${COHORT}_germline_genes.final.PASS.vcf.gz"