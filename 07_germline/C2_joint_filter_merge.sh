#!/bin/bash
# One cohort:
#   1  joint genotyping of the added driver genes (gvcf_addgenes) and the same hard filters
#      as A2_filtering.sh                      -> joint_vcf_addgenes/<COHORT>_addgenes.final.PASS.vcf.gz
#   2  check of the existing gene-panel file joint_vcf/<COHORT>_germline_genes.final.PASS.vcf.gz.
#      If it lacks chromosomes that the filtered SNP / indel files have (Mutograph_OSCC: MergeVcfs
#      stopped on unsorted input, everything after chr19 was lost), the merge, PASS and genotype
#      filter steps are redone from those two files
#                                              -> joint_vcf_repaired/<COHORT>_germline_genes.final.PASS.vcf.gz
#   3  panel + added genes in one file         -> joint_vcf_complete/<COHORT>_germline_genes.complete.final.PASS.vcf.gz
# Nothing in gvcf/, joint_vcf/ or vep/ is changed.
#
# Submitted by C_submit_all.sh. By hand:   sbatch C2_joint_filter_merge.sh <COHORT>
#
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 10:00:00
#SBATCH --mem=40G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=addgenes_joint
#SBATCH --output=./logs.o/addgenes_joint_%j.o
#SBATCH --error=./logs.e/addgenes_joint_%j.e

COHORT=${1:?usage: sbatch C2_joint_filter_merge.sh <COHORT>}
source ${GERMLINE_WORKDIR:-/path/to/OSCC_project/germline_analysis}/C_common.sh

NORMAL_LIST=${WORKDIR}/${COHORT}/${COHORT}.txt
GVCFDIR=${WORKDIR}/${COHORT}/gvcf_addgenes
GENOMICSDB=${WORKDIR}/${COHORT}/genomicsdb_addgenes
TMP=${WORKDIR}/${COHORT}/tmp_addgenes
ADDDIR=${WORKDIR}/${COHORT}/joint_vcf_addgenes
PANELDIR=${WORKDIR}/${COHORT}/joint_vcf
REPAIRDIR=${WORKDIR}/${COHORT}/joint_vcf_repaired
COMPLETEDIR=${WORKDIR}/${COHORT}/joint_vcf_complete

SAMPLE_MAP=${ADDDIR}/sample_map_addgenes.tsv
ADD_INTERVALS=${ADDDIR}/targets_hg38_addgenes.dictsorted.interval_list
ADD_FINAL=${ADDDIR}/${COHORT}_addgenes.final.PASS.vcf.gz
COMPLETE=${COMPLETEDIR}/${COHORT}_germline_genes.complete.final.PASS.vcf.gz

mkdir -p ${ADDDIR} ${COMPLETEDIR} ${TMP}

source ${CONDA_SH}
conda activate evc_main
set -eo pipefail          # not -u: it conflicts with the conda hooks

for f in ${REF} ${REF_DICT} ${ADD_BED} ${NORMAL_LIST}; do
    if [[ ! -s ${f} ]]; then echo "ERROR: missing ${f}"; exit 1; fi
done

# every record is read: a truncated or malformed file stops the script here
validate_vcf () {
    if [[ ! -s $1 ]]; then echo "ERROR: missing or empty: $1"; exit 1; fi
    bgzip -t "$1"
    bcftools view -Ou "$1" > /dev/null
    echo "valid: $1 ($(bcftools view -H "$1" | wc -l) records)"
}
contigs_of () { bcftools query -f '%CHROM\n' "$1" | uniq | sort -u | tr '\n' ' '; }
count_of ()   { bcftools view -H "$1" | wc -l; }

# Dictionary order. SortVcf orders the records by the dictionary in the header of the file itself.
# The reference dictionary is given only for a header without contig lines: when a header has its
# own dictionary and it is not identical to GRCh38.d1.vd1.dict (Mutograph_OSCC: the header carries
# the dictionary of that cohort's alignments), SortVcf with --SEQUENCE_DICTIONARY stops.
sort_vcf () {      # $1 input   $2 output
    local n_header n_ref
    n_header=$(bcftools view -h "$1" | grep -c '^##contig' || true)
    n_ref=$(grep -c '^@SQ' ${REF_DICT} || true)
    echo "sorting $(basename "$1"): ${n_header} contigs in its header, ${n_ref} in the reference dictionary"
    if [[ ${n_header} -gt 0 ]]; then
        ${GATK} --java-options "-Xmx24g" SortVcf -I "$1" -O "$2" --TMP_DIR ${TMP}
    else
        ${GATK} --java-options "-Xmx24g" SortVcf -I "$1" -O "$2" --SEQUENCE_DICTIONARY ${REF_DICT} --TMP_DIR ${TMP}
    fi
}

# site filters, PASS selection and genotype filter: the expressions of A2_filtering.sh, unchanged
hard_filter () {      # $1 joint VCF (dictionary-sorted)   $2 output prefix   -> $2.final.PASS.vcf.gz
    local IN=$1 P=$2
    ${GATK} SelectVariants -R ${REF} -V ${IN} --select-type-to-include SNP   -O ${P}.snps.vcf.gz
    ${GATK} SelectVariants -R ${REF} -V ${IN} --select-type-to-include INDEL -O ${P}.indels.vcf.gz
    ${GATK} VariantFiltration -R ${REF} -V ${P}.snps.vcf.gz \
        --filter-expression "QD < 2.0"              --filter-name "QD2" \
        --filter-expression "FS > 60.0"             --filter-name "FS60" \
        --filter-expression "MQ < 40.0"             --filter-name "MQ40" \
        --filter-expression "MQRankSum < -12.5"     --filter-name "MQRankSum-12.5" \
        --filter-expression "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" \
        --filter-expression "SOR > 3.0"             --filter-name "SOR3" \
        -O ${P}.snps.filtered.vcf.gz
    ${GATK} VariantFiltration -R ${REF} -V ${P}.indels.vcf.gz \
        --filter-expression "QD < 2.0"               --filter-name "QD2" \
        --filter-expression "FS > 200.0"             --filter-name "FS200" \
        --filter-expression "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20" \
        --filter-expression "SOR > 10.0"             --filter-name "SOR10" \
        -O ${P}.indels.filtered.vcf.gz
    merge_pass_genotype ${P}.snps.filtered.vcf.gz ${P}.indels.filtered.vcf.gz ${P}
}
merge_pass_genotype () {   # $1 filtered SNPs  $2 filtered indels (both dictionary-sorted)  $3 output prefix
    local P=$3
    ${GATK} --java-options "-Xmx24g" MergeVcfs -I $1 -I $2 -O ${P}.filtered.vcf.gz
    validate_vcf ${P}.filtered.vcf.gz
    ${GATK} --java-options "-Xmx24g" SelectVariants -R ${REF} -V ${P}.filtered.vcf.gz \
        --exclude-filtered true -O ${P}.PASS.vcf.gz
    ${GATK} --java-options "-Xmx24g" VariantFiltration -R ${REF} -V ${P}.PASS.vcf.gz \
        --genotype-filter-expression "GQ < 20.0" --genotype-filter-name "lowGQ" \
        --genotype-filter-expression "DP < 10"   --genotype-filter-name "lowDP" \
        -O ${P}.final.PASS.vcf.gz
    validate_vcf ${P}.final.PASS.vcf.gz
}

echo "=================== ${COHORT}: 1. added driver genes"
> ${SAMPLE_MAP}
missing=0
while read -r SAMPLE REST || [[ -n ${SAMPLE} ]]; do      # tab- or space-separated; last line may lack a newline
    SAMPLE=$(echo "${SAMPLE}" | tr -d '\r')
    if [[ -z ${SAMPLE} ]]; then continue; fi
    g=${GVCFDIR}/${SAMPLE}.g.vcf.gz
    if [[ ! -s ${g} || ! -s ${g}.tbi || ! -e ${g}.done ]]; then echo "MISSING or unfinished gVCF: ${g}"; missing=1; fi
    echo -e "${SAMPLE}\t${g}" >> ${SAMPLE_MAP}
done < ${NORMAL_LIST}
if [[ ${missing} -eq 1 ]]; then echo "ERROR: rerun C1_Hapcaller_addgenes.sh for the samples above first."; exit 1; fi
echo "$(wc -l < ${SAMPLE_MAP}) samples"

# intervals in reference-dictionary order (MergeVcfs fails with the lexicographic BED order)
${GATK} BedToIntervalList -I ${ADD_BED} -SD ${REF_DICT} -O ${ADD_INTERVALS}

# only ever removes the workspace made by this script
if [[ -d ${GENOMICSDB} ]]; then rm -r ${GENOMICSDB}; fi
${GATK} --java-options "-Xmx24g" GenomicsDBImport \
    --sample-name-map ${SAMPLE_MAP} \
    --genomicsdb-workspace-path ${GENOMICSDB} \
    -L ${ADD_INTERVALS} \
    --merge-input-intervals true \
    --batch-size 50 \
    --genomicsdb-shared-posixfs-optimizations true \
    --reader-threads 4 \
    --tmp-dir ${TMP}

${GATK} --java-options "-Xmx24g" GenotypeGVCFs \
    -R ${REF} \
    -V gendb://${GENOMICSDB} \
    -L ${ADD_INTERVALS} \
    -O ${ADDDIR}/${COHORT}_addgenes.unsorted.vcf.gz \
    --tmp-dir ${TMP}

sort_vcf ${ADDDIR}/${COHORT}_addgenes.unsorted.vcf.gz ${ADDDIR}/${COHORT}_addgenes.vcf.gz
rm -f ${ADDDIR}/${COHORT}_addgenes.unsorted.vcf.gz ${ADDDIR}/${COHORT}_addgenes.unsorted.vcf.gz.tbi

hard_filter ${ADDDIR}/${COHORT}_addgenes.vcf.gz ${ADDDIR}/${COHORT}_addgenes

echo "records per added region (PASS):"
while read -r chrom start end gene; do
    n=$(bcftools view -H -r ${chrom}:$((start + 1))-${end} ${ADD_FINAL} | wc -l)
    echo "  ${gene}  ${chrom}:$((start + 1))-${end}  ${n}"
    if [[ ${n} -eq 0 ]]; then echo "ERROR: no PASS record in ${gene}"; exit 1; fi
done < ${ADD_BED}

echo "=================== ${COHORT}: 2. existing gene panel"
PANEL=${PANELDIR}/${COHORT}_germline_genes.final.PASS.vcf.gz
SNP_FILTERED=${PANELDIR}/${COHORT}_snps.filtered.vcf.gz
INDEL_FILTERED=${PANELDIR}/${COHORT}_indels.filtered.vcf.gz
validate_vcf ${PANEL}
validate_vcf ${SNP_FILTERED}
validate_vcf ${INDEL_FILTERED}
have=$(contigs_of ${PANEL})
want=$( { bcftools query -f '%CHROM\n' ${SNP_FILTERED}; bcftools query -f '%CHROM\n' ${INDEL_FILTERED}; } | sort -u | tr '\n' ' ')
echo "chromosomes in the panel file:          ${have}"
echo "chromosomes in filtered SNPs + indels:  ${want}"
if [[ "${have}" == "${want}" ]]; then
    echo "the panel file is complete: used as it is"
else
    echo "the panel file lacks chromosomes: merge, PASS and genotype filter are redone in ${REPAIRDIR}"
    mkdir -p ${REPAIRDIR}
    if ! diff <(bcftools query -l ${SNP_FILTERED}) <(bcftools query -l ${INDEL_FILTERED}) > /dev/null; then
        echo "ERROR: filtered SNP and indel files have different samples or sample order"; exit 1
    fi
    R=${REPAIRDIR}/${COHORT}_germline_genes
    sort_vcf ${SNP_FILTERED} ${R}.snps.filtered.sorted.vcf.gz
    sort_vcf ${INDEL_FILTERED} ${R}.indels.filtered.sorted.vcf.gz
    merge_pass_genotype ${R}.snps.filtered.sorted.vcf.gz ${R}.indels.filtered.sorted.vcf.gz ${R}
    PANEL=${R}.final.PASS.vcf.gz
    have=$(contigs_of ${PANEL})
    echo "chromosomes in the repaired panel file: ${have}"
    if [[ "${have}" != "${want}" ]]; then echo "ERROR: the repaired panel file is still incomplete"; exit 1; fi
fi
echo "records per panel region (PASS):"
while read -r chrom start end gene; do
    echo "  ${gene}  ${chrom}:$((start + 1))-${end}  $(bcftools view -H -r ${chrom}:$((start + 1))-${end} ${PANEL} | wc -l)"
done < ${PANEL_BED}

echo "=================== ${COHORT}: 3. panel + added genes"
# The added-genes file holds the normals of the cohort list (${NORMAL_LIST}).
#   A cohort sample that the panel file lacks: error (its panel genes were never called).
#   A sample only in the panel file (not in the cohort list): left out of the complete file;
#   AC and AN are recomputed and sites without an alternate allele in the cohort samples dropped.
bcftools query -l ${PANEL} > ${COMPLETEDIR}/samples.panel_all.txt
bcftools query -l ${ADD_FINAL} | sort > ${COMPLETEDIR}/samples.addgenes_sorted.txt
missing=$(comm -13 <(sort ${COMPLETEDIR}/samples.panel_all.txt) ${COMPLETEDIR}/samples.addgenes_sorted.txt)
if [[ -n "${missing}" ]]; then
    echo "ERROR: the panel file lacks sample(s) of the cohort list; the gene panel has to be called for them first:"
    echo "${missing}"
    exit 1
fi
extra=$(comm -23 <(sort ${COMPLETEDIR}/samples.panel_all.txt) ${COMPLETEDIR}/samples.addgenes_sorted.txt)
# panel order, cohort samples only
grep -Fxf ${COMPLETEDIR}/samples.addgenes_sorted.txt ${COMPLETEDIR}/samples.panel_all.txt > ${COMPLETEDIR}/samples.panel_order.txt
if [[ -n "${extra}" ]]; then
    echo "sample(s) in the panel file that are not in the cohort list, left out of the complete file: $(echo ${extra})"
    for s in ${extra}; do
        if [[ $(awk '{print $1}' ${NORMAL_LIST} | tr -d '\r' | grep -Fxc "${s}" || true) -gt 0 ]]; then
            echo "ERROR: ${s} is in ${NORMAL_LIST} but has no calls in the added genes"; exit 1
        fi
    done
    n_panel_all=$(count_of ${PANEL})
    bcftools view -S ${COMPLETEDIR}/samples.panel_order.txt --min-ac 1 -Oz -o ${COMPLETEDIR}/panel.cohort_samples.vcf.gz ${PANEL}
    bcftools index -f -t ${COMPLETEDIR}/panel.cohort_samples.vcf.gz
    PANEL=${COMPLETEDIR}/panel.cohort_samples.vcf.gz
    validate_vcf ${PANEL}
    echo "panel records: ${n_panel_all} with every sample, $(count_of ${PANEL}) with an alternate allele in the $(wc -l < ${COMPLETEDIR}/samples.panel_order.txt) cohort samples"
    if ! diff <(bcftools query -l ${PANEL}) ${COMPLETEDIR}/samples.panel_order.txt > /dev/null; then
        echo "ERROR: the panel file restricted to the cohort samples does not hold the expected samples"; exit 1
    fi
fi
# same sample order as the panel file; AC/AN are not recomputed (-I)
bcftools view -I -S ${COMPLETEDIR}/samples.panel_order.txt -Oz -o ${COMPLETEDIR}/addgenes.panel_order.vcf.gz ${ADD_FINAL}
bcftools index -f -t ${COMPLETEDIR}/addgenes.panel_order.vcf.gz
# older bcftools writes its sort blocks into the folder named by -T without
# creating it ("Cannot write .../00001.bcf: No such file or directory")
SORT_TMP=${TMP}/bcftools_sort_${SLURM_JOB_ID:-$$}
mkdir -p ${SORT_TMP}
bcftools concat -a -Ou ${PANEL} ${COMPLETEDIR}/addgenes.panel_order.vcf.gz \
    | bcftools sort -T ${SORT_TMP} -Oz -o ${COMPLETE}
rm -rf ${SORT_TMP}
bcftools index -f -t ${COMPLETE}
rm -f ${COMPLETEDIR}/addgenes.panel_order.vcf.gz ${COMPLETEDIR}/addgenes.panel_order.vcf.gz.tbi
validate_vcf ${COMPLETE}

n_panel=$(count_of ${PANEL}); n_add=$(count_of ${ADD_FINAL}); n_all=$(count_of ${COMPLETE})
echo "records: panel ${n_panel} + added genes ${n_add} = ${n_all} in the complete file"
if [[ $((n_panel + n_add)) -ne ${n_all} ]]; then echo "ERROR: record counts do not add up"; exit 1; fi
echo "chromosomes in the complete file: $(contigs_of ${COMPLETE})"
echo "DONE: ${COMPLETE}"
