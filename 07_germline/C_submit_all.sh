#!/bin/bash
# Complete the germline calls for the driver genes: one command, run on the cluster login
# node from the germline_analysis folder.
#
#   bash C_submit_all.sh                      # the three cohorts
#   bash C_submit_all.sh Mutograph_OSCC       # one cohort (or several names)
#
# What it does
#   0  (here, seconds) regions of the 5 tumour suppressors missing from the gene panel
#      (driver_addgenes.txt) from the GENCODE v36 GTF, +-500 bp like the panel
#      -> targets_hg38_addgenes.bed, and targets_hg38_complete.bed (panel + added)
#   then per cohort three chained Slurm jobs (each starts only if the one before succeeded):
#   1  C1_Hapcaller_addgenes.sh    HaplotypeCaller on the added regions, one task per normal
#   2  C2_joint_filter_merge.sh    joint genotyping + the hard filters of A2_filtering.sh;
#                                  repairs the truncated Mutograph panel file; panel + added genes
#   3  C3_vep_complete.sh          VEP 111 + LOFTEE (the A3 settings); stops unless each of the
#                                  24 driver tumour suppressors has germline records
# Result per cohort: <COHORT>/vep_complete/<COHORT>_germline_genes.VEP.LOFTEE.vcf.gz
# Existing folders (gvcf, joint_vcf, vep) are not changed.
set -eo pipefail
cd "$(dirname "$0")"
source ./C_common.sh
if [[ "$(pwd -P)" != "$(cd ${WORKDIR} && pwd -P)" ]]; then
    echo "ERROR: run this from ${WORKDIR} (copy the C scripts and driver_addgenes.txt there)"; exit 1
fi
COHORTS=${@:-NIH_OSCC TCGA_OSCC Mutograph_OSCC}

for f in C1_Hapcaller_addgenes.sh C2_joint_filter_merge.sh C3_vep_complete.sh gtf_genes_to_bed.py \
         ${ADD_GENES} ${PANEL_BED} ${GTF} ${REF} ${REF_DICT} ${GNOMAD_FULL}; do
    if [[ ! -s ${f} ]]; then echo "ERROR: missing ${f}"; exit 1; fi
done
for c in ${COHORTS}; do
    for f in ${c}/${c}.txt ${c}/joint_vcf/${c}_germline_genes.final.PASS.vcf.gz \
             ${c}/joint_vcf/${c}_snps.filtered.vcf.gz ${c}/joint_vcf/${c}_indels.filtered.vcf.gz; do
        if [[ ! -s ${f} ]]; then echo "ERROR: missing ${f}"; exit 1; fi
    done
done
mkdir -p logs.o logs.e

echo "== 0: regions of the added genes"
source ${CONDA_SH}
conda activate evc_main
python3 gtf_genes_to_bed.py --gtf ${GTF} --genes ${ADD_GENES} --pad 500 -o ${ADD_BED}.tmp
n_genes=$(grep -c . ${ADD_GENES}); n_bed=$(grep -c . ${ADD_BED}.tmp)
if [[ ${n_genes} -ne ${n_bed} ]]; then
    echo "ERROR: ${n_bed} of ${n_genes} genes found in the GTF (see the warning above)"; exit 1
fi
if cut -f4 ${ADD_BED}.tmp | grep -qwFf - <(cut -f4 ${PANEL_BED}); then
    echo "ERROR: a gene of ${ADD_GENES} is already in ${PANEL_BED}"; exit 1
fi
if [[ -s ${ADD_BED} ]] && ! cmp -s ${ADD_BED} ${ADD_BED}.tmp; then
    echo "ERROR: ${ADD_BED} exists and differs from the regions computed now. gVCFs called on the old"
    echo "       regions would be mixed with new ones. Remove ${ADD_BED} and the gvcf_addgenes folders"
    echo "       yourself if you mean to start again."
    rm -f ${ADD_BED}.tmp; exit 1
fi
mv ${ADD_BED}.tmp ${ADD_BED}
cat ${PANEL_BED} ${ADD_BED} > ${COMPLETE_BED}
cat ${ADD_BED}
echo "$(grep -c . ${COMPLETE_BED}) regions in ${COMPLETE_BED}"
for chrom in $(cut -f1 ${ADD_BED} | sort -u); do
    if ! awk -v c=${chrom} '$1 == c {found = 1} END {exit !found}' ${REF}.fai; then
        echo "ERROR: ${chrom} is not in the reference"; exit 1
    fi
done
conda deactivate

# C_run_interactive.sh calls this script for step 0 only
if [[ ${PREPARE_ONLY:-0} == 1 ]]; then exit 0; fi

echo "== jobs"
for c in ${COHORTS}; do
    n=$(awk 'END {print NR}' ${c}/${c}.txt)
    if [[ $(awk 'NF == 0' ${c}/${c}.txt | wc -l) -gt 0 ]]; then
        echo "ERROR: ${c}/${c}.txt has blank lines; the array index would not match the samples"; exit 1
    fi
    j1=$(sbatch --parsable --array=1-${n} C1_Hapcaller_addgenes.sh ${c})
    j2=$(sbatch --parsable --dependency=afterok:${j1} C2_joint_filter_merge.sh ${c})
    j3=$(sbatch --parsable --dependency=afterok:${j2} C3_vep_complete.sh ${c})
    echo "${c}: ${n} normals | HaplotypeCaller ${j1} -> joint + merge ${j2} -> VEP ${j3}"
done
echo
echo "Follow the jobs:   squeue -u \$USER"
echo "When all are gone: bash C_check.sh"
