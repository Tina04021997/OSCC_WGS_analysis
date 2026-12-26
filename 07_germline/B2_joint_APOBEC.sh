#!/bin/bash
# Joint genotyping of the APOBEC3A/3B region for one cohort.
# Uses its own folders (gvcf_APOBEC, genomicsdb_APOBEC, joint_vcf_APOBEC): nothing from the
# gene-panel run is read, overwritten or deleted.
#
#   sbatch B2_joint_APOBEC.sh NIH_OSCC
#
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 4:00:00
#SBATCH --mem=24G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=apobec_joint
#SBATCH --output=./logs.o/apobec_joint_%j.o
#SBATCH --error=./logs.e/apobec_joint_%j.e

COHORT=${1:?usage: sbatch B2_joint_APOBEC.sh <COHORT>}
WORKDIR=/path/to/OSCC_project/germline_analysis
NORMAL_LIST=${WORKDIR}/${COHORT}/${COHORT}.txt
REF=/path/to/pipeline_resources/GRCh38_ref/GRCh38.d1.vd1.fa
GATK=/path/to/pipeline_resources/gatk-4.6.0.0/gatk
REGION=chr22:38900000-39050000

GVCFDIR=${WORKDIR}/${COHORT}/gvcf_APOBEC
GENOMICSDB=${WORKDIR}/${COHORT}/genomicsdb_APOBEC
TMP=${WORKDIR}/${COHORT}/tmp_APOBEC
OUTDIR=${WORKDIR}/${COHORT}/joint_vcf_APOBEC
SAMPLE_MAP=${OUTDIR}/sample_map_APOBEC.tsv
OUTVCF=${OUTDIR}/${COHORT}_APOBEC.joint.vcf.gz

mkdir -p ${OUTDIR} ${TMP}

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main
set -eo pipefail

# sample map; stop if any gVCF is missing
> ${SAMPLE_MAP}
missing=0
while read -r SAMPLE REST || [[ -n ${SAMPLE} ]]; do      # tab- or space-separated; last line may lack a newline
    SAMPLE=$(echo "${SAMPLE}" | tr -d '\r')
    if [[ -z ${SAMPLE} ]]; then continue; fi
    g=${GVCFDIR}/${SAMPLE}.g.vcf.gz
    if [[ ! -s ${g} || ! -s ${g}.tbi ]]; then echo "MISSING gVCF or index: ${g}"; missing=1; fi
    echo -e "${SAMPLE}\t${g}" >> ${SAMPLE_MAP}
done < ${NORMAL_LIST}
if [[ ${missing} -eq 1 ]]; then echo "ERROR: rerun B1 for the samples above first."; exit 1; fi
echo "Cohort ${COHORT}: $(wc -l < ${SAMPLE_MAP}) samples"

# only ever removes the APOBEC workspace made by this script
if [[ -d ${GENOMICSDB} ]]; then rm -r ${GENOMICSDB}; fi

${GATK} --java-options "-Xmx16g" GenomicsDBImport \
    --sample-name-map ${SAMPLE_MAP} \
    --genomicsdb-workspace-path ${GENOMICSDB} \
    -L ${REGION} \
    --batch-size 50 \
    --genomicsdb-shared-posixfs-optimizations true \
    --tmp-dir ${TMP}

${GATK} --java-options "-Xmx16g" GenotypeGVCFs \
    -R ${REF} \
    -V gendb://${GENOMICSDB} \
    -L ${REGION} \
    -O ${OUTVCF} \
    --tmp-dir ${TMP}

echo "DONE: ${OUTVCF}  ($(bcftools view -H ${OUTVCF} | wc -l) variant records)"
