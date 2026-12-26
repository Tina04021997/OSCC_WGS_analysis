#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 2:00:00
#SBATCH --mem=10G
#SBATCH --mail-user=user@example.edu
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --job-name=clinvar_annotate_NIH_OSCC
#SBATCH --output=./logs.o/clinvar_%j.o
#SBATCH --error=./logs.e/clinvar_%j.e

COHORT=NIH_OSCC   # change per cohort
WORKDIR=/path/to/OSCC_project/germline_analysis
INVCF=${WORKDIR}/${COHORT}/vep/${COHORT}_germline_genes.VEP.LOFTEE.vcf.gz
CLINVAR=${WORKDIR}/refs/clinvar/clinvar_GRCh38_chr.vcf.gz
OUTVCF=${WORKDIR}/${COHORT}/joint_vcf/${COHORT}_germline_genes.annotated.vcf.gz
BRCAOUT=${WORKDIR}/${COHORT}/joint_vcf/${COHORT}_BRCA_deleterious.vcf.gz

mkdir -p ./logs.o ./logs.e

if [[ ! -f ${INVCF} ]]; then
    echo "ERROR: input VCF not found: ${INVCF}"
    exit 1
fi
if [[ ! -f ${CLINVAR} ]]; then
    echo "ERROR: ClinVar file not found: ${CLINVAR}"
    echo "Run clinvar_prep.sh first."
    exit 1
fi

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

bcftools annotate \
    -a ${CLINVAR} \
    -c INFO/CLNSIG,INFO/CLNDN,INFO/CLNREVSTAT \
    ${INVCF} -O z -o ${OUTVCF}
tabix -p vcf ${OUTVCF}

bcftools view -i 'INFO/CLNSIG~"Pathogenic" || INFO/CLNSIG~"Likely_pathogenic"' \
    -r chr17:43044295-43170827,chr13:32314577-32400768 \
    ${OUTVCF} -O z -o ${BRCAOUT}
tabix -p vcf ${BRCAOUT}

echo "Done: ${OUTVCF}"
echo "BRCA1/2 deleterious variants: ${BRCAOUT}"
echo "Count of deleterious BRCA1/2 variant records:"
bcftools view -H ${BRCAOUT} | wc -l

conda deactivate
