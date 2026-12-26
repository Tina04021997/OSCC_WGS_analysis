#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 1:00:00
#SBATCH --mem=5G
#SBATCH -p platinum
#SBATCH --mail-user=user@example.edu
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --job-name=rs671_extract
#SBATCH --output=./logs.o/rs671_%j.o
#SBATCH --error=./logs.e/rs671_%j.e

COHORT=NIH_OSCC   # change per cohort
WORKDIR=/path/to/OSCC_project/germline_analysis
INVCF=${WORKDIR}/${COHORT}/joint_vcf/${COHORT}_germline_genes.annotated.vcf.gz
OUTTXT=${WORKDIR}/${COHORT}/joint_vcf/${COHORT}_rs671_genotypes.txt

mkdir -p ./logs.o ./logs.e

if [[ ! -f ${INVCF} ]]; then
    echo "ERROR: input VCF not found: ${INVCF}"
    exit 1
fi

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

REGION="chr12:111803962-111803962"

echo "Confirming rs671 position:"
bcftools query \
    -r "${REGION}" \
    -i 'REF="G" && ALT="A"' \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CLNSIG\n' \
    "${INVCF}"

bcftools query \
    -r "${REGION}" \
    -i 'REF="G" && ALT="A"' \
    -f '[%SAMPLE\t%GT\t%DP\t%GQ\t%FT\n]' \
    "${INVCF}" > "${OUTTXT}"

conda deactivate

echo "Done: ${OUTTXT}"
echo "Sample count: $(wc -l < ${OUTTXT})"
