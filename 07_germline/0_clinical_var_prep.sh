#!/bin/bash

#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 1:00:00
#SBATCH --mem=10G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --job-name=clinvar_prep
#SBATCH --output=./logs.o/clinvar_prep_%j.o
#SBATCH --error=./logs.e/clinvar_prep_%j.e

mkdir -p ./logs.o ./logs.e

CLINVAR_DIR=/path/to/OSCC_project/germline_analysis/refs/clinvar
RAW=${CLINVAR_DIR}/clinvar.vcf.gz
FIXED=${CLINVAR_DIR}/clinvar_GRCh38_chr.vcf.gz

if [[ ! -f ${RAW} ]]; then
    echo "ERROR: ${RAW} not found."
    exit 1
fi

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

cat > ${CLINVAR_DIR}/chr_rename_map.txt << 'EOF'
1	chr1
2	chr2
3	chr3
4	chr4
5	chr5
6	chr6
7	chr7
8	chr8
9	chr9
10	chr10
11	chr11
12	chr12
13	chr13
14	chr14
15	chr15
16	chr16
17	chr17
18	chr18
19	chr19
20	chr20
21	chr21
22	chr22
X	chrX
Y	chrY
MT	chrM
EOF

bcftools annotate --rename-chrs ${CLINVAR_DIR}/chr_rename_map.txt ${RAW} -O z -o ${FIXED}
tabix -p vcf ${FIXED}

conda deactivate

echo "Done: ${FIXED}"
echo "Spot-checking chr12 rs671 region:"
bcftools view -r chr12:111803962-111803962 ${FIXED} | grep -v "^##"
