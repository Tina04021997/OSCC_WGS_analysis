#!/bin/bash

WORK_PATH="/path/to/Mutographs_cohort/analysis/RESULTS/POST/ecDNA"

cd $WORK_PATH

for file in $(cat $WORK_PATH/sample.txt); do echo -e "#!/bin/bash
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 180:00:00
#SBATCH --mem=125G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=${file}_ecDNA
#SBATCH --output=./logs.o/${file}_AA.o
#SBATCH --error=./logs.e/${file}_AA.e

# Run AA + AC

# ACTIVATE MAMBA
source /path/to/miniforge3/etc/profile.d/mamba.sh
source ~/.bashrc
source /path/to/miniforge3/bin/activate
mamba activate ampsuite

OUT_DIR='/path/to/Mutographs_cohort/analysis/RESULTS/POST/ecDNA'

mkdir \"\$OUT_DIR/${file}\"
cd \"\$OUT_DIR/${file}\"

BAM_DIR='/path/to/Mutographs_cohort/analysis/RESULTS/RECALIBRATE'

/path/to/home/AmpliconSuite-pipeline/AmpliconSuite-pipeline.py -s ${file} -t 8 --ref GRCh38 -o \"\$OUT_DIR/${file}\" --cnvkit_dir /path/to/miniforge3/envs/ampsuite/bin/cnvkit.py --bam \"\$BAM_DIR/${file}_tumor_recal.bam\" --normal_bam \"\$BAM_DIR/${file}_normal_recal.bam\" --aa_python_interpreter /path/to/miniforge3/envs/ampsuite/bin/python3 --samtools_path /path/to/miniforge3/envs/ampsuite/bin/samtools --cngain 4.5 --cnsize_min 50000 --downsample -1 --run_AA --run_AC
" > "${file}_AA.sh"; done
