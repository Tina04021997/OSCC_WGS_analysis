#!/bin/bash
#SBATCH -J dnds_pik3ca
#SBATCH -A SLURM_ACCOUNT
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 6:00:00
#SBATCH -o logs/dnds_pik3ca_%j.out
#SBATCH --mail-user=user@example.edu
#SBATCH --mail-type=END,FAIL
# Submit from inside this folder:   mkdir -p logs && sbatch run_tscc.sh
# Step 1: Python with pandas (PY_ENV, default sptools). Step 2: R with the current dndscv (R_ENV, default dndscv; see README.txt).
# Step 3 (03_pik3ca_domains.py) is run on the workstation after out/ is copied back.
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
MAF=/path/to/OSCC_project/MAF
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${PY_ENV:-sptools}"
set -eo pipefail          # after the activation: conda's own activation scripts do not pass 'set -u'
mkdir -p logs
python 01_collect_mutations.py --maf-dir "$MAF"
set +e; conda activate "${R_ENV:-dndscv}"; set -e
Rscript 02_dnds_by_cohort.R
echo "finished: copy out/ and logs/ back to the Mac"
