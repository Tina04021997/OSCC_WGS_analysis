#!/bin/bash
# One tumour = one job. Submitted by submit_all.sh; arguments: sample purity baseline_copies baf_from_spread input_dir output_dir code_dir
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${ASCAT_ENV:-ASCAT}"
set -eo pipefail          # after the activation: conda's own activation scripts do not pass 'set -u'
DB=/path/to/pipeline_resources/Databases/GRCh38/ASCAT/WGS/hg38
Rscript "$7/refit_one.R" --sample "$1" --purity "$2" --base "$3" --baf-from-spread "$4" --in "$5" --out "$6" \
  --gc "$DB/GC_Correction/GC_G1000_hg38.txt" --rt "$DB/RT_Correction/RT_G1000_hg38.txt"
