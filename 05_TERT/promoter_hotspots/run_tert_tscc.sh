#!/bin/bash
# TERT promoter hotspots on the cluster (interactive node). Run inside this folder:
#
#     bash run_tert_tscc.sh
#
# Steps: 1 find the BAM files -> bam_table.tsv   2 count reads -> out/TERT_pileup_counts.tsv
#        3 calls and group frequencies -> out/TERT_summary.txt and tables
#
# Options (put in front of the command):
#     CONDA_ENV=<name>     conda environment to activate first (it needs pysam, pandas, scipy)
#     PYTHON=<path>        python to use (default: python)
#     ALLOW_MISSING=1      go on although some BAM files were not found
#                          (those tumours are then reported as not evaluable)
#     REBUILD_TABLE=1      search the BAM files again instead of keeping bam_table.tsv
#
# The read counting is resumable: running the command again keeps the BAM files already counted.
set -euo pipefail
cd "$(dirname "$0")"

if [ -n "${CONDA_ENV:-}" ]; then
    source /path/to/anaconda3/etc/profile.d/conda.sh
    conda activate "${CONDA_ENV}"
fi
PY=${PYTHON:-python}

echo "[$(date)] python: $(command -v "${PY}")"
for module in pysam pandas scipy; do
    if ! "${PY}" -c "import ${module}" 2>/dev/null; then
        echo "ERROR: the python above has no '${module}'."
        echo "       Activate an environment that has pysam, pandas and scipy and run again, for example"
        echo "           CONDA_ENV=<environment name> bash run_tert_tscc.sh"
        echo "       or install the missing package:  ${PY} -m pip install --user ${module}"
        exit 1
    fi
done

echo
echo "[$(date)] ===== step 1: BAM table ====="
if [ "${REBUILD_TABLE:-0}" = "1" ]; then
    "${PY}" tert_promoter.py bamtable --rebuild
else
    "${PY}" tert_promoter.py bamtable
fi
missing=$(awk -F'\t' 'NR>1 && ($4=="" || $5=="")' bam_table.tsv | wc -l | tr -d ' ')
if [ "${missing}" != "0" ] && [ "${ALLOW_MISSING:-0}" != "1" ]; then
    echo
    echo "STOPPED: ${missing} tumour(s) have no tumour BAM or no normal BAM in bam_table.tsv (see the list above)."
    echo "         Fix the table or the folders at the top of tert_promoter.py and run again,"
    echo "         or go on without them:  ALLOW_MISSING=1 bash run_tert_tscc.sh"
    exit 1
fi

echo
echo "[$(date)] ===== step 2: read counts ====="
"${PY}" tert_promoter.py pileup --resume

echo
echo "[$(date)] ===== step 3: calls ====="
"${PY}" tert_promoter.py call

echo
echo "[$(date)] Done. Results: $(pwd)/out/  (start with TERT_summary.txt)"
