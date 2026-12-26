#!/bin/bash
# Step 2: telomerecat telbam2length on all TELBAMs of one cohort together, then a
# tumour/normal table. Run once per cohort, after all its TELBAMs are done.
#
#   [COHORT=...] bash run_telbam2length.sh [trim] [threads]
#
#   bash run_telbam2length.sh 75 16                      # Mutograph_OSCC (the default cohort)
#   COHORT=TW_OSCC bash run_telbam2length.sh 75 16       # first 75 bp, no -e
#   COHORT=TCGA_OSCC bash run_telbam2length.sh 0 16      # whole read, for comparison
#
# No -e (F2a cohort correction off, the default).
# --simulator_runs is left at the default of 10.

HERE=$(cd "$(dirname "$0")" && pwd)
source ${HERE}/tel_config.sh
TRIM=${1:-75}; THREADS=${2:-16}

source ${CONDA_SH} && conda activate ${CONDA_ENV} || { echo "ERROR: conda env ${CONDA_ENV} not found"; exit 1; }

[[ -s ${SHEET} ]] || { echo "ERROR: ${SHEET} not found (COHORT=${COHORT})"; exit 1; }
N=$(( $(wc -l < ${SHEET}) - 1 ))
DONE=$(ls ${DONE_DIR}/*.done 2> /dev/null | wc -l)
[[ ${DONE} -gt 0 ]] || { echo "ERROR: no finished TELBAMs in ${DONE_DIR}"; exit 1; }
if [[ ${DONE} -lt ${N} && -z ${FORCE} ]]; then
    echo "ERROR: only ${DONE} of ${N} TELBAMs are done. Finish step 1, or rerun with FORCE=1 to use what is there."
    exit 1
fi

# only TELBAMs with a .done marker (a half-written one from a crashed run is left out)
TELBAMS=()
for d in ${DONE_DIR}/*.done; do
    TELBAMS+=(${TELBAM_DIR}/$(basename $d .done)_telbam.bam)
done

mkdir -p ${RESULTS} ${HERE}/logs
OUT=${RESULTS}/${COHORT}_telomerecat_t${TRIM}.csv
export TMPDIR=${TMP_ROOT}/${COHORT}_telbam2length_t${TRIM}
rm -rf ${TMPDIR} && mkdir -p ${TMPDIR} && cd ${TMPDIR} || exit 1

set -o pipefail
rm -f ${OUT} ${OUT%.csv}_tumour_normal.tsv     # so a failed rerun cannot leave an older result looking current
echo "$(date '+%F %T')  telbam2length on ${#TELBAMS[@]} TELBAMs, trim ${TRIM}, ${THREADS} threads"
telomerecat telbam2length -p ${THREADS} -v 2 -t ${TRIM} --output ${OUT} "${TELBAMS[@]}" \
    2>&1 | tee ${HERE}/logs/${COHORT}_telbam2length_t${TRIM}.log \
    || { echo "ERROR: telbam2length failed, see logs/${COHORT}_telbam2length_t${TRIM}.log"; exit 1; }
[[ -s ${OUT} ]] || { echo "ERROR: ${OUT} not written"; exit 1; }
cd ${HERE} && rm -rf ${TMPDIR}

python ${HERE}/tumour_normal_ratio.py ${OUT} ${SHEET} ${OUT%.csv}_tumour_normal.tsv
echo "$(date '+%F %T')  done: ${OUT}"
