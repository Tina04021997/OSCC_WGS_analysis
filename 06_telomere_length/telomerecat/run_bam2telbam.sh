#!/bin/bash
# Step 1: telomerecat bam2telbam on the Mutographs CRAMs, on an interactive node (no sbatch).
#
#   bash run_bam2telbam.sh [first] [last] [parallel] [threads]
#
#   bash run_bam2telbam.sh 1 2 2 4          # pilot: first tumour/normal pair
#   bash run_bam2telbam.sh 1 85 4 4         # screen 1
#   bash run_bam2telbam.sh 86 170 4 4       # screen 2
#   bash run_bam2telbam.sh 171 254 4 4      # screen 3
#
# Rows are counted after the header (1 = PD52651a). Per-sample settings:
# telomerecat bam2telbam -p 4 -v 2, one sample per process, here
# 4 samples at a time so 4 x 4 = 16 threads. Allow about 16 GB per parallel sample.
# Finished samples are skipped, so the same command can be rerun after a failure or a
# lost session. Each sample logs to logs/<sample>.log.

HERE=$(cd "$(dirname "$0")" && pwd)
# exit 255 makes xargs stop the whole run (e.g. the node lost the lustre filesystem)
source ${HERE}/tel_config.sh || { echo "$(date '+%F %T')  STOP: cannot read tel_config.sh (filesystem problem?)"; exit 255; }

# worker mode, used by the loop below: run_bam2telbam.sh --one <task> <threads>
if [[ $1 == --one ]]; then
    TASK=$2; THREADS=$3
    IFS='|' read -r S PATIENT TISSUE CRAM REF <<< \
        "$(awk -F'\t' -v OFS='|' -v i=${TASK} 'NR==i+1 {sub(/\r$/, ""); print $1, $2, $3, $5, $6}' ${SHEET})"
    [[ -r ${SHEET} ]] || { echo "$(date '+%F %T')  STOP: cannot read ${SHEET} (filesystem problem?)"; exit 255; }
    [[ -z ${S} ]] && { echo "$(date '+%F %T')  FAILED  task ${TASK}  (no such row)"; exit 0; }
    if [[ -e ${DONE_DIR}/${S}.done ]]; then
        echo "$(date '+%F %T')  done    task ${TASK}  ${S}  (already finished, skipped)"; exit 0
    fi
    LOG=${HERE}/logs/${S}.log
    TELBAM=${TELBAM_DIR}/${S}_telbam.bam
    (
        echo "sample ${S}  patient ${PATIENT}  ${TISSUE}"
        echo "cram   ${CRAM}"
        echo "ref    ${REF}"
        echo "start  $(date '+%F %T')  threads ${THREADS}"
        # no .crai needed: bam2telbam reads the whole CRAM through samtools collate.
        # The .fai must already exist, or 12 parallel samples race to write it.
        for f in ${CRAM} ${REF} ${REF}.fai; do
            [[ -s $f ]] || { echo "ERROR: missing $f"; exit 1; }
        done
        export TMPDIR=${TMP_ROOT}/${S}
        rm -rf ${TMPDIR} && mkdir -p ${TMPDIR} && cd ${TMPDIR} || exit 1
        touch ${TMPDIR}/.writable && rm -f ${TMPDIR}/.writable || { echo "ERROR: cannot write ${TMPDIR}"; exit 1; }
        rm -f ${TELBAM}
        # --temp_dir explicitly: if TMPDIR is briefly unusable, Python silently falls back to the
        # node's small /tmp, where collate (tens of GB at 60x) then dies (SIGBUS -7 / timeout)
        telomerecat bam2telbam -p ${THREADS} -v 2 -r ${REF} --temp_dir ${TMPDIR} --outbam_dir ${TELBAM_DIR} ${CRAM} || exit 1
        # telomerecat names the output after the input: PD52651a.cram -> PD52651a_telbam.bam
        [[ -s ${TELBAM} ]] || { echo "ERROR: ${TELBAM} not written"; exit 1; }
        N=$(python -c "import pysam,sys; print(sum(1 for _ in pysam.AlignmentFile(sys.argv[1], check_sq=False).fetch(until_eof=True)))" ${TELBAM}) \
            || { echo "ERROR: ${TELBAM} unreadable"; exit 1; }
        echo "reads in TELBAM: ${N}"
        [[ ${N} -gt 0 ]] || { echo "ERROR: TELBAM is empty"; exit 1; }
        cd ${HERE} && rm -rf ${TMPDIR}
        echo "end    $(date '+%F %T')"
    ) > ${LOG} 2>&1
    STATUS=$?
    rm -rf ${TMP_ROOT}/${S}          # collate temp files can be large; clear them on failure too
    if [[ ${STATUS} -eq 0 ]]; then
        touch ${DONE_DIR}/${S}.done
        echo "$(date '+%F %T')  ok      task ${TASK}  ${S}  ($(grep 'reads in TELBAM' ${LOG} | cut -d' ' -f4) reads)"
    else
        echo "$(date '+%F %T')  FAILED  task ${TASK}  ${S}  (see logs/${S}.log)"
    fi
    exit 0
fi

[[ -s ${SHEET} ]] || { echo "ERROR: ${SHEET} not found"; exit 1; }
source ${CONDA_SH} && conda activate ${CONDA_ENV} || { echo "ERROR: conda env ${CONDA_ENV} not found"; exit 1; }
command -v telomerecat > /dev/null || { echo "ERROR: telomerecat not in ${CONDA_ENV}"; exit 1; }

N=$(( $(wc -l < ${SHEET}) - 1 ))
FIRST=${1:-1}; LAST=${2:-${N}}; PARALLEL=${3:-4}; THREADS=${4:-4}
[[ ${LAST} -gt ${N} ]] && LAST=${N}
mkdir -p ${HERE}/logs ${TELBAM_DIR} ${DONE_DIR} ${TMP_ROOT}

echo "$(date '+%F %T')  ${COHORT}: rows ${FIRST}-${LAST} of ${N}, ${PARALLEL} at a time, ${THREADS} threads each"
seq ${FIRST} ${LAST} | xargs -P ${PARALLEL} -I{} bash ${HERE}/run_bam2telbam.sh --one {} ${THREADS}

DONE=$(ls ${DONE_DIR}/*.done 2> /dev/null | wc -l)
echo "$(date '+%F %T')  finished this run; ${DONE} of ${N} TELBAMs done in total"
