#!/bin/bash
# Submit align_telbam.sh jobs for a FASTQ cohort. Run from the Telomerecat folder.
#
#   bash submit_fastq.sh <COHORT> [first] [last]
#
#   bash submit_fastq.sh TW_OSCC 1 1          # pilot: first patient only
#   bash submit_fastq.sh TW_OSCC 2 112        # the rest
#   bash submit_fastq.sh TCGA_OSCC 1 104
#
# first/last count patients in sheet order. Samples already done are skipped, so the
# same command can be rerun to resubmit failures. Extra sbatch options go in SBATCH_OPTS,
# e.g.  SBATCH_OPTS="-t 72:00:00" bash submit_fastq.sh TCGA_OSCC 1 104
#
# PER_SAMPLE=1 submits one job per sample (tumour and normal separately) instead of one
# per patient; use it on small allocations such as the a100 GPU nodes (8 CPUs, 50 h):
#   PER_SAMPLE=1 SBATCH_OPTS="-p a100 -q SLURM_GPU_QOS -A SLURM_ACCOUNT --gpus=1 -c 8 --mem=30G -t 50:00:00" \
#       bash submit_fastq.sh TW_OSCC 1 112

HERE=$(cd "$(dirname "$0")" && pwd)
export COHORT=${1:?usage: bash submit_fastq.sh <COHORT> [first] [last]}
source ${HERE}/tel_config.sh
[[ -s ${SHEET} ]] || { echo "ERROR: ${SHEET} not found"; exit 1; }
[[ $(head -1 ${SHEET} | cut -f4,5) == $'fastq_1\tfastq_2' ]] \
    || { echo "ERROR: ${SHEET} is not a FASTQ sheet (columns 4-5 must be fastq_1, fastq_2)"; exit 1; }

PATIENTS=($(awk -F'\t' 'NR>1 && !seen[$2]++ {print $2}' ${SHEET}))
N=${#PATIENTS[@]}
FIRST=${2:-1}; LAST=${3:-${N}}
[[ ${LAST} -gt ${N} ]] && LAST=${N}
mkdir -p ${HERE}/logs.o ${HERE}/logs.e
cd ${HERE}
QUEUED=$(squeue -u ${USER} -h -o '%j')

submit() {      # submit <job name> <align_telbam.sh args...>
    local NAME=$1; shift
    sbatch ${SBATCH_OPTS} --job-name=${NAME} \
        --output=logs.o/${NAME}.o --error=logs.e/${NAME}.e \
        align_telbam.sh "$@" && SUBMITTED=$((SUBMITTED + 1))
}

SUBMITTED=0; SKIPPED=0; NOFASTQ=0
for (( i = FIRST; i <= LAST; i++ )); do
    P=${PATIENTS[$((i - 1))]}
    # a patient with a FASTQ missing (not downloaded yet) is left for a later run
    NOFQ=$(awk -F'\t' -v p=${P} 'NR>1 && $2==p {sub(/\r$/, ""); print $4; print $5}' ${SHEET} | while read f; do
               [[ -s ${f} ]] || echo ${f}; done)
    if [[ -n ${NOFQ} ]]; then NOFASTQ=$((NOFASTQ + 1)); continue; fi
    TODO=$(awk -F'\t' -v p=${P} 'NR>1 && $2==p {print $1}' ${SHEET} | while read s; do
               [[ -e ${DONE_DIR}/${s}.done ]] || echo ${s}; done)
    if [[ -z ${TODO} ]]; then SKIPPED=$((SKIPPED + 1)); continue; fi
    # a whole-patient job already queued covers both samples (when a sample is named like its
    # patient, that job name is the sample's own job and is checked below)
    SAMEID=$(awk -F'\t' -v p=${P} 'NR>1 && $1==p {print $1; exit}' ${SHEET})
    if [[ -z ${SAMEID} ]] && grep -qx "${COHORT}_${P}_telbam" <<< "${QUEUED}"; then
        echo "${P}: patient job already queued or running, not resubmitted"; continue
    fi
    if [[ ${PER_SAMPLE:-0} == 1 ]]; then
        for S in ${TODO}; do
            if grep -qx "${COHORT}_${S}_telbam" <<< "${QUEUED}"; then
                echo "${S}: already queued or running, not resubmitted"; continue
            fi
            submit ${COHORT}_${S}_telbam ${COHORT} ${P} ${S}
        done
    else
        if grep -qE "^${COHORT}_(${TODO//$'\n'/|})_telbam$" <<< "${QUEUED}"; then
            echo "${P}: per-sample job(s) already queued, not resubmitted"; continue
        fi
        submit ${COHORT}_${P}_telbam ${COHORT} ${P}
    fi
done
echo "${COHORT}: patients ${FIRST}-${LAST} of ${N}; ${SUBMITTED} jobs submitted, ${SKIPPED} patients already done, ${NOFASTQ} patients without FASTQs left out"
