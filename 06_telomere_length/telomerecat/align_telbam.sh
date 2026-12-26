#!/bin/bash
# FASTQ -> bwa-mem2 -> telomeric read pairs -> telomerecat bam2telbam, for one patient
# (tumour, then normal). Submitted per patient by submit_fastq.sh; by hand:
#
#   sbatch --job-name=HNC9011_telbam --output=logs.o/HNC9011_telbam.o --error=logs.e/HNC9011_telbam.e \
#          align_telbam.sh TW_OSCC HNC9011
#
# Alignment: bwa-mem2 mem -T 0 -R "@RG..." ref R1 R2. Its output is
# not sorted or stored in full. bwa-mem2 writes the records of a read pair next to each
# other, so the stream is filtered as it comes out: every read pair where a read
# contains TTAGGGTTAGGG or CCCTAACCCTAA is kept (with its supplementary records), the
# rest is dropped. Those are exactly the pairs bam2telbam selects (telomerecat
# constants.TEL_PATS), so its TELBAM is the same as from the full BAM, while the BAM on
# disk is about 1% of the full size instead of 100-200 GB.
# The filter also counts read pairs that are not two adjacent primary records; the job
# fails if there are any, since that would break the shortcut.
#
# A finished sample is marked telbams/<COHORT>/done/<sample>.done and skipped on rerun.
#
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH -t 48:00:00
#SBATCH --mem=64G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=user@example.edu

HERE=$(cd "$(dirname "$0")" && pwd)
[[ -s ${HERE}/tel_config.sh ]] || HERE=${SLURM_SUBMIT_DIR}      # under sbatch $0 is a spool copy
[[ -s ${HERE}/tel_config.sh ]] || { echo "ERROR: tel_config.sh not found next to the script or in the submit folder"; exit 1; }

export COHORT=${1:?usage: align_telbam.sh <COHORT> <PATIENT>}
PATIENT=${2:?usage: align_telbam.sh <COHORT> <PATIENT> [SAMPLE]}
source ${HERE}/tel_config.sh
THREADS=${SLURM_CPUS_PER_TASK:-16}
set -o pipefail

[[ -s ${SHEET} ]] || { echo "ERROR: ${SHEET} not found"; exit 1; }
[[ $(head -1 ${SHEET} | cut -f4,5) == $'fastq_1\tfastq_2' ]] \
    || { echo "ERROR: ${SHEET} is not a FASTQ sheet (columns 4-5 must be fastq_1, fastq_2)"; exit 1; }
for f in ${BWA_REF} ${BWA_REF}.fai ${BWA_REF}.0123 ${BWA_REF}.bwt.2bit.64; do
    [[ -s $f ]] || { echo "ERROR: missing $f (bwa-mem2 index next to the reference)"; exit 1; }
done
mkdir -p ${TELBAM_DIR} ${DONE_DIR} ${TMP_ROOT}
source ${CONDA_SH}

ONLY=${3:-}      # optional: one sample_id of this patient (per-sample jobs)
ROWS=$(awk -F'\t' -v OFS='|' -v p=${PATIENT} -v s="${ONLY}" 'NR>1 && $2==p && (s=="" || $1==s) {sub(/\r$/, ""); print $1, $3, $4, $5}' ${SHEET})
[[ -n ${ROWS} ]] || { echo "ERROR: patient ${PATIENT} ${ONLY} not in ${SHEET}"; exit 1; }

FAILED=0
while IFS='|' read -r S TISSUE FQ1 FQ2; do
    if [[ -e ${DONE_DIR}/${S}.done ]]; then
        echo "$(date '+%F %T')  ${S}: already done, skipped"; continue
    fi
    echo "$(date '+%F %T')  ${S} (${TISSUE}): start, ${THREADS} threads"
    (
        for f in ${FQ1} ${FQ2}; do [[ -s $f ]] || { echo "ERROR: missing $f"; exit 1; }; done
        W=${TMP_ROOT}/${S}
        rm -rf ${W} && mkdir -p ${W} && cd ${W} || exit 1
        TELBAM=${TELBAM_DIR}/${S}_telbam.bam

        # 1. align and keep the telomeric read pairs -> ${S}.bam (telomerecat names the TELBAM after it)
        conda activate ${BWA_ENV} || exit 1
        bwa-mem2 mem -T 0 -t ${THREADS} \
            -R "@RG\tID:${PATIENT}\tSM:${S}\tPL:ILLUMINA" \
            ${BWA_REF} ${FQ1} ${FQ2} 2> bwa.log \
        | LC_ALL=C awk -v stats=${W}/filter_stats.txt '
            function flush(   i) {
                if (n == 0) return
                pairs++
                if (np != 2) bad++
                if (keep) { kept++; for (i = 0; i < n; i++) print buf[i] }
                n = 0; np = 0; keep = 0
            }
            /^@/ { print; next }
            $1 != q { flush(); q = $1 }
            {
                buf[n++] = $0
                f = $2 + 0
                if (int(f / 256) % 2 == 0 && int(f / 2048) % 2 == 0) np++   # primary record
                if (index($10, "TTAGGGTTAGGG") || index($10, "CCCTAACCCTAA")) keep = 1
            }
            END {
                flush()
                printf("read_pairs\t%d\nkept_pairs\t%d\nnot_two_adjacent_primaries\t%d\n", pairs, kept, bad + 0) > stats
            }' \
        | samtools view -b -@ 4 -o ${S}.bam - || { echo "ERROR: alignment failed, see bwa.log below"; tail -20 bwa.log; exit 1; }
        tail -3 bwa.log
        cat filter_stats.txt
        BAD=$(awk '$1 == "not_two_adjacent_primaries" {print $2}' filter_stats.txt)
        PAIRS=$(awk '$1 == "read_pairs" {print $2}' filter_stats.txt)
        [[ ${PAIRS:-0} -gt 0 ]] || { echo "ERROR: no reads aligned"; exit 1; }
        [[ ${BAD} -eq 0 ]] || { echo "ERROR: ${BAD} read pairs not adjacent in the bwa-mem2 output"; exit 1; }

        # 2. telomerecat bam2telbam, as for Mutographs
        conda activate ${CONDA_ENV} || exit 1
        export TMPDIR=${W}
        rm -f ${TELBAM}
        telomerecat bam2telbam -p 4 -v 2 --outbam_dir ${TELBAM_DIR} ${W}/${S}.bam || exit 1
        [[ -s ${TELBAM} ]] || { echo "ERROR: ${TELBAM} not written"; exit 1; }
        N=$(python -c "import pysam,sys; print(sum(1 for _ in pysam.AlignmentFile(sys.argv[1], check_sq=False).fetch(until_eof=True)))" ${TELBAM}) \
            || { echo "ERROR: ${TELBAM} unreadable"; exit 1; }
        echo "reads in TELBAM: ${N}"
        [[ ${N} -gt 0 ]] || { echo "ERROR: TELBAM is empty"; exit 1; }
        mkdir -p ${WORKDIR}/logs/${COHORT}
        cp bwa.log ${WORKDIR}/logs/${COHORT}/${S}.bwa.log
        cp filter_stats.txt ${WORKDIR}/logs/${COHORT}/${S}.filter_stats.txt
    )
    STATUS=$?
    rm -rf ${TMP_ROOT}/${S}
    if [[ ${STATUS} -eq 0 ]]; then
        touch ${DONE_DIR}/${S}.done
        echo "$(date '+%F %T')  ${S}: ok"
    else
        echo "$(date '+%F %T')  ${S}: FAILED"; FAILED=1
    fi
done <<< "${ROWS}"

exit ${FAILED}
