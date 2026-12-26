#!/usr/bin/env bash
set -euo pipefail

# =========================
# ---- Cluster config -----
# =========================
PARTITION="platinum"
QOS="SLURM_QOS"
ACCOUNT="SLURM_ACCOUNT"
TIME="80:00:00"
MEM="500G"
CPUS=32
MAIL="user@example.edu"

CONDA_SH="/path/to/anaconda3/etc/profile.d/conda.sh"
CONDA_ENV="sptools"

# =========================
# ---- Input files --------
# =========================
INPUT_DIR="/path/to/OSCC_project/Mutational_signature/SBS288"

declare -a INPUT_FILES=(
  "${INPUT_DIR}/SBS288_concatenated_OSCC.all"
)

declare -a OUTPUT_DIRS=(
  "./output_extractor_OSCC_SBS288_30sig"
)

declare -a JOB_LABELS=(
  "SPE_SBS288_OSCC_30sig"
)

# =========================
# ---- Log directory ------
# =========================
LOG_DIR="./spe_logs_SBS288_30sig"
mkdir -p "${LOG_DIR}"

# =========================
# ---- Submit jobs --------
# =========================
echo "[INFO] Submitting ${#INPUT_FILES[@]} SigProfilerExtractor jobs for SBS288..."

for i in "${!INPUT_FILES[@]}"; do
  INPUT_FILE="${INPUT_FILES[$i]}"
  OUTPUT_DIR="${OUTPUT_DIRS[$i]}"
  LABEL="${JOB_LABELS[$i]}"

  if [[ ! -f "${INPUT_FILE}" ]]; then
    echo "[ERROR] Input file not found: ${INPUT_FILE}" >&2
    continue
  fi

  OUT_LOG="${LOG_DIR}/${LABEL}.out"
  ERR_LOG="${LOG_DIR}/${LABEL}.err"

  echo "[INFO] Submitting ${LABEL}"
  echo "       Input:  ${INPUT_FILE}"
  echo "       Output: ${OUTPUT_DIR}"

  JOBID=$(
    sbatch --parsable \
      -J "${LABEL}" \
      -N 1 \
      -n 1 \
      -c "${CPUS}" \
      -t "${TIME}" \
      -p "${PARTITION}" \
      -q "${QOS}" \
      -A "${ACCOUNT}" \
      --mem="${MEM}" \
      --mail-user="${MAIL}" \
      --mail-type=BEGIN,END,FAIL \
      -o "${OUT_LOG}" \
      -e "${ERR_LOG}" \
      --wrap "
        set -euo pipefail
        source '${CONDA_SH}'
        conda activate '${CONDA_ENV}'

        export OMP_NUM_THREADS='${CPUS}'
        export MKL_NUM_THREADS='${CPUS}'

        echo '[INFO] Starting SigProfilerExtractor for ${LABEL}'
        echo '[INFO] Input: ${INPUT_FILE}'
        echo '[INFO] Output: ${OUTPUT_DIR}'
        echo '[INFO] Hostname: '\$(hostname)

        python -c \"
from SigProfilerExtractor import sigpro as sig

sig.sigProfilerExtractor(
    input_type='matrix',
    output='${OUTPUT_DIR}',
    input_data='${INPUT_FILE}',
    opportunity_genome='GRCh38',
    minimum_signatures=1,
    maximum_signatures=30,
    nmf_replicates=100,
    context_type='SBS',
    cpu=${CPUS},
    matrix_normalization='30000',
    gpu=False
)
\"

        echo '[INFO] SigProfilerExtractor completed for ${LABEL}'
      "
  )

  echo "[INFO] Submitted ${LABEL} as JobID ${JOBID}"
  echo ""
done

echo "[DONE] All ${#INPUT_FILES[@]} jobs submitted!"
echo ""
echo "Check job status with:"
echo "  squeue -u \$(whoami)"
echo ""
echo "Check logs in: ${LOG_DIR}/"
echo "  tail -f ${LOG_DIR}/SPE_SBS288_*.out"