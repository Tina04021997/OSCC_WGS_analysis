#!/usr/bin/env bash
# ------------------------------------------------------------------
# SigProfilerExtractor on the clustered-mutation matrices, run directly
# on an interactive node (no sbatch, no GPU).
#
#   bash run_SPE_interactive.sh kataegis        # node 1
#   bash run_SPE_interactive.sh omikli          # node 2
#   bash run_SPE_interactive.sh omikli 16       # second argument: threads (default 16)
#
# INPUT  (in the folder this script is in; written by filter_clustered_matrices.py)
#   kataegis: Kateagis.SBS96.min20.all     omikli: Omikli.SBS96.min50.all
# OUTPUT (same folder)
#   output_extractor_Kateagis_SBS96/       output_extractor_Omikli_SBS96/
#   spe_logs_<...>/SPE_<...>_interactive.log
#
# SigProfilerExtractor settings: ranks 1 to 20, 100 replicates, normalisation
# cutoff 30000, gpu=False.
# ------------------------------------------------------------------
set -eo pipefail          # no 'set -u': 'conda activate' stops on unset variables under it

WHICH="${1:-}"
THREADS="${2:-16}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

case "${WHICH}" in
  kataegis) MATRIX="Kateagis.SBS96.min20.all"; NAME="Kateagis_SBS96" ;;
  omikli)   MATRIX="Omikli.SBS96.min50.all";   NAME="Omikli_SBS96" ;;
  *) echo "usage: bash run_SPE_interactive.sh kataegis|omikli [threads]" >&2; exit 2 ;;
esac

INPUT_FILE="${HERE}/${MATRIX}"
OUTPUT_DIR="${HERE}/output_extractor_${NAME}"
LOG_DIR="${HERE}/spe_logs_${NAME}"
LOG="${LOG_DIR}/SPE_${NAME}_interactive.log"

if [[ ! -f "${INPUT_FILE}" ]]; then
  echo "[ERROR] input matrix not found: ${INPUT_FILE}" >&2; exit 1
fi
if [[ -e "${OUTPUT_DIR}" ]]; then
  echo "[ERROR] ${OUTPUT_DIR} already exists; rename it first (for example add _Nov23) so results are not mixed" >&2
  exit 1
fi
mkdir -p "${LOG_DIR}"

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate sptools

# one thread per worker: SigProfilerExtractor already starts ${THREADS} worker processes
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

{
  echo "[INFO] $(date)  host $(hostname)  threads ${THREADS}"
  echo "[INFO] input:  ${INPUT_FILE}  ($(head -1 "${INPUT_FILE}" | awk -F'\t' '{print NF-1}') samples, $(($(wc -l < "${INPUT_FILE}") - 1)) mutation types)"
  echo "[INFO] output: ${OUTPUT_DIR}"
  python -c "
from SigProfilerExtractor import sigpro as sig

if __name__ == '__main__':
    sig.sigProfilerExtractor(
        input_type='matrix',
        output='${OUTPUT_DIR}',
        input_data='${INPUT_FILE}',
        opportunity_genome='GRCh38',
        minimum_signatures=1,
        maximum_signatures=20,
        nmf_replicates=100,
        context_type='SBS',
        cpu=${THREADS},
        matrix_normalization=30000,
        gpu=False
    )
"
  echo "[INFO] $(date)  SigProfilerExtractor completed for ${NAME}"
} 2>&1 | tee "${LOG}"
