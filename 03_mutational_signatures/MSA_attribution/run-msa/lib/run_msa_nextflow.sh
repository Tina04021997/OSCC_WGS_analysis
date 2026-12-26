#!/usr/bin/env bash
# run_msa_nextflow.sh -- launch one MSA 3.0 (DSL2) auto-optimised run.
# Single source of truth for the nextflow invocation; used directly in local mode and
# sourced by the generated sbatch wrapper in Slurm mode. Penalties/deprioritise come from
# the -c override config (MSA_3 install stays pristine).
#
# All args are --key value. Required: --conda-sh --env --msa-home --penalty-config
#   --dataset --output-path --input-tables --signature-tables --signature-prefix --mutation-type
# Optional: --sbs-context (SBS only), --nxf-ver (default 25.04.8), --profile (default conda),
#   --resume, --local-cpus N (adds a local-executor cap for non-Slurm 32-core machines),
#   --plot-input-spectra true|false (default false)
set -euo pipefail

PROFILE="conda"
RESUME=""
SBS_CONTEXT=""
LOCAL_CPUS=""
PLOT_INPUT_SPECTRA="false"
# Empty => use whatever Nextflow the conda env provides (must be DSL2, >=21.04).
# Only pin NXF_VER if --nxf-ver is passed AND that launcher build is cached/reachable.
NXF_VER_ARG=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --conda-sh) CONDA_SH="$2"; shift 2;;
    --env) ENV="$2"; shift 2;;
    --msa-home) MSA_HOME="$2"; shift 2;;
    --penalty-config) PENALTY_CONFIG="$2"; shift 2;;
    --dataset) DATASET="$2"; shift 2;;
    --output-path) OUTPUT_PATH="$2"; shift 2;;
    --input-mutation-table) INPUT_MUTATION_TABLE="$2"; shift 2;;
    --signatures-file) SIGNATURES_FILE="$2"; shift 2;;
    --mutation-type) MUTATION_TYPE="$2"; shift 2;;
    --sbs-context) SBS_CONTEXT="$2"; shift 2;;
    --nxf-ver) NXF_VER_ARG="$2"; shift 2;;
    --profile) PROFILE="$2"; shift 2;;
    --resume) RESUME="-resume"; shift 1;;
    --local-cpus) LOCAL_CPUS="$2"; shift 2;;
    --plot-input-spectra) PLOT_INPUT_SPECTRA="$2"; shift 2;;
    *) echo "Unknown arg: $1" >&2; exit 2;;
  esac
done

: "${CONDA_SH:?} ${ENV:?} ${MSA_HOME:?} ${PENALTY_CONFIG:?} ${DATASET:?} ${OUTPUT_PATH:?}"
: "${INPUT_MUTATION_TABLE:?} ${SIGNATURES_FILE:?} ${MUTATION_TYPE:?}"

# shellcheck disable=SC1090
source "$CONDA_SH"
conda activate "$ENV"
# Only pin NXF_VER when explicitly requested; otherwise use the env's nextflow.
if [[ -n "$NXF_VER_ARG" ]]; then export NXF_VER="$NXF_VER_ARG"; fi

export NXF_CONDA_CACHEDIR="/path/to/software/MSA_conda_cache"


mkdir -p "$OUTPUT_PATH"
# Run FROM the output dir so Nextflow's launchDir (work/, .nextflow/, nf-pipeline_info/)
# lands under the output folder, not the wrapper's folder or the submit dir.
cd "$OUTPUT_PATH"

NF="${MSA_HOME}/run_auto_optimised_analysis.nf"
[[ -f "$NF" ]] || { echo "Not found: $NF" >&2; exit 1; }

# Optional local-executor cap for a single fat node (non-Slurm 32-core machine).
CONFIG_ARGS=(-c "$PENALTY_CONFIG")
if [[ -n "$LOCAL_CPUS" ]]; then
  LOCAL_CFG="${OUTPUT_PATH}/local_executor.config"
  {
    echo "// Auto-generated: cap the local Nextflow executor for a single node."
    echo "executor { name = 'local'; cpus = ${LOCAL_CPUS} }"
  } > "$LOCAL_CFG"
  CONFIG_ARGS+=(-c "$LOCAL_CFG")
fi

CTX_ARG=()
if [[ "$MUTATION_TYPE" == "SBS" && -n "$SBS_CONTEXT" ]]; then
  CTX_ARG=(--SBS_context "$SBS_CONTEXT")
fi

set -x
# NOTE: plotting flags (plot_input_spectra, plot_signatures, ...) are set as real booleans in
# the -c penalty config, NOT on the CLI: a CLI `--plot_input_spectra false` is parsed as the
# STRING "false" (truthy) and would re-enable plotting. MSA's internal plotting is disabled
# there, which also avoids MSA-3 plot path errors.
nextflow run "$NF" -profile "$PROFILE" $RESUME "${CONFIG_ARGS[@]}" \
  --dataset "$DATASET" \
  --input_mutation_table "$INPUT_MUTATION_TABLE" \
  --signatures_file "$SIGNATURES_FILE" \
  --output_path "$OUTPUT_PATH" \
  --mutation_types "$MUTATION_TYPE" \
  "${CTX_ARG[@]}"
