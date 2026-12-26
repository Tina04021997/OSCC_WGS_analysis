#!/bin/bash
# =============================================================================================
# ShatterSeek (chromothripsis) on the 343 OSCC tumours, on an interactive node.
#
#   1. ask for a node (from the login node):
#        srun -N 1 -n 1 -c 16 --mem=32G -t 4:00:00 -p platinum -q SLURM_QOS -A SLURM_ACCOUNT --pty bash
#   2. on the node:
#        cd /path/to/OSCC_project/Figure3_revision/ShatterSeek
#        bash run_shatterseek_tscc.sh
#
# Options (put before "bash"):
#   JOBS=16        tumours run at the same time (default: the cores of the job)
#   PLOTS=hc       PDFs for tumours with a high-confidence call (default); all = also low confidence; none
#   REDO=1         run ShatterSeek again for tumours that already have a result in out/objects
#   LIMIT=5        only the first 5 tumours (a test)
#   CONDA_ENV=...  the conda environment that has R and the ShatterSeek package (default ASCAT)
#
# Needs no BAM files: it reads the Delly records and the ASCAT segments already collected.
# It takes a few minutes.
# =============================================================================================
set -euo pipefail

# ============================== INPUT =======================================================
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FIGURE3_DIR="$(dirname "${HERE}")"                  # .../Figure3_revision
INPUTS_DIR="${HERE}/inputs"
OUT_DIR="${OUT_DIR:-${HERE}/out}"
# file in inputs/                where the copy comes from when it is not there yet
SOURCES=(
  "sv_records.tsv.gz:${FIGURE3_DIR}/inputs/sv_records.tsv.gz"
  "ascat_segments.tsv.gz:${FIGURE3_DIR}/inputs/ascat_segments.tsv.gz"
  "Figure3_per_tumour.tsv:${FIGURE3_DIR}/out/Figure3_per_tumour.tsv"
)
CONDA_SH=/path/to/anaconda3/etc/profile.d/conda.sh
CONDA_ENV="${CONDA_ENV:-ASCAT}"                     # the environment with R and ShatterSeek
# =============================================================================================

JOBS="${JOBS:-${SLURM_CPUS_PER_TASK:-4}}"
PLOTS="${PLOTS:-hc}"
REDO="${REDO:-0}"
LIMIT="${LIMIT:-0}"

stamp() { date "+[%F %T]"; }

if [ -z "${SLURM_JOB_ID:-}" ] && [ "${NO_SLURM_OK:-0}" != "1" ]; then
  echo "ERROR: this is not inside a SLURM job. Ask for an interactive node first:" >&2
  echo "  srun -N 1 -n 1 -c 16 --mem=32G -t 4:00:00 -p platinum -q SLURM_QOS -A SLURM_ACCOUNT --pty bash" >&2
  exit 1
fi

mkdir -p "${INPUTS_DIR}" "${OUT_DIR}/logs"
LOG="${OUT_DIR}/logs/shatterseek_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee "${LOG}") 2>&1
echo "$(stamp) node $(hostname), job ${SLURM_JOB_ID:-none}, ${JOBS} tumours at a time"

# ---- inputs: use the copy in inputs/, make it when it is absent
missing=0
for pair in "${SOURCES[@]}"; do
  name="${pair%%:*}"; origin="${pair#*:}"
  if [ -s "${INPUTS_DIR}/${name}" ]; then
    echo "$(stamp) input ${name}: already in inputs/ ($(date -r "${INPUTS_DIR}/${name}" "+%F %H:%M"))"
    if [ -s "${origin}" ] && ! cmp -s "${origin}" "${INPUTS_DIR}/${name}"; then
      echo "$(stamp) WARNING: ${name} in inputs/ differs from ${origin}; the copy in inputs/ is used."
      echo "$(stamp)          Delete inputs/${name} and run again to take the Figure 3 file."
    fi
  elif [ -s "${origin}" ]; then
    cp -p "${origin}" "${INPUTS_DIR}/${name}"
    echo "$(stamp) input ${name}: copied from ${origin}"
  else
    echo "$(stamp) WARNING: ${name} NOT FOUND, neither in inputs/ nor at ${origin}" >&2
    missing=1
  fi
done
if [ "${missing}" = "1" ]; then
  echo "$(stamp) ERROR: input file(s) missing, see the warnings above. Nothing was run." >&2
  exit 1
fi

# ---- R with ShatterSeek
if [ -f "${CONDA_SH}" ]; then
  set +u
  source "${CONDA_SH}"
  conda activate "${CONDA_ENV}"
  set -u
  echo "$(stamp) conda environment: ${CONDA_ENV}"
else
  echo "$(stamp) WARNING: ${CONDA_SH} not found; using the Rscript on the PATH"
fi
if ! command -v Rscript >/dev/null; then
  echo "$(stamp) ERROR: no Rscript in the environment '${CONDA_ENV}'. Set CONDA_ENV to the one you ran ShatterSeek in." >&2
  exit 1
fi
echo "$(stamp) $(Rscript --version 2>&1)"
if ! Rscript -e 'suppressWarnings(suppressPackageStartupMessages({library(ShatterSeek); library(gridExtra)})); cat("ShatterSeek", as.character(packageVersion("ShatterSeek")), "\n")'; then
  echo "$(stamp) ERROR: the R of '${CONDA_ENV}' cannot load ShatterSeek (or gridExtra)." >&2
  found=""
  if command -v conda >/dev/null; then
    while read -r env_path; do
      if [ -d "${env_path}/lib/R/library/ShatterSeek" ]; then found="${found} $(basename "${env_path}")"; fi
    done < <(conda env list 2>/dev/null | awk '!/^#/ && NF {print $NF}')
  fi
  if [ -n "${found}" ]; then
    echo "  Conda environment(s) that do have ShatterSeek:${found}" >&2
  else
    echo "  No conda environment with ShatterSeek was found." >&2
  fi
  echo "  Either set CONDA_ENV to the environment you used before, for example" >&2
  echo "    CONDA_ENV=myenv bash run_shatterseek_tscc.sh" >&2
  echo "  or install it once in this environment (on the login node, it needs the internet):" >&2
  echo "    conda activate ${CONDA_ENV}" >&2
  echo "    Rscript -e 'install.packages(c(\"remotes\",\"gridExtra\"), repos=\"https://cloud.r-project.org\"); remotes::install_github(\"parklab/ShatterSeek\")'" >&2
  exit 1
fi

# ---- run
options=(--jobs "${JOBS}" --plots "${PLOTS}" --inputs-dir "${INPUTS_DIR}" --out-dir "${OUT_DIR}")
[ "${REDO}" = "1" ] && options+=(--redo)
[ "${LIMIT}" != "0" ] && options+=(--limit "${LIMIT}")
status=0
Rscript "${HERE}/run_shatterseek.R" "${options[@]}" || status=$?

echo
if [ "${status}" = "0" ]; then
  echo "$(stamp) Finished. Results: ${OUT_DIR}"
elif [ "${status}" = "2" ]; then
  echo "$(stamp) Finished, but some tumours FAILED in ShatterSeek: see the warnings above and out/shatterseek_summary.txt" >&2
else
  echo "$(stamp) ERROR: run_shatterseek.R stopped (exit ${status}). Log: ${LOG}" >&2
fi
echo "$(stamp) Log: ${LOG}"
exit "${status}"
