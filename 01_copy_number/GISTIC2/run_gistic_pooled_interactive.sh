#!/bin/bash
# ------------------------------------------------------------------
# Pooled GISTIC2 run: the three OSCC cohorts (TW, TCGA, Mutographs)
# together in ONE analysis, on an interactive node.
#
# Same converter (ascat_to_gistic.py) and same GISTIC2 options as
# run_gistic_array.slurm.
# What is different:
#   - one run over all tumours instead of one run per cohort
#   - the tumours are exactly the files listed in
#       GISTIC2/OSCC_pooled/inputs/pooled_segment_files.tsv
#     (343 ASCAT segment files; HNC3844 is not in the list and the
#     script stops if it ever is)
#   - the conversion runs in parallel, one process per tumour
#     (GISTIC2 itself is single-threaded; extra cores do not speed it up)
#
# How to run
#   1. on the login node:
#        srun -N 1 -n 1 -c 16 --mem=64G -t 8:00:00 -p platinum -q SLURM_QOS -A SLURM_ACCOUNT --pty bash
#   2. on the compute node:
#        cd /path/to/OSCC_project/GISTIC2
#        bash run_gistic_pooled_interactive.sh
#
# Options (put in front of "bash", e.g.  STEP=gistic bash run_gistic_pooled_interactive.sh)
#   STEP=all        convert, then GISTIC2 (default)
#   STEP=convert    only write the pooled seg file
#   STEP=gistic     only GISTIC2, on the pooled seg file already written
#   REDO_CONVERT=1  convert again even when the pooled seg file exists
#   JOBS=16         conversions run at the same time (default: cores of the job)
#
# Output: GISTIC2/OSCC_pooled/
#   OSCC_pooled.gistic_seg.txt      pooled seg file (input of GISTIC2)
#   OSCC_pooled.sample_map.tsv      GISTIC sample name -> cohort, patient, group
#   all_lesions.conf_95.txt, amp_genes.conf_95.txt, del_genes.conf_95.txt,
#   scores.gistic, broad_significance_results.txt ...   (GISTIC2 output)
#   logs/gistic_pooled_<date>.log   everything printed by this script
# ------------------------------------------------------------------

set -euo pipefail

# ============================ INPUT ============================
PROJECT_ROOT=${PROJECT_ROOT:-/path/to/OSCC_project}
OUT_ROOT=${OUT_ROOT:-${PROJECT_ROOT}/GISTIC2}
POOL=${POOL:-OSCC_pooled}
POOL_OUT=${OUT_ROOT}/${POOL}

# cohort, patient, group, segments_file: one row per tumour of the pooled run
SAMPLE_LIST=${SAMPLE_LIST:-${POOL_OUT}/inputs/pooled_segment_files.tsv}
EXPECTED_TUMOURS=${EXPECTED_TUMOURS:-343}
EXCLUDED_PATIENTS="HNC3844"                      # not OSCC: never in the pooled run

CONVERT_SCRIPT=${CONVERT_SCRIPT:-${OUT_ROOT}/ascat_to_gistic.py}

# LogR folders for the real marker counts (all cohorts; searched in this order,
# a tumour without a LogR file gets the density estimate, as in the cohort runs)
OC_OL=/path/to/projects
if [ -n "${LOGR_DIRS_OVERRIDE:-}" ]; then
  read -r -a LOGR_DIRS <<< "${LOGR_DIRS_OVERRIDE}"
else
  LOGR_DIRS=(
    "${OC_OL}/Mutograph/analysis/RESULTS/ASCAT"
    "${OC_OL}/TCGA_OSCC/analysis/RESULTS/ASCAT"
    "${OC_OL}/TCGA_OSCC/analysis2/ASCAT"
    "${OC_OL}/NIH_AHEAD/Third_cancer/batch1/RESULTS/ASCAT"
    "${OC_OL}/NIH_AHEAD/Third_cancer/batch2/RESULTS/ASCAT"
    "${OC_OL}/NIH_AHEAD/Third_cancer/batch3/RESULTS/ASCAT"
    "${OC_OL}/NIH_AHEAD/Third_cancer/batch4/RESULTS/ASCAT"
  )
fi

# GISTIC2 install: the copy in the home folder when it is there,
# else the install of run_gistic_array.slurm
if [ -z "${GISTIC_DIR:-}" ]; then
  if [ -x /path/to/home/software/GISTIC2_full/gistic2 ]; then
    GISTIC_DIR=/path/to/home/software/GISTIC2_full
  else
    GISTIC_DIR=/path/to/software/GISTIC2
  fi
fi
MCR_ROOT=${GISTIC_DIR}/MATLAB_Compiler_Runtime/v83
REFGENE=${REFGENE:-${GISTIC_DIR}/refgenefiles/hg38.UCSC.add_miR.160920.refgene.mat}

CONDA_SH=${CONDA_SH:-/path/to/anaconda3/etc/profile.d/conda.sh}
CONDA_ENV=${CONDA_ENV:-base}                     # needs pandas and numpy
# ===============================================================

STEP=${STEP:-all}
REDO_CONVERT=${REDO_CONVERT:-0}
JOBS=${JOBS:-${SLURM_CPUS_PER_TASK:-16}}

case "${STEP}" in
  all|convert|gistic) ;;
  *) echo "ERROR: STEP must be all, convert or gistic (got '${STEP}')" >&2; exit 1 ;;
esac

say()  { echo "[$(date '+%F %T')] $*"; }
warn() { echo "[$(date '+%F %T')] WARNING: $*" >&2; }
die()  { echo "[$(date '+%F %T')] ERROR: $*" >&2; exit 1; }

# ---- where am I ----
if [ -z "${SLURM_JOB_ID:-}" ] && [ "${NO_SLURM_OK:-0}" != "1" ]; then
  die "this is not a compute node (no SLURM job). Start the interactive job first:
       srun -N 1 -n 1 -c 16 --mem=64G -t 8:00:00 -p platinum -q SLURM_QOS -A SLURM_ACCOUNT --pty bash"
fi

mkdir -p "${POOL_OUT}/logs"
LOG=${POOL_OUT}/logs/gistic_pooled_$(date '+%Y%m%d_%H%M%S').log
exec > >(tee -a "${LOG}") 2>&1

DDN_SEG_FILE=${POOL_OUT}/${POOL}.gistic_seg.txt
DDN_MAP_FILE=${POOL_OUT}/${POOL}.sample_map.tsv

say "================================"
say "Pooled GISTIC2 run: ${POOL}   (step: ${STEP})"
say "Node:          $(hostname)   job ${SLURM_JOB_ID:-none}   conversions at a time: ${JOBS}"
say "Tumour list:   ${SAMPLE_LIST}"
say "Converter:     ${CONVERT_SCRIPT}"
say "GISTIC2:       ${GISTIC_DIR}"
say "Output (DDN):  ${POOL_OUT}"
say "Log:           ${LOG}"
say "================================"

# ---- local scratch: everything write-heavy happens here ----
SCRATCH_DIR=${SCRATCH_DIR:-/scratch/${USER}/job_${SLURM_JOB_ID:-none}}
mkdir -p "${SCRATCH_DIR}" 2>/dev/null || die "cannot create the local scratch folder ${SCRATCH_DIR}"
touch "${SCRATCH_DIR}/.write_test" 2>/dev/null || die "local scratch folder ${SCRATCH_DIR} is not writable"
rm -f "${SCRATCH_DIR}/.write_test"
SCRATCH_OUT=${SCRATCH_DIR}/${POOL}
mkdir -p "${SCRATCH_OUT}"
say "Local scratch OK: ${SCRATCH_DIR} ($(df -h "${SCRATCH_DIR}" | awk 'NR==2{print $4}') available)"
SEG_FILE=${SCRATCH_OUT}/${POOL}.gistic_seg.txt

# ==================================================================
# 1. pooled seg file
# ==================================================================
need_convert=1
if [ "${STEP}" = "gistic" ]; then
  need_convert=0
elif [ -s "${DDN_SEG_FILE}" ] && [ -s "${DDN_MAP_FILE}" ] && [ "${REDO_CONVERT}" != "1" ] \
     && [ "${DDN_SEG_FILE}" -nt "${SAMPLE_LIST}" ]; then
  need_convert=0
  say "Pooled seg file is already there and newer than the tumour list: not converted again"
  say "  (REDO_CONVERT=1 to convert again)"
fi

if [ "${need_convert}" = "1" ]; then
  [ -s "${SAMPLE_LIST}" ]    || die "tumour list not found: ${SAMPLE_LIST}"
  [ -s "${CONVERT_SCRIPT}" ] || die "converter not found: ${CONVERT_SCRIPT}"

  if [ -f "${CONDA_SH}" ]; then
    # shellcheck disable=SC1090
    source "${CONDA_SH}"
    conda activate "${CONDA_ENV}"
  else
    warn "conda not found at ${CONDA_SH}: using the python3 on the PATH"
  fi
  python3 -c "import pandas, numpy" || die "python3 ($(command -v python3)) has no pandas / numpy"

  # ---- the list: columns, excluded patients, number of tumours, files ----
  header=$(head -1 "${SAMPLE_LIST}")
  [ "${header}" = "$(printf 'cohort\tpatient\tgroup\tsegments_file')" ] \
    || die "the tumour list must have the columns cohort, patient, group, segments_file (tab separated)"

  for patient in ${EXCLUDED_PATIENTS}; do
    if awk -F'\t' -v p="${patient}" 'NR > 1 && (index($2, p) || index($4, p)) {found = 1} END {exit !found}' "${SAMPLE_LIST}"; then
      die "${patient} is in the tumour list; it must not be in the pooled run"
    fi
  done

  n_listed=$(awk 'NR > 1 && NF' "${SAMPLE_LIST}" | wc -l | tr -d ' ')
  say "Tumours in the list: ${n_listed}"
  awk -F'\t' 'NR > 1 && NF {n[$1 " / " $3]++} END {for (k in n) print "    " n[k] "  " k}' "${SAMPLE_LIST}" | sort -k2
  if [ "${n_listed}" != "${EXPECTED_TUMOURS}" ]; then
    die "${n_listed} tumours in the list, ${EXPECTED_TUMOURS} expected (EXPECTED_TUMOURS=${n_listed} if this is intended)"
  fi
  duplicated=$(awk -F'\t' 'NR > 1 && NF {print $4}' "${SAMPLE_LIST}" | sort | uniq -d)
  [ -z "${duplicated}" ] || die "segment files listed more than once:
${duplicated}"

  n_missing=0
  while IFS=$'\t' read -r cohort patient group seg; do
    if [ ! -s "${seg}" ]; then
      warn "ASCAT segment file not found or empty: ${cohort} ${patient}  ${seg}"
      n_missing=$((n_missing + 1))
    fi
  done < <(awk 'NR > 1 && NF' "${SAMPLE_LIST}")
  [ "${n_missing}" = "0" ] || die "${n_missing} ASCAT segment file(s) missing (listed above): nothing was run"
  say "All ${n_listed} ASCAT segment files found"

  for d in "${LOGR_DIRS[@]}"; do
    [ -d "${d}" ] || warn "LogR folder not found: ${d}"
  done

  # ---- convert: one process per tumour, ${JOBS} at a time ----
  PARTS=${SCRATCH_OUT}/seg_parts
  rm -rf "${PARTS}"
  mkdir -p "${PARTS}"
  WORKER=${PARTS}/convert_one.sh
  {
    echo '#!/bin/bash'
    echo '# $1 = row number, $2 = ASCAT segment file'
    printf 'python3 %q "$2" --logr-dir' "${CONVERT_SCRIPT}"
    printf ' %q' "${LOGR_DIRS[@]}"
    printf ' -o %q/"$1".seg.txt > %q/"$1".out 2> %q/"$1".err\n' "${PARTS}" "${PARTS}" "${PARTS}"
  } > "${WORKER}"

  say "Converting ${n_listed} tumours (${JOBS} at a time) ..."
  if ! awk -F'\t' 'NR > 1 && NF {printf "%04d\t%s\n", NR - 1, $4}' "${SAMPLE_LIST}" \
       | xargs -P "${JOBS}" -n 2 bash "${WORKER}"; then
    warn "at least one conversion failed; messages:"
    cat "${PARTS}"/*.err >&2 || true
    die "conversion failed: nothing was run"
  fi

  # ---- pool: one header, tumours in the order of the list ----
  MAP_FILE=${SCRATCH_OUT}/${POOL}.sample_map.tsv
  printf 'gistic_sample\tcohort\tpatient\tgroup\tsegments\tsegments_file\n' > "${MAP_FILE}"
  : > "${SEG_FILE}"
  row=0
  while IFS=$'\t' read -r cohort patient group seg; do
    row=$((row + 1))
    part=${PARTS}/$(printf '%04d' "${row}").seg.txt
    [ -s "${part}" ] || die "no converted file for ${cohort} ${patient} (${seg})"
    if [ "${row}" = "1" ]; then head -1 "${part}" > "${SEG_FILE}"; fi
    tail -n +2 "${part}" >> "${SEG_FILE}"
    names=$(tail -n +2 "${part}" | cut -f1 | sort -u)
    n_names=$(printf '%s\n' "${names}" | awk 'NF' | wc -l | tr -d ' ')
    n_segments=$(tail -n +2 "${part}" | wc -l | tr -d ' ')
    if [ "${n_names}" != "1" ]; then
      die "${seg}: ${n_names} sample names in one file (1 expected): ${names//$'\n'/, }"
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "${names}" "${cohort}" "${patient}" "${group}" "${n_segments}" "${seg}" >> "${MAP_FILE}"
  done < <(awk 'NR > 1 && NF' "${SAMPLE_LIST}")

  duplicated=$(tail -n +2 "${MAP_FILE}" | cut -f1 | sort | uniq -d)
  [ -z "${duplicated}" ] || die "the same sample name in more than one file:
${duplicated}"
  n_pooled=$(tail -n +2 "${SEG_FILE}" | cut -f1 | sort -u | wc -l | tr -d ' ')
  [ "${n_pooled}" = "${n_listed}" ] || die "${n_pooled} samples in the pooled seg file, ${n_listed} expected"

  # ---- messages of the converter ----
  n_fallback=$(cat "${PARTS}"/*.err | grep -c "no LogR file found" || true)
  n_dropped=$(cat "${PARTS}"/*.err | grep -c "missing nMajor/nMinor" || true)
  cat "${PARTS}"/*.err > "${SCRATCH_OUT}/${POOL}.convert_messages.txt"
  say "Pooled seg file: $(($(wc -l < "${SEG_FILE}") - 1)) segments, ${n_pooled} tumours"
  say "Marker counts:   $((n_listed - n_fallback)) tumours from their LogR file, ${n_fallback} from the density estimate"
  if [ "${n_fallback}" != "0" ]; then
    warn "${n_fallback} tumour(s) without a LogR file (density estimate used), by cohort:"
    grep -h "no LogR file found" "${PARTS}"/*.err | sed "s/.*for sample '\([^']*\)'.*/\1/" | sort \
      | awk -F'\t' 'NR == FNR {c[$1] = $2; next} {n[c[$1]]++} END {for (k in n) print "    " n[k] "  " k}' \
        <(tail -n +2 "${MAP_FILE}") - >&2
  fi
  [ "${n_dropped}" = "0" ] || warn "${n_dropped} file(s) with segments dropped for missing nMajor / nMinor"
  other=$(cat "${PARTS}"/*.err | grep -v "no LogR file found" | grep -v "missing nMajor/nMinor" || true)
  [ -z "${other}" ] || { warn "other messages of the converter:"; printf '%s\n' "${other}" >&2; }

  # ---- keep the pooled seg file in the output folder ----
  timeout 300 cp "${SEG_FILE}" "${DDN_SEG_FILE}"   || die "copying the pooled seg file to DDN failed"
  timeout 300 cp "${MAP_FILE}" "${DDN_MAP_FILE}"   || die "copying the sample map to DDN failed"
  timeout 300 cp "${SCRATCH_OUT}/${POOL}.convert_messages.txt" "${POOL_OUT}/" || warn "converter messages not copied to DDN"
  rm -rf "${PARTS}"
  say "Saved: ${DDN_SEG_FILE}"
  say "Saved: ${DDN_MAP_FILE}"
else
  [ -s "${DDN_SEG_FILE}" ] || die "pooled seg file not found: ${DDN_SEG_FILE}  (run without STEP=gistic first)"
  [ -s "${DDN_MAP_FILE}" ] || warn "sample map not found: ${DDN_MAP_FILE}"
  timeout 300 cp "${DDN_SEG_FILE}" "${SEG_FILE}" || die "copying the pooled seg file from DDN timed out or failed"
  n_pooled=$(tail -n +2 "${SEG_FILE}" | cut -f1 | sort -u | wc -l | tr -d ' ')
  say "Pooled seg file copied to scratch: $(($(wc -l < "${SEG_FILE}") - 1)) segments, ${n_pooled} tumours"
  [ "${n_pooled}" = "${EXPECTED_TUMOURS}" ] || warn "${n_pooled} tumours in the pooled seg file, ${EXPECTED_TUMOURS} expected"
  for patient in ${EXCLUDED_PATIENTS}; do
    if cut -f1 "${SEG_FILE}" | grep -q "${patient}"; then
      die "${patient} is in the pooled seg file; it must not be in the pooled run"
    fi
  done
fi

if [ "${STEP}" = "convert" ]; then
  say "Done (STEP=convert): no GISTIC2 run"
  exit 0
fi

# ==================================================================
# 2. GISTIC2 (same options as the cohort runs), output on local scratch
# ==================================================================
[ -x "${GISTIC_DIR}/gistic2" ] || die "GISTIC2 not found: ${GISTIC_DIR}/gistic2"
[ -s "${REFGENE}" ]            || die "refgene file not found: ${REFGENE}"
[ -d "${MCR_ROOT}" ]           || die "MATLAB runtime not found: ${MCR_ROOT}"

export LD_LIBRARY_PATH=${MCR_ROOT}/runtime/glnxa64:${MCR_ROOT}/bin/glnxa64:${MCR_ROOT}/sys/os/glnxa64:${LD_LIBRARY_PATH:-}
export XAPPLRESDIR=${MCR_ROOT}/X11/app-defaults
unset DISPLAY

say "GISTIC2 starts (single thread; the three cohort runs took about 10 minutes each,"
say "  expect a longer run for the pooled ${n_pooled} tumours)"

# gistic2 calls ./gp_gistic2_from_seg by a relative path: run it from its own folder
cd "${GISTIC_DIR}"
"${GISTIC_DIR}/gistic2" \
  -b "${SCRATCH_OUT}" \
  -seg "${SEG_FILE}" \
  -refgene "${REFGENE}" \
  -genegistic 1 \
  -broad 1 \
  -brlen 0.98 \
  -conf 0.95 \
  -armpeel 1 \
  -savegene 1 \
  -gcm extreme \
  -qvt 0.25 \
  -js 4 \
  -maxspace 10000 \
  -maxseg 10000 \
  -rx 1
cd "${OUT_ROOT}"

say "GISTIC2 finished"

# ---- the output that must be there ----
n_absent=0
for f in all_lesions.conf_95.txt amp_genes.conf_95.txt del_genes.conf_95.txt scores.gistic \
         broad_significance_results.txt all_data_by_genes.txt all_thresholded.by_genes.txt; do
  if [ ! -s "${SCRATCH_OUT}/${f}" ]; then
    warn "GISTIC2 output not found: ${f}"
    n_absent=$((n_absent + 1))
  fi
done
if [ -s "${SCRATCH_OUT}/all_lesions.conf_95.txt" ]; then
  n_amp=$(awk -F'\t' '$1 ~ /^Amplification Peak/ && $1 !~ /CN values/' "${SCRATCH_OUT}/all_lesions.conf_95.txt" | wc -l | tr -d ' ')
  n_del=$(awk -F'\t' '$1 ~ /^Deletion Peak/ && $1 !~ /CN values/' "${SCRATCH_OUT}/all_lesions.conf_95.txt" | wc -l | tr -d ' ')
  n_cols=$(head -1 "${SCRATCH_OUT}/all_lesions.conf_95.txt" | awk -F'\t' '{n = 0; for (i = 10; i <= NF; i++) if ($i != "") n++; print n}')
  say "Peaks (q < 0.25): ${n_amp} amplification, ${n_del} deletion; tumours in all_lesions: ${n_cols}"
fi

# ==================================================================
# 3. results back to the output folder
# ==================================================================
say "Copying the results to ${POOL_OUT} ..."
if ! timeout 1800 rsync -a "${SCRATCH_OUT}/" "${POOL_OUT}/"; then
  die "copying the results back to DDN timed out or failed.
       They are still in ${SCRATCH_OUT} until this job ends: copy them by hand before leaving the node"
fi
rm -rf "${SCRATCH_OUT}"

if [ "${n_absent}" != "0" ]; then
  die "${n_absent} expected GISTIC2 output file(s) missing (listed above); what was written is in ${POOL_OUT}"
fi
say "Done: ${POOL} -> ${POOL_OUT}"
