#!/usr/bin/env bash
#
# VEP 111 + LOFTEE annotation of the COMPLETE germline file of a cohort
# (gene panel + added driver genes, written by C2_joint_filter_merge.sh):
#   <COHORT>/joint_vcf_complete/<COHORT>_germline_genes.complete.final.PASS.vcf.gz
#   -> <COHORT>/vep_complete/<COHORT>_germline_genes.VEP.LOFTEE.vcf.gz
#
# Same VEP options, plugins and checks as A3_vep_annotation.sh, with
#   - the input and output folders above (the existing <COHORT>/vep/ is not touched),
#   - a gnomAD AF subset that also covers the added genes (own file name),
#   - a final check that each of the 24 driver tumour suppressors has records.
#
# Submitted by C_submit_all.sh. By hand:   sbatch C3_vep_complete.sh <COHORT>
#
# Optional second argument: explicit input VCF path.
#
# NOTE ON RECORD COUNTS:
#   GATK writes .tbi indexes WITHOUT per-chromosome record counts, so
#   "bcftools index -n" reports 0 (or fails) on GATK output. This script
#   therefore counts records by reading the VCF itself (count_records),
#   which works no matter which tool created the index.
#
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 10:00:00
#SBATCH --mem=32G
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=user@example.edu
#SBATCH --job-name=vep_complete
#SBATCH --output=./logs.o/vep_complete_%j.o
#SBATCH --error=./logs.e/vep_complete_%j.e

set -Eeuo pipefail
shopt -s nullglob

if (( $# < 1 || $# > 2 )); then
    echo "Usage: sbatch $0 <COHORT> [INPUT_VCF]" >&2
    echo "Example: sbatch $0 Mutograph_OSCC" >&2
    exit 2
fi

COHORT="$1"

# ============================================================================
# CONFIG
# ============================================================================

WORKDIR=/path/to/OSCC_project/germline_analysis
GENE_INTERVALS="${WORKDIR}/targets_hg38_complete.bed"
CONDA_ENV=vep_loftee

DEFAULT_INVCF="${WORKDIR}/${COHORT}/joint_vcf_complete/${COHORT}_germline_genes.complete.final.PASS.vcf.gz"
INVCF="${2:-${DEFAULT_INVCF}}"

OUTDIR="${WORKDIR}/${COHORT}/vep_complete"
OUTVCF="${OUTDIR}/${COHORT}_germline_genes.VEP.LOFTEE.vcf.gz"
VEPSTATS="${OUTDIR}/${COHORT}_germline_genes.VEP.LOFTEE_summary.html"
VEP_WARNINGS="${OUTDIR}/${COHORT}_germline_genes.VEP.LOFTEE.warnings.txt"
VEP_SKIPPED="${OUTDIR}/${COHORT}_germline_genes.VEP.LOFTEE.skipped.txt"
RUN_LOG="${OUTDIR}/${COHORT}_VEP.LOFTEE.run.${SLURM_JOB_ID:-$$}.log"
HEADER_AUDIT="${OUTDIR}/${COHORT}_VEP.LOFTEE.header.txt"

# Same reference used in the joint-genotyping pipeline. The shared lab folder has one of
# two names: use whichever exists.
TOOLS=""
for d in SomaticBunny EVC_nextflow; do
    if [[ -s "/path/to/shared_resources/${d}/GRCh38_ref/GRCh38.d1.vd1.fa" ]]; then
        TOOLS="/path/to/shared_resources/${d}"
        break
    fi
done
if [[ -z "${TOOLS}" ]]; then
    echo "ERROR: GRCh38 reference not found under /path/to/shared_resources/{SomaticBunny,EVC_nextflow}" >&2
    exit 1
fi
REF="${TOOLS}/GRCh38_ref/GRCh38.d1.vd1.fa"

# The 24 tumour suppressors scored by oscc_driver_status.py.
FIGURE2_TSG="AJUBA ANKRD11 CASP8 CDKN2A ELAVL1 EP300 EPHA2 FAT1 FAT4 FBXW7 HUWE1 KMT2B KMT2C KMT2D MYH9 NOTCH1 NSD1 PARD3 PTPN14 PTPRB RASA1 TGFBR2 TP53 USP9X"

VEP_CACHE_DIR=/path/to/user_project_space/ensembl-vep
VEP_CACHE_VERSION=111

LOFTEE_DIR=/path/to/software/loftee_GRCh38_v1.0.4
LOFTEE_DATA="${LOFTEE_DIR}/data"
HUMAN_ANCESTOR="${LOFTEE_DATA}/human_ancestor.fa.gz"
GERP_BIGWIG="${LOFTEE_DATA}/gerp_conservation_scores.homo_sapiens.GRCh38.bw"
LOFTEE_SQL="${LOFTEE_DATA}/loftee.sql"

GNOMAD_FULL="${TOOLS}/Databases/GRCh38/af-only-gnomad.hg38_no_alt.vcf.gz"
GNOMAD_SUBSET="${WORKDIR}/gnomad_subset/af-only-gnomad.hg38_no_alt.genepanel_complete.normalized.vcf.gz"

mkdir -p "${OUTDIR}" "${WORKDIR}/gnomad_subset"

# Additional persistent cohort-specific log, in addition to Slurm stdout/stderr.
exec > >(tee -a "${RUN_LOG}") 2> >(tee -a "${RUN_LOG}" >&2)

trap 'status=$?; echo "ERROR: exit ${status} at line ${LINENO}: ${BASH_COMMAND}" >&2; exit "${status}"' ERR

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

# Set by validate_variant_file to the record count it read (empty for nocount).
VALIDATED_COUNT=""

require_file() {
    local file="$1"
    if [[ ! -s "${file}" ]]; then
        echo "ERROR: required file is missing or empty: ${file}" >&2
        exit 1
    fi
}

require_index() {
    local file="$1"
    if [[ ! -s "${file}.tbi" && ! -s "${file}.csi" ]]; then
        echo "ERROR: index missing for ${file}; expected .tbi or .csi" >&2
        exit 1
    fi
}

require_command() {
    local cmd="$1"
    if ! command -v "${cmd}" >/dev/null 2>&1; then
        echo "ERROR: command not found: ${cmd}" >&2
        exit 1
    fi
}

# Count data records by reading the file itself (NOT the index).
# Works for GATK-written indexes, which carry no count metadata.
# Under pipefail, a parse error in bcftools makes this function fail.
count_records() {
    local file="$1"
    bcftools view -H "${file}" | wc -l
}

# Validate a VCF: header parses, index is readable, and (optionally) every
# record parses. Usage:
#   validate_variant_file <file>          # header + index + full record count
#   validate_variant_file <file> nocount  # header + index only (for huge files)
validate_variant_file() {
    local file="$1"
    local mode="${2:-count}"
    local n_records

    VALIDATED_COUNT=""

    require_file "${file}"
    require_index "${file}"

    if ! bcftools view -h "${file}" >/dev/null; then
        echo "ERROR: bcftools cannot parse the header of ${file}" >&2
        exit 1
    fi

    # tabix -l lists indexed sequences; it works on GATK .tbi files too,
    # unlike "bcftools index -n/-s", which need count metadata.
    if ! tabix -l "${file}" >/dev/null; then
        echo "ERROR: cannot read the index for ${file}" >&2
        exit 1
    fi

    if [[ "${mode}" == "nocount" ]]; then
        echo "Validated variant file (header + index): ${file}"
        return 0
    fi

    if ! n_records=$(count_records "${file}"); then
        echo "ERROR: bcftools failed while reading records of ${file}" >&2
        exit 1
    fi

    if [[ ! "${n_records}" =~ ^[0-9]+$ ]]; then
        echo "ERROR: invalid record count for ${file}: ${n_records}" >&2
        exit 1
    fi

    VALIDATED_COUNT="${n_records}"
    echo "Validated variant file: ${file} (${n_records} records)"
}

echo "Run started: $(date -Is)"
echo "Cohort: ${COHORT}"
echo "Input:  ${INVCF}"
echo "Output: ${OUTVCF}"

# ============================================================================
# ENVIRONMENT
# ============================================================================

source /path/to/anaconda3/etc/profile.d/conda.sh

# Prevent old user Perl modules from overriding conda packages.
unset PERL5LIB

# Some conda activation hooks reference unset variables, which set -u
# would treat as fatal. Relax -u only while activating.
set +u
conda activate "${CONDA_ENV}"
set -u

# Do not rely on PATH for VEP. The cluster shell exposes a lab-wide VEP before
# the conda executable, so use the active environment's VEP by absolute path.
VEP_BIN="${CONDA_PREFIX}/bin/vep"

if [[ ! -x "${VEP_BIN}" ]]; then
    echo "ERROR: conda VEP executable is missing or not executable:" >&2
    echo "  ${VEP_BIN}" >&2
    exit 1
fi

hash -r

BASE_VEP_PLUGIN=$(
    find "${CONDA_PREFIX}" \
        -type f \
        -path '*/Bio/EnsEMBL/Variation/Utils/BaseVepPlugin.pm' \
        -print \
        -quit
)

if [[ -z "${BASE_VEP_PLUGIN}" ]]; then
    echo "ERROR: BaseVepPlugin.pm was not found under ${CONDA_PREFIX}" >&2
    exit 1
fi

VEP_MODULE_DIR="${BASE_VEP_PLUGIN%/Bio/EnsEMBL/Variation/Utils/BaseVepPlugin.pm}"
export PERL5LIB="${LOFTEE_DIR}:${VEP_MODULE_DIR}"

echo "Conda prefix:     ${CONDA_PREFIX}"
echo "Explicit VEP:     ${VEP_BIN}"
echo "Default PATH VEP: $(command -v vep 2>/dev/null || echo none)"
echo "Perl executable:  $(command -v perl)"
echo "bcftools:         $(command -v bcftools) ($(bcftools --version | awk 'NR==1'))"
echo "VEP module root:  ${VEP_MODULE_DIR}"
echo "LOFTEE directory: ${LOFTEE_DIR}"
echo "PERL5LIB:         ${PERL5LIB}"

# ============================================================================
# VALIDATION
# ============================================================================

for cmd in perl samtools bcftools bgzip tabix sqlite3 gzip tee awk grep wc; do
    require_command "${cmd}"
done

require_file "${INVCF}"
require_index "${INVCF}"
require_file "${GENE_INTERVALS}"
require_file "${REF}"
require_file "${REF}.fai"
require_file "${LOFTEE_DIR}/LoF.pm"
require_file "${HUMAN_ANCESTOR}"
require_file "${HUMAN_ANCESTOR}.fai"
require_file "${HUMAN_ANCESTOR}.gzi"
require_file "${GERP_BIGWIG}"
require_file "${LOFTEE_SQL}"
require_file "${GNOMAD_FULL}"
require_index "${GNOMAD_FULL}"
require_file "${VEP_CACHE_DIR}/homo_sapiens/${VEP_CACHE_VERSION}_GRCh38/info.txt"

VEP_VERSION=$(
    "${VEP_BIN}" --help 2>&1 |
    awk '$1 == "ensembl-vep" && v == "" {v = $3} END {print v}'
)

if [[ -z "${VEP_VERSION}" || "${VEP_VERSION}" != "${VEP_CACHE_VERSION}"* ]]; then
    echo "ERROR: VEP software version '${VEP_VERSION:-unknown}' does not match cache ${VEP_CACHE_VERSION}" >&2
    exit 1
fi
echo "VEP version:      ${VEP_VERSION}"

# Perl dependency checks for VEP + LOFTEE.
perl -MDBI -e '1'
perl -MDBD::SQLite -e '1'
perl -MBio::DB::BigFile -e '1'
perl -MBio::DB::BigWig -e '1'
perl -MSet::IntervalTree -e '1'
perl -MList::MoreUtils -e '1'
perl -MBio::Perl -e '1'
perl -MBio::EnsEMBL::Variation::Utils::BaseVepPlugin -e '1'

# Compile svm.pl directly as well so a missing List::MoreUtils dependency is
# caught before VEP starts.
perl -c "${LOFTEE_DIR}/svm.pl"
perl -c "${LOFTEE_DIR}/LoF.pm"

SQL_INTEGRITY=$(
    sqlite3 -readonly -batch -noheader "${LOFTEE_SQL}" \
        'PRAGMA integrity_check;'
)
if [[ "${SQL_INTEGRITY}" != "ok" ]]; then
    echo "ERROR: LOFTEE SQLite integrity check failed: ${SQL_INTEGRITY}" >&2
    exit 1
fi

SQL_ROWS=$(
    sqlite3 -readonly -batch -noheader "${LOFTEE_SQL}" \
        'SELECT COUNT(*) FROM phylocsf_summary;'
)
if [[ ! "${SQL_ROWS}" =~ ^[0-9]+$ || "${SQL_ROWS}" -le 0 ]]; then
    echo "ERROR: LOFTEE phylocsf_summary is empty or unreadable" >&2
    exit 1
fi

gzip -t "${HUMAN_ANCESTOR}"

# Input: full validation, and remember the true record count for Step 2.
validate_variant_file "${INVCF}"
N_INPUT="${VALIDATED_COUNT}"
if [[ "${N_INPUT}" -le 0 ]]; then
    echo "ERROR: input VCF contains zero records: ${INVCF}" >&2
    exit 1
fi

# Full gnomAD is very large: check header + index only, do not count records.
validate_variant_file "${GNOMAD_FULL}" nocount

# Confirm genotype-level FT is present. Avoid grep -q here because, under
# set -o pipefail, grep may exit early and make bcftools receive SIGPIPE.
FT_PRESENT=$(
    bcftools view -h "${INVCF}" |
    awk '
        /^##FORMAT=<ID=FT,/ { found=1 }
        END { print found ? 1 : 0 }
    '
)

if [[ "${FT_PRESENT}" -ne 1 ]]; then
    echo "WARNING: input VCF header does not contain FORMAT/FT." >&2
    echo "The file can still be annotated, but genotype-level lowGQ/lowDP flags may be absent." >&2
else
    echo "FORMAT/FT header: present"
fi

# Fail on any REF mismatch against the exact calling reference.
bcftools norm \
    -f "${REF}" \
    -c e \
    -Ou \
    "${INVCF}" \
    >/dev/null

echo "All environment, resource, and input validations passed."

# ============================================================================
# STEP 0: PREPARE PANEL-SPECIFIC GNOMAD AF RESOURCE
# ============================================================================

echo "Step 0: prepare panel-specific gnomAD AF resource"

if [[ ! -s "${GNOMAD_SUBSET}" || \
      ( ! -s "${GNOMAD_SUBSET}.tbi" && ! -s "${GNOMAD_SUBSET}.csi" ) ]]; then

    TMP_GNOMAD="${GNOMAD_SUBSET%.vcf.gz}.tmp.${SLURM_JOB_ID:-$$}.vcf.gz"
    rm -f "${TMP_GNOMAD}" "${TMP_GNOMAD}.tbi" "${TMP_GNOMAD}.csi"

    bcftools view \
        -f PASS \
        -R "${GENE_INTERVALS}" \
        "${GNOMAD_FULL}" \
        -Ou |
    bcftools norm \
        -f "${REF}" \
        -m -any \
        -Oz \
        -o "${TMP_GNOMAD}"

    tabix -f -p vcf "${TMP_GNOMAD}"
    validate_variant_file "${TMP_GNOMAD}"

    N_GNOMAD="${VALIDATED_COUNT}"
    if [[ "${N_GNOMAD}" -le 0 ]]; then
        echo "ERROR: panel-specific gnomAD file contains zero records." >&2
        echo "Check BED coordinates, reference build, and chromosome naming." >&2
        exit 1
    fi

    mv "${TMP_GNOMAD}" "${GNOMAD_SUBSET}"
    mv "${TMP_GNOMAD}.tbi" "${GNOMAD_SUBSET}.tbi"

    echo "Created: ${GNOMAD_SUBSET}"
    echo "Records: ${N_GNOMAD}"
else
    validate_variant_file "${GNOMAD_SUBSET}"
    echo "Reusing: ${GNOMAD_SUBSET}"
fi

# Every target region must have gnomAD records: without them the allele frequency of a variant
# is missing, and oscc_driver_status.py then reports it as RARITY_UNKNOWN and does not use it.
echo "gnomAD AF records per target region:"
while read -r chrom start end gene; do
    n_region=$(bcftools view -H -r "${chrom}:$((start + 1))-${end}" "${GNOMAD_SUBSET}" | wc -l)
    echo "  ${gene}  ${chrom}:$((start + 1))-${end}  ${n_region}"
    if [[ "${n_region}" -le 0 ]]; then
        if [[ " ${FIGURE2_TSG} " == *" ${gene} "* ]]; then
            echo "ERROR: no gnomAD record in ${gene}; the subset ${GNOMAD_SUBSET} does not cover it." >&2
            exit 1
        fi
        echo "WARNING: no gnomAD record in ${gene} (not a Figure 2 tumour suppressor; run continues)." >&2
    fi
done < "${GENE_INTERVALS}"

# ============================================================================
# STEP 1: VEP + LOFTEE
# ============================================================================

echo "Step 1: VEP annotation with LOFTEE"

rm -f \
    "${OUTVCF}" "${OUTVCF}.tbi" "${OUTVCF}.csi" \
    "${VEPSTATS}" "${VEP_WARNINGS}" "${VEP_SKIPPED}" \
    "${HEADER_AUDIT}"

"${VEP_BIN}" \
    --input_file "${INVCF}" \
    --output_file "${OUTVCF}" \
    --stats_file "${VEPSTATS}" \
    --warning_file "${VEP_WARNINGS}" \
    --skipped_variants_file "${VEP_SKIPPED}" \
    --safe \
    --vcf \
    --compress_output bgzip \
    --fork "${SLURM_CPUS_PER_TASK:-4}" \
    --no_progress \
    --cache \
    --offline \
    --dir_cache "${VEP_CACHE_DIR}" \
    --cache_version "${VEP_CACHE_VERSION}" \
    --species homo_sapiens \
    --assembly GRCh38 \
    --fasta "${REF}" \
    --flag_pick_allele \
    --allele_number \
    --symbol \
    --canonical \
    --mane \
    --biotype \
    --transcript_version \
    --hgvs \
    --hgvsg \
    --numbers \
    --variant_class \
    --protein \
    --check_existing \
    --dir_plugins "${LOFTEE_DIR}" \
    --plugin "LoF,loftee_path:${LOFTEE_DIR},human_ancestor_fa:${HUMAN_ANCESTOR},gerp_bigwig:${GERP_BIGWIG},conservation_file:${LOFTEE_SQL}" \
    --custom "${GNOMAD_SUBSET},gnomAD_custom,vcf,exact,0,AF" \
    --force_overwrite

require_file "${OUTVCF}"

# --safe should stop plugin failures. This adds an explicit audit check.
FATAL_PATTERN="Plugin 'LoF' went wrong|Undefined subroutine|Can't locate|compilation aborted|Died at|FATAL"
if [[ -s "${VEP_WARNINGS}" ]] && grep -Eqi "${FATAL_PATTERN}" "${VEP_WARNINGS}"; then
    echo "ERROR: VEP/LOFTEE warning file contains a fatal plugin pattern:" >&2
    grep -Ei "${FATAL_PATTERN}" "${VEP_WARNINGS}" >&2
    exit 1
fi

# ============================================================================
# STEP 2: INDEX AND VALIDATE OUTPUT
# ============================================================================

echo "Step 2: index and validate annotated VCF"

tabix -f -p vcf "${OUTVCF}"
validate_variant_file "${OUTVCF}"
N_OUTPUT="${VALIDATED_COUNT}"

bcftools view -h "${OUTVCF}" > "${HEADER_AUDIT}"

for field in LoF LoF_filter LoF_flags gnomAD_custom_AF; do
    if ! grep -q "${field}" "${HEADER_AUDIT}"; then
        echo "ERROR: ${field} is absent from the VEP CSQ header." >&2
        echo "Inspect: ${HEADER_AUDIT}" >&2
        exit 1
    fi
done

# Record counts were read from the files (not the indexes) during validation.

echo "Input records:  ${N_INPUT}"
echo "Output records: ${N_OUTPUT}"

if [[ "${N_INPUT}" -ne "${N_OUTPUT}" ]]; then
    echo "ERROR: input and VEP output record counts differ." >&2
    echo "Inspect skipped variants: ${VEP_SKIPPED}" >&2
    exit 1
fi

# Skipped-variants file: the first line is VEP's own header, so only count
# lines after it. Reported as information; record counts above are the gate.
N_SKIPPED=0
if [[ -s "${VEP_SKIPPED}" ]]; then
    N_SKIPPED=$(awk '!/^\[VEP skipped/ && NF {n++} END {print n+0}' "${VEP_SKIPPED}")
fi
echo "Skipped variants listed by VEP: ${N_SKIPPED}"
if [[ "${N_SKIPPED}" -gt 0 ]]; then
    echo "WARNING: VEP listed ${N_SKIPPED} skipped variant(s); inspect ${VEP_SKIPPED}" >&2
fi

# Count records carrying a nonempty CSQ. awk reads every line, so there is
# no SIGPIPE risk under set -o pipefail.
N_CSQ=$(
    bcftools query -f '%INFO/CSQ\n' "${OUTVCF}" |
    awk '$0 != "." && $0 != "" {n++} END {print n+0}'
)
echo "Records with CSQ: ${N_CSQ}"

if [[ "${N_CSQ}" -le 0 ]]; then
    echo "ERROR: output VCF contains no nonempty CSQ annotations." >&2
    exit 1
fi
if [[ "${N_CSQ}" -lt "${N_OUTPUT}" ]]; then
    echo "WARNING: $(( N_OUTPUT - N_CSQ )) record(s) have no CSQ annotation." >&2
fi

# Germline coverage of the driver tumour suppressors: a gene without any record would be read
# as "no germline variant" by oscc_driver_status.py.
echo "Records per Figure 2 tumour suppressor (SYMBOL in CSQ):"
CSQ_DUMP="${OUTDIR}/${COHORT}_csq.tmp.${SLURM_JOB_ID:-$$}.txt"
bcftools query -f '%INFO/CSQ\n' "${OUTVCF}" > "${CSQ_DUMP}"
N_GENES_MISSING=0
for gene in ${FIGURE2_TSG}; do
    n_gene=$(awk -v g="|${gene}|" 'index($0, g) {n++} END {print n+0}' "${CSQ_DUMP}")
    echo "  ${gene}  ${n_gene}"
    if [[ "${n_gene}" -le 0 ]]; then N_GENES_MISSING=$(( N_GENES_MISSING + 1 )); fi
done
rm -f "${CSQ_DUMP}"
if [[ "${N_GENES_MISSING}" -gt 0 ]]; then
    echo "ERROR: ${N_GENES_MISSING} Figure 2 tumour suppressor(s) without any germline record." >&2
    exit 1
fi
echo "All 24 Figure 2 tumour suppressors have germline records."
echo "Chromosomes: $(tabix -l "${OUTVCF}" | tr '\n' ' ')"

echo
echo "Run completed: $(date -Is)"
echo "Annotated VCF: ${OUTVCF}"
echo "VEP summary:   ${VEPSTATS}"
echo "VEP warnings:  ${VEP_WARNINGS}"
echo "VEP skipped:   ${VEP_SKIPPED}"
echo "Header audit:  ${HEADER_AUDIT}"
echo "Run log:       ${RUN_LOG}"
echo
echo "LOFTEE annotations are transcript-specific inside INFO/CSQ:"
echo "  LoF=HC       high-confidence predicted loss of function"
echo "  LoF=LC       low-confidence predicted loss of function"
echo "  LoF_filter   reason for LC classification"
echo "  LoF_flags    cautionary flags"
