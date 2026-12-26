#!/usr/bin/env bash
#
# Annotate an ALREADY-COMPLETED joint germline VCF with VEP 111 + LOFTEE.
#
# This script does NOT rerun GenomicsDBImport, GenotypeGVCFs, or GATK filtering.
# By default it uses the output of the joint-genotyping pipeline:
#   <COHORT>_germline_genes.final.PASS.vcf.gz
#
# Before sbatch:
#   mkdir -p logs.o logs.e
#
# Examples:
#   sbatch A3_vep_annotation.sh NIH_OSCC
#   sbatch A3_vep_annotation.sh TCGA_OSCC
#   sbatch A3_vep_annotation.sh Mutograph_OSCC
#
# Optional second argument: explicit input VCF path.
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
#SBATCH --job-name=vep_loftee
#SBATCH --output=./logs.o/vep_loftee_%j.o
#SBATCH --error=./logs.e/vep_loftee_%j.e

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
GENE_INTERVALS="${WORKDIR}/new_targets_hg38.bed"
CONDA_ENV=vep_loftee

DEFAULT_INVCF="${WORKDIR}/${COHORT}/joint_vcf/${COHORT}_germline_genes.final.PASS.vcf.gz"
INVCF="${2:-${DEFAULT_INVCF}}"

OUTDIR="${WORKDIR}/${COHORT}/vep"
OUTVCF="${OUTDIR}/${COHORT}_germline_genes.VEP.LOFTEE.vcf.gz"
VEPSTATS="${OUTDIR}/${COHORT}_germline_genes.VEP.LOFTEE_summary.html"
VEP_WARNINGS="${OUTDIR}/${COHORT}_germline_genes.VEP.LOFTEE.warnings.txt"
VEP_SKIPPED="${OUTDIR}/${COHORT}_germline_genes.VEP.LOFTEE.skipped.txt"
RUN_LOG="${OUTDIR}/${COHORT}_VEP.LOFTEE.run.${SLURM_JOB_ID:-$$}.log"
HEADER_AUDIT="${OUTDIR}/${COHORT}_VEP.LOFTEE.header.txt"

# Same reference used in the joint-genotyping pipeline.
REF=/path/to/pipeline_resources/GRCh38_ref/GRCh38.d1.vd1.fa

VEP_CACHE_DIR=/path/to/user_project_space/ensembl-vep
VEP_CACHE_VERSION=111

LOFTEE_DIR=/path/to/software/loftee_GRCh38_v1.0.4
LOFTEE_DATA="${LOFTEE_DIR}/data"
HUMAN_ANCESTOR="${LOFTEE_DATA}/human_ancestor.fa.gz"
GERP_BIGWIG="${LOFTEE_DATA}/gerp_conservation_scores.homo_sapiens.GRCh38.bw"
LOFTEE_SQL="${LOFTEE_DATA}/loftee.sql"

GNOMAD_FULL=/path/to/pipeline_resources/Databases/GRCh38/af-only-gnomad.hg38_no_alt.vcf.gz
GNOMAD_SUBSET="${WORKDIR}/gnomad_subset/af-only-gnomad.hg38_no_alt.genepanel.normalized.vcf.gz"

mkdir -p "${OUTDIR}" "${WORKDIR}/gnomad_subset"

# Additional persistent cohort-specific log, in addition to Slurm stdout/stderr.
exec > >(tee -a "${RUN_LOG}") 2> >(tee -a "${RUN_LOG}" >&2)

trap 'status=$?; echo "ERROR: exit ${status} at line ${LINENO}: ${BASH_COMMAND}" >&2; exit "${status}"' ERR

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

# Portable VCF/BCF validation for older bcftools versions.
# "quickcheck" is a samtools subcommand, not a bcftools subcommand.
validate_variant_file() {
    local file="$1"
    local n_records

    # Confirm that bcftools can parse the header and the index.
    if ! bcftools view -h "${file}" >/dev/null; then
        echo "ERROR: bcftools cannot parse the header of ${file}" >&2
        exit 1
    fi

    if ! n_records=$(bcftools index -n "${file}" 2>/dev/null); then
        echo "ERROR: bcftools cannot read the index for ${file}" >&2
        exit 1
    fi

    if [[ ! "${n_records}" =~ ^[0-9]+$ ]]; then
        echo "ERROR: invalid indexed record count for ${file}: ${n_records}" >&2
        exit 1
    fi

    echo "Validated variant file: ${file} (${n_records} records)"
}

require_command() {
    local cmd="$1"
    if ! command -v "${cmd}" >/dev/null 2>&1; then
        echo "ERROR: command not found: ${cmd}" >&2
        exit 1
    fi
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
conda activate "${CONDA_ENV}"

# Do not rely on PATH for VEP. The cluster shell exposes a lab-wide VEP before
# the conda executable, so use the active environment's VEP by absolute path.
VEP_BIN="${CONDA_PREFIX}/bin/vep"

if [[ ! -x "${VEP_BIN}" ]]; then
    echo "ERROR: conda VEP executable is missing or not executable:" >&2
    echo "  ${VEP_BIN}" >&2
    exit 1
fi

# Clear Bash's cached command locations. This is informational only because all
# VEP calls below use ${VEP_BIN} explicitly.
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

echo "Conda prefix:       ${CONDA_PREFIX}"
echo "Explicit VEP:       ${VEP_BIN}"
echo "Default PATH VEP:   $(command -v vep 2>/dev/null || echo none)"
echo "Perl executable:   $(command -v perl)"
echo "VEP module root: ${VEP_MODULE_DIR}"
echo "LOFTEE directory:${LOFTEE_DIR}"
echo "PERL5LIB:        ${PERL5LIB}"

# ============================================================================
# VALIDATION
# ============================================================================

for cmd in perl samtools bcftools bgzip tabix sqlite3 gzip tee awk grep; do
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
    awk '$1 == "ensembl-vep" {print $3; exit}'
)

if [[ -z "${VEP_VERSION}" || "${VEP_VERSION}" != "${VEP_CACHE_VERSION}"* ]]; then
    echo "ERROR: VEP software version '${VEP_VERSION:-unknown}' does not match cache ${VEP_CACHE_VERSION}" >&2
    exit 1
fi

# Perl dependency checks for VEP + LOFTEE.
perl -MDBI -e '1'
perl -MDBD::SQLite -e '1'
perl -MBio::DB::BigFile -e '1'
perl -MBio::DB::BigWig -e '1'
perl -MSet::IntervalTree -e '1'
perl -MList::MoreUtils -e '1'
perl -MBio::Perl -e '1'
perl -MBio::EnsEMBL::Variation::Utils::BaseVepPlugin -e '1'

# LoF.pm alone may compile before every helper file is loaded. Compile svm.pl
# directly as well so a missing List::MoreUtils dependency is caught before VEP.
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
validate_variant_file "${INVCF}"
validate_variant_file "${GNOMAD_FULL}"

# Confirm genotype-level FT is present. Avoid grep -q here because, under
# set -o pipefail, grep may exit early and make bcftools receive SIGPIPE,
# producing a false "FT missing" warning.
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

    N_GNOMAD=$(bcftools index -n "${TMP_GNOMAD}")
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
if [[ -s "${VEP_WARNINGS}" ]] && \
   grep -Eqi \
       "Plugin 'LoF' went wrong|Undefined subroutine|Can't locate|compilation aborted|Died at|FATAL" \
       "${VEP_WARNINGS}"; then
    echo "ERROR: VEP/LOFTEE warning file contains a fatal plugin pattern:" >&2
    grep -Ei \
        "Plugin 'LoF' went wrong|Undefined subroutine|Can't locate|compilation aborted|Died at|FATAL" \
        "${VEP_WARNINGS}" >&2
    exit 1
fi

# ============================================================================
# STEP 2: INDEX AND VALIDATE OUTPUT
# ============================================================================

echo "Step 2: index and validate annotated VCF"

tabix -f -p vcf "${OUTVCF}"
validate_variant_file "${OUTVCF}"

bcftools view -h "${OUTVCF}" > "${HEADER_AUDIT}"

for field in LoF LoF_filter LoF_flags; do
    if ! grep -q "${field}" "${HEADER_AUDIT}"; then
        echo "ERROR: ${field} is absent from the VEP CSQ header." >&2
        echo "Inspect: ${HEADER_AUDIT}" >&2
        exit 1
    fi
done

if ! grep -q "gnomAD_custom_AF" "${HEADER_AUDIT}"; then
    echo "ERROR: gnomAD_custom_AF is absent from the VEP CSQ header." >&2
    echo "Inspect: ${HEADER_AUDIT}" >&2
    exit 1
fi

N_INPUT=$(bcftools index -n "${INVCF}")
N_OUTPUT=$(bcftools index -n "${OUTVCF}")

echo "Input records:  ${N_INPUT}"
echo "Output records: ${N_OUTPUT}"

if [[ "${N_INPUT}" -ne "${N_OUTPUT}" ]]; then
    echo "WARNING: input and VEP output record counts differ." >&2
fi

# Read all records, avoiding SIGPIPE failures under set -o pipefail.
if ! bcftools query -f '%INFO/CSQ\n' "${OUTVCF}" |
     awk '$0 != "." && $0 != "" {found=1} END {exit(found ? 0 : 1)}'; then
    echo "ERROR: output VCF contains no nonempty CSQ annotations." >&2
    exit 1
fi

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