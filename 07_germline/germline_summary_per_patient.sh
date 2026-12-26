#!/bin/bash

# Plain bash script: run it directly, no job submission.
#
#   bash germline_summary_per_patient.sh
#
# To keep a log of the run as well as seeing it on screen:
#
#   bash germline_summary_per_patient.sh 2>&1 | tee germline_summary.log

# Do not use set -u because it can conflict with Conda activation hooks.
set -Eeo pipefail

trap 'status=$?; echo "ERROR: exit ${status} at line ${LINENO}: ${BASH_COMMAND}" >&2; exit "${status}"' ERR

###############################################################################
# Configuration
###############################################################################

WORKDIR=/path/to/OSCC_project/germline_analysis

# Outputs, per patient:
#   germline_summary_report.txt  one line per patient, grouped by cohort
#   rs671_genotype_summary.csv   one row per patient
#   brca_carrier_summary.csv     one row per patient
FINAL_REPORT="${WORKDIR}/germline_summary_report.txt"
FINAL_GENOCSV="${WORKDIR}/rs671_genotype_summary.csv"
FINAL_BRCACSV="${WORKDIR}/brca_carrier_summary.csv"

RUN_ID="$(date +%Y%m%d_%H%M%S)_$$"
AUDITDIR="${WORKDIR}/germline_summary_audit_${RUN_ID}"

REPORT="${AUDITDIR}/germline_summary_report.txt"
GENOCSV="${AUDITDIR}/rs671_genotype_summary.csv"
BRCACSV="${AUDITDIR}/brca_carrier_summary.csv"

# Cohort-level rs671 counts.
# Kept in the audit directory only.
COHORTCSV="${AUDITDIR}/rs671_cohort_summary.csv"

# Between-cohort comparison (mutant % for rs671 and BRCA1/2) and figures.
# Published to ${WORKDIR}/summary after every cohort completes.
FINAL_SUMMARYDIR="${WORKDIR}/summary"
FIGDIR="${AUDITDIR}/summary"
COMPARECSV="${FIGDIR}/cohort_comparison_summary.csv"
BRCAFREQCSV="${FIGDIR}/BRCA_unique_carrier_frequency_summary.csv"

mkdir -p "${AUDITDIR}" "${FIGDIR}"

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

RS671_CHR=chr12
RS671_POS=111803962
RS671_REF=G
RS671_ALT=A

COHORTS=("NIH_OSCC" "Mutograph_OSCC" "TCGA_OSCC")

declare -A COHORT_LABEL
COHORT_LABEL["NIH_OSCC"]="NIH (Taiwan)"
COHORT_LABEL["Mutograph_OSCC"]="Mutograph"
COHORT_LABEL["TCGA_OSCC"]="TCGA"

# Short labels and left-to-right cohort order used in the comparison figures.
declare -A COHORT_SHORT
COHORT_SHORT["NIH_OSCC"]="TW"
COHORT_SHORT["Mutograph_OSCC"]="Mutographs"
COHORT_SHORT["TCGA_OSCC"]="TCGA"

FIGURE_ORDER=("NIH_OSCC" "TCGA_OSCC" "Mutograph_OSCC")

# Samples to exclude from every result (comma-separated, exact VCF sample IDs).
# The script stops with an error if a listed ID is not in the cohort VCF.
declare -A COHORT_EXCLUDE
COHORT_EXCLUDE["NIH_OSCC"]="HNC3844"
COHORT_EXCLUDE["Mutograph_OSCC"]=""
COHORT_EXCLUDE["TCGA_OSCC"]=""

###############################################################################
# Helper functions
###############################################################################

require_command() {
    local CMD="$1"

    if ! command -v "${CMD}" >/dev/null 2>&1; then
        echo "ERROR: required command not found: ${CMD}" >&2
        exit 1
    fi
}

require_file() {
    local FILE="$1"

    if [[ ! -s "${FILE}" ]]; then
        echo "ERROR: required file is missing or empty: ${FILE}" >&2
        exit 1
    fi
}

require_index() {
    local FILE="$1"

    if [[ ! -s "${FILE}.tbi" && ! -s "${FILE}.csi" ]]; then
        echo "ERROR: VCF index is missing for: ${FILE}" >&2
        exit 1
    fi
}

validate_vcf() {
    local FILE="$1"
    local N_RECORDS

    require_file "${FILE}"
    require_index "${FILE}"

    if ! bgzip -t "${FILE}"; then
        echo "ERROR: BGZF integrity check failed: ${FILE}" >&2
        exit 1
    fi

    if ! bcftools view -Ou "${FILE}" > /dev/null; then
        echo "ERROR: full VCF parsing failed: ${FILE}" >&2
        exit 1
    fi

    if ! N_RECORDS=$(bcftools index -n "${FILE}"); then
        echo "ERROR: VCF index cannot be read: ${FILE}" >&2
        exit 1
    fi

    echo "Validated: ${FILE} (${N_RECORDS} records)"
}

# Print the included sample IDs, one per line, in VCF order.
list_included_samples() {
    local FILE="$1"
    local EXCLUDE_CSV="$2"

    bcftools query -l "${FILE}" |
    awk -v exclusions="${EXCLUDE_CSV}" '
        BEGIN {
            n_exclusions=split(exclusions, values, ",")
            for (i=1; i<=n_exclusions; i++) {
                if (values[i] != "") {
                    excluded[values[i]]=1
                }
            }
        }
        !($0 in excluded)
    '
}

validate_excluded_samples() {
    local FILE="$1"
    local EXCLUDE_CSV="$2"
    local ALL_SAMPLES
    local SAMPLE
    local EXCLUDE_ARRAY

    [[ -n "${EXCLUDE_CSV}" ]] || return 0

    ALL_SAMPLES=$(bcftools query -l "${FILE}")

    IFS=',' read -r -a EXCLUDE_ARRAY <<< "${EXCLUDE_CSV}"

    for SAMPLE in "${EXCLUDE_ARRAY[@]}"; do
        if ! printf '%s\n' "${ALL_SAMPLES}" |
             awk -v target="${SAMPLE}" '
                 $0==target {found=1}
                 END {exit(found ? 0 : 1)}
             '
        then
            echo "ERROR: exclusion sample not found in ${FILE}: ${SAMPLE}" >&2
            exit 1
        fi
    done
}

validate_csq_header() {
    local FILE="$1"
    local CSQ_PRESENT

    CSQ_PRESENT=$(
        bcftools view -h "${FILE}" |
        awk '
            /^##INFO=<ID=CSQ,/ {found=1}
            END {print found+0}
        '
    )

    if [[ "${CSQ_PRESENT}" -ne 1 ]]; then
        echo "ERROR: VEP INFO/CSQ header is absent from: ${FILE}" >&2
        echo "Do not use an old SnpEff-only VCF for this summary." >&2
        exit 1
    fi
}

validate_clinvar_header() {
    local FILE="$1"
    local FIELD
    local PRESENT

    for FIELD in CLNSIG CLNDN CLNREVSTAT; do
        PRESENT=$(
            bcftools view -h "${FILE}" |
            awk -v field="${FIELD}" '
                $0 ~ "^##INFO=<ID=" field "," {found=1}
                END {print found+0}
            '
        )

        if [[ "${PRESENT}" -ne 1 ]]; then
            echo "ERROR: ClinVar INFO/${FIELD} header is absent from: ${FILE}" >&2
            exit 1
        fi
    done
}

###############################################################################
# Check required software
###############################################################################

for CMD in bcftools bgzip vcftools awk sed column paste cut; do
    require_command "${CMD}"
done

###############################################################################
# Initialize output files
###############################################################################

{
    echo "======================================================================"
    echo " GERMLINE ANALYSIS SUMMARY REPORT (PER PATIENT)"
    echo " ALDH2 (rs671) and BRCA1/BRCA2 pathogenic variant screening"
    echo " Generated: $(date)"
    echo
    echo " Genotype QC:"
    echo "   DP >= 10"
    echo "   GQ >= 20"
    echo "   FORMAT/FT is PASS or unfiltered"
    echo
    echo " Excluded samples:"
    for COHORT in "${COHORTS[@]}"; do
        echo "   ${COHORT}: ${COHORT_EXCLUDE[${COHORT}]:-none}"
    done
    echo
    echo " Column guide:"
    echo "   rs671              GG / GA / AA; not_callable = genotype failed QC"
    echo "                      or is missing; NA = rs671 record absent from VCF"
    echo "   BRCA_carrier       yes = at least one ClinVar P/LP BRCA1/2 variant"
    echo "                      with a non-reference genotype passing QC"
    echo "   BRCA_failing_QC    non-reference P/LP genotypes that failed QC"
    echo "                      (not counted as carrier)"
    echo "======================================================================"
    echo
} > "${REPORT}"

echo \
"cohort,label,sample,rs671_genotype,GT,DP,GQ,FT" \
> "${GENOCSV}"

echo \
"cohort,label,sample,brca_carrier,n_brca_variants,brca_variants,brca_nonref_failing_qc" \
> "${BRCACSV}"

echo \
"cohort,label,n_total,n_callable,n_not_callable,GG,GA,AA,A_allele_freq,HWE_P,n_brca_carriers" \
> "${COHORTCSV}"

echo \
"cohort,label,n_total,n_unique_carriers,carrier_frequency,carrier_samples" \
> "${BRCAFREQCSV}"

###############################################################################
# Process cohorts
###############################################################################

for COHORT in "${COHORTS[@]}"; do

    LABEL="${COHORT_LABEL[${COHORT}]}"
    EXCLUDE="${COHORT_EXCLUDE[${COHORT}]}"

    JVCFDIR="${WORKDIR}/${COHORT}/joint_vcf"
    ANNVCF="${JVCFDIR}/${COHORT}_germline_genes.annotated.vcf.gz"
    BRCAVCF="${JVCFDIR}/${COHORT}_BRCA_deleterious.vcf.gz"

    HWE_PREFIX="${AUDITDIR}/${COHORT}_rs671_hwe"
    HWEFILE="${HWE_PREFIX}.hwe"
    HWELOG="${HWE_PREFIX}.vcftools.log"
    EXCLUDE_FILE="${AUDITDIR}/${COHORT}_excluded_samples.txt"

    SAMPLEFILE="${AUDITDIR}/${COHORT}_included_samples.txt"
    RS671_TSV="${AUDITDIR}/${COHORT}_rs671_per_sample.tsv"
    BRCA_TSV="${AUDITDIR}/${COHORT}_brca_nonref_genotypes.tsv"
    PATIENT_TSV="${AUDITDIR}/${COHORT}_per_patient.tsv"

    SAMPLE_ARGS=()
    REMOVE_ARGS=()

    if [[ -n "${EXCLUDE}" ]]; then
        SAMPLE_ARGS=(-s "^${EXCLUDE}")

        printf '%s\n' "${EXCLUDE}" |
        tr ',' '\n' > "${EXCLUDE_FILE}"

        REMOVE_ARGS=(--remove "${EXCLUDE_FILE}")
    fi

    echo "Processing ${COHORT}"

    validate_vcf "${ANNVCF}"
    validate_vcf "${BRCAVCF}"
    validate_csq_header "${ANNVCF}"
    validate_csq_header "${BRCAVCF}"
    validate_clinvar_header "${BRCAVCF}"

    if ! diff -u \
        <(bcftools query -l "${ANNVCF}") \
        <(bcftools query -l "${BRCAVCF}")
    then
        echo "ERROR: annotated and BRCA VCF sample lists differ for ${COHORT}" >&2
        exit 1
    fi

    validate_excluded_samples "${ANNVCF}" "${EXCLUDE}"

    list_included_samples "${ANNVCF}" "${EXCLUDE}" > "${SAMPLEFILE}"

    N_TOTAL=$(awk 'END {print NR+0}' "${SAMPLEFILE}")

    ###########################################################################
    # BRCA1/BRCA2: one line per non-reference genotype
    #
    # Output columns:
    #   sample, PASS|FAIL, short description, long description (with CLNDN)
    #
    # VEP 111 CSQ fields: 2 = Consequence, 4 = SYMBOL, 23 = PICK.
    # The picked BRCA1/BRCA2 transcript is used; otherwise the first
    # BRCA1/BRCA2 transcript.
    ###########################################################################

    N_BRCA_SITES=$(
        bcftools view -H "${BRCAVCF}" |
        awk 'END {print NR+0}'
    )

    bcftools view \
        "${SAMPLE_ARGS[@]}" \
        -Ou \
        "${BRCAVCF}" |
    bcftools query \
        -f '[%SAMPLE\t%CHROM\t%POS\t%REF\t%ALT\t%GT\t%DP\t%GQ\t%FT\t%INFO/CLNSIG\t%INFO/CLNDN\t%INFO/CSQ\n]' |
    awk -F'\t' -v OFS='\t' '
        {
            gt=$6
            gsub(/\|/, "/", gt)

            if (gt ~ /\./ || gt == "0/0" || gt == "0") {
                next
            }

            gene=""; cons=""; fb_gene=""; fb_cons=""

            n_tx=split($12, tx, ",")
            for (i=1; i<=n_tx; i++) {
                split(tx[i], f, "|")
                if (f[4]=="BRCA1" || f[4]=="BRCA2") {
                    if (f[23]=="1" && gene=="") {
                        gene=f[4]; cons=f[2]
                    }
                    if (fb_gene=="") {
                        fb_gene=f[4]; fb_cons=f[2]
                    }
                }
            }

            if (gene=="") { gene=fb_gene; cons=fb_cons }
            if (gene=="") { gene="NA" }
            if (cons=="") { cons="NA" }

            clnsig=($10=="" ? "NA" : $10)
            clndn=($11=="" ? "NA" : $11)

            qc=(($7+0) >= 10 && ($8+0) >= 20 && ($9=="PASS" || $9==".")) ? "PASS" : "FAIL"

            short_desc=gene " " $2 ":" $3 " " $4 ">" $5 " (" gt ") " cons " " clnsig
            long_desc=short_desc " [" clndn "] DP=" $7 " GQ=" $8 " FT=" $9

            print $1, qc, short_desc, long_desc
        }
    ' > "${BRCA_TSV}"

    ###########################################################################
    # ALDH2 rs671: one line per sample
    #
    # Output columns: sample, genotype label, GT, DP, GQ, FT
    ###########################################################################

    RS671_PRESENT=$(
        bcftools view \
            "${SAMPLE_ARGS[@]}" \
            -H \
            -r "${RS671_CHR}:${RS671_POS}-${RS671_POS}" \
            -i "REF=\"${RS671_REF}\" && ALT=\"${RS671_ALT}\"" \
            "${ANNVCF}" |
        awk 'END {print NR+0}'
    )

    if [[ "${RS671_PRESENT}" -gt 1 ]]; then
        echo "ERROR: more than one rs671 G>A record in ${ANNVCF}" >&2
        exit 1
    fi

    bcftools view \
        "${SAMPLE_ARGS[@]}" \
        -r "${RS671_CHR}:${RS671_POS}-${RS671_POS}" \
        -i "REF=\"${RS671_REF}\" && ALT=\"${RS671_ALT}\"" \
        -Ou \
        "${ANNVCF}" |
    bcftools query -f '[%SAMPLE\t%GT\t%DP\t%GQ\t%FT\n]' |
    awk -F'\t' -v OFS='\t' '
        {
            gt=$2
            gsub(/\|/, "/", gt)

            pass_qc = (gt !~ /\./ && ($3+0) >= 10 && ($4+0) >= 20 && ($5 == "PASS" || $5 == "."))

            label="not_callable"

            if (pass_qc) {
                if (gt == "0/0") {
                    label="GG"
                } else if (gt == "0/1" || gt == "1/0") {
                    label="GA"
                } else if (gt == "1/1") {
                    label="AA"
                }
            }

            print $1, label, gt, $3, $4, $5
        }
    ' > "${RS671_TSV}"

    ###########################################################################
    # Merge into one row per patient
    #
    # Columns:
    #   1 cohort   2 label   3 sample
    #   4 rs671 genotype   5 GT   6 DP   7 GQ   8 FT
    #   9 brca_carrier   10 n_brca_variants
    #   11 brca_variants (short)   12 brca_variants (long)
    #   13 brca_nonref_failing_qc
    ###########################################################################

    awk -F'\t' -v OFS='\t' \
        -v rsfile="${RS671_TSV}" \
        -v brcafile="${BRCA_TSV}" \
        -v cohort="${COHORT}" \
        -v label="${LABEL}" '
        FILENAME==rsfile {
            geno[$1]=$2; gt[$1]=$3; dp[$1]=$4; gq[$1]=$5; ft[$1]=$6
            next
        }
        FILENAME==brcafile {
            if ($2=="PASS") {
                n[$1]++
                short_list[$1]=(short_list[$1]=="" ? "" : short_list[$1] "; ") $3
                long_list[$1]=(long_list[$1]=="" ? "" : long_list[$1] "; ") $4
            } else {
                fail_list[$1]=(fail_list[$1]=="" ? "" : fail_list[$1] "; ") $4
            }
            next
        }
        {
            s=$1
            has_rs=(s in geno)

            print cohort, label, s, \
                (has_rs ? geno[s] : "NA"), \
                (has_rs ? gt[s] : "NA"), \
                (has_rs ? dp[s] : "NA"), \
                (has_rs ? gq[s] : "NA"), \
                (has_rs ? ft[s] : "NA"), \
                (n[s] > 0 ? "yes" : "no"), \
                n[s]+0, \
                (short_list[s]=="" ? "none" : short_list[s]), \
                (long_list[s]=="" ? "none" : long_list[s]), \
                (fail_list[s]=="" ? "none" : fail_list[s])
        }
    ' "${RS671_TSV}" "${BRCA_TSV}" "${SAMPLEFILE}" > "${PATIENT_TSV}"

    N_PATIENT_ROWS=$(awk 'END {print NR+0}' "${PATIENT_TSV}")

    if [[ "${N_PATIENT_ROWS}" -ne "${N_TOTAL}" ]]; then
        echo "ERROR: per-patient table has ${N_PATIENT_ROWS} rows, expected ${N_TOTAL} for ${COHORT}" >&2
        exit 1
    fi

    ###########################################################################
    # Per-patient CSV outputs
    ###########################################################################

    awk -F'\t' '
        function q(s) { gsub(/"/, "\"\"", s); return "\"" s "\"" }
        {
            print $1 "," q($2) "," $3 "," $4 "," $5 "," $6 "," $7 "," $8
        }
    ' "${PATIENT_TSV}" >> "${GENOCSV}"

    awk -F'\t' '
        function q(s) { gsub(/"/, "\"\"", s); return "\"" s "\"" }
        {
            print $1 "," q($2) "," $3 "," $9 "," $10 "," q($12) "," q($13)
        }
    ' "${PATIENT_TSV}" >> "${BRCACSV}"

    ###########################################################################
    # Cohort-level counts (derived from the per-patient table)
    ###########################################################################

    N_GG=$(awk -F'\t' '$4=="GG" {n++} END {print n+0}' "${PATIENT_TSV}")
    N_GA=$(awk -F'\t' '$4=="GA" {n++} END {print n+0}' "${PATIENT_TSV}")
    N_AA=$(awk -F'\t' '$4=="AA" {n++} END {print n+0}' "${PATIENT_TSV}")
    N_BRCA_CARRIERS=$(awk -F'\t' '$9=="yes" {n++} END {print n+0}' "${PATIENT_TSV}")

    if [[ "${RS671_PRESENT}" -gt 0 ]]; then

        N_CALLABLE=$((N_GG + N_GA + N_AA))
        N_NOT_CALLABLE=$((N_TOTAL - N_CALLABLE))

        if [[ "${N_CALLABLE}" -gt 0 ]]; then
            A_ALLELE_FREQ=$(
                awk \
                    -v ga="${N_GA}" \
                    -v aa="${N_AA}" \
                    -v n="${N_CALLABLE}" \
                    'BEGIN {
                        printf "%.4f", (ga + 2*aa)/(2*n)
                    }'
            )
        else
            A_ALLELE_FREQ="NA"
        fi

        # HWE with the same exclusions and genotype QC.
        if ! vcftools \
            --gzvcf "${ANNVCF}" \
            "${REMOVE_ARGS[@]}" \
            --chr "${RS671_CHR}" \
            --from-bp "${RS671_POS}" \
            --to-bp "${RS671_POS}" \
            --remove-filtered-geno-all \
            --minDP 10 \
            --minGQ 20 \
            --hardy \
            --out "${HWE_PREFIX}" \
            > "${HWELOG}" 2>&1
        then
            echo "ERROR: VCFtools HWE calculation failed for ${COHORT}" >&2
            cat "${HWELOG}" >&2
            exit 1
        fi

        if [[ -s "${HWEFILE}" ]]; then
            HWE_P=$(
                awk \
                    -v chr="${RS671_CHR}" \
                    -v pos="${RS671_POS}" \
                    'NR>1 && $1==chr && $2==pos {print $6}' \
                    "${HWEFILE}"
            )
        else
            HWE_P=""
        fi

        HWE_P=${HWE_P:-NA}
    else
        N_CALLABLE="NA"
        N_NOT_CALLABLE="NA"
        N_GG="NA"
        N_GA="NA"
        N_AA="NA"
        A_ALLELE_FREQ="NA"
        HWE_P="NA"
    fi

    printf \
'%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n' \
        "${COHORT}" \
        "${LABEL}" \
        "${N_TOTAL}" \
        "${N_CALLABLE}" \
        "${N_NOT_CALLABLE}" \
        "${N_GG}" \
        "${N_GA}" \
        "${N_AA}" \
        "${A_ALLELE_FREQ}" \
        "${HWE_P}" \
        "${N_BRCA_CARRIERS}" \
        >> "${COHORTCSV}"

    BRCA_CARRIER_SAMPLES=$(
        awk -F'\t' '$9=="yes" {print $3}' "${PATIENT_TSV}" |
        paste -sd ';' -
    )

    BRCA_CARRIER_FREQ=$(
        awk \
            -v k="${N_BRCA_CARRIERS}" \
            -v n="${N_TOTAL}" \
            'BEGIN {
                if (n > 0) { printf "%.6f", k/n } else { printf "NA" }
            }'
    )

    printf \
'%s,%s,%s,%s,%s,%s\n' \
        "${COHORT}" \
        "${COHORT_SHORT[${COHORT}]}" \
        "${N_TOTAL}" \
        "${N_BRCA_CARRIERS}" \
        "${BRCA_CARRIER_FREQ}" \
        "${BRCA_CARRIER_SAMPLES}" \
        >> "${BRCAFREQCSV}"

    ###########################################################################
    # Report section: one line per patient
    ###########################################################################

    {
        echo "----------------------------------------------------------------------"
        echo " COHORT: ${LABEL} (${COHORT})"

        if [[ -n "${EXCLUDE}" ]]; then
            echo " Excluded samples: ${EXCLUDE}"
        fi

        echo "----------------------------------------------------------------------"
        echo "Total included patients: ${N_TOTAL}"
        echo "ClinVar P/LP BRCA1/2 variant records in VCF: ${N_BRCA_SITES}"

        if [[ "${RS671_PRESENT}" -eq 0 ]]; then
            echo "rs671 G>A record is absent from this variants-only VCF, so GG"
            echo "cannot be distinguished from uncallable; rs671 is NA for every patient."
        fi

        echo

        {
            printf 'Sample\trs671\trs671_GT/DP/GQ\tBRCA_carrier\tBRCA_variants_passing_QC\tBRCA_failing_QC\n'
            awk -F'\t' -v OFS='\t' '
                {
                    detail=($5=="NA" ? "NA" : $5 " DP=" $6 " GQ=" $7)
                    print $3, $4, detail, $9, $11, $13
                }
            ' "${PATIENT_TSV}"
        } |
        column -t -s$'\t' |
        sed 's/^/  /'

        echo
        echo "  Cohort totals:"
        echo "    rs671: GG=${N_GG}; GA=${N_GA}; AA=${N_AA}; not callable=${N_NOT_CALLABLE}; A allele frequency=${A_ALLELE_FREQ}; HWE P=${HWE_P}"
        echo "    BRCA1/2 P/LP carriers passing QC: ${N_BRCA_CARRIERS} of ${N_TOTAL}"
        echo
    } >> "${REPORT}"

done

###############################################################################
# Combined cohort table
###############################################################################

{
    echo "======================================================================"
    echo " COHORT-LEVEL SUMMARY TABLE"
    echo "======================================================================"
    echo
    column -t -s',' "${COHORTCSV}"
    echo
} >> "${REPORT}"

###############################################################################
# Between-cohort comparison: mutant % for rs671 and BRCA1/2
#
#   rs671_A_allele_pct  = 100 * (GA + 2*AA) / (2 * callable patients)
#   rs671_carrier_pct   = 100 * (GA + AA) / callable patients
#   brca_carrier_pct    = 100 * P/LP carriers passing QC / included patients
#
# rs671 values are NA (not 0) when the rs671 record is absent from the VCF.
###############################################################################

echo \
"cohort,label,n_total,rs671_n_callable,rs671_GG,rs671_GA,rs671_AA,rs671_A_allele_pct,rs671_carrier_pct,brca_n_carriers,brca_carrier_pct,brca_carrier_samples" \
> "${COMPARECSV}"

for COHORT in "${FIGURE_ORDER[@]}"; do
    awk -F',' -v OFS=',' \
        -v cohort="${COHORT}" \
        -v short="${COHORT_SHORT[${COHORT}]}" '
        FNR==1 { next }
        FILENAME==ARGV[1] {
            if ($1==cohort) { samples=$6 }
            next
        }
        $1==cohort {
            n_total=$3; n_call=$4; gg=$6; ga=$7; aa=$8; n_brca=$11

            if (n_call=="NA" || n_call+0==0) {
                a_pct="NA"; carrier_pct="NA"
            } else {
                a_pct=sprintf("%.2f", 100*(ga + 2*aa)/(2*n_call))
                carrier_pct=sprintf("%.2f", 100*(ga + aa)/n_call)
            }

            brca_pct=(n_total+0 > 0 ? sprintf("%.2f", 100*n_brca/n_total) : "NA")

            print cohort, short, n_total, n_call, gg, ga, aa, a_pct, carrier_pct, n_brca, brca_pct, samples
        }
    ' "${BRCAFREQCSV}" "${COHORTCSV}" >> "${COMPARECSV}"
done

N_COMPARE_ROWS=$(awk 'END {print NR-1}' "${COMPARECSV}")

if [[ "${N_COMPARE_ROWS}" -ne "${#COHORTS[@]}" ]]; then
    echo "ERROR: comparison table has ${N_COMPARE_ROWS} cohorts, expected ${#COHORTS[@]}" >&2
    echo "Check that FIGURE_ORDER lists every cohort in COHORTS." >&2
    exit 1
fi

{
    echo "======================================================================"
    echo " BETWEEN-COHORT COMPARISON (mutant %)"
    echo "======================================================================"
    echo
    echo " rs671_A_allele_pct = A alleles / all alleles in callable patients"
    echo " rs671_carrier_pct  = patients with GA or AA / callable patients"
    echo " brca_carrier_pct   = P/LP BRCA1/2 carriers passing QC / included patients"
    echo " NA = rs671 record absent from the cohort VCF (not the same as 0%)"
    echo
    cut -d',' -f2-11 "${COMPARECSV}" | column -t -s','
    echo
} >> "${REPORT}"

###############################################################################
# Comparison figures (matplotlib)
#
# A missing python3/matplotlib does not fail the run: the tables above are
# still published and a warning is written to the report.
###############################################################################

FIGURES_OK=0

if command -v python3 >/dev/null 2>&1 &&
   python3 -c 'import matplotlib' >/dev/null 2>&1
then
    if python3 - "${COMPARECSV}" "${FIGDIR}" <<'PYTHON_FIGURES'
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

compare_csv, outdir = sys.argv[1], sys.argv[2]

with open(compare_csv, newline="") as handle:
    rows = list(csv.DictReader(handle))

COHORT_COLORS = {
    "NIH_OSCC": "#2B7CD9",
    "TCGA_OSCC": "#2E9E6B",
    "Mutograph_OSCC": "#AD600B",
}
GENOTYPES = [
    ("rs671_GG", "GG (reference)", "#4C72B0"),
    ("rs671_GA", "GA (heterozygous)", "#DD8452"),
    ("rs671_AA", "AA (alternate)", "#C44E52"),
]


def num(value):
    return None if value in ("NA", "") else float(value)


labels = [row["label"] for row in rows]
colors = [COHORT_COLORS.get(row["cohort"], "#777777") for row in rows]
xpos = list(range(len(rows)))


def finish(fig, ax, name):
    ax.set_xticks(xpos)
    ax.set_xticklabels(labels)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(outdir, name + "." + ext), dpi=300,
                    bbox_inches="tight")
    plt.close(fig)


def percent_bars(values, texts, ylabel, title, name):
    """One bar per cohort, y axis in percent; None is drawn as 'NA'."""
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    known = [v for v in values if v is not None]
    top = max(max(known) if known else 0.0, 1.0) * 1.35
    pad = top * 0.02
    for x, value, text, color in zip(xpos, values, texts, colors):
        if value is None:
            ax.text(x, pad, "NA", ha="center", va="bottom", color="#555555")
            continue
        ax.bar(x, value, width=0.8, color=color)
        ax.text(x, value + pad, text, ha="center", va="bottom")
    ax.set_ylim(0, top)
    ax.set_xlim(-0.6, len(rows) - 0.4)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    finish(fig, ax, name)


# rs671 A-allele frequency (% of alleles in callable patients)
a_pct = [num(row["rs671_A_allele_pct"]) for row in rows]
a_text = []
for row, value in zip(rows, a_pct):
    if value is None:
        a_text.append("NA")
    else:
        n_call = int(num(row["rs671_n_callable"]))
        n_alt = int(num(row["rs671_GA"]) + 2 * num(row["rs671_AA"]))
        a_text.append("%d/%d\n(%.1f%%)" % (n_alt, 2 * n_call, value))
percent_bars(a_pct, a_text, "rs671 A-allele frequency (%)", "ALDH2 rs671",
             "figure_rs671_allele_frequency")

# rs671 carriers (% of callable patients with GA or AA)
carrier_pct = [num(row["rs671_carrier_pct"]) for row in rows]
carrier_text = []
for row, value in zip(rows, carrier_pct):
    if value is None:
        carrier_text.append("NA")
    else:
        n_call = int(num(row["rs671_n_callable"]))
        n_mut = int(num(row["rs671_GA"]) + num(row["rs671_AA"]))
        carrier_text.append("%d/%d\n(%.1f%%)" % (n_mut, n_call, value))
percent_bars(carrier_pct, carrier_text,
             "Patients carrying rs671 A allele, GA or AA (%)",
             "ALDH2 rs671 carriers", "figure_rs671_carrier_frequency")

# BRCA1/2 P/LP carriers (% of included patients)
brca_pct = [num(row["brca_carrier_pct"]) for row in rows]
brca_text = []
for row, value in zip(rows, brca_pct):
    if value is None:
        brca_text.append("NA")
    else:
        brca_text.append("%d/%d\n(%.1f%%)" % (int(num(row["brca_n_carriers"])),
                                               int(num(row["n_total"])), value))
percent_bars(brca_pct, brca_text, "Unique pathogenic carrier frequency (%)",
             "BRCA1/BRCA2 germline carriers", "figure_BRCA_carrier_frequency")

# rs671 genotype distribution (stacked patient counts, % written in segments)
fig, ax = plt.subplots(figsize=(6.4, 4.8))
totals = []
for row in rows:
    counts = [num(row[key]) for key, _, _ in GENOTYPES]
    totals.append(None if None in counts else sum(counts))
known_totals = [t for t in totals if t is not None]
top = max(max(known_totals) if known_totals else 0.0, 1.0) * 1.12
bottoms = [0.0] * len(rows)
for key, legend_label, color in GENOTYPES:
    heights = [num(row[key]) if total is not None else 0.0
               for row, total in zip(rows, totals)]
    ax.bar(xpos, heights, width=0.8, bottom=bottoms, color=color,
           label=legend_label)
    for x, height, bottom, total in zip(xpos, heights, bottoms, totals):
        if total and height / top >= 0.06:
            ax.text(x, bottom + height / 2.0,
                    "%d (%.1f%%)" % (height, 100.0 * height / total),
                    ha="center", va="center", color="white")
    bottoms = [b + h for b, h in zip(bottoms, heights)]
for x, total in zip(xpos, totals):
    if total is None:
        ax.text(x, top * 0.02, "NA", ha="center", va="bottom", color="#555555")
    else:
        ax.text(x, total + top * 0.015, "n=%d" % total, ha="center",
                va="bottom")
ax.set_ylim(0, top)
ax.set_xlim(-0.6, len(rows) - 0.4)
ax.set_ylabel("Number of patients (callable genotypes)")
ax.set_title("ALDH2 rs671 genotype distribution")
ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
finish(fig, ax, "figure_rs671_genotype_distribution")
PYTHON_FIGURES
    then
        FIGURES_OK=1
    else
        echo "WARNING: figure generation failed; tables are still published." >&2
    fi
else
    echo "WARNING: python3 with matplotlib not found in this environment; figures were not generated." >&2
fi

{
    if [[ "${FIGURES_OK}" -eq 1 ]]; then
        echo "Comparison figures: ${FINAL_SUMMARYDIR}/figure_*.pdf and .png"
    else
        echo "WARNING: comparison figures were NOT generated (python3/matplotlib"
        echo "missing or the plotting step failed). See the warnings printed during the run."
    fi
    echo "Comparison table:   ${FINAL_SUMMARYDIR}/cohort_comparison_summary.csv"
    echo
    echo "Audit directory: ${AUDITDIR}"
} >> "${REPORT}"

###############################################################################
# Publish outputs only after every cohort completes successfully
###############################################################################

cp "${REPORT}" "${FINAL_REPORT}"
cp "${GENOCSV}" "${FINAL_GENOCSV}"
cp "${BRCACSV}" "${FINAL_BRCACSV}"

mkdir -p "${FINAL_SUMMARYDIR}"
cp "${FIGDIR}"/* "${FINAL_SUMMARYDIR}/"

echo
echo "Summary completed successfully."
echo "Report (per patient):            ${FINAL_REPORT}"
echo "rs671 per-patient CSV:           ${FINAL_GENOCSV}"
echo "BRCA per-patient CSV:            ${FINAL_BRCACSV}"
echo "Cohort comparison and figures:   ${FINAL_SUMMARYDIR}"
echo "Audit directory:                 ${AUDITDIR}"
echo

cat "${FINAL_REPORT}"
