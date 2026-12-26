#!/bin/bash
# Per-patient APOBEC3A/3B germline deletion status for one cohort, two ways:
#   (1) genotype of the proxy SNP rs12628403 (the definition used in Moody et al. 2021)
#   (2) read depth inside the deleted region relative to the flanks, from the per-sample gVCF
# Quick enough to run interactively:   bash B3_rs12628403.sh NIH_OSCC

COHORT=${1:?usage: bash B3_rs12628403.sh <COHORT>}
WORKDIR=/path/to/OSCC_project/germline_analysis
NORMAL_LIST=${WORKDIR}/${COHORT}/${COHORT}.txt
GVCFDIR=${WORKDIR}/${COHORT}/gvcf_APOBEC
OUTDIR=${WORKDIR}/${COHORT}/joint_vcf_APOBEC
JOINT=${OUTDIR}/${COHORT}_APOBEC.joint.vcf.gz
OUT=${OUTDIR}/${COHORT}_APOBEC3AB_deletion_status.tsv

# ------------------------------------------------------------------------------------
# GRCh38 position of rs12628403 (GRCh37 chr22:39,358,037). In the 343 tumours of the study the genotype
# called here agrees with the read-depth call of the deletion in 342.
SNP_POS=38962032
# Window inside the ~30 kb deletion (between APOBEC3A and APOBEC3B) and the two flanks.
DEL=chr22:38965000-38980000
FLANK1=chr22:38900000-38950000
FLANK2=chr22:39000000-39050000
# -------------------------------------------------------------------------------------

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

if [[ ! -s ${JOINT} || ! -s ${JOINT}.tbi ]]; then echo "ERROR: joint VCF or its index not found: ${JOINT} (run B2 first)"; exit 1; fi
if [[ ! -s ${NORMAL_LIST} ]]; then echo "ERROR: normal list not found: ${NORMAL_LIST}"; exit 1; fi

echo "== joint-VCF records within 200 bp of chr22:${SNP_POS} (the SNP should be one of them):"
bcftools query -r chr22:$((SNP_POS-200))-$((SNP_POS+200)) -f '%CHROM\t%POS\t%REF\t%ALT\tAC=%INFO/AC\tAN=%INFO/AN\n' ${JOINT}

# (1) SNP genotypes. No record at the position = no patient carries an alternate allele there.
declare -A GT
while IFS=$'\t' read -r s gt dp gq; do GT[$s]="$gt\t$dp\t$gq"; done < <(
    bcftools view -r chr22:${SNP_POS} ${JOINT} | bcftools view -v snps -i "POS==${SNP_POS}" | bcftools query -f '[%SAMPLE\t%GT\t%DP\t%GQ\n]')
nrec=$(bcftools view -H -r chr22:${SNP_POS} ${JOINT} | awk -v p=${SNP_POS} '$2==p' | wc -l)
if [[ ${nrec} -gt 1 ]]; then echo "WARNING: ${nrec} records at chr22:${SNP_POS}; check the genotypes by hand"; fi
if [[ ${#GT[@]} -eq 0 ]]; then echo "NOTE: no variant record at chr22:${SNP_POS} in ${JOINT}"; fi

# (2) mean gVCF depth over a region (reference blocks are expanded over their END)
meandp(){ # gvcf region
    local r=${2#*:}; local a=${r%-*}; local b=${r#*-}
    bcftools query -r $2 -f '%POS\t%INFO/END[\t%DP]\n' $1 | awk -v a=$a -v b=$b '
        {s=$1; e=($2=="."?$1:$2); d=($3=="."?0:$3); if(s<a)s=a; if(e>b)e=b; if(e>=s){n+=e-s+1; sum+=d*(e-s+1)}}
        END{printf "%.2f", (n?sum/n:0)}'
}

echo -e "sample\trs12628403_GT\tSNP_DP\tSNP_GQ\tdepth_deletion\tdepth_flanks\tdepth_ratio" > ${OUT}
while read -r s rest || [[ -n $s ]]; do
    s=$(echo "$s" | tr -d '\r'); [[ -z $s ]] && continue
    g=${GVCFDIR}/${s}.g.vcf.gz
    if [[ ! -s $g ]]; then echo -e "$s\tNA\tNA\tNA\tNA\tNA\tNA" >> ${OUT}; continue; fi
    d=$(meandp $g ${DEL}); f1=$(meandp $g ${FLANK1}); f2=$(meandp $g ${FLANK2})
    ratio=$(awk -v d=$d -v a=$f1 -v b=$f2 'BEGIN{f=(a+b)/2; printf "%s", (f>0? sprintf("%.2f", d/f) : "NA")}')
    flank=$(awk -v a=$f1 -v b=$f2 'BEGIN{printf "%.2f", (a+b)/2}')
    echo -e "$s\t${GT[$s]:-0/0(no_record)\tNA\tNA}\t$d\t$flank\t$ratio" >> ${OUT}
done < ${NORMAL_LIST}

echo "== written: ${OUT}"
echo "== SNP genotype counts:";   tail -n +2 ${OUT} | cut -f2 | sort | uniq -c
echo "== depth ratio, rounded to 0.1 (expect groups near 1.0, 0.5 and 0):"
tail -n +2 ${OUT} | awk -F'\t' '$7!="NA"{printf "%.1f\n",$7}' | sort -n | uniq -c
echo "== SNP genotype vs depth ratio:"
tail -n +2 ${OUT} | awk -F'\t' '$7!="NA"{printf "%s\t%.1f\n",$2,$7}' | sort | uniq -c
