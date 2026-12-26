#!/bin/bash
# Per-patient genotype of the APOBEC3 germline SNP rs1014971 (chr22:38,936,618, GRCh38) for one cohort.
# Reads the joint VCF made by B2 (region chr22:38,900,000-39,050,000 already contains this SNP),
# so B1 and B2 do NOT need to be rerun.
# Run interactively after B3:   bash B4_rs1014971.sh NIH_OSCC

COHORT=${1:?usage: bash B4_rs1014971.sh <COHORT>}
WORKDIR=/path/to/OSCC_project/germline_analysis
NORMAL_LIST=${WORKDIR}/${COHORT}/${COHORT}.txt
OUTDIR=${WORKDIR}/${COHORT}/joint_vcf_APOBEC
JOINT=${OUTDIR}/${COHORT}_APOBEC.joint.vcf.gz
DELTSV=${OUTDIR}/${COHORT}_APOBEC3AB_deletion_status.tsv      # from B3; optional
OUT=${OUTDIR}/${COHORT}_rs1014971_genotypes.tsv
HWEPREFIX=${OUTDIR}/${COHORT}_rs1014971_hwe

SNP_ID=rs1014971
SNP_POS=38936618

source /path/to/anaconda3/etc/profile.d/conda.sh
conda activate evc_main

if [[ ! -s ${JOINT} || ! -s ${JOINT}.tbi ]]; then echo "ERROR: joint VCF or its index not found: ${JOINT} (run B2 first)"; exit 1; fi
if [[ ! -s ${NORMAL_LIST} ]]; then echo "ERROR: normal list not found: ${NORMAL_LIST}"; exit 1; fi

echo "================ ${COHORT}"
echo "== joint-VCF record(s) at chr22:${SNP_POS} (compare REF/ALT with dbSNP ${SNP_ID}):"
bcftools view -H -r chr22:${SNP_POS} ${JOINT} | awk -v p=${SNP_POS} '$2==p' | cut -f1,2,4,5,6,8 | cut -c1-200
nrec=$(bcftools view -H -r chr22:${SNP_POS} ${JOINT} | awk -v p=${SNP_POS} '$2==p' | wc -l)
if [[ ${nrec} -eq 0 ]]; then echo "NOTE: no variant record at chr22:${SNP_POS}; every patient will be reported as 0/0(no_record)"; fi
if [[ ${nrec} -gt 1 ]]; then echo "WARNING: ${nrec} records at chr22:${SNP_POS}; check the genotypes by hand"; fi

# per-sample genotype at the SNP (SNP records only)
TMP=$(mktemp)
bcftools view -r chr22:${SNP_POS} ${JOINT} | bcftools view -v snps -i "POS==${SNP_POS}" \
    | bcftools query -f '[%SAMPLE\t%REF\t%ALT\t%GT\t%DP\t%GQ\t%AD\n]' > ${TMP}

# one row per patient in the normal list, with the deletion call from B3 alongside
[[ -s ${DELTSV} ]] || { echo "NOTE: ${DELTSV} not found; deletion columns will be NA"; DELTSV=/dev/null; }
awk -F'\t' -v OFS='\t' -v id=${SNP_ID} '
    FILENAME==ARGV[1] {gt=$4; gsub(/\|/,"/",gt); if(gt=="1/0")gt="0/1";
                       n=(gt ~ /\./ ? "NA" : gsub(/1/,"1",gt));
                       g[$1]=$2 OFS $3 OFS gt OFS n OFS $5 OFS $6 OFS $7; next}
    FILENAME==ARGV[2] {if(FNR>1){dgt=$2; gsub(/\|/,"/",dgt); c=($7=="NA"?"NA":($7<0.25?0:($7<0.75?1:2))); d[$1]=dgt OFS $7 OFS c} next}
    FNR==1 && !hdr   {print "sample","REF","ALT",id"_GT","alt_alleles","SNP_DP","SNP_GQ","SNP_AD","rs12628403_GT","deletion_depth_ratio","A3AB_copies_by_depth"; hdr=1}
    {split($0,a,/[ \t]+/); s=a[1]; gsub(/\r/,"",s); if(s=="") next;
     print s, (s in g ? g[s] : "NA" OFS "NA" OFS "0/0(no_record)" OFS 0 OFS "NA" OFS "NA" OFS "NA"), (s in d ? d[s] : "NA" OFS "NA" OFS "NA")}
' ${TMP} ${DELTSV} ${NORMAL_LIST} > ${OUT}
rm -f ${TMP}

echo "== written: ${OUT}  ($(($(wc -l < ${OUT})-1)) patients)"
echo "== ${SNP_ID} genotype counts (0 = REF allele, 1 = ALT allele):"
tail -n +2 ${OUT} | cut -f4 | sort | uniq -c
echo "== ALT allele frequency:"
tail -n +2 ${OUT} | awk -F'\t' '$5!="NA"{a+=$5; n+=2} END{if(n) printf "%d / %d = %.3f\n", a, n, a/n}'
echo "== low-confidence genotypes (DP<10 or GQ<20), if any:"
tail -n +2 ${OUT} | awk -F'\t' '$6!="NA" && ($6<10 || $7<20)' | cut -f1,4,6,7,8
echo "== ${SNP_ID} genotype vs APOBEC3A/3B intact copies by depth (2 = no deletion, 0 = both deleted):"
tail -n +2 ${OUT} | awk -F'\t' '{print $4"\tcopies="$11}' | sort | uniq -c

# Hardy-Weinberg
vcftools --gzvcf ${JOINT} --chr chr22 --from-bp ${SNP_POS} --to-bp ${SNP_POS} \
    --remove-indels --minDP 10 --minGQ 20 --hardy --out ${HWEPREFIX} > /dev/null 2>&1    # vcftools writes its own ${HWEPREFIX}.log
echo "== Hardy-Weinberg (${HWEPREFIX}.hwe):"
if [[ -s ${HWEPREFIX}.hwe ]]; then cat ${HWEPREFIX}.hwe; else echo "vcftools did not write the .hwe file; see ${HWEPREFIX}.log (the genotype table above is unaffected)"; fi

conda deactivate
