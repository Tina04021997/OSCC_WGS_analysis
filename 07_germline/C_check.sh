#!/bin/bash
# After the C jobs: one summary per cohort (run on the login node from germline_analysis).
#   bash C_check.sh
cd "$(dirname "$0")"
source ./C_common.sh
status=0
for c in ${@:-NIH_OSCC TCGA_OSCC Mutograph_OSCC}; do
    echo "== ${c}"
    n=$(awk 'END {print NR}' ${c}/${c}.txt)
    done_n=$(ls ${c}/gvcf_addgenes/*.g.vcf.gz.done 2>/dev/null | wc -l)
    echo "gVCFs of the added genes: ${done_n} of ${n}"
    out=${c}/vep_complete/${c}_germline_genes.VEP.LOFTEE.vcf.gz
    log=$(ls -t ${c}/vep_complete/${c}_VEP.LOFTEE.run.*.log 2>/dev/null | head -1)
    if [[ -s ${out} && -n ${log} ]] && grep -q "All 24 Figure 2 tumour suppressors have germline records" ${log}; then
        echo "COMPLETE: ${out}"
        grep "^Input records\|^Output records\|^Chromosomes" ${log}
        sed -n '/^Records per Figure 2 tumour suppressor/,/^All 24/p' ${log} | grep "^  " | tr '\n' ';'; echo
    else
        status=1
        echo "NOT COMPLETE. Last lines of the logs:"
        for f in $(ls -t logs.e/addgenes_joint_*.e logs.e/vep_complete_*.e 2>/dev/null | head -4); do
            if grep -q "${c}" ${f%.e} logs.o/$(basename ${f%.e}).o 2>/dev/null; then echo "--- ${f}"; tail -5 ${f}; fi
        done
        failed=$(grep -L "^DONE" logs.o/addgenes_HC_*.o 2>/dev/null | head -5)
        if [[ -n ${failed} ]]; then echo "HaplotypeCaller logs without DONE (first 5): ${failed}"; fi
    fi
done
exit ${status}
