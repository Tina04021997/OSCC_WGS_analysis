#!/bin/bash
# The same work as C_submit_all.sh, but run directly inside an interactive session on a compute
# node instead of being submitted with sbatch. Run from the germline_analysis folder:
#
#   bash C_run_interactive.sh                      # the three cohorts
#   bash C_run_interactive.sh Mutograph_OSCC       # one cohort (or several names)
#
# Settings (environment variables):
#   PARALLEL   HaplotypeCaller runs at the same time [half of the CPUs of the session]
#              each run uses 2 threads and a few GB of memory
# Needs about 40 GB of memory for the joint-genotyping step.
# The run can be repeated after an interruption: samples already called are skipped.
# Use tmux or screen, so that a dropped connection does not stop it.
set -eo pipefail
cd "$(dirname "$0")"
source ./C_common.sh
COHORTS=${@:-NIH_OSCC TCGA_OSCC Mutograph_OSCC}

if [[ -z ${SLURM_JOB_ID:-} && ${ALLOW_LOGIN_NODE:-0} != 1 ]]; then
    echo "ERROR: this is not a Slurm session (login node?). Start an interactive session first."; exit 1
fi
CPUS=${SLURM_CPUS_PER_TASK:-${SLURM_CPUS_ON_NODE:-2}}
PARALLEL=${PARALLEL:-$(( CPUS / 2 > 0 ? CPUS / 2 : 1 ))}
echo "CPUs in this session: ${CPUS}; HaplotypeCaller runs at a time: ${PARALLEL}"

# C_submit_all.sh without the PREPARE_ONLY switch would submit sbatch jobs here.
if ! grep -q "PREPARE_ONLY" C_submit_all.sh; then
    echo "ERROR: C_submit_all.sh in this folder is an older copy (no PREPARE_ONLY). Copy the current one from the Mac."
    exit 1
fi
PREPARE_ONLY=1 bash C_submit_all.sh ${COHORTS}
mkdir -p logs.o logs.e

for c in ${COHORTS}; do
    n=$(awk 'END {print NR}' ${c}/${c}.txt)
    echo "=================== ${c}: 1. HaplotypeCaller on the added genes, ${n} normals ($(date))"
    export C1_COHORT=${c}
    seq 1 ${n} | xargs -P ${PARALLEL} -I{} bash -c \
        'SLURM_ARRAY_TASK_ID={} bash C1_Hapcaller_addgenes.sh ${C1_COHORT} > logs.o/addgenes_HC_interactive_${C1_COHORT}_{}.o 2> logs.e/addgenes_HC_interactive_${C1_COHORT}_{}.e' \
        || true                     # failures are reported by the count below
    done_n=$(ls ${c}/gvcf_addgenes/*.g.vcf.gz.done 2>/dev/null | wc -l)
    echo "finished: ${done_n} of ${n}"
    if [[ ${done_n} -ne ${n} ]]; then
        echo "ERROR: HaplotypeCaller did not finish for every normal of ${c}. Logs without DONE:"
        grep -L "^DONE\|^already done" logs.o/addgenes_HC_interactive_${c}_*.o | head -10 || true
        echo "Fix the cause and run this script again; finished samples are skipped."
        exit 1
    fi

    echo "=================== ${c}: 2. joint genotyping, filters, merge ($(date))"
    bash C2_joint_filter_merge.sh ${c} 2> logs.e/addgenes_joint_interactive_${c}.e | tee logs.o/addgenes_joint_interactive_${c}.o \
        || { echo "ERROR: step 2 failed for ${c}:"; tail -5 logs.e/addgenes_joint_interactive_${c}.e; exit 1; }

    echo "=================== ${c}: 3. VEP + LOFTEE ($(date))"
    bash C3_vep_complete.sh ${c} > logs.o/vep_complete_interactive_${c}.o 2> logs.e/vep_complete_interactive_${c}.e \
        || { echo "ERROR: VEP step failed for ${c}:"; tail -5 logs.e/vep_complete_interactive_${c}.e; exit 1; }
    tail -32 logs.o/vep_complete_interactive_${c}.o | sed -n '/^Input records/,/^Chromosomes/p'
done
echo
echo "All done ($(date)). Summary:"
bash C_check.sh ${COHORTS}
