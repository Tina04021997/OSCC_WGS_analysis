# Shared settings for telomerecat (sourced by every script in this folder).
# COHORT defaults to Mutograph_OSCC; set it for the others, e.g.  COHORT=TW_OSCC bash run_telbam2length.sh

WORKDIR=/path/to/OSCC_project/Telomerecat

COHORT=${COHORT:-Mutograph_OSCC}             # Mutograph_OSCC (CRAM), TW_OSCC or TCGA_OSCC (FASTQ)
# Mutograph_OSCC columns: sample_id  patient  tissue  fastq_subject_id  cram  cram_reference
# TW_OSCC, TCGA_OSCC:      sample_id  patient  tissue  fastq_1  fastq_2
SHEET=${WORKDIR}/${COHORT}_samplesheet.tsv

TELBAM_DIR=${WORKDIR}/telbams/${COHORT}      # <sample>_telbam.bam, kept for telbam2length
DONE_DIR=${TELBAM_DIR}/done                  # <sample>.done once a TELBAM is complete
TMP_ROOT=${WORKDIR}/tmp                      # collate temp files (lustre, not /tmp)
RESULTS=${WORKDIR}/results

CONDA_SH=/path/to/anaconda3/etc/profile.d/conda.sh
CONDA_ENV=/path/to/conda/envs/telomerecat   # telomerecat 4.0.2

# FASTQ cohorts only (align_telbam.sh): bwa-mem2 alignment before bam2telbam
BWA_ENV=bwa_env                              # bwa-mem2 2.3, samtools 1.24 (bwamem2.yml)
BWA_REF=/path/to/pipeline_resources/GRCh38_ref/GRCh38.d1.vd1.fa
