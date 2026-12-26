# Settings shared by the C scripts (sourced, not run).
# C scripts complete the germline calls for the driver genes. They write only to their
# own folders (gvcf_addgenes, genomicsdb_addgenes, tmp_addgenes, joint_vcf_addgenes,
# joint_vcf_repaired, joint_vcf_complete, vep_complete): nothing of the existing gene-panel
# run (gvcf, joint_vcf, vep) is overwritten or deleted.

# (GERMLINE_WORKDIR, GERMLINE_TOOLS and CONDA_SH exist only for testing the scripts elsewhere)
WORKDIR=${GERMLINE_WORKDIR:-/path/to/OSCC_project/germline_analysis}
CONDA_SH=${CONDA_SH:-/path/to/anaconda3/etc/profile.d/conda.sh}

PANEL_BED=${WORKDIR}/new_targets_hg38.bed            # the 31 regions already called
ADD_GENES=${WORKDIR}/driver_addgenes.txt             # driver tumour suppressors missing from the panel
ADD_BED=${WORKDIR}/targets_hg38_addgenes.bed         # their regions (made by C_submit_all.sh)
COMPLETE_BED=${WORKDIR}/targets_hg38_complete.bed    # panel + added regions
GTF=${WORKDIR}/gencode.v36.annotation.gtf.gz

# The shared lab folder has one of two names: use whichever exists.
TOOLS=${GERMLINE_TOOLS:-}
for d in SomaticBunny EVC_nextflow; do
    if [[ -z ${TOOLS} && -x /path/to/shared_resources/${d}/gatk-4.6.0.0/gatk ]]; then
        TOOLS=/path/to/shared_resources/${d}
        break
    fi
done
if [[ -z ${TOOLS} ]]; then
    echo "ERROR: gatk-4.6.0.0 not found under /path/to/shared_resources/{SomaticBunny,EVC_nextflow}" >&2
    exit 1
fi
REF=${TOOLS}/GRCh38_ref/GRCh38.d1.vd1.fa
REF_DICT=${REF%.fa}.dict
GATK=${TOOLS}/gatk-4.6.0.0/gatk
GNOMAD_FULL=${TOOLS}/Databases/GRCh38/af-only-gnomad.hg38_no_alt.vcf.gz

# The 24 tumour suppressors scored by oscc_driver_status.py; each must have germline records.
FIGURE2_TSG="AJUBA ANKRD11 CASP8 CDKN2A ELAVL1 EP300 EPHA2 FAT1 FAT4 FBXW7 HUWE1 KMT2B KMT2C KMT2D MYH9 NOTCH1 NSD1 PARD3 PTPN14 PTPRB RASA1 TGFBR2 TP53 USP9X"
