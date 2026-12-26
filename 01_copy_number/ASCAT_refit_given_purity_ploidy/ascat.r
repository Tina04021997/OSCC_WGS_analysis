## PrepareHTS and Running ASCAT for all samples ##
##
## Usage:
##   Automatic fit:
##     Rscript ascat.r <sample> <gender>
##   Manual purity/ploidy refit:
##     Rscript ascat.r <sample> <gender> <purity> <ploidy>
##
##   e.g. Rscript ascat.r PD52666_A XX 0.43 3.2
##
## purity -> rho_manual, ploidy -> psi_manual in ascat.runAscat().
## Both must be supplied together; supplying only one is an error.
##
## A manual run writes ALL its outputs into a subdirectory
##   ./manual_<sample>_rho<purity>_psi<ploidy>/
## so the automatic run's segments/plots/Rdata are left untouched.

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript run_ascat.R <sample> <gender> [purity] [ploidy]")
}

sample <- args[1]
gender <- args[2]

# ---- optional manual purity / ploidy ----
manual_mode <- FALSE
rho_manual  <- NA
psi_manual  <- NA

if (length(args) >= 3 && length(args) < 4) {
  stop("If supplying purity you must also supply ploidy: Rscript run_ascat.R <sample> <gender> <purity> <ploidy>")
}

if (length(args) >= 4) {
  rho_manual <- as.numeric(args[3])
  psi_manual <- as.numeric(args[4])
  if (is.na(rho_manual) || is.na(psi_manual)) {
    stop("purity and ploidy must be numeric, e.g. 0.43 3.2")
  }
  if (rho_manual <= 0 || rho_manual > 1) {
    stop("purity (rho) must be in (0, 1]")
  }
  if (psi_manual <= 0) {
    stop("ploidy (psi) must be > 0")
  }
  manual_mode <- TRUE
}

message("Sample : ", sample)
message("Gender : ", gender)
if (manual_mode) {
  message("Mode   : MANUAL fit (rho=", rho_manual, ", psi=", psi_manual, ")")
} else {
  message("Mode   : automatic (ASCAT grid search)")
}

library(ASCAT)

# ---- PrepareHTS: Extracting logR and BAF from HTS data (bam files) ----
# Allele counting is expensive; skip it if the four input files already
# exist (e.g. when re-running the same sample with manual rho/psi).
BAM_DIR <- "/path/to/Mutographs_cohort/analysis/RESULTS/RECALIBRATE"

hts_files <- paste0(sample, "_tumor_",
                    c("tumourLogR.txt", "tumourBAF.txt",
                      "normalLogR.txt", "normalBAF.txt"))

if (all(file.exists(hts_files))) {
  message("prepareHTS outputs already present -- skipping allele counting.")
} else {
  message("Running ascat.prepareHTS ...")
  ascat.prepareHTS(
    tumourseqfile = file.path(BAM_DIR, paste0(sample, "_tumor_recal.bam")),
    normalseqfile = file.path(BAM_DIR, paste0(sample, "_normal_recal.bam")),
    tumourname = paste0(sample, "_tumor"),
    normalname = paste0(sample, "_normal"),
    allelecounter_exe = "/path/to/anaconda3/envs/evc_main/bin/alleleCounter",
    alleles.prefix = "/path/to/user_dir/ASCAT/WGS/hg38/Alleles/G1000_alleles_hg38_chr",
    loci.prefix = "/path/to/user_dir/ASCAT/WGS/hg38/Loci/G1000_loci_hg38_chr",
    gender = paste0(gender),
    genomeVersion = "hg38")
}

# ---- Resolve input files to ABSOLUTE paths ----
# Needed because a manual run switches into a subdirectory below, and
# ascat.loadData() would otherwise look for these in the wrong place.
hts_abs <- normalizePath(hts_files, mustWork = TRUE)
names(hts_abs) <- c("tumourLogR", "tumourBAF", "normalLogR", "normalBAF")

# ---- Isolate manual runs in their own subdirectory ----
# ascat.runAscat(write_segments=TRUE) names its output purely from the sample
# name -- img.prefix does NOT apply to it. Without a separate directory a manual
# refit would overwrite <sample>.segments.txt from the automatic run, the file
# it is compared against. Same for plotSegmentedData().
#
# The sample name is included in the directory because all samples share one
# flat working directory here, so several array tasks run side by side in it.
if (manual_mode) {
  out_dir <- sprintf("manual_%s_rho%s_psi%s", sample, rho_manual, psi_manual)
  dir.create(out_dir, showWarnings = FALSE)
  setwd(out_dir)
  message("Manual run outputs -> ", file.path(getwd()))
}

# ---- Running ASCAT ----
# For HTS data (WGS, WES and targeted sequencing), gamma must be set to 1 in ascat.runASCAT
ascat.bc = ascat.loadData(Tumor_LogR_file = hts_abs["tumourLogR"],
                          Tumor_BAF_file = hts_abs["tumourBAF"],
                          Germline_LogR_file = hts_abs["normalLogR"],
                          Germline_BAF_file = hts_abs["normalBAF"],
                          gender = paste0(gender),
                          genomeVersion = "hg38")

ascat.plotRawData(ascat.bc, img.prefix = "Before_correction_")

ascat.bc = ascat.correctLogR(ascat.bc,
  GCcontentfile = "/path/to/user_dir/ASCAT/WGS/hg38/GC_Correction/GC_G1000_hg38.txt",
  replictimingfile = "/path/to/user_dir/ASCAT/WGS/hg38/RT_Correction/RT_G1000_hg38.txt")

ascat.plotRawData(ascat.bc, img.prefix = "After_correction_")

ascat.bc = ascat.aspcf(ascat.bc, out.dir = NA) # penalty=25 for targeted sequencing data
ascat.plotSegmentedData(ascat.bc)

ascat.output = ascat.runAscat(ascat.bc,
                              gamma = 1,             # gamma=1 for HTS data
                              rho_manual = rho_manual,
                              psi_manual = psi_manual,
                              write_segments = TRUE)

QC = ascat.metrics(ascat.bc, ascat.output)

save(ascat.bc, ascat.output, QC,
     file = paste0(sample, "_ASCAT_objects.Rdata"))

# Quick console summary to compare fits without reloading the object
message("---- fit summary ----")
message("purity (rho) : ", ascat.output$purity)
message("ploidy       : ", ascat.output$ploidy)
message("goodnessOfFit: ", ascat.output$goodnessOfFit)