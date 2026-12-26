ASCAT refit of the 11 tumours that ASCAT called purity 1.0

WHAT IT DOES
  Reruns ASCAT for each tumour with the purity fixed (rho_manual) and the ploidy parameter (psi_manual) derived from
  the corrected segments. Same steps as the pipeline's ASCAT.nf (loadData -> correctLogR -> aspcf -> runAscat, gamma = 1).
  It starts from the LogR / BAF files the pipeline already wrote, so no BAM is read.

FILES
  purity_table.tsv    sample, fixed purity, baseline copies (2; 4 for the doubled genome PD53764), BAF-from-spread flag
  refit_one.R         one tumour
  refit_job.sh        the Slurm job for one tumour (conda env ASCAT; set ASCAT_ENV to use another)
  submit_all.sh       checks every input, then submits one job per tumour

INPUT (on the cluster)
  A folder holding, per tumour: <sample>_tumor_tumourLogR.txt, _tumourBAF.txt, _normalLogR.txt, _normalBAF.txt
  GC / replication-timing correction: /path/to/pipeline_resources/Databases/GRCh38/ASCAT/WGS/hg38/
      GC_Correction/GC_G1000_hg38.txt and RT_Correction/RT_G1000_hg38.txt

OUTPUT
  /path/to/OSCC_project/ASCAT_rerun/<sample>/
      <sample>.segments.txt, .cnvs.txt, .metrics.txt, purity_ploidy_<sample>.txt, <sample>_ASCAT_objects.Rdata   (as the pipeline)
      <sample>.refit_summary.tsv   purity, ploidy, psi, goodness of fit, baseline, share of genome not at baseline / with LOH
      <sample>.psi_scan.tsv        goodness of fit for psi around the chosen value (QC only)
      PNGs: raw data before / after correction, ASPCF, ASCAT profile, sunrise

HOW THE VALUES WERE CHOSEN
  Purity: twice the main VAF peak of the somatic SNVs, moved only when large segments with allelic imbalance gave the
  same purity from LogR and from BAF. One VAF peak = genome not doubled (PD53764 has two peaks in every level).
  psi: the balanced baseline is the LogR level of the large segments whose raw BAF is least spread; it is set to
  2 copies (4 for PD53764), which fixes psi for the given purity.
  PD53764 only: ASCAT's BAF segmentation found no imbalance, so the BAF split of each segment is taken from the
  spread of the raw BAF (segments of >= 500 heterozygous SNPs, split >= 0.035).

RUN
  bash submit_all.sh /path/to/folder/with/the/LogR/and/BAF/files            # all 11
  bash submit_all.sh /path/to/folder PD53764_A HNC4012_A                     # only these
