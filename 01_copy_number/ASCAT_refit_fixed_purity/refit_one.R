#!/usr/bin/env Rscript
# Rerun ASCAT for ONE tumour with the purity fixed (rho_manual) and the ploidy parameter (psi_manual) derived from the
# corrected segments. Same steps as the pipeline's ASCAT.nf (loadData -> correctLogR -> aspcf -> runAscat, gamma = 1),
# starting from the LogR / BAF files the pipeline already wrote, so no BAM is read.
#
# INPUT (per tumour, in --in):  <sample>_tumor_tumourLogR.txt, <sample>_tumor_tumourBAF.txt,
#                               <sample>_tumor_normalLogR.txt, <sample>_tumor_normalBAF.txt
#        --gc / --rt            the pipeline's GC-content and replication-timing correction files
# OUTPUT (in --out/<sample>/):  <sample>.segments.txt, .cnvs.txt, .metrics.txt, purity_ploidy_<sample>.txt,
#                               <sample>_ASCAT_objects.Rdata, <sample>.refit_summary.tsv, <sample>.psi_scan.tsv, PNGs
#
# How psi is chosen: the balanced baseline is the LogR level of the large segments whose raw BAF is least spread
# (no allelic imbalance). That level is set to --base copies (2, or 4 for a doubled genome), which fixes psi for the
# given purity. A scan of psi around that value is written for QC only; it does not change the choice.
suppressPackageStartupMessages(library(ASCAT))
a = commandArgs(TRUE); arg = function(k, d = NULL) { i = which(a == paste0("--", k)); if (length(i)) a[i + 1] else if (is.null(d)) stop("missing --", k) else d }
s = arg("sample"); rho = as.numeric(arg("purity")); nb = as.numeric(arg("base", "2")); IN = arg("in"); OUT = arg("out")
gc = arg("gc"); rt = arg("rt"); sex = arg("sex", "XY"); genome = arg("genome", "hg38"); spread = arg("baf-from-spread", "no") == "yes"
if (!("rho_manual" %in% names(formals(ascat.runAscat)))) stop("this ASCAT version has no rho_manual option: ", as.character(packageVersion("ASCAT")))
stopifnot(rho > 0.05, rho <= 1, nb %in% c(2, 4))
p = file.path(IN, paste0(s, "_tumor_")); f = paste0(p, c("tumourLogR.txt", "tumourBAF.txt", "normalLogR.txt", "normalBAF.txt"))
if (!all(file.exists(f))) stop("input files not found: ", paste(f[!file.exists(f)], collapse = ", "))
out = file.path(OUT, s); dir.create(out, recursive = TRUE, showWarnings = FALSE); setwd(out)
cat("sample", s, "| purity fixed at", rho, "| baseline copies", nb, "| ASCAT", as.character(packageVersion("ASCAT")), "\n")

bc = ascat.loadData(Tumor_LogR_file = f[1], Tumor_BAF_file = f[2], Germline_LogR_file = f[3], Germline_BAF_file = f[4], gender = sex, genomeVersion = genome)
ascat.plotRawData(bc, img.prefix = "Before_correction_")
if (gc == "NA") { cat("WARNING: no GC / replication-timing correction (local test only)\n") } else {
  if (!file.exists(gc) || !file.exists(rt)) stop("correction file not found: ", gc, " or ", rt)
  bc = ascat.correctLogR(bc, GCcontentfile = gc, replictimingfile = rt)
  ascat.plotRawData(bc, img.prefix = "After_correction_")
}
bc = if ("seed" %in% names(formals(ascat.aspcf))) ascat.aspcf(bc, out.dir = NA, seed = 1) else ascat.aspcf(bc, out.dir = NA)

# ---- segments at the heterozygous SNPs: LogR level, segmented BAF, spread of the raw BAF ----
het = rownames(bc$Tumor_BAF_segmented[[1]]); pos = bc$SNPpos[het, ]; auto = as.character(pos[, 1]) %in% as.character(1:22)
r = bc$Tumor_LogR_segmented[het, 1]; b = bc$Tumor_BAF_segmented[[1]][, 1]; raw = bc$Tumor_BAF[het, 1]
run = rle(paste(pos[, 1], r)); end = cumsum(run$lengths); start = end - run$lengths + 1
seg = data.frame(chr = as.character(pos[start, 1]), startpos = pos[start, 2], endpos = pos[end, 2], nhet = run$lengths, r = r[start], auto = auto[start],
                 b = sapply(seq_along(start), function(i) { x = b[start[i]:end[i]]; x[which.max(abs(x - 0.5))] }),   # 0.5 only when the whole run is balanced
                 baf_var = sapply(seq_along(start), function(i) if (run$lengths[i] >= 2) var(raw[start[i]:end[i]], na.rm = TRUE) else NA))
big = seg[seg$auto & seg$nhet >= 3000 & seg$b == 0.5, ]
if (nrow(big) < 5) big = seg[seg$auto & seg$nhet >= 1000 & seg$b == 0.5, ]
if (nrow(big) < 3) stop("too few large balanced segments to find the baseline")
vref = as.numeric(quantile(big$baf_var, 0.10)); bal = big[big$baf_var <= 1.25 * vref, ]
o = order(bal$r); cw = cumsum(bal$nhet[o]); r0 = bal$r[o][which(cw >= cw[length(cw)] / 2)[1]]          # weighted median LogR of the balanced segments
psi0 = ((2 * (1 - rho) + rho * nb) / 2^r0 - 2 * (1 - rho)) / rho
cat(sprintf("baseline: %d balanced segments (%.0f%% of het SNPs in large segments), LogR %.4f = %d copies -> psi %.3f\n", nrow(bal), 100 * sum(bal$nhet) / sum(seg$nhet[seg$auto & seg$nhet >= 1000]), r0, nb, psi0))

# ---- optional: BAF split from the spread of the raw BAF, for a tumour whose BAF segmentation found no imbalance ----
n_filled = 0
if (spread) {
  for (i in which(seg$auto & seg$nhet >= 500 & seg$b == 0.5)) {
    d = sqrt(max(seg$baf_var[i] - vref, 0))
    if (d >= 0.035) { bc$Tumor_BAF_segmented[[1]][start[i]:end[i], 1] = 0.5 - d; n_filled = n_filled + 1 }   # ASCAT keeps the lower band, so nMinor <= nMajor
  }
  cat("BAF split set from the raw BAF spread in", n_filled, "segments\n")
}
ascat.plotSegmentedData(bc)

# ---- QC scan of psi around the anchored value, then the final fit at the anchored value ----
scan = do.call(rbind, lapply(round(psi0 + seq(-0.2, 0.2, 0.05), 3), function(psi) {
  x = tryCatch(ascat.runAscat(bc, gamma = 1, rho_manual = rho, psi_manual = psi, img.dir = tempdir(), img.prefix = paste0("scan_", psi, "_")), error = function(e) NULL)
  if (is.null(x) || is.na(x$purity[1])) data.frame(psi = psi, ploidy = NA, goodness = NA) else data.frame(psi = psi, ploidy = x$ploidy[1], goodness = x$goodnessOfFit[1]) }))
write.table(scan, paste0(s, ".psi_scan.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ascat.output = ascat.runAscat(bc, gamma = 1, rho_manual = rho, psi_manual = psi0, write_segments = TRUE)
if (is.null(ascat.output$purity) || is.na(ascat.output$purity[1])) stop("ASCAT returned no solution at purity ", rho, " psi ", psi0)
ascat.bc = bc
write.table(ascat.output[["segments"]], file = paste0(s, ".segments.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
QC = ascat.metrics(ascat.bc, ascat.output)
write.table(QC, file = paste0(s, ".metrics.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
if (any(ascat.output$segments$nMinor > ascat.output$segments$nMajor)) stop("nMinor is larger than nMajor in some segments")
save(ascat.bc, ascat.output, file = paste0(s, "_ASCAT_objects.Rdata"))
write.table(ascat.output[["segments"]][2:6], file = paste0(s, ".cnvs.txt"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(data.frame(sample = s, purity = ascat.output$purity[1], ploidy = ascat.output$ploidy[1]), file = paste0("purity_ploidy_", s, ".txt"), quote = FALSE, sep = "\t", row.names = FALSE)
sg = ascat.output$segments; len = as.numeric(sg$endpos) - as.numeric(sg$startpos); au = sg$chr %in% as.character(1:22)
summ = data.frame(sample = s, purity = ascat.output$purity[1], ploidy = ascat.output$ploidy[1], psi = psi0, goodness_of_fit = ascat.output$goodnessOfFit[1],
                  baseline_copies = nb, baseline_logr = r0, n_balanced_segments = nrow(bal), n_segments = nrow(sg), n_logr_segments = nrow(seg),
                  frac_genome_not_baseline = sum(len[au & (sg$nMajor + sg$nMinor) != nb]) / sum(len[au]), frac_genome_loh = sum(len[au & sg$nMinor == 0]) / sum(len[au]),
                  baf_segments_from_spread = n_filled, gc_rt_corrected = gc != "NA", ascat_version = as.character(packageVersion("ASCAT")))
write.table(summ, paste0(s, ".refit_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summ); cat("done\n")
