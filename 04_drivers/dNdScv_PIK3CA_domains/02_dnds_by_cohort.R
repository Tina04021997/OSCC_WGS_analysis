#!/usr/bin/env Rscript
# Step 2 (cluster): dN/dS by cohort with dNdScv (Martincorena et al., Cell 2017), GRCh38.
#
# INPUT   out/dnds_mutations.tsv.gz, out/tumour_groups.tsv (written by 01_collect_mutations.py)
#         inputs/drivers.txt (the 29 driver genes)
# OUTPUT  out/dnds_<group>_sel_cv.tsv         every gene: counts, dN/dS (missense, nonsense, splice, indel), P and q
#         out/dnds_global.tsv                  global dN/dS of each group, all genes and the 29 drivers
#         out/dnds_drivers_by_group.tsv        the 29 drivers in each group: counts, dN/dS with 95% CI, q of the group
#         out/dnds_drivers_comparison.tsv      TW against each comparator: ratio of dN/dS, approximate P and q
#         out/dnds_excluded_samples.tsv        tumours dNdScv left out (more than 3,000 coding mutations)
# Groups: TW, TCGA, Mutographs, TW chewers, All. TW never-chewers (19 tumours) are too few for a gene-level run.
# The comparison is approximate: difference of log dN/dS over the standard error taken from the two 95% CIs.
suppressPackageStartupMessages(library(dndscv))
args = commandArgs(trailingOnly = FALSE)
here = dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
out_dir = file.path(here, "out")
drivers = scan(file.path(here, "inputs", "drivers.txt"), what = "", quiet = TRUE)
mut = read.delim(gzfile(file.path(out_dir, "dnds_mutations.tsv.gz")), colClasses = "character")
mut$pos = as.integer(mut$pos)
groups = read.delim(file.path(out_dir, "tumour_groups.tsv"), colClasses = "character")
cat(sprintf("%d mutations in %d tumours\n", nrow(mut), length(unique(mut$sampleID))))

# chromosome names must match the reference of the package
if (!"refcds_GRCh38_hg38" %in% data(package = "dndscv")$results[, "Item"] && !any(grepl("refcds_GRCh38_hg38", data(package = "dndscv")$results[, "Item"])))
  stop("this dndscv version has no GRCh38 reference: reinstall with remotes::install_github(\"im3sanger/dndscv\")")
e = new.env(); data("refcds_GRCh38_hg38", package = "dndscv", envir = e)
ref_chr = unique(sapply(e$RefCDS, function(x) x$chr)); ref_genes = sapply(e$RefCDS, function(x) x$gene_name)
if (!any(grepl("^chr", ref_chr))) mut$chr = sub("^chr", "", mut$chr)
cat("reference chromosomes:", head(ref_chr, 3), "| mutation chromosomes:", head(unique(mut$chr), 3), "\n")
# dNdScv lists the two reading frames of CDKN2A separately; the p16INK4a frame is used for CDKN2A
drivers[drivers == "CDKN2A"] = "CDKN2A.p16INK4a"
absent = setdiff(drivers, ref_genes)
if (length(absent)) stop("driver(s) not in the dNdScv GRCh38 reference: ", paste(absent, collapse = ", "))

sets = list(TW = groups$patient[groups$cohort == "TW"], TCGA = groups$patient[groups$cohort == "TCGA"],
            Mutographs = groups$patient[groups$cohort == "Mutographs"],
            TW_chewers = groups$patient[groups$cohort == "TW" & groups$chewer == "1"], All = groups$patient)
glob = list(); drv = list(); excl = list()
for (g in names(sets)) {
  cat(sprintf("\n===== %s: %d tumours =====\n", g, length(sets[[g]])))
  m = mut[mut$sampleID %in% sets[[g]], 1:5]
  res = dndscv(m, refdb = "hg38", outmats = TRUE)                      # defaults: at most 3 mutations per gene and tumour, 3,000 coding per tumour
  write.table(res$sel_cv, file.path(out_dir, sprintf("dnds_%s_sel_cv.tsv", g)), sep = "\t", quote = FALSE, row.names = FALSE)
  glob[[g]] = cbind(group = g, genes = "all", n_tumours = length(sets[[g]]) - length(res$exclsamples), res$globaldnds)
  resd = dndscv(m, refdb = "hg38", gene_list = drivers, cv = NULL)     # global dN/dS of the 29 drivers only
  glob[[paste(g, "d")]] = cbind(group = g, genes = "29 drivers", n_tumours = length(sets[[g]]) - length(resd$exclsamples), resd$globaldnds)
  if (length(res$exclsamples)) excl[[g]] = data.frame(group = g, patient = res$exclsamples)
  ci = geneci(res, gene_list = drivers)
  ci$gene = as.character(ci$gene)
  sc = res$sel_cv[match(ci$gene, res$sel_cv$gene_name), ]             # geneci returns the genes in its own order: match by name
  if (!setequal(ci$gene, drivers) || any(is.na(sc$gene_name)) || max(abs(ci$mis_mle - sc$wmis_cv) / pmax(sc$wmis_cv, 1e-6)) > 0.01)
    stop("the confidence-interval table and the gene table of dNdScv do not agree for group ", g)
  keep = intersect(c("n_syn", "n_mis", "n_non", "n_spl", "n_ind", "wind_cv", "qmis_cv", "qtrunc_cv", "qallsubs_cv", "qind_cv", "qglobal_cv"), colnames(sc))
  drv[[g]] = cbind(group = g, n_tumours = length(sets[[g]]) - length(res$exclsamples), ci, sc[, keep])
}
write.table(do.call(rbind, glob), file.path(out_dir, "dnds_global.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
drv = do.call(rbind, drv)
write.table(drv, file.path(out_dir, "dnds_drivers_by_group.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(if (length(excl)) do.call(rbind, excl) else data.frame(group = character(), patient = character()),
            file.path(out_dir, "dnds_excluded_samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cmp = list()
for (pair in list(c("TW", "TCGA"), c("TW", "Mutographs"), c("TW_chewers", "TCGA"), c("TW_chewers", "Mutographs"), c("TCGA", "Mutographs"))) {
  a = drv[drv$group == pair[1], ]; b = drv[drv$group == pair[2], ]
  for (cls in c("mis", "tru")) {
    col = function(x, s) x[match(drivers, x$gene), paste0(cls, "_", s)]
    se = function(x) (log(col(x, "high")) - log(col(x, "low"))) / (2 * qnorm(0.975))
    ok = col(a, "mle") > 0 & col(b, "mle") > 0 & col(a, "low") > 0 & col(b, "low") > 0 & is.finite(col(a, "high")) & is.finite(col(b, "high"))
    z = (log(col(a, "mle")) - log(col(b, "mle"))) / sqrt(se(a)^2 + se(b)^2)
    p = ifelse(ok, 2 * pnorm(-abs(z)), NA)
    cnt = function(x) if (cls == "mis") x$n_mis[match(drivers, x$gene)] else (x$n_non + x$n_spl)[match(drivers, x$gene)]
    cmp[[length(cmp) + 1]] = data.frame(comparison = paste(pair, collapse = " vs "), class = ifelse(cls == "mis", "missense", "truncating (nonsense + splice)"),
      gene = drivers, n_first = cnt(a), n_second = cnt(b), dnds_first = col(a, "mle"), low_first = col(a, "low"), high_first = col(a, "high"),
      dnds_second = col(b, "mle"), low_second = col(b, "low"), high_second = col(b, "high"),
      ratio = ifelse(ok, col(a, "mle") / col(b, "mle"), NA), p = p, q = NA, note = ifelse(ok, "", "not estimable: dN/dS or its lower limit is 0 in a group"))
    i = length(cmp); cmp[[i]]$q[ok] = p.adjust(p[ok], method = "BH")
  }
}
write.table(do.call(rbind, cmp), file.path(out_dir, "dnds_drivers_comparison.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\ndone:", out_dir, "\n")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "dnds_sessionInfo.txt"))
