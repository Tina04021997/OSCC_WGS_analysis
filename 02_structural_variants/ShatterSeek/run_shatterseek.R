#!/usr/bin/env Rscript
# =============================================================================================
# Chromothripsis calls with ShatterSeek for the 343 OSCC tumours.
#
#     Rscript run_shatterseek.R [--jobs 16] [--plots hc|all|none] [--redo] [--limit N]
#
# Steps, for all tumours at once:
#   1. SVs: the Delly PASS somatic records (inputs/sv_records.tsv.gz),
#      chromosomes 1-22 and X, insertions left out. Strands from the Delly connection type (CT):
#      3to5 = +/-, 5to3 = -/+, 3to3 = +/+, 5to5 = -/-. SV type for ShatterSeek from the strands:
#      DEL, DUP, h2hINV, t2tINV; translocations (Delly BND) = TRA, lower chromosome first.
#   2. Copy number: total copy number (nMajor + nMinor) of the ASCAT segments
#      (inputs/ascat_segments.tsv.gz). Neighbouring segments with the same total copy number are
#      merged first, as ShatterSeek asks.
#   3. shatterseek(genome = "hg38") per tumour, several tumours at a time.
#   4. Confidence classes of the ShatterSeek tutorial (see SETTINGS), per chromosome and per tumour,
#      and prevalence by group.
#   5. One PDF per tumour with a called chromosome (ShatterSeek's own plot).
#
# Output (out/):
#   shatterseek_chromSummary_all.tsv   ShatterSeek table, every tumour x chromosome, with the criteria
#   shatterseek_calls.tsv              the chromosomes called (high or low confidence), one event per row
#   shatterseek_event_svs.tsv          the SVs of every called event (Delly sv_id), for the event table
#   shatterseek_per_tumour.tsv         one row per tumour
#   shatterseek_group_summary.tsv      prevalence by group (exact 95% CI)
#   shatterseek_group_tests.tsv        TW chewers against each other group (Fisher, Holm)
#   shatterseek_summary.txt            what was run, what was left out, warnings
#   objects/<patient>.rds              the ShatterSeek result of one tumour (for other plots later)
#   objects/<patient>.input.rds        what was given to ShatterSeek (a result is reused only for the same input)
#   plots/<patient>_chromothripsis.pdf
# =============================================================================================

# ============================== INPUT =======================================================
# All inputs are copies in inputs/ next to this script (run_shatterseek_tscc.sh makes them).
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
HERE <- if (length(script_path)) dirname(normalizePath(script_path[1])) else getwd()
INPUTS_DIR <- file.path(HERE, "inputs")
OUT_DIR <- file.path(HERE, "out")
INPUT_FILES <- list(
  tumours = "Figure3_per_tumour.tsv",   # cohort, patient, group, SV_total, CN_evaluable
  sv      = "sv_records.tsv.gz",        # Delly PASS somatic records, one per row
  ascat   = "ascat_segments.tsv.gz"     # ASCAT segments, chr1-22 and X
)

# ============================== SETTINGS ====================================================
GENOME <- "hg38"
CHROMOSOMES <- c(as.character(1:22), "X")           # what ShatterSeek accepts
EXCLUDED_PATIENTS <- c("HNC3844")                   # not OSCC: never used
GROUPS <- c("TW chewers", "TW never-chewers", "TCGA", "Mutographs")
REFERENCE_GROUP <- "TW chewers"
SEED <- 20261206                                    # ShatterSeek simulates one of its tests

# Confidence classes: section "Recommended cut-off values" of the ShatterSeek tutorial
# (Cortes-Ciriano et al., Nat Genet 2020). The tutorial names the tests without a P cut-off;
# 0.05 is used here, without correction over chromosomes.
MIN_INTRA_SV <- 6            # interleaved intrachromosomal SVs in the cluster
MIN_INTRA_SV_WITH_TRA <- 3   # ... when there are also translocations
MIN_TRA <- 4                 # interchromosomal SVs for the second high-confidence rule
MIN_OSCILLATING_HIGH <- 7    # segments oscillating between 2 copy-number states: high confidence
MIN_OSCILLATING_LOW <- 4     # 4 to 6: low confidence
P_FRAGMENT_JOINS <- 0.05     # fragment joins test: passed if P > this (SV types equally frequent)
P_ENRICHMENT <- 0.05         # chromosomal breakpoint enrichment test: passed if P < this
P_EXPONENTIAL <- 0.05        # exponential distribution of breakpoints test: passed if P < this
# =============================================================================================

args <- commandArgs(trailingOnly = TRUE)
option <- function(name, default) {
  i <- match(name, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop("option ", name, " needs a value")
  args[i + 1]
}
JOBS <- as.integer(option("--jobs", Sys.getenv("SLURM_CPUS_PER_TASK", "8")))
PLOTS <- option("--plots", "hc")
LIMIT <- as.integer(option("--limit", "0"))
REDO <- "--redo" %in% args
INPUTS_DIR <- option("--inputs-dir", INPUTS_DIR)
OUT_DIR <- option("--out-dir", OUT_DIR)
if (!PLOTS %in% c("hc", "all", "none")) stop("--plots must be hc, all or none")

say <- function(...) cat(format(Sys.time(), "[%F %T] "), ..., "\n", sep = "")
notes <- character(0)
note <- function(...) { text <- paste0(...); notes <<- c(notes, text); say(text) }
warn <- function(...) note("WARNING: ", ...)

suppressPackageStartupMessages({
  library(parallel)
  library(grid)
  library(gridExtra)
})
ok <- suppressWarnings(suppressPackageStartupMessages(requireNamespace("ShatterSeek", quietly = TRUE)))
if (!ok) stop("the R package ShatterSeek is not installed in this R (", R.home(), ").\n",
              "  Use the environment you ran it in before (conda activate ASCAT), or install it:\n",
              "  remotes::install_github('parklab/ShatterSeek')")
suppressWarnings(suppressPackageStartupMessages(library(ShatterSeek)))

# ---------------------------------------------------------------- read
paths <- lapply(INPUT_FILES, function(f) file.path(INPUTS_DIR, f))
say("INPUT:")
for (key in names(paths)) say("  ", format(key, width = 8), paths[[key]])
absent <- unlist(paths)[!file.exists(unlist(paths))]
if (length(absent)) stop("input file(s) not found:\n  ", paste(absent, collapse = "\n  "),
                         "\n  run_shatterseek_tscc.sh copies them from ../inputs and ../out")
dir.create(file.path(OUT_DIR, "objects"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "plots"), recursive = TRUE, showWarnings = FALSE)

read_table <- function(path) read.delim(path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE,
                                        colClasses = "character", quote = "")
tumours <- read_table(paths$tumours)[, c("cohort", "patient", "group", "SV_total", "CN_evaluable")]
sv_all <- read_table(paths$sv)
cn_all <- read_table(paths$ascat)
for (column in c("pos", "pos2")) sv_all[[column]] <- as.numeric(sv_all[[column]])
for (column in c("startpos", "endpos", "nmajor", "nminor")) cn_all[[column]] <- as.numeric(cn_all[[column]])

excluded <- unique(c(tumours$patient, sv_all$patient, cn_all$patient))
excluded <- excluded[vapply(excluded, function(p) any(startsWith(p, EXCLUDED_PATIENTS)), logical(1))]
if (length(excluded)) {
  warn("left out (not OSCC): ", paste(excluded, collapse = ", "))
  tumours <- tumours[!tumours$patient %in% excluded, ]
}
if (!all(tumours$group %in% GROUPS)) stop("unknown group(s) in the tumour table: ",
                                          paste(setdiff(tumours$group, GROUPS), collapse = ", "))
say("Tumours: ", paste(sapply(GROUPS, function(g) paste(g, sum(tumours$group == g))), collapse = ", "),
    "; all ", nrow(tumours))

# evaluable = Delly calls and ASCAT copy number both exist
tumours$has_delly <- !is.na(suppressWarnings(as.numeric(tumours$SV_total)))
tumours$has_ascat <- tumours$CN_evaluable %in% c("True", "TRUE", "true") & tumours$patient %in% cn_all$patient
no_delly <- tumours$patient[!tumours$has_delly]
no_ascat <- tumours$patient[!tumours$has_ascat]
if (length(no_delly)) warn(length(no_delly), " tumour(s) without Delly calls, not run: ", paste(no_delly, collapse = ", "))
if (length(no_ascat)) warn(length(no_ascat), " tumour(s) without ASCAT copy number, not run: ", paste(no_ascat, collapse = ", "))
tumours$evaluable <- tumours$has_delly & tumours$has_ascat
unknown <- setdiff(unique(sv_all$patient), c(tumours$patient, excluded))
if (length(unknown)) warn("SV records of patients that are not in the tumour table (ignored): ",
                          paste(unknown, collapse = ", "))

# ---------------------------------------------------------------- SVs for ShatterSeek
strand_of <- c("3" = "+", "5" = "-")
sv_all$chrom <- sub("^chr", "", sv_all$chrom)
sv_all$chrom2 <- sub("^chr", "", sv_all$chrom2)
n_all <- nrow(sv_all)
is_insertion <- sv_all$svtype == "INS"
off_chromosome <- !(sv_all$chrom %in% CHROMOSOMES & sv_all$chrom2 %in% CHROMOSOMES) & !is_insertion
ct_ok <- grepl("^[35]to[35]$", sv_all$connection)
no_ct <- !ct_ok & !is_insertion & !off_chromosome
no_position <- (is.na(sv_all$pos) | is.na(sv_all$pos2)) & !is_insertion & !off_chromosome & ct_ok
note("SV records: ", n_all, "; left out: ", sum(is_insertion), " insertions, ", sum(off_chromosome),
     " with an end outside chromosomes 1-22 and X, ", sum(no_ct), " without a 3to5-type connection")
if (sum(no_ct)) warn(sum(no_ct), " SV record(s) without a connection type cannot be given strands")
if (sum(no_position)) warn(sum(no_position), " SV record(s) without a position for both ends are left out")
sv_use <- sv_all[!is_insertion & !off_chromosome & ct_ok & !no_position, ]
sv_use$strand1 <- unname(strand_of[substr(sv_use$connection, 1, 1)])
sv_use$strand2 <- unname(strand_of[substr(sv_use$connection, 4, 4)])
# Order of the two ends (the strands move with their ends):
#   same chromosome  lower position first (Delly already writes it so)
#   translocation    lower chromosome first, as in the example data of ShatterSeek (PCAWG);
#                    Delly writes the higher chromosome first. ShatterSeek calls a translocation
#                    deletion-like (+/-) or duplication-like (-/+) from the strands in this order,
#                    and these counts enter its fragment joins test.
index1 <- match(sv_use$chrom, CHROMOSOMES)
index2 <- match(sv_use$chrom2, CHROMOSOMES)
swap <- ifelse(index1 != index2, index1 > index2, sv_use$pos > sv_use$pos2)
reversed_same_chromosome <- sum(swap & index1 == index2)
if (reversed_same_chromosome) warn(reversed_same_chromosome,
                                   " SV record(s) on one chromosome had the higher position first (ends exchanged)")
if (any(swap)) {
  first <- sv_use[swap, c("chrom", "pos", "strand1")]
  sv_use[swap, c("chrom", "pos", "strand1")] <- sv_use[swap, c("chrom2", "pos2", "strand2")]
  sv_use[swap, c("chrom2", "pos2", "strand2")] <- first
}
type_of <- c("+-" = "DEL", "-+" = "DUP", "++" = "h2hINV", "--" = "t2tINV")
sv_use$type <- ifelse(sv_use$chrom != sv_use$chrom2, "TRA",
                      unname(type_of[paste0(sv_use$strand1, sv_use$strand2)]))
expected <- ifelse(sv_use$svtype == "BND", "TRA",
                   ifelse(sv_use$svtype == "INV", ifelse(sv_use$strand1 == "+", "h2hINV", "t2tINV"), sv_use$svtype))
disagree <- sum(sv_use$type != expected)
if (disagree) warn(disagree, " SV record(s) whose Delly type and connection type disagree (the connection type is used)")
note("SV records used: ", nrow(sv_use), " (", paste(names(table(sv_use$type)), table(sv_use$type), collapse = ", "),
     "); translocations written with the lower chromosome first: ", sum(swap & index1 != index2))
sv_by_patient <- split(sv_use, sv_use$patient)

# ---------------------------------------------------------------- copy number for ShatterSeek
cn_all$chr <- sub("^chr", "", cn_all$chr)
cn_all <- cn_all[cn_all$chr %in% CHROMOSOMES & !is.na(cn_all$nmajor) & !is.na(cn_all$nminor), ]
cn_all$total <- cn_all$nmajor + cn_all$nminor
cn_by_patient <- split(cn_all, cn_all$patient)

seed_of <- function(patient) {
  # the same for a patient whatever the list of tumours or the order of the run
  SEED + sum(utf8ToInt(patient) * seq_len(nchar(patient))) %% 100000L
}

merge_segments <- function(cn) {
  # neighbouring segments of one chromosome with the same total copy number become one segment
  cn <- cn[order(match(cn$chr, CHROMOSOMES), cn$startpos), ]
  new_run <- c(TRUE, cn$chr[-1] != cn$chr[-nrow(cn)] | cn$total[-1] != cn$total[-nrow(cn)])
  run <- cumsum(new_run)
  data.frame(chrom = cn$chr[new_run], start = cn$startpos[new_run],
             end = as.numeric(tapply(cn$endpos, run, max)), total_cn = cn$total[new_run],
             stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------- one tumour
NEEDED_COLUMNS <- c("chrom", "number_DEL", "number_DUP", "number_h2hINV", "number_t2tINV", "number_TRA",
                    "pval_fragment_joins", "chr_breakpoint_enrichment", "pval_exp_cluster",
                    "max_number_oscillating_CN_segments_2_states")

classify <- function(s) {
  absent <- setdiff(NEEDED_COLUMNS, names(s))
  if (length(absent)) stop("this ShatterSeek version (", as.character(packageVersion("ShatterSeek")),
                           ") does not give the column(s) ", paste(absent, collapse = ", "),
                           "; the script was written for version 1.1")
  yes <- function(x) !is.na(x) & x
  intra <- s$number_DEL + s$number_DUP + s$number_h2hINV + s$number_t2tINV
  oscillating <- s$max_number_oscillating_CN_segments_2_states
  joins <- yes(s$pval_fragment_joins > P_FRAGMENT_JOINS)
  enrichment <- yes(s$chr_breakpoint_enrichment < P_ENRICHMENT)
  exponential <- yes(s$pval_exp_cluster < P_EXPONENTIAL)
  high1 <- yes(intra >= MIN_INTRA_SV) & yes(oscillating >= MIN_OSCILLATING_HIGH) & joins & (enrichment | exponential)
  high2 <- yes(intra >= MIN_INTRA_SV_WITH_TRA) & yes(s$number_TRA >= MIN_TRA) &
    yes(oscillating >= MIN_OSCILLATING_HIGH) & joins
  low <- yes(intra >= MIN_INTRA_SV) & yes(oscillating >= MIN_OSCILLATING_LOW) &
    yes(oscillating < MIN_OSCILLATING_HIGH) & joins & (enrichment | exponential)
  s$intrachromosomal_SVs <- intra
  s$test_fragment_joins <- joins
  s$test_breakpoint_enrichment <- enrichment
  s$test_exponential <- exponential
  s$rule_high_confidence_1 <- high1
  s$rule_high_confidence_2 <- high2
  s$rule_low_confidence <- low
  s$call <- ifelse(high1 | high2, "high confidence", ifelse(low, "low confidence", "none"))
  s
}

event_svs <- function(out, s, sv) {
  # The SVs behind every called chromosome, taken the way ShatterSeek takes them for its tests:
  # the SVs of the largest cluster of interleaved SVs of the chromosome, and the translocations
  # with an end inside the region of that cluster. sv_id is the ID of the Delly record.
  called <- s[s$call != "none", ]
  if (!nrow(called)) return(NULL)
  describe <- function(d) paste(d$chrom1, format(d$pos1, scientific = FALSE, trim = TRUE), d$chrom2,
                                format(d$pos2, scientific = FALSE, trim = TRUE), d$SVtype)
  given <- data.frame(chrom1 = sv$chrom, pos1 = sv$pos, chrom2 = sv$chrom2, pos2 = sv$pos2, SVtype = sv$type,
                      stringsAsFactors = FALSE)
  turned <- data.frame(chrom1 = sv$chrom2, pos1 = sv$pos2, chrom2 = sv$chrom, pos2 = sv$pos, SVtype = sv$type,
                       stringsAsFactors = FALSE)       # ShatterSeek turns a translocation when pos1 > pos2
  id_of <- function(d) {
    found <- match(describe(d), describe(given))
    other <- match(describe(d), describe(turned))
    sv$sv_id[ifelse(is.na(found), other, found)]
  }
  delly_type <- function(d) {
    found <- match(describe(d), describe(given))
    other <- match(describe(d), describe(turned))
    sv$svtype[ifelse(is.na(found), other, found)]
  }
  sizes <- sapply(out@detail$connComp, length)
  largest <- out@detail$maxClusterSize
  inter <- out@detail$SVinter
  rows <- lapply(seq_len(nrow(called)), function(k) {
    chrom <- as.character(called$chrom[k])
    members <- out@detail$SV[as.numeric(unlist(out@detail$connComp[
      which(sizes == largest$clusterSize[largest$chrom == chrom])])), ]
    members <- members[members$chrom1 == chrom, ]
    low <- called$start[k]
    high <- called$end[k]
    inside <- (inter$chrom1 == chrom & inter$pos1 >= low & inter$pos1 <= high) |
      (inter$chrom2 == chrom & inter$pos2 >= low & inter$pos2 <= high)
    # ShatterSeek 1.1 first keeps the translocations it maps to the cluster (its second condition
    # reads pos1 where pos2 is meant) and counts number_TRA among those: the same steps here
    mapped <- (inter$chrom1 == chrom & inter$pos1 >= low - 10000 & inter$pos1 <= high + 10000) |
      (inter$chrom2 == chrom & inter$pos1 >= low - 10000 & inter$pos2 <= high + 10000)
    counted <- if (any(mapped)) inside & mapped else inside
    crossing <- inter[inside, ]
    both <- rbind(cbind(members, role = rep("in the cluster", nrow(members)),
                        counted = rep(TRUE, nrow(members))),
                  cbind(crossing, role = rep("translocation with an end in the region", nrow(crossing)),
                        counted = counted[inside]))
    data.frame(chrom = rep(chrom, nrow(both)), call = rep(called$call[k], nrow(both)), role = both$role,
               counted_by_shatterseek = both$counted,
               sv_id = id_of(both), delly_type = delly_type(both), shatterseek_type = both$SVtype,
               chrom1 = both$chrom1, pos1 = both$pos1, chrom2 = both$chrom2, pos2 = both$pos2,
               strand1 = both$strand1, strand2 = both$strand2, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

run_one <- function(i) {
  patient <- todo$patient[i]
  object_file <- file.path(OUT_DIR, "objects", paste0(patient, ".rds"))
  given_file <- file.path(OUT_DIR, "objects", paste0(patient, ".input.rds"))
  plot_file <- file.path(OUT_DIR, "plots", paste0(patient, "_chromothripsis.pdf"))
  if (file.exists(plot_file)) file.remove(plot_file)     # no plot of an earlier run is left behind
  result <- tryCatch({
    sv <- sv_by_patient[[patient]]
    cn <- merge_segments(cn_by_patient[[patient]])
    n_sv <- if (is.null(sv)) 0L else nrow(sv)
    if (n_sv == 0) {
      list(status = "no SV on chromosomes 1-22 and X", summary = NULL, n_sv = 0L, n_cn = nrow(cn))
    } else {
      sv <- sv[order(match(sv$chrom, CHROMOSOMES), sv$pos, match(sv$chrom2, CHROMOSOMES), sv$pos2), ]
      given <- list(sv = data.frame(chrom1 = sv$chrom, pos1 = sv$pos, chrom2 = sv$chrom2, pos2 = sv$pos2,
                                    type = sv$type, strand1 = sv$strand1, strand2 = sv$strand2,
                                    stringsAsFactors = FALSE),
                    cn = cn, genome = GENOME, seed = seed_of(patient),
                    shatterseek = as.character(packageVersion("ShatterSeek")))
      # a result on disk is reused only when it was made from exactly this input
      reuse <- !REDO && file.exists(object_file) && file.exists(given_file) &&
        identical(readRDS(given_file), given)        # exact: a shift of one base counts as a change
      if (reuse) {
        out <- readRDS(object_file)
      } else {
        set.seed(given$seed)
        sv_data <- SVs(chrom1 = sv$chrom, pos1 = sv$pos, chrom2 = sv$chrom2, pos2 = sv$pos2,
                       SVtype = sv$type, strand1 = sv$strand1, strand2 = sv$strand2)
        cn_data <- CNVsegs(chrom = cn$chrom, start = cn$start, end = cn$end, total_cn = cn$total_cn)
        invisible(capture.output(suppressWarnings(suppressMessages(
          out <- shatterseek(SV.sample = sv_data, seg.sample = cn_data, genome = GENOME)))))
        saveRDS(out, object_file)
        saveRDS(given, given_file)
      }
      s <- classify(out@chromSummary)
      members <- event_svs(out, s, sv)
      wanted <- s$chrom[s$call %in% (if (PLOTS == "all") c("high confidence", "low confidence")
                                     else if (PLOTS == "hc") "high confidence" else character(0))]
      plot_note <- ""
      if (length(wanted)) {
        plot_note <- tryCatch({
          # the panels are built on a throw-away device first: building them on the PDF itself
          # leaves an empty first page
          pdf(NULL)
          pages <- lapply(wanted, function(chrom) {
            parts <- suppressWarnings(plot_chromothripsis(
              ShatterSeek_output = out, chr = as.character(chrom),
              sample_name = paste0(patient, " (", s$call[s$chrom == chrom], ")"), genome = GENOME))
            arrangeGrob(parts[[1]], parts[[2]], parts[[3]], parts[[4]], nrow = 4, ncol = 1,
                        heights = c(0.2, 0.4, 0.4, 0.4))
          })
          dev.off()
          pdf(plot_file, width = 8, height = 7)
          for (j in seq_along(pages)) {
            if (j > 1) grid.newpage()
            grid.draw(pages[[j]])
          }
          dev.off()
          ""
        }, error = function(e) { try(dev.off(), silent = TRUE); paste("plot failed:", conditionMessage(e)) })
      }
      list(status = "run", summary = s, n_sv = n_sv, n_cn = nrow(cn), plot_note = plot_note, reused = reuse,
           members = members)
    }
  }, error = function(e) list(status = paste("failed:", conditionMessage(e)), summary = NULL, n_sv = NA, n_cn = NA))
  result$patient <- patient
  result
}

todo <- tumours[tumours$evaluable, ]
if (LIMIT > 0) {
  todo <- head(todo, LIMIT)
  warn("--limit ", LIMIT, ": only the first ", nrow(todo), " tumours are run (a test, not a result)")
}
say("ShatterSeek ", as.character(packageVersion("ShatterSeek")), ", genome ", GENOME, ": ", nrow(todo),
    " tumours, ", JOBS, " at a time", if (REDO) " (results on disk are redone)" else " (results on disk are reused)")
started <- Sys.time()
results <- mclapply(seq_len(nrow(todo)), run_one, mc.cores = max(1L, JOBS), mc.preschedule = FALSE)
broken <- which(!sapply(results, is.list))
for (i in broken) results[[i]] <- list(status = "failed: the worker process stopped", summary = NULL,
                                       n_sv = NA, n_cn = NA, patient = todo$patient[i])
say("done in ", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1), " minutes")

# ---------------------------------------------------------------- tables
status <- data.frame(patient = sapply(results, `[[`, "patient"), status = sapply(results, `[[`, "status"),
                     SVs_used = sapply(results, function(r) r$n_sv),
                     CN_segments_after_merging = sapply(results, function(r) r$n_cn), stringsAsFactors = FALSE)
failed <- status[grepl("^failed", status$status), ]
if (nrow(failed) == nrow(status)) stop("every tumour failed in ShatterSeek; the first message: ",
                                       sub("^failed: ", "", failed$status[1]))
reused <- sum(sapply(results, function(r) isTRUE(r$reused)))
note("ShatterSeek results: ", sum(status$status == "run") - reused, " computed in this run, ", reused,
     " reused from out/objects (same input, genome, seed and ShatterSeek version)")
if (nrow(failed)) warn(nrow(failed), " tumour(s) FAILED in ShatterSeek and have no call: ",
                       paste0(failed$patient, " (", sub("^failed: ", "", failed$status), ")", collapse = "; "))
plot_notes <- unlist(lapply(results, function(r) if (!is.null(r$plot_note) && nzchar(r$plot_note))
  paste0(r$patient, ": ", r$plot_note)))
if (length(plot_notes)) warn("plots not written: ", paste(plot_notes, collapse = "; "))

info <- tumours[, c("cohort", "patient", "group")]
all_rows <- do.call(rbind, lapply(results, function(r) {
  if (is.null(r$summary)) return(NULL)
  cbind(info[match(r$patient, info$patient), ], r$summary, row.names = NULL)
}))
write_table <- function(table, name) {
  # ShatterSeek ends some text fields with a line break, which would split the row in the file
  for (column in names(table)) if (is.character(table[[column]]))
    table[[column]] <- trimws(gsub("[\r\n\t]+", " ", table[[column]]))
  write.table(table, file.path(OUT_DIR, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
if (is.null(all_rows)) stop("no tumour gave a ShatterSeek result; see the warnings above")
# one event = one called chromosome of one tumour; chromosomes that ShatterSeek links through
# translocations are named in inter_other_chroms and keep separate rows
all_rows <- cbind(event_id = ifelse(all_rows$call == "none", "",
                                    paste0(all_rows$patient, "_chromothripsis_chr", all_rows$chrom)),
                  all_rows, stringsAsFactors = FALSE)
write_table(all_rows, "shatterseek_chromSummary_all.tsv")
calls <- all_rows[all_rows$call != "none", ]
write_table(calls, "shatterseek_calls.tsv")

members <- do.call(rbind, lapply(results, function(r) {
  if (is.null(r$members)) return(NULL)
  cbind(info[match(r$patient, info$patient), ], r$members, row.names = NULL)
}))
if (is.null(members)) {
  members <- data.frame(event_id = character(0))
} else {
  members <- cbind(event_id = paste0(members$patient, "_chromothripsis_chr", members$chrom), members,
                   stringsAsFactors = FALSE)
  no_id <- sum(is.na(members$sv_id) | members$sv_id == "")
  if (no_id) warn(no_id, " SV(s) of called events could not be matched to a Delly record ID")
  in_cluster <- table(members$event_id[members$role == "in the cluster"])
  differ <- sum(as.integer(in_cluster[calls$event_id]) != calls$intrachromosomal_SVs, na.rm = TRUE) +
    sum(!calls$event_id %in% names(in_cluster))
  if (differ) warn(differ, " called event(s) whose listed cluster SVs differ in number from ShatterSeek's count")
  crossing <- table(factor(members$event_id[members$role != "in the cluster" & members$counted_by_shatterseek],
                           levels = calls$event_id))
  differ <- sum(as.integer(crossing) != ifelse(is.na(calls$number_TRA), 0, calls$number_TRA))
  if (differ) warn(differ, " called event(s) whose counted translocations differ in number from ShatterSeek's number_TRA")
  note("Event SV table: ", nrow(members), " rows for ", length(unique(members$event_id)), " events (",
       sum(members$role == "in the cluster"), " SVs in the clusters, ", sum(members$role != "in the cluster"),
       " translocations with an end in a region, of which ShatterSeek counts ",
       sum(members$role != "in the cluster" & members$counted_by_shatterseek), ")")
}
write_table(members, "shatterseek_event_svs.tsv")

per_tumour <- merge(tumours[, c("cohort", "patient", "group", "has_delly", "has_ascat")], status,
                    by = "patient", all.x = TRUE, sort = FALSE)
per_tumour$status[is.na(per_tumour$status)] <- ifelse(
  per_tumour$has_delly[is.na(per_tumour$status)] & per_tumour$has_ascat[is.na(per_tumour$status)],
  "not run (--limit)", "not evaluable")
per_tumour$evaluable <- per_tumour$status %in% c("run", "no SV on chromosomes 1-22 and X")
listed <- function(level) sapply(per_tumour$patient, function(p) {
  paste(calls$chrom[calls$patient == p & calls$call == level], collapse = ",")
})
per_tumour$chromosomes_high_confidence <- listed("high confidence")
per_tumour$chromosomes_low_confidence <- listed("low confidence")
per_tumour$n_high_confidence <- sapply(per_tumour$patient, function(p) sum(calls$patient == p & calls$call == "high confidence"))
per_tumour$n_low_confidence <- sapply(per_tumour$patient, function(p) sum(calls$patient == p & calls$call == "low confidence"))
per_tumour$chromothripsis <- ifelse(!per_tumour$evaluable, NA,
                                    ifelse(per_tumour$n_high_confidence > 0, "high confidence",
                                           ifelse(per_tumour$n_low_confidence > 0, "low confidence only", "none")))
per_tumour <- per_tumour[order(match(per_tumour$group, GROUPS), per_tumour$patient), ]
write_table(per_tumour, "shatterseek_per_tumour.tsv")

# ---------------------------------------------------------------- by group
measures <- list("high confidence" = function(t) t$n_high_confidence > 0,
                 "high or low confidence" = function(t) t$n_high_confidence > 0 | t$n_low_confidence > 0)
summary_rows <- list()
test_rows <- list()
for (measure in names(measures)) {
  counts <- lapply(GROUPS, function(g) {
    t <- per_tumour[per_tumour$group == g & per_tumour$evaluable, ]
    c(k = sum(measures[[measure]](t)), n = nrow(t))
  })
  names(counts) <- GROUPS
  for (g in GROUPS) {
    k <- counts[[g]][["k"]]; n <- counts[[g]][["n"]]
    ci <- if (n > 0) binom.test(k, n)$conf.int * 100 else c(NA, NA)
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      measure = paste("tumours with chromothripsis,", measure), group = g, n = n, events = k,
      percent = if (n > 0) k / n * 100 else NA, ci95_low = ci[1], ci95_high = ci[2], stringsAsFactors = FALSE)
  }
  p_values <- c()
  for (g in setdiff(GROUPS, REFERENCE_GROUP)) {
    a <- counts[[REFERENCE_GROUP]]; b <- counts[[g]]
    test <- fisher.test(matrix(c(a[["k"]], a[["n"]] - a[["k"]], b[["k"]], b[["n"]] - b[["k"]]), nrow = 2))
    p_values <- c(p_values, test$p.value)
    test_rows[[length(test_rows) + 1]] <- data.frame(
      measure = paste("tumours with chromothripsis,", measure), comparison = paste(REFERENCE_GROUP, "vs", g),
      reference = paste0(a[["k"]], "/", a[["n"]]), other = paste0(b[["k"]], "/", b[["n"]]),
      odds_ratio = unname(test$estimate), p = test$p.value, p_holm = NA, stringsAsFactors = FALSE)
  }
  adjusted <- p.adjust(p_values, method = "holm")
  for (j in seq_along(adjusted)) test_rows[[length(test_rows) - length(adjusted) + j]]$p_holm <- adjusted[j]
}
group_summary <- do.call(rbind, summary_rows)
group_tests <- do.call(rbind, test_rows)
write_table(group_summary, "shatterseek_group_summary.tsv")
write_table(group_tests, "shatterseek_group_tests.tsv")

# ---------------------------------------------------------------- summary
top_chromosomes <- sort(table(calls$chrom[calls$call == "high confidence"]), decreasing = TRUE)
lines <- c(
  "ShatterSeek on the OSCC tumours of Figure 3",
  paste0("run: ", format(Sys.time(), "%F %T"), "; ShatterSeek ", as.character(packageVersion("ShatterSeek")),
         "; ", R.version.string, "; genome ", GENOME, "; seed ", SEED),
  paste0("tumours in the table: ", nrow(tumours), "; evaluable (Delly and ASCAT): ", sum(tumours$evaluable),
         "; with a ShatterSeek result or no SV: ", sum(per_tumour$evaluable)),
  "",
  "Confidence classes (ShatterSeek tutorial; P cut-offs of 0.05 are a proposal, no correction over chromosomes):",
  paste0("  high confidence 1: >= ", MIN_INTRA_SV, " interleaved intrachromosomal SVs, >= ", MIN_OSCILLATING_HIGH,
         " segments oscillating between 2 copy-number states, fragment joins test (P > ", P_FRAGMENT_JOINS,
         "), and breakpoint enrichment (P < ", P_ENRICHMENT, ") or exponential distribution test (P < ", P_EXPONENTIAL, ")"),
  paste0("  high confidence 2: >= ", MIN_INTRA_SV_WITH_TRA, " intrachromosomal and >= ", MIN_TRA,
         " interchromosomal SVs, >= ", MIN_OSCILLATING_HIGH, " oscillating segments, fragment joins test"),
  paste0("  low confidence:    >= ", MIN_INTRA_SV, " intrachromosomal SVs, ", MIN_OSCILLATING_LOW, " to ",
         MIN_OSCILLATING_HIGH - 1, " oscillating segments, fragment joins test, and enrichment or exponential test"),
  "  ShatterSeek's authors advise looking at the plots of the calls before using them.",
  "",
  "Prevalence by group:",
  paste0("  ", format(group_summary$measure, width = 52), format(group_summary$group, width = 18),
         group_summary$events, "/", group_summary$n, " = ", sprintf("%.1f", group_summary$percent), "% (95% CI ",
         sprintf("%.1f", group_summary$ci95_low), "-", sprintf("%.1f", group_summary$ci95_high), ")"),
  "",
  paste0("Chromosomes called: ", sum(calls$call == "high confidence"), " high confidence, ",
         sum(calls$call == "low confidence"), " low confidence"),
  paste0("Most frequent chromosomes (high confidence, number of tumours): ",
         if (length(top_chromosomes)) paste(head(paste0("chr", names(top_chromosomes), " ", top_chromosomes), 8),
                                            collapse = ", ") else "none"),
  "How ShatterSeek 1.1 computes the tests (read from its code):",
  "  - fragment joins test: the SVs of the cluster plus the translocations with an end inside it;",
  "  - breakpoint enrichment test: from the translocations only (empty when a tumour has none);",
  "  - exponential test: compares positions, not gaps, with an exponential distribution, so it is",
  "    nearly always passed when a cluster has 6 or more breakpoints.",
  "  So the SV count, the oscillation count and the fragment joins test decide most calls.",
  "",
  "Notes:", paste0("  - ", notes)
)
writeLines(lines, file.path(OUT_DIR, "shatterseek_summary.txt"))
cat("\n", paste(lines, collapse = "\n"), "\n\n", sep = "")
say("Written to ", OUT_DIR)
if (nrow(failed)) quit(status = 2)
