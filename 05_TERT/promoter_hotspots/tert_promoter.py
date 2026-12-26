#!/usr/bin/env python3
"""TERT promoter hotspots: read counts, callability and calls.

Steps (run in this folder; on the cluster use  bash run_tert_tscc.sh  which runs 1-3):
    python tert_promoter.py bamtable    1. find the tumour and normal BAM of every tumour -> bam_table.tsv
    python tert_promoter.py pileup      2. count reads at the promoter in every BAM       -> out/TERT_pileup_counts.tsv
    python tert_promoter.py call        3. callability, calls, group frequencies          -> out/TERT_*.tsv, TERT_summary.txt
    python tert_promoter.py maf         optional: list the calls the variant callers made in the same
                                        window (from MAF files) -> inputs/TERT_window_calls_from_MAF.tsv
                                        (step 3 compares its calls with this table when it exists)

Other base changes in the window (supplementary only; the main figure uses C228T and C250T)
    A change is listed when the tumour has >= MIN_ALT_READS read pairs and VAF >= MIN_VAF, its own
    normal has <= MAX_NORMAL_ALT, AND the tumour carries clearly more of that base than the normals
    of the same cohort taken together (binomial test against the cohort's normal error rate,
    Bonferroni over every position x base x tumour). The last condition removes sequencing errors
    that recur at fixed positions of this GC-rich window in one cohort's BAM files.

Needs: step 2 pysam only; step 3 numpy, pandas, scipy; steps 1 and "maf" nothing extra.
Nothing outside this folder is written. Everything the script reads is listed under INPUT FILES.

What step 2 counts
    Window chr5:1,295,030-1,295,160 (GRCh38), tumour and matched normal. Reads that are unmapped,
    secondary, supplementary, QC-failed or duplicates are left out. A read pair is counted once per
    position, on the strand of its first mate (if the two mates disagree at a position the pair is
    not counted there). "depth_all" is
    every remaining pair; "depth_used" keeps mapping quality >= 20 and base quality >= 20.

How step 3 decides (all cut-offs are in SETTINGS)
    expected VAF   purity / (purity x local total copy number + 2 x (1 - purity)): a clonal mutation
                   on one copy; the local copy number is the ASCAT segment at the hotspot, but never
                   more than the tumour's ploidy (rounded, at least 2). Without this cap a tumour with
                   a high-level TERT amplification would count as "not readable" although it has
                   several hundred reads (a mutation on the amplified copies is on many copies).
    power          probability of reaching the mutant-call threshold (>= MIN_ALT_READS mutant read
                   pairs and VAF >= MIN_VAF) at the observed depth if such a mutation were present
    mutant         >= MIN_ALT_READS mutant read pairs, VAF >= MIN_VAF, and the matched normal has
                   depth >= MIN_NORMAL_DEPTH with <= MAX_NORMAL_ALT mutant read pairs
    uncertain      mutant reads below the threshold, or enough mutant reads but the normal is too
                   shallow or itself carries the allele
    wild type      no mutant read pair and power >= MIN_POWER
    not evaluable  no mutant read pair and power < MIN_POWER, or no BAM / no purity / no copy number
    Prevalence     A tumour is in the denominator only if its power is >= MIN_POWER. That is decided
                   from depth, purity and copy number, not from the reads seen, so a shallow tumour
                   cannot enter the denominator only when it happens to be mutant (which would
                   inflate the frequency of a cohort with low depth at this locus).
                   prevalence = mutant / (mutant + wild type) among those tumours, exact binomial
                   95% confidence interval. Mutant calls in tumours with lower power, uncertain and
                   not evaluable tumours are reported next to it. A second column gives the
                   frequency with every mutant call counted (prevalence_all_mutant_calls_pct).
"""
from __future__ import annotations

import argparse
import csv
import glob
import gzip
import os
import re
import shutil
import sys
import time
from collections import Counter, OrderedDict
from pathlib import Path

HERE = Path(__file__).resolve().parent
IN = HERE / "inputs"
OUT = HERE / "out"

# ====================================================================================
# INPUT FILES. Change a path here if a file is somewhere else. The defaults are the
# copies in ./inputs (profiles, ASCAT segments), so the folder runs on its own once it
# is copied to the cluster; only the BAM folders point outside it.
# ====================================================================================
TSCC_ROOT = Path("/path/to/OSCC_project")

INPUT = {
    # cohort profiles: the tumours of the current cohort, purity, betel-quid group
    "profile_TW":          IN / "profile_TW_OSCC.txt",
    "profile_TCGA":        IN / "profile_TCGA_OSCC.txt",
    "profile_Mutographs":  IN / "profile_Mutograph_OSCC.txt",
    # ASCAT allele-specific segments, one file per tumour (<id>.segments.txt or <id>_tumor.segments.txt;
    # columns sample, chr, startpos, endpos, nMajor, nMinor): local copy number at the hotspot
    "segments_TW":         IN / "ASCAT_segments/TW_OSCC",
    "segments_TCGA":       IN / "ASCAT_segments/TCGA_OSCC",
    "segments_Mutographs": IN / "ASCAT_segments/Mutograph_OSCC",
    # optional: patient ID -> sequencing sample name (header "patient sample", e.g. HNC3542 NCI_2), for
    # tumours whose BAM files carry the sample name (NCI_2_A_tumor_recal.bam).
    "id_conversion":       IN / "convert.txt",
    # table of BAM files: written by step 1, read by step 2; it can be corrected by hand
    "bam_table":           HERE / "bam_table.tsv",
    # optional: calls of the variant callers in the window (written by the "maf" step)
    "maf_window_calls":    IN / "TERT_window_calls_from_MAF.tsv",
    "maf_tumours_seen":    IN / "TERT_MAF_tumours_seen.tsv",
}

# Folders searched for BAM files in step 1, per cohort (every folder is tried).
BAM_DIRS = {
    "TW":         [TSCC_ROOT / "BAM/NIH_TW"],
    "TCGA":       [TSCC_ROOT / "BAM/TCGA"],
    "Mutographs": [TSCC_ROOT / "BAM/Mutographs"],
}
# File names tried in those folders. {id} is the patient ID of the profile, also tried
# with and without the ending "_A" (HNC8307_A, TCGA-T2-A6X2 -> TCGA-T2-A6X2_A, ...). If no
# file carries the patient ID, the sample name of "id_conversion" is tried the same way.
TUMOUR_BAM_PATTERNS = ["{id}_tumor_recal.bam", "{id}_tumour_recal.bam", "{id}_tumor.bam"]
NORMAL_BAM_PATTERNS = ["{id}_normal_recal.bam", "{id}_normal.bam"]
# Optional two-column files (sample ID <tab> BAM path, no header) that take priority over
# the search.
TUMOUR_BAM_MAP_FILES = []
NORMAL_BAM_MAP_FILES = []

# Optional reference FASTA (with .fai): step 2 writes the reference base of every position
# and step 3 checks it at the hotspots. The first path that exists is used; none is fine.
REFERENCE_FASTA_CANDIDATES = [
    "/path/to/pipeline_resources/GRCh38_ref/GRCh38.d1.vd1.fa",
    "/path/to/pipeline_resources/GRCh38_ref/GRCh38.d1.vd1.fa",
]

# MAF files for the optional "maf" step (glob patterns; .maf or .maf.gz). ORIGIN_MAF is used on
# the workstation; on the cluster put the per-sample MAF folders here, for example
#   "TCGA": [str(TSCC_ROOT / "MAF/TCGA/*.maf*")]
ORIGIN_PROJECT = HERE.parents[1]            # project root (workstation)
MAF_GLOBS = {
    "TW":         [str(ORIGIN_PROJECT / "Driver_upset_hotspot/hotspot/merged_NIH.maf.gz")],
    "TCGA":       [str(ORIGIN_PROJECT / "Driver_upset_hotspot/hotspot/merged_TCGA.maf.gz")],
    "Mutographs": [str(ORIGIN_PROJECT / "Driver_upset_hotspot/hotspot/merged_Mutograph.maf.gz")],
}
# Where the copies in ./inputs come from (only used by --refresh-inputs, on the workstation).
ORIGIN = {
    "profile_TW":          ORIGIN_PROJECT / "profile_TW_OSCC.txt",
    "profile_TCGA":        ORIGIN_PROJECT / "profile_TCGA_OSCC.txt",
    "profile_Mutographs":  ORIGIN_PROJECT / "profile_Mutograph_OSCC.txt",
    "segments_TW":         ORIGIN_PROJECT / "CN_signature/TW_OSCC/ASCAT_segments",
    "segments_TCGA":       ORIGIN_PROJECT / "CN_signature/TCGA_OSCC/ASCAT_segments",
    "segments_Mutographs": ORIGIN_PROJECT / "CN_signature/Mutograph_OSCC/ASCAT_segments",
    "id_conversion":       ORIGIN_PROJECT / "Figure2/convert.txt",
}

# ====================================================================================
# SETTINGS
# ====================================================================================
BUILD = "GRCh38"
CHROM = "chr5"
WINDOW_START, WINDOW_END = 1_295_030, 1_295_160          # 1-based, inclusive
# TERT is on the minus strand: C>T in the gene is G>A on the reference (plus) strand.
# key, position, reference base, mutant base (plus strand), name, in the combined C228T/C250T call
HOTSPOTS = [
    ("C228T", 1_295_113, "G", "A", "C228T (c.-124C>T)", True),
    ("C250T", 1_295_135, "G", "A", "C250T (c.-146C>T)", True),
    ("c.-57A>C", 1_295_046, "T", "G", "c.-57A>C", False),
]
COHORTS = ["TW", "TCGA", "Mutographs"]
GROUPS = ["TW chewers", "TW never-chewers", "TCGA", "Mutographs"]
EXCLUDED_TUMOURS = {"HNC3844"}                 # not OSCC: never used
MIN_MAPQ = 20
MIN_BASEQ = 20
MIN_ALT_READS = 3                              # mutant read pairs needed for a call
MIN_VAF = 0.03
MIN_POWER = 0.80                               # wild type needs at least this power
MIN_NORMAL_DEPTH = 8                           # matched normal: depth needed to rule the allele out
MAX_NORMAL_ALT = 1                             # matched normal: mutant read pairs tolerated
NEAREST_SEGMENT_MAX_BP = 5_000_000             # hotspot outside every segment: nearest one within this distance
CAP_LOCAL_COPY_NUMBER_AT_PLOIDY = True         # power: local copy number never above the tumour's ploidy (rounded, >= 2)
BACKGROUND_MIN_RATE = 0.001                    # other changes in the window: lowest error rate assumed for a cohort's normals
BACKGROUND_ALPHA = 0.05                        # ... Bonferroni-corrected over positions x 3 bases x tumours
BASES = ["A", "C", "G", "T"]

COUNT_COLUMNS = (
    ["cohort", "tumour", "tissue", "chrom", "pos", "ref_fasta", "depth_all", "depth_used"]
    + BASES + ["DEL"] + [b + "_fwd" for b in BASES]
    + ["low_mapq", "low_baseq", "mate_discordant", "mean_mapq"]
)
LOG_COLUMNS = ["cohort", "tumour", "tissue", "bam", "status", "reads_in_window", "duplicates_in_window", "note"]
BAM_TABLE_COLUMNS = ["cohort", "tumour", "group", "tumour_bam", "normal_bam"]


# ------------------------------------------------------------------------------------
# small helpers (no third-party packages)
# ------------------------------------------------------------------------------------
def say(text=""):
    print(text, flush=True)


def id_key(value):
    """Patient key used to match IDs written in different ways (HNC8307_A, PD52651_A_tumor, ...)."""
    s = str(value).strip()
    s = re.sub(r"\.(vcf|maf|bam)$", "", s)
    s = re.sub(r"_final$", "", s)
    s = re.sub(r"_(tumou?r|normal)(_recal)?$", "", s, flags=re.I)
    s = re.sub(r"_A$", "", s)
    return s


def id_variants(patient):
    base = re.sub(r"_A$", "", patient)
    out = []
    for v in (patient, base + "_A", base):
        if v not in out:
            out.append(v)
    return out


def read_tsv_dicts(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def print_inputs(keys):
    say("Input files:")
    for key in keys:
        path = Path(INPUT[key])
        state = "ok" if path.exists() else "MISSING"
        say(f"  {key:<22} {path}  [{state}]")


def group_of(cohort, chewer):
    if cohort != "TW":
        return cohort
    value = str(chewer).strip().lower()
    if value == "chewer":
        return "TW chewers"
    if value in {"never_chewer", "never-chewer", "never chewer", "non-chewer", "non_chewer"}:
        return "TW never-chewers"
    return "TW betel unknown"


def read_cohort():
    """Tumours of the current cohort from the three profiles: list of dicts."""
    rows = []
    seen = set()
    for cohort in COHORTS:
        path = Path(INPUT["profile_" + cohort])
        if not path.exists():
            sys.exit(f"ERROR: profile not found: {path}")
        for record in read_tsv_dicts(path):
            patient = (record.get("Patient") or "").strip()
            if not patient:
                continue
            if id_key(patient) in {id_key(x) for x in EXCLUDED_TUMOURS}:
                continue
            key = (cohort, id_key(patient))
            if key in seen:
                sys.exit(f"ERROR: {patient} is listed twice in {path}")
            seen.add(key)
            rows.append({
                "cohort": cohort, "tumour": patient, "key": id_key(patient),
                "group": group_of(cohort, record.get("Chewer", "")),
                "purity": record.get("Purity", ""), "sex": record.get("Sex", ""),
            })
    return rows


def refresh_inputs():
    say("Copying inputs from the project folders (ORIGIN) into ./inputs")
    for key, source in ORIGIN.items():
        target = Path(INPUT[key])
        if not source.exists():
            sys.exit(f"ERROR: origin not found: {source}")
        target.parent.mkdir(parents=True, exist_ok=True)
        if source.is_dir():
            target.mkdir(parents=True, exist_ok=True)
            for old in target.glob("*.segments.txt"):
                old.unlink()
            n = 0
            for item in sorted(source.glob("*.segments.txt")):
                if id_key(item.name.replace(".segments.txt", "")) in {id_key(x) for x in EXCLUDED_TUMOURS}:
                    continue
                shutil.copy2(item, target / item.name)
                n += 1
            say(f"  {key}: {n} files  <- {source}")
        else:
            shutil.copy2(source, target)
            say(f"  {key}  <- {source}")


# ------------------------------------------------------------------------------------
# step 1: table of BAM files
# ------------------------------------------------------------------------------------
def read_map_files(paths):
    mapping = {}
    for path in paths:
        if not Path(path).exists():
            say(f"  WARNING: BAM map file not found, ignored: {path}")
            continue
        with open(path) as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 2 and fields[0].strip() and fields[1].strip():
                    mapping[id_key(fields[0])] = fields[1].strip()
    return mapping


def read_conversion():
    """Patient key -> sequencing sample name, from the optional id_conversion file."""
    path = Path(INPUT["id_conversion"])
    conversion = {}
    if not path.exists():
        return conversion
    with open(path) as handle:
        for number, line in enumerate(handle):
            fields = line.split()
            if len(fields) < 2 or (number == 0 and fields[0].lower() == "patient"):
                continue
            key = id_key(fields[0])
            if key in conversion and conversion[key] != fields[1]:
                sys.exit(f"ERROR: {path}: {fields[0]} is listed with two sample names")
            conversion[key] = fields[1]
    return conversion


def search_bam(names, cohort, patterns):
    hits = []
    for folder in BAM_DIRS.get(cohort, []):
        for name in names:
            for variant in id_variants(name):
                for pattern in patterns:
                    candidate = Path(folder) / pattern.format(id=variant)
                    if candidate.exists() and str(candidate) not in hits:
                        hits.append(str(candidate))
    return hits


def find_bam(patient, cohort, patterns, mapping, conversion, found_by_sample_name, notes):
    """BAM path of a patient ('' if none). The patient ID is tried first, then the sample name."""
    if id_key(patient) in mapping:
        return mapping[id_key(patient)]
    hits = search_bam([patient], cohort, patterns)
    alias = conversion.get(id_key(patient))
    alias_hits = search_bam([alias], cohort, patterns) if alias else []
    if len({os.path.realpath(h) for h in hits}) > 1:
        notes.append(f"{patient}: several files carry the patient ID, the first is used: {hits}")
    if hits:
        other = [h for h in alias_hits if os.path.realpath(h) != os.path.realpath(hits[0])]
        if other:
            notes.append(f"{patient}: used {os.path.basename(hits[0])} (patient ID); a file with the sample "
                         f"name {alias} also exists and is NOT used: {os.path.basename(other[0])}")
        return hits[0]
    if alias_hits:
        if len({os.path.realpath(h) for h in alias_hits}) > 1:
            notes.append(f"{patient}: several files carry the sample name {alias}, the first is used: {alias_hits}")
        found_by_sample_name.append(f"{patient} -> {os.path.basename(alias_hits[0])}")
        return alias_hits[0]
    return ""


def step_bamtable(args):
    cohort = read_cohort()
    table_path = Path(INPUT["bam_table"])
    previous = {}
    if table_path.exists() and not args.rebuild:
        for record in read_tsv_dicts(table_path):
            previous[(record.get("cohort", ""), id_key(record.get("tumour", "")))] = record
        say(f"Keeping the paths already written in {table_path.name} (use --rebuild to search again).")
    say("BAM folders searched:")
    for name in COHORTS:
        for folder in BAM_DIRS.get(name, []):
            say(f"  {name:<11} {folder}  [{'ok' if Path(folder).is_dir() else 'NOT FOUND'}]")
    tumour_map = read_map_files(TUMOUR_BAM_MAP_FILES)
    normal_map = read_map_files(NORMAL_BAM_MAP_FILES)
    conversion = read_conversion()
    say(f"Patient ID -> sample name table: {len(conversion)} entries"
        + ("" if conversion else f" ({Path(INPUT['id_conversion']).name} not found; only patient IDs are tried)"))
    by_sample_name, notes = [], []
    rows = []
    for record in cohort:
        old = previous.get((record["cohort"], record["key"]), {})
        tumour_bam = (old.get("tumour_bam") or "").strip() or find_bam(
            record["tumour"], record["cohort"], TUMOUR_BAM_PATTERNS, tumour_map, conversion, by_sample_name, notes)
        normal_bam = (old.get("normal_bam") or "").strip() or find_bam(
            record["tumour"], record["cohort"], NORMAL_BAM_PATTERNS, normal_map, conversion, by_sample_name, notes)
        rows.append({"cohort": record["cohort"], "tumour": record["tumour"], "group": record["group"],
                     "tumour_bam": tumour_bam, "normal_bam": normal_bam})
    with open(table_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=BAM_TABLE_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    say(f"\nWritten: {table_path}  ({len(rows)} tumours)")
    missing_total = 0
    for name in COHORTS:
        sub = [r for r in rows if r["cohort"] == name]
        no_t = [r["tumour"] for r in sub if not r["tumour_bam"]]
        no_n = [r["tumour"] for r in sub if not r["normal_bam"]]
        missing_total += len(no_t) + len(no_n)
        say(f"  {name:<11} tumours {len(sub):>3}   tumour BAM found {len(sub) - len(no_t):>3}   "
            f"normal BAM found {len(sub) - len(no_n):>3}")
        if no_t:
            say(f"     no tumour BAM: {', '.join(no_t[:12])}{' ...' if len(no_t) > 12 else ''}")
        if no_n:
            say(f"     no normal BAM: {', '.join(no_n[:12])}{' ...' if len(no_n) > 12 else ''}")
    if by_sample_name:
        say(f"\nFound through the sample name ({Path(INPUT['id_conversion']).name}), this run: {len(by_sample_name)} files")
        for text in by_sample_name:
            say("     " + text)
    if notes:
        say("\nNOTES (please check these):")
        for text in notes:
            say("     " + text)
    if missing_total:
        say("\nSome BAM files were not found. Either add the folder or file-name pattern at the top of\n"
            "this script (BAM_DIRS, TUMOUR_BAM_PATTERNS, NORMAL_BAM_PATTERNS) and run this step again,\n"
            f"or type the paths into {table_path.name} (empty cells are filled on the next run, filled\n"
            "cells are kept). A tumour without BAM is reported as not evaluable, never as wild type.")
    return missing_total


# ------------------------------------------------------------------------------------
# step 2: read counts (pysam)
# ------------------------------------------------------------------------------------
def find_index(bam_path):
    real = os.path.realpath(bam_path)
    for candidate in (bam_path + ".bai", re.sub(r"\.bam$", ".bai", bam_path),
                      real + ".bai", re.sub(r"\.bam$", ".bai", real),
                      bam_path + ".csi", real + ".csi"):
        if os.path.exists(candidate):
            return candidate
    return None


def count_window(pysam, bam_path, start, end):
    """Fragment-level base counts for every position start..end (1-based, inclusive)."""
    index = find_index(bam_path)
    if index is None:
        raise FileNotFoundError("index (.bai) not found")
    bam = pysam.AlignmentFile(bam_path, "rb", index_filename=index)
    try:
        if CHROM in bam.references:
            contig = CHROM
        elif CHROM.replace("chr", "") in bam.references:
            contig = CHROM.replace("chr", "")
        else:
            raise ValueError(f"{CHROM} is not in the BAM header")
        per_position = {pos: {} for pos in range(start, end + 1)}
        n_reads = n_duplicates = 0
        for read in bam.fetch(contig, start - 1, end):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
                continue
            if read.is_duplicate:
                n_duplicates += 1
                continue
            n_reads += 1
            sequence = read.query_sequence
            qualities = read.query_qualities
            if sequence is None:
                continue
            for query_pos, ref_pos in read.get_aligned_pairs():
                if ref_pos is None:
                    continue
                pos = ref_pos + 1
                if pos < start or pos > end:
                    continue
                if query_pos is None:
                    base, base_quality = "DEL", None
                else:
                    base = sequence[query_pos].upper()
                    base_quality = qualities[query_pos] if qualities is not None else MIN_BASEQ
                per_position[pos].setdefault(read.query_name, []).append(
                    (base, base_quality, read.mapping_quality, read.is_reverse, read.is_read1))
    finally:
        bam.close()

    rows = OrderedDict()
    for pos in range(start, end + 1):
        counts = {b: 0 for b in BASES + ["DEL"]}
        forward = {b: 0 for b in BASES}
        low_mapq = low_baseq = discordant = 0
        mapq_sum = mapq_n = 0
        fragments = per_position[pos]
        for observations in fragments.values():
            for obs in observations:
                mapq_sum += obs[2]
                mapq_n += 1
            good_mapq = [o for o in observations if o[2] >= MIN_MAPQ]
            if not good_mapq:
                low_mapq += 1
                continue
            good = [o for o in good_mapq
                    if o[0] == "DEL" or (o[0] in BASES and o[1] is not None and o[1] >= MIN_BASEQ)]
            if not good:
                low_baseq += 1
                continue
            if len({o[0] for o in good}) > 1:
                discordant += 1
                continue
            # both mates agree: the pair is counted once, on the strand of its first mate
            best = max(good, key=lambda o: (1 if o[4] else 0, -1 if o[1] is None else o[1]))
            counts[best[0]] += 1
            if best[0] in BASES and not best[3]:
                forward[best[0]] += 1
        rows[pos] = {
            "depth_all": len(fragments), "depth_used": sum(counts.values()),
            **counts, **{b + "_fwd": forward[b] for b in BASES},
            "low_mapq": low_mapq, "low_baseq": low_baseq, "mate_discordant": discordant,
            "mean_mapq": f"{mapq_sum / mapq_n:.1f}" if mapq_n else "",
        }
    return rows, n_reads, n_duplicates


def step_pileup(args):
    try:
        import pysam
    except ImportError:
        sys.exit("ERROR: this step needs pysam. Activate an environment that has it (the one used for\n"
                 "read_check/check.py), or install it:  pip install --user pysam")
    table_path = Path(INPUT["bam_table"])
    if not table_path.exists():
        sys.exit(f"ERROR: {table_path} not found. Run  python tert_promoter.py bamtable  first.")
    table = read_tsv_dicts(table_path)
    OUT.mkdir(exist_ok=True)
    counts_path = OUT / "TERT_pileup_counts.tsv"
    log_path = OUT / "TERT_pileup_log.tsv"

    fasta = None
    fasta_path = next((p for p in REFERENCE_FASTA_CANDIDATES if os.path.exists(p)), None)
    reference = {}
    if fasta_path:
        try:
            fasta = pysam.FastaFile(fasta_path)
            contig = CHROM if CHROM in fasta.references else CHROM.replace("chr", "")
            sequence = fasta.fetch(contig, WINDOW_START - 1, WINDOW_END).upper()
            reference = {WINDOW_START + i: base for i, base in enumerate(sequence)}
            say(f"Reference FASTA: {fasta_path}")
            for key, pos, ref, alt, label, _ in HOTSPOTS:
                state = "ok" if reference.get(pos) == ref else f"MISMATCH (FASTA has {reference.get(pos)})"
                say(f"  {label:<20} {CHROM}:{pos:,}  expected reference base {ref}: {state}")
        except Exception as error:          # the FASTA is optional
            say(f"  WARNING: reference FASTA not used ({error})")
            reference = {}
    else:
        say("Reference FASTA: none found (optional; the reference base is then checked in step 3\n"
            "  from the base most reads carry across all normals)")

    # counts made with other settings, or from another BAM file than the table now lists, are redone
    settings_path = OUT / "TERT_pileup_settings.txt"
    settings = (f"{BUILD} {CHROM}:{WINDOW_START}-{WINDOW_END} min_mapq={MIN_MAPQ} min_baseq={MIN_BASEQ} "
                f"pair_level_counts=1 reference_fasta={fasta_path if reference else 'none'}")
    current_bam = {(r["cohort"], r["tumour"], tissue): (r.get(tissue + "_bam") or "").strip()
                   for r in table for tissue in ("tumour", "normal")}
    done = set()
    kept_counts, kept_log = [], []
    if args.resume and counts_path.exists() and log_path.exists():
        if not settings_path.exists() or settings_path.read_text().strip() != settings:
            say("Resume: the earlier counts were made with other settings; every BAM file is counted again.")
        else:
            for record in read_tsv_dicts(log_path):
                identity = (record["cohort"], record["tumour"], record["tissue"])
                if record["status"] == "ok" and current_bam.get(identity) == record["bam"]:
                    done.add(identity)
            kept_counts = [r for r in read_tsv_dicts(counts_path) if (r["cohort"], r["tumour"], r["tissue"]) in done]
            complete = Counter((r["cohort"], r["tumour"], r["tissue"]) for r in kept_counts)
            incomplete = {k for k in done if complete.get(k, 0) != WINDOW_END - WINDOW_START + 1}
            done -= incomplete
            kept_counts = [r for r in kept_counts if (r["cohort"], r["tumour"], r["tissue"]) in done]
            kept_log = [r for r in read_tsv_dicts(log_path) if (r["cohort"], r["tumour"], r["tissue"]) in done]
            say(f"Resuming: {len(done)} BAM files already counted are kept.")
    # the kept rows are written to new files first, so an interrupted start cannot lose them
    for path, columns, rows in ((counts_path, COUNT_COLUMNS, kept_counts), (log_path, LOG_COLUMNS, kept_log)):
        temporary = path.with_suffix(".tmp")
        with open(temporary, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, path)
    settings_path.write_text(settings + "\n")

    say(f"Window {CHROM}:{WINDOW_START:,}-{WINDOW_END:,} ({BUILD}); mapping quality >= {MIN_MAPQ}, "
        f"base quality >= {MIN_BASEQ}")
    started = time.time()
    n_ok = n_problem = 0
    with open(counts_path, "a", newline="") as counts_handle, open(log_path, "a", newline="") as log_handle:
        counts_writer = csv.DictWriter(counts_handle, fieldnames=COUNT_COLUMNS, delimiter="\t", lineterminator="\n")
        log_writer = csv.DictWriter(log_handle, fieldnames=LOG_COLUMNS, delimiter="\t", lineterminator="\n")
        jobs = [(r, tissue) for r in table for tissue in ("tumour", "normal")]
        for number, (record, tissue) in enumerate(jobs, 1):
            identity = (record["cohort"], record["tumour"], tissue)
            if identity in done:
                continue
            bam_path = (record.get(tissue + "_bam") or "").strip()
            log = {"cohort": record["cohort"], "tumour": record["tumour"], "tissue": tissue, "bam": bam_path,
                   "status": "", "reads_in_window": "", "duplicates_in_window": "", "note": ""}
            if not bam_path:
                log["status"] = "no_bam_listed"
            elif not os.path.exists(bam_path):
                log["status"] = "bam_not_found"
            else:
                try:
                    rows, n_reads, n_duplicates = count_window(pysam, bam_path, WINDOW_START, WINDOW_END)
                    counts_writer.writerows(
                        {"cohort": record["cohort"], "tumour": record["tumour"], "tissue": tissue,
                         "chrom": CHROM, "pos": pos, "ref_fasta": reference.get(pos, ""), **values}
                        for pos, values in rows.items())
                    log.update(status="ok", reads_in_window=n_reads, duplicates_in_window=n_duplicates)
                except Exception as error:
                    log.update(status="error", note=str(error).replace("\t", " ").replace("\n", " ")[:300])
            log_writer.writerow(log)
            counts_handle.flush()
            log_handle.flush()
            if log["status"] == "ok":
                n_ok += 1
            else:
                n_problem += 1
                say(f"  {record['tumour']} {tissue}: {log['status']} {log['note']}")
            if number % 50 == 0:
                say(f"  {number}/{len(jobs)} BAM files, {time.time() - started:.0f} s")
    if fasta is not None:
        fasta.close()
    say(f"\nCounted now: {n_ok} BAM files; kept from before: {len(done)}; not counted: {n_problem}")
    say(f"Written: {counts_path}\n         {log_path}")
    return n_problem


# ------------------------------------------------------------------------------------
# optional step: calls of the variant callers in the window (MAF)
# ------------------------------------------------------------------------------------
def step_maf(args):
    cohort_rows = read_cohort()
    key_to_patient = {(r["cohort"], r["key"]): r["tumour"] for r in cohort_rows}
    calls, seen = [], []
    for cohort in COHORTS:
        files = sorted({f for pattern in MAF_GLOBS.get(cohort, []) for f in glob.glob(pattern)})
        say(f"{cohort}: {len(files)} MAF file(s)")
        tumours = Counter()
        for path in files:
            opener = gzip.open if path.endswith(".gz") else open
            with opener(path, "rt") as handle:
                header = None
                for line in handle:
                    if line.startswith("#"):
                        continue
                    fields = line.rstrip("\n").split("\t")
                    if header is None:
                        header = {name: i for i, name in enumerate(fields)}
                        needed = ["Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2",
                                  "Tumor_Sample_Barcode", "Variant_Classification", "Variant_Type"]
                        absent = [n for n in needed if n not in header]
                        if absent:
                            sys.exit(f"ERROR: {path}: MAF columns missing: {absent}")
                        continue
                    barcode = fields[header["Tumor_Sample_Barcode"]]
                    tumours[barcode] += 1
                    if fields[header["Chromosome"]] not in (CHROM, CHROM.replace("chr", "")):
                        continue
                    try:
                        pos = int(fields[header["Start_Position"]])
                    except ValueError:
                        continue
                    if WINDOW_START <= pos <= WINDOW_END:
                        calls.append({
                            "cohort": cohort, "tumour_in_maf": barcode,
                            "tumour": key_to_patient.get((cohort, id_key(barcode)), ""),
                            "chrom": CHROM, "pos": pos,
                            "ref": fields[header["Reference_Allele"]], "alt": fields[header["Tumor_Seq_Allele2"]],
                            "variant_type": fields[header["Variant_Type"]],
                            "variant_classification": fields[header["Variant_Classification"]],
                            "maf_file": os.path.basename(path),
                        })
        for barcode, n in sorted(tumours.items()):
            seen.append({"cohort": cohort, "tumour_in_maf": barcode,
                         "tumour": key_to_patient.get((cohort, id_key(barcode)), ""), "maf_rows": n})
        in_cohort = {s["tumour"] for s in seen if s["cohort"] == cohort and s["tumour"]}
        total = sum(1 for r in cohort_rows if r["cohort"] == cohort)
        say(f"   tumours in the MAF: {len(tumours)}; of the current cohort: {len(in_cohort)} of {total}")
    IN.mkdir(exist_ok=True)
    for path, rows, columns in (
        (Path(INPUT["maf_window_calls"]), calls,
         ["cohort", "tumour", "tumour_in_maf", "chrom", "pos", "ref", "alt", "variant_type",
          "variant_classification", "maf_file"]),
        (Path(INPUT["maf_tumours_seen"]), seen, ["cohort", "tumour", "tumour_in_maf", "maf_rows"]),
    ):
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        say(f"Written: {path}  ({len(rows)} rows)")
    return 0


# ------------------------------------------------------------------------------------
# step 3: callability, calls, frequencies
# ------------------------------------------------------------------------------------
def load_segments(segment_dir, patient):
    """ASCAT segments of one tumour (columns lower case, chr without 'chr'), or None."""
    import pandas as pd
    path = None
    for variant in id_variants(patient):
        for suffix in (".segments.txt", "_tumor.segments.txt"):
            candidate = Path(segment_dir) / (variant + suffix)
            if candidate.exists():
                path = candidate
                break
        if path:
            break
    if path is None:
        return None
    data = pd.read_csv(path, sep="\t", dtype={"chr": str})
    data.columns = [c.lower() for c in data.columns]
    data["chr"] = data["chr"].str.replace("chr", "", case=False)
    return data


def autosomal_ploidy(segments):
    """Length-weighted mean total copy number over chromosomes 1-22, or None."""
    if segments is None:
        return None
    auto = segments[segments["chr"].isin([str(i) for i in range(1, 23)])]
    length = auto["endpos"] - auto["startpos"] + 1
    if auto.empty or length.sum() <= 0:
        return None
    return float(((auto["nmajor"] + auto["nminor"]) * length).sum() / length.sum())


def local_copy_number(segments, pos):
    """ASCAT (nMajor, nMinor, source) at chr5:pos; source = segment / nearest_segment / missing."""
    if segments is None:
        return None, None, "no_segment_file"
    data = segments[segments["chr"] == CHROM.replace("chr", "")]
    if data.empty:
        return None, None, "no_chr5_segment"
    inside = data[(data["startpos"] <= pos) & (data["endpos"] >= pos)]
    if not inside.empty:
        row = inside.iloc[0]
        return int(row["nmajor"]), int(row["nminor"]), "segment"
    distance = (data["startpos"] - pos).clip(lower=0) + (pos - data["endpos"]).clip(lower=0)
    nearest = distance.idxmin()
    if distance.loc[nearest] <= NEAREST_SEGMENT_MAX_BP:
        row = data.loc[nearest]
        return int(row["nmajor"]), int(row["nminor"]), "nearest_segment"
    return None, None, "no_segment_near_hotspot"


def exact_interval(k, n, level=0.95):
    from scipy.stats import beta
    if n == 0:
        return float("nan"), float("nan")
    a = (1 - level) / 2
    low = 0.0 if k == 0 else float(beta.ppf(a, k, n - k + 1))
    high = 1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k))
    return low, high


def classify(t, n, alt_base, expected_vaf, power):
    """Status and reason for one tumour and one allele. t, n: count rows (dict) or None."""
    if t is None:
        return "not_evaluable", "no tumour read counts"
    depth = t["depth_used"]
    alt = t[alt_base]
    vaf = alt / depth if depth else 0.0
    normal_ok = n is not None and n["depth_used"] >= MIN_NORMAL_DEPTH
    normal_alt = n[alt_base] if n is not None else None
    if alt >= MIN_ALT_READS and vaf >= MIN_VAF:
        if n is None:
            return "uncertain", "mutant reads in the tumour, no normal read counts"
        if normal_alt > MAX_NORMAL_ALT:
            return "uncertain", f"mutant reads in the tumour, but also {normal_alt} in the normal"
        if not normal_ok:
            return "uncertain", f"mutant reads in the tumour, normal depth {n['depth_used']} < {MIN_NORMAL_DEPTH}"
        return "mutant", ""
    if alt > 0:
        return "uncertain", f"{alt} mutant read pair(s), VAF {vaf:.3f}: below the calling threshold"
    if expected_vaf is None or power is None:
        return "not_evaluable", "no purity or copy number for the power calculation"
    if power >= MIN_POWER:
        return "wild_type", ""
    return "not_evaluable", f"no mutant read, power {power:.2f} < {MIN_POWER} at depth {depth}"


def step_call(args):
    import numpy as np
    import pandas as pd
    from scipy.stats import binom

    print_inputs(["profile_TW", "profile_TCGA", "profile_Mutographs",
                  "segments_TW", "segments_TCGA", "segments_Mutographs", "maf_window_calls"])
    counts_path = OUT / "TERT_pileup_counts.tsv"
    if not counts_path.exists():
        sys.exit(f"ERROR: {counts_path} not found. Run  python tert_promoter.py pileup  first.")
    cohort = pd.DataFrame(read_cohort())
    counts = pd.read_csv(counts_path, sep="\t", dtype={"tumour": str, "ref_fasta": str}, keep_default_na=False,
                         na_values=[""])
    numeric = ["pos", "depth_all", "depth_used", "DEL", "low_mapq", "low_baseq", "mate_discordant"] + BASES + \
              [b + "_fwd" for b in BASES]
    counts[numeric] = counts[numeric].apply(pd.to_numeric)
    counts = counts[counts["tumour"].isin(set(cohort["tumour"]))]
    lookup = {(r.cohort, r.tumour, r.tissue, int(r.pos)): r._asdict() for r in counts.itertuples(index=False)}
    have = {(c, t, tissue) for (c, t, tissue, _) in lookup}

    checks = []
    # reference base: FASTA if step 2 had one, and the base most normal reads carry
    normals = counts[counts["tissue"] == "normal"]
    for key, pos, ref, alt, label, _ in HOTSPOTS:
        at = normals[normals["pos"] == pos]
        pooled = {b: int(at[b].sum()) for b in BASES}
        majority = max(pooled, key=pooled.get) if sum(pooled.values()) else ""
        fasta_bases = sorted(set(counts.loc[counts["pos"] == pos, "ref_fasta"].dropna()) - {""})
        checks.append({"check": f"reference base at {label} ({CHROM}:{pos})", "expected": ref,
                       "found": f"normals: {majority or 'no reads'}"
                                + (f"; FASTA: {'/'.join(fasta_bases)}" if fasta_bases else "; FASTA: not read"),
                       "ok": (majority == ref or not majority) and (not fasta_bases or fasta_bases == [ref])})

    maf_calls = maf_seen = None
    if Path(INPUT["maf_window_calls"]).exists() and Path(INPUT["maf_tumours_seen"]).exists():
        maf_calls = pd.read_csv(INPUT["maf_window_calls"], sep="\t", dtype=str, keep_default_na=False)
        maf_seen = pd.read_csv(INPUT["maf_tumours_seen"], sep="\t", dtype=str, keep_default_na=False)
        maf_set = {(r.cohort, r.tumour, int(r.pos), r.ref, r.alt) for r in maf_calls.itertuples(index=False)}
        maf_tumours = {(r.cohort, r.tumour) for r in maf_seen.itertuples(index=False) if r.tumour}

    long_rows, wide_rows = [], []
    for record in cohort.itertuples(index=False):
        purity = pd.to_numeric(pd.Series([record.purity]), errors="coerce").iloc[0]
        if not (np.isfinite(purity) and 0 < purity <= 1):
            purity = np.nan
        wide = {"cohort": record.cohort, "tumour": record.tumour, "group": record.group, "purity": purity,
                "tumour_counts": (record.cohort, record.tumour, "tumour") in have,
                "normal_counts": (record.cohort, record.tumour, "normal") in have}
        status_by_key, power_ok_by_key = {}, {}
        segments = load_segments(INPUT["segments_" + record.cohort], record.tumour)
        ploidy = autosomal_ploidy(segments)
        wide["ploidy"] = None if ploidy is None else round(ploidy, 3)
        for key, pos, ref, alt, label, in_combined in HOTSPOTS:
            t = lookup.get((record.cohort, record.tumour, "tumour", pos))
            n = lookup.get((record.cohort, record.tumour, "normal", pos))
            n_major, n_minor, cn_source = local_copy_number(segments, pos)
            total_cn = None if n_major is None else n_major + n_minor
            cn_for_power = total_cn
            if CAP_LOCAL_COPY_NUMBER_AT_PLOIDY and total_cn is not None and ploidy is not None:
                cn_for_power = min(total_cn, max(2, int(round(ploidy))))
            expected_vaf = power = None
            if t is not None and total_cn is not None and np.isfinite(purity):
                if total_cn == 0:
                    cn_source += ";homozygous_deletion"
                else:
                    expected_vaf = purity / (purity * cn_for_power + 2 * (1 - purity))
                    depth = int(t["depth_used"])
                    # read pairs needed for a mutant call at this depth (count and VAF threshold)
                    needed = max(MIN_ALT_READS, int(np.ceil(MIN_VAF * depth - 1e-9)))
                    power = float(binom.sf(needed - 1, depth, expected_vaf))
            status, reason = classify(t, n, alt, expected_vaf, power)
            power_ok = bool(power is not None and power >= MIN_POWER)
            status_by_key[key] = status
            power_ok_by_key[key] = power_ok
            other = []
            if t is not None:
                for base in BASES:
                    if base not in (ref, alt) and t[base] >= MIN_ALT_READS and t[base] / max(t["depth_used"], 1) >= MIN_VAF:
                        normal_n = n[base] if n is not None else "NA"
                        other.append(f"{ref}>{base}:{t[base]}/{t['depth_used']} (normal {normal_n})")
            row = {
                "cohort": record.cohort, "tumour": record.tumour, "group": record.group,
                "hotspot": key, "chrom": CHROM, "pos": pos, "ref": ref, "alt": alt,
                "status": status, "reason": reason,
                "tumour_depth_all": None if t is None else t["depth_all"],
                "tumour_depth": None if t is None else t["depth_used"],
                "tumour_ref_reads": None if t is None else t[ref],
                "tumour_alt_reads": None if t is None else t[alt],
                "tumour_vaf": None if t is None or not t["depth_used"] else round(t[alt] / t["depth_used"], 4),
                "tumour_alt_forward": None if t is None else t[alt + "_fwd"],
                "tumour_alt_reverse": None if t is None else t[alt] - t[alt + "_fwd"],
                "tumour_low_mapq_pairs": None if t is None else t["low_mapq"],
                "normal_depth": None if n is None else n["depth_used"],
                "normal_alt_reads": None if n is None else n[alt],
                "purity": purity, "nMajor": n_major, "nMinor": n_minor, "copy_number_source": cn_source,
                "ploidy": None if ploidy is None else round(ploidy, 3), "copy_number_used_for_power": cn_for_power,
                "expected_vaf": None if expected_vaf is None else round(expected_vaf, 4),
                "power": None if power is None else round(power, 4),
                "power_ok": power_ok,
                "other_allele_at_position": "; ".join(other),
            }
            if maf_calls is not None:
                if (record.cohort, record.tumour) not in maf_tumours:
                    row["variant_caller_call"] = "tumour_not_in_MAF"
                else:
                    row["variant_caller_call"] = "yes" if (record.cohort, record.tumour, pos, ref, alt) in maf_set else "no"
            long_rows.append(row)
            wide[key + "_status"] = status
            wide[key + "_power_ok"] = power_ok
            wide[key + "_alt/depth"] = "" if t is None else f"{t[alt]}/{t['depth_used']}"
            wide[key + "_normal_alt/depth"] = "" if n is None else f"{n[alt]}/{n['depth_used']}"
        primary = [status_by_key[k] for k, *_rest, in_c in HOTSPOTS if in_c]
        if "mutant" in primary:
            combined = "mutant"
        elif all(s == "wild_type" for s in primary):
            combined = "wild_type"
        elif "uncertain" in primary:
            combined = "uncertain"
        else:
            combined = "not_evaluable"
        wide["C228T_or_C250T_status"] = combined
        wide["C228T_or_C250T_power_ok"] = all(power_ok_by_key[k] for k, *_rest, in_c in HOTSPOTS if in_c)
        wide_rows.append(wide)

    long = pd.DataFrame(long_rows)
    wide = pd.DataFrame(wide_rows)

    # group frequencies
    summary_rows = []
    endpoints = [(k, long[long["hotspot"] == k].set_index("tumour")["status"],
                  long[long["hotspot"] == k].set_index("tumour")["power_ok"], label) for k, _, _, _, label, _ in HOTSPOTS]
    endpoints.insert(2, ("C228T_or_C250T", wide.set_index("tumour")["C228T_or_C250T_status"],
                         wide.set_index("tumour")["C228T_or_C250T_power_ok"], "C228T or C250T"))
    group_of_tumour = wide.set_index("tumour")["group"]
    group_names = [g for g in GROUPS + sorted(set(group_of_tumour) - set(GROUPS)) if (group_of_tumour == g).any()]
    for key, status, power_ok, label in endpoints:
        for group in group_names + ["All"]:
            members = group_of_tumour.index if group == "All" else group_of_tumour.index[group_of_tumour == group]
            s = status.reindex(members)
            ok = power_ok.reindex(members).astype(bool)
            mutant, wild = int(((s == "mutant") & ok).sum()), int((s == "wild_type").sum())
            mutant_low_power = int(((s == "mutant") & ~ok).sum())
            evaluable = mutant + wild
            low, high = exact_interval(mutant, evaluable)
            all_mutant = mutant + mutant_low_power
            summary_rows.append({
                "endpoint": label, "group": group, "tumours": len(members),
                "mutant": mutant, "wild_type": wild, "evaluable": evaluable,
                "prevalence_pct": round(100 * mutant / evaluable, 1) if evaluable else None,
                "ci95_low_pct": round(100 * low, 1) if evaluable else None,
                "ci95_high_pct": round(100 * high, 1) if evaluable else None,
                "mutant_with_low_power_not_counted": mutant_low_power,
                "uncertain": int((s == "uncertain").sum()), "not_evaluable": int((s == "not_evaluable").sum()),
                "prevalence_all_mutant_calls_pct": round(100 * all_mutant / (all_mutant + wild), 1) if all_mutant + wild else None,
            })
    summary = pd.DataFrame(summary_rows)

    # locus depth / callability by group
    depth_rows = []
    for key, pos, ref, alt, label, _ in HOTSPOTS:
        sub = long[long["hotspot"] == key]
        for group in group_names:
            g = sub[sub["group"] == group]
            t_depth = pd.to_numeric(g["tumour_depth"], errors="coerce").dropna()
            t_all = pd.to_numeric(g["tumour_depth_all"], errors="coerce").dropna()
            n_depth = pd.to_numeric(g["normal_depth"], errors="coerce").dropna()
            power = pd.to_numeric(g["power"], errors="coerce").dropna()
            low_mapq = pd.to_numeric(g["tumour_low_mapq_pairs"], errors="coerce").dropna()
            depth_rows.append({
                "hotspot": label, "group": group, "tumours": len(g),
                "tumours_with_tumour_counts": len(t_depth), "tumours_with_normal_counts": len(n_depth),
                "tumour_depth_median": t_depth.median() if len(t_depth) else None,
                "tumour_depth_min": t_depth.min() if len(t_depth) else None,
                "tumour_depth_before_quality_filters_median": t_all.median() if len(t_all) else None,
                "tumour_pairs_low_mapq_pct": round(100 * low_mapq.sum() / t_all.sum(), 1) if len(t_all) and t_all.sum() else None,
                "normal_depth_median": n_depth.median() if len(n_depth) else None,
                "normal_depth_below_minimum": int((n_depth < MIN_NORMAL_DEPTH).sum()),
                "power_median": round(power.median(), 3) if len(power) else None,
                "power_below_minimum": int((power < MIN_POWER).sum()),
            })
    depth_table = pd.DataFrame(depth_rows)

    # other positions of the window with a tumour-only allele
    tumour_rows = counts[counts["tissue"] == "tumour"]
    pooled_normal = normals.groupby("pos")[BASES].sum()
    # error rate of every base at every position in the normals of one cohort taken together
    cohort_normal = normals.groupby(["cohort", "pos"])[BASES + ["depth_used"]].sum()
    n_tests = (WINDOW_END - WINDOW_START + 1) * 3 * max(1, tumour_rows["tumour"].nunique())
    p_cutoff = BACKGROUND_ALPHA / n_tests
    window_rows = []
    hotspot_alleles = {(pos, alt) for _, pos, _, alt, _, _ in HOTSPOTS}
    for r in tumour_rows.itertuples(index=False):
        pos = int(r.pos)
        if pos not in pooled_normal.index or pooled_normal.loc[pos].sum() == 0:
            continue
        ref = pooled_normal.loc[pos].idxmax()
        n = lookup.get((r.cohort, r.tumour, "normal", pos))
        for base in BASES:
            count = getattr(r, base)
            if base == ref or (pos, base) in hotspot_alleles:
                continue
            if count >= MIN_ALT_READS and r.depth_used and count / r.depth_used >= MIN_VAF:
                normal_alt = None if n is None else n[base]
                if normal_alt is not None and normal_alt > MAX_NORMAL_ALT:
                    continue
                if (r.cohort, pos) in cohort_normal.index and cohort_normal.loc[(r.cohort, pos), "depth_used"] > 0:
                    row = cohort_normal.loc[(r.cohort, pos)]
                    background = float(row[base] / row["depth_used"])
                    background_reads = f"{int(row[base])}/{int(row['depth_used'])}"
                else:
                    background, background_reads = float("nan"), "no normal reads"
                rate = max(BACKGROUND_MIN_RATE, background) if np.isfinite(background) else BACKGROUND_MIN_RATE
                p_value = float(binom.sf(count - 1, int(r.depth_used), rate))
                window_rows.append({"cohort": r.cohort, "tumour": r.tumour, "chrom": CHROM, "pos": pos,
                                    "ref_majority_in_normals": ref, "alt": base, "tumour_alt_reads": count,
                                    "tumour_depth": r.depth_used, "tumour_vaf": round(count / r.depth_used, 4),
                                    "normal_alt_reads": normal_alt,
                                    "normal_depth": None if n is None else n["depth_used"],
                                    "cohort_normals_alt/depth": background_reads,
                                    "cohort_normals_rate": round(background, 5) if np.isfinite(background) else None,
                                    "p_above_background": p_value,
                                    "above_background": bool(p_value < p_cutoff)})
    window_columns = ["cohort", "tumour", "chrom", "pos", "ref_majority_in_normals", "alt", "tumour_alt_reads",
                      "tumour_depth", "tumour_vaf", "normal_alt_reads", "normal_depth", "cohort_normals_alt/depth",
                      "cohort_normals_rate", "p_above_background", "above_background"]
    window_all = pd.DataFrame(window_rows, columns=window_columns)
    window = window_all[window_all["above_background"].astype(bool)].drop(columns="above_background")
    window_removed = window_all[~window_all["above_background"].astype(bool)].drop(columns="above_background")

    OUT.mkdir(exist_ok=True)
    long.to_csv(OUT / "TERT_calls_per_hotspot.tsv", sep="\t", index=False, na_rep="NA")
    wide.to_csv(OUT / "TERT_calls_per_tumour.tsv", sep="\t", index=False, na_rep="NA")
    summary.to_csv(OUT / "TERT_group_frequencies.tsv", sep="\t", index=False, na_rep="NA")
    depth_table.to_csv(OUT / "TERT_locus_depth_by_group.tsv", sep="\t", index=False, na_rep="NA")
    window.to_csv(OUT / "TERT_window_other_candidates.tsv", sep="\t", index=False, na_rep="NA")
    window_removed.to_csv(OUT / "TERT_window_removed_as_background.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(checks).to_csv(OUT / "TERT_checks.tsv", sep="\t", index=False)

    lines = []
    lines.append("TERT promoter hotspots: read-level calls")
    lines.append(f"Run: {time.strftime('%Y-%m-%d %H:%M')}   window {CHROM}:{WINDOW_START:,}-{WINDOW_END:,} ({BUILD})")
    lines.append(f"Tumours in the cohort: {len(wide)} (" + ", ".join(
        f"{g} {int((wide['group'] == g).sum())}" for g in group_names) + ")")
    lines.append(f"Read counts available: tumour {int(wide['tumour_counts'].sum())}, "
                 f"matched normal {int(wide['normal_counts'].sum())}")
    lines.append(f"Rules: mutant = >= {MIN_ALT_READS} mutant read pairs, VAF >= {MIN_VAF}, normal depth >= "
                 f"{MIN_NORMAL_DEPTH} with <= {MAX_NORMAL_ALT} mutant pair; wild type = no mutant pair and power >= "
                 f"{MIN_POWER}; reads with mapping quality >= {MIN_MAPQ} and base quality >= {MIN_BASEQ}.")
    if CAP_LOCAL_COPY_NUMBER_AT_PLOIDY:
        capped = long[long["copy_number_used_for_power"] < long["nMajor"] + long["nMinor"]]
        lines.append(f"Power: local copy number capped at the tumour's ploidy (rounded, at least 2); "
                     f"this lowers the copy number used in {capped['tumour'].nunique()} tumours.")
    lines.append("")
    lines.append("Checks")
    for c in checks:
        lines.append(f"  {'ok ' if c['ok'] else 'FAIL'}  {c['check']}: expected {c['expected']}; {c['found']}")
    lines.append("")
    lines.append(f"Prevalence = mutant / evaluable, exact binomial 95% CI. Evaluable = mutant or wild type among the")
    lines.append(f"tumours with power >= {MIN_POWER} at the position (decided from depth, purity and copy number).")
    for label in summary["endpoint"].unique():
        lines.append(f"  {label}")
        for r in summary[summary["endpoint"] == label].itertuples(index=False):
            if r.evaluable:
                value = f"{r.mutant}/{r.evaluable} = {r.prevalence_pct}% ({r.ci95_low_pct}-{r.ci95_high_pct})"
            else:
                value = "no evaluable tumour"
            lines.append(f"    {r.group:<18} {value:<34} mutant with low power (not counted) "
                         f"{r.mutant_with_low_power_not_counted}, uncertain {r.uncertain}, "
                         f"not evaluable {r.not_evaluable}, tumours {r.tumours}")
    lines.append("")
    lines.append("Depth at the hotspots (read pairs after quality filters; median by group)")
    for r in depth_table.itertuples(index=False):
        lines.append(f"  {r.hotspot:<20} {r.group:<18} tumour {r.tumour_depth_median}, normal {r.normal_depth_median}, "
                     f"low mapping quality {r.tumour_pairs_low_mapq_pct}%, power < {MIN_POWER}: {r.power_below_minimum}")
    if maf_calls is not None:
        lines.append("")
        lines.append("Agreement with the variant callers (MAF), tumours that are in the MAF")
        for key, pos, ref, alt, label, _ in HOTSPOTS:
            sub = long[(long["hotspot"] == key) & (long["variant_caller_call"] != "tumour_not_in_MAF")]
            table = Counter(zip(sub["status"], sub["variant_caller_call"]))
            cells = ", ".join(f"{s} / caller {c}: {n}" for (s, c), n in sorted(table.items()))
            lines.append(f"  {label}: {cells if cells else 'no tumour in the MAF'}")
        outside = int((long.drop_duplicates('tumour')["variant_caller_call"] == "tumour_not_in_MAF").sum())
        lines.append(f"  tumours of the cohort that are not in the MAF: {outside}")
    lines.append("")
    with_other = long[long["other_allele_at_position"] != ""]
    lines.append(f"Another allele at a hotspot position (not counted as the hotspot mutation): {len(with_other)}")
    for r in with_other.itertuples(index=False):
        lines.append(f"  {r.tumour} ({r.group}) {r.hotspot} position: {r.other_allele_at_position}")
    lines.append("")
    lines.append("Error rate of the hotspot base changes in the normals of each cohort (mutant read pairs / read pairs)")
    for key, pos, ref, alt, label, _ in HOTSPOTS:
        cells = []
        for name in COHORTS:
            if (name, pos) in cohort_normal.index:
                row = cohort_normal.loc[(name, pos)]
                cells.append(f"{name} {int(row[alt])}/{int(row['depth_used'])}")
        lines.append(f"  {label:<20} " + ", ".join(cells))
    lines.append("")
    lines.append(f"Other base changes in the window (supplementary; not hotspot mutations): {len(window)} kept, "
                 f"{len(window_removed)} removed as cohort background (P cut-off {p_cutoff:.1e}).")
    if len(window):
        recurrent = window.groupby(["pos", "ref_majority_in_normals", "alt"]).size().sort_values(ascending=False)
        lines.append("  kept, by position: " + "; ".join(
            f"{CHROM}:{pos} {ref}>{alt} in {n}" for (pos, ref, alt), n in recurrent.items()))
    text = "\n".join(lines) + "\n"
    (OUT / "TERT_summary.txt").write_text(text)
    say("\n" + text)
    say("Written to " + str(OUT) + ":")
    for name in ("TERT_calls_per_hotspot.tsv", "TERT_calls_per_tumour.tsv", "TERT_group_frequencies.tsv",
                 "TERT_locus_depth_by_group.tsv", "TERT_window_other_candidates.tsv",
                 "TERT_window_removed_as_background.tsv", "TERT_checks.tsv", "TERT_summary.txt"):
        say("  " + name)
    if not all(c["ok"] for c in checks):
        say("\nCHECK FAILED: the reference base at a hotspot is not the expected one (see Checks above).\n"
            "The tables were written, but do not use them before this is understood.")
        return 1
    return 0


# ------------------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="TERT promoter hotspots: read counts, callability and calls")
    sub = parser.add_subparsers(dest="step", required=True)
    p = sub.add_parser("bamtable", help="step 1: find the BAM files -> bam_table.tsv")
    p.add_argument("--rebuild", action="store_true", help="search again, do not keep the paths of an existing table")
    p.add_argument("--refresh-inputs", action="store_true", help="first copy profiles and segments from the project (Mac)")
    p = sub.add_parser("pileup", help="step 2: read counts at the promoter (pysam)")
    p.add_argument("--resume", action="store_true", help="keep the BAM files already counted")
    p = sub.add_parser("call", help="step 3: callability, calls and frequencies")
    p.add_argument("--refresh-inputs", action="store_true", help="first copy profiles and segments from the project (Mac)")
    p = sub.add_parser("maf", help="optional: calls of the variant callers in the window, from MAF files")
    p.add_argument("--refresh-inputs", action="store_true", help="first copy profiles and segments from the project (Mac)")
    args = parser.parse_args()
    if getattr(args, "refresh_inputs", False):
        refresh_inputs()
    if args.step == "bamtable":
        print_inputs(["profile_TW", "profile_TCGA", "profile_Mutographs", "id_conversion", "bam_table"])
        step_bamtable(args)
        return 0
    if args.step == "pileup":
        print_inputs(["bam_table"])
        step_pileup(args)
        return 0
    if args.step == "maf":
        print_inputs(["profile_TW", "profile_TCGA", "profile_Mutographs"])
        return step_maf(args)
    return step_call(args)


if __name__ == "__main__":
    sys.exit(main())
