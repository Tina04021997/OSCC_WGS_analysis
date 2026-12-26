#!/usr/bin/env python3
"""FAT1 robustness audit.

Run in this folder:
    python fat1_robustness_audit.py                    # reads the files listed under INPUT FILES
    python fat1_robustness_audit.py --refresh-inputs   # first copies them again from ORIGIN (workstation)

Everything the script reads is listed once, under INPUT FILES below. The default
is the copy in ./inputs, so the folder runs on its own; to run somewhere else
(the cluster) either copy the folder with ./inputs, or change the paths in INPUT.

Outputs (./out):
  FAT1_audit_A1_patient_evidence.tsv     one row per tumour: mutations, read counts, copy number,
                                         LOH extent on 4q, SVs, call before / after, confidence, reason
  FAT1_audit_A2_transitions.tsv          tumours whose call changed or is unresolved, with the reason
  FAT1_audit_A3_sv_records.tsv           every FAT1 structural-variant record and how it was used
  FAT1_audit_A4_definition_summary.tsv   every definition by group: altered / evaluable, %, 95% CI
  FAT1_audit_A5_consistency_checks.tsv   transcript / build / segment checks
  FAT1_audit_B1_group_contrasts.tsv      TW chewers against never-chewers, TCGA, Mutographs
  FAT1_audit_B2_dose_models.tsv          Figure 6 dose trend and quid-year models
  FAT1_audit_B3_figure6_reproduction.tsv Figure 6 numbers recomputed from the tables it was drawn from
  FAT1_audit_summary.txt                 short summary and the decision-gate numbers

Models (unchanged; the code is taken from the two figures):
  group contrasts   Figure 2 design (oncoplot_one_hit.build_adjusted_design_matrix): Firth logistic
                    regression, age, sex, purity, ever/never smoking and drinking, primary site, stage;
                    P = penalized likelihood-ratio test, CI = Wald; sensitivity: + log10 mutation burden.
                    Two corrections are reported for every definition:
                      P_holm  Holm across the three contrasts of the definition (the correction of the
                              Figure 2 group tests: Holm within gene across the group pairs);
                      q       Benjamini-Hochberg across the eligible genes x 3 contrasts of a model (the
                              family of Extended Data 2F), with the FAT1 entry replaced by the
                              definition under test, so the family is the same for every definition.
  dose              Figure 6 models: dose group 0-3 as one ordinal term (panel b), and
                    log2 quid-years with log2 pack-years and log2 drinks/week in one model (panel c);
                    sensitivity: + log2 mutation burden. q (panel c only, as in the figure) =
                    Benjamini-Hochberg across the panel c features, FAT1 entry replaced.
"""
from __future__ import annotations

import argparse
import importlib.util
import re
import shutil
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
IN = HERE / "inputs"
OUT = HERE / "out"

# ====================================================================================
# INPUT FILES. Change a path here to read a file from somewhere else (for example on
# the cluster). Folders of segments hold one file per tumour, named as in the QC_ascat_file
# column of the status tables (<sample>.segments.txt or <sample>_tumor.segments.txt;
# columns sample, chr, startpos, endpos, nMajor, nMinor).
# ====================================================================================
INPUT = {
    # driver-status tables written by Figure2/oscc_driver_status.py (current rule + *_original_rule columns)
    "status_TW":          IN / "driver_status/TW_TSG_oncogene_status.csv",
    "status_TCGA":        IN / "driver_status/TCGA_TSG_oncogene_status.csv",
    "status_Mutographs":  IN / "driver_status/Mutograph_TSG_oncogene_status.csv",
    # clinical profiles read by main Figure 2
    "profile_TW":         IN / "profile_TW_OSCC.txt",
    "profile_TCGA":       IN / "profile_TCGA_OSCC.txt",
    "profile_Mutographs": IN / "profile_Mutograph_OSCC.txt",
    # ASCAT allele-specific segments (folders)
    "segments_TW":         IN / "ASCAT_segments/TW_OSCC",
    "segments_TCGA":       IN / "ASCAT_segments/TCGA_OSCC",
    "segments_Mutographs": IN / "ASCAT_segments/Mutograph_OSCC",
    # code of main Figure 2 (patient table, one-hit calls, design matrix, Firth fit)
    "figure2_module":     IN / "oncoplot_one_hit.py",
    "oncoplot_module":    IN / "oncoplot_TSG_oncogene_seperated_ver.py",
    "figure2_gene_order": IN / "OSCC_Figure2.main.gene_order.tsv",          # eligible genes = the test family
    # Figure 6 (dose): its TW profile, the status table it was drawn from, its focal peaks and two output tables
    "figure6_profile_TW":         IN / "figure6/profile_TW_OSCC.txt",
    "figure6_status_TW_earlier":  IN / "figure6/TW_TSG_oncogene_status.figure6_copy.csv",
    "figure6_focal_peaks":        IN / "figure6/OSCC_patient_focal_peak_calls.csv",
    "figure6_panel_c_reference":  IN / "figure6/Figure6_panel_c_exposures.csv",
    "figure6_pairwise_reference": IN / "figure6/Figure6_pairwise_dose_tests.csv",
}

# Where the copies in ./inputs come from (only used by --refresh-inputs, on the workstation).
PROJECT = HERE.parents[2]          # project root
_F6 = PROJECT / "Figure2/FAT1_robustness_audit/inputs/figure6"   # tables of the dose figure (B2, B3 only)
ORIGIN = {
    "status_TW":          PROJECT / "Figures/inputs/driver_status/TW_TSG_oncogene_status.csv",
    "status_TCGA":        PROJECT / "Figures/inputs/driver_status/TCGA_TSG_oncogene_status.csv",
    "status_Mutographs":  PROJECT / "Figures/inputs/driver_status/Mutograph_TSG_oncogene_status.csv",
    "profile_TW":         PROJECT / "Figures/inputs/profiles/profile_TW_OSCC.txt",
    "profile_TCGA":       PROJECT / "Figures/inputs/profiles/profile_TCGA_OSCC.txt",
    "profile_Mutographs": PROJECT / "Figures/inputs/profiles/profile_Mutograph_OSCC.txt",
    "segments_TW":         PROJECT / "CN_signature/TW_OSCC/ASCAT_segments",
    "segments_TCGA":       PROJECT / "CN_signature/TCGA_OSCC/ASCAT_segments",
    "segments_Mutographs": PROJECT / "CN_signature/Mutograph_OSCC/ASCAT_segments",
    "figure2_module":     PROJECT / "Figures/modules/driver_landscape/oncoplot_one_hit.py",
    "oncoplot_module":    PROJECT / "Figures/modules/driver_landscape/oncoplot_TSG_oncogene_seperated_ver.py",
    "figure2_gene_order": PROJECT / "Figures/modules/driver_landscape/out/OSCC_Figure2.main.gene_order.tsv",
    "figure6_profile_TW":         _F6 / "profile_TW_OSCC.txt",
    "figure6_status_TW_earlier":  _F6 / "TW_TSG_oncogene_status.figure6_copy.csv",
    "figure6_focal_peaks":        _F6 / "OSCC_patient_focal_peak_calls.csv",
    "figure6_panel_c_reference":  _F6 / "Figure6_panel_c_exposures.csv",
    "figure6_pairwise_reference": _F6 / "Figure6_pairwise_dose_tests.csv",
}

# ====================================================================================
# SETTINGS
# ====================================================================================
GENE = "FAT1"
COHORTS = ["TW", "TCGA", "Mutographs"]
GROUPS = ["TW chewers", "TW never-chewers", "TCGA", "Mutographs"]
REFERENCE_GROUP = "TW chewers"                    # contrasts: this group against each of the others
BUILD = "GRCh38"
CHR4_LENGTH = {"GRCh38": 190_214_555, "GRCh37": 191_154_276}
# 4q starts after the centromere. In the segment files the last SNP position before the
# centromere is 49,076,474 and the first after it 51,816,194 (GRCh38).
CHR4_P_END, CHR4_Q_START = 49_100_000, 51_800_000
# Extent of the LOH at FAT1 (description only; no class is excluded from any call):
ARM_LEVEL_FRACTION = 0.50                         # arm-level: at least this share of 4q at nMinor = 0 (need not be one run)
FOCAL_MAX_BP = 3_000_000                          # otherwise focal if the LOH run at FAT1 is shorter than this, else sub-arm
WHOLE_CHROMOSOME_FRACTION = 0.90                  # chr4_whole_LOH = 1: at least this share of 4p and of 4q at nMinor = 0
SPARSE_EVENTS = 5                                 # fewer altered or unaltered tumours than this in a group: sparse
ALPHA = 0.05
# P values for trend used as starting points (mutation only; LOH)
REPORTED_STARTING_POINTS = {"mutation": 0.02, "loh_any_cds": 0.01}

MODEL_COLUMNS = ["Age", "Sex", "Tumor_purity", "Smoking", "Alcohol", "Primary_site", "Tumor_stage"]

# definition key, label, what it is compared with ("pair": earlier / revised)
DEFINITIONS = [
    ("mutation",              "Qualifying mutation (with or without a second event)", "unchanged by the audit"),
    ("one_hit",               "Any qualifying one-hit alteration (Fig. 2a definition)", "unchanged by the audit"),
    ("one_hit_fig6",          "Mutation or functional call (Fig. 6b definition), current rule", "revised"),
    ("one_hit_fig6_earlier",  "Mutation or functional call (Fig. 6b definition), earlier rule", "earlier"),
    ("loh_any_cds",           "LOH at any coding base (earlier extent definition; Fig. 6 'FAT1 LOH')", "earlier"),
    ("loh_cds50",             "LOH over at least 50% of the coding sequence (current base counts)", "revised extent"),
    ("loh_cds100",            "LOH over 100% of the coding sequence (current base counts)", "revised extent"),
    ("loh_isolated",          "LOH at any coding base and no other FAT1 event (isolated LOH)", "descriptive"),
    ("functional_earlier",    "Functional inactivation, rule before the audit", "earlier"),
    ("functional",            "Functional inactivation, current rule (loss at the variant)", "revised"),
    ("functional_anyCDS",     "Functional inactivation, loss at any coding base", "sensitivity"),
    ("functional_CDS50",      "Functional inactivation, loss over at least 50% of the coding sequence", "sensitivity"),
    ("functional_CDS100",     "Functional inactivation, loss over 100% of the coding sequence", "sensitivity"),
    ("functional_whole_homdel_only", "Functional inactivation, partial homozygous deletion not counted", "sensitivity"),
    ("functional_no_boundary_SV",    "Functional inactivation, SV at an LOH boundary not counted", "sensitivity"),
    ("functional_confirmed",  "Functional inactivation, observed or confirmed calls only", "revised, strict"),
    ("functional_inferred_uncertain", "Functional inactivation, inferred or uncertain calls only", "revised, unresolved"),
]
DEFINITION_LABEL = {key: label for key, label, _ in DEFINITIONS}
DEFINITION_VERSION = {key: version for key, _, version in DEFINITIONS}

MECHANISM_NAMES = {
    "LOSS_LOSS": "homozygous deletion (any coding base at zero copies)",
    "HOMDEL_WHOLE_CDS": "homozygous deletion, whole gene",
    "HOMDEL_PARTIAL_CDS": "homozygous deletion, partial",
    "LOSS_CDS_DISRUPTING_SV": "loss + coding SV",
    "LOSS_MUTATION": "loss + mutation",
    "GERMLINE_SOMATIC_MUTATION": "germline + somatic mutation",
    "GERMLINE_LOSS": "germline variant + loss",
}
MECHANISM_CLASS = {"LOSS_LOSS": "homdel", "HOMDEL_WHOLE_CDS": "homdel", "HOMDEL_PARTIAL_CDS": "homdel"}
CONFIDENCE_TEXT = {
    "ZERO_COPIES": "zero copies of coding sequence in the segments",
    "MUTANT_ON_ALL_RETAINED_COPIES": "mutation multiplicity equals the retained copies (read counts from the pileup)",
    "MUTANT_ON_ALL_RETAINED_COPIES_ESTIMATED_COUNTS": "mutation multiplicity equals the retained copies (read counts estimated from the caller)",
    "SV_READ_SUPPORT_NOT_EVALUATED": "loss + coding SV: whether the SV is on the retained allele is not evaluated",
    "MUTANT_NOT_ON_ALL_RETAINED_COPIES": "mutation multiplicity is below the retained copies (not on every retained copy)",
    "NOT_CONFIRMED_ESTIMATED_COUNTS": "estimated read counts do not confirm the mutation on every retained copy",
    "NO_READ_COUNTS": "no read counts for the mutation",
}


# ====================================================================================
# helpers
# ====================================================================================
def refresh_inputs() -> None:
    """Copy ORIGIN -> INPUT, only for INPUT paths inside ./inputs. A path that was changed to
    point somewhere else is the user's own data: it is never written to or deleted."""
    for key, target in INPUT.items():
        source = ORIGIN[key]
        if IN.resolve() not in target.resolve().parents:
            print(f"  not refreshed (path is outside ./inputs, left untouched): {key} = {target}")
            continue
        if not source.exists():
            raise FileNotFoundError(f"{key}: {source} not found")
        if source.resolve() == target.resolve():
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        if source.is_dir():
            if target.exists():
                shutil.rmtree(target)
            shutil.copytree(source, target, ignore=shutil.ignore_patterns(".*"))
        else:
            shutil.copy2(source, target)
    print(f"inputs copied to {IN}")


def check_inputs() -> list:
    lines, missing = [], []
    for key, path in INPUT.items():
        if not path.exists():
            missing.append(f"{key}: {path}")
            continue
        stamp = time.strftime("%Y-%m-%d %H:%M", time.localtime(path.stat().st_mtime))
        extra = f"{len(list(path.glob('*.segments.txt')))} segment files" if path.is_dir() else f"modified {stamp}"
        lines.append(f"  {key:28s} {path}  ({extra})")
    if missing:
        raise FileNotFoundError("input not found (edit INPUT at the top of the script, or run --refresh-inputs):\n  "
                                + "\n  ".join(missing))
    return lines


def entries(value) -> list:
    text = str(value)
    return [] if text in (".", "nan", "", "NONE") else text.split("|")


def field(text: str, name: str, default: str = ".") -> str:
    match = re.search(rf"(?:^|;){re.escape(name)}=([^;|]*)", str(text))
    return match.group(1) if match else default


def wilson(k: int, n: int):
    if n == 0:
        return np.nan, np.nan
    z = 1.959963984540054
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(0.0, centre - half), min(1.0, centre + half)


def holm(p_values):
    p = np.asarray(p_values, dtype=float)
    out = np.full(len(p), np.nan)
    ok = np.where(~np.isnan(p))[0]
    running = 0.0
    for rank, k in enumerate(ok[np.argsort(p[ok])]):
        running = max(running, min(1.0, (len(ok) - rank) * p[k]))
        out[k] = running
    return out


def benjamini_hochberg(p_values):
    p = np.asarray(p_values, dtype=float)
    q = np.full(len(p), np.nan)
    ok = np.where(~np.isnan(p))[0]
    if len(ok):
        order = ok[np.argsort(p[ok])]
        ranked = p[order] * len(ok) / np.arange(1, len(ok) + 1)
        q[order] = np.minimum(1.0, np.minimum.accumulate(ranked[::-1])[::-1])
    return q


# ====================================================================================
# patient table of main Figure 2 (same code as the figure)
# ====================================================================================
def load_figure2():
    spec = importlib.util.spec_from_file_location("oncoplot_one_hit", INPUT["figure2_module"])
    module = importlib.util.module_from_spec(spec)
    sys.modules["oncoplot_one_hit"] = module
    spec.loader.exec_module(module)
    onco = module.load_oncoplot_module(INPUT["oncoplot_module"])
    module.bind_oncoplot_names(onco)
    status = {c: INPUT[f"status_{c}"] for c in COHORTS}
    profile = {c: INPUT[f"profile_{c}"] for c in COHORTS}
    df, roles, genes, audit = module.assemble_one_hit_data(onco, status, profile, 1)
    df = module.add_evaluability_columns(df, roles, audit)
    df = df.reset_index(drop=True)
    df["group"] = [module.main_group_label(c, b) for c, b in zip(df["cohort"], df["Betel"])]
    order = pd.read_csv(INPUT["figure2_gene_order"], sep="\t")
    eligible = list(order.loc[order.tested_in_panel_d == 1, "gene"])
    for gene in eligible:
        n_now = int(df[f"__{gene}_summary"].notna().sum())
        n_main = int(order.set_index("gene").loc[gene, "altered_tumours"])
        if n_now != n_main:
            raise ValueError(f"{gene}: {n_now} altered tumours in the status tables, {n_main} in {INPUT['figure2_gene_order'].name}: "
                             "the status tables and the main Figure 2 table are not from the same run")
    if GENE not in eligible:
        raise ValueError(f"{GENE} is not among the eligible genes of main Figure 2")
    return df, module, onco, eligible


# ====================================================================================
# A. evidence per tumour
# ====================================================================================
def cds_intervals(text: str):
    out = []
    for part in str(text).split(","):
        chrom, span = part.split(":")
        start, end = span.split("-")
        out.append((chrom.replace("chr", ""), int(start), int(end)))       # 1-based, inclusive
    return out


def overlap(a_start, a_end, b_start, b_end) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def segment_file(folder: Path, sample: str, recorded: str) -> Path:
    names = [Path(str(recorded)).name, f"{sample}.segments.txt", f"{sample}_tumor.segments.txt"]
    for name in names:
        if name and (folder / name).exists():
            return folder / name
    raise FileNotFoundError(f"no segment file for {sample} in {folder} (tried {names})")


def chr4_metrics(path: Path, intervals) -> dict:
    """LOH (nMinor = 0, homozygous deletion included) at FAT1 and along chromosome 4."""
    seg = pd.read_csv(path, sep="\t")
    seg["chr"] = seg["chr"].astype(str).str.replace("chr", "", regex=False)
    seg = seg[seg["chr"] == "4"].sort_values("startpos").reset_index(drop=True)
    if seg.empty:
        raise ValueError(f"{path.name}: no chromosome 4 segments")
    start, end = seg["startpos"].to_numpy(int), seg["endpos"].to_numpy(int)
    major, minor = seg["nMajor"].to_numpy(int), seg["nMinor"].to_numpy(int)
    loh, homdel = minor == 0, (minor == 0) & (major == 0)
    cds_bp = sum(e - s + 1 for _, s, e in intervals)
    loh_bp = sum(overlap(s, e, start[i], end[i]) for _, s, e in intervals for i in np.where(loh)[0])
    homdel_bp = sum(overlap(s, e, start[i], end[i]) for _, s, e in intervals for i in np.where(homdel)[0])
    covered_bp = sum(overlap(s, e, start[i], end[i]) for _, s, e in intervals for i in range(len(seg)))
    gene_start, gene_end = min(s for _, s, _ in intervals), max(e for _, _, e in intervals)
    # runs of consecutive LOH segments (a stretch without segments between two LOH segments is bridged)
    runs, i = [], 0
    while i < len(seg):
        if loh[i]:
            j = i
            while j + 1 < len(seg) and loh[j + 1]:
                j += 1
            runs.append((int(start[i]), int(end[j])))
            i = j + 1
        else:
            i += 1
    at_gene = [r for r in runs if overlap(r[0], r[1], gene_start, gene_end) > 0]
    q_end = int(end.max())
    q_length = q_end - CHR4_Q_START + 1
    arm_bp = lambda lo, hi, flags: sum(overlap(start[k], end[k], lo, hi) for k in np.where(flags)[0])
    q_loh = arm_bp(CHR4_Q_START, q_end, loh) / max(1, arm_bp(CHR4_Q_START, q_end, np.ones(len(seg), bool)))
    p_all = arm_bp(1, CHR4_P_END, np.ones(len(seg), bool))
    p_loh = arm_bp(1, CHR4_P_END, loh) / p_all if p_all else np.nan
    out = {"segment_file": path.name, "chr4_last_segment_end": q_end, "CDS_bp": cds_bp, "CDS_bp_in_segments": covered_bp,
           "LOH_CDS_fraction_segments": round(loh_bp / cds_bp, 4), "homdel_CDS_fraction_segments": round(homdel_bp / cds_bp, 4),
           "fraction_4q_LOH": round(q_loh, 4), "fraction_4p_LOH": round(p_loh, 4) if np.isfinite(p_loh) else np.nan,
           "LOH_runs_at_FAT1": len(at_gene)}
    out["chr4_whole_LOH"] = int(np.isfinite(p_loh) and p_loh >= WHOLE_CHROMOSOME_FRACTION and q_loh >= WHOLE_CHROMOSOME_FRACTION)
    if not at_gene:
        out.update(LOH_run_start=np.nan, LOH_run_end=np.nan, LOH_run_Mb=np.nan, LOH_run_fraction_of_4q=np.nan,
                   LOH_run_reaches_4q_end=0, LOH_extent_class="no LOH at FAT1")
        return out
    run = max(at_gene, key=lambda r: r[1] - r[0])
    length = run[1] - run[0] + 1
    of_q = overlap(run[0], run[1], CHR4_Q_START, q_end) / q_length
    if q_loh >= ARM_LEVEL_FRACTION:              # share of 4q at nMinor = 0, whether or not it is one run
        extent = "arm-level"
    elif length < FOCAL_MAX_BP:
        extent = "focal"
    else:
        extent = "sub-arm"
    out.update(LOH_run_start=run[0], LOH_run_end=run[1], LOH_run_Mb=round(length / 1e6, 3),
               LOH_run_fraction_of_4q=round(of_q, 4), LOH_run_reaches_4q_end=int(run[1] >= q_end),
               LOH_extent_class=extent)
    return out


def mechanisms_of(status) -> tuple:
    tokens = str(status).split("+")
    if not tokens[0].startswith("INACTIVATED_"):
        return ()
    tokens[0] = tokens[0][len("INACTIVATED_"):]
    unknown = [t for t in tokens if t not in MECHANISM_NAMES]
    if unknown:
        raise ValueError(f"{GENE}: mechanism {unknown} in status {status} has no name in MECHANISM_NAMES")
    return tuple(tokens)


def mechanism_text(items) -> str:
    return " and ".join(MECHANISM_NAMES[t] for t in items) if items else "not called"


def transition_of(row) -> tuple:
    """(transition, reason) for the call of the earlier rule against the current call."""
    before, after = mechanisms_of(row[f"{GENE}_status_original_rule"]), mechanisms_of(row[f"{GENE}_status"])
    evidence = set(entries(row[f"{GENE}_evidence"]))
    cn = row[f"{GENE}_CN"]
    if before == after:
        return ("unchanged: not called" if not before else "unchanged: same call and mechanism"), "."
    if before and not after:
        if "MUTATION_OUTSIDE_LOH_SEGMENT" in evidence:
            loci = "; ".join(f"{e.split(';')[0]} copy number {field(e, 'locus_CN')} ({field(e, 'locus_state')})"
                             for e in entries(row[f"{GENE}_mutation_evidence"]))
            return "call removed", (f"the mutation lies outside the LOH segment ({loci}); LOH covers "
                                    f"{100 * float(field(cn, 'minor_zero_CDS_fraction', 'nan')):.0f}% of the coding sequence elsewhere, "
                                    "which the earlier rule accepted as the second hit")
        return "call removed", "see status and evidence columns"
    if after and not before:
        return "call added", "see status and evidence columns"
    classes_before = {MECHANISM_CLASS.get(t, t) for t in before}
    classes_after = {MECHANISM_CLASS.get(t, t) for t in after}
    if classes_after <= classes_before:
        parts = []
        if "HOMDEL_WHOLE_CDS" in after:
            parts.append("the deletion covers the whole coding sequence (whole-gene homozygous deletion)")
        if "HOMDEL_PARTIAL_CDS" in after:
            parts.append(f"zero copies over part of the coding sequence ({field(cn, 'homdel_CDS_intervals')} coding intervals; "
                         f"bp at zero copies, not at zero, without segment: {field(cn, 'homdel_CDS_bp')})")
        if "LOSS_CDS_DISRUPTING_SV" in before and "LOSS_CDS_DISRUPTING_SV" not in after:
            parts.append("the earlier rule also listed loss + coding SV; the deletion is reported alone (one mechanism per call)")
        return "same call: mechanism named more precisely", "; ".join(parts) or "."
    return "same call: different mechanism", "see status and evidence columns"


def resolution_of(row) -> tuple:
    """(resolution, reason): how well the current call, or a candidate that is not called, is resolved."""
    evidence = set(entries(row[f"{GENE}_evidence"]))
    confidence = str(row[f"{GENE}_confidence"])
    if int(row[f"{GENE}_inactivated"]) == 1:
        tier, _, code = confidence.partition(":")
        return tier.lower(), CONFIDENCE_TEXT.get(code, code)
    status_tokens = set(str(row[f"{GENE}_status"]).split("+"))
    if "MUTATION_OUTSIDE_LOH_SEGMENT" in evidence:
        return "not called: unresolved", "mutation and LOH in the same gene, but the mutation is outside the LOH segment"
    if "POSSIBLE_SOMATIC_MUTATION_MUTATION_UNPHASED" in evidence:
        return "not called: unresolved", "two qualifying mutations, neither in an LOH segment, phase unknown (possibly on the same allele)"
    if {"MUTATION_ONLY", "CDS_DISRUPTING_SV_ONLY"} <= status_tokens:
        return "not called: unresolved", "a mutation and a coding SV, no LOH that pairs with either, phase unknown"
    return "not called", "."


def build_evidence(df, module) -> tuple:
    """A1 (one row per tumour), A3 (SV records) and the 0/1 definition table (index = df.index)."""
    intervals = cds_intervals(df[f"{GENE}_CDS_intervals"].iloc[0])
    rows, sv_rows = [], []
    for idx, row in df.iterrows():
        cohort, sample = row["cohort"], row["sample"]
        seg = chr4_metrics(segment_file(INPUT[f"segments_{cohort}"], sample, row.get("QC_ascat_file", "")), intervals)
        cn = row[f"{GENE}_CN"]
        mutation_entries = entries(row[f"{GENE}_mutation"])
        evidence_entries = entries(row[f"{GENE}_mutation_evidence"])
        mutations = []
        for k, entry in enumerate(mutation_entries):
            match = re.match(r"^([A-Z_]+):([A-Za-z_]+):([^:]*):tx=([^@]+)@([^;]+)", entry)
            ev = evidence_entries[k] if k < len(evidence_entries) else ""
            if match and ev and not ev.startswith(match.group(5)):
                raise ValueError(f"{sample}: mutation and mutation_evidence entries are not in the same order")
            mutations.append({
                "variant": match.group(5) if match else entry, "class": match.group(2) if match else ".",
                "protein": match.group(3) if match else ".", "transcript": match.group(4) if match else ".",
                "locus_CN": field(ev, "locus_CN"), "locus_state": field(ev, "locus_state"),
                "t_alt": field(ev, "t_alt"), "t_depth": field(ev, "t_depth"), "VAF": field(ev, "VAF"),
                "read_source": field(ev, "read_source"), "multiplicity": field(ev, "multiplicity"),
                "retained": field(ev, "retained")})
        join = lambda name: " | ".join(str(m[name]) for m in mutations) or "."
        strict = module.parse_strict_svs(row[f"{GENE}_SV"])
        for entry in entries(row[f"{GENE}_SV"]):
            head = entry.split(";")[0].split(":")
            kind, sv_type = head[0], head[1] if len(head) > 1 else "."
            is_strict = bool(module.parse_strict_svs(entry))
            sv_rows.append({
                "cohort": cohort, "sample": sample, "group": row["group"], "SV_class": kind, "SV_type": sv_type,
                "breakpoints": ":".join(head[2:]), "precision": entry.split(";")[1] if ";" in entry else ".",
                "breakend_region": field(entry, "consequence=breakend_region", field(entry, "breakend_region")),
                "CDS_overlap_bp": field(entry, "interval_CDS_overlap_bp"), "read_support": field(entry, "support"),
                "coding_disrupting_strict": int(is_strict), "pairs_with_LOH": field(entry, "pairs_with_LOH"),
                "LOH_boundary_at_breakend": field(entry, "LOH_boundary_at_breakend"), "flank_CN": field(entry, "flank_CN"),
                "tumour_call_current": mechanism_text(mechanisms_of(row[f"{GENE}_status"])),
                "second_hit_status": ("qualifies as a second hit: coding-disrupting, with LOH independent of the SV (see tumour_call_current for the call reported)"
                                      if is_strict and field(entry, "pairs_with_LOH") == "YES"
                                      else "coding-disrupting, but no LOH independent of the SV: not a second hit" if is_strict
                                      else "not coding-disrupting (coding sequence intact, or consequence unresolved): not a second hit"),
                "record": entry})
        transition, transition_reason = transition_of(row)
        resolution, resolution_reason = resolution_of(row)
        definitions = dict(part.split("=") for part in str(row[f"{GENE}_definitions"]).split(";"))
        loh_fraction = float(field(cn, "minor_zero_CDS_fraction", "nan"))
        # current base counts of driver status: coding bases with nMinor = 0 / not / unresolved; a base
        # between two segments takes the value both neighbours share (CdsExtent in oscc_driver_status.py)
        loh_yes, loh_no, loh_unresolved = (int(v) for v in field(cn, "minor_zero_CDS_bp").split(","))
        rows.append({
            "cohort": cohort, "sample": sample, "group": row["group"] if isinstance(row["group"], str) else "TW, chewing not recorded",
            "sex": row["Sex"], "purity": row["Tumor_purity"], "ploidy": field(cn, "ploidy"), "WGD": field(cn, "WGD"),
            "transcript": row[f"{GENE}_driver_transcript"], "n_qualifying_mutations": len(mutations),
            "mutation_variant": join("variant"), "mutation_class": join("class"), "mutation_protein": join("protein"),
            "mutation_locus_CN_major_minor": join("locus_CN"), "mutation_locus_state": join("locus_state"),
            "mutation_t_alt": join("t_alt"), "mutation_t_depth": join("t_depth"), "mutation_VAF": join("VAF"),
            "mutation_read_source": join("read_source"), "mutation_multiplicity": join("multiplicity"),
            "mutation_on_retained_copies": join("retained"),
            "CN_state": field(cn, "ASCAT"), "CN_major_min": field(cn, "major_min"), "CN_minor_min": field(cn, "minor_min"),
            "LOH_CDS_fraction": loh_fraction, "LOH_CDS_bp_yes": loh_yes, "LOH_CDS_bp_no": loh_no,
            "LOH_CDS_bp_unresolved": loh_unresolved, "LOH_CDS_class": field(cn, "minor_zero_CDS_class"),
            "homdel_CDS_class": field(cn, "homdel_CDS_class"), "homdel_CDS_intervals": field(cn, "homdel_CDS_intervals"),
            **{k: seg[k] for k in ("LOH_extent_class", "LOH_run_Mb", "LOH_run_start", "LOH_run_end", "LOH_run_fraction_of_4q",
                                   "LOH_run_reaches_4q_end", "LOH_runs_at_FAT1", "fraction_4q_LOH", "fraction_4p_LOH", "chr4_whole_LOH")},
            "n_SV_records": len(entries(row[f"{GENE}_SV"])), "n_coding_disrupting_SV": len(strict),
            "SV_classes": ";".join(sorted({e.split(":")[0] for e in entries(row[f"{GENE}_SV"])})) or ".",
            "germline": row[f"{GENE}_germline"],
            "status_before_audit": row[f"{GENE}_status_original_rule"], "status_current": row[f"{GENE}_status"],
            "call_before_audit": mechanism_text(mechanisms_of(row[f"{GENE}_status_original_rule"])),
            "call_current": mechanism_text(mechanisms_of(row[f"{GENE}_status"])),
            "inactivated_before_audit": int(row[f"{GENE}_inactivated_original_rule"]), "inactivated_current": int(row[f"{GENE}_inactivated"]),
            "evidence_current": row[f"{GENE}_evidence"], "confidence_current": row[f"{GENE}_confidence"],
            "transition": transition, "transition_reason": transition_reason,
            "resolution": resolution, "resolution_reason": resolution_reason,
            **{f"definition_{k}": int(v) for k, v in definitions.items()},
            "one_hit_class_fig2": row[f"__{GENE}_summary"] if pd.notna(row[f"__{GENE}_summary"]) else ".",
            "segment_file": seg["segment_file"], "segment_LOH_CDS_fraction": seg["LOH_CDS_fraction_segments"],
            "segment_homdel_CDS_fraction": seg["homdel_CDS_fraction_segments"], "chr4_last_segment_end": seg["chr4_last_segment_end"],
            "CDS_bp_in_segments": seg["CDS_bp_in_segments"], "CDS_bp": seg["CDS_bp"],
        })
    evidence = pd.DataFrame(rows, index=df.index)

    # 0/1 definitions (NaN where the tumour cannot be evaluated)
    mutation = df[f"{GENE}_mutation"].map(lambda v: len(entries(v)) > 0)
    functional = df[f"{GENE}_inactivated"].astype(int).eq(1)
    earlier = df[f"{GENE}_inactivated_original_rule"].astype(int).eq(1)
    tier = df[f"{GENE}_confidence"].astype(str).str.split(":").str[0]
    loh = evidence["LOH_CDS_fraction"]                       # earlier extent rule (bases between segments: not lost)
    yes = evidence["LOH_CDS_bp_yes"]
    total = evidence[["LOH_CDS_bp_yes", "LOH_CDS_bp_no", "LOH_CDS_bp_unresolved"]].sum(axis=1)
    homdel = evidence["homdel_CDS_class"].isin(["WHOLE", "PARTIAL"])
    unknown_class = sorted(set(evidence["homdel_CDS_class"]) - {"NONE", "WHOLE", "PARTIAL"})
    if unknown_class:
        raise ValueError(f"unexpected homdel_CDS_class value(s): {unknown_class}")
    other_event = mutation | homdel | (evidence["n_coding_disrupting_SV"] > 0) | df[f"{GENE}_germline"].map(lambda v: len(entries(v)) > 0)
    flags = pd.DataFrame({
        "mutation": mutation, "one_hit": df[f"__{GENE}_summary"].notna(),
        "one_hit_fig6": mutation | functional, "one_hit_fig6_earlier": mutation | earlier,
        "loh_any_cds": loh > 0,
        "loh_cds50": (yes > 0) & (yes >= 0.5 * total),      # CdsExtent.at_least(0.5), as in the CDS50 definition
        "loh_cds100": (yes > 0) & (yes == total),           # CdsExtent.whole, as in the CDS100 definition
        "loh_isolated": (loh > 0) & ~other_event,
        "functional_earlier": earlier, "functional": functional,
        **{f"functional_{k}": evidence[f"definition_{column}"].eq(1) for k, column in
           (("anyCDS", "anyCDS"), ("CDS50", "CDS50"), ("CDS100", "CDS100"), ("whole_homdel_only", "locus_whole_homdel_only"),
            ("no_boundary_SV", "locus_no_boundary_SV"))},
        "functional_confirmed": functional & tier.isin(["OBSERVED", "CONFIRMED"]),
        "functional_inferred_uncertain": functional & tier.isin(["INFERRED", "UNCERTAIN"]),
    }, index=df.index).astype(float)
    if not flags["functional"].equals(evidence["definition_locus"].astype(float)):
        raise ValueError(f"{GENE}_inactivated differs from the primary definition in {GENE}_definitions")
    missing = [key for key, _, _ in DEFINITIONS if key not in flags.columns]
    if missing:
        raise ValueError(f"definitions without a column: {missing}")
    not_evaluable = df[f"__{GENE}_evaluable_functional"].ne(1) | df[f"__{GENE}_evaluable_one_hit"].ne(1)
    flags.loc[not_evaluable, :] = np.nan
    return evidence, pd.DataFrame(sv_rows), flags[[key for key, _, _ in DEFINITIONS]]


def consistency_checks(df, evidence) -> pd.DataFrame:
    rows = []
    add = lambda check, result, detail: rows.append({"check": check, "result": result if isinstance(result, str) else "ok" if result else "CHECK",
                                                     "detail": detail})
    transcripts = sorted(df[f"{GENE}_driver_transcript"].astype(str).unique())
    add("one transcript for every tumour", len(transcripts) == 1, ", ".join(transcripts))
    add("one set of coding intervals for every tumour", df[f"{GENE}_CDS_intervals"].nunique() == 1,
        f"{int(evidence['CDS_bp'].iloc[0])} coding bp in {len(cds_intervals(df[f'{GENE}_CDS_intervals'].iloc[0]))} intervals")
    add("gene model resolved in every tumour", df[f"{GENE}_gene_model_resolved"].astype(str).isin(["1", "True", "1.0"]).all(),
        ", ".join(sorted(df[f"{GENE}_gene_model_status"].astype(str).unique())))
    intervals = cds_intervals(df[f"{GENE}_CDS_intervals"].iloc[0])
    positions, tx = [], set()
    for value in df[f"{GENE}_mutation"]:
        for entry in entries(value):
            match = re.search(r"tx=([^@]+)@([^:]+):(\d+):", entry)
            positions.append((match.group(2).replace("chr", ""), int(match.group(3))))
            tx.add(match.group(1))
    span = (min(s for _, s, _ in intervals), max(e for _, _, e in intervals))
    inside = [chrom == "4" and span[0] - 20 <= pos <= span[1] + 20 for chrom, pos in positions]
    add("qualifying mutations lie in the coding span of the transcript (splice sites within 20 bp)", all(inside),
        f"{sum(inside)} of {len(positions)} mutations; chr4:{span[0]}-{span[1]}; transcripts in the mutation calls: {', '.join(sorted(tx))}")
    last = evidence["chr4_last_segment_end"]
    add(f"segments are on {BUILD} (chromosome 4 length {CHR4_LENGTH[BUILD]:,}; GRCh37 {CHR4_LENGTH['GRCh37']:,})",
        bool((last <= CHR4_LENGTH[BUILD]).all() and (last > CHR4_LENGTH[BUILD] - 1_000_000).all()),
        f"last chromosome 4 segment ends between {int(last.min()):,} and {int(last.max()):,}")
    add("a segment overlaps the coding sequence in every tumour", bool((evidence["CDS_bp_in_segments"] > 0).all()),
        f"{int((evidence['CDS_bp_in_segments'] > 0).sum())} of {len(evidence)} tumours")
    partly = evidence["CDS_bp_in_segments"] < evidence["CDS_bp"]
    add("coding bases between two segments", "note",
        f"{int(partly.sum())} tumours, at most {int((evidence['CDS_bp'] - evidence['CDS_bp_in_segments']).max())} bp; driver status gives such a base "
        f"the value both neighbouring segments share; left unresolved in {int((evidence['LOH_CDS_bp_unresolved'] > 0).sum())} tumours")
    any_now = evidence["LOH_CDS_bp_yes"] > 0
    add("LOH at any coding base: earlier fraction > 0 = current base count > 0", bool((any_now == (evidence["LOH_CDS_fraction"] > 0)).all()),
        f"{int((any_now == (evidence['LOH_CDS_fraction'] > 0)).sum())} of {len(evidence)} tumours agree")
    whole_now = evidence["LOH_CDS_class"].eq("WHOLE")
    add("LOH over 100% of the coding sequence: earlier fraction = 1 against current base counts", "note",
        f"current {int(whole_now.sum())} tumours, earlier fraction {int((evidence['LOH_CDS_fraction'] >= 1).sum())}; the definitions of this audit use the current base counts"
        + ("" if not (whole_now & (evidence["LOH_CDS_fraction"] < 1)).any() else "; differ: "
           + ", ".join(evidence.loc[whole_now & (evidence["LOH_CDS_fraction"] < 1), "sample"].astype(str))))
    same = np.isclose(evidence["segment_LOH_CDS_fraction"], evidence["LOH_CDS_fraction"], atol=5e-4)
    add("LOH fraction of the coding sequence: segment files = status tables", bool(same.all()),
        f"{int(same.sum())} of {len(same)} tumours agree" + ("" if same.all() else "; differ: " + ", ".join(evidence.loc[~same, "sample"].astype(str))))
    whole = evidence["homdel_CDS_class"].eq("WHOLE")
    add("whole-gene and partial homozygous deletions are mutually exclusive",
        not (evidence["status_current"].str.contains("HOMDEL_WHOLE_CDS") & evidence["status_current"].str.contains("HOMDEL_PARTIAL_CDS")).any(),
        f"whole {int(evidence['status_current'].str.contains('HOMDEL_WHOLE_CDS').sum())}, partial {int(evidence['status_current'].str.contains('HOMDEL_PARTIAL_CDS').sum())}; "
        f"segments at zero copies over the whole coding sequence: {int(whole.sum())}")
    called_mut = evidence["status_current"].str.contains("LOSS_MUTATION")
    in_loh = evidence["mutation_locus_state"].map(lambda v: "LOH" in [x.strip() for x in str(v).split("|")])
    add("every loss + mutation call has a mutation inside the LOH segment", bool((~called_mut | in_loh).all()),
        f"{int((called_mut & in_loh).sum())} of {int(called_mut.sum())} calls")
    germ = df[f"{GENE}_germline"].map(lambda v: len(entries(v)) > 0)
    add("germline evidence", "note", f"{int(germ.sum())} tumours with a germline {GENE} variant in the status tables "
        "(germline calls complete: rerun of 2026-12-05)")
    return pd.DataFrame(rows)


def definition_summary(df, flags) -> pd.DataFrame:
    rows = []
    for key, label, version in DEFINITIONS:
        for group in ["All"] + GROUPS:
            members = df.index if group == "All" else df.index[df["group"] == group]
            values = flags.loc[members, key].dropna()
            k, n = int(values.sum()), int(len(values))
            low, high = wilson(k, n)
            rows.append({"definition": key, "label": label, "version": version, "group": group, "n_group": len(members),
                         "n_evaluable": n, "n_altered": k, "percent": round(100 * k / n, 2) if n else np.nan,
                         "CI95_low": round(100 * low, 2), "CI95_high": round(100 * high, 2)})
    return pd.DataFrame(rows)


# ====================================================================================
# B1. group contrasts (Figure 2 model)
# ====================================================================================
def firth_term(module, x, y, index: int) -> dict:
    out = {"log_or": np.nan, "se": np.nan, "p": np.nan, "converged": 0, "note": "."}
    if not len(y) or not 0 < y.sum() < len(y):
        out["note"] = "no altered or no unaltered tumours"
        return out
    try:
        beta, ll_full, ok_full, _ = module.fit_firth_logistic_damped(x, y)
        _, ll_null, ok_null, _ = module.fit_firth_logistic_damped(x, y, fixed_zero_index=index)
        se = float(np.sqrt(np.linalg.inv(module._firth_state(x, y, beta)[0])[index, index]))
    except (np.linalg.LinAlgError, FloatingPointError, ValueError) as error:
        out["note"] = f"model failure: {type(error).__name__}"
        return out
    if not (ok_full and ok_null):
        out["note"] = "model failure: not converged"
        return out
    out.update(log_or=float(beta[index]), se=se, converged=1, p=float(chi2.sf(max(0.0, 2.0 * (ll_full - ll_null)), 1)))
    return out


def group_contrast(module, df, outcome: pd.Series, group_b: str, with_tmb: bool) -> dict:
    pair = df.loc[df["group"].isin([REFERENCE_GROUP, group_b]), ["group", "log10_TMB"] + MODEL_COLUMNS].copy()
    pair["y"] = outcome
    n_before = len(pair)
    pair = pair.dropna()                # mutation burden included: the primary and the burden model use the same tumours
    y = pair["y"].to_numpy(dtype=float)
    x = module.build_adjusted_design_matrix(pair, "group", REFERENCE_GROUP)
    if with_tmb:
        values = pair["log10_TMB"].to_numpy(dtype=float)
        extra = (values - values.mean()) / values.std() if values.std() > 0 else None
        if extra is not None and np.linalg.matrix_rank(np.column_stack([x, extra])) == x.shape[1] + 1:
            x = np.column_stack([x, extra])
    result = firth_term(module, x, y, 1)
    in_a = pair["group"].eq(REFERENCE_GROUP).to_numpy()
    k_a, n_a, k_b, n_b = int(y[in_a].sum()), int(in_a.sum()), int(y[~in_a].sum()), int((~in_a).sum())
    ok = bool(result["converged"])
    return {"contrast": f"{REFERENCE_GROUP} vs {group_b}", "model": "primary + mutation burden" if with_tmb else "primary",
            "n_first": n_a, "altered_first": k_a, "percent_first": round(100 * k_a / n_a, 2) if n_a else np.nan,
            "n_second": n_b, "altered_second": k_b, "percent_second": round(100 * k_b / n_b, 2) if n_b else np.nan,
            "n_dropped_missing_covariate": n_before - len(pair), "model_terms": x.shape[1],
            "OR": float(np.exp(result["log_or"])) if ok else np.nan,
            "CI95_low": float(np.exp(result["log_or"] - 1.959964 * result["se"])) if ok else np.nan,
            "CI95_high": float(np.exp(result["log_or"] + 1.959964 * result["se"])) if ok else np.nan,
            "P": result["p"], "converged": int(ok),
            "sparse_data": int(min(k_a, n_a - k_a, k_b, n_b - k_b) < SPARSE_EVENTS), "note": result["note"]}


def group_contrasts(df, module, flags, eligible) -> pd.DataFrame:
    others = [g for g in eligible if g != GENE]
    rows = []
    for with_tmb in (False, True):
        family = []                      # the other eligible genes, one-hit outcome: fixed part of the test family
        for gene in others:
            outcome = df[f"__{gene}_summary"].notna().astype(float).where(df[f"__{gene}_evaluable_one_hit"].eq(1))
            for group_b in GROUPS[1:]:
                family.append(group_contrast(module, df, outcome, group_b, with_tmb)["P"])
        for key, label, version in DEFINITIONS:
            tests = [group_contrast(module, df, flags[key], group_b, with_tmb) for group_b in GROUPS[1:]]
            q = benjamini_hochberg(family + [t["P"] for t in tests])[len(family):]
            adjusted = holm([t["P"] for t in tests])
            for test, q_value, holm_value in zip(tests, q, adjusted):
                rows.append({"definition": key, "label": label, "version": version, **test, "P_holm": holm_value, "q": q_value,
                             "P_holm_family": f"the {len(tests)} contrasts of this definition (Figure 2 group tests: Holm within gene)",
                             "q_family": f"{len(eligible)} eligible genes x {len(GROUPS) - 1} contrasts (family of Extended Data 2F), {GENE} entry = this definition"})
    columns = ["definition", "label", "version", "contrast", "model", "n_first", "altered_first", "percent_first", "n_second",
               "altered_second", "percent_second", "OR", "CI95_low", "CI95_high", "P", "P_holm", "q", "P_holm_family", "q_family", "converged", "sparse_data",
               "n_dropped_missing_covariate", "model_terms", "note"]
    return pd.DataFrame(rows)[columns]


# ====================================================================================
# B2. dose models (Figure 6: the functions below are those of the Figure 6 script)
# ====================================================================================
F6_SITE_COLUMN, F6_STAGE_COLUMN = "primary_site", "cstage1"             # TW profile
F6_STAGE_MISSING = {"888", "999", "BBB", "MISSING", "NA", "NAN", "", "'--", "--", "NOT REPORTED", "UNKNOWN", "NONE"}
F6_SITE_RAW = {
    "Tongue": ["tongue", "oral tongue", "other and unspecified parts of tongue"],
    "Buccal": ["buccal", "buccal mucosa"],
    "Others": ["floor of mouth", "gum", "alveolar ridge", "hard palate", "soft palate", "palate", "lip", "retromolar",
               "oral cavity", "other and unspecified parts of mouth", "multifocal", "other"],
}
F6_SITE_LOOKUP = {raw: site for site, raws in F6_SITE_RAW.items() for raw in raws}
F6_STAGE_GROUP = {"I": "Early", "II": "Early", "1": "Early", "2": "Early", "III": "Late", "IV": "Late", "3": "Late", "4": "Late"}
F6_CLINICAL = ["site_buccal", "site_tongue", "stage_late"]
F6_ADJ = ["age", "female", "purity", "smoker", "drinker"] + F6_CLINICAL
F6_STD = {"age", "purity"}
F6_ORDER = ["never", "low", "mid", "high"]
F6_BETEL_GENES = ["FAT1", "EPHA2", "PIK3CA", "KMT2B"]
F6_PROFILE_COLUMNS = [F6_SITE_COLUMN, F6_STAGE_COLUMN, "Age", "Sex", "Purity", "Smoker", "Drinker", "TMB (per Mb)", "R_CHEWEVER_MOD",
                      "R_CHEW_AVE_INTENSITY_MOD", "R_CHEW_DURATION_MOD", "R_CIG_AVE_INTENSITY_MOD", "R_CIG_DURATION_MOD", "R_EVERSMOK_MOD",
                      "ALCDPW_MOD", "R_EVERDRINK_MOD"]
F6_HABITS = [("l2_quid_years", "quid-years"), ("l2_pack_years", "pack-years"), ("l2_drinks_week", "drinks/week")]


def f6_norm(value) -> str:
    return re.sub(r"[-_.](A|OC|tumou?r|normal)$", "", str(value).strip(), flags=re.I).upper()


def f6_ever(value, yes, no):
    text = str(value).strip().lower()
    return 0.0 if text in no else 1.0 if text in yes else np.nan


def f6_stage(value) -> str:
    if pd.isna(value):
        return "Late"
    text = str(value).strip().upper()
    if text.endswith(".0"):
        text = text[:-2]
    if text in F6_STAGE_MISSING:
        return "Late"
    match = re.match(r"^(IV|III|II|I|[1-4])", text.replace("STAGE", "").strip())
    return F6_STAGE_GROUP[match.group(1)] if match else "Late"


def f6_site(value) -> str:
    if pd.isna(value) or not str(value).strip():
        return "Others"
    text = str(value).strip().lower()
    if text not in F6_SITE_LOOKUP:
        raise ValueError(f"Unmapped primary-site label {value!r}")
    return F6_SITE_LOOKUP[text]


def f6_load_tw(status_path: Path) -> pd.DataFrame:
    """TW patients as in Figure 6: covariates, exposures, dose groups, and the Figure 6 features."""
    p = pd.read_csv(INPUT["figure6_profile_TW"], sep="\t", low_memory=False)
    s = pd.read_csv(status_path, low_memory=False)
    p["key"], s["key"] = p["Patient"].map(f6_norm), s["sample"].map(f6_norm)
    shadowed = sorted(set(F6_PROFILE_COLUMNS) & set(s.columns))
    if shadowed:
        raise ValueError(f"status table has column(s) {shadowed} with the name of a profile column the dose models read")
    d = s.merge(p, on="key", suffixes=("", "_p"))
    site, stage = d[F6_SITE_COLUMN].map(f6_site), d[F6_STAGE_COLUMN].map(f6_stage)
    d["site_buccal"], d["site_tongue"] = site.eq("Buccal").astype(float), site.eq("Tongue").astype(float)
    d["stage_late"] = stage.eq("Late").astype(float)
    d["age"] = pd.to_numeric(d["Age"], errors="coerce")
    d["female"] = d["Sex"].astype(str).str.lower().str.startswith("f").astype(float)
    d["purity"] = pd.to_numeric(d["Purity"], errors="coerce")
    d["smoker"] = d["Smoker"].map(lambda v: f6_ever(v, {"smoker", "current", "former", "current smoker", "ex-smoker"}, {"never_smoker", "never"}))
    d["drinker"] = d["Drinker"].map(lambda v: f6_ever(v, {"drinker", "yes", "current drinker", "ex-drinker"}, {"never_drinker", "never", "no"}))
    d["log_tmb"] = np.log2(pd.to_numeric(d["TMB (per Mb)"], errors="coerce") + 0.01)
    for gene in F6_BETEL_GENES:
        flag = f"{gene}_inactivated" if f"{gene}_inactivated" in d else f"{gene}_activated"
        strict = pd.to_numeric(d[flag], errors="coerce").fillna(0).astype(bool)
        mutated = ~d[f"{gene}_mutation"].astype(str).str.upper().isin(["NONE", ".", "NAN", ""])
        d[f"hit_{gene}"] = (strict | mutated).astype(float)
    d["mut_FAT1"] = (~d["FAT1_mutation"].astype(str).str.upper().isin(["NONE", ".", "NAN", ""])).astype(float)
    d["cn_FAT1_loh"] = d["FAT1_CN"].astype(str).str.extract(r"minor_zero_CDS_fraction=([0-9.]+)")[0].astype(float).gt(0).astype(float)
    d["cn_CDKN2A_homdel"] = d["CDKN2A_CN"].astype(str).str.contains("ASCAT=HOMDEL").astype(float)
    peaks = pd.read_csv(INPUT["figure6_focal_peaks"])
    peaks["key"] = peaks["key"].astype(str).map(f6_norm)
    amp = peaks[peaks["event_type"].eq("AMP") & peaks["cytoband"].eq("11q13.3")].drop_duplicates("key").set_index("key")["event"]
    d["cn_11q13.3 amp"] = d["key"].map(amp).astype(float)
    d["chew_ever"] = pd.to_numeric(d["R_CHEWEVER_MOD"], errors="coerce")
    d["quid_years"] = pd.to_numeric(d["R_CHEW_AVE_INTENSITY_MOD"], errors="coerce") * pd.to_numeric(d["R_CHEW_DURATION_MOD"], errors="coerce")
    d.loc[d["chew_ever"] == 0, "quid_years"] = 0.0
    d["pack_years"] = pd.to_numeric(d["R_CIG_AVE_INTENSITY_MOD"], errors="coerce") * pd.to_numeric(d["R_CIG_DURATION_MOD"], errors="coerce") / 20.0
    d.loc[pd.to_numeric(d["R_EVERSMOK_MOD"], errors="coerce") == 0, "pack_years"] = 0.0
    d["drinks_week"] = pd.to_numeric(d["ALCDPW_MOD"], errors="coerce")
    d.loc[pd.to_numeric(d["R_EVERDRINK_MOD"], errors="coerce") == 0, "drinks_week"] = 0.0
    cuts = d.loc[d["chew_ever"] == 1, "quid_years"].quantile([1 / 3, 2 / 3]).tolist()
    d["dose"] = pd.Series(np.where(d["chew_ever"] == 0, "never", np.where(d["quid_years"] <= cuts[0], "low",
                          np.where(d["quid_years"] <= cuts[1], "mid", "high"))), index=d.index, dtype=object)
    d.loc[d["chew_ever"].isna() | (d["chew_ever"].eq(1) & d["quid_years"].isna()), "dose"] = np.nan
    d["dose_score"] = d["dose"].map({k: i for i, k in enumerate(F6_ORDER)})
    for column in ("quid_years", "pack_years", "drinks_week"):
        d[f"l2_{column}"] = np.log2(d[column] + 1)
    d.attrs["cuts"] = cuts
    return d


def f6_design(df, cols):
    x, names = [np.ones(len(df))], ["intercept"]
    for column in cols:
        values = df[column].to_numpy(float)
        if np.nanstd(values) > 0:
            x.append((values - np.nanmean(values)) / np.nanstd(values) if column in F6_STD else values)
            names.append(column)
    x = np.column_stack(x)
    keep = [0]
    for j in range(1, x.shape[1]):                     # drop collinear columns
        if np.linalg.matrix_rank(x[:, keep + [j]]) > len(keep):
            keep.append(j)
    return x[:, keep], [names[j] for j in keep]


def f6_fit_firth(onco, x, y, fixed_zero_index=None, maximum_iterations=2000, tolerance=1e-8):
    beta, llf, converged, iterations = onco.fit_firth_logistic(x, y, fixed_zero_index=fixed_zero_index)
    if converged:
        return beta, llf, converged, iterations
    x, y = np.asarray(x, float), np.asarray(y, float)
    free = [i for i in range(x.shape[1]) if i != fixed_zero_index]
    beta = np.array(beta, float)
    for _ in range(maximum_iterations):
        information, score, _ll = onco._firth_state(x, y, beta)
        if np.max(np.abs(score[free])) < tolerance:
            converged = True
            break
        step = np.linalg.solve(information[np.ix_(free, free)], score[free])
        if np.max(np.abs(step)) > 5.0:
            step *= 5.0 / np.max(np.abs(step))
        beta[free] += 0.5 * step
    return beta, float(onco._firth_state(x, y, beta)[2]), converged, iterations


def f6_firth_effect(onco, df, y_col, x_col, covs) -> dict:
    cols = [x_col] + [c for c in covs if c != y_col]
    sub = df.dropna(subset=[y_col] + cols)
    y = sub[y_col].to_numpy(float)
    empty = dict(est=np.nan, lo=np.nan, hi=np.nan, p=np.nan, n=len(sub), k=int(y.sum()), conv=False)
    if y.sum() < 3 or (1 - y).sum() < 3 or sub[x_col].nunique() < 2:
        return {**empty, "note": "fewer than 3 altered or 3 unaltered tumours: not tested (Figure 6 rule)"}
    x, names = f6_design(sub, cols)
    if x_col not in names:
        return {**empty, "note": "exposure term not identifiable"}
    j = names.index(x_col)
    beta, llf, conv, _ = f6_fit_firth(onco, x, y)
    se = np.sqrt(np.linalg.inv(onco._firth_state(x, y, beta)[0])[j, j])
    _, llr, conv2, _ = f6_fit_firth(onco, x, y, fixed_zero_index=j)
    return dict(est=float(np.exp(beta[j])), lo=float(np.exp(beta[j] - 1.96 * se)), hi=float(np.exp(beta[j] + 1.96 * se)),
                p=float(chi2.sf(max(0.0, 2 * (llf - llr)), 1)), n=len(sub), k=int(y.sum()), conv=bool(conv and conv2),
                note="." if conv and conv2 else "not converged")


def dose_models(onco, tw, definition_columns) -> pd.DataFrame:
    """Trend across dose groups (panel b model) and per doubling of each habit (panel c model),
    each also with log2 mutation burden added, for every FAT1 definition in `definition_columns`."""
    twd = tw[tw["dose"].notna()].copy()
    continuous_covs = lambda habit: [h for h, _ in F6_HABITS if h != habit] + ["age", "female", "purity"] + F6_CLINICAL
    family_rows = [f"hit_{g}" for g in F6_BETEL_GENES if g != GENE] + ["cn_CDKN2A_homdel", "cn_11q13.3 amp"]   # panel c, without FAT1
    rows = []
    for with_tmb in (False, True):
        extra = ["log_tmb"] if with_tmb else []
        suffix = " + mutation burden" if with_tmb else ""
        family = {habit: [f6_firth_effect(onco, tw, y, habit, continuous_covs(habit) + extra)["p"] if tw[y].notna().any() else np.nan
                          for y in family_rows] for habit, _ in F6_HABITS}
        for key, column in definition_columns.items():
            by_dose = twd.groupby("dose")[column].agg(["sum", "count"])
            dose_text = "; ".join(f"{g} {int(by_dose.loc[g, 'sum'])}/{int(by_dose.loc[g, 'count'])}" for g in F6_ORDER if g in by_dose.index)
            r = f6_firth_effect(onco, twd, column, "dose_score", F6_ADJ + extra)
            rows.append({"definition": key, "model": "dose-group trend (Fig. 6b model)" + suffix, "exposure": "dose group 0-3",
                         "estimate": "OR per dose group", "n": r["n"], "n_altered": r["k"], "altered_by_dose_group": dose_text,
                         "OR": r["est"], "CI95_low": r["lo"], "CI95_high": r["hi"], "P": r["p"], "q": np.nan,
                         "q_family": "none (P for trend is not corrected in Fig. 6)", "converged": int(r["conv"]), "note": r["note"]})
            for habit, habit_label in F6_HABITS:
                r = f6_firth_effect(onco, tw, column, habit, continuous_covs(habit) + extra)
                q = benjamini_hochberg(family[habit] + [r["p"]])[-1]
                rows.append({"definition": key, "model": "per doubling, three habits in one model (Fig. 6c model)" + suffix,
                             "exposure": habit_label, "estimate": "OR per doubling", "n": r["n"], "n_altered": r["k"],
                             "altered_by_dose_group": ".", "OR": r["est"], "CI95_low": r["lo"], "CI95_high": r["hi"], "P": r["p"],
                             "q": q, "q_family": f"{len(family_rows) + 1} panel c features of this habit, {GENE} entry = this definition",
                             "converged": int(r["conv"]), "note": r["note"]})
    return pd.DataFrame(rows)


def reproduce_figure6(onco) -> pd.DataFrame:
    """Figure 6 numbers recomputed from the status table Figure 6 was drawn from."""
    tw = f6_load_tw(INPUT["figure6_status_TW_earlier"])
    twd = tw[tw["dose"].notna()].copy()
    rows = []
    def add(quantity, reference, value):
        match = "." if reference is None or not np.isfinite(reference) else "yes" if np.isclose(reference, value, rtol=1e-6, atol=1e-9) else "NO"
        rows.append({"quantity": quantity, "figure6_table": reference if reference is not None else np.nan, "recomputed": value, "match": match})
    reference_c = pd.read_csv(INPUT["figure6_panel_c_reference"])
    continuous_covs = lambda habit: [h for h, _ in F6_HABITS if h != habit] + ["age", "female", "purity"] + F6_CLINICAL
    for habit, label in F6_HABITS:
        r = f6_firth_effect(onco, tw, "hit_FAT1", habit, continuous_covs(habit))
        ref = reference_c[(reference_c.feature == GENE) & (reference_c.exposure == label)].iloc[0]
        add(f"panel c, FAT1 one hit, {label}: odds ratio per doubling", float(ref.odds_ratio_per_doubling), r["est"])
        add(f"panel c, FAT1 one hit, {label}: P", float(ref.p), r["p"])
        add(f"panel c, FAT1 one hit, {label}: n", float(ref.n), float(r["n"]))
    reference_p = pd.read_csv(INPUT["figure6_pairwise_reference"])
    for feature in ("hit_FAT1", "cn_FAT1_loh"):
        for a, b in (("never", "low"), ("never", "high")):
            sub = twd[twd["dose"].isin([a, b])].copy()
            sub["pair_x"] = sub["dose"].eq(b).astype(float)
            r = f6_firth_effect(onco, sub, feature, "pair_x", F6_ADJ)
            ref = reference_p[(reference_p.feature == feature) & (reference_p.group_a == a) & (reference_p.group_b == b)]
            if len(ref):
                add(f"pairwise dose test, {feature}, {a} vs {b}: estimate", float(ref.iloc[0].estimate), r["est"])
                add(f"pairwise dose test, {feature}, {a} vs {b}: P", float(ref.iloc[0].p), r["p"])
    for label, column, reported in (("FAT1 one hit (panel b)", "hit_FAT1", None),
                                    ("FAT1 mutation only", "mut_FAT1", REPORTED_STARTING_POINTS["mutation"]),
                                    ("FAT1 LOH, any coding base", "cn_FAT1_loh", REPORTED_STARTING_POINTS["loh_any_cds"])):
        r = f6_firth_effect(onco, twd, column, "dose_score", F6_ADJ)
        rows.append({"quantity": f"P for trend across dose groups, {label} (n = {r['n']}, altered {r['k']}; OR per group {r['est']:.3f})",
                     "figure6_table": np.nan, "recomputed": r["p"],
                     "match": "." if reported is None else f"quoted in the audit text as {reported}: "
                              + ("same to two decimals" if round(r["p"], 2) == reported else "DIFFERENT")})
    return pd.DataFrame(rows)


# ====================================================================================
# summary
# ====================================================================================
def fmt_p(p) -> str:
    return "not estimated" if not np.isfinite(p) else f"{p:.2g}" if p < 0.001 else f"{p:.3f}"


def fmt_or(row) -> str:
    if not np.isfinite(row["OR"]):
        return f"not estimated ({row['note']})"
    q = f", q = {fmt_p(row['q'])}" if "q" in row and np.isfinite(row["q"]) else ""
    return f"OR {row['OR']:.2f} (95% CI {row['CI95_low']:.2f}-{row['CI95_high']:.2f}), P = {fmt_p(row['P'])}{q}"


def write_summary(input_lines, evidence, checks, summary, contrasts, dose, reproduction, sv, tw_n) -> str:
    counts = summary[summary.group == "All"].set_index("definition")
    by_group = summary.set_index(["definition", "group"])
    lines = [f"{GENE} ROBUSTNESS AUDIT - summary ({time.strftime('%Y-%m-%d')}; {len(evidence)} tumours: "
             + ", ".join(f"{g} {int((evidence.group == g).sum())}" for g in GROUPS) + ")", "",
             "Input files", *input_lines, "",
             "A. Calls recomputed from the evidence"]
    transitions = Counter(evidence["transition"])
    lines += [f"  functional inactivation: {int(counts.loc['functional_earlier', 'n_altered'])} tumours under the rule before the audit, "
              f"{int(counts.loc['functional', 'n_altered'])} under the current rule (the mutation or SV must lie in the LOH segment)",
              "  before -> after: " + "; ".join(f"{k}, {v}" for k, v in sorted(transitions.items())),
              "  current calls by confidence: " + "; ".join(f"{k}, {v}" for k, v in Counter(evidence.loc[evidence.inactivated_current == 1, 'resolution']).most_common()),
              f"  not called and unresolved (two events, phase unknown, or mutation outside the LOH segment): "
              f"{int((evidence.resolution == 'not called: unresolved').sum())} tumours",
              "  sensitivity definitions (tumours called): " + "; ".join(
                  f"{k.replace('functional_', '')} {int(counts.loc[k, 'n_altered'])}" for k in
                  ("functional_anyCDS", "functional_CDS50", "functional_CDS100", "functional_whole_homdel_only", "functional_no_boundary_SV")),
              "  extent of the LOH at FAT1 (tumours with LOH at any coding base): " + "; ".join(
                  f"{k}, {v}" for k, v in Counter(evidence.loc[evidence.LOH_CDS_fraction > 0, 'LOH_extent_class']).most_common())
              + f"; whole chromosome 4 in LOH: {int(((evidence.LOH_CDS_fraction > 0) & (evidence.chr4_whole_LOH == 1)).sum())}",
              "  the same among current loss + mutation calls: " + "; ".join(
                  f"{k}, {v}" for k, v in Counter(evidence.loc[evidence.status_current.str.contains('LOSS_MUTATION'), 'LOH_extent_class']).most_common()),
              f"  SV records: {len(sv)} in {sv['sample'].nunique()} tumours (" + "; ".join(f"{k} {v}" for k, v in Counter(sv['SV_type']).most_common())
              + f"); {int(sv.coding_disrupting_strict.sum())} coding-disrupting; inversions: "
              + "; ".join(f"{k} {v}" for k, v in Counter(sv.loc[sv.SV_type == 'INV', 'SV_class']).most_common()),
              f"  checks: {int(checks.result.eq('ok').sum())} ok, {int(checks.result.eq('CHECK').sum())} to check, {int(checks.result.eq('note').sum())} notes (A5 table)"
              + ("" if not checks.result.eq("CHECK").any() else "; TO CHECK -> " + "; ".join(checks.loc[checks.result == "CHECK", "check"])),
              "", "B. Impact on the results (earlier against revised definition, same patients, same models)",
              "  Percent altered: " + " | ".join(GROUPS)]
    for key in ("mutation", "one_hit", "loh_any_cds", "loh_cds50", "loh_cds100", "functional_earlier", "functional", "functional_confirmed"):
        lines.append(f"    {DEFINITION_LABEL[key]}: " + " | ".join(
            f"{int(by_group.loc[(key, g), 'n_altered'])}/{int(by_group.loc[(key, g), 'n_evaluable'])} ({by_group.loc[(key, g), 'percent']:.0f}%)" for g in GROUPS))
    primary = contrasts[contrasts.model == "primary"].set_index(["definition", "contrast"])
    for group_b in GROUPS[1:]:
        contrast = f"{REFERENCE_GROUP} vs {group_b}"
        lines.append(f"  {contrast} (adjusted):")
        for key in ("mutation", "one_hit", "loh_any_cds", "loh_cds50", "loh_cds100", "functional_earlier", "functional", "functional_confirmed"):
            lines.append(f"    {DEFINITION_LABEL[key]}: {fmt_or(primary.loc[(key, contrast)])}")
    lines += ["", "  NOT CURRENT, kept as a check of the audit code only: the dose lines below reproduce the dose figure of",
              "  28 Nov 2026 from its own inputs (profile of 6 Dec 2026: purity and mutation burden before the corrections).",
              "  The current dose models are those of modules/dose_response."]
    trend = dose[dose.model == "dose-group trend (Fig. 6b model)"].set_index("definition")
    trend_tmb = dose[dose.model == "dose-group trend (Fig. 6b model) + mutation burden"].set_index("definition")
    quid = dose[(dose.model == "per doubling, three habits in one model (Fig. 6c model)") & (dose.exposure == "quid-years")].set_index("definition")
    lines.append(f"  Dose within TW: trend across never / low / mid / high (n = {tw_n}) | the same with mutation burden | "
                 f"per doubling of quid-years, tobacco and alcohol in the model (n = {int(quid['n'].max())})")
    for key in ("mutation", "one_hit_fig6_earlier", "one_hit_fig6", "loh_any_cds", "loh_cds50", "loh_cds100", "functional_earlier", "functional", "functional_confirmed"):
        lines.append(f"    {DEFINITION_LABEL[key]}: OR per group {trend.loc[key, 'OR']:.2f}, P trend = {fmt_p(trend.loc[key, 'P'])} | "
                     f"P trend = {fmt_p(trend_tmb.loc[key, 'P'])} | {fmt_or(quid.loc[key])}")
    starting = reproduction[reproduction.quantity.str.startswith("P for trend")]
    lines += ["  Starting points quoted in the audit text, recomputed from the table Figure 6 was drawn from:"]
    lines += [f"    {r.quantity}: P = {fmt_p(r.recomputed)}" + ("" if r.match == "." else f" [{r.match}]") for r in starting.itertuples()]
    checked = reproduction[reproduction.match.isin(["yes", "NO"])]
    lines += [f"  Figure 6 reproduction: {int((checked.match == 'yes').sum())} of {len(checked)} numbers of its output tables reproduced (relative difference below 1e-6)", "",
              "C. Decision gate (numbers only; P < 0.05 before / after)"]
    def gate(label, before, after):
        state = lambda p: "P < 0.05" if np.isfinite(p) and p < ALPHA else "P >= 0.05" if np.isfinite(p) else "not estimated"
        lines.append(f"  {label}: earlier {fmt_p(before)} ({state(before)}) -> revised {fmt_p(after)} ({state(after)})")
    for group_b in GROUPS[1:]:
        contrast = f"{REFERENCE_GROUP} vs {group_b}"
        gate(f"functional inactivation, {contrast}", primary.loc[("functional_earlier", contrast), "P"], primary.loc[("functional", contrast), "P"])
    gate("functional inactivation, dose trend", trend.loc["functional_earlier", "P"], trend.loc["functional", "P"])
    gate("functional inactivation, per doubling of quid-years", quid.loc["functional_earlier", "P"], quid.loc["functional", "P"])
    gate("LOH (any coding base -> 100% of the coding sequence), dose trend", trend.loc["loh_any_cds", "P"], trend.loc["loh_cds100", "P"])
    lines += [f"  mutation only, dose trend (not changed by the audit): {fmt_p(trend.loc['mutation', 'P'])}", "",
              "Notes",
              "  - Betel chewing is recorded in the TW cohort only; TCGA and Mutographs tumours are not treated as unexposed.",
              "  - 'LOH' includes homozygous deletion (minor allele copy number 0). Arm-level LOH is not excluded anywhere.",
              f"  - Extent classes: arm-level, at least {ARM_LEVEL_FRACTION:.0%} of 4q in LOH; otherwise focal if the LOH run at FAT1 is under "
              f"{FOCAL_MAX_BP / 1e6:.0f} Mb, else sub-arm. Cut-offs set for this audit.",
              "  - q: Benjamini-Hochberg across the eligible genes x 3 contrasts (family of Extended Data 2F), FAT1 entry replaced by the",
              "    definition; the B1 table also gives Holm across the three contrasts (the correction of the Figure 2 group tests).",
              "  - Germline calls are complete (rerun of 2026-12-05; germline evidence row of the A5 table). Repeat the audit on the final eligible cohort.",
              "  - Every number is in the tables of this folder; definitions and models are in the header of the script."]
    return "\n".join(lines) + "\n"


# ====================================================================================
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--refresh-inputs", action="store_true", help="copy the inputs again from ORIGIN before running")
    args = parser.parse_args()
    if args.refresh_inputs:
        refresh_inputs()
    input_lines = check_inputs()
    print("input files:\n" + "\n".join(input_lines))
    OUT.mkdir(exist_ok=True)

    df, module, onco, eligible = load_figure2()
    evidence, sv, flags = build_evidence(df, module)
    checks = consistency_checks(df, evidence)
    summary = definition_summary(df, flags)
    contrasts = group_contrasts(df, module, flags, eligible)

    # dose models: Figure 6 covariates and exposures, the definitions of this audit joined by tumour
    tw = f6_load_tw(INPUT["status_TW"])
    keyed = flags.loc[df["cohort"] == "TW"].copy()
    keyed["key"] = df.loc[keyed.index, "sample"].map(f6_norm).to_numpy()
    if keyed["key"].duplicated().any() or set(keyed["key"]) != set(tw["key"]):
        raise ValueError("TW tumours of the Figure 2 and Figure 6 tables do not match")
    tw = tw.merge(keyed.rename(columns={k: f"def_{k}" for k in flags.columns}), on="key", how="left", validate="one_to_one")
    for a, b in (("def_mutation", "mut_FAT1"), ("def_loh_any_cds", "cn_FAT1_loh"), ("def_one_hit_fig6", "hit_FAT1")):
        both = tw[a].notna() & tw[b].notna()
        if not (tw.loc[both, a] == tw.loc[both, b]).all():
            raise ValueError(f"{a} differs from the Figure 6 feature {b}")
    dose = dose_models(onco, tw, {key: f"def_{key}" for key in flags.columns})
    dose.insert(1, "label", dose["definition"].map(DEFINITION_LABEL))
    dose.insert(2, "version", dose["definition"].map(DEFINITION_VERSION))
    reproduction = reproduce_figure6(onco)

    changed = evidence[~evidence["transition"].str.startswith("unchanged") | evidence["resolution"].isin(["inferred", "uncertain", "not called: unresolved"])]
    transition_columns = ["cohort", "sample", "group", "call_before_audit", "call_current", "transition", "transition_reason",
                          "resolution", "resolution_reason", "mutation_variant", "mutation_protein", "mutation_locus_CN_major_minor",
                          "mutation_locus_state", "mutation_VAF", "mutation_multiplicity", "mutation_on_retained_copies", "purity", "ploidy",
                          "LOH_CDS_fraction", "LOH_extent_class", "LOH_run_Mb", "homdel_CDS_class", "SV_classes", "status_before_audit",
                          "status_current", "evidence_current", "confidence_current"]
    tables = {"A1_patient_evidence": evidence, "A2_transitions": changed[transition_columns], "A3_sv_records": sv,
              "A4_definition_summary": summary, "A5_consistency_checks": checks, "B1_group_contrasts": contrasts}
    for name, table in tables.items():
        table.to_csv(OUT / f"{GENE}_audit_{name}.tsv", sep="\t", index=False, na_rep="NA")
    text = write_summary(input_lines, evidence, checks, summary, contrasts, dose, reproduction, sv, int(tw["dose"].notna().sum()))
    (OUT / f"{GENE}_audit_summary.txt").write_text(text)
    print("\n" + text)
    print("written: " + ", ".join(f"{GENE}_audit_{name}.tsv" for name in tables) + f", {GENE}_audit_summary.txt  ->  {OUT}")
    if checks.result.eq("CHECK").any():
        print("ATTENTION: a consistency check needs a look (A5 table)")
    if (reproduction.match == "NO").any():
        print("ATTENTION: a Figure 6 number was not reproduced (B3 table)")


if __name__ == "__main__":
    main()
