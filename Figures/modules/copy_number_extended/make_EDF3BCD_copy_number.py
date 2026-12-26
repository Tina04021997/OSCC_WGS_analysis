#!/usr/bin/env python3
"""Extended Data, Figure 3 block: ED3-B, ED3-C and ED3-D (copy number).

Panels:

ED3-B | Allele-specific CN: patient-level profiles, arm-level frequencies, CN and LOH subtype
        distributions, purity/ploidy and WGD sensitivity.
    a  patient-level profiles: total copy number against the genome-doubling baseline, and LOH
    b  arm-level frequencies of gain, loss and LOH by group
    c  CN and LOH subtype distributions by group
    d  purity, ploidy, the WGD rule, and WGD prevalence under other choices

ED3-C | GISTIC: pooled and cohort-specific gain/loss profiles, peak boundaries and common-region
        frequency comparisons; focal versus broad sensitivity.
    a  pooled and cohort-specific GISTIC2 profiles with the boundaries of the wide peaks
    b  frequencies by group within the common region set (wide peaks of the pooled run)
    c  focal versus broad: the five loci of main Figure 3b under three definitions

ED3-D | Driver loci: FAT1 before/after audit, 4q extent and mutation overlap; CDKN2A loss,
        CCND1/EGFR amplification; 8p23.2 boundaries, gene content and broad 8p overlap.
    a  FAT1 functional inactivation before and after the audit
    b  extent of the LOH at FAT1 on chromosome 4, with the tumours that carry a FAT1 mutation
    c  LOH extent in tumours with and without a FAT1 mutation
    d  CDKN2A loss, e CCND1 amplification, f EGFR amplification, by extent
    g  8p23.2: deletions that are not arm-level, boundaries, minimal deleted region, gene content
    h  8p23.2 loss by extent (overlap with broad 8p loss)
    i  matched normals at 8p23.2 (somatic status, mappability): drawn when the cluster result
       normal_depth_8p23/out/normal_depth_8p23.tsv is in inputs/

The checks at 8p23.2 (somatic status, mappability, minimal deleted
region, broad 8p loss) are written to EDF3D_8p23_checks.tsv.

Nothing is recomputed that main Figure 3 already computed: calls, baselines and groups are read
from the tables of Figure3_revision/out. Run in this folder:

    python make_EDF3BCD_copy_number.py                    draw from inputs/
    python make_EDF3BCD_copy_number.py --refresh-inputs   copy the inputs again from SOURCES, then draw
    python make_EDF3BCD_copy_number.py --figures B C      only some of the three

Outputs: EDF3B_allele_specific_CN, EDF3C_GISTIC, EDF3D_driver_loci (.pdf, .png, _legend.txt,
_statistics.csv with every number drawn and every test) and EDF3D_8p23_checks.tsv.
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
import shutil
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from matplotlib.patches import Patch, Rectangle
from matplotlib.transforms import ScaledTranslation, blended_transform_factory
from scipy import stats

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]          # project root

# ============================== INPUT =======================================================
# Everything is read from inputs/ (copies). SOURCES is used only by --refresh-inputs.
INPUTS = HERE / "inputs"
FIG3_OUT = PROJECT / "Figures" / "modules" / "genome_architecture" / "out"
FIG3_IN = PROJECT / "Figures" / "modules" / "genome_architecture" / "inputs"
FAT1_OUT = PROJECT / "Figures" / "modules" / "fat1_audit" / "out"
SOURCES = {
    "Figure3_per_tumour.tsv": FIG3_OUT / "Figure3_per_tumour.tsv",                 # baselines, FGA, LOH, WGD, purity
    "Figure3_arm_frequencies.tsv": FIG3_OUT / "Figure3_arm_frequencies.tsv",       # arm calls by group
    "Figure3_focal_loci_per_tumour.tsv": FIG3_OUT / "Figure3_focal_loci_per_tumour.tsv",   # the five loci
    "Figure3_gistic_pooled_peaks.tsv": FIG3_OUT / "Figure3_gistic_pooled_peaks.tsv",       # common region set
    "ascat_segments.tsv.gz": FIG3_IN / "ascat_segments.tsv.gz",
    "gistic_scores_pooled.gistic": FIG3_IN / "gistic_pooled_scores.gistic",
    "gistic_scores_TW.gistic": PROJECT / "GISTIC2" / "TW_OSCC" / "scores.gistic",
    "gistic_scores_TCGA.gistic": PROJECT / "GISTIC2" / "TCGA_OSCC" / "scores.gistic",
    "gistic_scores_Mutographs.gistic": PROJECT / "GISTIC2" / "Mutograph_OSCC" / "scores.gistic",
    "gistic_lesions_TW.txt": PROJECT / "GISTIC2" / "TW_OSCC" / "all_lesions.conf_95.txt",
    "gistic_lesions_TCGA.txt": PROJECT / "GISTIC2" / "TCGA_OSCC" / "all_lesions.conf_95.txt",
    "gistic_lesions_Mutographs.txt": PROJECT / "GISTIC2" / "Mutograph_OSCC" / "all_lesions.conf_95.txt",
    "gistic_lesions_pooled.txt": FIG3_IN / "gistic_pooled_all_lesions.conf_95.txt",
    "FAT1_audit_A1_patient_evidence.tsv": FAT1_OUT / "FAT1_audit_A1_patient_evidence.tsv",
    "FAT1_audit_A4_definition_summary.tsv": FAT1_OUT / "FAT1_audit_A4_definition_summary.tsv",
    "hg38-blacklist.v2.bed.gz": PROJECT / "Figures" / "inputs" / "reference" / "hg38-blacklist.v2.bed.gz",
}
# Results of the cluster step normal_depth_8p23. When they
# are absent the script says so (WARNING), leaves panel i out and writes "not computed".
OPTIONAL_SOURCES = {
    "normal_depth_8p23.tsv": PROJECT / "Supplementary_and_Extended_Data" / "EDF3_block" / "normal_depth_8p23" / "out" / "normal_depth_8p23.tsv",
    "genomicSuperDups.txt.gz": PROJECT / "Supplementary_and_Extended_Data" / "EDF3_block" / "normal_depth_8p23" / "out" / "genomicSuperDups.txt.gz",
    "gap.txt.gz": PROJECT / "Supplementary_and_Extended_Data" / "EDF3_block" / "normal_depth_8p23" / "out" / "gap.txt.gz",
}

# ============================== SETTINGS ====================================================
GROUPS = ["TW chewers", "TW never-chewers", "TCGA", "Mutographs"]
GROUP_COLOURS = {"TW chewers": "#2B7CD7", "TW never-chewers": "#8FBBEA", "TCGA": "#1B946A", "Mutographs": "#AC6009"}
GROUP_AXIS_LABEL = {"TW chewers": "TW-C", "TW never-chewers": "TW-N", "TCGA": "TCGA", "Mutographs": "Mut"}
REFERENCE_GROUP = "TW chewers"
OTHERS = [g for g in GROUPS if g != REFERENCE_GROUP]
EXCLUDED_PATIENTS = {"HNC3844"}                     # not OSCC: never used
GISTIC_RUNS = [("pooled", "Pooled"), ("TW", "TW"), ("TCGA", "TCGA"), ("Mutographs", "Mutographs")]
GISTIC_RUN_COHORT = {"TW": "TW", "TCGA": "TCGA", "Mutographs": "Mutographs"}
GISTIC_Q = 0.25                                     # q cut-off of the GISTIC2 runs
TEST_Q = 0.05                                       # panel C b: Benjamini-Hochberg q over all peaks and comparisons
BIN_BP = 1_000_000                                  # patient-level profiles
PURITY_HIGH = None                                  # WGD sensitivity: None = median purity of all tumours
ARM_EVENT_FRACTION = 0.50                           # as make_figure3.py
ARM_MINIMUM_COVERAGE = 0.70                         # as make_figure3.py
# name in Figure3_focal_loci_per_tumour.tsv, gene, chromosome, gene start, gene end, arm (GRCh38)
LOCI = [("FAT1", "FAT1", 4, 186_587_783, 186_726_696, "q"),
        ("CDKN2A", "CDKN2A", 9, 21_967_752, 21_995_301, "p"),
        ("8p23.2 (CSMD1)", "CSMD1", 8, 2_935_353, 4_994_972, "p"),
        ("11q13.3 (CCND1)", "CCND1", 11, 69_641_156, 69_654_474, "q"),
        ("EGFR", "EGFR", 7, 55_019_017, 55_211_628, "p")]
LOCUS_8P = "8p23.2 (CSMD1)"
VIEW_8P = (0, 12_000_000)                           # window drawn for 8p23.2
NORMAL_MIN_MAPQ = 20                                # the cluster step counts depth with MAPQ >= 0 and >= this
CHR_LEN = {
    1: 248956422, 2: 242193529, 3: 198295559, 4: 190214555, 5: 181538259, 6: 170805979,
    7: 159345973, 8: 145138636, 9: 138394717, 10: 133797422, 11: 135086622, 12: 133275309,
    13: 114364328, 14: 107043718, 15: 101991189, 16: 90338345, 17: 83257441, 18: 80373285,
    19: 58617616, 20: 64444167, 21: 46709983, 22: 50818468,
}
CENTROMERE = {
    1: 123_400_000, 2: 93_900_000, 3: 90_900_000, 4: 50_000_000, 5: 48_750_000, 6: 60_550_000,
    7: 60_100_000, 8: 45_200_000, 9: 43_850_000, 10: 39_800_000, 11: 53_400_000, 12: 35_500_000,
    13: 17_700_000, 14: 17_150_000, 15: 19_000_000, 16: 36_850_000, 17: 25_050_000,
    18: 18_450_000, 19: 26_150_000, 20: 28_050_000, 21: 11_950_000, 22: 15_550_000,
}
CHR_OFFSET = {}
_run = 0
for _c in range(1, 23):
    CHR_OFFSET[_c] = _run
    _run += CHR_LEN[_c]
GENOME_BP = _run

CN_CLASSES = ["Homozygous deletion", "Loss", "Baseline", "Gain", "Amplification"]
CN_COLOURS = ["#1F3D7A", "#8DB3DE", "#FFFFFF", "#F2A79E", "#B22222"]
NOT_COVERED = "#E4E4E4"
LOH_COLOUR = "#5B3A8C"
EXTENT_CLASSES = ["deep", "focal", "sub-arm", "arm-level"]
EXTENT_COLOURS = {"del": {"deep": "#1F3D7A", "focal": "#4C82C3", "sub-arm": "#9DBFE6", "arm-level": "#CFD4DA"},
                  "amp": {"deep": "#B22222", "focal": "#DD6B5E", "sub-arm": "#F2B3AA", "arm-level": "#CFD4DA"}}
EXTENT_LABELS = {"del": {"deep": "Homozygous deletion", "focal": "Focal loss (< 3 Mb)", "sub-arm": "Sub-arm loss",
                         "arm-level": "Arm-level loss"},
                 "amp": {"deep": "Amplification", "focal": "Focal gain (< 3 Mb)", "sub-arm": "Sub-arm gain",
                         "arm-level": "Arm-level gain"}}
LOH_EXTENT = ["focal", "sub-arm", "arm-level"]
LOH_EXTENT_COLOURS = {"focal": "#5B3A8C", "sub-arm": "#A58CC9", "arm-level": "#CFD4DA"}

FIGURE_WIDTH_IN = 7.2
FIGURE_FONT_RC = {   # the Figure 1 font block
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Helvetica Neue", "Liberation Sans", "DejaVu Sans"],
    "mathtext.default": "regular",
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
}
BASE_RC = {**FIGURE_FONT_RC, "font.size": 5.5, "axes.linewidth": 0.5, "axes.labelsize": 5.5,
           "xtick.labelsize": 5.0, "ytick.labelsize": 5.0, "xtick.major.width": 0.45,
           "ytick.major.width": 0.45, "xtick.major.size": 2, "ytick.major.size": 2}
# =============================================================================================

STATISTICS = []     # every number drawn and every test, per figure
WARNINGS = []


def warn(text):
    WARNINGS.append(text)
    print("WARNING: " + text)


def record(figure, panel, measure, **values):
    STATISTICS.append({"figure": figure, "panel": panel, "measure": measure, **values})


def refresh_inputs():
    INPUTS.mkdir(exist_ok=True)
    for name, source in {**SOURCES, **OPTIONAL_SOURCES}.items():
        if not source.exists():
            if name in SOURCES:
                warn(f"source not found, the copy in inputs/ is kept: {source}")
            continue
        shutil.copyfile(source, INPUTS / name)
        print(f"copied  {name}  <-  {source}")


def check_inputs():
    print("INPUT:")
    absent = []
    for name, source in SOURCES.items():
        path = INPUTS / name
        print(f"  {path}")
        if not path.exists():
            absent.append(str(path))
        elif source.exists() and source.read_bytes() != path.read_bytes():
            warn(f"inputs/{name} differs from its source {source} (run with --refresh-inputs to take the source)")
    for name, source in OPTIONAL_SOURCES.items():
        path = INPUTS / name
        if path.exists():
            print(f"  {path}")
            if source.exists() and source.read_bytes() != path.read_bytes():
                warn(f"inputs/{name} differs from its source {source} (run with --refresh-inputs to take the source)")
        else:
            warn(f"file not found: {path}  (result of normal_depth_8p23/run_8p23_normal_depth_tscc.sh; "
                 "the part of the 8p23.2 checks that needs it is written as 'not computed')")
    if absent:
        sys.exit("ERROR: input file(s) not found (run with --refresh-inputs, or copy them into inputs/):\n  "
                 + "\n  ".join(absent))


# ---------------------------------------------------------------------------------------------
def exact_ci(k, n, level=0.95):
    if n == 0:
        return float("nan"), float("nan")
    a = (1 - level) / 2
    low = 0.0 if k == 0 else float(stats.beta.ppf(a, k, n - k + 1))
    high = 1.0 if k == n else float(stats.beta.ppf(1 - a, k + 1, n - k))
    return low * 100, high * 100


def holm(p_values):
    p = np.asarray(p_values, float)
    out = np.full(len(p), np.nan)
    ok = np.where(np.isfinite(p))[0]
    order = ok[np.argsort(p[ok])]
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(order) - rank) * p[i]))
        out[i] = running
    return out


def benjamini_hochberg(p_values):
    p = np.asarray(p_values, float)
    out = np.full(len(p), np.nan)
    ok = np.where(np.isfinite(p))[0]
    order = ok[np.argsort(p[ok])]
    m = len(order)
    running = 1.0
    for rank in range(m - 1, -1, -1):
        i = order[rank]
        running = min(running, p[i] * m / (rank + 1))
        out[i] = running
    return out


def stars(p):
    if not np.isfinite(p):
        return ""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def fisher(k1, n1, k2, n2):
    """Fisher's exact P, odds ratio (group 1 / group 2; 0.5 added to every cell if one is 0) and its
    95% interval (Woolf, on the same cells)."""
    if not n1 or not n2:
        return float("nan"), float("nan"), float("nan"), float("nan")
    p = float(stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1])
    cells = np.array([k1, n1 - k1, k2, n2 - k2], float)
    if (cells == 0).any():
        cells = cells + 0.5
    a, b, c, d = cells
    log_or = np.log((a / b) / (c / d))
    se = np.sqrt((1 / cells).sum())
    return p, float(np.exp(log_or)), float(np.exp(log_or - 1.96 * se)), float(np.exp(log_or + 1.96 * se))


def prevalence_tests(figure, panel, measure, counts):
    """counts: {group: (events, n)}. Records the prevalences and TW chewers against each other group
    (Fisher, Holm over the three). Returns {group: Holm P}."""
    for group in GROUPS:
        k, n = counts[group]
        low, high = exact_ci(k, n)
        record(figure, panel, measure, kind="prevalence", group=group, n=n, events=k,
               percent=100 * k / n if n else np.nan, ci95_low=low, ci95_high=high)
    k1, n1 = counts[REFERENCE_GROUP]
    results = [fisher(k1, n1, *counts[g]) for g in OTHERS]
    adjusted = holm([r[0] for r in results])
    for group, r, p_holm in zip(OTHERS, results, adjusted):
        record(figure, panel, measure, kind="test", group=group, comparison=f"{REFERENCE_GROUP} vs {group}",
               test="Fisher exact", estimate=r[1], estimate_is="odds ratio (TW chewers / other)",
               ci95_low=r[2], ci95_high=r[3], p=r[0], p_holm=p_holm)
    return dict(zip(OTHERS, adjusted))


def distribution_tests(figure, panel, measure, values):
    """values: {group: array}. Records medians and TW chewers against each other group
    (Mann-Whitney U, Holm over the three). Returns {group: Holm P}."""
    for group in GROUPS:
        v = np.asarray(values[group], float)
        v = v[np.isfinite(v)]
        record(figure, panel, measure, kind="distribution", group=group, n=len(v),
               median=float(np.median(v)) if len(v) else np.nan,
               q1=float(np.percentile(v, 25)) if len(v) else np.nan,
               q3=float(np.percentile(v, 75)) if len(v) else np.nan)
    ref = np.asarray(values[REFERENCE_GROUP], float)
    ref = ref[np.isfinite(ref)]
    raw = []
    for group in OTHERS:
        other = np.asarray(values[group], float)
        other = other[np.isfinite(other)]
        if len(ref) and len(other):
            raw.append((float(stats.mannwhitneyu(ref, other, alternative="two-sided")[1]),
                        float(np.median(ref) - np.median(other))))
        else:
            raw.append((np.nan, np.nan))
    adjusted = holm([r[0] for r in raw])
    for group, r, p_holm in zip(OTHERS, raw, adjusted):
        record(figure, panel, measure, kind="test", group=group, comparison=f"{REFERENCE_GROUP} vs {group}",
               test="Mann-Whitney U", estimate=r[1], estimate_is="difference of medians (TW chewers - other)",
               p=r[0], p_holm=p_holm)
    return dict(zip(OTHERS, adjusted))


# ---------------------------------------------------------------------------------------------
def style_axis(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(pad=1.5)


def points(ax, value):
    """Points -> fraction of the axis height."""
    return value / (ax.get_position().height * ax.figure.get_figheight() * 72)


def table_row(ax, xs, texts, row, label, shift=0.0, fontsize=4.5):
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    y = -points(ax, 5.8 + row * 6.3 + shift)
    for x, text in zip(xs, texts):
        ax.text(x, y, str(text), transform=transform, ha="center", va="center", fontsize=fontsize, clip_on=False)
    if label:
        ax.text(-0.02, y, label, transform=ax.transAxes, ha="right", va="center", fontsize=fontsize, clip_on=False)


STRIP_PT = 15.4     # room of group_strip under an axis (points)
MAIN_FIGURE = os.environ.get("OSCC_NO_PANEL_LETTERS") == "1"     # the page the main figure is cut from


def group_strip(ax, xs, groups, width=0.58, horizontal=False):
    """A strip in the group colour and the short group name under each position (as in main Figure 3)."""
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    for x, group in zip(xs, groups):
        ax.add_patch(Rectangle((x - width / 2, -points(ax, 3.8)), width, points(ax, 2.8), transform=transform,
                               facecolor=GROUP_COLOURS[group], edgecolor="none", clip_on=False))
        ax.text(x, -points(ax, 4.8), GROUP_AXIS_LABEL[group], transform=transform, rotation=0 if horizontal else 90,
                ha="center", va="top", fontsize=5.0 if horizontal else 4.6, clip_on=False)
    ax.set_xticks([])


def panel_label(ax, letter, title, dx=-22, dy=6):
    if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1":     # letters are added when the page is composed
        letter = ""
    transform = ax.transAxes + ScaledTranslation(dx / 72, dy / 72, ax.figure.dpi_scale_trans)
    ax.text(0, 1, letter, transform=transform, fontsize=9, fontweight="bold", va="bottom", ha="left")
    ax.text(0, 1, title, transform=ax.transAxes + ScaledTranslation((dx + 11) / 72, (dy + 0.6) / 72,
                                                                    ax.figure.dpi_scale_trans),
            fontsize=6.5, va="bottom", ha="left")


def brackets(ax, x_of, p_holm):
    """Stars above a line that joins TW chewers and the group compared."""
    level = 0
    for group in OTHERS:
        mark = stars(p_holm.get(group, np.nan))
        if not mark:
            continue
        y = 1.0 + points(ax, 2.0 + level * 5.8)
        tick = points(ax, 1.4)
        transform = ax.get_xaxis_transform()
        ax.plot([x_of[REFERENCE_GROUP], x_of[REFERENCE_GROUP], x_of[group], x_of[group]], [y - tick, y, y, y - tick],
                transform=transform, color="black", linewidth=0.5, clip_on=False)
        ax.text((x_of[REFERENCE_GROUP] + x_of[group]) / 2, y - points(ax, 1.3), mark, transform=transform,
                ha="center", va="bottom", fontsize=5.5, clip_on=False)
        level += 1


def boxes(ax, figure, panel, measure, values, ylabel, ylim=None):
    rng = np.random.default_rng(1)
    p_holm = distribution_tests(figure, panel, measure, values)
    top = 0.0
    for x, group in enumerate(GROUPS):
        v = np.asarray(values[group], float)
        v = v[np.isfinite(v)]
        if not len(v):
            continue
        top = max(top, float(v.max()))
        ax.scatter(x + rng.uniform(-0.20, 0.20, len(v)), v, s=0.9, color=GROUP_COLOURS[group], alpha=0.32,
                   linewidths=0, zorder=2, rasterized=True)
        box = ax.boxplot([v], positions=[x], widths=0.58, patch_artist=True, showfliers=False, zorder=3,
                         medianprops={"color": "black", "linewidth": 0.75},
                         whiskerprops={"linewidth": 0.45, "color": "#333333"},
                         capprops={"linewidth": 0.0}, boxprops={"linewidth": 0.0})
        box["boxes"][0].set_facecolor(GROUP_COLOURS[group])
        box["boxes"][0].set_alpha(0.85)
    style_axis(ax)
    ax.set_xlim(-0.65, len(GROUPS) - 0.35)
    ax.set_ylim(*(ylim or (0, top * 1.08 if top > 0 else 1)))
    ax.set_ylabel(ylabel, labelpad=1.5)
    brackets(ax, {g: i for i, g in enumerate(GROUPS)}, p_holm)
    group_strip(ax, range(len(GROUPS)), GROUPS)


def group_legend(ax, sizes, **kw):
    handles = [Patch(facecolor=GROUP_COLOURS[g], edgecolor="none", label=f"{g} (n = {sizes[g]})") for g in GROUPS]
    return ax.legend(handles=handles, frameon=False, fontsize=5.0, handlelength=0.9, handleheight=0.8,
                     handletextpad=0.4, borderaxespad=0.0, **kw)


def save(fig, name, legend):
    for suffix in (".pdf", ".png"):
        fig.savefig(HERE / (name + suffix), dpi=400)
    plt.close(fig)
    (HERE / (name + "_legend.txt")).write_text(legend.strip() + "\n", encoding="utf-8")
    letter = name[4]
    rows = [r for r in STATISTICS if r["figure"] == letter]
    pd.DataFrame(rows).to_csv(HERE / (name + "_statistics.csv"), index=False)
    print(f"wrote {name}.pdf / .png, _legend.txt, _statistics.csv ({len(rows)} rows)")


# ---------------------------------------------------------------------------------------------
def drop_excluded(table, column="patient"):
    bad = table[column].astype(str).map(lambda p: any(p.startswith(x) for x in EXCLUDED_PATIENTS))
    if bad.any():
        warn(f"{int(bad.sum())} row(s) of excluded patients dropped: {sorted(set(table.loc[bad, column]))}")
    return table[~bad].copy()


def load():
    tumours = drop_excluded(pd.read_csv(INPUTS / "Figure3_per_tumour.tsv", sep="\t"))
    tumours = tumours.set_index("patient", drop=False).rename_axis(None)
    unknown = sorted(set(tumours["group"]) - set(GROUPS))
    if unknown:
        sys.exit(f"ERROR: group(s) not expected in Figure3_per_tumour.tsv: {unknown}")
    segments = drop_excluded(pd.read_csv(INPUTS / "ascat_segments.tsv.gz", sep="\t", dtype={"chr": str}))
    segments["chr"] = segments["chr"].str.replace("chr", "", regex=False)
    segments = segments[segments["chr"].isin([str(c) for c in range(1, 23)])].copy()
    segments["chr"] = segments["chr"].astype(int)
    segments["total"] = segments["nmajor"] + segments["nminor"]
    without = sorted(set(tumours.index[tumours["CN_evaluable"].astype(str) == "True"]) - set(segments["patient"]))
    if without:
        warn(f"{len(without)} tumour(s) marked CN-evaluable have no ASCAT segments in inputs/: {without[:5]}")
    loci = drop_excluded(pd.read_csv(INPUTS / "Figure3_focal_loci_per_tumour.tsv", sep="\t").fillna(""))
    arms = pd.read_csv(INPUTS / "Figure3_arm_frequencies.tsv", sep="\t")
    peaks = pd.read_csv(INPUTS / "Figure3_gistic_pooled_peaks.tsv", sep="\t")
    return tumours, segments, loci, arms, peaks


def sizes_of(tumours):
    return {g: int((tumours["group"] == g).sum()) for g in GROUPS}


# =============================== ED3-B =========================================================
def profile_matrices(tumours, segments, order):
    """Per tumour and 1-Mb bin (bin midpoint): copy-number class against the baseline, and LOH.
    Class: 0 homozygous deletion, 1 loss, 2 baseline, 3 gain, 4 amplification (total > 2 x ploidy + 1,
    the rule of Figure 2); -1 not covered."""
    edges, bin_chr, bin_mid = [], [], []
    for c in range(1, 23):
        n = int(np.ceil(CHR_LEN[c] / BIN_BP))
        bin_chr += [c] * n
        bin_mid += list(np.arange(n) * BIN_BP + BIN_BP // 2)
        edges.append(len(bin_chr))
    bin_chr, bin_mid = np.array(bin_chr), np.array(bin_mid)
    cn = np.full((len(order), len(bin_chr)), -1, int)
    loh = np.full((len(order), len(bin_chr)), -1, int)
    by_patient = dict(tuple(segments.groupby("patient")))
    first_bin = {c: (0 if c == 1 else edges[c - 2]) for c in range(1, 23)}
    for row, patient in enumerate(order):
        s = by_patient.get(patient)
        if s is None:
            continue
        neutral = float(tumours.at[patient, "neutral_total_CN"])
        ploidy = float(tumours.at[patient, "ploidy"])
        for c, start, end, total, minor in zip(s["chr"], s["startpos"], s["endpos"], s["total"], s["nminor"]):
            lo = first_bin[c] + int(np.ceil((start - BIN_BP // 2) / BIN_BP))
            hi = first_bin[c] + int(np.floor((end - BIN_BP // 2) / BIN_BP))
            lo = max(lo, first_bin[c])
            if hi < lo:
                continue
            if total == 0:
                k = 0
            elif total > 2 * ploidy + 1:
                k = 4
            elif total < neutral:
                k = 1
            elif total > neutral:
                k = 3
            else:
                k = 2
            cn[row, lo:hi + 1] = k
            loh[row, lo:hi + 1] = int(minor == 0 and total > 0)
    return cn, loh, edges


def figure_B(tumours, segments, arms):
    F = "B"
    sizes = sizes_of(tumours)
    evaluable = tumours[tumours["CN_evaluable"].astype(str) == "True"]
    if len(evaluable) < len(tumours):
        warn(f"ED3-B: {len(tumours) - len(evaluable)} tumour(s) without evaluable copy number are not drawn")
    fig = plt.figure(figsize=(FIGURE_WIDTH_IN, 9.3))
    outer = fig.add_gridspec(4, 1, height_ratios=[3.55, 2.05, 1.0, 1.0], left=0.075, right=0.985, top=0.965,
                             bottom=0.045, hspace=0.46)

    # ---- a: patient-level profiles ----
    order = []
    for group in GROUPS:
        part = evaluable[evaluable["group"] == group].sort_values(["FGA", "patient"])
        order += list(part["patient"])
    cn, loh, edges = profile_matrices(tumours, segments, order)
    grid_a = outer[0].subgridspec(1, 2, wspace=0.07)
    group_rows = np.cumsum([int((evaluable["group"] == g).sum()) for g in GROUPS])
    for column, (matrix, title) in enumerate([(cn, "Total copy number against the baseline"), (loh, "LOH (minor copy number 0)")]):
        ax = fig.add_subplot(grid_a[column])
        if column == 0:
            cmap = ListedColormap([NOT_COVERED] + CN_COLOURS)
            ax.imshow(matrix + 1, aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=5, rasterized=True)
        else:
            cmap = ListedColormap([NOT_COVERED, "#FFFFFF", LOH_COLOUR])
            ax.imshow(matrix + 1, aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=2, rasterized=True)
        starts = [0] + edges[:-1]
        for e in edges[:-1]:
            ax.axvline(e - 0.5, color="#555555", linewidth=0.25)
        for r in group_rows[:-1]:
            ax.axhline(r - 0.5, color="black", linewidth=0.5)
        ax.set_xticks([(a + b) / 2 - 0.5 for a, b in zip(starts, edges)])
        ax.set_xticklabels([str(c) if (c <= 12 or c % 2 == 0) else "" for c in range(1, 23)], fontsize=4.4)
        ax.tick_params(axis="x", length=0, pad=1.5)
        ax.set_yticks([])
        ax.set_xlabel("Chromosome", labelpad=1.5)
        ax.set_title(title, fontsize=5.5, pad=2.5)
        if column == 0:
            previous = 0
            transform = blended_transform_factory(ax.transAxes, ax.transData)
            for group, r in zip(GROUPS, group_rows):
                ax.add_patch(Rectangle((-0.022, previous - 0.5), 0.014, r - previous, transform=transform,
                                       facecolor=GROUP_COLOURS[group], edgecolor="none", clip_on=False))
                ax.text(-0.03, (previous + r) / 2 - 0.5, f"{GROUP_AXIS_LABEL[group]}\n{r - previous}", transform=transform,
                        ha="right", va="center", fontsize=4.6)
                previous = r
            panel_label(ax, "a", "Patient-level profiles", dx=-30, dy=9)
            handles = [Patch(facecolor=c, edgecolor="#888888", linewidth=0.3, label=l)
                       for l, c in zip(CN_CLASSES, CN_COLOURS)] + \
                      [Patch(facecolor=NOT_COVERED, edgecolor="none", label="Not covered")]
            ax.legend(handles=handles, frameon=False, fontsize=4.6, ncol=6, loc="upper left",
                      bbox_to_anchor=(0.0, -0.085), handlelength=0.9, handleheight=0.8, columnspacing=0.9,
                      handletextpad=0.35, borderaxespad=0.0)
        else:
            ax.legend(handles=[Patch(facecolor=LOH_COLOUR, edgecolor="none", label="LOH")], frameon=False,
                      fontsize=4.6, loc="upper left", bbox_to_anchor=(0.0, -0.085), handlelength=0.9,
                      handleheight=0.8, handletextpad=0.35, borderaxespad=0.0)
    for k, name in enumerate(CN_CLASSES):
        for group in GROUPS:
            rows = [i for i, p in enumerate(order) if tumours.at[p, "group"] == group]
            covered = (cn[rows] >= 0).sum()
            record(F, "a", f"share of covered bins: {name}", kind="summary", group=group, n=len(rows),
                   percent=100 * float((cn[rows] == k).sum() / covered) if covered else np.nan)

    # ---- b: arm-level frequencies ----
    grid_b = outer[1].subgridspec(3, 1, hspace=0.16)
    arm_names = list(dict.fromkeys(arms["arm"]))
    for row, (event, label) in enumerate([("gain", "Gain"), ("loss", "Loss"), ("LOH", "LOH")]):
        ax = fig.add_subplot(grid_b[row])
        part = arms[arms["event"] == event]
        if part.empty:
            warn(f"ED3-B panel b: no rows for '{event}' in Figure3_arm_frequencies.tsv")
        for group in GROUPS:
            g = part[part["group"] == group].set_index("arm").reindex(arm_names)
            ax.plot(range(len(arm_names)), g["percent"], color=GROUP_COLOURS[group], linewidth=0.7, marker="o",
                    markersize=1.6, markeredgewidth=0, label=group)
            for arm, r in g.iterrows():
                record(F, "b", f"arm {label}", kind="prevalence", group=group, item=arm, n=r["evaluable_n"],
                       events=r["events"], percent=r["percent"])
        style_axis(ax)
        ax.set_xlim(-0.6, len(arm_names) - 0.4)
        ax.set_ylim(0, 100)
        ax.set_yticks([0, 50, 100])
        ax.set_ylabel(f"{label} (%)", labelpad=1.5)
        for x in range(len(arm_names)):
            if arm_names[x].endswith("p") or arm_names[x][:-1] in ("13", "14", "15", "21", "22"):
                ax.axvline(x - 0.5, color="#DDDDDD", linewidth=0.3, zorder=0)
        if row < 2:
            ax.set_xticks([])
        else:
            ax.set_xticks(range(len(arm_names)))
            ax.set_xticklabels(arm_names, rotation=90, fontsize=4.4)
            ax.set_xlabel("Chromosome arm", labelpad=1.5)
        if row == 0:
            panel_label(ax, "b", "Arm-level frequencies (percent of evaluable tumours)", dx=-30)
            group_legend(ax, sizes, ncol=4, loc="lower right", bbox_to_anchor=(1.0, 1.02), columnspacing=1.0)

    # ---- c: CN and LOH subtype distributions ----
    measures = [("FGA_gain", "Gained"), ("FGA_loss", "Lost"), ("LOH_copy_neutral", "Copy-neutral LOH"),
                ("LOH_deletion_associated", "Deletion-associated\nLOH"), ("LOH_with_gain", "LOH with gain"),
                ("homozygous_deletion", "Homozygous\ndeletion")]
    grid_c = outer[2].subgridspec(1, len(measures), wspace=0.62)
    for i, (column, label) in enumerate(measures):
        ax = fig.add_subplot(grid_c[i])
        values = {g: evaluable.loc[evaluable["group"] == g, column].to_numpy(float) * 100 for g in GROUPS}
        boxes(ax, F, "c", f"{label.replace(chr(10), ' ')} (percent of the covered autosomes)", values,
              "Genome (%)" if i == 0 else "")
        ax.set_title(label, fontsize=5.2, pad=14.5)
        if i == 0:
            panel_label(ax, "c", "Copy-number and LOH subtypes", dx=-30, dy=31)

    # ---- d: purity, ploidy, WGD sensitivity ----
    grid_d = outer[3].subgridspec(1, 4, width_ratios=[1, 1, 1.75, 2.6], wspace=0.5)
    ax = fig.add_subplot(grid_d[0])
    boxes(ax, F, "d", "Purity", {g: evaluable.loc[evaluable["group"] == g, "purity"].to_numpy(float) for g in GROUPS},
          "Purity", ylim=(0, 1.05))
    panel_label(ax, "d", "Purity, ploidy and WGD sensitivity", dx=-30, dy=22)
    ax = fig.add_subplot(grid_d[1])
    boxes(ax, F, "d", "Ploidy", {g: evaluable.loc[evaluable["group"] == g, "ploidy"].to_numpy(float) for g in GROUPS},
          "Ploidy")

    ax = fig.add_subplot(grid_d[2])
    for group in GROUPS:
        part = evaluable[evaluable["group"] == group]
        ax.scatter(part["LOH_burden"] * 100, part["ploidy"], s=2.2, color=GROUP_COLOURS[group], alpha=0.7,
                   linewidths=0, rasterized=True)
    x = np.array([0.0, 100.0])
    ax.plot(x, -1.5 * x / 100 + 3, color="black", linewidth=0.5)
    ax.plot(x, -2.5 * x / 100 + 5, color="black", linewidth=0.5, linestyle=(0, (3, 2)))
    style_axis(ax)
    ax.set_xlim(0, 100)
    ax.set_ylim(1, max(6.0, float(evaluable["ploidy"].max()) * 1.03))
    ax.set_xlabel("LOH burden (% of the covered autosomes)", labelpad=1.5)
    ax.set_ylabel("Ploidy", labelpad=1.5)
    ax.text(0.98, 0.97, "solid: one doubling\ndashed: two doublings", transform=ax.transAxes, ha="right", va="top",
            fontsize=4.5)

    ax = fig.add_subplot(grid_d[3])
    cut = float(tumours["purity"].median()) if PURITY_HIGH is None else PURITY_HIGH
    segment_wgd = np.where(evaluable["ploidy_from_segments"] > -1.5 * evaluable["LOH_burden"] + 3, 1, 0)
    choices = [("Rule used (ploidy of the profile)", evaluable["WGD"].to_numpy() >= 1, np.ones(len(evaluable), bool), "o"),
               ("Ploidy from the segments", segment_wgd >= 1, np.ones(len(evaluable), bool), "s"),
               (f"Purity >= {cut:.2f} only", evaluable["WGD"].to_numpy() >= 1, evaluable["purity"].to_numpy() >= cut, "^"),
               (f"Purity < {cut:.2f} only", evaluable["WGD"].to_numpy() >= 1, evaluable["purity"].to_numpy() < cut, "v")]
    changed = int((segment_wgd.astype(bool) != (evaluable["WGD"].to_numpy() >= 1)).sum())
    record(F, "d", "WGD call differs between profile ploidy and segment ploidy", kind="summary", group="All",
           n=len(evaluable), events=changed)
    offsets = np.linspace(-0.27, 0.27, len(choices))
    for c, (label, is_wgd, keep, marker) in enumerate(choices):
        counts = {}
        for group in GROUPS:
            mask = (evaluable["group"] == group).to_numpy() & keep
            counts[group] = (int(is_wgd[mask].sum()), int(mask.sum()))
        prevalence_tests(F, "d", f"WGD, {label}", counts)
        for g, group in enumerate(GROUPS):
            k, n = counts[group]
            if not n:
                continue
            low, high = exact_ci(k, n)
            ax.plot([g + offsets[c]] * 2, [low, high], color=GROUP_COLOURS[group], linewidth=0.7)
            ax.plot(g + offsets[c], 100 * k / n, marker=marker, markersize=3.0, color=GROUP_COLOURS[group],
                    markeredgecolor="black", markeredgewidth=0.3, linestyle="none")
        ax.plot([], [], marker=marker, markersize=3.0, color="#888888", markeredgecolor="black", markeredgewidth=0.3,
                linestyle="none", label=label)
    style_axis(ax)
    ax.set_xlim(-0.6, len(GROUPS) - 0.4)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Tumours with WGD (%)", labelpad=1.5)
    group_strip(ax, range(len(GROUPS)), GROUPS, width=0.7)
    ax.legend(frameon=False, fontsize=4.4, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, handletextpad=0.2,
              columnspacing=0.8, borderaxespad=0.0)

    legend = f"""
Extended Data Figure 3B | Allele-specific copy number.
a, Copy-number profiles of the {len(order)} tumours with evaluable ASCAT copy number (rows; groups from top:
{', '.join(f'{g} (n = {int((evaluable["group"] == g).sum())})' for g in GROUPS)}; within a group by fraction of genome
altered), chromosomes 1-22 in {BIN_BP // 1_000_000}-Mb bins. Left, total copy number against the genome-doubling baseline of
the tumour (2, 4 or 8): homozygous deletion (total 0), loss, baseline, gain, amplification (total > 2 x ploidy + 1).
Right, loss of heterozygosity (minor copy number 0). b, Percentage of evaluable tumours with an arm-level gain,
loss or LOH (at least {int(ARM_EVENT_FRACTION * 100)}% of the covered arm; arms covered over at least {int(ARM_MINIMUM_COVERAGE * 100)}%), by group; the calls
are those of Fig. 3b. c, Percentage of the covered autosomes that is gained, lost, in copy-neutral LOH, in
deletion-associated LOH, in LOH with gain, or homozygously deleted. d, Purity and ploidy by group; ploidy against
LOH burden with the two lines of the whole-genome-doubling rule; and the percentage of tumours with WGD under the
rule used, with the ploidy recomputed from the segments, and in tumours with purity at or above and below
{cut:.2f} (the median of all tumours), with exact 95% confidence intervals. The WGD call differs between the two ploidy sources
in {changed} tumour(s). Boxes: median and quartiles, whiskers to 1.5 x the interquartile range, points are tumours.
Stars: TW chewers against the group joined by the line, two-sided Mann-Whitney U test, Holm-adjusted over the
three comparisons (* P < 0.05, ** P < 0.01, *** P < 0.001). All numbers and tests, including those of the WGD
prevalences (Fisher's exact test), are in EDF3B_allele_specific_CN_statistics.csv.
"""
    save(fig, "EDF3B_allele_specific_CN", legend)


# =============================== ED3-C =========================================================
def parse_limits(text):
    m = re.search(r"chr(\w+):(\d+)-(\d+)", str(text))
    return (m.group(1), int(m.group(2)), int(m.group(3))) if m else (None, np.nan, np.nan)


def read_lesions(path):
    """Peaks of an all_lesions file (the '- CN values' rows are not used) and its sample columns."""
    raw = pd.read_csv(path, sep="\t", dtype=str)
    raw = raw.loc[:, [c for c in raw.columns if c.strip() and not c.startswith("Unnamed")]]
    raw.columns = [c.strip() for c in raw.columns]
    raw = raw[~raw["Unique Name"].str.contains("CN values")]
    rows = []
    for r in raw.itertuples(index=False):
        chrom, a, b = parse_limits(r[2])
        if chrom is None or not chrom.isdigit():
            continue
        rows.append({"direction": "amp" if r[0].strip().startswith("Amplification") else "del",
                     "band": r[1].strip(), "chr": int(chrom), "wide_start": a, "wide_end": b, "q": float(r[5])})
    return pd.DataFrame(rows), list(raw.columns[9:])


def read_scores(path):
    s = pd.read_csv(path, sep="\t")
    s.columns = [c.strip() for c in s.columns]
    s["chr"] = pd.to_numeric(s["Chromosome"].astype(str).str.strip(), errors="coerce")
    s = s[s["chr"].isin(range(1, 23))].copy()
    s["chr"] = s["chr"].astype(int)
    s["direction"] = np.where(s["Type"].str.strip().str.lower() == "amp", "amp", "del")
    s["height"] = np.sqrt(np.clip(s["-log10(q-value)"].astype(float), 0, None))
    s["x0"] = s["chr"].map(CHR_OFFSET) + s["Start"]
    s["x1"] = s["chr"].map(CHR_OFFSET) + s["End"]
    return s


def step_xy(part):
    xs, ys = [], []
    previous = None
    for a, b, y in zip(part["x0"], part["x1"], part["height"]):
        if previous is not None and a - previous > 2e6:
            xs += [previous, a]
            ys += [0.0, 0.0]
        xs += [a, b]
        ys += [y, y]
        previous = b
    return np.array(xs), np.array(ys)


def locus_table(tumours, segments, loci):
    """One row per tumour and locus: event and extent (from Figure 3) and whether the arm of the locus is
    gained / lost over at least half of its covered length (computed here from the segments)."""
    by_patient = dict(tuple(segments.groupby("patient")))
    rows = []
    for name, gene, chrom, _, _, arm in LOCI:
        part = loci[loci["locus"] == name]
        if part.empty:
            sys.exit(f"ERROR: locus '{name}' is not in Figure3_focal_loci_per_tumour.tsv "
                     f"(it has: {sorted(set(loci['locus']))})")
        lo, hi = (0, CENTROMERE[chrom]) if arm == "p" else (CENTROMERE[chrom], CHR_LEN[chrom])
        for r in part.itertuples(index=False):
            if r.patient not in tumours.index:
                continue
            s = by_patient.get(r.patient)
            share, covered = np.nan, 0.0
            if s is not None:
                s = s[s["chr"] == chrom]
                overlap = np.clip(np.minimum(s["endpos"], hi) - np.maximum(s["startpos"], lo) + 1, 0, None).to_numpy(float)
                covered = overlap.sum() / (hi - lo)
                neutral = float(tumours.at[r.patient, "neutral_total_CN"])
                state = (s["total"] < neutral) if r.direction == "del" else (s["total"] > neutral)
                share = float(overlap[state.to_numpy()].sum() / overlap.sum()) if overlap.sum() > 0 else np.nan
            rows.append({"patient": r.patient, "group": tumours.at[r.patient, "group"], "locus": name, "gene": gene,
                         "direction": r.direction, "event": r.event, "extent": r.extent_of_event,
                         "arm": f"{chrom}{arm}", "arm_share_in_state": share, "arm_covered": covered,
                         "arm_level_change": bool(np.isfinite(share) and share >= ARM_EVENT_FRACTION)})
    table = pd.DataFrame(rows)
    not_covered = table[table["event"] == "not covered"]
    if len(not_covered):
        warn(f"{len(not_covered)} tumour-locus pair(s) not covered by ASCAT are left out of the locus denominators")
    return table[table["event"] != "not covered"].copy()


SENSITIVITY = [("all", "All events"), ("focal", "Focal events only (< 3 Mb)"),
               ("no_arm", "Tumours without an arm-level change of the arm")]


def locus_counts(part, definition):
    """{group: (events, n)} for one locus under one definition."""
    counts = {}
    for group in GROUPS:
        g = part[part["group"] == group]
        if definition == "all":
            counts[group] = (int((g["event"] != "none").sum()), len(g))
        elif definition == "focal":
            counts[group] = (int((g["extent"] == "focal").sum()), len(g))
        else:
            g = g[~g["arm_level_change"]]
            counts[group] = (int((g["event"] != "none").sum()), len(g))
    return counts


def figure_C(tumours, peaks, locus_calls):
    F = "C"
    sizes = sizes_of(tumours)
    fig = plt.figure(figsize=(FIGURE_WIDTH_IN, 9.0))
    outer = fig.add_gridspec(3, 1, height_ratios=[3.9, 1.5, 2.9], left=0.085, right=0.985, top=0.955, bottom=0.0,
                             hspace=0.33)

    # ---- a: pooled and cohort-specific profiles ----
    grid_a = outer[0].subgridspec(len(GISTIC_RUNS), 1, hspace=0.2)
    colours = {"amp": ("#C0392B", "#EDC9C4"), "del": ("#2E6DB4", "#C6D8EC")}
    q_line = np.sqrt(-np.log10(GISTIC_Q))
    for row, (run, label) in enumerate(GISTIC_RUNS):
        ax = fig.add_subplot(grid_a[row])
        scores = read_scores(INPUTS / f"gistic_scores_{run}.gistic")
        run_peaks, samples = read_lesions(INPUTS / f"gistic_lesions_{run}.txt")
        expected = len(tumours) if run == "pooled" else int((tumours["cohort"] == GISTIC_RUN_COHORT[run]).sum())
        if len(samples) != expected:
            warn(f"ED3-C: the {label} GISTIC run has {len(samples)} tumours, the cohort of Figure 3 has {expected}")
        if any(any(str(s).startswith(x) for x in EXCLUDED_PATIENTS) for s in samples):
            warn(f"ED3-C: the {label} GISTIC run contains an excluded patient ({sorted(EXCLUDED_PATIENTS)})")
        top = {}
        for kind, sign in (("amp", 1.0), ("del", -1.0)):
            part = scores[scores["direction"] == kind].sort_values("x0")
            xs, ys = step_xy(part)
            ax.fill_between(xs, 0, sign * ys, where=ys < q_line, color=colours[kind][1], linewidth=0)
            ax.fill_between(xs, 0, sign * np.where(ys >= q_line, ys, 0), facecolor=colours[kind][0],
                            edgecolor=colours[kind][0], linewidth=0.3)
            top[kind] = float(ys.max()) if len(ys) else 1.0
        limit = max(top.values()) * 1.12
        for kind, sign in (("amp", 1.0), ("del", -1.0)):        # peak boundaries: bars at the edge of the track
            for p in run_peaks[run_peaks["direction"] == kind].itertuples(index=False):
                x0, x1 = CHR_OFFSET[p.chr] + p.wide_start, CHR_OFFSET[p.chr] + p.wide_end
                ax.plot([x0, max(x1, x0 + 2.5e6)], [sign * limit * 0.985] * 2, color=colours[kind][0], linewidth=1.3,
                        solid_capstyle="butt")
            record(F, "a", f"{label} run: {('amplification' if kind == 'amp' else 'deletion')} peaks with q < {GISTIC_Q}",
                   kind="summary", group=label, n=len(samples), events=int((run_peaks["direction"] == kind).sum()))
        for c in range(2, 23):
            ax.axvline(CHR_OFFSET[c], color="#BBBBBB", linewidth=0.3, zorder=0)
        ax.axhline(0, color="black", linewidth=0.4)
        for y in (q_line, -q_line):
            ax.axhline(y, color="#666666", linewidth=0.35, linestyle=(0, (3, 2)))
        ax.set_xlim(0, GENOME_BP)
        ax.set_ylim(-limit, limit)
        ticks = [t for t in (1e-100, 1e-30, 1e-10) if limit * 0.45 < np.sqrt(-np.log10(t)) < limit * 0.92][:1] or [1e-10]
        positions = [np.sqrt(-np.log10(t)) for t in ticks]
        ax.set_yticks([-p for p in positions] + [0] + positions)
        ax.set_yticklabels([f"$10^{{{int(np.log10(t))}}}$" for t in ticks] + ["1"] + [f"$10^{{{int(np.log10(t))}}}$" for t in ticks],
                           fontsize=4.4)
        style_axis(ax)
        ax.spines["bottom"].set_visible(False)
        ax.set_ylabel(f"{label}\n(n = {len(samples)})\nq value", labelpad=1.5, fontsize=5.0)
        ax.set_xticks([])
        if row == 0:
            panel_label(ax, "a", "GISTIC2 profiles: pooled run and cohort-specific runs", dx=-34, dy=14)
            ax.legend(handles=[Patch(facecolor=colours["amp"][0], label="Amplification"),
                               Patch(facecolor=colours["del"][0], label="Deletion"),
                               plt.Line2D([], [], color="#666666", linewidth=0.5, linestyle=(0, (3, 2)), label=f"q = {GISTIC_Q}"),
                               plt.Line2D([], [], color="#444444", linewidth=1.3, label="Wide peak (boundaries)")],
                      frameon=False, fontsize=4.8, ncol=4, loc="lower right", bbox_to_anchor=(1.0, 1.17),
                      handlelength=1.2, columnspacing=1.0, handletextpad=0.4, borderaxespad=0.0)
            transform = blended_transform_factory(ax.transData, ax.transAxes)
            for name, gene, chrom, start, end, _ in LOCI:
                x = CHR_OFFSET[chrom] + (start + end) / 2
                ax.plot([x, x], [1.0, 1.045], transform=transform, color="#222222", linewidth=0.4, clip_on=False)
                ax.text(x, 1.06, gene, transform=transform, ha="center", va="bottom", fontsize=4.4, color="#222222",
                        fontstyle="italic")
        if row == len(GISTIC_RUNS) - 1:
            ax.set_xticks([CHR_OFFSET[c] + CHR_LEN[c] / 2 for c in range(1, 23)])
            ax.set_xticklabels([str(c) for c in range(1, 23)], fontsize=4.6)
            ax.tick_params(axis="x", length=0, pad=1.5)
            ax.set_xlabel("Chromosome", labelpad=1.5)

    # ---- b: common region set ----
    peaks = peaks.copy()
    peaks["order"] = np.where(peaks["direction"] == "amp", 0, 1) * 1e12 + peaks["chr"].astype(float).map(
        lambda c: CHR_OFFSET.get(int(c), 0)) + peaks["wide_start"]
    peaks = peaks.sort_values("order").reset_index(drop=True)
    columns = {"TW chewers": "TW_chewers", "TW never-chewers": "TW_never_chewers", "TCGA": "TCGA", "Mutographs": "Mutographs"}
    percent = np.array([[100 * r[f"events_{columns[g]}"] / r[f"n_{columns[g]}"] if r[f"n_{columns[g]}"] else np.nan
                         for _, r in peaks.iterrows()] for g in GROUPS])
    tests = []
    for i, r in peaks.iterrows():
        k1, n1 = int(r[f"events_{columns[REFERENCE_GROUP]}"]), int(r[f"n_{columns[REFERENCE_GROUP]}"])
        raw = [fisher(k1, n1, int(r[f"events_{columns[g]}"]), int(r[f"n_{columns[g]}"])) for g in OTHERS]
        adjusted = holm([x[0] for x in raw])
        for group, x, p_holm in zip(OTHERS, raw, adjusted):
            tests.append({"i": i, "group": group, "p": x[0], "or": x[1], "low": x[2], "high": x[3], "p_holm": p_holm})
    tests = pd.DataFrame(tests)
    tests["q_BH"] = benjamini_hochberg(tests["p"])
    for i, r in peaks.iterrows():
        item = f"{r['peak']} {r['band']} chr{r['chr']}:{int(r['wide_start'])}-{int(r['wide_end'])}"
        for g, group in enumerate(GROUPS):
            k, n = int(r[f"events_{columns[group]}"]), int(r[f"n_{columns[group]}"])
            low, high = exact_ci(k, n)
            record(F, "b", "event in the wide peak of the pooled run", kind="prevalence", group=group, item=item, n=n,
                   events=k, percent=percent[g, i], ci95_low=low, ci95_high=high)
        for t in tests[tests["i"] == i].itertuples(index=False):
            record(F, "b", "event in the wide peak of the pooled run", kind="test", group=t.group, item=item,
                   comparison=f"{REFERENCE_GROUP} vs {t.group}", test="Fisher exact", estimate=t[3],
                   estimate_is="odds ratio (TW chewers / other)", ci95_low=t.low, ci95_high=t.high, p=t.p,
                   p_holm=t.p_holm, q_BH_all_peaks_and_comparisons=t.q_BH)
    grid_b = outer[1].subgridspec(2, 1, height_ratios=[len(GROUPS), len(OTHERS)], hspace=0.06)
    ax = fig.add_subplot(grid_b[0])
    cmap = LinearSegmentedColormap.from_list("share", ["#FFFFFF", "#3F4A5A"])
    image = ax.imshow(percent, aspect="auto", cmap=cmap, vmin=0, vmax=max(60.0, float(np.nanmax(percent))),
                      interpolation="nearest")
    ax.set_yticks(range(len(GROUPS)))
    ax.set_yticklabels([GROUP_AXIS_LABEL[g] for g in GROUPS], fontsize=4.8)
    ax.set_xticks([])
    ax.tick_params(length=0)
    n_amp = int((peaks["direction"] == "amp").sum())
    ax.axvline(n_amp - 0.5, color="black", linewidth=0.6)
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    ax.text((n_amp - 1) / 2, 1.04, f"Amplification peaks ({n_amp})", transform=transform, ha="center", va="bottom",
            fontsize=5.0, color=colours["amp"][0])
    ax.text(n_amp + (len(peaks) - n_amp - 1) / 2, 1.04, f"Deletion peaks ({len(peaks) - n_amp})", transform=transform,
            ha="center", va="bottom", fontsize=5.0, color=colours["del"][0])
    panel_label(ax, "b", "Common region set: tumours with an event in each wide peak of the pooled run", dx=-34, dy=13)
    bar = fig.colorbar(image, ax=ax, fraction=0.012, pad=0.008)
    bar.set_label("Tumours (%)", fontsize=4.6, labelpad=1.5)
    bar.ax.tick_params(labelsize=4.4, length=1.5, width=0.4)
    bar.outline.set_linewidth(0.4)
    ax_t = fig.add_subplot(grid_b[1])
    ax_t.set_position([ax.get_position().x0, ax_t.get_position().y0, ax.get_position().width, ax_t.get_position().height])
    ax_t.set_xlim(-0.5, len(peaks) - 0.5)
    ax_t.set_ylim(len(OTHERS) - 0.5, -0.5)
    for y, group in enumerate(OTHERS):
        part = tests[(tests["group"] == group) & (tests["q_BH"] < TEST_Q)]
        up = part[part["or"] > 1]
        down = part[part["or"] <= 1]
        ax_t.scatter(up["i"], [y] * len(up), marker="^", s=5, color="black", linewidths=0)
        ax_t.scatter(down["i"], [y] * len(down), marker="v", s=5, facecolor="white", edgecolor="black", linewidths=0.4)
        ax_t.axhline(y, color="#E2E2E2", linewidth=0.3, zorder=0)
    ax_t.set_yticks(range(len(OTHERS)))
    ax_t.set_yticklabels([f"TW-C vs {GROUP_AXIS_LABEL[g]}" for g in OTHERS], fontsize=4.6)
    ax_t.set_xticks(range(len(peaks)))
    ax_t.set_xticklabels(peaks["band"], rotation=90, fontsize=3.9)
    ax_t.tick_params(length=0, pad=1.5)
    for side in ("top", "right", "left", "bottom"):
        ax_t.spines[side].set_visible(False)
    n_significant = int((tests["q_BH"] < TEST_Q).sum())

    # ---- c: focal versus broad ----
    ax = fig.add_subplot(outer[2])
    ax.set_axis_off()
    panel_label(ax, "c", "Focal versus broad events at the loci of Fig. 3b", dx=-34, dy=4)
    col_x = [0.40, 0.475, 0.55, 0.625]
    test_x = [0.74, 0.845, 0.95]
    n_rows = len(LOCI) * len(SENSITIVITY)
    row_h = 0.9 / (n_rows + 1.6)
    y_header = 0.97
    for x, group in zip(col_x, GROUPS):
        ax.add_patch(Rectangle((x - 0.034, y_header - 0.012), 0.068, 0.02, transform=ax.transAxes,
                               facecolor=GROUP_COLOURS[group], edgecolor="none", clip_on=False))
        ax.text(x, y_header - 0.022, GROUP_AXIS_LABEL[group], transform=ax.transAxes, ha="center", va="top", fontsize=4.8)
    ax.text(np.mean(col_x), y_header + 0.02, "Tumours with the event: events / n (%)", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=5.0)
    ax.text(np.mean(test_x), y_header + 0.02, "TW chewers against the group: odds ratio (Holm P)",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=5.0)
    for x, group in zip(test_x, OTHERS):
        ax.text(x, y_header - 0.022, GROUP_AXIS_LABEL[group], transform=ax.transAxes, ha="center", va="top", fontsize=4.8)
    y = y_header - 0.022 - row_h * 1.25
    shade = LinearSegmentedColormap.from_list("cell", ["#FFFFFF", "#8A95A5"])
    for l, (name, gene, chrom, _, _, arm) in enumerate(LOCI):
        part = locus_calls[locus_calls["locus"] == name]
        direction = part["direction"].iloc[0]
        ax.text(0.0, y - row_h * (len(SENSITIVITY) - 1) / 2, f"{name}\n{'deletion' if direction == 'del' else 'gain'}, arm {chrom}{arm}",
                transform=ax.transAxes, ha="left", va="center", fontsize=5.2, fontweight="bold")
        for definition, label in SENSITIVITY:
            counts = locus_counts(part, definition)
            p_holm = prevalence_tests(F, "c", f"{name}: {label}", counts)
            ax.text(0.345, y, label, transform=ax.transAxes, ha="right", va="center", fontsize=4.8)
            for x, group in zip(col_x, GROUPS):
                k, n = counts[group]
                share = k / n if n else np.nan
                ax.add_patch(Rectangle((x - 0.0365, y - row_h * 0.46), 0.073, row_h * 0.92, transform=ax.transAxes,
                                       facecolor=shade(share if np.isfinite(share) else 0), edgecolor="none"))
                ax.text(x, y, f"{k}/{n} ({100 * share:.0f})" if n else "NA", transform=ax.transAxes, ha="center",
                        va="center", fontsize=4.6)
            for x, group in zip(test_x, OTHERS):
                r = [s for s in STATISTICS if s["figure"] == F and s["panel"] == "c" and s["measure"] == f"{name}: {label}"
                     and s.get("kind") == "test" and s["group"] == group][-1]
                p = r["p_holm"]
                text = f"{r['estimate']:.2f} ({'%.2g' % p}){stars(p)}" if np.isfinite(p) else "NA"
                ax.text(x, y, text, transform=ax.transAxes, ha="center", va="center", fontsize=4.6,
                        fontweight="bold" if np.isfinite(p) and p < 0.05 else "normal")
            y -= row_h
        if l < len(LOCI) - 1:
            ax.plot([0, 1], [y + row_h * 0.5] * 2, transform=ax.transAxes, color="#BBBBBB", linewidth=0.4, clip_on=False)

    legend = f"""
Extended Data Figure 3C | Recurrent copy-number regions (GISTIC2).
a, q values of the pooled GISTIC2 run ({len(tumours)} tumours) and of the three cohort-specific runs along chromosomes
1-22: amplifications upwards, deletions downwards, in full colour where q < {GISTIC_Q} (dashed lines); the height is the
square root of -log10(q) so that weaker peaks stay visible. Bars at the edge of each track mark the wide peaks
(peak boundaries; coordinates in Supplementary Table 11). The genes of the loci of Fig. 3b are named on the pooled
track. A peak that is significant in one cohort and not in another is not evidence of a difference between
cohorts: differences are tested in b within one common region set. b, Common region set: the wide peaks of the
pooled run. Percentage of tumours of each group with an event in the peak (ASCAT copy number below, for a deletion peak, or
above, for an amplification peak, the baseline of the tumour). Below, TW chewers against each other group (Fisher's exact test): a filled triangle marks a peak
more frequent in TW chewers, an open triangle one less frequent, at a Benjamini-Hochberg q < {TEST_Q} over all
{len(peaks)} peaks x 3 comparisons ({n_significant} of {len(tests)} tests). c, Focal versus broad events at the five loci of Fig. 3b (intervals: the
wide peak of the pooled run; calls from the ASCAT segments against the genome-doubling baseline). For each locus:
all events; focal events only (run of adjacent segments in the state shorter than 3 Mb); and all events in the
tumours in which less than {int(ARM_EVENT_FRACTION * 100)}% of the covered chromosome arm is in that state (no arm-level change). Cells: tumours with
the event / tumours (percent). Right: odds ratio of TW chewers against the group and Holm-adjusted P of Fisher's
exact test over the three comparisons (* P < 0.05, ** P < 0.01, *** P < 0.001). Confidence intervals and
unadjusted P values are in EDF3C_GISTIC_statistics.csv. Exposure models are in Fig. 6.
"""
    save(fig, "EDF3C_GISTIC", legend)


# =============================== ED3-D =========================================================
def stacked_extent(ax, part, direction, figure, panel, measure, horizontal=False):
    """Stacked percentage of tumours by event class, one bar per group."""
    bottoms = np.zeros(len(GROUPS))
    ns = [int((part["group"] == g).sum()) for g in GROUPS]
    for cls in EXTENT_CLASSES:
        ks = [int(((part["group"] == g) & (part["event"] == cls)).sum()) for g in GROUPS]
        share = np.array([100 * k / n if n else 0 for k, n in zip(ks, ns)])
        ax.bar(range(len(GROUPS)), share, bottom=bottoms, width=0.62, color=EXTENT_COLOURS[direction][cls], linewidth=0)
        bottoms += share
        prevalence_tests(figure, panel, f"{measure}: {EXTENT_LABELS[direction][cls]}", dict(zip(GROUPS, zip(ks, ns))))
    any_counts = {g: (int(((part["group"] == g) & (part["event"] != "none")).sum()), n) for g, n in zip(GROUPS, ns)}
    p_holm = prevalence_tests(figure, panel, f"{measure}: any event", any_counts)
    style_axis(ax)
    ax.set_xlim(-0.6, len(GROUPS) - 0.4)
    ax.set_ylim(0, max(50.0, float(np.ceil(bottoms.max() / 10) * 10)))
    brackets(ax, {g: i for i, g in enumerate(GROUPS)}, p_holm)
    group_strip(ax, range(len(GROUPS)), GROUPS, width=0.62, horizontal=horizontal)
    table_row(ax, range(len(GROUPS)), [any_counts[g][0] for g in GROUPS], 0, "events", shift=STRIP_PT)
    table_row(ax, range(len(GROUPS)), ns, 1, "n", shift=STRIP_PT)


def read_intervals(name, chrom_column, start_column, end_column, chrom):
    path = INPUTS / name
    if not path.exists():
        return None
    with gzip.open(path, "rt") as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle if line.strip() and not line.startswith("#")]
    out = [(int(r[start_column]), int(r[end_column])) for r in rows if r[chrom_column] == chrom]
    return sorted(out)


def covered_bp(intervals, start, end):
    """Bases of [start, end] covered by the union of the intervals."""
    clipped = sorted((max(a, start), min(b, end)) for a, b in intervals if b > start and a < end)
    total, position = 0, start
    for a, b in clipped:
        a = max(a, position)
        if b > a:
            total += b - a
            position = b
    return total


def loss_runs(s, neutral, homozygous=False):
    """Merged runs of adjacent segments below the baseline (or at total 0) on one chromosome."""
    runs = []
    s = s.sort_values("startpos")
    state = (s["total"] == 0) if homozygous else (s["total"] < neutral)
    current = None
    for start, end, flag in zip(s["startpos"], s["endpos"], state):
        if flag:
            current = [start, end] if current is None else [current[0], end]
        elif current is not None:
            runs.append(tuple(current))
            current = None
    if current is not None:
        runs.append(tuple(current))
    return runs


def most_overlapped(intervals, window):
    """(count, start, end) of the stretch inside the window covered by the most intervals
    (the leftmost one if several stretches tie; the number of tied stretches is returned too)."""
    events = []
    for a, b in intervals:
        a, b = max(a, window[0]), min(b, window[1])
        if b > a:
            events += [(a, 1), (b, -1)]
    if not events:
        return 0, np.nan, np.nan, 0
    events.sort(key=lambda e: (e[0], -e[1]))
    best, depth, stretches = 0, 0, []
    for i, (position, change) in enumerate(events):
        depth += change
        if i + 1 < len(events) and events[i + 1][0] > position:
            if depth > best:
                best, stretches = depth, [(position, events[i + 1][0])]
            elif depth == best and depth > 0:
                if stretches and stretches[-1][1] == position:
                    stretches[-1] = (stretches[-1][0], events[i + 1][0])
                else:
                    stretches.append((position, events[i + 1][0]))
    return best, stretches[0][0], stretches[0][1], len(stretches)


def figure_D(tumours, segments, peaks, locus_calls):
    F = "D"
    sizes = sizes_of(tumours)
    checks = []
    depth_path = INPUTS / "normal_depth_8p23.tsv"
    have_depth = depth_path.exists()
    short_8p = MAIN_FIGURE and not have_depth              # main-figure page without panel i: shorter
    fig = plt.figure(figsize=(FIGURE_WIDTH_IN, 9.3 if have_depth else 7.158 if short_8p else 7.6))
    ratios = [1.75, 1.0, 1.83 if short_8p else 2.15] + ([1.15] if have_depth else [])
    outer = fig.add_gridspec(len(ratios), 1, height_ratios=ratios, left=0.075, right=0.985,
                             top=0.9596 if short_8p else 0.962,
                             bottom=0.06 if have_depth else 0.0743 if short_8p else 0.07, hspace=0.62)

    # ---- a-c: FAT1 ----
    audit = pd.read_csv(INPUTS / "FAT1_audit_A4_definition_summary.tsv", sep="\t")
    evidence = pd.read_csv(INPUTS / "FAT1_audit_A1_patient_evidence.tsv", sep="\t")
    evidence = drop_excluded(evidence, "sample")
    if len(evidence) != len(tumours):
        warn(f"ED3-D: the FAT1 audit has {len(evidence)} tumours, Figure 3 has {len(tumours)}")
    grid_1 = outer[0].subgridspec(1, 3, width_ratios=[1.25, 3.0, 1.75], wspace=0.34)
    ax = fig.add_subplot(grid_1[0])
    versions = [("functional_earlier", "Before the audit", "#B4BAC2"), ("functional", "After the audit", "#3F4A5A")]
    for v, (definition, label, colour) in enumerate(versions):
        part = audit[audit["definition"] == definition].set_index("group")
        if part.empty:
            sys.exit(f"ERROR: definition '{definition}' is not in FAT1_audit_A4_definition_summary.tsv")
        for g, group in enumerate(GROUPS):
            r = part.loc[group]
            x = g + (v - 0.5) * 0.36
            ax.bar(x, r["percent"], width=0.34, color=colour, linewidth=0)
            ax.plot([x, x], [r["CI95_low"], r["CI95_high"]], color="black", linewidth=0.45)
            record(F, "a", f"FAT1 functional inactivation, {label.lower()}", kind="prevalence", group=group,
                   n=int(r["n_evaluable"]), events=int(r["n_altered"]), percent=r["percent"], ci95_low=r["CI95_low"],
                   ci95_high=r["CI95_high"])
    style_axis(ax)
    ax.set_xlim(-0.6, len(GROUPS) - 0.4)
    ax.set_ylim(0, 50)
    ax.set_ylabel("Tumours with FAT1\nfunctional inactivation (%)", labelpad=1.5)
    group_strip(ax, range(len(GROUPS)), GROUPS, width=0.72)
    for v, (definition, label, _) in enumerate(versions):
        part = audit[audit["definition"] == definition].set_index("group")
        table_row(ax, range(len(GROUPS)), [int(part.loc[g, "n_altered"]) for g in GROUPS], v,
                  "before" if v == 0 else "after", shift=STRIP_PT)
    ax.legend(handles=[Patch(facecolor=c, label=l) for _, l, c in versions], frameon=False, fontsize=4.6,
              loc="upper right", handlelength=0.9, handleheight=0.8, handletextpad=0.4, borderaxespad=0.0)
    panel_label(ax, "a", "FAT1 before and after the audit", dx=-26, dy=11)

    ax = fig.add_subplot(grid_1[1])
    with_loh = evidence[evidence["LOH_extent_class"].isin(LOH_EXTENT)].copy()
    with_loh["group_rank"] = with_loh["group"].map({g: i for i, g in enumerate(GROUPS)})
    with_loh["extent_rank"] = with_loh["LOH_extent_class"].map({e: i for i, e in enumerate(LOH_EXTENT)})
    with_loh = with_loh.sort_values(["group_rank", "extent_rank", "LOH_run_Mb", "sample"]).reset_index(drop=True)
    fat1 = [l for l in LOCI if l[0] == "FAT1"][0]
    for y, r in with_loh.iterrows():
        ax.plot([r["LOH_run_start"] / 1e6, r["LOH_run_end"] / 1e6], [y, y], color=GROUP_COLOURS[r["group"]],
                linewidth=0.55, solid_capstyle="butt")
        if r["n_qualifying_mutations"] > 0:
            ax.plot(CHR_LEN[4] / 1e6 + 3.5, y, marker="o", markersize=1.3, color="black", markeredgewidth=0,
                    clip_on=False)
    ax.axvline((fat1[3] + fat1[4]) / 2e6, color="#C0392B", linewidth=0.5)
    ax.axvline(CENTROMERE[4] / 1e6, color="#888888", linewidth=0.4, linestyle=(0, (3, 2)))
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    ax.text((fat1[3] + fat1[4]) / 2e6 - 1.0, 1.005, "FAT1", transform=transform, ha="right", va="bottom", fontsize=4.6,
            color="#C0392B", fontstyle="italic")
    ax.text(CENTROMERE[4] / 1e6, 1.005, "centromere", transform=transform, ha="center", va="bottom", fontsize=4.4,
            color="#666666")
    ax.text(CHR_LEN[4] / 1e6 + 1.5, 1.005, "mut.", transform=transform, ha="left", va="bottom", fontsize=4.4)
    previous = 0
    for group in GROUPS:
        n = int((with_loh["group"] == group).sum())
        if n:
            ax.text(-0.012, previous + n / 2 - 0.5, f"{GROUP_AXIS_LABEL[group]}\n{n}", transform=blended_transform_factory(ax.transAxes, ax.transData),
                    ha="right", va="center", fontsize=4.6)
            if previous:
                ax.axhline(previous - 0.5, color="#BBBBBB", linewidth=0.3)
        previous += n
    style_axis(ax)
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    ax.set_xlim(0, CHR_LEN[4] / 1e6)
    ax.set_ylim(len(with_loh) - 0.5, -0.5)
    ax.set_xlabel("Chromosome 4 (Mb)", labelpad=1.5)
    panel_label(ax, "b", f"Extent of the LOH at FAT1 ({len(with_loh)} tumours with LOH)", dx=-26, dy=11)

    ax = fig.add_subplot(grid_1[2])
    xs, labels, groups_drawn = [], [], []
    for g, group in enumerate(GROUPS):
        for m, (mutated, short) in enumerate([(True, "mut."), (False, "no mut.")]):
            part = evidence[(evidence["group"] == group) & ((evidence["n_qualifying_mutations"] > 0) == mutated)]
            x = g * 2.5 + m
            bottom = 0.0
            for extent in LOH_EXTENT:
                k = int((part["LOH_extent_class"] == extent).sum())
                share = 100 * k / len(part) if len(part) else 0.0
                ax.bar(x, share, bottom=bottom, width=0.8, color=LOH_EXTENT_COLOURS[extent], linewidth=0)
                bottom += share
                low, high = exact_ci(k, len(part))
                record(F, "c", f"LOH at FAT1, {extent}", kind="prevalence", group=group,
                       item="with a qualifying FAT1 mutation" if mutated else "without a FAT1 mutation", n=len(part),
                       events=k, percent=share if len(part) else np.nan, ci95_low=low, ci95_high=high)
            xs.append(x)
            labels.append(len(part))
            groups_drawn.append(group)
        yes = evidence[(evidence["group"] == group) & (evidence["n_qualifying_mutations"] > 0)]
        no = evidence[(evidence["group"] == group) & (evidence["n_qualifying_mutations"] == 0)]
        p, odds, low, high = fisher(int(yes["LOH_extent_class"].isin(LOH_EXTENT).sum()), len(yes),
                                    int(no["LOH_extent_class"].isin(LOH_EXTENT).sum()), len(no))
        record(F, "c", "LOH at FAT1 (any extent): tumours with against without a FAT1 mutation", kind="test", group=group,
               test="Fisher exact", estimate=odds, estimate_is="odds ratio (with mutation / without)", ci95_low=low,
               ci95_high=high, p=p)
    style_axis(ax)
    ax.set_xlim(-0.7, xs[-1] + 0.7)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Tumours with LOH at FAT1 (%)", labelpad=1.5)
    ax.set_xticks([])
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    for g, group in enumerate(GROUPS):
        ax.add_patch(Rectangle((g * 2.5 - 0.4, -points(ax, 3.8)), 1.8, points(ax, 2.8), transform=transform,
                               facecolor=GROUP_COLOURS[group], edgecolor="none", clip_on=False))
        ax.text(g * 2.5 + 0.5, -points(ax, 19.5), GROUP_AXIS_LABEL[group], transform=transform, ha="center", va="top",
                fontsize=4.6)
    for x, m in zip(xs, ["mut.", "no"] * len(GROUPS)):
        ax.text(x, -points(ax, 5.0), m, transform=transform, ha="center", va="top", fontsize=4.3, rotation=90)
    table_row(ax, xs, labels, 0, "n", shift=22.5)
    ax.legend(handles=[Patch(facecolor=LOH_EXTENT_COLOURS[e], label={"focal": "Focal (< 3 Mb)", "sub-arm": "Sub-arm",
                                                                    "arm-level": "Arm-level"}[e]) for e in LOH_EXTENT],
              frameon=False, fontsize=4.6, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=3, handlelength=0.9,
              handleheight=0.8, handletextpad=0.35, columnspacing=0.8, borderaxespad=0.0)
    panel_label(ax, "c", "LOH extent and FAT1 mutation", dx=-26, dy=11)

    # ---- d-f: CDKN2A, CCND1, EGFR ----
    grid_2 = outer[1].subgridspec(1, 4, width_ratios=[1, 1, 1, 0.95], wspace=0.5)
    for i, (letter, name, title) in enumerate([("d", "CDKN2A", "CDKN2A loss"), ("e", "11q13.3 (CCND1)", "CCND1 (11q13.3) amplification"),
                                               ("f", "EGFR", "EGFR amplification")]):
        ax = fig.add_subplot(grid_2[i])
        part = locus_calls[locus_calls["locus"] == name]
        direction = part["direction"].iloc[0]
        stacked_extent(ax, part, direction, F, letter, title)
        ax.set_ylabel("Tumours (%)", labelpad=1.5)
        panel_label(ax, letter, title, dx=-24, dy=9)
    ax = fig.add_subplot(grid_2[3])
    ax.set_axis_off()
    first = ax.legend(handles=[Patch(facecolor=EXTENT_COLOURS["del"][c], label=EXTENT_LABELS["del"][c]) for c in EXTENT_CLASSES],
                      frameon=False, fontsize=5.0, loc="upper left", bbox_to_anchor=(0.0, 1.0), handlelength=0.9,
                      handleheight=0.8, handletextpad=0.4, borderaxespad=0.0, title="Extent of loss" if MAIN_FIGURE else "Deletion loci (d, h)", title_fontsize=5.0)
    first._legend_box.align = "left"
    ax.add_artist(first)
    second = ax.legend(handles=[Patch(facecolor=EXTENT_COLOURS["amp"][c], label=EXTENT_LABELS["amp"][c]) for c in EXTENT_CLASSES],
                       frameon=False, fontsize=4.8, loc="upper left", bbox_to_anchor=(0.0, 0.42), handlelength=0.9,
                       handleheight=0.8, handletextpad=0.4, borderaxespad=0.0, title="Amplification loci" if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1" else "Amplification loci (e, f)",
                       title_fontsize=4.8)
    second._legend_box.align = "left"

    # ---- g, h: 8p23.2 ----
    part8 = locus_calls[locus_calls["locus"] == LOCUS_8P]
    peak = peaks[peaks["locus_of_panel_b"].fillna("").astype(str) == LOCUS_8P]
    if len(peak) != 1:
        sys.exit(f"ERROR: expected one pooled GISTIC peak for '{LOCUS_8P}' in Figure3_gistic_pooled_peaks.tsv, found {len(peak)}")
    peak = peak.iloc[0]
    wide = (int(peak["wide_start"]), int(peak["wide_end"]))
    gene = [l for l in LOCI if l[0] == LOCUS_8P][0]
    by_patient = dict(tuple(segments[segments["chr"] == 8].groupby("patient")))
    not_arm = part8[(part8["event"] != "none") & (part8["extent"] != "arm-level")]
    rows, focal_runs, homdel_runs = [], [], []
    for r in part8.itertuples(index=False):
        s = by_patient.get(r.patient)
        if s is None:
            continue
        neutral = float(tumours.at[r.patient, "neutral_total_CN"])
        deep = [x for x in loss_runs(s, neutral, homozygous=True) if x[1] > wide[0] and x[0] < wide[1]]
        homdel_runs += deep
        if r.patient in set(not_arm["patient"]):
            runs = [x for x in loss_runs(s, neutral) if x[1] > wide[0] and x[0] < wide[1]]
            focal_runs += runs
            rows.append({"patient": r.patient, "group": r.group, "runs": runs, "deep": deep,
                         "start": min(x[0] for x in runs) if runs else np.nan})
    drawn = pd.DataFrame(rows)
    drawn["group_rank"] = drawn["group"].map({g: i for i, g in enumerate(GROUPS)})
    drawn = drawn.sort_values(["group_rank", "start", "patient"]).reset_index(drop=True)
    mdr = most_overlapped(focal_runs, VIEW_8P)
    mdr_deep = most_overlapped(homdel_runs, VIEW_8P)

    grid_3 = outer[2].subgridspec(1, 2, width_ratios=[4.6, 1.0], wspace=0.22)
    grid_g = grid_3[0].subgridspec(3, 1, height_ratios=[0.8, 3.2, 0.62], hspace=0.07)
    ax_top = fig.add_subplot(grid_g[0])
    grid_x = np.linspace(VIEW_8P[0], VIEW_8P[1], 1201)
    for runs, colour, label in [(focal_runs, "#4C82C3", "Loss, not arm-level"), (homdel_runs, "#1F3D7A", "Homozygous deletion")]:
        depth = np.zeros(len(grid_x))
        for a, b in runs:
            depth += (grid_x >= a) & (grid_x <= b)
        ax_top.fill_between(grid_x / 1e6, 0, depth, step="mid", color=colour, linewidth=0, label=label)
    if mdr[0]:
        ax_top.text((mdr[1] + mdr[2]) / 2e6 - 0.75, 0.97, f"minimal deleted region\nchr8:{int(mdr[1]):,}-{int(mdr[2]):,}",
                    transform=blended_transform_factory(ax_top.transData, ax_top.transAxes), ha="right", va="top",
                    fontsize=5.0)
    style_axis(ax_top)
    ax_top.set_xlim(VIEW_8P[0] / 1e6, VIEW_8P[1] / 1e6)
    ax_top.set_xticks([])
    ax_top.set_ylabel("Tumours", labelpad=1.5)
    ax_top.legend(frameon=False, fontsize=5.0, loc="upper right", handlelength=0.9, handleheight=0.8, handletextpad=0.4,
                  borderaxespad=0.0)
    panel_label(ax_top, "g", "8p23.2 losses below arm level" if MAIN_FIGURE else
                f"8p23.2: losses that are not arm-level ({len(drawn)} tumours), boundaries and gene content",
                dx=-26, dy=9 if MAIN_FIGURE else 6)
    ax = fig.add_subplot(grid_g[1])
    for y, r in drawn.iterrows():
        for a, b in r["runs"]:
            ax.plot([a / 1e6, b / 1e6], [y, y], color=GROUP_COLOURS[r["group"]], linewidth=0.5, solid_capstyle="butt")
        for a, b in r["deep"]:
            ax.plot([a / 1e6, max(b, a + 15_000) / 1e6], [y, y], color="black", linewidth=0.9, solid_capstyle="butt")
    previous = 0
    for group in GROUPS:
        n = int((drawn["group"] == group).sum())
        if n:
            ax.text(-0.008, previous + n / 2 - 0.5, f"{GROUP_AXIS_LABEL[group]}\n{'n = ' if MAIN_FIGURE else ''}{n}",
                    transform=blended_transform_factory(ax.transAxes, ax.transData), ha="right", va="center", fontsize=5.0)
            if previous:
                ax.axhline(previous - 0.5, color="#BBBBBB", linewidth=0.3)
        previous += n
    for axis in (ax_top, ax):
        axis.axvspan(wide[0] / 1e6, wide[1] / 1e6, color="#F3E6C4", linewidth=0, zorder=0)
        if np.isfinite(mdr[1]):
            axis.axvline((mdr[1] + mdr[2]) / 2e6, color="#B8860B", linewidth=0.5, zorder=0.5)
    style_axis(ax)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.set_yticks([])
    ax.set_xticks([])
    ax.set_xlim(VIEW_8P[0] / 1e6, VIEW_8P[1] / 1e6)
    ax.set_ylim(len(drawn) - 0.5, -0.5)
    ax_gene = fig.add_subplot(grid_g[2])
    blacklist = read_intervals("hg38-blacklist.v2.bed.gz", 0, 1, 2, "chr8")
    segdups = read_intervals("genomicSuperDups.txt.gz", 1, 2, 3, "chr8")
    gaps = read_intervals("gap.txt.gz", 1, 2, 3, "chr8")
    tracks = [("Gene", [(gene[3], gene[4])], "#333333"), ("Wide peak", [wide], "#C9A227"),
              ("Exclusion list", blacklist, "#8C8C8C")]
    if segdups is not None:
        tracks.append(("Segmental duplication", segdups, "#B07AA1"))
    if gaps is not None:
        tracks.append(("Assembly gap", gaps, "#111111"))
    for t, (label, intervals, colour) in enumerate(tracks):
        for a, b in intervals or []:
            if b > VIEW_8P[0] and a < VIEW_8P[1]:
                ax_gene.add_patch(Rectangle((a / 1e6, t + 0.15), (b - a) / 1e6, 0.7, facecolor=colour, edgecolor="none"))
        ax_gene.text(-0.008, t + 0.5, label, transform=blended_transform_factory(ax_gene.transAxes, ax_gene.transData),
                     ha="right", va="center", fontsize=5.0)
    ax_gene.text((gene[3] + gene[4]) / 2e6, 0.5, gene[1], ha="center", va="center", fontsize=5.0, color="white",
                 fontstyle="italic")
    style_axis(ax_gene)
    ax_gene.spines["left"].set_visible(False)
    ax_gene.set_yticks([])
    ax_gene.set_xlim(VIEW_8P[0] / 1e6, VIEW_8P[1] / 1e6)
    ax_gene.set_ylim(len(tracks), 0)
    ax_gene.set_xlabel("Chromosome 8 (Mb)", labelpad=1.5)

    ax = fig.add_subplot(grid_3[1])
    stacked_extent(ax, part8, "del", F, "h", "8p23.2 loss", horizontal=MAIN_FIGURE)
    ax.set_ylabel("Tumours (%)", labelpad=1.5)
    panel_label(ax, "h", "8p23.2 loss by extent", dx=-24, dy=9)

    # ---- the 8p23.2 checks ----
    def check(item, value, note=""):
        checks.append({"check": item, "value": value, "note": note})

    check("interval used (wide peak of the pooled GISTIC2 run)", f"chr8:{wide[0]}-{wide[1]}",
          f"{peak['peak']}, q = {peak['q']:.3g}; {(wide[1] - wide[0]) / 1e6:.2f} Mb")
    check("gene content of the wide peak", gene[1],
          f"{gene[1]} chr8:{gene[3]}-{gene[4]} is the only gene GISTIC2 lists in the wide peak (del_genes.conf_95.txt of the pooled run)")
    n_event = int((part8["event"] != "none").sum())
    for cls in EXTENT_CLASSES:
        check(f"tumours with a loss at the interval: {EXTENT_LABELS['del'][cls]}",
              f"{int((part8['event'] == cls).sum())} of {len(part8)}",
              "class of the event; for homozygous deletions the extent of the surrounding loss is: "
              + ", ".join(f"{e} {int(((part8['event'] == 'deep') & (part8['extent'] == e)).sum())}" for e in LOH_EXTENT)
              if cls == "deep" else "")
    check("tumours with any loss at the interval", f"{n_event} of {len(part8)}",
          f"{int(((part8['event'] != 'none') & (part8['extent'] == 'arm-level')).sum())} of them with an arm-level loss of 8p")
    check("minimal deleted region, losses that are not arm-level",
          f"chr8:{int(mdr[1])}-{int(mdr[2])}" if mdr[0] else "none",
          f"covered by {mdr[0]} of the {len(drawn)} tumours with a loss that is not arm-level; {int(mdr[2] - mdr[1]):,} bp; "
          f"{mdr[3]} stretch(es) reach this number (the leftmost is given)" if mdr[0] else "")
    check("minimal deleted region, homozygous deletions",
          f"chr8:{int(mdr_deep[1])}-{int(mdr_deep[2])}" if mdr_deep[0] else "none",
          f"covered by {mdr_deep[0]} tumour(s) with a homozygous deletion in the window; {int(mdr_deep[2] - mdr_deep[1]):,} bp; "
          f"{mdr_deep[3]} stretch(es) reach this number (the leftmost is given)" if mdr_deep[0] else "")
    for definition, label in SENSITIVITY:
        counts = locus_counts(part8, definition)
        k1, n1 = counts[REFERENCE_GROUP]
        raw = [fisher(k1, n1, *counts[g]) for g in OTHERS]
        adjusted = holm([x[0] for x in raw])
        check(f"broad 8p loss: {label}",
              "; ".join(f"{g} {counts[g][0]}/{counts[g][1]} ({100 * counts[g][0] / counts[g][1]:.0f}%)" for g in GROUPS),
              "; ".join(f"TW chewers vs {g}: OR {x[1]:.2f} (95% CI {x[2]:.2f}-{x[3]:.2f}), P = {x[0]:.3g}, Holm P = {a:.3g}"
                        for g, x, a in zip(OTHERS, raw, adjusted)))
    for label, intervals in [("ENCODE exclusion list (hg38 v2)", blacklist), ("segmental duplications (UCSC genomicSuperDups)", segdups),
                             ("assembly gaps (UCSC gap)", gaps)]:
        for region, (a, b) in [("wide peak", wide), ("minimal deleted region", (mdr[1], mdr[2]))]:
            if intervals is None:
                check(f"mappability: share of the {region} in {label}", "not computed",
                      "track not in inputs/ (downloaded by normal_depth_8p23/run_8p23_normal_depth_tscc.sh)")
            elif np.isfinite(a):
                bp = covered_bp(intervals, int(a), int(b))
                check(f"mappability: share of the {region} in {label}", f"{100 * bp / (b - a):.2f}%", f"{bp} of {int(b - a)} bp")

    # ---- i: matched normals ----
    if have_depth:
        depth = pd.read_csv(depth_path, sep="\t")
        depth = drop_excluded(depth)
        depth = depth[depth["patient"].isin(tumours.index)]
        missing = sorted(set(tumours.index) - set(depth["patient"]))
        if missing:
            warn(f"ED3-D panel i: {len(missing)} patient(s) without a normal-depth result: {missing[:8]}")
        depth["mid"] = (depth["bin_start"] + depth["bin_end"]) / 2
        in_blacklist = depth["mid"].map(lambda m: any(a <= m <= b for a, b in blacklist))
        in_peak = (depth["mid"] >= wide[0]) & (depth["mid"] <= wide[1])
        in_mdr = (depth["bin_end"] > mdr[1]) & (depth["bin_start"] < mdr[2]) if mdr[0] else pd.Series(False, index=depth.index)
        reference = depth[~in_peak & ~in_blacklist & (depth["mid"] >= 1_000_000)].groupby("patient")["depth_q20"].median()
        depth["relative_q20"] = depth["depth_q20"] / depth["patient"].map(reference)
        depth["relative_q0"] = depth["depth_q0"] / depth["patient"].map(reference)
        depth["share_q20"] = depth["depth_q20"] / depth["depth_q0"].where(depth["depth_q0"] > 0)
        grid_4 = outer[3].subgridspec(1, 2, width_ratios=[3.3, 2.3], wspace=0.3)
        ax = fig.add_subplot(grid_4[0])
        per_bin = depth.groupby("mid")["relative_q20"].quantile([0.05, 0.5, 0.95]).unstack()
        ax.fill_between(per_bin.index / 1e6, per_bin[0.05], per_bin[0.95], color="#C9CED6", linewidth=0,
                        label="5th to 95th percentile of the normals")
        ax.plot(per_bin.index / 1e6, per_bin[0.5], color="black", linewidth=0.6, label="Median of the normals")
        mapq = depth.groupby("mid")["share_q20"].median()
        ax.plot(mapq.index / 1e6, mapq, color="#B07AA1", linewidth=0.6,
                label=f"Share of the depth with MAPQ >= {NORMAL_MIN_MAPQ}")
        ax.axvspan(wide[0] / 1e6, wide[1] / 1e6, color="#F3E6C4", linewidth=0, zorder=0)
        ax.axhline(1.0, color="#888888", linewidth=0.35, linestyle=(0, (3, 2)))
        ax.axhline(0.5, color="#888888", linewidth=0.35, linestyle=(0, (1, 2)))
        style_axis(ax)
        ax.set_xlim(VIEW_8P[0] / 1e6, VIEW_8P[1] / 1e6)
        ax.set_ylim(0, 1.6)
        ax.set_xlabel("Chromosome 8 (Mb)", labelpad=1.5)
        ax.set_ylabel("Depth of the matched normal\n(relative to the flanks)", labelpad=1.5)
        ax.legend(frameon=False, fontsize=4.4, loc="upper right", ncol=3, handlelength=1.1, handletextpad=0.4,
                  columnspacing=0.9, borderaxespad=0.0)
        panel_label(ax, "i", f"Matched normals at 8p23.2 ({depth['patient'].nunique()} normals)", dx=-26)
        ax = fig.add_subplot(grid_4[1])
        event_of = part8.set_index("patient")["event"]
        rng = np.random.default_rng(1)
        regions = [("Wide peak", in_peak)] + ([("Minimal deleted region", in_mdr)] if mdr[0] else [])
        for j, (label, mask) in enumerate(regions):
            ratio = depth[mask & ~in_blacklist].groupby("patient")["relative_q20"].mean()
            for g, group in enumerate(GROUPS):
                ids = [p for p in ratio.index if tumours.at[p, "group"] == group]
                x = j * (len(GROUPS) + 0.9) + g
                focal = np.array([event_of.get(p, "none") in ("deep", "focal", "sub-arm") for p in ids])
                v = ratio.loc[ids].to_numpy()
                ax.scatter(x + rng.uniform(-0.25, 0.25, len(v)), v, s=np.where(focal, 3.2, 1.4), color=GROUP_COLOURS[group],
                           alpha=0.75, linewidths=np.where(focal, 0.3, 0.0), edgecolors="black", rasterized=True)
                record(F, "i", f"depth of the matched normal in the {label.lower()}, relative to the flanks (MAPQ >= {NORMAL_MIN_MAPQ})",
                       kind="distribution", group=group, n=len(v), median=float(np.median(v)) if len(v) else np.nan,
                       q1=float(np.percentile(v, 25)) if len(v) else np.nan,
                       q3=float(np.percentile(v, 75)) if len(v) else np.nan,
                       minimum=float(v.min()) if len(v) else np.nan, maximum=float(v.max()) if len(v) else np.nan)
            low = ratio[ratio < 0.75]
            check(f"somatic status: matched normals with relative depth below 0.75 in the {label.lower()}",
                  f"{len(low)} of {len(ratio)}",
                  ("; ".join(f"{p} {v:.2f}" for p, v in low.items()) if len(low) else "none")
                  + f"; median {ratio.median():.3f}, range {ratio.min():.3f}-{ratio.max():.3f}; a heterozygous germline "
                    "deletion of the whole region would give about 0.5")
            ax.text(j * (len(GROUPS) + 0.9) + 1.5, 1.02, label, transform=ax.get_xaxis_transform(), ha="center",
                    va="bottom", fontsize=4.8)
        share = depth[in_peak].groupby("patient")["share_q20"].median()
        check(f"mappability: share of the depth with MAPQ >= {NORMAL_MIN_MAPQ} in the wide peak (matched normals)",
              f"median {share.median():.3f}", f"range over the normals {share.min():.3f}-{share.max():.3f}; "
              f"bins of the peak with a median share below 0.9: {int((mapq[(mapq.index >= wide[0]) & (mapq.index <= wide[1])] < 0.9).sum())} "
              f"of {int(((mapq.index >= wide[0]) & (mapq.index <= wide[1])).sum())}")
        ax.axhline(1.0, color="#888888", linewidth=0.35, linestyle=(0, (3, 2)))
        ax.axhline(0.5, color="#888888", linewidth=0.35, linestyle=(0, (1, 2)))
        style_axis(ax)
        xs = [j * (len(GROUPS) + 0.9) + g for j in range(len(regions)) for g in range(len(GROUPS))]
        ax.set_xlim(-0.7, max(xs) + 0.7)
        ax.set_ylim(0, 1.6)
        ax.set_ylabel("Depth of the matched normal\n(relative to the flanks)", labelpad=1.5)
        group_strip(ax, xs, GROUPS * len(regions))
    else:
        check("somatic status: depth of the matched normals at the interval", "not computed",
              "run normal_depth_8p23/run_8p23_normal_depth_tscc.sh on TSCC, download its out/ and run this script with --refresh-inputs")
        check(f"mappability: share of the depth with MAPQ >= {NORMAL_MIN_MAPQ} in the wide peak (matched normals)", "not computed",
              "same TSCC step")
    pd.DataFrame(checks).to_csv(HERE / "EDF3D_8p23_checks.tsv", sep="\t", index=False)
    print(f"wrote EDF3D_8p23_checks.tsv ({len(checks)} rows)")

    normal_text = (f"""i, Matched normals at 8p23.2 (somatic status and mappability). Left, read depth of the matched normal in 100-kb
bins (reads with mapping quality of at least {NORMAL_MIN_MAPQ}), relative to the median of the bins of the window outside the wide peak
and outside the ENCODE exclusion list: median and 5th to 95th percentile of the normals, and the median share of
the depth that has mapping quality of at least {NORMAL_MIN_MAPQ}. Right, the mean relative depth of each normal in the wide peak and in
the minimal deleted region; larger outlined points are the normals of tumours with a homozygous, focal or sub-arm
loss. A heterozygous germline deletion of the region would give about 0.5 (dotted line)."""
                   if have_depth else
                   "The depth of the matched normals at 8p23.2 (somatic status, mappability from the reads) is not in "
                   "this version: the TSCC step normal_depth_8p23 has not been run.")
    legend = f"""
Extended Data Figure 3D | Driver loci.
a, Percentage of tumours with FAT1 functional inactivation under the rule before the FAT1 audit and under the
current rule (the mutation or structural variant must lie in the segment with the loss); exact 95% confidence
intervals; numbers of tumours below. b, Run of LOH that contains FAT1 on chromosome 4 in the {len(with_loh)} tumours with
LOH at a coding base of FAT1, by group and extent (focal: run shorter than 3 Mb; arm-level: at least 50% of 4q in
LOH; sub-arm otherwise). Dots at the right mark tumours with a qualifying FAT1 mutation. c, Percentage of tumours
with LOH at FAT1, by extent, in tumours with and without a qualifying FAT1 mutation. d-f, Percentage of tumours
with a loss at CDKN2A (d) or a gain at 11q13.3 (CCND1; e) and EGFR (f), by class: homozygous deletion (total copy
number 0) or amplification (total > 2 x ploidy + 1), otherwise loss or gain against the genome-doubling baseline,
focal (run shorter than 3 Mb), sub-arm or arm-level (at least {int(ARM_EVENT_FRACTION * 100)}% of the arm in that state). Intervals: the wide peak of the
pooled GISTIC2 run, as in Fig. 3b. Stars: tumours with any event, TW chewers against the group joined by the line,
Fisher's exact test, Holm-adjusted over the three comparisons (* P < 0.05, ** P < 0.01, *** P < 0.001). g, 8p23.2:
the losses of the {len(drawn)} tumours whose loss at the interval is not arm-level (one line per tumour, by group; black:
homozygous deletion), and above them the number of these tumours with a loss, and of all tumours with a homozygous
deletion, at each position. Shading: wide peak of the pooled GISTIC2 run (chr8:{wide[0]:,}-{wide[1]:,}); vertical line:
minimal deleted region, the stretch lost in the most tumours ({f'chr8:{int(mdr[1]):,}-{int(mdr[2]):,}, {mdr[0]} tumours' if mdr[0] else 'none'}). Tracks: {gene[1]}, the only gene in
the wide peak; the wide peak; regions of the ENCODE exclusion list{'' if segdups is None else '; segmental duplications'}{'' if gaps is None else '; assembly gaps'}. h, Percentage of tumours with a loss at
8p23.2 by class, as in d; arm-level losses are the overlap with broad 8p loss (the comparison without them is in
Extended Data Fig. 3C, panel c). {normal_text}
The four checks at 8p23.2 (somatic status, mappability, minimal deleted region, broad 8p loss) are in
EDF3D_8p23_checks.tsv; all numbers and tests are in EDF3D_driver_loci_statistics.csv. The association at 8p23.2 is a
candidate; exposure models are in Fig. 6.
"""
    save(fig, "EDF3D_driver_loci", legend)


# ---------------------------------------------------------------------------------------------
def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--refresh-inputs", action="store_true", help="copy the inputs again from SOURCES")
    parser.add_argument("--figures", nargs="+", default=["B", "C", "D"], choices=["B", "C", "D"])
    args = parser.parse_args()
    if args.refresh_inputs:
        refresh_inputs()
    check_inputs()
    plt.rcParams.update(BASE_RC)
    tumours, segments, loci, arms, peaks = load()
    print(f"{len(tumours)} tumours: " + ", ".join(f"{g} {n}" for g, n in sizes_of(tumours).items()))
    locus_calls = locus_table(tumours, segments, loci)
    if "B" in args.figures:
        figure_B(tumours, segments, arms)
    if "C" in args.figures:
        figure_C(tumours, peaks, locus_calls)
    if "D" in args.figures:
        figure_D(tumours, segments, peaks, locus_calls)
    if WARNINGS:
        print(f"\n{len(WARNINGS)} WARNING(S):")
        for w in WARNINGS:
            print("  - " + w)
    else:
        print("\nno warnings")
    return 0


if __name__ == "__main__":
    sys.exit(main())
