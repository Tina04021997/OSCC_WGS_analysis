#!/usr/bin/env python3
"""Main Figure 4 | Mutational signatures (descriptive; no exposure tests).

Two versions are written, differing only in the SBS assignment table:
  Figure4_SPA   SBS from SigProfilerAssignment (decompose_fit, COSMIC v3.6)
  Figure4_MSA   SBS from MSA (pruned attributions, same signatures without SBS10d)
DBS, ID, CN and SV activities are the same in both versions.

Panels
  a  Per-tumour SBS signature contributions, by cohort.
  b  Mean SBS96 spectrum of each cohort (every tumour scaled to proportions
     first, so each patient has the same weight).
  c  Prevalence and median contribution of every retained signature in the
     five classes (SBS, DBS, ID, CN, SV). Descriptive only.
  d  Burden by class with adjusted cohort comparisons.

Inputs: see the INPUT block in fig4_common.py (copies in inputs/).
Run:    python make_figure4.py            # both versions
        python make_figure4.py SPA        # one version
"""
from __future__ import annotations

import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import fig4_common as c

# ------------------------------ settings ----------------------------------
# Panel a: signatures drawn on their own; everything else is "Other".
SBS_STACK = {
    "SBS1": ("SBS1",), "SBS2/13": ("SBS2", "SBS13"), "SBS3": ("SBS3",),
    "SBS5": ("SBS5",), "SBS7a/b": ("SBS7a", "SBS7b"), "SBS16": ("SBS16",),
    "SBS18": ("SBS18",), "SBS22a": ("SBS22a",), "SBS109": ("SBS109",),
}
SBS_STACK_COLOUR = {
    "SBS1": "#4C78A8", "SBS2/13": "#8E6C9E", "SBS3": "#3F2B56", "SBS5": "#7A8588",
    "SBS7a/b": "#E8D174", "SBS16": "#D99631", "SBS18": "#2A9D8F",
    "SBS22a": "#C65A78", "SBS109": "#4BA3C7", "Other": "#D8DBDE",
}
UNASSIGNED = "Unassigned"
SBS_STACK_COLOUR[UNASSIGNED] = "#FFFFFF"
# A tumour is positive for a signature when its assigned activity is above this.
POSITIVE_ABOVE = 0.0
# Panel c colour scale saturates here (median % of the tumour's class total).
COLOUR_CAP = 30.0
# Classes whose contribution is given per megabase; CN and SV are event counts.
PER_MB = ("SBS", "DBS", "ID")
ROWS_C = (("SBS", "DBS"), ("ID", "CN", "SV"))
GROUPS_C = ("OSCC",) + c.COHORTS

FIG_W = 7.2          # inches (183 mm)
FIG_H = 8.96
# The panel boxes below are laid out on a 9.35 inch page. The page drawn is shorter
# (no white space between b, c and d), so vertical fractions are rescaled by YS.
_OLD_H = 9.35
YS = _OLD_H / FIG_H
Y_CUT = 1.0 - FIG_H / _OLD_H        # share of the old page removed at the bottom


SPECTRA_UP = 0.020        # panel b moved up by this (old-page fraction)


def ybox(box):
    """Box given in old-page fractions -> fractions of the shorter page."""
    return (box[0], (box[1] - Y_CUT) * YS, box[2], box[3] * YS)


# ------------------------------ data --------------------------------------
def class_totals(matrices: dict[str, pd.DataFrame]) -> dict[str, pd.Series]:
    return {cls: m.sum(axis=1) for cls, m in matrices.items()}


def signature_summary(activity: dict[str, pd.DataFrame], totals: dict[str, pd.Series],
                      cov: pd.DataFrame) -> pd.DataFrame:
    """Prevalence and median contribution per class, signature and group.
    Shares are of ALL events of the class in the tumour (matrix total), so a
    method that leaves mutations unassigned (MSA) is not scaled up."""
    rows = []
    for cls, act in activity.items():
        total = totals[cls].reindex(act.index)
        rel = act.div(total.where(total > 0), axis=0) * 100.0
        absolute = act / c.GENOME_MB if cls in PER_MB else act
        for group in GROUPS_C:
            ids = act.index if group == "OSCC" else act.index[cov.loc[act.index, "cohort"] == group]
            for sig in act.columns:
                pos = act.loc[ids, sig] > POSITIVE_ABOVE
                rows.append({
                    "class": cls, "signature": sig, "group": group,
                    "n_tumours": len(ids), "n_positive": int(pos.sum()),
                    "prevalence_percent": 100.0 * pos.mean() if len(ids) else np.nan,
                    "median_relative_percent_in_positive": rel.loc[ids, sig][pos].median(),
                    "median_absolute_in_positive": absolute.loc[ids, sig][pos].median(),
                    "absolute_unit": "mutations per Mb" if cls in PER_MB else "events per tumour",
                    "median_relative_percent_all_tumours": rel.loc[ids, sig].median(),
                })
    return pd.DataFrame(rows)


def burden_table(matrices: dict[str, pd.DataFrame], cov: pd.DataFrame) -> pd.DataFrame:
    tot = class_totals(matrices)
    f3 = pd.read_csv(c.INPUT["figure3_per_tumour"], sep="\t")
    f3["patient"] = f3["patient"].map(c.norm_id)
    f3 = f3.set_index("patient")
    b = pd.DataFrame(index=cov.index)
    b["cohort"] = cov["cohort"]
    b["SBS"] = tot["SBS"]
    b["DBS"] = tot["DBS"]
    b["ID"] = tot["ID"]
    b["TMB"] = (tot["SBS"] + tot["ID"]) / c.GENOME_MB
    b["CN"] = tot["CN"]
    b["SV"] = pd.to_numeric(f3["SV_total"], errors="coerce").reindex(b.index)
    b["SV32_matrix_total"] = tot["SV"]
    b["TMB_profile_column"] = cov["TMB"]
    if b[["SBS", "ID", "CN", "SV"]].isna().any().any():
        c.stop("a tumour has no SBS, ID, CN or SV total")
    return b


BURDENS = [  # key, panel title, y label, transform used in the model
    ("TMB", "TMB", "Mutations per Mb", "log10"),
    ("SBS", "SBS", "Substitutions", "log10(x + 1)"),
    ("DBS", "DBS", "Doublet substitutions", "log10(x + 1)"),
    ("ID", "ID", "Indels", "log10(x + 1)"),
    ("CN", "CN", "Copy-number segments", "log10(x + 1)"),
    ("SV", "SV", "Structural variants", "log10(x + 1)"),
]


def burden_tests(burden: pd.DataFrame, cov: pd.DataFrame) -> pd.DataFrame:
    out = []
    for key, _, label, transform in BURDENS:
        v = burden[key].dropna()
        y = np.log10(v) if transform == "log10" else np.log10(v + 1.0)
        t = c.pairwise_cohort_ols(y, cov)
        t.insert(0, "burden", key)
        t.insert(1, "unit", label)
        t.insert(2, "outcome", transform)
        for g in c.COHORTS:
            vals = v[burden.loc[v.index, "cohort"] == g]
            t[f"median_{g}"] = vals.median()
        out.append(t)
    return pd.concat(out, ignore_index=True)


# ------------------------------ panel a -----------------------------------
def stack_table(sbs: pd.DataFrame, total: pd.Series) -> pd.DataFrame:
    """Share of each tumour's SBS (matrix total) per category; mutations the
    method left unassigned get their own category when there are any."""
    total = total.reindex(sbs.index)
    g = pd.DataFrame(index=sbs.index)
    used: set[str] = set()
    for label, members in SBS_STACK.items():
        present = [m for m in members if m in sbs.columns]
        g[label] = sbs[present].sum(axis=1) if present else 0.0
        used.update(present)
    g["Other"] = sbs[[x for x in sbs.columns if x not in used]].sum(axis=1)
    excess = (g.sum(axis=1) - total).max()
    if excess > 0.005 * total.max():
        c.stop("a tumour has more SBS assigned than it has mutations")
    unassigned = (total - g.sum(axis=1)).clip(lower=0)
    if (unassigned > 0.5).any():
        g[UNASSIGNED] = unassigned
    return g.div(total, axis=0) * 100.0


def draw_panel_a(fig, box, sbs: pd.DataFrame, total: pd.Series, cov: pd.DataFrame) -> list:
    """box = (left, bottom, width, height) in figure fractions."""
    rel = stack_table(sbs, total)
    cats = list(rel.columns)
    assigned = [k for k in cats if k != UNASSIGNED]
    n = {g: int((cov.loc[rel.index, "cohort"] == g).sum()) for g in c.COHORTS}
    gap = 0.008
    usable = box[2] - gap * 2
    axes, x0 = [], box[0]
    for g in c.COHORTS:
        w = usable * n[g] / sum(n.values())
        ax = fig.add_axes([x0, box[1], w, box[3]])
        part = rel[cov.loc[rel.index, "cohort"] == g]
        # one ordering rule: by the tumour's largest category (legend order),
        # then by that category's share, highest first
        dominant = part[assigned].to_numpy().argmax(axis=1)
        share = part[assigned].to_numpy().max(axis=1)
        part = part.iloc[np.lexsort((-share, dominant))]
        bottom = np.zeros(len(part))
        for cat in cats:
            ax.bar(np.arange(len(part)), part[cat], bottom=bottom, width=1.0,
                   color=SBS_STACK_COLOUR[cat], linewidth=0)
            bottom += part[cat].to_numpy()
        ax.set_xlim(-0.5, len(part) - 0.5)
        ax.set_ylim(0, 100)
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
        ax.set_title(f"{g} (n = {n[g]})", color=c.COHORT_COLOUR[g], fontsize=6.5, pad=2,
                     fontweight="bold")
        if g == c.COHORTS[0]:
            ax.set_ylabel("SBS contribution (%)")
            ax.set_yticks([0, 25, 50, 75, 100])
        else:
            ax.set_yticks([])
            ax.spines["left"].set_visible(False)
        axes.append(ax)
        x0 += w + gap
    handles = [Patch(facecolor=SBS_STACK_COLOUR[k], label=k,
                     edgecolor="#888888" if k == UNASSIGNED else "none", linewidth=0.4) for k in cats]
    fig.legend(handles=handles, loc="upper center", ncol=len(cats), frameon=False,
               bbox_to_anchor=(box[0] + box[2] / 2, box[1] - 0.002), handlelength=0.9,
               handleheight=0.8, columnspacing=1.0, handletextpad=0.4, fontsize=5.5)
    return axes


# ------------------------------ panel b -----------------------------------
def mean_spectra(sbs_matrix: pd.DataFrame, cov: pd.DataFrame) -> pd.DataFrame:
    prop = sbs_matrix.div(sbs_matrix.sum(axis=1), axis=0) * 100.0
    order = c.sbs96_order(prop.columns)
    return prop[order].groupby(cov.loc[prop.index, "cohort"]).mean().loc[list(c.COHORTS)]


def draw_panel_b(fig, box, spectra: pd.DataFrame, n: dict[str, int]) -> list:
    gap = 0.035
    w = (box[2] - gap * 2) / 3
    channels = list(spectra.columns)
    colours = [c.SBS96_COLOURS[ch[2:5]] for ch in channels]
    ymax = float(spectra.to_numpy().max()) * 1.08
    axes = []
    for i, g in enumerate(c.COHORTS):
        ax = fig.add_axes([box[0] + i * (w + gap), box[1], w, box[3] * 0.86])
        c.draw_bars(ax, spectra.loc[g].to_numpy(), colours)
        ax.set_ylim(0, ymax)
        if i == 0:
            ax.set_ylabel("Mean share of SBS (%)")
        for j, sub in enumerate(c.SBS96_COLOURS):
            ax.add_patch(plt.Rectangle((j * 16 - 0.4, ymax * 1.02), 15.8, ymax * 0.05,
                                       color=c.SBS96_COLOURS[sub], clip_on=False, linewidth=0))
            ax.text(j * 16 + 7.5, ymax * 1.085, sub, ha="center", va="bottom", fontsize=5)
        ax.text(0.99, 0.95, g if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1" else f"{g} (n = {n[g]})",
                transform=ax.transAxes, ha="right", va="top",
                color=c.COHORT_COLOUR[g], fontsize=6, fontweight="bold")
        axes.append(ax)
    return axes


# ------------------------------ panel c -----------------------------------
def bubble_area(prevalence_percent: float) -> float:
    return 3.0 + 40.0 * prevalence_percent / 100.0


def draw_class_block(fig, left, bottom, width, h_snake, h_matrix, cls, act, summary, cmap,
                     show_rows: bool) -> None:
    sigs = list(act.columns)
    k = len(sigs)
    # --- strip of positive tumours, sorted, with the median in red
    ax_s = fig.add_axes([left, bottom + h_matrix + 0.012 * YS, width, h_snake])
    absolute = act / c.GENOME_MB if cls in PER_MB else act
    for j, sig in enumerate(sigs):
        v = np.sort(absolute[sig][act[sig] > POSITIVE_ABOVE].to_numpy())
        if len(v) == 0:
            continue
        xs = j + np.linspace(-0.36, 0.36, len(v)) if len(v) > 1 else np.array([j])
        ax_s.scatter(xs, v, s=0.5, color="#333333", linewidths=0, rasterized=True)
        ax_s.plot([j - 0.4, j + 0.4], [np.median(v)] * 2, color="#D62728", linewidth=0.8)
    ax_s.set_yscale("log")
    ax_s.set_xlim(-0.6, k - 0.4)
    ax_s.set_xticks([])
    ax_s.spines["bottom"].set_visible(False)
    ax_s.tick_params(axis="y", labelsize=5, pad=1)
    ax_s.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax_s.set_title(f"{cls} signatures", fontsize=6.5, pad=3)
    if show_rows or cls == "CN":
        ax_s.set_ylabel("Mutations per Mb" if cls in PER_MB else "Events per tumour", fontsize=5.5)
    # --- bubble matrix
    ax = fig.add_axes([left, bottom, width, h_matrix])
    sub = summary[summary["class"] == cls]
    for i, group in enumerate(GROUPS_C):
        for j, sig in enumerate(sigs):
            r = sub[(sub["group"] == group) & (sub["signature"] == sig)].iloc[0]
            if r["n_positive"] == 0:
                continue
            ax.scatter(j, i, s=bubble_area(r["prevalence_percent"]),
                       color=cmap(min(r["median_relative_percent_in_positive"], COLOUR_CAP) / COLOUR_CAP),
                       edgecolors="#222222", linewidths=0.3, zorder=3)
    ax.axhline(0.5, color="#999999", linewidth=0.5)
    ax.set_xlim(-0.6, k - 0.4)
    ax.set_ylim(len(GROUPS_C) - 0.45, -0.55)
    ax.set_xticks(range(k))
    ax.set_xticklabels(sigs, rotation=90, fontsize=5.3)
    ax.tick_params(axis="x", length=0, pad=1.5)
    ax.tick_params(axis="y", length=0)
    if show_rows:
        ax.set_yticks(range(len(GROUPS_C)))
        ax.set_yticklabels(GROUPS_C, fontsize=6)
        for tick, g in zip(ax.get_yticklabels(), GROUPS_C):
            tick.set_color(c.COHORT_COLOUR.get(g, "black"))
    else:
        ax.set_yticks([])
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(True)
        ax.spines[side].set_color("#999999")


def draw_panel_c(fig, box, activity, summary) -> dict:
    cmap = mpl.colormaps["viridis"]
    h_snake, h_matrix, h_labels, row_gap, h_key, pad, top = (
        v * YS for v in (0.058, 0.082, 0.040, 0.030, 0.030, 0.012, 0.018))
    row_h = h_snake + pad + h_matrix + h_labels
    gap = 0.050
    first_axes = {}
    for r, classes in enumerate(ROWS_C):
        bottom = box[1] + box[3] - top - (r + 1) * row_h - r * row_gap + h_labels
        k = [activity[cls].shape[1] for cls in classes]
        usable = box[2] - gap * (len(classes) - 1)
        left = box[0]
        for cls, kk in zip(classes, k):
            w = usable * kk / sum(k)
            draw_class_block(fig, left, bottom, w, h_snake, h_matrix, cls, activity[cls],
                             summary, cmap, show_rows=(cls == classes[0]))
            if cls == classes[0]:
                first_axes[r] = (left, bottom + h_matrix + pad + h_snake)
            left += w + gap
    # keys
    y_key = box[1] + box[3] - top - 2 * row_h - row_gap - h_key
    ax_k = fig.add_axes([box[0], y_key, 0.27, 0.022])
    ax_k.axis("off")
    ax_k.set_xlim(0, 10)
    ax_k.set_ylim(0, 1)
    ax_k.text(0, 0.5, "Prevalence (%)", va="center", fontsize=5.5)
    for x, pv in zip((3.3, 4.7, 6.1, 7.6), (10, 25, 50, 100)):
        ax_k.scatter(x, 0.5, s=bubble_area(pv), color="white", edgecolors="#222222", linewidths=0.4)
        ax_k.text(x + 0.38, 0.5, str(pv), va="center", fontsize=5.5)
    ax_cb = fig.add_axes([box[0] + 0.535, y_key + 0.010, 0.17, 0.007])
    cb = mpl.colorbar.ColorbarBase(ax_cb, cmap=cmap, norm=mpl.colors.Normalize(0, COLOUR_CAP),
                                   orientation="horizontal")
    cb.set_ticks([0, 10, 20, 30])
    cb.set_ticklabels(["0", "10", "20", f"≥{int(COLOUR_CAP)}"])
    cb.ax.tick_params(labelsize=5.5, length=1.5, pad=1)
    cb.outline.set_linewidth(0.3)
    fig.text(box[0] + 0.718, y_key + 0.0135,
             "Median share of the tumour's class total\namong positive tumours (%)",
             fontsize=5.5, va="center", ha="left")
    fig.legend(handles=[Line2D([0], [0], color="#D62728", linewidth=0.9, label="Median of positive tumours")],
               loc="lower left", bbox_to_anchor=(box[0] + 0.285, y_key - 0.001), frameon=False,
               fontsize=5.5, handlelength=1.2)
    return first_axes


# ------------------------------ panel d -----------------------------------
def draw_panel_d(fig, box, burden: pd.DataFrame, tests: pd.DataFrame) -> list:
    gap = 0.047
    w = (box[2] - gap * (len(BURDENS) - 1)) / len(BURDENS)
    axes = []
    pos = {g: i for i, g in enumerate(c.COHORTS)}
    for i, (key, title, ylabel, transform) in enumerate(BURDENS):
        ax = fig.add_axes([box[0] + i * (w + gap), box[1], w, box[3] * 0.80])
        groups = []
        for g in c.COHORTS:
            v = burden.loc[burden["cohort"] == g, key].dropna().to_numpy(float)
            groups.append(v if transform == "log10" else v + 1.0)
        c.boxes(ax, groups, [c.COHORT_COLOUR[g] for g in c.COHORTS], seed=i + 1)
        ax.set_yscale("log")
        ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
        lo = min(np.min(g) for g in groups)
        hi = max(np.max(g) for g in groups)
        t = tests[tests["burden"] == key]
        n_sig = int((t["P_holm"] < 0.05).sum())
        ax.set_ylim(lo / 1.5, hi * (2.2 ** (n_sig + 0.4)))
        # brackets in log space
        y = hi * 1.5
        for _, r in t.iterrows():
            mark = c.stars(r["P_holm"])
            if not mark:
                continue
            x1, x2 = pos[r["group_1"]], pos[r["group_2"]]
            ax.plot([x1, x1, x2, x2], [y, y * 1.18, y * 1.18, y], color="black", linewidth=0.5)
            ax.text((x1 + x2) / 2, y * 1.13, mark, ha="center", va="bottom", fontsize=6)
            y *= 2.2
        ax.set_xticks(range(3))
        ax.set_xticklabels(c.COHORTS, rotation=35, ha="right", rotation_mode="anchor", fontsize=5.5)
        for tick, g in zip(ax.get_xticklabels(), c.COHORTS):
            tick.set_color(c.COHORT_COLOUR[g])
        ax.set_xlim(-0.6, 2.6)
        ax.set_title(title, fontsize=6.5, pad=3)
        ax.set_ylabel(ylabel + ("" if transform == "log10" else " (+1)"), fontsize=5.5, labelpad=1.5)
        ax.tick_params(axis="y", pad=1)
        axes.append(ax)
    fig.text(box[0] + box[2], box[1] + box[3] - 0.002, c.ADJUSTED_NOTE, ha="right", va="top",
             fontsize=5.5, style="italic")
    return axes


# ------------------------------ legend ------------------------------------
def write_legend(method: str, cov, activity, totals, summary, burden, tests) -> None:
    share = activity["SBS"].sum(axis=1) / totals["SBS"].reindex(activity["SBS"].index)
    unassigned_note = "" if share.min() > 0.999 else (
        f" MSA leaves part of each tumour's SBS unassigned (median assigned {100 * share.median():.0f}%, "
        f"{int((share == 0).sum())} tumours with none); this share is drawn in white and all percentages "
        "are of the tumour's total SBS.")
    n = cov["cohort"].value_counts()
    n_class = {cls: len(a) for cls, a in activity.items()}
    sig_n = {cls: a.shape[1] for cls, a in activity.items()}
    cc = cov.dropna(subset=c.COVARIATES)["cohort"].value_counts()
    sig_pairs = tests[tests["P_holm"] < 0.05]
    lines = [
        f"Figure 4 | Mutational signatures of oral squamous cell carcinoma ({method} version).",
        "",
        f"{len(cov)} tumours (TW {n['TW']}, TCGA {n['TCGA']}, Mutographs {n['Mutographs']}); the four "
        f"hypermutated tumours ({', '.join(c.HYPERMUTATORS)}) are left out of every class.",
        "",
        "a, Share of single base substitutions (SBS) assigned to each signature in every tumour, "
        f"by cohort. SBS activities are from {'SigProfilerAssignment' if method == 'SPA' else 'MSA (pruned attributions)'} "
        "with COSMIC v3.6 reference signatures. SBS2 and SBS13, and SBS7a and SBS7b, are drawn together; "
        "all other signatures are grouped as Other. Within each cohort tumours are ordered by their "
        "largest category (in legend order) and then by its share." + unassigned_note,
        "",
        "b, Mean 96-channel SBS spectrum of each cohort. Each tumour's counts were first scaled to "
        "proportions, so every patient has the same weight regardless of mutation count.",
        "",
        "c, Every retained signature (at least one positive tumour) in the five classes: "
        + ", ".join(f"{cls} {sig_n[cls]}" for cls in c.CLASSES) + ". A tumour is positive for a signature "
        "when its assigned activity is above zero. Circle size is the share of tumours that are positive "
        "in all tumours (OSCC) and in each cohort; colour is the median share of all events of that class in the "
        "tumour, among positive tumours. Above each column, positive tumours are drawn in increasing order with "
        f"their median in red: mutations per megabase for SBS, DBS and ID (genome size {c.GENOME_MB:.0f} Mb) "
        "and events per tumour for CN and SV. Denominators: "
        + ", ".join(f"{cls} {n_class[cls]}" for cls in c.CLASSES) + " tumours "
        "(two tumours have no DBS matrix). CN-novel and SV-novel are de novo signatures without a "
        "COSMIC match (CNV48G and SV32E of the extraction). No test is shown.",
        "",
        f"d, Burden by class. TMB is (SBS + indels) / {c.GENOME_MB:.0f} Mb; SBS, DBS and ID are counts in "
        "the mutation matrices; CN is the number of copy-number segments in the CN48 matrix; SV is the "
        "number of structural variants as in Figure 3. Boxes show median and quartiles, whiskers 1.5 x IQR, "
        "points individual tumours. Cohort pairs were compared by linear regression of the log10 burden "
        "(log10(x + 1) for counts) on cohort, age, sex, tumour purity, coverage, smoking, alcohol, primary site "
        "(buccal, tongue, others) and stage (early I-II; late III-IV or unknown), with HC3 standard errors "
        "and Holm correction over the three pairs of each burden. Patients with unknown smoking or alcohol "
        f"status are left out of the models (analysed: TW {cc['TW']}, TCGA {cc['TCGA']}, Mutographs "
        f"{cc['Mutographs']}). * P < 0.05, ** P < 0.01, *** P < 0.001; pairs without a bracket are not "
        "significant.",
        "",
        "Significant pairs in d: " + ("; ".join(
            f"{r.burden} {r.group_2} vs {r.group_1} {r.fold_2_over_1:.2f}-fold (Holm P = {r.P_holm:.2g})"
            for r in sig_pairs.itertuples()) if len(sig_pairs) else "none") + ".",
    ]
    (c.OUT / f"Figure4_{method}_legend.txt").write_text("\n".join(lines) + "\n")


# ------------------------------ figure ------------------------------------
def build(method: str) -> None:
    cov = c.load_cohorts()
    matrices = {cls: c.load_matrix(cls, cov.index) for cls in c.CLASSES}
    activity = c.load_activities(method, cov.index)
    for cls in c.CLASSES:                       # activities and matrices must hold the same tumours
        if set(activity[cls].index) != set(matrices[cls].index):
            c.stop(f"{cls}: activity table and matrix list different tumours")
    totals = class_totals(matrices)
    summary = signature_summary(activity, totals, cov)
    burden = burden_table(matrices, cov)
    tests = burden_tests(burden, cov)

    fig = plt.figure(figsize=(FIG_W, FIG_H))
    L, R = 0.075, 0.985
    W = R - L
    box_a = ybox((L, 0.905, W, 0.062))
    box_b = ybox((L, 0.770 + (SPECTRA_UP if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1" else 0.0), W, 0.090))
    box_c = ybox((L, 0.283, W, 0.462))       # 0.015 closer to panel b
    box_d = ybox((L, 0.086, W, 0.185))       # directly under the panel c keys
    axes_a = draw_panel_a(fig, box_a, activity["SBS"], totals["SBS"], cov)
    n = cov["cohort"].value_counts().to_dict()
    axes_b = draw_panel_b(fig, box_b, mean_spectra(matrices["SBS"], cov), n)
    draw_panel_c(fig, box_c, activity, summary)
    axes_d = draw_panel_d(fig, box_d, burden, tests)
    c.panel_letter(fig, axes_a[0], "a", dx=-0.065)
    c.panel_letter(fig, axes_b[0], "b", dx=-0.065, dy=0.022)
    fig.text(L - 0.065, box_c[1] + box_c[3] - 0.004, "" if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1" else "c",
             fontsize=9, fontweight="bold",
             ha="left", va="bottom")
    c.panel_letter(fig, axes_d[0], "d", dx=-0.065, dy=0.020)
    c.save(fig, f"Figure4_{method}")

    summary.to_csv(c.OUT / f"Figure4_{method}_signature_summary.csv", index=False)
    tests.to_csv(c.OUT / f"Figure4_{method}_burden_tests.csv", index=False)
    burden.to_csv(c.OUT / "Figure4_burden_per_tumour.csv")
    long = []
    for cls, act in activity.items():
        t = act.stack().rename("activity").reset_index()
        t.columns = ["patient", "signature", "activity"]
        t.insert(1, "class", cls)
        t["assigned_total"] = t["patient"].map(act.sum(axis=1))
        t["class_total"] = t["patient"].map(totals[cls])
        t["relative_percent"] = 100.0 * t["activity"] / t["class_total"].where(t["class_total"] > 0)
        t["positive"] = (t["activity"] > POSITIVE_ABOVE).astype(int)
        long.append(t)
    long = pd.concat(long, ignore_index=True)
    long.insert(1, "cohort", long["patient"].map(cov["cohort"]))
    long.to_csv(c.OUT / f"Figure4_{method}_patient_level_activities.csv", index=False)
    write_legend(method, cov, activity, totals, summary, burden, tests)


def main() -> None:
    c.check_inputs()
    c.use_arial()
    methods = [m for m in sys.argv[1:] if m in c.SBS_METHODS] or list(c.SBS_METHODS)
    for m in methods:
        build(m)
    print("done")


if __name__ == "__main__":
    main()
