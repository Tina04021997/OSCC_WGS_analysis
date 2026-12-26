#!/usr/bin/env python3
"""New panels of Figure 1 (the mutation burden paradox): b, c, d.

    python panels/fig1_panels.py

b  TMB, SBS, DBS and indel burdens: the three cohorts and, right of a dashed line on the same axis, TW
   chewers and never-chewers (five boxes)
c  fold difference of each burden, TW against TCGA and against Mutographs, under three models:
   unadjusted; adjusted for tumour purity and coverage; fully adjusted
d  genome aberration and structural variants in the three cohorts
Also drawn here: structural variants of each class in the four groups (file fig1_ED_sv_classes, an Extended
Data page). Panel e is cut from the cohort page by make_figures.py.

Genome aberration (computed on the ASCAT segments by
modules/genome_architecture as `genome_aberration_existing_definition`): per cent of the covered autosomes
that is not at nMajor = nMinor = half the baseline copy number (so copy-neutral LOH counts). It is a
percentage, so its pair models are linear (difference in percentage points), not log10, and it has no
row in the fold-difference panel c. Copy-number segments are tested (the table has their rows, as
the signature module does) but are not drawn.

Data and models are those of the signature module (modules/signatures: fig4_common.py,
make_figure4.py): raw matrix totals, TMB = (SBS + indels) / 3,300 Mb, the four hypermutated
tumours left out, linear model on log10 (log10(x + 1) for counts) inside each pair of groups,
HC3 standard errors, Holm over the pairs of one burden. Covariates: age, sex, tumour purity,
tumour coverage, smoking, alcohol, primary site and stage.
Writes panels/out/fig1_*.pdf and panels/out/fig1_burden_tests.tsv.
"""
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import figlib as L                                                     # noqa: E402

plt = L.use_style()
import matplotlib as mpl                                               # noqa: E402
from scipy.stats import gaussian_kde                                   # noqa: E402
c = L.load_module("signatures", "fig4_common.py", "fig4_common")
m = L.load_module("signatures", "make_figure4.py", "make_figure4")

FULL = list(c.COVARIATES)
MODELS = [("Unadjusted", []), ("Purity and coverage", ["purity", "coverage"]), ("Fully adjusted", FULL)]
POINT = {"TMB": "TMB", "SBS": "SBS", "DBS": "DBS", "ID": "Indels", "CN": "CN segments", "SV": "SVs"}
FOREST_KEYS = ["TMB", "SBS", "DBS", "ID", "SV"]      # rows of panel c (fold differences)
# title of a box plot: the name of the burden in panel c (and its unit when it is not a count per tumour). The
# y axis has plain numbers and no label of its own. Counts are drawn as count + 1 on the log axis; that is said
# in the legend, not on the panel.
BOX_TITLE = {"TMB": "TMB (per Mb)", "SBS": "SBS", "DBS": "DBS", "ID": "Indels", "CN": "CN segments", "SV": "SVs",
             "GA": "Genome aberration (%)", "SV_DEL": "Deletions", "SV_DUP": "Tandem duplications", "SV_INV": "Inversions",
             "SV_BND": "Translocations"}
# panel e: Delly PASS calls of each class per tumour, columns of the per-tumour table of the genome architecture module
SV_CLASSES = [("SV_DEL", "Deletions"), ("SV_DUP", "Tandem duplications"), ("SV_INV", "Inversions"), ("SV_BND", "Translocations")]
GA_FILE = L.MODULES / "genome_architecture" / "out" / "Figure3_per_tumour.tsv"
GA_COLUMN = "genome_aberration_existing_definition"
BOX_H, BOX_BOTTOM, BOX_AXES = 1.70, 0.20, 1.17       # inches: panel height, room under the x axis, height of the axes
BOX_LEFT, BOX_GAP = 0.28, 0.335                      # inches: left of the first plot, between two plots


def design(data, tested, covariates):
    cols, names = [np.ones(len(data)), tested], ["intercept", "tested"]
    for name in covariates:
        v = data[name].to_numpy(float)
        if name in ("age", "purity", "coverage"):
            v = (v - v.mean()) / v.std(ddof=0) if v.std(ddof=0) > 0 else v * 0
        if np.ptp(v) == 0:
            continue
        cols.append(v)
        names.append(name)
    X = np.column_stack(cols)
    while np.linalg.matrix_rank(X) < X.shape[1]:
        X, names = X[:, :-1], names[:-1]
    return X, names


def pair_model(y, cov, column, first, second, covariates):
    """log10 outcome ~ group + covariates in the two groups; effect = second minus first."""
    d = cov[cov[column].isin([first, second])].join(y.rename("y"), how="inner").dropna(subset=["y"] + FULL)
    X, names = design(d, (d[column] == second).to_numpy(float), covariates)
    beta, se, p = c.ols_hc3(X, d["y"].to_numpy(float))
    return dict(group_1=first, group_2=second, n_1=int((d[column] == first).sum()), n_2=int((d[column] == second).sum()),
                log10_difference_2_minus_1=beta, SE=se, fold_2_over_1=10 ** beta, CI95_low=10 ** (beta - 1.96 * se),
                CI95_high=10 ** (beta + 1.96 * se), P=p, covariates_in_model=", ".join(names[2:]))


def pair_model_linear(y, cov, column, first, second, covariates):
    """Outcome on its own scale ~ group + covariates in the two groups; effect = second minus first."""
    d = cov[cov[column].isin([first, second])].join(y.rename("y"), how="inner").dropna(subset=["y"] + FULL)
    X, names = design(d, (d[column] == second).to_numpy(float), covariates)
    beta, se, p = c.ols_hc3(X, d["y"].to_numpy(float))
    return dict(group_1=first, group_2=second, n_1=int((d[column] == first).sum()), n_2=int((d[column] == second).sum()),
                difference_2_minus_1=beta, SE=se, difference_CI95_low=beta - 1.96 * se, difference_CI95_high=beta + 1.96 * se,
                P=p, covariates_in_model=", ".join(names[2:]))


def all_tests(burden, cov):
    rows = []
    for grouping, column, levels in (("cohort", "cohort", list(c.COHORTS)), ("group", "group", L.GROUPS)):
        for model, covariates in MODELS:                      # genome aberration: linear, percentage points
            block = [dict(burden="GA", outcome="linear (% of autosomes)", grouping=grouping, model=model,
                          **pair_model_linear(burden["GA"].dropna(), cov, column, a, b, covariates)) for a, b in combinations(levels, 2)]
            for row, adjusted in zip(block, L.holm([r["P"] for r in block])):
                row["P_holm"] = adjusted
            rows += block
    linear = rows
    rows = []
    for key, _, unit, transform in m.BURDENS:
        v = burden[key].dropna()
        y = np.log10(v) if transform == "log10" else np.log10(v + 1.0)
        for grouping, column, levels in (("cohort", "cohort", list(c.COHORTS)), ("group", "group", L.GROUPS)):
            for model, covariates in MODELS:
                block = [dict(burden=key, outcome=transform, grouping=grouping, model=model,
                              **pair_model(y, cov, column, a, b, covariates)) for a, b in combinations(levels, 2)]
                for row, adjusted in zip(block, L.holm([r["P"] for r in block])):
                    row["P_holm"] = adjusted
                rows += block
    for key, _ in SV_CLASSES:                                 # panel e: SVs of one class, drawn and modelled as the counts above
        y = np.log10(burden[key].dropna() + 1.0)
        for grouping, column, levels in (("cohort", "cohort", list(c.COHORTS)), ("group", "group", L.GROUPS)):
            for model, covariates in MODELS:
                block = [dict(burden=key, outcome="log10(x + 1)", grouping=grouping, model=model,
                              **pair_model(y, cov, column, a, b, covariates)) for a, b in combinations(levels, 2)]
                for row, adjusted in zip(block, L.holm([r["P"] for r in block])):
                    row["P_holm"] = adjusted
                rows += block
    return pd.concat([pd.DataFrame(rows), pd.DataFrame(linear)], ignore_index=True)


def violins(ax, groups, colours, log, width=0.72, seed=1):
    """Filled violins with every tumour drawn as a point. The outline is the kernel density of the tumours
    (Gaussian kernel, Scott bandwidth; of log10 of the value on a log axis), cut at the smallest and the largest
    value, each violin scaled to the same greatest width. Bar: interquartile range; black line: median."""
    rng = np.random.default_rng(seed)
    for x, v, colour in zip(range(len(groups)), groups, colours):
        v = np.asarray(v, float)
        v = v[np.isfinite(v)]
        if len(v) < 3 or np.ptp(v) == 0:
            L.stop("a violin needs at least three tumours with different values")
        t = np.log10(v) if log else v
        kde = gaussian_kde(t)
        grid = np.linspace(t.min(), t.max(), 200)
        half = kde(grid) / kde(grid).max() * width / 2.0
        y = 10.0 ** grid if log else grid
        ax.fill_betweenx(y, x - half, x + half, facecolor=mpl.colors.to_rgba(colour, 0.30), edgecolor=colour, linewidth=0.6, zorder=2)
        at = kde(t) / kde(grid).max() * width / 2.0               # a point stays inside the outline at its height
        ax.scatter(x + rng.uniform(-0.80, 0.80, len(v)) * at, v, s=1.6, color=colour, alpha=0.45, linewidths=0, zorder=3, rasterized=True)
        q1, q2, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([x, x], [q1, q3], color=colour, linewidth=1.6, solid_capstyle="butt", zorder=4)
        ax.plot([x - 0.17, x + 0.17], [q2, q2], color="black", linewidth=0.8, solid_capstyle="butt", zorder=5)


def box_axes(ax, burden, key, transform, column, levels, colours, labels, tests, seed, style="box"):
    groups = []
    for g in levels:
        v = burden.loc[burden[column] == g, key].dropna().to_numpy(float)
        groups.append(v if transform in ("log10", "linear") else v + 1.0)
    if style == "violin":
        violins(ax, groups, colours, log=transform != "linear", seed=seed)
    else:
        c.boxes(ax, groups, colours, seed=seed)
    pos = {g: i for i, g in enumerate(levels)}
    marks = [(pos[r.group_1], pos[r.group_2], c.stars(r.P_holm)) for r in tests.itertuples() if c.stars(r.P_holm)]
    if transform == "linear":                   # a percentage: linear axis from 0 to 100, brackets above it
        step = 12.0
        ax.set_ylim(-3, 104 + step * len(marks))
        ax.set_yticks([0, 25, 50, 75, 100])
        y = 103.0
        for x1, x2, mark in sorted(marks, key=lambda q: (q[1] - q[0], q[0])):
            ax.plot([x1, x1, x2, x2], [y, y + 2.5, y + 2.5, y], color="black", linewidth=0.5)
            ax.text((x1 + x2) / 2, y + 1.3, mark, ha="center", va="bottom", fontsize=6)
            y += step
        ax.spines["left"].set_bounds(0, 100)
        _box_x_axis(ax, key, levels, colours, labels)
        return
    ax.set_yscale("log")
    L.plain_log_axis(ax.yaxis)
    lo, hi = min(np.min(g) for g in groups), max(np.max(g) for g in groups)
    # each bracket takes a factor `step` of the log axis; the factor is raised until the foot of a
    # bracket clears the stars of the bracket under it (5.5 pt), whatever the number of brackets
    height_pt = ax.get_position().height * ax.figure.get_figheight() * 72.0
    step = 2.2
    while len(marks) > 1 and step < 6.0:
        decades = np.log10(hi * step ** (len(marks) + 0.4)) - np.log10(lo / 1.5)
        if np.log10(step / 1.18) * height_pt / decades >= 5.5:
            break
        step += 0.1
    ax.set_ylim(lo / 1.5, hi * (step ** (len(marks) + 0.4)))
    y = hi * 1.5
    for x1, x2, mark in sorted(marks, key=lambda q: (q[1] - q[0], q[0])):
        ax.plot([x1, x1, x2, x2], [y, y * 1.18, y * 1.18, y], color="black", linewidth=0.5)
        ax.text((x1 + x2) / 2, y * 1.13, mark, ha="center", va="bottom", fontsize=6)
        y *= step
    if (transform == "log10") != (key == "TMB"):
        L.stop(f"{key}: the title of the box plot states the wrong unit")
    _box_x_axis(ax, key, levels, colours, labels)


def _box_x_axis(ax, key, levels, colours, labels):
    ax.set_xticks(range(len(levels)))
    ax.set_xticklabels(labels, fontsize=5.0 if len(levels) > 3 else 5.5)       # horizontal, as in Figures 2 and 5
    for tick, colour in zip(ax.get_xticklabels(), colours):
        tick.set_color(colour)
    ax.set_xlim(-0.55, len(levels) - 0.45)
    ax.set_title(BOX_TITLE[key], fontsize=6.0, pad=3)
    ax.tick_params(axis="y", pad=1)


def box_panel(name, burden, tests, keys, column, levels, colours, labels, grouping, width_each, note=True, gap=BOX_GAP,
              axes_h=BOX_AXES, style="box"):
    n = len(keys)
    BOX_H = BOX_BOTTOM + axes_h + 0.33                # as the constant of the same name when axes_h = BOX_AXES
    fig_w = BOX_LEFT + n * width_each + (n - 1) * gap + 0.03
    fig = plt.figure(figsize=(fig_w, BOX_H))
    for i, key in enumerate(keys):
        transform = "linear" if key == "GA" else "log10(x + 1)" if key in dict(SV_CLASSES) else next(b for b in m.BURDENS if b[0] == key)[3]
        ax = fig.add_axes([(BOX_LEFT + i * (width_each + gap)) / fig_w, BOX_BOTTOM / BOX_H, width_each / fig_w, axes_h / BOX_H])
        t = tests[(tests.burden == key) & (tests.grouping == grouping) & (tests.model == "Fully adjusted")]
        box_axes(ax, burden, key, transform, column, levels, colours, labels, t, i + 1, style=style)
    if note:                                    # note=2: on two lines (a panel narrower than the sentence)
        text = L.ADJ_NOTE_COVERAGE if note is True else L.ADJ_NOTE_COVERAGE.replace("coverage, ", "coverage,\n")
        fig.text(0.995, 0.995, text, ha="right", va="top", fontsize=5.0, style="italic", linespacing=1.05)
    L.save_panel(fig, name)


# panel b: the three cohorts, then (right of a dashed line) TW chewers and never-chewers, on one axis
COMBINED_X = {"TW": 0.0, "TCGA": 1.0, "Mutographs": 2.0, "TW chewers": 3.35, "TW never-chewers": 4.35}
COMBINED_DIVIDER = 2.675
BRACKET_INSET = 0.06                                    # a bracket ends this far from the middle of its box


def bracket_levels(marks):
    """Lowest free level for each bracket; brackets that only meet at a box may share a level."""
    placed, levels = [], []
    for x1, x2, mark in sorted(marks, key=lambda q: (q[1] - q[0], q[0])):
        level = 0
        while any(lv == level and x1 < b - 1e-9 and x2 > a + 1e-9 for a, b, lv in levels):
            level += 1
        levels.append((x1, x2, level))
        placed.append((x1, x2, mark, level))
    return placed


def combined_axes(ax, burden, key, transform, tests, seed):
    groups, colours = [], []
    for g in COMBINED_X:
        column = "cohort" if g in c.COHORTS else "group"
        v = burden.loc[burden[column] == g, key].dropna().to_numpy(float)
        groups.append(v if transform == "log10" else v + 1.0)
        colours.append(c.COHORT_COLOUR[g] if g in c.COHORTS else L.GROUP_COLOUR[g])
    c.boxes(ax, groups, colours, positions=list(COMBINED_X.values()), seed=seed)
    # stars: among the three cohorts, Holm over their three pairs; a pair with TW chewers or TW never-chewers,
    # Holm over the six pairs of the four groups (the TCGA-Mutographs pair is drawn once, from the cohort tests)
    t = tests[(tests.burden == key) & (tests.model == "Fully adjusted")]
    cohort, group = t[t.grouping == "cohort"], t[t.grouping == "group"]
    group = group[group.group_1.str.startswith("TW ") | group.group_2.str.startswith("TW ")]
    if len(cohort) != 3 or len(group) != 5:
        L.stop(f"{key}: expected 3 cohort pairs and 5 pairs with a chewing group, found {len(cohort)} and {len(group)}")
    marks = [tuple(sorted((COMBINED_X[r.group_1], COMBINED_X[r.group_2]))) + (c.stars(r.P_holm),)
             for r in pd.concat([cohort, group]).itertuples() if c.stars(r.P_holm)]
    placed = bracket_levels(marks)
    n_levels = 1 + max((lv for *_, lv in placed), default=-1)
    ax.set_yscale("log")
    L.plain_log_axis(ax.yaxis)
    lo, hi = min(np.min(g) for g in groups), max(np.max(g) for g in groups)
    height_pt = ax.get_position().height * ax.figure.get_figheight() * 72.0
    step = 2.2
    while n_levels > 1 and step < 6.0:                    # as box_axes: the stars of a level clear the bracket above
        decades = np.log10(hi * step ** (n_levels + 0.4)) - np.log10(lo / 1.5)
        if np.log10(step / 1.18) * height_pt / decades >= 5.5:
            break
        step += 0.1
    ax.set_ylim(lo / 1.5, hi * (step ** (n_levels + 0.4)))
    ax.plot([COMBINED_DIVIDER] * 2, [lo / 1.5, hi * 1.25], color="#8A8A8A", linewidth=0.5, linestyle=(0, (2, 2)), zorder=1)
    for x1, x2, mark, level in placed:
        y = hi * 1.5 * step ** level
        ax.plot([x1 + BRACKET_INSET, x1 + BRACKET_INSET, x2 - BRACKET_INSET, x2 - BRACKET_INSET], [y, y * 1.18, y * 1.18, y],
                color="black", linewidth=0.5)
        # the stars sit over the middle of their bracket, or beside it when a foot of the bracket above comes down there
        feet = [f for a, b, _, lv in placed if lv == level + 1 for f in (a + BRACKET_INSET, b - BRACKET_INSET)]
        middle = (x1 + x2) / 2
        at = next((x for x in (middle, middle - 0.3, middle + 0.3, middle - 0.5, middle + 0.5)
                   if x1 + 0.2 <= x <= x2 - 0.2 and all(abs(x - f) > 0.26 for f in feet)), middle)
        ax.text(at, y * 1.13, mark, ha="center", va="bottom", fontsize=6)
    ax.set_xticks(list(COMBINED_X.values()))
    ax.set_xticklabels([L.GROUP_SHORT.get(g, g) for g in COMBINED_X], fontsize=5.5)
    for tick, colour in zip(ax.get_xticklabels(), colours):
        tick.set_color(colour)
    ax.set_xlim(-0.6, 4.95)
    ax.set_title(BOX_TITLE[key], fontsize=6.0, pad=3)
    ax.tick_params(axis="y", pad=1)


def combined_panel(name, burden, tests, keys, width_each):
    n = len(keys)
    fig_w = BOX_LEFT + n * width_each + (n - 1) * BOX_GAP + 0.03
    fig = plt.figure(figsize=(fig_w, BOX_H))
    for i, key in enumerate(keys):
        transform = next(b for b in m.BURDENS if b[0] == key)[3]
        ax = fig.add_axes([(BOX_LEFT + i * (width_each + BOX_GAP)) / fig_w, BOX_BOTTOM / BOX_H, width_each / fig_w, BOX_AXES / BOX_H])
        combined_axes(ax, burden, key, transform, tests, i + 1)
        if (transform == "log10") != (key == "TMB"):
            L.stop(f"{key}: the title of the box plot states the wrong unit")
    fig.text(0.995, 0.995, L.ADJ_NOTE_COVERAGE, ha="right", va="top", fontsize=5.0, style="italic")
    L.save_panel(fig, name)


# beside panel d: mean share of each SV class among the SVs of a tumour, in the four groups (the bar of the genome
# architecture page, drawn here at the size of the row; same tumours, same numbers)
SHARE_CLASSES = [("SV_DEL", "Del.", "#6F8FB0"), ("SV_DUP", "Dupl.", "#CF8A86"), ("SV_INV", "Inv.", "#9CC3B8"),
                 ("SV_BND", "Transl.", "#B29E8C"), ("SV_INS", "Ins.", "#D5D5D5")]
SHARE_NAME = {"SV_DEL": "Deletion", "SV_DUP": "Tandem dupl.", "SV_INV": "Inversion", "SV_BND": "Transloc.", "SV_INS": "Insertion"}


def share_panel(name, per_tumour):
    with_sv = per_tumour[per_tumour["SV_total"] > 0]
    shares = {g: [float((sub[key] / sub["SV_total"]).mean() * 100) for key, _, _ in SHARE_CLASSES]
              for g in L.GROUPS for sub in [with_sv[with_sv["group"] == g]]}
    reported = pd.read_csv(GA_FILE.with_name("Figure3_group_summary.tsv"), sep="\t")
    for g in L.GROUPS:                               # the numbers of the genome architecture page, to the last digit
        for (key, _, _), value in zip(SHARE_CLASSES, shares[g]):
            row = reported[(reported["measure"] == f"SV composition: {SHARE_NAME[key]} (mean share per tumour)") & (reported["group"] == g)]
            if len(row) != 1 or abs(float(row["percent"].iloc[0]) - value) > 1e-9:
                L.stop(f"SV class shares: {g} {key} differs from the genome architecture module")
        if abs(sum(shares[g]) - 100.0) > 1e-6:
            L.stop(f"SV class shares of {g} do not add up to 100%")
    width, height, left, bottom, axes_h = 1.84, 1.70, 0.40, 0.36, 1.12      # the key is level with the titles of d
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([left / width, bottom / height, (width - left - 0.09) / width, axes_h / height])
    for y, g in enumerate(L.GROUPS):
        start = 0.0
        for (key, _, colour), value in zip(SHARE_CLASSES, shares[g]):
            ax.barh(y, value, left=start, height=0.74, color=colour, linewidth=0)
            start += value
    ax.set_xlim(0, 100)
    ax.set_ylim(len(L.GROUPS) - 0.45, -0.55)
    ax.set_yticks(range(len(L.GROUPS)))
    ax.set_yticklabels([L.GROUP_SHORT[g] for g in L.GROUPS], fontsize=5.5)
    for tick, g in zip(ax.get_yticklabels(), L.GROUPS):
        tick.set_color(L.GROUP_COLOUR[g])
    ax.tick_params(axis="y", length=0, pad=2)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.tick_params(axis="x", pad=1.5)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.set_xlabel("Mean share of a tumour's SVs (%)", fontsize=5.5, labelpad=1.5)
    ax.legend(handles=[mpl.patches.Patch(facecolor=colour, label=label) for _, label, colour in SHARE_CLASSES], loc="lower left",
              bbox_to_anchor=(-0.02, 1.0), ncol=5, fontsize=5.0, frameon=False, handlelength=0.8, handleheight=0.8,
              handletextpad=0.3, columnspacing=0.7, borderaxespad=0.2)
    L.save_panel(fig, name)
    print("SV class shares equal to modules/genome_architecture/out/Figure3_group_summary.tsv: yes")


def forest_panel(tests):
    """Fold difference TW / comparator for each burden under the three models."""
    keys = FOREST_KEYS
    comparators = ["TCGA", "Mutographs"]
    height, bottom = 1.80, 0.31                                     # inches; the axes are as tall as those of the box plots
    fig = plt.figure(figsize=(2.75, height))
    offsets = {"Unadjusted": 0.26, "Purity and coverage": 0.0, "Fully adjusted": -0.26}
    for k, comp in enumerate(comparators):
        ax = fig.add_axes([0.215 + k * 0.385, bottom / height, 0.355, BOX_AXES / height])
        colour = c.COHORT_COLOUR[comp]
        for i, key in enumerate(keys):
            y0 = len(keys) - 1 - i
            if i % 2 == 0:
                ax.axhspan(y0 - 0.5, y0 + 0.5, color="#F4F4F4", lw=0, zorder=0)
            for model, _ in MODELS:
                r = tests[(tests.burden == key) & (tests.grouping == "cohort") & (tests.model == model)
                          & (tests.group_1 == "TW") & (tests.group_2 == comp)].iloc[0]
                est, lo, hi = 1 / r.fold_2_over_1, 1 / r.CI95_high, 1 / r.CI95_low       # TW relative to the comparator
                y = y0 + offsets[model]
                ax.plot([lo, hi], [y, y], color=colour if model == "Fully adjusted" else "#8A8A8A", lw=0.7, zorder=2,
                        solid_capstyle="butt")
                face = colour if model == "Fully adjusted" else "#8A8A8A" if model == "Purity and coverage" else "white"
                ax.plot([est], [y], marker="s" if model == "Fully adjusted" else "o", ms=3.0 if model == "Fully adjusted" else 2.6,
                        mfc=face, mec=colour if model == "Fully adjusted" else "#8A8A8A", mew=0.6, zorder=3, ls="none")
                if model == "Fully adjusted" and c.stars(r.P_holm):       # the stars of the cohort brackets of panels b and d
                    ax.text(hi * 1.12, y - 0.10, c.stars(r.P_holm), ha="left", va="center", fontsize=6, color=colour)
        ax.axvline(1, color="#555555", lw=0.5, zorder=1)
        ax.set_xscale("log")
        ax.set_xlim(0.2, 2.6)
        ax.set_xticks([0.25, 0.5, 1, 2])
        ax.set_xticklabels(["0.25", "0.5", "1", "2"])
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.set_ylim(-0.55, len(keys) - 0.45)
        ax.set_yticks(range(len(keys)))
        ax.set_yticklabels([POINT[k_] for k_ in keys][::-1] if k == 0 else [], fontsize=5.4)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_title(f"TW against {comp}", fontsize=5.8, pad=3, color=colour)
    fig.text(0.60, (bottom - 0.185) / height, "Fold difference in burden", ha="center", va="top",
             fontsize=5.5)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], marker="o", ms=2.6, mfc="white", mec="#8A8A8A", mew=0.6, color="#8A8A8A", lw=0.7, label="Unadjusted"),
               Line2D([], [], marker="o", ms=2.6, mfc="#8A8A8A", mec="#8A8A8A", mew=0.6, color="#8A8A8A", lw=0.7, label="Purity and coverage"),
               Line2D([], [], marker="s", ms=3.0, mfc="#222222", mec="#222222", mew=0.6, color="#222222", lw=0.7, label="Fully adjusted")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.60, 0.998), ncol=3, frameon=False, fontsize=5.0,
               handletextpad=0.3, columnspacing=0.9, borderaxespad=0)
    L.save_panel(fig, "fig1_c_adjusted_fold")


def main():
    cov = c.load_cohorts()
    tw = pd.read_csv(L.INPUTS / "profiles" / "profile_TW_OSCC.txt", sep="\t", low_memory=False)
    chew = pd.to_numeric(tw.set_index(tw["Patient"].map(c.norm_id))["R_CHEWEVER_MOD"], errors="coerce")
    if set(chew.index) != set(cov.index[cov.cohort == "TW"]) or chew.isna().any():
        L.stop("chewing status is missing for a TW tumour")
    cov["group"] = cov["cohort"]
    cov.loc[chew.index, "group"] = chew.map({1.0: "TW chewers", 0.0: "TW never-chewers"})
    matrices = {cls: c.load_matrix(cls, cov.index) for cls in c.CLASSES}
    burden = m.burden_table(matrices, cov)
    burden["group"] = cov["group"]
    ga = pd.read_csv(GA_FILE, sep="\t")
    ga = ga.set_index(ga["patient"].map(c.norm_id))
    if ga.loc[ga["CN_evaluable"].astype(str).str.lower() != "true", GA_COLUMN].notna().any() or not set(burden.index) <= set(ga.index):
        L.stop(f"{GA_FILE}: a tumour of the burden table is missing, or a tumour without copy-number calls has a value")
    burden["GA"] = 100.0 * ga[GA_COLUMN].reindex(burden.index)
    if burden["GA"].isna().any() or not burden["GA"].between(0, 100).all():
        L.stop("genome aberration is missing or outside 0-100% for a tumour")
    for key, _ in SV_CLASSES:                                 # Delly PASS calls of one class per tumour (genome architecture module)
        burden[key] = pd.to_numeric(ga[key], errors="coerce").reindex(burden.index)
        if burden[key].isna().any():
            L.stop(f"{GA_FILE}: {key} is missing for a tumour")
    tests = all_tests(burden, cov)
    L.PANELS.mkdir(parents=True, exist_ok=True)
    tests.to_csv(L.PANELS / "fig1_burden_tests.tsv", sep="\t", index=False)
    cohort_colours = [c.COHORT_COLOUR[g] for g in c.COHORTS]
    # b: cohorts and, right of the divider, TW chewers and never-chewers, in one panel
    combined_panel("fig1_b_burden_cohorts_and_chewing", burden, tests, ["TMB", "SBS", "DBS", "ID"], 1.38)
    forest_panel(tests)
    box_panel("fig1_d_structural_burden", burden, tests, ["GA", "SV"], "cohort", list(c.COHORTS), cohort_colours,
              [L.GROUP_SHORT.get(g, g) for g in c.COHORTS], "cohort", 0.80, note=2, style="violin")
    box_panel("fig1_ED_sv_classes", burden, tests, [k for k, _ in SV_CLASSES], "group", L.GROUPS,
              [L.GROUP_COLOUR[g] for g in L.GROUPS], [L.GROUP_SHORT[g] for g in L.GROUPS], "group", 1.38, axes_h=0.90)
    share_panel("fig1_d_sv_class_shares", pd.read_csv(GA_FILE, sep="\t"))
    for old in ("fig1_b_point_mutation_burden", "fig1_d_burden_by_chewing", "fig1_e_structural_burden", "fig1_f_sv_classes",
                "fig1_e_sv_classes"):
        for suffix in (".pdf", ".png"):                      # panel files that are not written here
            (L.PANELS / (old + suffix)).unlink(missing_ok=True)
    full = tests[tests.model == "Fully adjusted"]
    print("tumours:", cov.group.value_counts().to_dict())
    print(full[full.grouping == "cohort"].assign(fold=lambda t: t.fold_2_over_1.round(2), P_holm=lambda t: t.P_holm.map("{:.2g}".format))
          [["burden", "group_1", "group_2", "fold", "P_holm"]].to_string(index=False))
    # the cohort tests must reproduce the signature module (same data, same model)
    module = pd.read_csv(L.MODULES / "signatures" / "out" / "Figure4_MSA_burden_tests.csv")
    merged = full[(full.grouping == "cohort") & (full.burden != "GA")].merge(module, on=["burden", "group_1", "group_2"], suffixes=("", "_module"))
    worst = float((merged["P"] - merged["P_module"]).abs().max())
    if len(merged) != 18 or worst > 1e-9:
        L.stop(f"cohort tests differ from the signature module (largest difference in P {worst:g})")
    print("cohort tests equal to modules/signatures/out/Figure4_MSA_burden_tests.csv: yes")


if __name__ == "__main__":
    main()
