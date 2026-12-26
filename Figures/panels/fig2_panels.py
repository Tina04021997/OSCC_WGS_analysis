#!/usr/bin/env python3
"""New panels of Figure 2 (distinct mechanisms of driver acquisition): b, c, d, e, f.

    python panels/fig2_panels.py

b  altered driver genes per tumour (one hit, the 29 drivers) by group, and against the tumour
   mutation burden. Tests: Poisson regression inside each pair of groups, robust standard
   errors, Holm over the six pairs. Stars: the model with the covariates and log10 TMB (as panel c);
   the table also holds the model without the mutation burden.
c  adjusted driver frequency comparisons, TW against TCGA and TW against Mutographs: the model with
   mutation burden is drawn, both models are in the table (the Firth models of the driver extended
   module; read from its statistics table, nothing is refitted here).
d  FAT1 inactivation mechanisms by group: one class per altered tumour, and the share of
   tumours with biallelic inactivation.
e  PIK3CA: protein-changing mutations along the protein by cohort, and the domain tests of
   modules/pik3ca_domains (adjusted Firth models).
f  dN/dS by cohort for the main drivers (dNdScv run on the cluster, dNdS_PIK3CA_domains/out).
Covariates of every adjusted model: age, sex, tumour purity, smoking, alcohol, primary site and
stage (figlib.COVS; with tumour coverage in the sensitivity run, OSCC_COVERAGE=1).
Writes panels/out/fig2_*.pdf and panels/out/fig2_*.tsv.
"""
import re
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import figlib as L                                                     # noqa: E402

plt = L.use_style()
import matplotlib as mpl                                               # noqa: E402
from matplotlib.lines import Line2D                                    # noqa: E402
from matplotlib.patches import Patch, Rectangle                        # noqa: E402
from scipy.stats import t as student_t                                 # noqa: E402

dose = L.load_module("dose_response", "make_figure6.py", "dose")       # model functions (Firth, Poisson, linear)
DL = L.MODULES / "driver_landscape" / "out"
STATUS = {"TW": "TW", "TCGA": "TCGA", "Mutographs": "Mutograph"}
MECHANISMS = [("Homozygous deletion", "#56B4E9"), ("Nonsense or splice-site", "#D55E00"), ("Frameshift indel", "#E69F00"),
              ("Coding-disrupting SV", "#8C564B"), ("Missense or in-frame", "#009E73")]
DOMAINS = [("ABD", 16, 105, "#C9D6E8"), ("RBD", 187, 289, "#D9E7C8"), ("C2", 330, 487, "#F3E2B8"),
           ("Helical", 517, 694, "#E8C9D6"), ("Kinase", 697, 1068, "#CFC6E6")]
# gene as dNdScv names it, label, class shown (truncating = nonsense + splice site; missense)
DNDS_GENES = [("TP53", "TP53", "tru"), ("CDKN2A.p16INK4a", "CDKN2A", "tru"), ("FAT1", "FAT1", "tru"), ("NOTCH1", "NOTCH1", "tru"),
              ("CASP8", "CASP8", "tru"), ("EPHA2", "EPHA2", "tru"), ("KMT2B", "KMT2B", "tru"),
              ("PIK3CA", "PIK3CA", "mis"), ("HRAS", "HRAS", "mis")]
DNDS_CLASS = {"tru": "truncating (nonsense + splice)", "mis": "missense"}
DNDS_GROUPS = [("TW", "TW", "#2B7CD7"), ("TCGA", "TCGA", "#1B946A"), ("Mutographs", "Mutographs", "#AC6009")]
TMB_EDGES = [0.0, 2.0, 4.0, 8.0, np.inf]          # classes of mutation burden of panel b (mutations per Mb)
TMB_LABELS = ["< 2", "2 to 4", "4 to 8", "\u2265 8"]
MIN_IN_CLASS = 5                                  # fewer tumours of a group in a class: not drawn


# ------------------------------------------------------------------ b
def panel_b(t):
    burden = pd.read_csv(DL / "OSCC_Figure2.main.panel_c_driver_burden.tsv", sep="\t")
    burden.index = burden["sample"].map(L.norm_id)
    t = t.join(burden[["one_hit_burden", "functional_burden"]])
    if t["one_hit_burden"].isna().any():
        L.stop("a tumour has no driver burden")
    rows = []
    for measure in ("one_hit_burden", "functional_burden"):
        for model, extra in (("covariates", []), ("covariates + log10 TMB", ["log_tmb"])):
            block = []
            for a, b in combinations(L.GROUPS, 2):
                sub = t[t.group.isin([a, b])].copy()
                sub["second"] = (sub.group == b).astype(float)
                fit = dose.fit_count(sub, measure, "second", L.COVS + extra)
                block.append(dict(measure=measure, model=model, group_1=a, group_2=b, n=fit["n"],
                                  rate_ratio_2_over_1=np.exp(fit["beta"]), ci_low=np.exp(fit["beta"] - 1.96 * fit["se"]),
                                  ci_high=np.exp(fit["beta"] + 1.96 * fit["se"]), P=fit["p"]))
            for row, adjusted in zip(block, L.holm([r["P"] for r in block])):
                row["P_holm"] = adjusted
            rows += block
    tests = pd.DataFrame(rows)
    tests.to_csv(L.PANELS / "fig2_b_driver_burden_tests.tsv", sep="\t", index=False)

    fig = plt.figure(figsize=(1.95, 2.6))
    ax = fig.add_axes([0.20, 0.61, 0.77, 0.30])
    colours = [L.GROUP_COLOUR[g] for g in L.GROUPS]
    L.filled_boxes(ax, [t.loc[t.group == g, "one_hit_burden"] for g in L.GROUPS], colours, point_size=1.8)
    shown = tests[(tests.measure == "one_hit_burden") & (tests.model == "covariates + log10 TMB")]     # stars: at the same mutation burden
    pos = {g: i for i, g in enumerate(L.GROUPS)}
    marks = [(pos[r.group_1], pos[r.group_2], L.stars(r.P_holm)) for r in shown.itertuples() if L.stars(r.P_holm)]
    top = float(t.one_hit_burden.max())
    ax.set_ylim(-0.4, top + 0.6 + 1.25 * len(marks))
    y = top + 0.5
    for x1, x2, mark in sorted(marks, key=lambda q: (q[1] - q[0], q[0])):
        ax.plot([x1, x1, x2, x2], [y, y + 0.25, y + 0.25, y], color="black", lw=0.5)
        ax.text((x1 + x2) / 2, y + 0.12, mark, ha="center", va="bottom", fontsize=6)
        y += 1.25
    ax.set_yticks(range(0, int(top) + 1, 2))
    ax.set_xticks(range(4))
    ax.set_xticklabels([L.GROUP_SHORT[g] for g in L.GROUPS])
    for tick, colour in zip(ax.get_xticklabels(), colours):
        tick.set_color(colour)
    ax.set_xlim(-0.6, 3.6)
    ax.set_ylabel("Altered driver genes")

    # lower plot: the number of altered drivers at a given mutation burden. The tumours are put into classes of
    # mutation burden (TMB_EDGES, mutations per Mb); a point is the mean of a group in a class, the line its 95%
    # confidence interval (t distribution); a group is not drawn in a class in which it has fewer than
    # MIN_IN_CLASS tumours.
    ax2 = fig.add_axes([0.20, 0.165, 0.77, 0.30])                  # bottom as in panels c and d
    shift = np.linspace(-0.24, 0.24, len(L.GROUPS))
    binned = []
    for k, g in enumerate(L.GROUPS):
        sub = t[t.group == g]
        xs, means = [], []
        for i in range(len(TMB_LABELS)):
            v = sub.loc[(sub.tmb >= TMB_EDGES[i]) & (sub.tmb < TMB_EDGES[i + 1]), "one_hit_burden"].to_numpy(float)
            mean = float(v.mean()) if len(v) else np.nan
            half = float(student_t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else np.nan
            drawn = len(v) >= MIN_IN_CLASS
            binned.append(dict(group=g, mutations_per_Mb=TMB_LABELS[i], n=len(v), mean_altered_drivers=mean,
                               ci95_low=mean - half, ci95_high=mean + half, drawn=int(drawn)))
            if drawn:
                ax2.plot([i + shift[k]] * 2, [mean - half, mean + half], color=L.GROUP_COLOUR[g], lw=0.7, zorder=2,
                         solid_capstyle="butt")
                xs.append(i + shift[k])
                means.append(mean)
        ax2.plot(xs, means, color=L.GROUP_COLOUR[g], lw=0.8, marker="o", ms=2.8, mew=0, zorder=3)
    if sum(r["n"] for r in binned) != len(t):
        L.stop("the classes of mutation burden do not hold every tumour once")
    pd.DataFrame(binned).to_csv(L.PANELS / "fig2_b_driver_burden_by_TMB_class.tsv", sep="\t", index=False)
    for i in range(1, len(TMB_LABELS)):
        ax2.axvline(i - 0.5, color="#DDDDDD", lw=0.4, zorder=0)
    ax2.set_xticks(range(len(TMB_LABELS)))
    ax2.set_xticklabels(TMB_LABELS)
    ax2.tick_params(axis="x", length=0)
    ax2.set_xlim(-0.5, len(TMB_LABELS) - 0.5)
    ax2.set_ylim(0, max(r["ci95_high"] for r in binned if r["drawn"]) * 1.04)
    ax2.set_yticks(range(0, int(ax2.get_ylim()[1]) + 1, 2))
    ax2.set_xlabel("Mutations per Mb")
    ax2.set_ylabel("Altered driver genes\n(mean)", linespacing=1.0)
    handles = [Line2D([], [], marker="o", ms=2.8, mew=0, ls="-", lw=0.8, color=L.GROUP_COLOUR[g], label=L.GROUP_SHORT[g]) for g in L.GROUPS]
    ax2.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, frameon=False, fontsize=5.0,
               handletextpad=0.3, columnspacing=0.7, borderaxespad=0, handlelength=1.3)
    fig.text(0.985, 0.998, L.ADJ_NOTE.replace("purity, ", "purity, mutation burden,\n"), ha="right", va="top", fontsize=5.0,
             style="italic", linespacing=1.05)
    L.save_panel(fig, "fig2_b_driver_burden")
    return tests


# ------------------------------------------------------------------ c
def panel_c():
    stat = pd.read_csv(L.MODULES / "driver_extended" / "EDF2F_adjusted_driver_comparisons_statistics.csv")
    order = pd.read_csv(DL / "OSCC_Figure2.main.gene_order.tsv", sep="\t")
    genes = [g for g in order["gene"] if g in set(stat["gene"])]
    contrasts = [("TW vs TCGA", "TCGA"), ("TW vs Mutographs", "Mutographs")]
    lo, hi = 1 / 32, 45                        # room on the right for the stars after the longest interval
    fig = plt.figure(figsize=(2.75, 2.6))
    width = 0.385
    for k, (contrast, comp) in enumerate(contrasts):
        ax = fig.add_axes([0.20 + k * (width + 0.02), 0.165, width, 0.735])
        colour = L.COHORT_COLOUR[comp]
        for i, gene in enumerate(genes):
            y0 = len(genes) - 1 - i
            if i % 2 == 0:
                ax.axhspan(y0 - 0.5, y0 + 0.5, color="#F4F4F4", lw=0, zorder=0)
            # one estimate per gene: the model with the covariates and the mutation burden (the
            # estimates without the mutation burden are in the table of this panel and in EDF2F)
            for model, dy, marker, filled in (("tmb", 0.0, "o", True),):
                r = stat[(stat.gene == gene) & (stat.contrast == contrast) & (stat.model == model)]
                if r.empty or not np.isfinite(r.iloc[0].OR):
                    continue
                r = r.iloc[0]
                alpha = 1.0          # every estimate is drawn alike: the Firth interval already shows how little a rare gene says
                est, low, high = (float(np.clip(v, lo, hi)) for v in (r.OR, r.CI_low, r.CI_high))
                ax.plot([low, high], [y0 + dy] * 2, color=colour, lw=0.7, alpha=alpha, zorder=2, solid_capstyle="butt")
                ax.plot([est], [y0 + dy], marker=marker, ms=3.0 if filled else 2.6, mfc=colour if filled else "white", mec=colour,
                        mew=0.6, alpha=alpha, zorder=3, ls="none")
                if L.stars(r.q):                         # q: Benjamini-Hochberg over genes x cohort pairs of the model
                    ax.text(high * 1.25, y0 + dy - 0.22, L.stars(r.q), ha="left", va="center", fontsize=6, color="#222222")
        ax.axvline(1, color="#555555", lw=0.5, zorder=1)
        ax.set_xscale("log", base=2)
        ax.set_xlim(lo, hi)
        ax.set_xticks([1 / 16, 1 / 4, 1, 4, 16])
        ax.set_xticklabels(["1/16", "1/4", "1", "4", "16"])
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.set_ylim(-0.6, len(genes) - 0.4)
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels([L.ital(g) for g in genes][::-1] if k == 0 else [], fontsize=5.2)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_title(f"TW against {comp}", fontsize=5.8, pad=3, color=colour)
    fig.text(0.20 + width + 0.01, 0.083, "Adjusted odds ratio of alteration", ha="center", va="top", fontsize=5.5)
    fig.text(0.995, 0.998, L.ADJ_NOTE.replace("purity, ", "purity, mutation burden,\n"), ha="right", va="top", fontsize=5.0,
             style="italic", linespacing=1.05)
    L.save_panel(fig, "fig2_c_adjusted_driver_frequency")
    keep = stat[stat.model.isin(["primary", "tmb"]) & stat.contrast.isin([c for c, _ in contrasts])]
    keep.to_csv(L.PANELS / "fig2_c_adjusted_driver_frequency.tsv", sep="\t", index=False)


# ------------------------------------------------------------------ d
def fat1_class(hit_types, mutation, homdel):
    """One mechanism per altered tumour, in the order of MECHANISMS."""
    if homdel != "NONE":
        return "Homozygous deletion"
    if re.search(r"PTV:(Nonsense_Mutation|Splice_Site|Nonstop_Mutation|Translation_Start_Site)", mutation):
        return "Nonsense or splice-site"
    if "PTV:Frame_Shift" in mutation:
        return "Frameshift indel"
    if "Coding SV" in hit_types:
        return "Coding-disrupting SV"
    return "Missense or in-frame"


def panel_d(t):
    ps = pd.read_csv(DL / "OSCC_Figure2.per_sample.tsv", sep="\t", low_memory=False)
    ps.index = ps["sample"].map(L.norm_id)
    status = pd.concat([pd.read_csv(L.INPUTS / "driver_status" / f"{STATUS[c]}_TSG_oncogene_status.csv", low_memory=False,
                                    usecols=["sample", "FAT1_mutation"]) for c in STATUS])
    status.index = status["sample"].map(L.norm_id)
    f = t[["group"]].join(ps[["FAT1_hit_types", "FAT1_homdel_class", "FAT1_biallelic", "FAT1_evaluable_one_hit"]]).join(status["FAT1_mutation"])
    f["altered"] = f["FAT1_hit_types"].astype(str).str.strip() != "."
    f["class"] = [fat1_class(str(h), str(mut), str(hd)) if a else "" for h, mut, hd, a in
                  zip(f.FAT1_hit_types, f.FAT1_mutation, f.FAT1_homdel_class, f.altered)]
    rows = []
    for g in L.GROUPS:
        sub = f[f.group == g]
        row = dict(group=g, n=len(sub), altered=int(sub.altered.sum()), biallelic=int((sub.FAT1_biallelic == 1).sum()))
        row.update({name: int((sub["class"] == name).sum()) for name, _ in MECHANISMS})
        rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv(L.PANELS / "fig2_d_FAT1_mechanisms.tsv", sep="\t", index=False)
    # any FAT1 alteration between the groups: Firth logistic regression inside each pair of groups with the
    # covariates, Holm over the six pairs (as for the TERT promoter in Figure 5a)
    d = t.join(f[["altered"]].astype(float))
    blocks = []
    for model, extra in (("covariates", []), ("covariates + log10 TMB", ["log_tmb"])):      # the second: table only
        block = []
        for a, b in combinations(L.GROUPS, 2):
            sub = d[d.group.isin([a, b])].copy()
            sub["second"] = (sub.group == b).astype(float)
            fit = dose.fit_binary(sub, "altered", "second", L.COVS + extra)
            block.append(dict(endpoint="any FAT1 alteration", model=model, group_1=a, group_2=b, n=fit["n"],
                              odds_ratio_2_over_1=np.exp(fit["beta"]), ci_low=np.exp(fit["beta"] - 1.96 * fit["se"]),
                              ci_high=np.exp(fit["beta"] + 1.96 * fit["se"]), P=fit["p"], note=fit["note"]))
        block = pd.DataFrame(block)
        block["P_holm"] = L.holm(block["P"].to_numpy())
        blocks.append(block)
    pd.concat(blocks, ignore_index=True).to_csv(L.PANELS / "fig2_d_FAT1_mechanisms_tests.tsv", sep="\t", index=False)
    print(blocks[1].assign(OR=blocks[1].odds_ratio_2_over_1.round(2), P_holm=blocks[1].P_holm.map("{:.2g}".format))
          [["model", "group_1", "group_2", "n", "OR", "P_holm"]].to_string(index=False))
    tests = blocks[0]                                       # drawn: the model with the covariates
    print(tests.assign(OR=tests.odds_ratio_2_over_1.round(2), P=tests.P.map("{:.2g}".format), P_holm=tests.P_holm.map("{:.2g}".format))
          [["group_1", "group_2", "n", "OR", "P", "P_holm"]].to_string(index=False))
    fig = plt.figure(figsize=(2.25, 2.6))
    ax = fig.add_axes([0.175, 0.165, 0.80, 0.745])
    for i, r in table.iterrows():
        bottom = 0.0
        for name, colour in MECHANISMS:
            share = 100 * r[name] / r["n"]
            ax.bar(i, share, 0.66, bottom=bottom, color=colour, lw=0)
            bottom += share
        ax.plot([i], [100 * r["biallelic"] / r["n"]], marker="D", ms=3.2, mfc="white", mec="black", mew=0.7, ls="none", zorder=4)
    ax.set_xticks(range(4))
    ax.set_xticklabels([L.GROUP_SHORT[g] for g in L.GROUPS])
    for tick, g in zip(ax.get_xticklabels(), L.GROUPS):
        tick.set_color(L.GROUP_COLOUR[g])
    ax.set_xlim(-0.6, 3.6)
    ax.set_ylim(0, 62)
    ax.set_ylabel(f"Tumours with {L.ital('FAT1')} altered (%)")
    pos = {g: i for i, g in enumerate(L.GROUPS)}
    marks = [(pos[r.group_1], pos[r.group_2], L.stars(r.P_holm)) for r in tests.itertuples() if L.stars(r.P_holm)]
    y = 100 * float((table["altered"] / table["n"]).max()) + 1.5
    for x1, x2, mark in sorted(marks, key=lambda q: (q[1] - q[0], q[0])):          # brackets over the bars, in data units
        ax.plot([x1, x1, x2, x2], [y, y + 0.8, y + 0.8, y], color="black", lw=0.5)
        ax.text((x1 + x2) / 2, y + 0.2, mark, ha="center", va="bottom", fontsize=6)
        y += 3.4
    if marks:
        ax.set_ylim(0, max(62, y + 1.0))
    fig.text(0.985, 0.998, L.ADJ_NOTE_2, ha="right", va="top", fontsize=5.0, style="italic", linespacing=1.05)
    handles = [Patch(facecolor=colour, label=name) for name, colour in MECHANISMS]
    handles.append(Line2D([], [], marker="D", ms=3.2, mfc="white", mec="black", mew=0.7, ls="none", label="Biallelic inactivation"))
    ax.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 0.85 if marks else 1.0), ncol=1, frameon=False, fontsize=5.0,
              handlelength=0.9, handleheight=0.8, labelspacing=0.4, borderaxespad=0, handletextpad=0.5)   # empty corner, under the brackets
    L.save_panel(fig, "fig2_d_FAT1_mechanisms")
    return table


# ------------------------------------------------------------------ e
def panel_e():
    out = L.MODULES / "pik3ca_domains" / "out"
    mut = pd.read_csv(out / "PIK3CA_mutations_annotated.tsv", sep="\t")
    tests = pd.read_csv(out / "PIK3CA_domain_tests.tsv", sep="\t")
    counts = pd.read_csv(out / "PIK3CA_domain_counts.tsv", sep="\t").set_index("group")
    fig = plt.figure(figsize=(4.3, 1.95))
    ax = fig.add_axes([0.075, 0.26, 0.545, 0.555])             # clear of the row names of the forest
    stacks = {}
    for cohort in L.COHORTS:
        for residue, n in mut[mut.cohort == cohort].groupby("residue").size().items():
            base = stacks.get(residue, 0)
            ax.plot([residue, residue], [0, base + n], color="#9A9A9A", lw=0.4, zorder=1)
            ax.scatter([residue] * n, base + np.arange(1, n + 1), s=7, color=L.COHORT_COLOUR[cohort], linewidths=0.25,
                       edgecolors="white", zorder=3)
            stacks[residue] = base + n
    top = max(stacks.values())
    for residue, label in ((1047, "H1047"), (545, "E542 / E545"), (345, "N345")):
        height = max(stacks.get(r, 0) for r in ({1047: [1047], 545: [542, 545, 546], 345: [345]}[residue]))
        ax.text(residue - (14 if residue == 1047 else 0), height + (0.2 if residue == 1047 else 0.9), label,
                ha="right" if residue == 1047 else "center", va="center" if residue == 1047 else "bottom", fontsize=5.1)
    ax.add_patch(Rectangle((1, -1.55), 1067, 0.9, facecolor="#E6E6E6", lw=0, clip_on=False))
    for name, start, end, colour in DOMAINS:
        ax.add_patch(Rectangle((start, -1.75), end - start, 1.3, facecolor=colour, edgecolor="#777777", lw=0.3, clip_on=False))
        ax.text((start + end) / 2, -1.1, name, ha="center", va="center", fontsize=5.1, clip_on=False)
    ax.set_xlim(1, 1068)
    ax.set_ylim(0, top + 2.2)
    ax.set_xticks([1, 200, 400, 600, 800, 1068])
    ax.spines["bottom"].set_position(("outward", 9))
    ax.set_yticks(range(0, int(top) + 1, 4))
    ax.set_xlabel(f"{L.ital('PIK3CA')} amino-acid position")
    ax.set_ylabel("Tumours with the change")
    handles = [Line2D([], [], marker="o", ms=3.0, ls="none", color=L.COHORT_COLOUR[c],
                      label=f"{c} ({int(counts.loc[c, 'mutated'])} of {int(counts.loc[c, 'n_tumours'])})") for c in L.COHORTS]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.05), frameon=False, fontsize=5.0, handletextpad=0.2,
              borderaxespad=0, labelspacing=0.3)

    ax2 = fig.add_axes([0.80, 0.196, 0.165, 0.619])                # x axis on the line of the lollipop axis (9 pt outward)
    model = [m for m in tests.model.unique() if m.startswith("Firth logistic")][0]
    endpoints = [("Any protein-changing mutation", "Any missense or in-frame mutation, among all tumours"),
                 ("Kinase-domain mutation", "Kinase-domain mutation, among all tumours"),
                 ("H1047 hotspot", "H1047 hotspot, among all tumours"),
                 ("Helical-domain mutation", "Helical-domain mutation, among all tumours")]
    shown = []
    for i, (label, endpoint) in enumerate(endpoints):
        y0 = len(endpoints) - 1 - i
        if i % 2 == 0:
            ax2.axhspan(y0 - 0.5, y0 + 0.5, color="#F4F4F4", lw=0, zorder=0)
        for comparison, comp, dy in (("TW vs TCGA", "TCGA", 0.17), ("TW vs Mutographs", "Mutographs", -0.17)):
            r = tests[(tests.comparison == comparison) & (tests.endpoint == endpoint) & (tests.model == model)]
            if r.empty or not np.isfinite(r.iloc[0].odds_ratio):
                continue
            r = r.iloc[0]
            shown.append(r)
            colour = L.COHORT_COLOUR[comp]
            est, low, high = (float(np.clip(v, 1 / 8, 64)) for v in (r.odds_ratio, r.ci_low, r.ci_high))
            ax2.plot([low, high], [y0 + dy] * 2, color=colour, lw=0.7, zorder=2, solid_capstyle="butt")
            ax2.plot([est], [y0 + dy], marker="s", ms=3.0, color=colour, ls="none", zorder=3)
            if r.p < 0.05:
                ax2.text(64 * 1.12, y0 + dy - 0.07, L.stars(r.p), ha="left", va="center", fontsize=5.6, color=colour, clip_on=False)
    ax2.axvline(1, color="#555555", lw=0.5, zorder=1)
    ax2.set_xscale("log", base=2)
    ax2.set_xlim(1 / 8, 64)
    ax2.set_xticks([1 / 4, 1, 4, 16, 64])
    ax2.set_xticklabels(["1/4", "1", "4", "16", "64"])
    ax2.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax2.set_ylim(-0.6, len(endpoints) - 0.4)
    ax2.set_yticks(range(len(endpoints)))
    ax2.set_yticklabels([e[0].replace(" mutation", "\nmutation", 1) if len(e[0]) > 18 else e[0] for e in endpoints][::-1], fontsize=5.0)
    ax2.tick_params(axis="y", length=0)
    ax2.spines["left"].set_visible(False)
    ax2.set_xlabel("Adjusted odds ratio")
    handles = [Line2D([], [], marker="s", ms=3.0, color=L.COHORT_COLOUR[c], lw=0.7, label=f"TW against {c}") for c in ("TCGA", "Mutographs")]
    ax2.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.12, 1.01), ncol=1, frameon=False, fontsize=5.0, handletextpad=0.3,
               borderaxespad=0, labelspacing=0.25)
    fig.text(0.995, 0.995, L.ADJ_NOTE, ha="right", va="top", fontsize=5.0, style="italic")
    L.save_panel(fig, "fig2_e_PIK3CA_domains")
    pd.DataFrame(shown).to_csv(L.PANELS / "fig2_e_PIK3CA_domain_tests_shown.tsv", sep="\t", index=False)


# ------------------------------------------------------------------ f
def panel_f():
    by = pd.read_csv(L.INPUTS / "dnds" / "dnds_drivers_by_group.tsv", sep="\t")
    comp = pd.read_csv(L.INPUTS / "dnds" / "dnds_drivers_comparison.tsv", sep="\t")
    fig = plt.figure(figsize=(2.75, 1.95))
    ax = fig.add_axes([0.165, 0.196, 0.825, 0.60])                # x axis on the line of panel e
    lo, hi = 0.3, 30000
    rows = []
    for i, (gene, label, kind) in enumerate(DNDS_GENES):
        if i % 2 == 0:
            ax.axvspan(i - 0.5, i + 0.5, color="#F4F4F4", lw=0, zorder=0)
        for k, (group, _, colour) in enumerate(DNDS_GROUPS):
            r = by[(by.group == group) & (by.gene == gene)]
            if len(r) != 1:
                L.stop(f"dN/dS table: {len(r)} rows for {gene} in {group}")
            r = r.iloc[0]
            est, low, high = r[f"{kind}_mle"], r[f"{kind}_low"], r[f"{kind}_high"]
            x = i + (k - 1) * 0.24
            rows.append(dict(gene=label, mutation_class=DNDS_CLASS[kind], group=group,
                             dnds=est, ci_low=low, ci_high=high))
            if est <= 0:
                ax.plot([x], [lo * 1.15], marker="v", ms=2.6, color=colour, ls="none", zorder=3)
                continue
            ax.plot([x, x], [max(low, lo), min(high, hi)], color=colour, lw=0.7, zorder=2, solid_capstyle="butt")
            ax.plot([x], [min(est, hi)], marker="s", ms=3.0, color=colour, ls="none", zorder=3)
        cls = DNDS_CLASS[kind]
        marks = []
        for comparison, x1, x2 in (("TW vs TCGA", -0.24, 0.0), ("TW vs Mutographs", -0.24, 0.24)):
            r = comp[(comp.comparison == comparison) & (comp["class"] == cls) & (comp.gene == gene)]
            if len(r) and np.isfinite(r.iloc[0].q) and L.stars(r.iloc[0].q):
                marks.append((i + x1, i + x2, L.stars(r.iloc[0].q)))
        for level, (x1, x2, mark) in enumerate(marks):
            y = hi * (0.30 if level == 0 else 0.95)
            ax.plot([x1, x1, x2, x2], [y / 1.25, y, y, y / 1.25], color="black", lw=0.5, clip_on=False)
            ax.text((x1 + x2) / 2, y * 0.93, mark, ha="center", va="bottom", fontsize=6, clip_on=False)
    ax.axhline(1, color="#555555", lw=0.5, zorder=1)
    ax.set_yscale("log")
    ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_ylim(lo, hi * 2.6)
    ax.set_yticks([1, 10, 100, 1000, 10000])
    ax.set_yticklabels(["1", "10", "100", "1,000", "10,000"])
    ax.set_xlim(-0.6, len(DNDS_GENES) - 0.4)
    ax.set_xticks(range(len(DNDS_GENES)))
    ax.set_xticklabels([L.ital(label) for _, label, _ in DNDS_GENES], rotation=35, ha="right", rotation_mode="anchor")
    ax.set_ylabel("dN/dS")
    split = sum(1 for *_, kind in DNDS_GENES if kind == "tru") - 0.5
    ax.axvline(split, color="#999999", lw=0.5, ls=(0, (3, 2)))
    ax.text((split - 0.5) / 2, 1.01, "Truncating", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.2)
    ax.text((split + len(DNDS_GENES) - 0.5) / 2, 1.01, "Missense", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.2)
    handles = [Line2D([], [], marker="s", ms=3.0, color=colour, lw=0.7, label=label) for _, label, colour in DNDS_GROUPS]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.58, 0.998), ncol=3, frameon=False, fontsize=5.0, handletextpad=0.3,
               columnspacing=0.9, borderaxespad=0)
    L.save_panel(fig, "fig2_f_dNdS")
    pd.DataFrame(rows).to_csv(L.PANELS / "fig2_f_dNdS_shown.tsv", sep="\t", index=False)


def main():
    L.PANELS.mkdir(parents=True, exist_ok=True)
    t = L.tumour_table()
    tests = panel_b(t)
    panel_c()
    table = panel_d(t)
    panel_e()
    panel_f()
    shown = tests[(tests.measure == "one_hit_burden")]
    print(shown.assign(RR=shown.rate_ratio_2_over_1.round(2), P_holm=shown.P_holm.map("{:.2g}".format))
          [["model", "group_1", "group_2", "RR", "P_holm"]].to_string(index=False))
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
