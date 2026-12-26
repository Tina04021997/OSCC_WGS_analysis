#!/usr/bin/env python3
"""New panels of Figure 5 (TERT promoter mutations and chromosomal instability): a, b, c, f, g, and two
Extended Data pages (does TERT status explain the cohort difference; TERT effect inside each cohort
without and with TP53 status in the model).

    python panels/fig5_panels.py

a  tumours with a TERT promoter hotspot mutation (C228T or C250T) in the four groups, among the
   tumours in which the hotspots could be called. Bars are split by hotspot (a tumour with
   C228T is drawn as C228T). Stars: Firth logistic regression inside each pair of groups,
   adjusted for age, sex, tumour purity, smoking, alcohol, primary site and stage (with tumour
   coverage in the sensitivity run, OSCC_COVERAGE=1); Holm over the six pairs. Counts are those of the TERT promoter step (checked).
c  TERT promoter mutation by cumulative betel dose in TW (never-chewers and tertiles of
   quid-years), with the odds ratio per unit of log2(1 + quid-years) without and with the
   mutation burden in the model (the dose panel of Figure 4, same models).
f  other routes to telomere maintenance (TERT rearrangement, amplification, TERT on ecDNA, ATRX / DAXX
   alteration) in TERT promoter wild-type against mutant tumours: the numbers and the adjusted tests of
   modules/tert_mechanisms (its source-data table is read; nothing is fitted here).
ED (whether TERT prevalence explains population differences in CIN):
   coefficient of TW (against TCGA and Mutographs)
   for the measures of panels d and e, from the model without and with TERT status
   (rows "cohort effect ..." of Figure3_TERT_tests.tsv, the TERT comparison module; nothing is fitted here).
   Stars: Benjamini-Hochberg q over the 15 measures, for each of the two models.
ED (cohort-specific analyses adjusted for TP53): TERT mutant against wild type inside each
   cohort and in all cohorts, for the same 15 measures, without and with TP53 class in the model
   (none / monoallelic / biallelic: functional call = biallelic, one hit that is not a functional call =
   monoallelic, as in Figure3_revision/TERT_driver_independence). The models are those of the TERT
   comparison module (its own functions are used; the model without TP53 must reproduce its table).
Calls: inputs/tert/TERT_calls_per_tumour.tsv (Figure3_revision/TERT_promoter).
Writes panels/out/fig5_*.pdf and panels/out/fig5_*.tsv.

INPUT (besides those of panels a and c)
    modules/tert_mechanisms/figure/TERT_alt_mechanisms_figure_source_data.tsv        panel f
    modules/genome_architecture/tert_comparison/out/Figure3_TERT_tests.tsv           both ED pages
    modules/genome_architecture/tert_comparison/out/Figure3_TERT_per_tumour.tsv      ED page (measures per tumour)
    modules/tables_drivers/ST6A_patient_gene_calls.tsv                               ED page (TP53 calls; main copies)
    inputs/derived/covariates.tsv                                                    ED page
"""
import os
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import figlib as L                                                     # noqa: E402

plt = L.use_style()
from matplotlib.lines import Line2D                                    # noqa: E402
from matplotlib.patches import Patch, Rectangle                                   # noqa: E402

f4 = L.load_module("../panels", "fig4_panels.py", "fig4_panels")       # dose_panel, tw_table, wilson
dose = f4.dose
C228T, C250T = "#B2182B", "#F4A259"
TERT_OUT = L.MODULES / "genome_architecture" / "tert_comparison" / "out"
MECHANISMS = L.MODULES / "tert_mechanisms" / "figure" / "TERT_alt_mechanisms_figure_source_data.tsv"
DRIVER_CALLS = L.HERE / "modules" / "tables_drivers" / "ST6A_patient_gene_calls.tsv"     # driver calls do not depend on coverage
STATUS_COLOUR = {"TERT wild type": "#9AA0A6", "TERT mutant": "#00798C"}                  # as in the TERT figures
TP53_CLASSES = ["None", "Monoallelic", "Biallelic"]                                      # the first is the reference
NOTE_COHORT = L.ADJ_NOTE.replace("Adjusted for age", "Adjusted for cohort, age")


def calls():
    t = pd.read_csv(L.INPUTS / "tert" / "TERT_calls_per_tumour.tsv", sep="\t")
    t.index = t["tumour"].map(L.norm_id)
    d = L.tumour_table().join(t[["C228T_status", "C250T_status", "C228T_or_C250T_status", "C228T_or_C250T_power_ok"]])
    if d["C228T_or_C250T_status"].isna().any():
        L.stop("a tumour has no TERT call")
    # as in the TERT promoter step: a tumour counts when the hotspots could be called (enough power); uncertain and
    # not evaluable tumours, and mutant calls in tumours without enough power, are left out of the denominator
    powered = d["C228T_or_C250T_power_ok"].astype(str).str.lower().eq("true")
    d["tert"] = d["C228T_or_C250T_status"].map({"mutant": 1.0, "wild_type": 0.0}).where(powered)
    d["hotspot"] = np.where(d["tert"] != 1, "", np.where(d["C228T_status"] == "mutant", "C228T", "C250T"))
    return d


def panel_a(d):
    rows, tests = [], []
    for g in L.GROUPS:
        sub = d[(d.group == g) & d.tert.notna()]
        rows.append(dict(group=g, callable=len(sub), mutant=int(sub.tert.sum()), C228T=int((sub.hotspot == "C228T").sum()),
                         C250T=int((sub.hotspot == "C250T").sum())))
    table = pd.DataFrame(rows)
    table["percent"] = 100 * table.mutant / table.callable
    # the counts must be those of the TERT promoter step
    step = pd.read_csv(L.INPUTS / "tert" / "TERT_group_frequencies.tsv", sep="\t")
    step = step[step["endpoint"].str.startswith("C228T or C250T")].set_index("group").reindex(L.GROUPS)
    if (step["mutant"].to_numpy() != table["mutant"].to_numpy()).any() or (step["evaluable"].to_numpy() != table["callable"].to_numpy()).any():
        L.stop("TERT counts differ from the group table of the TERT promoter step")
    print("TERT counts equal to inputs/tert/TERT_group_frequencies.tsv: yes")
    for a, b in combinations(L.GROUPS, 2):
        sub = d[d.group.isin([a, b])].copy()
        sub["second"] = (sub.group == b).astype(float)
        f = dose.fit_binary(sub, "tert", "second", L.COVS)
        tests.append(dict(group_1=a, group_2=b, n=f["n"], odds_ratio_2_over_1=np.exp(f["beta"]), ci_low=np.exp(f["beta"] - 1.96 * f["se"]),
                          ci_high=np.exp(f["beta"] + 1.96 * f["se"]), P=f["p"], note=f["note"]))
    tests = pd.DataFrame(tests)
    tests["P_holm"] = L.holm(tests["P"].to_numpy())
    table.to_csv(L.PANELS / "fig5_a_TERT_prevalence.tsv", sep="\t", index=False)
    tests.to_csv(L.PANELS / "fig5_a_TERT_prevalence_tests.tsv", sep="\t", index=False)

    fig = plt.figure(figsize=(1.95, 1.6))                                 # height and axis line of panel c
    ax = fig.add_axes([0.215, 0.235, 0.76, 0.475])
    for i, r in table.iterrows():
        first = 100 * r.C228T / r.callable
        ax.bar(i, first, 0.66, color=C228T, lw=0)
        ax.bar(i, 100 * r.C250T / r.callable, 0.66, bottom=first, color=C250T, lw=0)
        lo, hi = f4.wilson(r.mutant, r.callable)
        ax.plot([i, i], [lo, hi], color="black", lw=0.6)
    ax.set_xticks(range(4))
    ax.set_xticklabels([L.GROUP_SHORT[g] for g in L.GROUPS])
    for tick, g in zip(ax.get_xticklabels(), L.GROUPS):
        tick.set_color(L.GROUP_COLOUR[g])
    ax.set_xlim(-0.6, 3.6)
    ax.set_ylim(0, 100)
    ax.set_ylabel(f"Tumours with {L.ital('TERT')}\npromoter mutation (%)", linespacing=1.05)
    pos = {g: i for i, g in enumerate(L.GROUPS)}
    marks = [(pos[r.group_1], pos[r.group_2], L.stars(r.P_holm)) for r in tests.itertuples() if L.stars(r.P_holm)]
    L.brackets(ax, marks, y_top=5.0, step_pt=6.5, size=6)
    handles = [Patch(facecolor=C228T, label="C228T"), Patch(facecolor=C250T, label="C250T")]
    ax.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 1.0), frameon=False, fontsize=5.0, handlelength=0.9, handleheight=0.8,
              labelspacing=0.3, borderaxespad=0.1)
    fig.text(0.985, 0.998, L.ADJ_NOTE_2, ha="right", va="top", fontsize=5.0, style="italic",
             linespacing=1.05)
    L.save_panel(fig, "fig5_a_TERT_prevalence")
    return table, tests


# ------------------------------------------------------------------ b
def panel_b(d):
    """The two hotspots on the TERT promoter with the number of mutant tumours (the mutant tumours of panel a).
    A diagram: the positions along the promoter are not to scale. Drawn as tall as panels a and c, with its
    title at the top of the panel and the promoter on the line of their x axes."""
    count = {"C228T": int((d.hotspot == "C228T").sum()), "C250T": int((d.hotspot == "C250T").sum())}
    if sum(count.values()) != int((d.tert == 1).sum()):
        L.stop("the hotspot counts do not add up to the TERT mutant tumours")
    width, height = 2.30, 1.6
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width * 72)
    ax.set_ylim(0, height * 72)                          # points from the bottom left corner of the panel
    ax.axis("off")
    base = 0.235 * height * 72                           # the axes of a and c start at 0.235 of the same height
    x0, x1 = 6.0, width * 72 - 30.0                      # promoter line; the gene box starts at x1
    ax.plot([x0, x1], [base, base], color="black", lw=1.3, solid_capstyle="butt", zorder=2)
    ax.add_patch(Rectangle((x1, base - 5.0), 28.0, 10.0, facecolor="#4D4D4D", edgecolor="none", zorder=3))     # the gene box
    ax.text(x1 + 14.0, base - 0.3, L.ital("TERT"), ha="center", va="center", fontsize=5.5, color="white", zorder=4)
    ax.text(x1, base - 8.5, "ATG", ha="center", va="top", fontsize=5.5)
    ax.text(x0, base - 8.5, "promoter", ha="left", va="top", fontsize=5.5, color="#777777")
    spots = [("C250T", "c.\u2212146C>T", x0 + 0.36 * (x1 - x0), 34.0, C250T, "right"),
             ("C228T", "c.\u2212124C>T", x0 + 0.60 * (x1 - x0), 58.0, C228T, "left")]
    biggest = max(count.values())
    for name, change, x, stem, colour, side in spots:
        size = 9.0 * np.sqrt(count[name] / biggest)      # area of the head in proportion to the number of tumours
        ax.plot([x, x], [base, base + stem], color="#777777", lw=0.9, zorder=1)
        ax.plot([x], [base + stem], marker="o", ms=size, mfc=colour, mec="none", zorder=3)
        ax.text(x + (-1 if side == "right" else 1) * (size / 2 + 3.0), base + stem, f"{name}\n{change}\nn = {count[name]}",
                ha=side, va="center", fontsize=5.5, linespacing=1.1)
    ax.text(10.0, height * 72 * 0.998, f"{L.ital('TERT')} promoter hotspots", ha="left", va="top", fontsize=5.8)
    L.save_panel(fig, "fig5_b_TERT_hotspots")
    pd.DataFrame([dict(hotspot=k, mutant_tumours=v) for k, v in count.items()]).to_csv(L.PANELS / "fig5_b_TERT_hotspots.tsv", sep="\t",
                                                                                      index=False)
    return count


# ------------------------------------------------------------------ f
def panel_f():
    """Other routes to telomere maintenance by TERT promoter status (numbers and tests of modules/tert_mechanisms)."""
    t = pd.read_csv(MECHANISMS, sep="\t")
    t = t[t["panel"] == "a"].copy()
    names = list(dict.fromkeys(t["measure"]))
    label = {"TERT rearrangement": f"{L.ital('TERT')}\nrearrangement", "TERT amplification": f"{L.ital('TERT')}\namplification",
             "TERT on ecDNA": f"{L.ital('TERT')} on\necDNA", "ATRX / DAXX alteration": f"{L.ital('ATRX')} / {L.ital('DAXX')}\nalteration",
             "Any mechanism": "Any\nmechanism"}
    if set(names) != set(label):
        L.stop(f"unexpected mechanisms in {MECHANISMS}: {names}")
    groups = ["TERT wild type", "TERT mutant"]
    fig = plt.figure(figsize=(3.10, 1.45))                                # room between the labels
    ax = fig.add_axes([0.109, 0.26, 0.876, 0.50])
    width, marks, top = 0.36, [], 0.0
    for i, name in enumerate(names):
        xs = [i - 0.20, i + 0.20]
        for x, g in zip(xs, groups):
            r = t[(t["measure"] == name) & (t["group"] == g)].iloc[0]
            ax.bar(x, r["percent"], width, color=STATUS_COLOUR[g], lw=0)
            ax.plot([x, x], [r["ci95_low"], r["ci95_high"]], color="black", lw=0.6)
            top = max(top, r["ci95_high"])
        q = float(t.loc[t["measure"] == name, "adjusted_p_holm"].iloc[0])
        if L.stars(q):
            marks.append((xs[0], xs[1], L.stars(q)))
    ax.axvline(len(names) - 1.5, color="#BBBBBB", lw=0.45, ls=(0, (2, 2)))            # single mechanisms | any
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels([label[n] for n in names], fontsize=5.0, linespacing=1.0)
    ax.tick_params(axis="x", length=0, pad=2.5)
    ax.set_xlim(-0.6, len(names) - 0.4)
    ax.set_ylim(0, max(5.0, float(np.ceil(top / 4) * 4)))
    ax.set_ylabel("Tumours (%)")
    L.brackets(ax, marks, y_top=3.0, step_pt=6.5, size=6)
    n = {g: int(t.loc[t["group"] == g, "n"].iloc[0]) for g in groups}
    handles = [Patch(facecolor=STATUS_COLOUR[g], label=f"{L.ital('TERT')} {'wild type' if g.endswith('type') else 'mutant'}") for g in groups]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.50, 1.0), frameon=False, fontsize=5.0, handlelength=0.9, handleheight=0.8,
              labelspacing=0.3, borderaxespad=0.1)
    fig.text(0.985, 0.998, NOTE_COHORT.replace(L._BREAK, L._BREAK.rstrip() + "\n"), ha="right", va="top", fontsize=5.0, style="italic",
             linespacing=1.05)
    L.save_panel(fig, "fig5_f_alt_mechanisms")
    t.to_csv(L.PANELS / "fig5_f_alt_mechanisms.tsv", sep="\t", index=False)
    print("alternative mechanisms: " + "; ".join(
        f"{name} WT {int(t[(t.measure == name) & (t.group == groups[0])].tumours.iloc[0])}/{n[groups[0]]}, "
        f"mutant {int(t[(t.measure == name) & (t.group == groups[1])].tumours.iloc[0])}/{n[groups[1]]}" for name in names))
    return t


def panel_g_tumours():
    """The tumours with at least one of the other routes to telomere maintenance: one column per tumour, with its TERT
    promoter status and cohort (rows of panel c of the Extended Data page of modules/tert_mechanisms, same order)."""
    t = pd.read_csv(MECHANISMS, sep="\t")
    t = t[t["panel"] == "c"].copy()
    rows = [("TERT rearrangement", f"{L.ital('TERT')} rearrangement", "#D1495B"),
            ("TERT amplification", f"{L.ital('TERT')} amplification", "#EDAE49"),
            ("TERT on ecDNA", f"{L.ital('TERT')} on ecDNA", "#E07BB0"),
            ("ATRX / DAXX alteration", f"{L.ital('ATRX')} / {L.ital('DAXX')} alteration", "#2E4057")]   # colours of the module
    names = [r[0] for r in rows]
    if not set(t["measure"]) <= set(names) or t.empty:
        L.stop(f"unexpected mechanisms in panel c of {MECHANISMS}: {sorted(set(t['measure']))}")
    parts = t["detail"].str.extract(r"^(?P<patient>\S+) \((?P<cohort>[^)]+)\)$")
    if parts.isna().any().any():
        L.stop(f"panel c of {MECHANISMS}: a row without 'patient (cohort)' in the detail column")
    t = pd.concat([t, parts], axis=1)
    per = t.groupby("patient").agg(status=("group", "first"), cohort=("cohort", "first"), found=("measure", set)).reset_index()
    if (t.groupby("patient")["group"].nunique() > 1).any() or not set(per["status"]) <= set(STATUS_COLOUR):
        L.stop("a tumour with two TERT statuses, or an unknown status, in the mechanism table")
    per["status_rank"] = per["status"].map(list(STATUS_COLOUR).index)
    per["first"] = per["found"].map(lambda found: min(names.index(m) for m in found))
    per["cohort_rank"] = per["cohort"].map(list(L.COHORT_COLOUR).index)
    per = per.sort_values(["status_rank", "first", "cohort_rank", "patient"]).reset_index(drop=True)
    width, height = 4.00, 1.45                                              # inches; as tall as panel f
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([1.02 / width, 0.24 / height, (width - 1.02 - 0.04) / width, 0.95 / height])
    for x, row in per.iterrows():
        for y, (name, key, colours) in zip((-1.95, -1.05), (("status", "status", STATUS_COLOUR), ("cohort", "cohort", L.COHORT_COLOUR))):
            ax.add_patch(plt.Rectangle((x - 0.44, y - 0.30), 0.88, 0.60, facecolor=colours[row[key]], edgecolor="none"))
        for y, (name, _, colour) in enumerate(rows):
            ax.add_patch(plt.Rectangle((x - 0.44, y - 0.42), 0.88, 0.84, facecolor=colour if name in row["found"] else "#F2F3F5",
                                       edgecolor="none"))
    for y, text in [(-1.95, f"{L.ital('TERT')} promoter"), (-1.05, "Cohort")] + [(y, label) for y, (_, label, _) in enumerate(rows)]:
        ax.text(-0.75, y, text, ha="right", va="center", fontsize=5.2)
    ax.set_xlim(-0.6, len(per) - 0.4)
    ax.set_ylim(len(rows) - 0.5, -2.4)
    ax.axis("off")
    ax.annotate("Tumours with at least one of these routes", xy=(0, 1), xycoords="axes fraction", xytext=(0, 3),
                textcoords="offset points", ha="left", va="bottom", fontsize=5.8, annotation_clip=False)
    handles = [Patch(facecolor=STATUS_COLOUR[g], label=f"{L.ital('TERT')} {'wild type' if g.endswith('type') else 'mutant'}")
               for g in STATUS_COLOUR]
    handles += [Patch(facecolor=L.COHORT_COLOUR[g], label=g) for g in L.COHORT_COLOUR if g in set(per["cohort"])]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(1.02 / width - 0.01, 0.0), ncol=len(handles), frameon=False,
               fontsize=5.0, handlelength=0.9, handleheight=0.8, handletextpad=0.4, columnspacing=1.0, borderaxespad=0.1)
    L.save_panel(fig, "fig5_g_mechanism_tumours")
    out = per.assign(mechanisms=per["found"].map(lambda found: "; ".join(m for m in names if m in found)))
    out[["patient", "cohort", "status", "mechanisms"]].to_csv(L.PANELS / "fig5_g_mechanism_tumours.tsv", sep="\t", index=False)
    print(f"tumours with at least one other route: {len(per)} ({per['status'].value_counts().to_dict()})")
    return per


# ------------------------------------------------------------------ the two Extended Data pages
def tert_module():
    return L.load_module("genome_architecture/tert_comparison", "make_figure3_TERT.py", "tert_comparison")


def forest_axis(ax, kind, labels, row_step=1.0, wide=False):
    """Common look of the two forest plots: continuous (difference in SD) or yes / no (odds ratio, log scale)."""
    for i in range(len(labels)):
        if i % 2 == 0:
            ax.axhspan(i * row_step - row_step / 2, i * row_step + row_step / 2, color="#F4F4F4", lw=0, zorder=0)
    if kind == "continuous":
        ax.set_xlim(-1.0, 1.0)
        ax.set_xticks([-1, -0.5, 0, 0.5, 1])
        ax.set_xticklabels(["\u22121", "\u22120.5", "0", "0.5", "1"])
        ax.axvline(0, color="#555555", lw=0.5, zorder=1)
    else:
        ax.set_xscale("log", base=2)
        ax.set_xlim((1 / 16, 16) if wide else (1 / 8, 8))
        ax.set_xticks([1 / 16, 1 / 4, 1, 4, 16] if wide else [1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8])
        ax.set_xticklabels(["1/16", "1/4", "1", "4", "16"] if wide else ["1/8", "1/4", "1/2", "1", "2", "4", "8"])
        ax.xaxis.set_minor_locator(L.mpl_ticker().NullLocator())
        ax.axvline(1, color="#555555", lw=0.5, zorder=1)
    ax.set_ylim(len(labels) * row_step - row_step / 2, -row_step / 2)
    ax.set_yticks([i * row_step for i in range(len(labels))])
    ax.set_yticklabels(labels, fontsize=5.0)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)


def interval(ax, kind, y, estimate, se, colour, filled, marker="s", size=2.7):
    """One estimate with its 95% interval; an arrowhead where the interval runs past the axis."""
    lo, hi = ax.get_xlim()
    low, high = estimate - 1.959964 * se, estimate + 1.959964 * se
    if kind == "binary":
        estimate, low, high = np.exp(estimate), np.exp(low), np.exp(high)
    ax.plot([max(low, lo), min(high, hi)], [y, y], color=colour, lw=0.7, zorder=2, solid_capstyle="butt")
    inner = (lambda v, f: v * f) if kind == "binary" else (lambda v, f: v + (f - 1) * (hi - lo) / 2)
    if high > hi:
        ax.plot([inner(hi, 1 / 1.04) if kind == "binary" else hi - 0.02 * (hi - lo)], [y], marker=">", ms=2.4, color=colour, ls="none", zorder=3)
    if low < lo:
        ax.plot([inner(lo, 1.04) if kind == "binary" else lo + 0.02 * (hi - lo)], [y], marker="<", ms=2.4, color=colour, ls="none", zorder=3)
    if lo <= estimate <= hi:
        ax.plot([estimate], [y], marker=marker, ms=size, mfc=colour if filled else "white", mec=colour, mew=0.7, ls="none", zorder=4)
    return min(high, hi)


def panel_g():
    """TW against the other two cohorts, without and with TERT promoter status in the model."""
    tm = tert_module()
    tests = pd.read_csv(TERT_OUT / "Figure3_TERT_tests.tsv", sep="\t")
    models = [("without TERT", "cohort effect, Figure 2 covariates, without TERT", False),
              ("with TERT", "cohort effect, Figure 2 covariates, with TERT", True)]
    rows = []
    for kind, measures in (("continuous", tm.FOREST_CONTINUOUS), ("binary", tm.FOREST_BINARY)):
        for name, label in measures:
            for short, model, _ in models:
                r = tests[(tests["measure"] == name) & (tests["model"] == model)]
                if len(r) != 1:
                    L.stop(f"cohort effect and TERT: {len(r)} rows for {name!r}, {model!r} in Figure3_TERT_tests.tsv")
                r = r.iloc[0]
                standardised = kind == "continuous"
                rows.append(dict(kind=kind, measure=name, label=label, model=short, n=int(r["n"]),
                                 estimate=r["standardised_estimate"] if standardised else r["estimate"],
                                 se=r["standardised_se"] if standardised else r["se"],
                                 estimate_is="difference TW - other cohorts, in SD of the measure" if standardised else "log odds ratio TW / other cohorts",
                                 estimate_original_scale=r["estimate"], se_original_scale=r["se"], original_scale=r["scale"], P=r["p"]))
    t = pd.DataFrame(rows)
    for short, _, _ in models:
        t.loc[t["model"] == short, "q_BH"] = L.bh(t.loc[t["model"] == short, "P"].to_numpy())
    wide = t.pivot(index="measure", columns="model", values="estimate")
    t["percent_of_TW_effect_removed_by_TERT"] = t["measure"].map(100 * (1 - wide["with TERT"] / wide["without TERT"]))
    t["ci95_low"], t["ci95_high"] = t["estimate"] - 1.959964 * t["se"], t["estimate"] + 1.959964 * t["se"]
    t.to_csv(L.PANELS / "fig5_ED_cohort_effect_TERT.tsv", sep="\t", index=False)

    colour = L.COHORT_COLOUR["TW"]
    fig = plt.figure(figsize=(4.10, 2.15))
    spec = [("continuous", 0.215, 0.275, "Counts and continuous measures", "Adjusted difference,\nTW \u2212 other cohorts (SD)"),
            ("binary", 0.672, 0.255, "Yes / no measures", "Adjusted odds ratio,\nTW / other cohorts")]
    for kind, left, width, title, xlabel in spec:
        sub = t[t["kind"] == kind]
        labels = list(dict.fromkeys(sub["label"]))
        ax = fig.add_axes([left, 0.20, width, 0.60])
        forest_axis(ax, kind, labels, wide=True)          # BFB: odds ratio 0.13
        for i, lab in enumerate(labels):
            for column, ((short, _, filled), dy) in enumerate(zip(models, (-0.19, 0.19))):
                r = sub[(sub["label"] == lab) & (sub["model"] == short)].iloc[0]
                if not np.isfinite(r["estimate"]):
                    continue
                interval(ax, kind, i + dy, r["estimate"], r["se"], colour, filled)
                if L.stars(r["q_BH"]):                    # one star column per model, on the line of the measure
                    ax.annotate(L.stars(r["q_BH"]), xy=(1, i + 0.22), xycoords=ax.get_yaxis_transform(), xytext=(3.0 + 8.0 * column, 0),
                                textcoords="offset points", ha="left", va="center", fontsize=5.2, color=colour, annotation_clip=False)
        for column, (_, _, filled) in enumerate(models):  # which star column is which model
            ax.plot([1], [-0.5], marker="s", ms=2.7, mfc=colour if filled else "white", mec=colour, mew=0.7, ls="none", clip_on=False,
                    transform=ax.get_yaxis_transform() + L.offset_points(fig, 3.0 + 8.0 * column + 4.0, 3.4), zorder=4)
        ax.set_title(title, fontsize=5.6, pad=3)
        ax.set_xlabel(xlabel, linespacing=1.05)
    handles = [Line2D([0], [0], color=colour, lw=0.7, marker="s", ms=2.7, mfc="white", mec=colour, mew=0.7, label="Covariates"),
               Line2D([0], [0], color=colour, lw=0.7, marker="s", ms=2.7, mfc=colour, mec=colour, mew=0.7, label=f"+ {L.ital('TERT')} promoter status")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.005, 0.945), ncol=2, frameon=False, fontsize=5.0, handlelength=1.6,
               handletextpad=0.4, columnspacing=1.2, borderaxespad=0)
    fig.text(0.995, 0.998, L.ADJ_NOTE, ha="right", va="top", fontsize=5.0, style="italic")
    L.save_panel(fig, "fig5_ED_cohort_effect_TERT")
    return t


def tp53_classes():
    """TP53 class of every tumour from Supplementary Table 6A (the rule of TERT_driver_independence)."""
    calls = pd.read_csv(DRIVER_CALLS, sep="\t", dtype=str, keep_default_na=False)
    calls = calls[calls["gene"] == "TP53"]
    if calls["study_id"].duplicated().any() or not set(calls["one_hit"]) | set(calls["functional"]) <= {"yes", "no"}:
        L.stop(f"TP53 rows of {DRIVER_CALLS}: a tumour twice, or a call that is not yes / no")
    calls = calls.set_index("study_id")
    hit, functional = calls["one_hit"] == "yes", calls["functional"] == "yes"
    if (functional & ~hit).any():
        L.stop("a functional TP53 call without a one-hit call")
    return pd.Series(np.where(functional, "Biallelic", np.where(hit, "Monoallelic", "None")), index=calls.index)


def extended_tp53():
    """Extended Data: TERT mutant against wild type inside each cohort, without and with TP53 class in the model."""
    tm = tert_module()
    per = pd.read_csv(TERT_OUT / "Figure3_TERT_per_tumour.tsv", sep="\t", dtype={"patient": str}).set_index("patient")
    tests = pd.read_csv(TERT_OUT / "Figure3_TERT_tests.tsv", sep="\t")
    cov = pd.read_csv(L.INPUTS / "derived" / "covariates.tsv", sep="\t", dtype={"patient": str}).set_index("patient")
    count = lambda v: np.log10(v + 1)                                      # noqa: E731   (the scales of the TERT comparison module)
    any_ = lambda v: (v >= 1).astype(float).where(v.notna())               # noqa: E731
    values = {
        "Tumour mutation burden (log10 per Mb)": np.log10(per["TMB"]), "FGA (% of autosomes)": 100 * per["FGA"],
        "LOH burden (% of autosomes)": 100 * per["LOH_burden"], "Ploidy": per["ploidy"],
        "Aneuploidy score (arms gained or lost)": per["aneuploidy_score"], "SVs per tumour": count(per["SV_total"]),
        "Kataegis events per tumour": count(per["kataegis_events"]), "Omikli SBSs per tumour": count(per["omikli_SBS"]),
        "WGD (one or two doublings)": any_(per["WGD"]),
        "Chromothripsis (ShatterSeek, high confidence): tumours with >= 1 chromosome": any_(per["chromothripsis_high_confidence_chromosomes"]),
        "ecDNA: tumours with >= 1": any_(per["amplicons_ecDNA"]), "BFB: tumours with >= 1": any_(per["amplicons_BFB"]),
        "Complex non-cyclic: tumours with >= 1": any_(per["amplicons_Complex_non-cyclic"]),
        "Linear: tumours with >= 1": any_(per["amplicons_Linear"]), "Tumours with kataegis": any_(per["kataegis_events"]),
    }
    table = per[["cohort", "group"]].join(cov[tm.COVARIATE_COLUMNS])
    table = table[table["group"].isin(tm.GROUPS)]
    tp53 = tp53_classes()
    if not set(table.index) <= set(tp53.index):
        L.stop("a tumour of the TERT comparison has no TP53 call in Supplementary Table 6A")
    table["TP53"] = tp53.reindex(table.index)
    print("TP53 class by cohort (tumours with a callable TERT status):")
    print(pd.crosstab(table["cohort"], table["TP53"]).reindex(index=L.COHORTS, columns=TP53_CLASSES).to_string())
    tert = lambda f: [("TERT", f["group"] == tm.TESTED_GROUP)]                                             # noqa: E731
    cohort_terms = lambda f: [(f"cohort={c}", f["cohort"] == c) for c in tm.COHORTS[1:]]                   # noqa: E731
    tp53_terms = lambda f: [(f"TP53={c}", f["TP53"] == c) for c in TP53_CLASSES[1:]]                       # noqa: E731
    scopes = [(c, f"within {c}: Figure 2 covariates", lambda f, c=c: f[f["cohort"] == c], lambda f: []) for c in tm.COHORTS]
    scopes.append(("All cohorts", tm.MAIN_MODEL, lambda f: f, cohort_terms))
    rows, worst = [], 0.0
    for kind, measures in (("continuous", tm.FOREST_CONTINUOUS), ("binary", tm.FOREST_BINARY)):
        for name, label in measures:
            y = values[name]
            y = y[np.isfinite(y) & y.index.isin(table.index)]
            frame = table.loc[y.index].copy()
            frame["y"] = y.to_numpy(float)
            complete = frame.dropna(subset=tm.COVARIATE_COLUMNS)
            sd = float(complete["y"].std()) if kind == "continuous" else np.nan          # as in the module: SD over all cohorts
            for scope, reference, pick, extra in scopes:
                sub = pick(complete)
                for model, optional in (("covariates", extra(sub)), ("covariates + TP53", extra(sub) + tp53_terms(sub))):
                    fit = tm.fit_first_term(sub, kind, tert(sub), optional)
                    if model == "covariates":                                            # must be the row of the module
                        ref = tests[(tests["measure"] == name) & (tests["model"] == reference)].iloc[0]
                        if np.isfinite(ref["estimate"]) or np.isfinite(fit["estimate"]):
                            worst = max(worst, abs(fit["estimate"] - ref["estimate"]), abs(fit["p"] - ref["p"]))
                    scale = sd if kind == "continuous" else 1.0
                    rows.append(dict(kind=kind, measure=name, label=label, scope=scope, model=model, n=fit["n"],
                                     TP53_classes_in_scope=", ".join(f"{c} {int((sub['TP53'] == c).sum())}" for c in TP53_CLASSES),
                                     estimate=fit["estimate"] / scale, se=fit["se"] / scale,
                                     estimate_is="difference mutant - wild type, in SD of the measure" if kind == "continuous" else "log odds ratio mutant / wild type",
                                     estimate_original_scale=fit["estimate"], se_original_scale=fit["se"], P=fit["p"], note=fit["note"]))
    if not worst < 1e-8:
        L.stop(f"the models without TP53 do not reproduce Figure3_TERT_tests.tsv (largest difference {worst:.3g})")
    print(f"models without TP53 equal to Figure3_TERT_tests.tsv: yes (largest difference {worst:.1e})")
    t = pd.DataFrame(rows)
    for (scope, model), block in t.groupby(["scope", "model"]):
        t.loc[block.index, "q_BH"] = L.bh(block["P"].to_numpy())             # over the 15 measures of one scope and model
    t["ci95_low"], t["ci95_high"] = t["estimate"] - 1.959964 * t["se"], t["estimate"] + 1.959964 * t["se"]
    t.to_csv(L.PANELS / "fig5_ED_TERT_TP53_adjusted.tsv", sep="\t", index=False)

    colours = {**L.COHORT_COLOUR, "All cohorts": "black"}
    order = [s for s, *_ in scopes]
    offsets = {(scope, model): -0.39 + 0.111 * (2 * a + b) for a, scope in enumerate(order) for b, model in enumerate(("covariates", "covariates + TP53"))}
    fig = plt.figure(figsize=(7.2, 4.55))
    spec = [("continuous", 0.165, 0.30, "Counts and continuous measures", f"Adjusted difference, {L.ital('TERT')} mutant \u2212 wild type (SD)", "a"),
            ("binary", 0.585, 0.30, "Yes / no measures", f"Adjusted odds ratio, {L.ital('TERT')} mutant / wild type", "b")]
    for kind, left, width, title, xlabel, letter in spec:
        sub = t[t["kind"] == kind]
        labels = list(dict.fromkeys(sub["label"]))
        ax = fig.add_axes([left, 0.085, width, 0.80])
        forest_axis(ax, kind, labels)
        for i, lab in enumerate(labels):
            for r in sub[sub["label"] == lab].itertuples():
                if not np.isfinite(r.estimate):
                    continue
                y = i + offsets[(r.scope, r.model)]
                end = interval(ax, kind, y, r.estimate, r.se, colours[r.scope], r.model.endswith("TP53"),
                               marker="D" if r.scope == "All cohorts" else "o", size=2.3)
                if L.stars(r.q_BH):
                    ax.annotate(L.stars(r.q_BH), xy=(end, y + 0.03), xytext=(2.5, 0), textcoords="offset points", ha="left", va="center",
                                fontsize=5.0, color=colours[r.scope], annotation_clip=False)
        ax.set_title(title, fontsize=5.8, pad=3)
        ax.set_xlabel(xlabel)
        if os.environ.get("OSCC_NO_PANEL_LETTERS") != "1":
            ax.annotate(letter, xy=(0, 1), xycoords="axes fraction", xytext=(-78 if kind == "continuous" else -62, 3), textcoords="offset points",
                        fontsize=L.LETTER_PT, fontweight="bold", ha="left", va="bottom", annotation_clip=False)
    handles = [Line2D([0], [0], color=colours[s], lw=0.7, marker="D" if s == "All cohorts" else "o", ms=2.3, mfc=colours[s], mec=colours[s], label=s)
               for s in order]
    handles += [Line2D([0], [0], color="#555555", lw=0.7, marker="o", ms=2.3, mfc="white", mec="#555555", mew=0.7, label="Covariates"),
                Line2D([0], [0], color="#555555", lw=0.7, marker="o", ms=2.3, mfc="#555555", mec="#555555", mew=0.7,
                       label=f"+ {L.ital('TP53')} class")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.905, 0.885), frameon=False, fontsize=5.2, handlelength=1.6, labelspacing=0.5,
               borderaxespad=0)
    fig.text(0.905, 0.60, "* q < 0.05\n** q < 0.01\n*** q < 0.001", fontsize=5.0, ha="left", va="top", linespacing=1.3)
    fig.text(0.055, 0.995, f"{L.ital('TERT')} promoter mutant against wild type inside each cohort, without and with {L.ital('TP53')} class in the model",
             fontsize=6.2, ha="left", va="top")
    fig.text(0.995, 0.955, L.ADJ_NOTE + "; all cohorts: also for cohort. " + f"{L.ital('TP53')} class: none, monoallelic, biallelic",
             fontsize=5.0, style="italic", ha="right", va="top")
    L.save_panel(fig, "fig5_ED_TERT_TP53_adjusted")
    return t


def main():
    L.PANELS.mkdir(parents=True, exist_ok=True)
    d = calls()
    table, tests = panel_a(d)
    print("hotspots:", panel_b(d))
    t = f4.tw_table()
    c = f4.dose_panel(t, "fig5_c_TERT_dose", [("hit_TERT", L.ital("TERT") + " promoter mutation")], forest_in=0.72)
    print(table.to_string(index=False))
    print(tests.assign(OR=tests.odds_ratio_2_over_1.round(2), P_holm=tests.P_holm.map("{:.2g}".format))[["group_1", "group_2", "n", "OR", "P_holm"]]
          .to_string(index=False))
    print(c.assign(OR=c.effect.round(2), P=c.p.map("{:.2g}".format))[["label", "model", "n", "events", "OR", "P"]].to_string(index=False))
    panel_f()
    panel_g_tumours()
    g = panel_g()
    print(g.assign(estimate=g.estimate.round(3), P=g.P.map("{:.2g}".format), q=g.q_BH.map("{:.2g}".format),
                   removed=g.percent_of_TW_effect_removed_by_TERT.round(0))[["label", "model", "n", "estimate", "P", "q", "removed"]].to_string(index=False))
    if DRIVER_CALLS.exists():      # Extended Data page; its table of driver calls is written with the supplementary tables
        e = extended_tp53()
        both = e.pivot_table(index=["label", "scope"], columns="model", values=["estimate", "q_BH"], sort=False)
        print(both.round(3).to_string())


if __name__ == "__main__":
    main()
