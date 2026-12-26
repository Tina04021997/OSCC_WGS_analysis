#!/usr/bin/env python3
"""New panels of Figure 3 (betel-associated mutagenesis without a distinct signature): b, d, e, g.

    python panels/fig3_panels.py

b  adjusted comparison of signature activity between cohorts: fold difference in the mutations
   assigned to each SBS, DBS and ID signature (MSA for SBS), TW against TCGA and TW against
   Mutographs. Linear model on log10(mutations + 1) inside the pair of cohorts, HC3 standard
   errors (the model of Figure 1); a signature is tested in a pair when at least five tumours
   of each cohort carry it; q = Benjamini-Hochberg over all signatures and both pairs.
d  de novo extraction restricted to the TW chewers: cosine similarity between each extracted
   signature and its reconstruction from COSMIC signatures (table of the extraction QC module).
e  ID1 and ID8 by chewing status (four groups) and by cumulative betel dose in TW (never-chewers
   and tertiles of quid-years).
   ID1: indels assigned; pair models as in Figure 1d, Holm over the six pairs; trend = fold change
   per unit of log2(1 + quid-years) from the dose-response module.
   ID8: most tumours have none, so the panel shows the tumours with ID8 (%, Wilson 95% interval).
   Pairs: one Firth logistic regression of presence over the four groups with the covariates of the
   other pair models; each pair is the contrast of its two groups in that model (penalised likelihood
   ratio test), Holm over the six pairs. A model inside each pair is not used here: with 4 to 9
   tumours with ID8 in a TW group and eight covariates it is not stable (TW chewers against TCGA,
   4 of 93 against 7 of 100: odds ratio 1.6 unadjusted, 10.1 in the pair model, 2.3 in the model over
   the four groups). Trend: Firth logistic regression of presence on log2(1 + quid-years) with the
   tobacco and alcohol doses and the covariates of the dose models.
g  clustered mutagenesis and the exposures in TW: fold change in kataegis and omikli events for
   chewers against never-chewers (exposure module) and per unit of log2(1 + dose) of betel
   quid, tobacco and alcohol in one model (models of the dose-response module).
Covariates: age, sex, tumour purity, primary site, stage, and smoking and alcohol (ever / never
in b, e left and g top; as doses in the dose models); with tumour coverage in the sensitivity
run (OSCC_COVERAGE=1).
Writes panels/out/fig3_*.pdf and panels/out/fig3_*.tsv.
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
from matplotlib.lines import Line2D                                    # noqa: E402

f1 = L.load_module("../panels", "fig1_panels.py", "fig1_panels")       # pair_model, design (the Figure 1 models)
c = f1.c                                                               # signature module: shared code
dose = L.load_module("dose_response", "make_figure6.py", "dose")
SIG_OUT = L.MODULES / "signatures" / "out"
MIN_POSITIVE = 5
CLASSES = ["SBS", "DBS", "ID"]
ID_SHOWN = ["ID1", "ID8"]
ID_PRESENCE = {"ID8"}                 # shown as tumours with the signature (most tumours have none)


def cohort_table():
    """Covariates of the signature module (335 + 4: the four hypermutated tumours are left out) with the group."""
    cov = c.load_cohorts()
    groups = L.tumour_table()["group"]
    cov["group"] = groups.reindex(cov.index)
    if cov["group"].isna().any():
        L.stop("a tumour of the signature module has no group")
    return cov


def activities(cov):
    """Tumours x signatures: mutations assigned (SBS by MSA; DBS and ID: the COSMIC-decomposed activities of SigProfilerExtractor)."""
    a = pd.read_csv(SIG_OUT / "Figure4_MSA_patient_level_activities.csv")
    a = a[a["class"].isin(CLASSES)]
    wide = a.pivot(index="patient", columns="signature", values="activity")
    if set(wide.index) != set(cov.index):
        L.stop("signature activities and the covariate table list different tumours")
    cls = a.drop_duplicates("signature").set_index("signature")["class"]
    order = sorted(wide.columns, key=lambda s: (CLASSES.index(cls[s]), c.sig_key(s)))
    return wide.reindex(cov.index)[order].fillna(0.0), cls


# ------------------------------------------------------------------ b
def panel_b(cov, act, cls):
    rows = []
    for sig in act.columns:
        y = np.log10(act[sig] + 1.0)
        for comp in ("TCGA", "Mutographs"):
            n_tw = int((act.loc[cov.cohort == "TW", sig] > 0).sum())
            n_comp = int((act.loc[cov.cohort == comp, sig] > 0).sum())
            row = dict(signature=sig, signature_class=cls[sig], comparator=comp, positive_TW=n_tw, positive_comparator=n_comp)
            if min(n_tw, n_comp) >= MIN_POSITIVE:
                r = f1.pair_model(y, cov, "cohort", comp, "TW", L.COVS)              # effect = TW minus comparator
                row.update(n_TW=r["n_2"], n_comparator=r["n_1"], fold_TW_over_comparator=r["fold_2_over_1"], ci_low=r["CI95_low"],
                           ci_high=r["CI95_high"], P=r["P"], covariates_in_model=r["covariates_in_model"])
            rows.append(row)
    t = pd.DataFrame(rows)
    t["q"] = np.nan
    tested = t["P"].notna()
    t.loc[tested, "q"] = L.bh(t.loc[tested, "P"].to_numpy())
    t.to_csv(L.PANELS / "fig3_b_signature_cohort_comparison.tsv", sep="\t", index=False)

    shown = [s for s in act.columns if t.loc[t.signature == s, "P"].notna().any()]
    lo, hi = 1 / 64, 64
    fig = plt.figure(figsize=(2.17, 3.34))                             # x axis on the line of panel c
    ax = fig.add_axes([0.189, 0.155, 0.700, 0.7727])                 # room at the right for the two star columns
    for i, sig in enumerate(shown):
        if i % 2 == 0:
            ax.axhspan(i - 0.5, i + 0.5, color="#F4F4F4", lw=0, zorder=0)
        for column, (comp, dy) in enumerate((("TCGA", -0.19), ("Mutographs", 0.19))):
            r = t[(t.signature == sig) & (t.comparator == comp)].iloc[0]
            if not np.isfinite(r.P):
                continue
            colour = L.COHORT_COLOUR[comp]
            est, low, high = (float(np.clip(v, lo, hi)) for v in (r.fold_TW_over_comparator, r.ci_low, r.ci_high))
            ax.plot([low, high], [i + dy] * 2, color=colour, lw=0.7, zorder=2, solid_capstyle="butt")
            ax.plot([est], [i + dy], marker="s", ms=2.5, color=colour, ls="none", zorder=3)
            if r.ci_high > hi:                                           # interval runs past the axis: arrow at the end
                ax.plot([hi], [i + dy], marker=">", ms=2.4, color=colour, ls="none", clip_on=False, zorder=3)
            if r.ci_low < lo:
                ax.plot([lo], [i + dy], marker="<", ms=2.4, color=colour, ls="none", clip_on=False, zorder=3)
            if L.stars(r.q):
                # one star column; the stars of a comparison are on the line of its interval (TCGA above, Mutographs
                # under it). 0.22 of a row brings the centre of the asterisks, which sit high in their line, onto it.
                ax.annotate(L.stars(r.q), xy=(1, i + 1.3 * dy + 0.22), xycoords=ax.get_yaxis_transform(), xytext=(3.5, 0),
                            textcoords="offset points", ha="left", va="center", fontsize=5.2, color=colour, annotation_clip=False)
    for k in range(1, len(shown)):                                       # line between the classes
        if cls[shown[k]] != cls[shown[k - 1]]:
            ax.axhline(k - 0.5, color="#999999", lw=0.4, ls=(0, (3, 2)))
    ax.axvline(1, color="#555555", lw=0.5, zorder=1)
    ax.set_xscale("log", base=2)
    ax.set_xlim(lo, hi)
    ax.set_xticks([1 / 16, 1 / 4, 1, 4, 16])
    ax.set_xticklabels(["1/16", "1/4", "1", "4", "16"])
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_ylim(len(shown) - 0.4, -0.6)
    ax.set_yticks(range(len(shown)))
    ax.set_yticklabels(shown, fontsize=5.0)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Fold difference in signature burden")
    handles = [Line2D([], [], marker="s", ms=2.5, color=L.COHORT_COLOUR[g], lw=0.7, label=f"TW against {g}") for g in ("TCGA", "Mutographs")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.548, 0.030), ncol=2, frameon=False, fontsize=5.0, handletextpad=0.3,
               columnspacing=0.9, borderaxespad=0)
    fig.text(0.985, 0.998, L.ADJ_NOTE_2, ha="right", va="top", fontsize=5.0, style="italic",
             linespacing=1.05)
    L.save_panel(fig, "fig3_b_signature_cohort_comparison")
    return t


# ------------------------------------------------------------------ d
def panel_d():
    """De novo signatures of the TW chewers against the COSMIC signatures they are rebuilt from: one row per de novo
    signature, one column per COSMIC signature, circle area = share of the de novo signature given to that COSMIC
    signature (every component is drawn, none is left out); right, cosine similarity of the reconstruction."""
    t = pd.read_csv(SIG_OUT / "ED7_g_chewer_only_extraction.csv")
    n_chewers = sum(1 for x in c.INPUT["chewer_list"].read_text().split() if x.strip())

    def parts(match):                                   # "SBS1 34% + SBS5 65%" -> {"SBS1": 34.0, "SBS5": 65.0}
        out = {}
        for piece in str(match).split("+"):
            name, share = piece.strip().rsplit(" ", 1)
            out[name] = float(share.rstrip("%"))
        return out

    def rank(name):                                     # SBS2 before SBS13, SBS22a after SBS18
        digits = "".join(ch for ch in name if ch.isdigit())
        return int(digits), name
    shares = {r.chewer_de_novo: parts(r.COSMIC_match) for r in t.itertuples()}
    classes = list(dict.fromkeys(t["class"]))
    columns = {k: sorted({s for n in t.loc[t["class"] == k, "chewer_de_novo"] for s in shares[n]}, key=rank) for k in classes}
    colours = {"SBS": "#4C72B0", "DBS": "#8C6BB1", "ID": "#DD8452"}

    width, height = 1.65, 3.1
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width * 72)
    ax.set_ylim(0, height * 72)                         # points from the bottom left corner of the panel
    ax.axis("off")
    left, right = 26.0, width * 72 - 1.5               # matrix from `left`; cosine values end at `right`
    step = (right - 14.0 - left) / max(len(v) for v in columns.values())
    row_h, band, gap, biggest = 9.0, 20.0, 5.0, 6.2     # row pitch, room of the column names, between classes, circle of 100%
    base = 0.10 * height * 72                           # bottom line: at the height of the x axes of panels e and g
    y = base + len(t) * row_h + len(classes) * band + (len(classes) - 1) * gap
    ax.text(14.0, height * 72 * 0.998, f"De novo signatures, {n_chewers} TW chewers", ha="left", va="top", fontsize=5.8)   # clear of the letter
    k = 0
    for cls in classes:
        names = columns[cls]
        xs = [left + (j + 0.5) * step for j in range(len(names))]
        for x, name in zip(xs, names):
            ax.text(x, y - band + 1.5, name, rotation=90, ha="center", va="bottom", fontsize=5.0)
        ax.text(right - 5.0, y - band + 1.5, "Cosine", rotation=90, ha="center", va="bottom", fontsize=5.0, color="#555555")
        y -= band
        for name in t.loc[t["class"] == cls, "chewer_de_novo"]:
            if k % 2 == 0:
                ax.add_patch(plt.Rectangle((0.5, y - row_h), right - 0.5, row_h, facecolor="#F4F4F4", lw=0, zorder=0))
            mid = y - row_h / 2
            ax.text(left - 2.5, mid, name, ha="right", va="center", fontsize=5.0)
            ax.scatter(xs, [mid] * len(xs), s=0.5, color="#C4C4C4", linewidths=0, zorder=1)
            for x, col in zip(xs, names):
                if col in shares[name]:
                    ax.scatter([x], [mid], s=(biggest * np.sqrt(shares[name][col] / 100.0)) ** 2, color=colours[cls], linewidths=0, zorder=3)
            cosine = float(t.loc[t["chewer_de_novo"] == name, "cosine_to_COSMIC_reconstruction"].iloc[0])
            ax.text(right, mid, f"{cosine:.2f}", ha="right", va="center", fontsize=5.0, color="#222222")
            y -= row_h
            k += 1
        y -= gap
    ax.plot([left - 1.0, right], [base, base], color="black", lw=0.5, solid_capstyle="butt")
    x = left + 3.0                                      # size key and what the circles and numbers are
    for share in (25, 50, 100):
        ax.scatter([x], [base - 6.5], s=(biggest * np.sqrt(share / 100.0)) ** 2, color="#777777", linewidths=0)
        ax.text(x + 4.5, base - 6.5, f"{share}%", ha="left", va="center", fontsize=5.0)
        x += 23.0
    # (what the circles and the numbers are is said in the legend only)
    L.save_panel(fig, "fig3_d_denovo_chewers")
    long = pd.DataFrame([dict(chewer_de_novo=n, COSMIC_signature=s, share_percent=v) for n, d in shares.items() for s, v in d.items()])
    t.to_csv(L.PANELS / "fig3_d_denovo_chewers.tsv", sep="\t", index=False)
    long.to_csv(L.PANELS / "fig3_d_denovo_chewers_shares.tsv", sep="\t", index=False)
    return t


# ------------------------------------------------------------------ e
def wilson(k, n):
    """Wilson 95% interval of k / n, in per cent."""
    if n == 0:
        return np.nan, np.nan
    z, p = 1.96, k / n
    centre, half = (p + z * z / (2 * n)) / (1 + z * z / n), z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return 100 * (centre - half), 100 * (centre + half)


# panel e, inches: the plot of the four groups is wide enough for their names written horizontally (as in Figures 1,
# 2 and 5); the plot of the dose groups is narrower
E_W, E_H = 2.04, 3.1
E_STATUS = (0.41 / E_W, 0.87 / E_W)                # left edge and width of the plot of the four groups (figure fraction)
E_DOSE = ((0.41 + 0.87 + 0.06) / E_W, 0.68 / E_W)  # the same for the plot of the dose groups
E_FIRST_BOTTOM, E_STEP = 0.545, 0.475              # bottom of the first row of plots and distance to the next row


def presence_axes(fig, k, sig, cov, act, tw, rows):
    """One signature as tumours with the signature (%): the four groups (left) and the dose groups of TW (right)."""
    present = (act[sig] > 0).astype(float)
    block = []
    table = cov.copy()
    table["present"] = present.reindex(table.index)
    for g in L.GROUPS:
        table["is_" + g] = (table.group == g).astype(float)
    count = {g: (int((table.group == g).sum()), int(table.loc[table.group == g, "present"].sum())) for g in L.GROUPS}
    for a, b in combinations(L.GROUPS, 2):
        # one model over the four groups: a is the reference, the coefficient of b is the contrast b against a
        others = ["is_" + g for g in L.GROUPS if g not in (a, b)]
        f = dose.fit_binary(table, "present", "is_" + b, others + L.COVS)
        block.append(dict(signature=sig, test="groups: tumours with the signature (one Firth logistic model over the four groups)",
                          group_1=a, group_2=b, n=f["n"],
                          n_1=count[a][0], with_signature_1=count[a][1], n_2=count[b][0], with_signature_2=count[b][1],
                          odds_ratio_2_over_1=np.exp(f["beta"]), ci_low=np.exp(f["beta"] - 1.959964 * f["se"]),
                          ci_high=np.exp(f["beta"] + 1.959964 * f["se"]), P=f["p"], note=f["note"]))
    for row, adjusted in zip(block, L.holm([r["P"] for r in block])):
        row["P_holm"] = adjusted
    rows += block
    bottom = E_FIRST_BOTTOM - k * E_STEP
    ax = fig.add_axes([E_STATUS[0], bottom, E_STATUS[1], 0.250])
    top = 0.0
    for i, g in enumerate(L.GROUPS):
        members = cov.index[cov.group == g]
        events, size = int(present.reindex(members).sum()), len(members)
        lo, hi = wilson(events, size)
        ax.bar(i, 100 * events / size, 0.66, color=L.GROUP_COLOUR[g], lw=0)
        ax.plot([i, i], [lo, hi], color="#333333", lw=0.6)
        top = max(top, hi)
    pos = {g: i for i, g in enumerate(L.GROUPS)}
    ax.set_xticks(range(4))
    ax.set_xticklabels([L.GROUP_SHORT[g] for g in L.GROUPS], fontsize=5.0)
    for tick, g in zip(ax.get_xticklabels(), L.GROUPS):
        tick.set_color(L.GROUP_COLOUR[g])
    ax.set_xlim(-0.55, 3.55)
    ax.set_ylabel(f"Tumours with {sig} (%)")
    # right: dose groups inside TW
    ax2 = fig.add_axes([E_DOSE[0], bottom, E_DOSE[1], 0.250])
    t = tw.copy()
    t["present"] = present.reindex(t.index)
    if t["present"].isna().any():
        L.stop(f"{sig}: a TW tumour of the dose table has no activity (hypermutated tumours are not in TW)")
    for i, g in enumerate(L.DOSE_GROUPS):
        sub = t[t.group == g]
        events, size = int(sub["present"].sum()), len(sub)
        lo, hi = wilson(events, size)
        ax2.bar(i, 100 * events / size, 0.66, color=L.DOSE_COLOUR[g], lw=0)
        ax2.plot([i, i], [lo, hi], color="#333333", lw=0.6)
        top = max(top, hi)
        rows.append(dict(signature=sig, test="dose groups: tumours with the signature", group_1=g, n=size, with_signature_1=events))
    for axis in (ax, ax2):
        axis.set_ylim(0, top * 1.06)
    ax2.set_yticklabels([])
    ax2.set_xticks(range(4))
    ax2.set_xticklabels(L.DOSE_GROUPS, fontsize=5.0)
    ax2.set_xlim(-0.5, 3.5)
    marks = [(pos[r["group_1"]], pos[r["group_2"]], L.stars(r["P_holm"])) for r in block if L.stars(r["P_holm"])]
    L.brackets(ax, marks, y_top=3.0, step_pt=6.5, size=6)
    m = dose.exposure_models(t, [("present", sig, "binary")])
    r = m[m.exposure == "Betel quid"].iloc[0]
    rows.append(dict(signature=sig, test="betel dose trend: tumours with the signature (Firth logistic)", n=r.n,
                     odds_ratio_per_unit_log2_dose=r.effect, ci_low=r.ci_low, ci_high=r.ci_high, P=r.p, note=r.note))
    if r.p < 0.05:                                        # written only when significant
        ax2.text(0.5, 0.97, "$P_{trend}$ " + ("< 0.001" if r.p < 0.001 else "< 0.01" if r.p < 0.01 else "< 0.05"),
                 transform=ax2.transAxes, ha="center", va="top", fontsize=5.0)


def panel_e(cov, act):
    tw = dose.load_table()
    trend = pd.read_csv(L.MODULES / "dose_response" / "out" / "Figure6_MSA_panel_e_signature_effects.csv")
    rows = []
    fig = plt.figure(figsize=(E_W, E_H))
    for k, sig in enumerate(ID_SHOWN):
        if sig in ID_PRESENCE:
            presence_axes(fig, k, sig, cov, act, tw, rows)
            continue
        y = np.log10(act[sig] + 1.0)
        block = [dict(signature=sig, test="groups", **f1.pair_model(y, cov, "group", a, b, L.COVS)) for a, b in combinations(L.GROUPS, 2)]
        for row, adjusted in zip(block, L.holm([r["P"] for r in block])):
            row["P_holm"] = adjusted
        rows += block
        bottom = E_FIRST_BOTTOM - k * E_STEP
        # left: the four groups
        ax = fig.add_axes([E_STATUS[0], bottom, E_STATUS[1], 0.335])
        groups = [act.loc[cov.group == g, sig].to_numpy(float) + 1.0 for g in L.GROUPS]
        L.filled_boxes(ax, groups, [L.GROUP_COLOUR[g] for g in L.GROUPS], seed=k + 1)
        ax.set_yscale("log")
        L.plain_log_axis(ax.yaxis)
        pos = {g: i for i, g in enumerate(L.GROUPS)}
        marks = [(pos[r["group_1"]], pos[r["group_2"]], L.stars(r["P_holm"])) for r in block if L.stars(r["P_holm"])]
        low, high = min(g.min() for g in groups), max(g.max() for g in groups)
        ax.set_ylim(low / 1.4, high * (2.0 ** (len(marks) + 0.4)))
        level = high * 1.4
        for x1, x2, mark in sorted(marks, key=lambda q: (q[1] - q[0], q[0])):
            ax.plot([x1, x1, x2, x2], [level, level * 1.15, level * 1.15, level], color="black", lw=0.5)
            ax.text((x1 + x2) / 2, level * 1.08, mark, ha="center", va="bottom", fontsize=6)
            level *= 2.0
        ax.set_xticks(range(4))
        ax.set_xticklabels([L.GROUP_SHORT[g] for g in L.GROUPS], fontsize=5.0)
        for tick, g in zip(ax.get_xticklabels(), L.GROUPS):
            tick.set_color(L.GROUP_COLOUR[g])
        ax.set_xlim(-0.55, 3.55)
        ax.set_ylabel(f"{sig} indels", labelpad=1.5)           # drawn as count + 1 (legend)
        ylim = ax.get_ylim()
        # right: dose groups inside TW
        ax2 = fig.add_axes([E_DOSE[0], bottom, E_DOSE[1], 0.335])
        values = act[sig].reindex(tw.index)
        if values.isna().any():
            L.stop(f"{sig}: a TW tumour of the dose table has no activity (hypermutated tumours are not in TW)")
        L.filled_boxes(ax2, [values[tw.group == g].to_numpy(float) + 1.0 for g in L.DOSE_GROUPS], [L.DOSE_COLOUR[g] for g in L.DOSE_GROUPS],
                       seed=k + 7)
        ax2.set_yscale("log")
        L.plain_log_axis(ax2.yaxis)
        ax2.set_ylim(ylim)
        ax2.set_yticklabels([])
        ax2.set_xticks(range(4))
        ax2.set_xticklabels(L.DOSE_GROUPS, fontsize=5.0)
        ax2.set_xlim(-0.5, 3.5)
        r = trend[(trend.endpoint == f"sig_{sig}") & (trend.exposure == "Betel quid")]
        if len(r) != 1:
            L.stop(f"{sig}: {len(r)} betel dose rows in the dose-response module")
        r = r.iloc[0]
        rows.append(dict(signature=sig, test="betel dose trend (dose-response module)", fold_per_unit_log2_dose=r.effect, ci_low=r.ci_low,
                         ci_high=r.ci_high, P=r.p, q_global=r.q_global))
        if r.p < 0.05:                                    # written only when significant
            ax2.text(0.5, 0.97, "$P_{trend}$ " + ("< 0.001" if r.p < 0.001 else "< 0.01" if r.p < 0.01 else "< 0.05"),
                     transform=ax2.transAxes, ha="center", va="top", fontsize=5.0)
        if k == 0:
            # no title over the four groups (TW split by chewing; TCGA and Mutographs have no chewing record)
            ax2.set_title("Betel dose in TW", fontsize=5.8, pad=3)
    fig.text(0.985, 0.998, L.ADJ_NOTE_2, ha="right", va="top", fontsize=5.0, style="italic",
             linespacing=1.05)
    L.save_panel(fig, "fig3_e_ID_signatures")
    out = pd.DataFrame(rows)
    out.to_csv(L.PANELS / "fig3_e_ID_signature_tests.tsv", sep="\t", index=False)
    return out


# ------------------------------------------------------------------ g
def panel_g():
    expo = L.load_module("exposures", "make_figure5.py", "expo")
    counts = expo.load_table()[["kataegis", "omikli"]]
    tw = dose.load_table()
    for key in ("kataegis", "omikli"):
        tw[f"log_{key}"] = np.log10(pd.to_numeric(counts[key], errors="coerce").reindex(tw.index) + 1.0)
    endpoints = [("log_kataegis", "Kataegis events", "log"), ("log_omikli", "Omikli events", "log")]
    by_dose = dose.exposure_models(tw, endpoints, label="three exposures in one model")
    ever = pd.read_csv(L.MODULES / "exposures" / "out" / "Figure5_MSA_chewing_associations.csv")
    rows = []
    for key, name, _ in endpoints:
        r = ever[ever.endpoint == key]
        if len(r) != 1:
            L.stop(f"{key}: {len(r)} rows in the chewing associations of the exposure module")
        r = r.iloc[0]
        rows.append(dict(endpoint=name, term="Chewers against never-chewers", colour=L.C_BETEL, hollow=True, effect=r.effect, ci_low=r.ci_low,
                         ci_high=r.ci_high, P=r.p, n=r.n))
        for habit, colour in (("Betel quid", L.C_BETEL), ("Tobacco", L.C_TOBACCO), ("Alcohol", L.C_ALCOHOL)):
            q = by_dose[(by_dose.endpoint == key) & (by_dose.exposure == habit)].iloc[0]
            rows.append(dict(endpoint=name, term=f"{habit} dose", colour=colour, hollow=False, effect=q.effect, ci_low=q.ci_low,
                             ci_high=q.ci_high, P=q.p, n=q.n))
    t = pd.DataFrame(rows)
    t.drop(columns=["colour", "hollow"]).to_csv(L.PANELS / "fig3_g_clustered_mutagenesis.tsv", sep="\t", index=False)

    fig = plt.figure(figsize=(1.3, 3.1))
    lo, hi = 0.4, 2.6
    labels = {"Chewers against never-chewers": "Chewing,\never / never", "Betel quid dose": "Betel quid,\nper unit",
              "Tobacco dose": "Tobacco,\nper unit", "Alcohol dose": "Alcohol,\nper unit"}
    for k, (_, name, _) in enumerate(endpoints):
        ax = fig.add_axes([0.40, 0.545 - k * 0.445, 0.56, 0.30])        # lower axis on the line of panel e
        sub = t[t.endpoint == name].reset_index(drop=True)
        for i, r in sub.iterrows():
            if i % 2 == 0:
                ax.axhspan(i - 0.5, i + 0.5, color="#F4F4F4", lw=0, zorder=0)
            est, low, high = (float(np.clip(v, lo, hi)) for v in (r.effect, r.ci_low, r.ci_high))
            ax.plot([low, high], [i, i], color=r.colour, lw=0.7, zorder=2, solid_capstyle="butt")
            ax.plot([est], [i], marker="s", ms=3.0, mfc="white" if r.hollow else r.colour, mec=r.colour, mew=0.6, ls="none", zorder=3)
            if L.stars(r.P):
                ax.text(high * 1.07, i + 0.12, L.stars(r.P), ha="left", va="center", fontsize=5.6, color=r.colour, clip_on=False)  # beside its interval
        ax.axvline(1, color="#555555", lw=0.5, zorder=1)
        ax.set_xscale("log", base=2)
        ax.set_xlim(lo, hi)
        ax.set_xticks([0.5, 1, 2])
        ax.set_xticklabels(["0.5", "1", "2"])
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.set_ylim(len(sub) - 0.45, -0.55)
        ax.set_yticks(range(len(sub)))
        ax.set_yticklabels([labels[x] for x in sub.term], fontsize=5.1, linespacing=0.95)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_title(name, fontsize=5.8, pad=3)
        if k == 1:
            ax.set_xlabel("Fold change")
    fig.text(0.985, 0.998, ("Adjusted for age, sex, tumour purity,\ncoverage, primary site, stage\nand the other exposures" if L.COVERAGE
                            else "Adjusted for age, sex, tumour purity,\nprimary site, stage\nand the other exposures"), ha="right", va="top",
             fontsize=5.0, style="italic", linespacing=1.05)
    L.save_panel(fig, "fig3_g_clustered_mutagenesis")
    return t


def main():
    L.PANELS.mkdir(parents=True, exist_ok=True)
    cov = cohort_table()
    act, cls = activities(cov)
    b = panel_b(cov, act, cls)
    panel_d()
    e = panel_e(cov, act)
    g = panel_g()
    print("b: signature x pair models tested:", int(b.P.notna().sum()), "| q < 0.05:", int((b.q < 0.05).sum()))
    print(b[b.q < 0.05].assign(fold=lambda t: t.fold_TW_over_comparator.round(2), q=lambda t: t.q.map("{:.2g}".format))
          [["signature", "comparator", "fold", "q"]].to_string(index=False))
    print(e.to_string(index=False)[:2500])
    print(g.drop(columns=["colour", "hollow"]).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
