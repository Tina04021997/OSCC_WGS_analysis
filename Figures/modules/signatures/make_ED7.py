#!/usr/bin/env python3
"""Extended Data 7 | Signature extraction, reference matching, reconstruction
and SPA-MSA concordance. No exposure variable is used anywhere in this script.

Panels
  a  Rank selection of the de novo extraction in each class.
  b  Match of every de novo signature to COSMIC reference signatures.
  c  Per-tumour reconstruction accuracy in each class (SBS: SPA and MSA).
  d  SBS: tumours called positive by SPA, by MSA or by both.
  e  SBS: total mutations assigned to each signature by the two methods.
  f  SBS: prevalence against the threshold used to call a tumour positive.
  g  TW chewer-only extraction: match of its de novo signatures to COSMIC and
     to the de novo signatures of the pooled extraction.

Inputs: see the INPUT block in fig4_common.py (copies in inputs/).
Run:    python make_ED7.py
"""
from __future__ import annotations

import re

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import fig4_common as c

# rank used for the assignment in each class; SBS was chosen by hand
RANK_USED = {"SBS": 16, "DBS": 4, "ID": 6, "CN": 7, "SV": 8}
THRESHOLDS = (0.0, 1.0, 2.0, 5.0, 10.0)          # % of the tumour's SBS
KEY_SIGNATURES = ("SBS5", "SBS16", "SBS2", "SBS13", "SBS7b", "SBS41")
METHOD_COLOUR = {"SPA": "#3B6FB6", "MSA": "#D1495B"}
CLASS_COLOUR = {"SBS": "#4C78A8", "DBS": "#F58518", "ID": "#54A24B", "CN": "#B279A2", "SV": "#9D755D"}
GOOD_MATCH = 0.90


# ------------------------------ data --------------------------------------
def read_solutions(key: str) -> pd.DataFrame:
    s = pd.read_csv(c.INPUT[key])
    s.columns = [x.strip() for x in s.columns]
    out = pd.DataFrame({
        "rank": s["Signatures"].astype(str).str.replace("*", "", regex=False).astype(int),
        "suggested": s["Signatures"].astype(str).str.contains(r"\*"),
        "stability_mean": s["Stability (Avg Silhouette)"].astype(float),
        "stability_min": s["Minimum Stability"].astype(float),
        "mean_L1_percent": s["Mean Sample L1%"].astype(str).str.rstrip("%").astype(float),
        "frobenius_percent": s["Matrix Frobenius%"].astype(str).str.rstrip("%").astype(float),
    })
    return out


def read_map(key: str) -> pd.DataFrame:
    m = pd.read_csv(c.INPUT[key])
    m.columns = [x.strip() for x in m.columns]
    out = pd.DataFrame({
        "de_novo": m["De novo extracted"].str.replace(r"^Signature \d+-", "", regex=True),
        "match": m["Global NMF Signatures"].str.strip().str.replace("Signature ", "", regex=False),
        "cosine": m["Cosine Similarity"].astype(float),
        "L1_error_percent": m["L1 Error %"].astype(float),
    })
    out["unmatched"] = out["match"].str.contains(r"^\d+-", regex=True)   # maps to itself
    out["n_reference"] = out["match"].str.count("&") + 1
    return out


def short_match(text: str) -> str:
    parts = re.findall(r"([A-Za-z]+\d+[a-z]?) \((\d+)\.\d+%\)", text)
    return " + ".join(f"{name} {pct}%" for name, pct in parts) if parts else "no COSMIC match"


def concordance(spa: pd.DataFrame, msa: pd.DataFrame) -> pd.DataFrame:
    sigs = sorted(set(spa.columns) | set(msa.columns), key=c.sig_key)
    a = spa.reindex(columns=sigs).fillna(0.0)
    b = msa.reindex(index=a.index, columns=sigs).fillna(0.0)
    rows = []
    for s in sigs:
        pa, pb = a[s] > 0, b[s] > 0
        both, only_a, only_b = int((pa & pb).sum()), int((pa & ~pb).sum()), int((~pa & pb).sum())
        neither = int((~pa & ~pb).sum())
        po = (both + neither) / len(a)
        pe = (pa.mean() * pb.mean()) + ((1 - pa.mean()) * (1 - pb.mean()))
        rho = a[s].corr(b[s], method="spearman") if a[s].std() > 0 and b[s].std() > 0 else np.nan
        rows.append({"signature": s, "positive_both": both, "positive_SPA_only": only_a,
                     "positive_MSA_only": only_b, "negative_both": neither,
                     "prevalence_SPA_percent": 100 * pa.mean(), "prevalence_MSA_percent": 100 * pb.mean(),
                     "agreement_percent": 100 * po,
                     "cohen_kappa": (po - pe) / (1 - pe) if pe < 1 else np.nan,
                     "spearman_rho_activity": rho,
                     "total_mutations_SPA": a[s].sum(), "total_mutations_MSA": b[s].sum()})
    return pd.DataFrame(rows)


def threshold_table(act: dict[str, pd.DataFrame], total: pd.Series) -> pd.DataFrame:
    """Prevalence when a signature must exceed a share of ALL SBS in the tumour."""
    rows = []
    for method, a in act.items():
        rel = a.div(total.reindex(a.index), axis=0) * 100.0
        for s in a.columns:
            for t in THRESHOLDS:
                rows.append({"method": method, "signature": s, "threshold_percent": t,
                             "prevalence_percent": 100.0 * (rel[s] > t).mean()})
    return pd.DataFrame(rows)


def chewer_matches() -> pd.DataFrame:
    """De novo signatures of the TW chewer-only runs against COSMIC and the pooled run."""
    pooled = {"SBS": pd.read_csv(c.INPUT["SBS_denovo_signatures"], sep="\t", index_col=0),
              "DBS": pd.read_csv(c.INPUT["DBS_denovo_signatures"], sep="\t", index_col=0),
              "ID": pd.read_csv(c.INPUT["ID_denovo_signatures"], sep="\t", index_col=0)}
    rows = []
    for cls in ("SBS", "DBS", "ID"):
        m = read_map(f"chewer{cls}_denovo_map")
        sig = pd.read_csv(c.INPUT[f"chewer{cls}_denovo_signatures"], sep="\t", index_col=0)
        ref = pooled[cls].reindex(sig.index)
        if ref.isna().any().any():
            c.stop(f"chewer-only and pooled {cls} de novo signatures have different channels")
        for r in m.itertuples():
            v = sig[r.de_novo].to_numpy(float)
            cos = {p: c.cosine(v, ref[p].to_numpy(float)) for p in ref.columns}
            best = max(cos, key=cos.get)
            rows.append({"class": cls, "chewer_de_novo": r.de_novo, "COSMIC_match": short_match(r.match),
                         "cosine_to_COSMIC_reconstruction": r.cosine,
                         "closest_pooled_de_novo": best, "cosine_to_pooled_de_novo": cos[best],
                         "unmatched": r.unmatched})
    return pd.DataFrame(rows)


# ------------------------------ figure ------------------------------------
def main() -> None:
    c.check_inputs()
    c.use_arial()
    cov = c.load_cohorts()
    matrices = {cls: c.load_matrix(cls, cov.index) for cls in c.CLASSES}
    sbs = {m: c.load_activity(f"SBS_{m}_activities", cov.index) for m in c.SBS_METHODS}
    other = {cls: c.load_activity(f"{cls}_activities", cov.index) for cls in c.CLASSES[1:]}

    solutions = {cls: read_solutions(f"{cls}_all_solutions") for cls in c.CLASSES}
    maps = {cls: read_map(f"{cls}_denovo_map") for cls in c.CLASSES}
    recon = {f"SBS ({m})": c.reconstruction(matrices["SBS"], sbs[m], c.load_signatures("SBS_cosmic_signatures"))
             for m in c.SBS_METHODS}
    for cls in c.CLASSES[1:]:
        recon[cls] = c.reconstruction(matrices[cls], other[cls], c.load_signatures(f"{cls}_cosmic_signatures"))
    conc = concordance(sbs["SPA"], sbs["MSA"])
    thr = threshold_table(sbs, matrices["SBS"].sum(axis=1))
    for cls in c.CLASSES:
        if len(maps[cls]) != RANK_USED[cls]:
            c.stop(f"{cls}: {len(maps[cls])} de novo signatures in the map, RANK_USED says {RANK_USED[cls]}")
    chew = chewer_matches()
    n_chewer = sum(1 for x in c.INPUT["chewer_list"].read_text().split() if x.strip())

    fig = plt.figure(figsize=(7.2, 9.3))
    L, R = 0.075, 0.985

    # ---- a: rank selection
    gap = 0.052
    w = (R - 0.035 - L - gap * 4) / 5          # room for the right-hand axis of the last plot
    first_a = None
    for i, cls in enumerate(c.CLASSES):
        ax = fig.add_axes([L + i * (w + gap), 0.862, w, 0.092])
        first_a = first_a or ax
        s = solutions[cls]
        ax.plot(s["rank"], s["stability_mean"], color="#1F4E79", marker="o", markersize=1.8, linewidth=0.7)
        ax.plot(s["rank"], s["stability_min"], color="#7FA6C9", marker="o", markersize=1.5, linewidth=0.6)
        ax.axhline(0.8, color="#999999", linewidth=0.4, linestyle=(0, (3, 2)))
        ax.set_ylim(-0.55, 1.08)
        ax.set_xlabel("Number of signatures", labelpad=1)
        if i == 0:
            ax.set_ylabel("Stability (silhouette)")
        ax2 = ax.twinx()
        ax2.spines["right"].set_visible(True)
        ax2.plot(s["rank"], s["mean_L1_percent"], color="#C8553D", linewidth=0.7)
        ax2.tick_params(axis="y", colors="#C8553D", pad=1)
        if i == len(c.CLASSES) - 1:
            ax2.set_ylabel("Mean sample L1 error (%)", color="#C8553D")
        used = RANK_USED[cls]
        suggested = int(s.loc[s["suggested"], "rank"].iloc[0])
        ax.axvline(used, color="black", linewidth=0.6)
        if suggested != used:
            ax.axvline(suggested, color="black", linewidth=0.6, linestyle=(0, (1, 1.5)))
        note = f"used {used}" + ("" if suggested == used else f"\nsuggested {suggested}")
        ax.set_title(f"{cls}  ({note.replace(chr(10), ', ')})", fontsize=6.2, pad=3)
    fig.legend(handles=[Line2D([0], [0], color="#1F4E79", marker="o", markersize=2, linewidth=0.7, label="Mean stability"),
                        Line2D([0], [0], color="#7FA6C9", marker="o", markersize=2, linewidth=0.6, label="Minimum stability"),
                        Line2D([0], [0], color="#C8553D", linewidth=0.7, label="Mean sample L1 error"),
                        Line2D([0], [0], color="black", linewidth=0.6, label="Rank used"),
                        Line2D([0], [0], color="black", linewidth=0.6, linestyle=(0, (1, 1.5)), label="Rank suggested by the extractor")],
               loc="upper center", bbox_to_anchor=((L + R) / 2, 0.990), ncol=5, frameon=False, fontsize=5.5,
               handlelength=1.6, columnspacing=1.4)
    c.panel_letter(fig, first_a, "a", dx=-0.065, dy=0.014)

    # ---- b: reference matching (left) ; c: reconstruction (right)
    ax = fig.add_axes([L, 0.690, 0.40, 0.105])
    x = 0
    ticks, labels = [], []
    for cls in c.CLASSES:
        m = maps[cls]
        for r in m.itertuples():
            ax.bar(x, r.cosine, width=0.75, color="white" if r.unmatched else CLASS_COLOUR[cls],
                   edgecolor=CLASS_COLOUR[cls], linewidth=0.5, hatch="////" if r.unmatched else None)
            ticks.append(x)
            labels.append(re.sub(r"^(SBS288|DBS78|ID83|CNV48|SV32)", "", r.de_novo))
            x += 1
        x += 0.8
    ax.axhline(GOOD_MATCH, color="#999999", linewidth=0.4, linestyle=(0, (3, 2)))
    ax.set_ylim(0.70, 1.005)
    ax.set_xlim(-0.8, x - 1.0)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, fontsize=4.8)
    ax.tick_params(axis="x", length=0, pad=1.5)
    ax.set_ylabel("Cosine similarity to\nCOSMIC reconstruction")
    ax.set_xlabel("De novo signature (letter within class)", labelpad=2)
    ax.legend(handles=[Patch(facecolor=CLASS_COLOUR[k], label=k) for k in c.CLASSES]
              + [Patch(facecolor="white", edgecolor="#555555", hatch="////", label="No COSMIC match")],
              loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=6, frameon=False, fontsize=5.3,
              handlelength=0.9, columnspacing=0.8, handletextpad=0.4)
    c.panel_letter(fig, ax, "b", dx=-0.065, dy=0.030)

    ax = fig.add_axes([0.575, 0.690, R - 0.575, 0.105])
    pos, x = {}, 0.0
    for name, r in recon.items():
        groups = [r.loc[cov.loc[r.index, "cohort"] == g, "cosine"].dropna().to_numpy() for g in c.COHORTS]
        c.boxes(ax, groups, [c.COHORT_COLOUR[g] for g in c.COHORTS], positions=[x, x + 1, x + 2],
                width=0.7, point_size=0.9)
        pos[name] = x + 1
        x += 3.7
    ax.set_xticks(list(pos.values()))
    ax.set_xticklabels(list(pos.keys()), fontsize=5.5)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.8, x - 1.0)
    ax.set_ylim(0.2, 1.02)
    ax.set_ylabel("Cosine similarity,\nobserved vs reconstructed")
    ax.legend(handles=[Patch(facecolor=c.COHORT_COLOUR[g], label=g) for g in c.COHORTS], loc="lower left",
              frameon=False, fontsize=5.3, handlelength=0.9, ncol=3, columnspacing=0.8)
    c.panel_letter(fig, ax, "c", dx=-0.072, dy=0.030)

    # ---- d: positives by method ; e: totals
    ax = fig.add_axes([L, 0.385, 0.40, 0.245])
    y = np.arange(len(conc))
    ax.barh(y, conc["positive_both"], color="#6C6C6C", height=0.72, label="Both")
    ax.barh(y, conc["positive_SPA_only"], left=conc["positive_both"], color=METHOD_COLOUR["SPA"], height=0.72,
            label="SPA only")
    ax.barh(y, conc["positive_MSA_only"], left=conc["positive_both"] + conc["positive_SPA_only"],
            color=METHOD_COLOUR["MSA"], height=0.72, label="MSA only")
    ax.set_yticks(y)
    ax.set_yticklabels(conc["signature"], fontsize=5.3)
    ax.set_ylim(len(conc) - 0.4, -0.6)
    ax.set_xlim(0, len(sbs["SPA"]) * 1.02)
    ax.set_xlabel(f"Tumours called positive (of {len(sbs['SPA'])})")
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="lower right", frameon=False, fontsize=5.5, handlelength=0.9)
    c.panel_letter(fig, ax, "d", dx=-0.065)

    ax = fig.add_axes([0.575, 0.415, 0.235, 0.235 * 7.2 / 9.3])   # square
    tot = conc[(conc["total_mutations_SPA"] > 0) | (conc["total_mutations_MSA"] > 0)]
    lo, hi = 3e2, 3e6
    ax.plot([lo, hi], [lo, hi], color="#999999", linewidth=0.4)
    ax.scatter(tot["total_mutations_SPA"].clip(lower=lo), tot["total_mutations_MSA"].clip(lower=lo), s=7,
               color="#333333", linewidths=0, zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo * 0.7, hi)
    ax.set_ylim(lo * 0.7, hi)
    renderer, drawn = fig.canvas.get_renderer(), []
    places = [((2.5, 2.0), "left", "bottom"), ((2.5, -2.0), "left", "top"), ((-2.5, 2.0), "right", "bottom"),
              ((-2.5, -2.0), "right", "top")]
    for r in tot.itertuples():
        ratio = (r.total_mutations_MSA + 1) / (r.total_mutations_SPA + 1)
        if ratio > 1.8 or ratio < 1 / 1.8:
            for offset, ha, va in places:
                name = ax.annotate(r.signature, (max(r.total_mutations_SPA, lo), max(r.total_mutations_MSA, lo)),
                                   xytext=offset, textcoords="offset points", fontsize=4.8, ha=ha, va=va)
                box = name.get_window_extent(renderer).expanded(1.04, 1.10)
                if not any(box.overlaps(other) for other in drawn):
                    break
                name.remove()
            else:                                   # no free place: the first one
                name = ax.annotate(r.signature, (max(r.total_mutations_SPA, lo), max(r.total_mutations_MSA, lo)),
                                   xytext=places[0][0], textcoords="offset points", fontsize=4.8)
                box = name.get_window_extent(renderer)
            drawn.append(box)
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_xlabel("Mutations assigned by SPA")
    ax.set_ylabel("Mutations assigned by MSA")
    c.panel_letter(fig, ax, "e", dx=-0.072)

    # ---- f: threshold sensitivity (right column, 2 x 3 small plots)
    fx0, fy0, fw, fh = 0.868, 0.385, R - 0.868, 0.245
    cell_h = (fh - 0.020 * 5) / 6
    first_f = None
    for i, s in enumerate(KEY_SIGNATURES):
        ax = fig.add_axes([fx0, fy0 + fh - (i + 1) * cell_h - i * 0.020, fw, cell_h])
        first_f = first_f or ax
        for m in c.SBS_METHODS:
            t = thr[(thr["method"] == m) & (thr["signature"] == s)]
            ax.plot(range(len(THRESHOLDS)), t["prevalence_percent"], color=METHOD_COLOUR[m], marker="o",
                    markersize=1.8, linewidth=0.7)
        ax.set_ylim(-5, 105)
        ax.set_yticks([0, 100])
        ax.tick_params(axis="y", pad=1)
        ax.text(0.97, 0.50, s, transform=ax.transAxes, ha="right", va="center", fontsize=5.3)
        ax.set_xticks(range(len(THRESHOLDS)))
        if i == len(KEY_SIGNATURES) - 1:
            ax.set_xticklabels([f"{t:g}" for t in THRESHOLDS], fontsize=5)
            ax.set_xlabel("Threshold\n(% of tumour's SBS)", labelpad=1)
        else:
            ax.set_xticklabels([])
        if i == 2:
            ax.set_ylabel("Tumours positive (%)", y=0.0)
    fig.legend(handles=[Line2D([0], [0], color=METHOD_COLOUR[m], marker="o", markersize=2, linewidth=0.7, label=m)
                        for m in c.SBS_METHODS], loc="lower center", bbox_to_anchor=(fx0 + fw / 2, fy0 + fh + 0.001),
               ncol=2, frameon=False, fontsize=5.3, handlelength=1.3, columnspacing=0.8)
    c.panel_letter(fig, first_f, "f", dx=-0.052, dy=0.016)

    # ---- g: TW chewer-only extraction
    ax = fig.add_axes([L + 0.07, 0.060, 0.33, 0.255])
    yy = np.arange(len(chew))
    ax.scatter(chew["cosine_to_COSMIC_reconstruction"], yy - 0.14, s=13, marker="o",
               color=[CLASS_COLOUR[k] for k in chew["class"]], linewidths=0, zorder=3)
    ax.scatter(chew["cosine_to_pooled_de_novo"], yy + 0.14, s=13, marker="D", facecolors="white",
               edgecolors=[CLASS_COLOUR[k] for k in chew["class"]], linewidths=0.7, zorder=3)
    ax.axvline(GOOD_MATCH, color="#999999", linewidth=0.4, linestyle=(0, (3, 2)))
    ax.set_yticks(yy)
    ax.set_yticklabels([f"{r['class']} {re.sub(r'^(SBS288|DBS78|ID83)', '', r['chewer_de_novo'])}"
                        for _, r in chew.iterrows()], fontsize=5.5)
    ax.set_ylim(len(chew) - 0.4, -0.6)
    ax.set_xlim(0.45, 1.02)
    ax.set_xlabel("Cosine similarity")
    ax.tick_params(axis="y", length=0)
    for i, r in chew.iterrows():
        ax.text(1.04, i, f"{r['COSMIC_match']}   |   pooled {re.sub(r'^(SBS288|DBS78|ID83)', '', r['closest_pooled_de_novo'])}",
                transform=ax.get_yaxis_transform(), va="center", ha="left", fontsize=5.0)
    ax.text(1.04, -0.9, "COSMIC decomposition   |   closest pooled de novo signature",
            transform=ax.get_yaxis_transform(), va="center", ha="left", fontsize=5.3, fontweight="bold")
    ax.legend(handles=[Line2D([0], [0], marker="o", color="none", markerfacecolor="#555555", markeredgewidth=0,
                              markersize=3.5, label="to COSMIC reconstruction"),
                       Line2D([0], [0], marker="D", color="none", markerfacecolor="white", markeredgecolor="#555555",
                              markersize=3.2, label="to closest pooled de novo signature")],
              loc="upper left", frameon=False, fontsize=5.3, handletextpad=0.3)
    ax.set_title(f"De novo extraction in TW chewers only (n = {n_chewer})", fontsize=6.2, pad=10, loc="left")
    c.panel_letter(fig, ax, "g", dx=-0.135, dy=0.022)

    c.save(fig, "ED7_signature_extraction_QC")

    # ---- source tables
    pd.concat([s.assign(**{"class": k, "rank_used": RANK_USED[k]}) for k, s in solutions.items()]) \
        .to_csv(c.OUT / "ED7_a_rank_selection.csv", index=False)
    allmap = pd.concat([m.assign(**{"class": k}) for k, m in maps.items()])
    allmap.to_csv(c.OUT / "ED7_b_reference_matching.csv", index=False)
    pd.concat([r.assign(set=k, cohort=cov.loc[r.index, "cohort"]) for k, r in recon.items()]) \
        .to_csv(c.OUT / "ED7_c_reconstruction_per_tumour.csv")
    conc.to_csv(c.OUT / "ED7_de_SPA_MSA_concordance.csv", index=False)
    thr.to_csv(c.OUT / "ED7_f_threshold_sensitivity.csv", index=False)
    chew.to_csv(c.OUT / "ED7_g_chewer_only_extraction.csv", index=False)

    # ---- legend
    rs = {k: (r["cosine"].median(), (r["cosine"] < 0.9).mean() * 100) for k, r in recon.items()}
    sbs_sol = solutions["SBS"].set_index("rank")
    low = allmap[(allmap["cosine"] < GOOD_MATCH) | allmap["unmatched"]]
    lines = [
        "Extended Data 7 | Signature extraction, reference matching, reconstruction and agreement of the "
        "two SBS assignment methods.",
        "",
        f"{len(cov)} tumours (four hypermutated tumours left out). No exposure variable is used.",
        "",
        "a, De novo extraction (SigProfilerExtractor, 100 NMF replicates per rank) in each class: mean and "
        "minimum signature stability (left axis; dashed line 0.8) and mean per-sample L1 reconstruction error "
        "(right axis) against the number of signatures. Solid vertical line, rank used; dotted line, rank "
        "suggested by the extractor when different. For SBS the 16-signature solution was used (mean stability "
        f"{sbs_sol.loc[16, 'stability_mean']:.2f}, minimum {sbs_sol.loc[16, 'stability_min']:.2f}) and the extractor "
        f"suggested 12 (mean {sbs_sol.loc[12, 'stability_mean']:.2f}, minimum {sbs_sol.loc[12, 'stability_min']:.2f}).",
        "",
        "b, Cosine similarity between each de novo signature and its reconstruction from COSMIC reference "
        "signatures (SBS, COSMIC v3.6; DBS, ID, CN and SV, COSMIC v3.5). Hatched bars, de novo signatures "
        f"kept without a COSMIC match. Dashed line, {GOOD_MATCH}. Below the line or unmatched: "
        + "; ".join(f"{r['class']} {r['de_novo']} ({'no match' if r['unmatched'] else format(r['cosine'], '.2f')})"
                    for _, r in low.iterrows()) + ".",
        "",
        "c, Cosine similarity between the observed mutation matrix of each tumour and the matrix rebuilt from "
        "its assigned activities, by class and cohort. For SBS both assignments use the same "
        f"{c.load_signatures('SBS_cosmic_signatures').shape[1]} COSMIC "
        "signatures; MSA values are computed from the pruned attributions. Median (share of tumours below 0.9): "
        + "; ".join(f"{k} {v[0]:.3f} ({v[1]:.0f}%)" for k, v in rs.items()) + ".",
        "",
        "d, Number of tumours called positive (activity above zero) for each SBS signature by both methods, "
        "by SigProfilerAssignment (SPA) only or by MSA only.",
        "",
        "e, Total number of mutations assigned to each SBS signature across all tumours by the two methods. "
        "Labelled signatures differ by more than 1.8-fold.",
        "",
        "f, Share of tumours called positive when a signature must exceed a given share of the tumour's "
        "SBS, for six signatures that differ between methods.",
        "",
        f"g, De novo extraction restricted to TW betel-quid chewers ({n_chewer} tumours; "
        + ", ".join(f"{k} {int((chew['class'] == k).sum())}" for k in ("SBS", "DBS", "ID")) + " signatures). Filled circles, cosine similarity to the reconstruction from COSMIC signatures; open "
        "diamonds, cosine similarity to the closest de novo signature of the pooled extraction. "
        + ("Every chewer-only signature is reconstructed from known COSMIC signatures with cosine similarity of "
           f"at least {chew['cosine_to_COSMIC_reconstruction'].min():.2f}; none is left unmatched."
           if not chew["unmatched"].any() else "Unmatched signatures are listed in the source table.")
        + " Previously proposed betel-quid signature profiles were not evaluated: no profile file is available.",
    ]
    (c.OUT / "ED7_legend.txt").write_text("\n".join(lines) + "\n")
    print("done")


if __name__ == "__main__":
    main()
