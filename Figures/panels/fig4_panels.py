#!/usr/bin/env python3
"""New panels of Figure 4 (threshold and dose-dependent consequences of betel exposure): a, d.

    python panels/fig4_panels.py

a  chewing status against dose, side by side, for the main endpoints in TW. Left: chewers
   against never-chewers (the models of the exposure module; odds ratio for yes/no endpoints,
   rate ratio for the number of altered drivers, fold change for burdens). Right: per doubling
   of quid-years among the chewers only (the models of the dose-response module).
d  FAT1 alteration, EPHA2 alteration and the 8p23.2 deletion (ASCAT copy number at the wide peak of the pooled
   GISTIC2 run below the baseline of the tumour, as in panel e and the exposure module) by cumulative betel dose (never-chewers and tertiles of
   quid-years), with the odds ratio per unit of log2(1 + quid-years) without and with the
   mutation burden (log2 TMB) in the model: one forest plot for the three.
Models: Firth logistic regression (yes/no), Poisson with robust standard errors (count),
linear on log10 (burdens). Covariates: age, sex, tumour purity, primary site, stage (with tumour
coverage in the sensitivity run, OSCC_COVERAGE=1); smoking and alcohol as ever / never in the chewing-status models and as pack-years and
drinks per week (log2(1 + dose)) in the dose models.
Writes panels/out/fig4_*.pdf and panels/out/fig4_*.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import figlib as L                                                     # noqa: E402

plt = L.use_style()
import matplotlib as mpl                                               # noqa: E402
from matplotlib.lines import Line2D                                    # noqa: E402

dose = L.load_module("dose_response", "make_figure6.py", "dose")
expo = L.load_module("exposures", "make_figure5.py", "expo")
PEAK = "focal_8p23.2 del"
# key in the dose table, key in the exposure module's table of results, label, kind
ENDPOINTS = [("hit_FAT1", "hit_FAT1", L.ital("FAT1"), "binary"), ("hit_EPHA2", "hit_EPHA2", L.ital("EPHA2"), "binary"),
             ("hit_PIK3CA", "hit_PIK3CA", L.ital("PIK3CA"), "binary"), ("hit_KMT2B", "hit_KMT2B", L.ital("KMT2B"), "binary"),
             ("hit_TERT", "tert", L.ital("TERT") + " promoter", "binary"), (PEAK, PEAK, "8p23.2 deletion", "binary"),
             ("n_hit", None, "Altered drivers (n)", "count"), ("log_tmb", "log_tmb", "TMB", "log"),
             ("log_n_DBS", "log_n_DBS", "DBS", "log"), ("log_n_ID", "log_n_ID", "Indels", "log"),
             ("log_sv_total", "log_sv_total", "SVs", "log"), ("fga", "fga", "FGA", "linear")]
# FGA (fraction of the genome altered, % of the autosomes) is a percentage: its model is linear and its effect a
# difference in percentage points, so it has a row of its own under the ratios
NOTE_STATUS = L.ADJ_NOTE
NOTE_DOSE = ("Adjusted for age, sex, tumour purity, coverage,\nprimary site, stage, tobacco and alcohol dose" if L.COVERAGE
             else "Adjusted for age, sex, tumour purity,\nprimary site, stage, tobacco and alcohol dose")


def tw_table():
    """The TW table of the dose-response module with the 8p23.2 call of the exposure module."""
    t = dose.load_table()
    calls = expo.load_table()
    t[PEAK] = pd.to_numeric(calls[PEAK], errors="coerce").reindex(t.index)
    if t[PEAK].isna().any():
        L.stop("a TW tumour has no 8p23.2 call")
    return t


# ------------------------------------------------------------------ a
def star(ax, x, y, q):
    """Star at the right of an interval (row y, upper end x) when q is below 0.05."""
    if L.stars(q):
        ax.annotate(L.stars(q), xy=(x, y), xytext=(2.0, -2.0), textcoords="offset points", ha="left", va="center",
                    fontsize=7.0, color=L.C_BETEL, annotation_clip=False)      # 7 pt: the size of the stars of b on the page


def panel_a(t):
    ever = pd.read_csv(L.MODULES / "exposures" / "out" / "Figure5_MSA_chewing_associations.csv")
    chewers = t[t["chewer"] == 1]
    rows = []
    for key, expo_key, label, kind in ENDPOINTS:
        if expo_key is None:                      # the driver count is not an endpoint of the exposure module: same covariates
            f = dose.FIT[kind](t, key, "chewer", ["smoker", "drinker"] + dose.BASE)
            est, lo, hi = dose.effect(kind, f["beta"], f["se"])
            status = dict(effect=est, ci_low=lo, ci_high=hi, p=f["p"], n=f["n"], source="fitted here (Poisson, robust SE)")
        else:
            r = ever[ever.endpoint == expo_key]
            if len(r) != 1:
                L.stop(f"{expo_key}: {len(r)} rows in the chewing associations of the exposure module")
            r = r.iloc[0]
            status = dict(effect=r.effect, ci_low=r.ci_low, ci_high=r.ci_high, p=r.p, n=r.n, source="exposure module")
        f = dose.FIT[kind](chewers, key, "l2_quid_pos", ["l2_pack", "l2_drinks"] + dose.BASE)
        est, lo, hi = dose.effect(kind, f["beta"], f["se"])
        rows.append(dict(endpoint=key, label=dose.plain(label), kind=kind, effect_name=dose.EFFECT_NAME[kind],
                         status_effect=status["effect"], status_ci_low=status["ci_low"], status_ci_high=status["ci_high"], status_P=status["p"],
                         status_n=status["n"], status_source=status["source"],
                         dose_effect_per_doubling=est, dose_ci_low=lo, dose_ci_high=hi, dose_P=f["p"], dose_n=f["n"], dose_note=f["note"],
                         _label=label))
    res = pd.DataFrame(rows)
    # stars: Benjamini-Hochberg q over every test of the panel (the rows of both columns together)
    q = L.bh(np.concatenate([res["status_P"].to_numpy(float), res["dose_P"].to_numpy(float)]))
    res["status_q"], res["dose_q"], res["tests_in_q"] = q[:len(res)], q[len(res):], int(np.isfinite(q).sum())
    res.drop(columns="_label").to_csv(L.PANELS / "fig4_a_status_against_dose.tsv", sep="\t", index=False)

    ratio, linear = res[res.kind != "linear"].reset_index(drop=True), res[res.kind == "linear"].reset_index(drop=True)
    H = 1.80                                                              # inches
    fig = plt.figure(figsize=(3.4, H))
    columns = [("status", "Chewers against never-chewers", (1 / 16, 128), [1 / 4, 1, 4, 16, 64], ["1/4", "1", "4", "16", "64"]),
               ("dose", "Per doubling of quid-years, chewers", (0.4, 2.5), [0.5, 1, 2], ["0.5", "1", "2"])]
    for k, (which, title, (lo, hi), ticks, labels) in enumerate(columns):
        ax = fig.add_axes([0.235 + k * 0.385, 0.575 / H, 0.355, 0.895 / H])
        for i, r in ratio.iterrows():
            if i % 2 == 0:
                ax.axhspan(i - 0.5, i + 0.5, color="#F4F4F4", lw=0, zorder=0)
            est = r["status_effect"] if which == "status" else r["dose_effect_per_doubling"]
            low, high = (r["status_ci_low"], r["status_ci_high"]) if which == "status" else (r["dose_ci_low"], r["dose_ci_high"])
            if not np.isfinite(est):
                ax.text(1, i, "not tested", ha="center", va="center", fontsize=4.6, color="#777777")
                continue
            ax.plot([max(low, lo), min(high, hi)], [i, i], color=L.C_BETEL, lw=0.7, zorder=2, solid_capstyle="butt")
            for bound, marker in ((low < lo, "<"), (high > hi, ">")):                        # interval beyond the axis
                if bound:
                    ax.plot([lo * 1.06 if marker == "<" else hi / 1.06], [i], marker=marker, ms=2.4, color=L.C_BETEL, ls="none", zorder=3)
            ax.plot([float(np.clip(est, lo, hi))], [i], marker="s", ms=3.0, color=L.C_BETEL, ls="none", zorder=3)
            star(ax, min(high, hi), i, r[f"{which}_q"])
        ax.axvline(1, color="#555555", lw=0.5, zorder=1)
        ax.axhline(6.5, color="#999999", lw=0.4, ls=(0, (3, 2)))          # yes/no and count endpoints above, burdens below
        ax.set_xscale("log", base=2)
        ax.set_xlim(lo, hi)
        ax.set_xticks(ticks)
        ax.set_xticklabels(labels)
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.set_ylim(len(ratio) - 0.45, -0.55)
        ax.set_yticks(range(len(ratio)))
        ax.set_yticklabels(list(ratio["_label"]) if k == 0 else [], fontsize=5.0)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_title(title, fontsize=5.6, pad=3)
    fig.text(0.235 + 0.37, 0.435 / H, "Odds ratio (yes / no), rate ratio (drivers) or fold change (burdens)", ha="center", va="top", fontsize=5.5)
    limits = {"status": (-40, 40, [-30, 0, 30]), "dose": (-4, 4, [-3, 0, 3])}
    for k, (which, *_rest) in enumerate(columns):                         # the percentage endpoint: difference, linear axis
        lo, hi, ticks = limits[which]
        ax = fig.add_axes([0.235 + k * 0.385, 0.200 / H, 0.355, 0.082 * len(linear) / H])
        for i, r in linear.iterrows():
            ax.axhspan(i - 0.5, i + 0.5, color="#F4F4F4", lw=0, zorder=0)
            est = r["status_effect"] if which == "status" else r["dose_effect_per_doubling"]
            low, high = (r["status_ci_low"], r["status_ci_high"]) if which == "status" else (r["dose_ci_low"], r["dose_ci_high"])
            if low < lo or high > hi:
                L.stop(f"{r['endpoint']} ({which}): the interval {low:.1f} to {high:.1f} is outside the axis {lo} to {hi}")
            ax.plot([low, high], [i, i], color=L.C_BETEL, lw=0.7, zorder=2, solid_capstyle="butt")
            ax.plot([est], [i], marker="s", ms=3.0, color=L.C_BETEL, ls="none", zorder=3)
            star(ax, high, i, r[f"{which}_q"])
        ax.axvline(0, color="#555555", lw=0.5, zorder=1)
        ax.set_xlim(lo, hi)
        ax.set_xticks(ticks)
        ax.set_ylim(len(linear) - 0.5, -0.5)
        ax.set_yticks(range(len(linear)))
        ax.set_yticklabels(list(linear["_label"]) if k == 0 else [], fontsize=5.0)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
    fig.text(0.235 + 0.37, 0.075 / H, "Difference (percentage points)", ha="center", va="top", fontsize=5.5)
    fig.text(0.995, 0.998, NOTE_STATUS, ha="right", va="top", fontsize=5.7, style="italic")      # 5.6 pt printed, as b, c and d
    L.save_panel(fig, "fig4_a_status_against_dose")
    return res.drop(columns="_label")


# ------------------------------------------------------------------ d, e
def wilson(k, n):
    if n == 0:
        return np.nan, np.nan
    z, p = 1.96, k / n
    centre, half = (p + z * z / (2 * n)) / (1 + z * z / n), z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return 100 * (centre - half), 100 * (centre + half)


def dose_panel(t, name, endpoints, bar_in=0.95, forest_in=0.95, gutter_in=None, wide=False):
    """Bars: tumours with the alteration (%) by dose group, Wilson 95% interval. Forest: odds ratio per unit of
    log2(1 + quid-years), open = covariates, filled = covariates and log2 TMB."""
    specs = [(key, dose.plain(label), "binary") for key, label in endpoints]
    without = dose.exposure_models(t, specs, label="without TMB")
    with_tmb = dose.exposure_models(t, specs, extra=["l2_tmb"], label="with log2 TMB")
    models = pd.concat([without, with_tmb], ignore_index=True)
    models = models[models.exposure == "Betel quid"].drop(columns=["q_global", "q_family"])
    rows = []
    n = len(endpoints)
    gutter = gutter_in if gutter_in is not None else 0.82 if n > 1 else 0.24     # before the forest: room for its row labels (none when there is one row)
    width = 0.36 + n * bar_in + (n - 1) * 0.40 + gutter + forest_in + 0.05
    # wide (Figure 4d): the forest plot is long enough for its axis label on one line, so the room under the axes is
    # smaller and the panel lower; its note is at the size of the other notes of Figure 4
    height, bottom = (1.52, 0.30 / 1.52) if wide else (1.6, 0.235)
    tall = 0.535 * 1.6 / height               # the axes keep their height in inches
    fig = plt.figure(figsize=(width, height))
    bar_w = bar_in / width                    # width of each bar chart (inches: bar_in)
    left = 0.36 / width
    for k, (key, label) in enumerate(endpoints):
        ax = fig.add_axes([left + k * (bar_w + 0.40 / width), bottom, bar_w, tall])
        top = 0.0
        for i, g in enumerate(L.DOSE_GROUPS):
            sub = t[(t.group == g) & t[key].notna()]         # tumours with a call (TERT: hotspots callable)
            events, size = int(sub[key].sum()), len(sub)
            share = 100 * events / size
            lo, hi = wilson(events, size)
            ax.bar(i, share, 0.68, color=L.DOSE_COLOUR[g], lw=0)
            ax.plot([i, i], [lo, hi], color="#333333", lw=0.6)
            top = max(top, hi)
            rows.append(dict(endpoint=dose.plain(label), dose_group=g, n=size, altered=events, percent=share, ci_low=lo, ci_high=hi))
        ax.set_xticks(range(4))
        ax.set_xticklabels(L.DOSE_GROUPS)
        ax.set_xlim(-0.6, 3.6)
        ax.set_ylim(0, top * 1.08)
        ax.set_ylabel("Tumours (%)" if k == 0 else "")
        # a title with a gene symbol (mathtext) and one without end up 0.7 pt apart: every title goes through mathtext
        title = label + (" altered" if key.startswith("hit_") and "mutation" not in label else "")
        if "$" not in title:
            title = "$\\mathrm{" + title.replace(" ", "\\ ") + "}$"
        ax.annotate(title, xy=(0.5, 1),
                    xycoords="axes fraction", xytext=(0, 3), textcoords="offset points", ha="center", va="baseline",
                    fontsize=5.8, annotation_clip=False)
        r = with_tmb[(with_tmb.endpoint == key) & (with_tmb.exposure == "Betel quid")].iloc[0]
        if r.p < 0.05:                            # written only when significant (model with the mutation burden)
            ax.text(0.04, 0.97, "$P_{trend}$ " + ("< 0.001" if r.p < 0.001 else "< 0.01" if r.p < 0.01 else "< 0.05"),
                    transform=ax.transAxes, ha="left", va="top", fontsize=5.0)
    # forest
    x0 = left + n * bar_w + (n - 1) * 0.40 / width + gutter / width
    ax = fig.add_axes([x0, bottom, forest_in / width, tall])
    lo, hi = 0.6, 1.9
    for i, (key, label) in enumerate(endpoints):
        if i % 2 == 0 and n > 1:                 # bands tell rows apart; one row needs none
            ax.axhspan(i - 0.5, i + 0.5, color="#F4F4F4", lw=0, zorder=0)
        for table, dy, filled in ((without, -0.17, False), (with_tmb, 0.17, True)):
            r = table[(table.endpoint == key) & (table.exposure == "Betel quid")].iloc[0]
            ax.plot([max(r.ci_low, lo), min(r.ci_high, hi)], [i + dy] * 2, color=L.C_BETEL, lw=0.7, zorder=2, solid_capstyle="butt")
            ax.plot([float(np.clip(r.effect, lo, hi))], [i + dy], marker="s", ms=3.0, mfc=L.C_BETEL if filled else "white", mec=L.C_BETEL,
                    mew=0.6, ls="none", zorder=3)
    ax.axvline(1, color="#555555", lw=0.5, zorder=1)
    ax.set_xscale("log", base=2)
    ax.set_xlim(lo, hi)
    ax.set_xticks([0.75, 1, 1.5])
    ax.set_xticklabels(["0.75", "1", "1.5"])
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_ylim(n - 0.45, -0.55)
    ax.set_yticks(range(n))
    ax.set_yticklabels([label for _, label in endpoints] if n > 1 else [], fontsize=5.2)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Odds ratio per unit of" + (" " if wide else "\n") + "$\\log_{2}$(1 + quid-years)")
    handles = [Line2D([], [], marker="s", ms=3.0, mfc="white", mec=L.C_BETEL, mew=0.6, color=L.C_BETEL, lw=0.7, label="Covariates"),
               Line2D([], [], marker="s", ms=3.0, mfc=L.C_BETEL, mec=L.C_BETEL, mew=0.6, color=L.C_BETEL, lw=0.7, label="+ mutation burden")]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2 if wide else 1, frameon=False, fontsize=5.0,
              handletextpad=0.3, borderaxespad=0.2, labelspacing=0.25, columnspacing=1.0)
    fig.text(left, 0.998, NOTE_DOSE if n == 1 else NOTE_DOSE.replace("\n", " "), ha="left", va="top", fontsize=5.6 if wide else 5.0,
             style="italic", linespacing=1.05)
    L.save_panel(fig, name)
    pd.DataFrame(rows).to_csv(L.PANELS / f"{name}_groups.tsv", sep="\t", index=False)
    models.to_csv(L.PANELS / f"{name}_models.tsv", sep="\t", index=False)
    return models


def main():
    L.PANELS.mkdir(parents=True, exist_ok=True)
    t = tw_table()
    a = panel_a(t)
    # one panel as wide as the page: three bar charts and one forest plot
    d = dose_panel(t, "fig4_d_dose_alterations", [("hit_FAT1", L.ital("FAT1")), ("hit_EPHA2", L.ital("EPHA2")), (PEAK, "8p23.2 deletion")],
                   bar_in=1.15, forest_in=1.62, gutter_in=0.70, wide=True)
    # the FAT1 and EPHA2 models must reproduce the dose-response module (same data, same model)
    module = pd.read_csv(L.MODULES / "dose_response" / "out" / "Figure6_panel_a_driver_effects.csv")
    module = module[(module.exposure == "Betel quid") & module.endpoint.isin(["hit_FAT1", "hit_EPHA2"])
                    & module.model.str.startswith(("with log2 TMB", "without TMB"))].copy()
    module["key"] = np.where(module.model.str.startswith("with log2"), "with log2 TMB", "without TMB")
    merged = d.merge(module, left_on=["endpoint", "model"], right_on=["endpoint", "key"], suffixes=("", "_module"))
    worst = float((merged["p"] - merged["p_module"]).abs().max())
    if len(merged) != 4 or worst > 1e-9:
        L.stop(f"FAT1 / EPHA2 dose models differ from the dose-response module ({len(merged)} rows, largest difference in P {worst:g})")
    print("FAT1 / EPHA2 dose models equal to modules/dose_response/out/Figure6_panel_a_driver_effects.csv: yes")
    show = a.assign(status=lambda x: x.status_effect.round(2), status_P=lambda x: x.status_P.map("{:.2g}".format),
                    dose=lambda x: x.dose_effect_per_doubling.round(2), dose_P=lambda x: x.dose_P.map("{:.2g}".format))
    print(show[["label", "effect_name", "status", "status_P", "dose", "dose_P", "dose_n"]].to_string(index=False))
    for m in (d,):
        print(m.assign(OR=m.effect.round(2), P=m.p.map("{:.2g}".format))[["label", "model", "n", "events", "OR", "P"]].to_string(index=False))


if __name__ == "__main__":
    main()
