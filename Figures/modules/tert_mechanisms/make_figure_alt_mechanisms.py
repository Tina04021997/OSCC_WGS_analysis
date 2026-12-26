#!/usr/bin/env python3
"""Figure for the alternative telomere maintenance mechanisms.

    python3 make_figure_alt_mechanisms.py

Panels
    a  tumours with each mechanism, TERT promoter wild type against TERT promoter mutant
       (C228T or C250T), with exact 95% CI; stars from Firth logistic regression adjusted for cohort
       and the Figure 2 covariates (as in the other TERT figures); Fisher's exact P kept in the table
    b  TERT wild-type tumours of each cohort by mechanism (share of tumours)
    c  every tumour with at least one mechanism: which mechanism, TERT status and cohort

Reads the per-tumour table written by `python3 alt_telomere_mechanisms.py call` and the Figure 2
covariate table (copy in inputs/); no BAM, VCF or MAF.
Writes figure/TERT_alt_mechanisms_figure.pdf, .png, _legend.txt and _source_data.tsv.
Font and style are those of the main figures (Figure 1 font block, cohort colours, stars above brackets).
Tumours whose hotspot status is not callable are left out. HNC3844 is never used.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.patches import Patch, Rectangle
from matplotlib.transforms import blended_transform_factory
from scipy.stats import beta, chi2, fisher_exact

HERE = Path(__file__).resolve().parent

# ====================================================================================
# INPUT: every file this script reads (written by `python3 alt_telomere_mechanisms.py call`).
# ====================================================================================
INPUT = {
    "per_tumour": HERE / "out" / "alt_mechanisms_per_tumour.tsv",
    "covariates": HERE.parents[1] / "inputs" / "derived" / "covariates.tsv",     # Figures/inputs/derived
}
FONT_DIRS = [HERE / "fonts", HERE.parent / "genome_architecture" / "fonts"]      # Arial .ttf files, for machines without Arial
OUT_DIR = HERE / "figure"
OUT_NAME = "TERT_alt_mechanisms_figure"

# ====================================================================================
# SETTINGS
# ====================================================================================
EXCLUDED = {"HNC3844"}                    # not OSCC
# The mechanisms, in the order of the figure: label, column of the per-tumour table, colour.
MECHANISMS = [
    ("TERT\nrearrangement",      "TERT_rearranged",              "#D1495B"),
    ("TERT\namplification",      "TERT_amplified",               "#EDAE49"),
    ("TERT on\necDNA",           "TERT_on_ecDNA",                "#E07BB0"),
    ("ATRX / DAXX\nalteration",  "ATRX_DAXX_altered",            "#2E4057"),
]
ANY = ("Any\nmechanism", "alternative_mechanism_identified", "#444444")
NONE_COLOUR = "#E3E5E8"
# short names, for tumours with two mechanisms (panel b key)
SHORT_NAME = {"TERT_rearranged": "Rearrangement", "TERT_amplified": "Amplification", "TERT_on_ecDNA": "ecDNA",
              "ATRX_DAXX_altered": "ATRX / DAXX"}
ADJUST = True                             # panel a stars: Holm over the five tests shown; False = no Holm correction
# panel a test: TERT mutant against wild type, Firth logistic regression with cohort and these covariates
CONTINUOUS_COVARIATES = ["Age", "Tumor_purity"]              # standardised
CATEGORICAL_COVARIATES = [("Smoking", ["Never", "Ever"]), ("Alcohol", ["Never", "Ever"]),
                          ("Primary_site", ["Others", "Buccal", "Tongue"]), ("Tumor_stage", ["Early", "Late"])]
COVARIATE_COLUMNS = CONTINUOUS_COVARIATES + ["Sex"] + [c for c, _ in CATEGORICAL_COVARIATES]
ADJUSTED_NOTE = "Adjusted for cohort, age, sex, tumour purity, smoking, alcohol, primary site and stage"
NOTE_LINE_PT = 6.4                        # the title moves up by this much to make room for the note

# ====================================================================================
# STYLE (the main figures)
# ====================================================================================
FIGURE_WIDTH_IN = 7.2                     # 183 mm
FIGURE_HEIGHT_IN = 3.15
FONT_SIZE = 5.5
FIGURE_FONT_RC = {                        # the Figure 1 font block
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Helvetica Neue", "Liberation Sans", "DejaVu Sans"],
    "mathtext.default": "regular",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
}
COHORTS = ["TW", "TCGA", "Mutographs"]
COHORT_COLOURS = {"TW": "#2B7CD7", "TCGA": "#1B946A", "Mutographs": "#AC6009"}
COHORT_SHORT = {"TW": "TW", "TCGA": "TCGA", "Mutographs": "Mut"}
ALL_COLOUR = "#5F6670"                    # all cohorts together
TERT_GROUPS = ["TERT wild type", "TERT mutant"]
TERT_COLOURS = {"TERT wild type": "#9AA0A6", "TERT mutant": "#00798C"}       # as in Figure 3 by TERT status
TERT_SHORT = {"TERT wild type": "TERT WT", "TERT mutant": "TERT mutant"}
AXIS_LABEL_FONT = 4.6
BRACKET_STEP_PT = 5.0
KEY_X = 0.765                             # left edge of the colour key (figure fraction)


# ====================================================================================
# helpers (as in make_figure3.py)
# ====================================================================================
def tint(colour, white):
    r, g, b = (int(colour[i:i + 2], 16) for i in (1, 3, 5))
    return "#%02X%02X%02X" % tuple(round(v + (255 - v) * white) for v in (r, g, b))


def points_to_axes(ax, points, horizontal=False):
    box = ax.get_position()
    size = box.width * ax.figure.get_figwidth() if horizontal else box.height * ax.figure.get_figheight()
    return points / (size * 72)


def style_axis(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="both", length=2.0, width=0.45, pad=1.5)


def panel_label(ax, letter, title, dx=-24, dy=7, note=None, lift=0.0):
    """`lift`: points the title is moved up; `note`: small grey line under the lifted title."""
    ax.annotate(letter, xy=(0, 1), xycoords="axes fraction", xytext=(dx, dy + lift), textcoords="offset points",
                fontsize=8.5, fontweight="bold", ha="left", va="bottom", annotation_clip=False)
    ax.annotate(title, xy=(0, 1), xycoords="axes fraction", xytext=(dx + 9, dy + 0.8 + lift), textcoords="offset points",
                fontsize=6.2, ha="left", va="bottom", annotation_clip=False)
    if note:
        ax.annotate(note, xy=(0, 1), xycoords="axes fraction", xytext=(dx + 9, dy + 0.8), textcoords="offset points",
                    fontsize=4.7, color="#555555", ha="left", va="bottom", annotation_clip=False)


def under(ax, x, text, points, fontsize=4.5, rotation=0, colour="#222222", weight="normal", ha="center"):
    """Text under the x axis, `points` below it."""
    ax.text(x, -points_to_axes(ax, points), text, transform=blended_transform_factory(ax.transData, ax.transAxes),
            ha=ha, va="top", fontsize=fontsize, rotation=rotation, color=colour, fontweight=weight, clip_on=False)


def strip(ax, x, width, colour, points=1.6, height=2.2):
    top = -points_to_axes(ax, points)
    h = points_to_axes(ax, height)
    ax.add_patch(Rectangle((x - width / 2, top - h), width, h, facecolor=colour, edgecolor="none", clip_on=False,
                           transform=blended_transform_factory(ax.transData, ax.transAxes)))


def draw_brackets(ax, pairs, base_points=1.5):
    """pairs: (x left, x right, stars). A full line with a short tick down at each end, stars centred
    just above the line."""
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    tick, font = points_to_axes(ax, 1.5), 5.6
    y = 1.0 + points_to_axes(ax, base_points + 1.5)
    for left, right, mark in pairs:
        if not mark:
            continue
        ax.plot([left, left, right, right], [y - tick, y, y, y - tick], transform=transform, color="black",
                linewidth=0.45, clip_on=False, solid_capstyle="butt", solid_joinstyle="miter")
        ax.text((left + right) / 2, y - points_to_axes(ax, 0.30 * font), mark, transform=transform,
                ha="center", va="baseline", fontsize=font, clip_on=False)


def stars(p):
    if p is None or not np.isfinite(p):
        return ""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def holm(p_values):
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    adjusted, running = np.empty(len(p)), 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(p) - rank) * p[i]))
        adjusted[i] = running
    return adjusted


def exact_ci(k, n, level=0.95):
    if n == 0:
        return np.nan, np.nan
    a = (1 - level) / 2
    return (0.0 if k == 0 else beta.ppf(a, k, n - k + 1)), (1.0 if k == n else beta.ppf(1 - a, k + 1, n - k))


# Firth logistic regression and the design matrix
def firth_fit(x, y, fixed=None):
    """Firth logistic regression (Jeffreys-prior penalty). `fixed`: index of a coefficient held at 0
    (the null model of the likelihood-ratio test; the penalty still uses the whole design, as logistf
    does). Returns coefficients, penalised log likelihood, information matrix, converged."""
    n_terms = x.shape[1]
    free = [i for i in range(n_terms) if i != fixed]

    def state(beta):
        p = 1.0 / (1.0 + np.exp(-np.clip(x @ beta, -30, 30)))
        w = p * (1 - p)
        information = x.T @ (x * w[:, None])
        sign, log_det = np.linalg.slogdet(information)
        if sign <= 0:
            raise np.linalg.LinAlgError("information matrix is singular")
        return p, w, information, float(np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)) + 0.5 * log_det)

    beta = np.zeros(n_terms)
    p, w, information, log_lik = state(beta)
    for _ in range(1000):
        hat = w * np.einsum("ij,jk,ik->i", x, np.linalg.inv(information), x)
        score = x.T @ (y - p + hat * (0.5 - p))
        step = np.zeros(n_terms)
        step[free] = np.linalg.solve(information[np.ix_(free, free)], score[free])
        if np.abs(step).max() > 5:
            step *= 5 / np.abs(step).max()
        new = None
        for _halving in range(40):
            try:
                new = state(beta + step)
            except np.linalg.LinAlgError:
                new = None
            if new is not None and new[3] >= log_lik - 1e-10:
                break
            step = step / 2
            new = None
        if new is None:
            return beta, log_lik, information, False
        beta = beta + step
        gain = new[3] - log_lik
        p, w, information, log_lik = new
        if np.abs(step).max() < 1e-8 and abs(gain) < 1e-10:
            return beta, log_lik, information, True
    return beta, log_lik, information, False


def design(frame, terms):
    """Intercept, the `terms` [(name, values)], then the Figure 2 covariates in the order of
    oncoplot_one_hit.build_adjusted_design_matrix. A column is added only if the matrix keeps full
    rank. Returns the matrix, the column names and the names left out."""
    columns, names, left_out = [np.ones(len(frame))], ["intercept"], []

    def add(name, values):
        proposed = np.column_stack(columns + [np.asarray(values, float)])
        if np.linalg.matrix_rank(proposed) == proposed.shape[1]:
            columns.append(np.asarray(values, float))
            names.append(name)
        else:
            left_out.append(name)

    for name, values in terms:
        add(name, values)
    for column in CONTINUOUS_COVARIATES:
        values = frame[column].to_numpy(float)
        sd = float(np.std(values))
        if sd > 0:
            add(column, (values - float(np.mean(values))) / sd)
        else:
            left_out.append(column)
    add("Sex", frame["Sex"].eq("Female"))
    for column, levels in CATEGORICAL_COVARIATES:
        unexpected = sorted(set(frame[column].astype(str)) - set(levels))
        if unexpected:
            sys.exit(f"ERROR: unexpected {column} value(s) in {INPUT['covariates']}: {unexpected}")
        observed = [level for level in levels if frame[column].eq(level).any()]
        for level in observed[1:]:
            add(f"{column}={level}", frame[column].eq(level))
    return np.column_stack(columns), names, left_out


def adjusted_test(frame, column):
    """TERT mutant against wild type for one yes / no mechanism: Firth logistic regression of the
    mechanism on TERT status, cohort and the Figure 2 covariates; penalised likelihood-ratio P.
    Returns log odds ratio, SE, P, tumours in the model and a note."""
    y = frame[column].to_numpy(float)
    if not 0 < y.sum() < len(y):
        return np.nan, np.nan, np.nan, len(frame), "no events or only events"
    terms = [("TERT", frame["TERT_status"] == TERT_GROUPS[1])] + [(f"cohort={c}", frame["cohort"] == c) for c in COHORTS[1:]]
    x, names, left_out = design(frame, terms)
    note = "left out (not identifiable): " + ", ".join(left_out) if left_out else ""
    if "TERT" not in names:
        return np.nan, np.nan, np.nan, len(frame), note
    try:
        beta_hat, ll_full, information, ok = firth_fit(x, y)
        i = names.index("TERT")
        _, ll_null, _, ok_null = firth_fit(x, y, fixed=i)
    except (np.linalg.LinAlgError, FloatingPointError, ValueError) as error:
        return np.nan, np.nan, np.nan, len(frame), (note + "; " if note else "") + f"model failure: {type(error).__name__}"
    if not (ok and ok_null):
        return np.nan, np.nan, np.nan, len(frame), (note + "; " if note else "") + "model failure: not converged"
    se = float(np.sqrt(np.linalg.inv(information)[i, i]))
    return float(beta_hat[i]), se, float(chi2.sf(max(0.0, 2.0 * (ll_full - ll_null)), 1)), len(frame), note


def p_text(p):
    return f"{p:.2g}" if p >= 0.001 else f"{p:.1e}".replace("e-0", "e-")


# ====================================================================================
def main() -> int:
    print("INPUT:")
    absent = []
    for key, path in INPUT.items():
        print(f"  {key:<12} {path}")
        if not path.is_file():
            absent.append(str(path))
    if absent:
        sys.exit("ERROR: input file(s) not found (run `python3 alt_telomere_mechanisms.py call` first):\n  "
                 + "\n  ".join(absent))
    warnings = []

    def warn(text):
        warnings.append(text)
        print("WARNING: " + text)

    for folder in FONT_DIRS:
        if folder.is_dir():
            for path in folder.iterdir():
                if path.suffix.lower() in (".ttf", ".otf"):
                    font_manager.fontManager.addfont(str(path))
    mpl.rcParams.update({**FIGURE_FONT_RC, "font.size": FONT_SIZE, "axes.linewidth": 0.55,
                         "axes.labelsize": FONT_SIZE, "xtick.labelsize": 5.0, "ytick.labelsize": 5.0,
                         "xtick.major.width": 0.45, "ytick.major.width": 0.45, "hatch.linewidth": 0.5})
    font_used = Path(font_manager.findfont(font_manager.FontProperties(family=["sans-serif"]))).name
    print(f"Font used: {font_used}")
    if "arial" not in font_used.lower():
        warn(f"Arial was not found (figure drawn in {font_used}); put the four Arial .ttf files in ../fonts/.")

    # ---------------------------------------------------------------- data
    table = pd.read_csv(INPUT["per_tumour"], sep="\t", dtype=str, keep_default_na=False)
    columns = [c for _, c, _ in MECHANISMS] + [ANY[1]]
    needed = ["patient", "cohort", "TERT_status", "MAF_checked"] + columns
    lacking = [c for c in needed if c not in table.columns]
    if lacking:
        sys.exit(f"ERROR: column(s) not in {INPUT['per_tumour']}: " + ", ".join(lacking))
    table = table[~table["patient"].isin(EXCLUDED)].copy()
    if table["patient"].duplicated().any():
        sys.exit("ERROR: a tumour occurs twice in " + str(INPUT["per_tumour"]))
    for column in columns:
        if not set(table[column]) <= {"True", "False"}:
            sys.exit(f"ERROR: {column} is not True / False in {INPUT['per_tumour']}")
        table[column] = table[column] == "True"
    unknown_cohort = sorted(set(table["cohort"]) - set(COHORTS))
    if unknown_cohort:
        sys.exit("ERROR: unknown cohort(s): " + ", ".join(unknown_cohort))
    not_checked = int((table["MAF_checked"] != "True").sum())
    if not_checked:
        warn(f"mutations (MAF) were not checked in {not_checked} tumour(s): ATRX / DAXX mutations may be missing "
             "(run the `maf` step on TSCC, then `call` again).")
    not_callable = table[~table["TERT_status"].isin(TERT_GROUPS)]
    data = table[table["TERT_status"].isin(TERT_GROUPS)].copy()
    print(f"Tumours: {len(table)}; " + ", ".join(f"{g} {int((data['TERT_status'] == g).sum())}" for g in TERT_GROUPS)
          + f"; hotspot status not callable (left out) {len(not_callable)}")
    covariates = pd.read_csv(INPUT["covariates"], sep="\t", dtype={"patient": str}).set_index("patient")
    lacking = sorted(set(data["patient"]) - set(covariates.index))
    if lacking:
        sys.exit(f"ERROR: tumours without a row in {INPUT['covariates']}: " + ", ".join(lacking))
    data = data.join(covariates[COVARIATE_COLUMNS], on="patient")
    complete = data.dropna(subset=COVARIATE_COLUMNS)
    print(f"Tumours in the adjusted models: {len(complete)} ({len(data) - len(complete)} without a covariate left out)")
    size = {g: int((data["TERT_status"] == g).sum()) for g in TERT_GROUPS}
    if min(size.values()) == 0:
        sys.exit("ERROR: a TERT group has no tumour")
    source = []

    # panel a: counts and tests
    shown = MECHANISMS + [ANY]
    rows_a = []
    for label, column, _ in shown:
        k = {g: int(data.loc[data["TERT_status"] == g, column].sum()) for g in TERT_GROUPS}
        wt, mut = TERT_GROUPS
        p_fisher = fisher_exact([[k[wt], size[wt] - k[wt]], [k[mut], size[mut] - k[mut]]])[1]
        estimate, se, p, n_model, note = adjusted_test(complete, column)
        if not np.isfinite(p):
            warn(f"panel a, {label.replace(chr(10), ' ')}: no adjusted test ({note})")
        rows_a.append({"label": label, "column": column, "k": k, "p": p, "p_fisher": p_fisher, "estimate": estimate,
                       "se": se, "n_model": n_model, "note": note})
    finite = [r for r in rows_a if np.isfinite(r["p"])]
    for r in rows_a:
        r["p_holm"] = np.nan
    for r, q in zip(finite, holm([r["p"] for r in finite])):
        r["p_holm"] = q
    for r in rows_a:
        q = r["p_holm"]
        r["p_holm"] = q
        for g in TERT_GROUPS:
            low, high = exact_ci(r["k"][g], size[g])
            source.append({"panel": "a", "measure": r["label"].replace("\n", " "), "group": g, "tumours": r["k"][g],
                           "n": size[g], "percent": 100 * r["k"][g] / size[g], "ci95_low": 100 * low,
                           "ci95_high": 100 * high, "fisher_p": r["p_fisher"], "adjusted_p": r["p"], "adjusted_p_holm": q,
                           "adjusted_odds_ratio_mutant_vs_WT": np.exp(r["estimate"]),
                           "adjusted_OR_ci95_low": np.exp(r["estimate"] - 1.959964 * r["se"]),
                           "adjusted_OR_ci95_high": np.exp(r["estimate"] + 1.959964 * r["se"]), "n_model": r["n_model"],
                           "detail": r["note"]})
        print(f"  {r['label'].replace(chr(10), ' '):<26} WT {r['k'][TERT_GROUPS[0]]}/{size[TERT_GROUPS[0]]}  "
              f"mutant {r['k'][TERT_GROUPS[1]]}/{size[TERT_GROUPS[1]]}  adjusted P = {p_text(r['p'])}  Holm = {p_text(q)}  "
              f"(Fisher P = {p_text(r['p_fisher'])})")

    # panel b: wild-type tumours by mechanism class (the classes of the `mechanism` column)
    wild = data[data["TERT_status"] == TERT_GROUPS[0]]
    colour_of = {column: colour for _, column, colour in MECHANISMS}
    name_of = {column: label.replace("\n", " ") for label, column, _ in MECHANISMS}
    mechanism_columns = [c for _, c, _ in MECHANISMS]

    def klass(row):
        return tuple(c for c in mechanism_columns if row[c])
    wild_class = wild.apply(klass, axis=1)
    classes = sorted(set(wild_class) - {()}, key=lambda t: (len(t), [mechanism_columns.index(c) for c in t]))

    # ---------------------------------------------------------------- figure
    fig = plt.figure(figsize=(FIGURE_WIDTH_IN, FIGURE_HEIGHT_IN))
    ax_a = fig.add_axes([0.065, 0.625, 0.420, 0.270])
    ax_b = fig.add_axes([0.570, 0.625, 0.135, 0.270])
    ax_c = fig.add_axes([0.135, 0.185, 0.590, 0.265])

    # ---- a
    panel_label(ax_a, "a", "Other routes to telomere maintenance by TERT promoter status", note=ADJUSTED_NOTE, lift=NOTE_LINE_PT)
    width, gap, brackets = 0.36, 0.04, []
    top = 0.0
    for i, r in enumerate(rows_a):
        xs = [i - width / 2 - gap / 2, i + width / 2 + gap / 2]
        for x, g in zip(xs, TERT_GROUPS):
            k, n = r["k"][g], size[g]
            low, high = exact_ci(k, n)
            ax_a.bar(x, 100 * k / n, width=width, color=TERT_COLOURS[g], edgecolor="none", zorder=2)
            ax_a.plot([x, x], [100 * low, 100 * high], color="black", linewidth=0.5, zorder=3)
            top = max(top, 100 * high)
            strip(ax_a, x, width, TERT_COLOURS[g])
        under(ax_a, i, r["label"], 5.6, fontsize=AXIS_LABEL_FONT)
        brackets.append((xs[0], xs[1], stars(r["p_holm"] if ADJUST else r["p"])))
    ax_a.axvline(len(MECHANISMS) - 0.5, color="#BBBBBB", linewidth=0.45, linestyle=(0, (2, 2)), zorder=1)
    ax_a.set_xlim(-0.6, len(rows_a) - 0.4)
    ax_a.set_ylim(0, max(5.0, np.ceil(top * 1.3 / 5) * 5))      # head room for the key at the upper right
    ax_a.set_xticks([])
    ax_a.set_ylabel("Tumours (%)")
    ax_a.yaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=6, integer=True))
    style_axis(ax_a)
    draw_brackets(ax_a, brackets)
    ax_a.legend(handles=[Patch(facecolor=TERT_COLOURS[g], edgecolor="none",
                               label=TERT_SHORT[g]) for g in TERT_GROUPS],
                loc="upper right", bbox_to_anchor=(1.0, 1.0), frameon=False, fontsize=4.8, handlelength=1.0,
                handleheight=0.8, borderaxespad=0.0, labelspacing=0.3)

    # ---- b
    panel_label(ax_b, "b", "TERT wild-type tumours by mechanism", dx=-22, lift=NOTE_LINE_PT)
    bars = [(c, wild[wild["cohort"] == c], COHORT_SHORT[c], COHORT_COLOURS[c]) for c in COHORTS]
    bars.append(("All", wild, "All", ALL_COLOUR))
    handles_b = {}
    for x, (name, sub, short, colour) in enumerate(bars):
        n = len(sub)
        strip(ax_b, x, 0.72, colour)
        under(ax_b, x, short, 5.2, fontsize=AXIS_LABEL_FONT)
        under(ax_b, x, str(n), 11.5, fontsize=4.6)
        if n == 0:
            warn(f"panel b: no TERT wild-type tumour in {name}; bar left blank.")
            continue
        sub_class = wild_class.reindex(sub.index)
        bottom = 0.0
        for cl in classes + [()]:
            k = int((sub_class == cl).sum())
            share = 100 * k / n
            label = ((name_of[cl[0]] if len(cl) == 1 else " + ".join(SHORT_NAME[c] for c in cl))
                     if cl else "None identified")
            source.append({"panel": "b", "measure": label, "group": name, "tumours": k, "n": n, "percent": share,
                           "ci95_low": np.nan, "ci95_high": np.nan, "fisher_p": np.nan,
                           "detail": ""})
            if not cl:
                face, hatch, edge = NONE_COLOUR, None, "none"
            else:
                face = colour_of[cl[0]]
                hatch, edge = ("////", colour_of[cl[1]]) if len(cl) > 1 else (None, "none")
            ax_b.bar(x, share, bottom=bottom, width=0.72, color=face, hatch=hatch, edgecolor=edge, linewidth=0.0, zorder=2)
            handles_b.setdefault(label, Patch(facecolor=face, hatch=hatch, edgecolor=edge, linewidth=0.0, label=label))
            if not cl and share >= 12:
                ax_b.text(x, bottom + share / 2, f"{share:.0f}%", ha="center", va="center", fontsize=4.6, color="#333333")
            bottom += share
    under(ax_b, -0.60, "n", 11.5, fontsize=4.6, ha="right")
    ax_b.set_xlim(-0.55, len(bars) - 0.45)
    ax_b.set_ylim(0, 100)
    ax_b.set_xticks([])
    ax_b.set_ylabel("TERT wild-type tumours (%)")
    style_axis(ax_b)

    # ---- c
    panel_label(ax_c, "c", f"Tumours with at least one mechanism (n = {int(data[ANY[1]].sum())})", dx=-62, dy=6)
    with_any = data[data[ANY[1]]].copy()
    with_any["first"] = with_any.apply(lambda row: next((i for i, c in enumerate(mechanism_columns) if row[c]), 99), axis=1)
    with_any["status_rank"] = with_any["TERT_status"].map(TERT_GROUPS.index)
    with_any["cohort_rank"] = with_any["cohort"].map(COHORTS.index)
    with_any = with_any.sort_values(["status_rank", "first", "cohort_rank", "patient"]).reset_index(drop=True)
    n_rows, n_columns = len(MECHANISMS), len(with_any)
    for y, (label, column, colour) in enumerate(MECHANISMS):
        ax_c.text(-0.75, y, label.replace("\n", " "), ha="right", va="center", fontsize=AXIS_LABEL_FONT)
        for x, row in with_any.iterrows():
            ax_c.add_patch(Rectangle((x - 0.44, y - 0.42), 0.88, 0.84, facecolor="#F2F3F5", edgecolor="none", zorder=1))
            if not row[column]:
                continue
            ax_c.add_patch(Rectangle((x - 0.44, y - 0.42), 0.88, 0.84, facecolor=colour, edgecolor="none", zorder=2))
            source.append({"panel": "c", "measure": label.replace("\n", " "), "group": row["TERT_status"], "tumours": 1,
                           "n": np.nan, "percent": np.nan, "ci95_low": np.nan, "ci95_high": np.nan, "fisher_p": np.nan,
                           "detail": f"{row['patient']} ({row['cohort']})"})
    # strips above the tiles: TERT status and cohort
    for y, (name, key, colours) in zip((-1.95, -1.05), (("TERT status", "TERT_status", TERT_COLOURS),
                                                        ("Cohort", "cohort", COHORT_COLOURS))):
        ax_c.text(-0.75, y, name, ha="right", va="center", fontsize=AXIS_LABEL_FONT)
        for x, row in with_any.iterrows():
            ax_c.add_patch(Rectangle((x - 0.44, y - 0.30), 0.88, 0.60, facecolor=colours[row[key]], edgecolor="none"))
    for x, row in with_any.iterrows():
        ax_c.text(x, n_rows - 0.40, row["patient"], rotation=90, ha="center", va="top", fontsize=3.9, color="#222222")
    ax_c.set_xlim(-0.6, n_columns - 0.4)
    ax_c.set_ylim(n_rows - 0.5, -2.4)
    ax_c.axis("off")
    # one colour key for panels b and c, at the right of the figure, in three titled groups
    def key(title, handles, y):
        legend = fig.legend(handles=handles, title=title, loc="upper left", bbox_to_anchor=(KEY_X, y), frameon=False,
                            fontsize=4.8, title_fontsize=4.8, handlelength=1.0, handleheight=0.8, borderaxespad=0.0,
                            labelspacing=0.42)
        legend._legend_box.align = "left"
        legend.get_title().set_fontweight("bold")
    mechanism_handles = [Patch(facecolor=colour, edgecolor="none", label=label.replace("\n", " ")) for label, _, colour in MECHANISMS]
    mechanism_handles += [h for name, h in handles_b.items() if name not in {m.get_label() for m in mechanism_handles}]
    key("Mechanism", mechanism_handles, 0.915)
    key("TERT promoter status",
        [Patch(facecolor=TERT_COLOURS[g], edgecolor="none", label=TERT_SHORT[g]) for g in TERT_GROUPS], 0.655)
    key("Cohort",
        [Patch(facecolor=COHORT_COLOURS[c], edgecolor="none", label=c) for c in COHORTS]
        + [Patch(facecolor=ALL_COLOUR, edgecolor="none", label="All cohorts")], 0.535)

    # ---------------------------------------------------------------- output
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"{OUT_NAME}.{ext}", dpi=450)
    plt.close(fig)
    pd.DataFrame(source).to_csv(OUT_DIR / f"{OUT_NAME}_source_data.tsv", sep="\t", index=False)
    wt, mut = TERT_GROUPS
    star_text = ("Holm-corrected over the five tests shown" if ADJUST else "no multiple-test correction")
    none_all = int((wild_class == ()).sum())
    legend = f"""Alternative telomere maintenance mechanisms in OSCC by TERT promoter status.
Groups: TERT WT, {wt} n = {size[wt]}, {mut} n = {size[mut]} (C228T or C250T; {len(not_callable)} of {len(table)} tumours with a hotspot
status that is not callable are left out).
a, Tumours (%) with each mechanism; lines: exact 95% CI; numbers under the bars: tumours.
TERT rearrangement: Delly breakpoint in TERT or up to 100 kb upstream.
TERT amplification: total copy number > 2 x ploidy + 1 over the whole coding sequence (Figure 2 rule).
TERT on ecDNA: AmpliconSuite. ATRX / DAXX alteration: nonsense, frameshift, splice-site or start-lost
mutation, homozygous deletion, or SV that breaks the gene. Stars: {mut} against {wt}, Firth logistic
regression adjusted for cohort, age, sex, tumour purity, smoking, alcohol, primary site and stage
(penalised likelihood-ratio P; {len(complete)} tumours in the models), {star_text} (* < 0.05, ** < 0.01, *** < 0.001).
Fisher's exact P is kept in the source data table.
b, TERT wild-type tumours of each cohort by mechanism (n under the bars); {none_all} of {len(wild)} ({100 * none_all / len(wild):.0f}%) have none.
c, The {n_columns} tumours with at least one mechanism (columns), with TERT promoter status and cohort.
Numbers and tests: {OUT_NAME}_source_data.tsv.
"""
    if warnings:
        legend += "\nWARNINGS of this run:\n" + "\n".join("  " + w for w in warnings) + "\n"
    (OUT_DIR / f"{OUT_NAME}_legend.txt").write_text(legend)
    print(f"\nWritten to {OUT_DIR}: {OUT_NAME}.pdf, .png, _legend.txt, _source_data.tsv")
    if warnings:
        print(f"{len(warnings)} WARNING(S), see above.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
