#!/usr/bin/env python3
"""Extended Data figures of the Figure 2 block (ED2-A to ED2-F).

Run in this folder:

    python make_EDF2_driver_block.py                    every figure that is implemented
    python make_EDF2_driver_block.py --figures C        one figure (letters A-F)
    python make_EDF2_driver_block.py --refresh-inputs   copy the inputs again from their
                                                        sources (see SOURCES), then draw

All inputs are copies in inputs/ (self-contained folder). After the driver-status tables or
main Figure 2 are run again, run once with
--refresh-inputs: the copies are replaced and every figure is redrawn.

Figures and what they read
--------------------------
C  Driver discovery and hotspots (EDF2C_driver_discovery_hotspots.*)
   a  IntOGen driver calls of the pooled run (343 tumours) and of the three cohort runs;
      genes whose METHODS is only "combination" are not counted as called.
   b  Every called gene: the runs that call it, the tumours with a qualifying event (one hit,
      the calls of main Figure 2) per cohort, and the genes eligible for the frequency
      comparison and the pair tests (altered in >= 5% of all tumours).
   c  TP53, FAT1, CDKN2A and HRAS: position of the mutations that count as a hit in main
      Figure 2 ({gene}_protein_altering of the driver-status tables; HRAS: the activating
      mutations of HRAS_mutation), on the transcript the driver script scores, one row per
      cohort with one y scale per gene. Height = tumours of the cohort with that class of
      mutation at that residue (a tumour counts once per gene, residue and class).
      Ticks on the protein bar: residues of Cancer Hotspots v2 (v2_multi_type_residue.txt).
      Mutations without a residue number in the status table (some splice-site variants) are
      counted in the tumour totals and listed in the statistics table, not drawn.

Outputs per figure: <name>.pdf / .png, <name>_legend.txt, <name>_statistics.csv (every number
drawn), plus the tables named in the legend.

Font: the Figure 1 block (Arial, editable text). Cohort colours and alteration colours are
those of main Figure 2 (--main-style previous).
"""
from __future__ import annotations

import argparse
import os
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
PROJECT = HERE.parents[2]          # project root
LAB = PROJECT.parents[1]           # folder that holds the project folders

# copy in inputs/  ->  source (used only by --refresh-inputs)
SOURCES = {
    "driver_status/TW_TSG_oncogene_status.csv": PROJECT / "Figure2/driver_status/TW_TSG_oncogene_status.csv",
    "driver_status/TCGA_TSG_oncogene_status.csv": PROJECT / "Figure2/driver_status/TCGA_TSG_oncogene_status.csv",
    "driver_status/Mutograph_TSG_oncogene_status.csv": PROJECT / "Figure2/driver_status/Mutograph_TSG_oncogene_status.csv",
    "profile_TW_OSCC.txt": PROJECT / "Figures/inputs/profiles/profile_TW_OSCC.txt",
    "profile_TCGA_OSCC.txt": PROJECT / "Figures/inputs/profiles/profile_TCGA_OSCC.txt",
    "profile_Mutograph_OSCC.txt": PROJECT / "Figures/inputs/profiles/profile_Mutograph_OSCC.txt",
    "OSCC_Figure2.per_sample.tsv": PROJECT / "Figures/modules/driver_landscape/out/OSCC_Figure2.per_sample.tsv",
    "OSCC_Figure2.main.gene_order.tsv": PROJECT / "Figures/modules/driver_landscape/out/OSCC_Figure2.main.gene_order.tsv",
    "OSCC_Figure2.main.panel_b_frequencies.tsv": PROJECT / "Figures/modules/driver_landscape/out/OSCC_Figure2.main.panel_b_frequencies.tsv",
    "v2_multi_type_residue.txt": PROJECT / "Figure2/v2_multi_type_residue.txt",
    "OSCC_Figure2.main.patient_order.tsv": PROJECT / "Figures/modules/driver_landscape/out/OSCC_Figure2.main.patient_order.tsv",
    "ancestry_audit.csv": PROJECT / "Figure1/audit/ancestry_audit.csv",
    "intogen/Pooled_drivers.tsv": PROJECT / "IntoGen/results/drivers.tsv",
    "intogen/TW_drivers.tsv": LAB / "NIH_AHEAD/Final/IntOGen/Cancer/results/drivers.tsv",
    "intogen/TCGA_drivers.tsv": LAB / "OC_OL/TCGA_OSCC/IntOGen/TCGA_OSCC/drivers.tsv",
    "intogen/Mutographs_drivers.tsv": LAB / "OC_OL/Mutographs/IntOGen/results/drivers.tsv",
    "intogen/Pooled_cohorts.tsv": PROJECT / "IntoGen/results/cohorts.tsv",
    "intogen/TW_cohorts.tsv": LAB / "NIH_AHEAD/Final/IntOGen/Cancer/results/cohorts.tsv",
    "intogen/TCGA_cohorts.tsv": LAB / "OC_OL/TCGA_OSCC/IntOGen/TCGA_OSCC/cohorts.tsv",
    "intogen/Mutographs_cohorts.tsv": LAB / "OC_OL/Mutographs/IntOGen/results/cohorts.tsv",
    "oncoplot_one_hit.py": PROJECT / "Figures/modules/driver_landscape/oncoplot_one_hit.py",
    "oncoplot_TSG_oncogene_seperated_ver.py": PROJECT / "Figures/modules/driver_landscape/oncoplot_TSG_oncogene_seperated_ver.py",
}

COHORTS = ["TW", "TCGA", "Mutographs"]
STATUS_FILE = {"TW": "TW", "TCGA": "TCGA", "Mutographs": "Mutograph"}
COLORS = {"Pooled": "#3D3D46", "All": "#3D3D46", "TW": "#2B7CD7", "TCGA": "#1B946A", "Mutographs": "#AC6009"}
# alteration colours of main Figure 2 (oncoplot_one_hit.py, MECHANISM_COLORS)
CLASS_COLORS = {
    "Truncating": "#D55E00", "Missense": "#009E73", "In-frame / other": "#E69F00",
    "Hotspot mutation": "#0072B2",
}
STATUS_CLASS = {"TRUNCATING": "Truncating", "MISSENSE": "Missense", "INFRAME": "In-frame / other",
                "ACTIVATING_MUTATION": "Hotspot mutation"}
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
       "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
       "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}
INK, MUTED, OFF = "#1A1A1A", "#55555C", "#C9C9CE"

FIGURE_FONT_RC = {   # the Figure 1 font block
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Helvetica Neue", "Liberation Sans", "DejaVu Sans"],
    "mathtext.default": "regular",
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
}
BASE_RC = {**FIGURE_FONT_RC, "font.size": 5.5, "axes.linewidth": 0.5, "xtick.major.width": 0.45,
           "ytick.major.width": 0.45, "xtick.major.size": 2, "ytick.major.size": 2}


# ============================================================================ shared helpers
def refresh_inputs() -> None:
    missing = [str(src) for src in SOURCES.values() if not src.exists()]
    if missing:
        raise FileNotFoundError("sources not found:\n  " + "\n  ".join(missing))
    for name, src in SOURCES.items():
        dst = INPUTS / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
    print(f"inputs refreshed: {len(SOURCES)} files copied to {INPUTS}")


def need(name: str) -> Path:
    path = INPUTS / name
    if not path.exists():
        raise FileNotFoundError(f"{path} is missing: run once with --refresh-inputs")
    return path


def setup_fonts() -> None:
    fonts = HERE / "fonts"            # for a machine without Arial: put the .ttf files here
    if fonts.is_dir():
        for path in sorted(fonts.iterdir()):
            if path.suffix.lower() in (".ttf", ".otf"):
                font_manager.fontManager.addfont(str(path))
    plt.rcParams.update(BASE_RC)
    used = Path(font_manager.findfont(plt.rcParams["font.sans-serif"][0], fallback_to_default=True)).name
    print(f"font file used: {used}")
    if "arial" not in used.lower():
        print("WARNING: Arial not found; the figures use a fallback font")


def save(fig, name: str, legend: str, statistics: pd.DataFrame, dpi: int) -> None:
    for ext in ("pdf", "png"):
        fig.savefig(HERE / f"{name}.{ext}", dpi=dpi)
    plt.close(fig)
    (HERE / f"{name}_legend.txt").write_text(legend.strip() + "\n")
    statistics.to_csv(HERE / f"{name}_statistics.csv", index=False)
    print(f"written: {name}.pdf / .png, {name}_legend.txt, {name}_statistics.csv")


def status_table(cohort: str) -> pd.DataFrame:
    return pd.read_csv(need(f"driver_status/{STATUS_FILE[cohort]}_TSG_oncogene_status.csv"), low_memory=False)


def has_entry(series: pd.Series) -> pd.Series:
    return ~series.astype(str).isin([".", "nan", ""])


def panel_letter(fig, letter: str, x: float, y: float) -> None:
    if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1":
        return
    fig.text(x, y, letter, fontsize=9, fontweight="bold", ha="left", va="top")


def join_names(names) -> str:
    names = list(names)
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


# ============================================================================ patients and model
_PATIENTS = {}


def load_patients():
    """The patient table of main Figure 2, built by the Figure 2 module from the copies in inputs/:
    one row per tumour with the covariates and, per gene, __{gene}_summary (one-hit class or
    missing), __{gene}_functional, the evaluability flags and the status-table columns."""
    if _PATIENTS:
        return _PATIENTS["df"], _PATIENTS["roles"], _PATIENTS["genes"], _PATIENTS["module"]
    import importlib.util
    import sys
    spec = importlib.util.spec_from_file_location("oncoplot_one_hit", need("oncoplot_one_hit.py"))
    module = importlib.util.module_from_spec(spec)
    sys.modules["oncoplot_one_hit"] = module
    spec.loader.exec_module(module)
    onco = module.load_oncoplot_module(need("oncoplot_TSG_oncogene_seperated_ver.py"))
    module.bind_oncoplot_names(onco)
    status = {c: need(f"driver_status/{STATUS_FILE[c]}_TSG_oncogene_status.csv") for c in COHORTS}
    profile = {c: need(f"profile_{STATUS_FILE[c]}_OSCC.txt") for c in COHORTS}
    df, roles, genes, audit = module.assemble_one_hit_data(onco, status, profile, 1)
    df = module.add_evaluability_columns(df, roles, audit)
    plt.rcParams.update(BASE_RC)               # the module sets its own rcParams when it is loaded
    order = pd.read_csv(need("OSCC_Figure2.main.gene_order.tsv"), sep="\t")
    if set(order["gene"]) != set(roles):
        raise ValueError("inputs/OSCC_Figure2.main.gene_order.tsv and the status tables list different genes: "
                         "rerun main Figure 2, then --refresh-inputs")
    for gene in order["gene"]:
        n_now = int(df[f"__{gene}_summary"].notna().sum())
        n_main = int(order.set_index("gene").loc[gene, "altered_tumours"])
        if n_now != n_main:
            raise ValueError(f"{gene}: {n_now} altered tumours in the status tables, {n_main} in the main "
                             "Figure 2 tables of inputs/: rerun main Figure 2, then --refresh-inputs")
    _PATIENTS.update(df=df, roles=roles, genes=list(order["gene"]), module=module, order=order)
    return df, roles, _PATIENTS["genes"], module


def eligible_genes():
    load_patients()
    order = _PATIENTS["order"]
    return list(order.loc[order.tested_in_panel_d == 1, "gene"])


def wilson(k: int, n: int):
    if n == 0:
        return np.nan, np.nan
    z = 1.959963984540054
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(0.0, centre - half), min(1.0, centre + half)


def benjamini_hochberg(p_values):
    p = np.asarray(p_values, dtype=float)
    q = np.full(len(p), np.nan)
    ok = np.where(~np.isnan(p))[0]
    if len(ok):
        order = ok[np.argsort(p[ok])]
        ranked = p[order] * len(ok) / np.arange(1, len(ok) + 1)
        q[order] = np.minimum(1.0, np.minimum.accumulate(ranked[::-1])[::-1])
    return q


def standardized(values):
    values = np.asarray(values, dtype=float)
    sd = float(np.std(values))
    return (values - float(np.mean(values))) / sd if sd > 0 else None


def firth_term(module, x: np.ndarray, y: np.ndarray, index: int) -> dict:
    """Firth logistic regression: coefficient `index` with its Wald 95% CI (penalized information
    matrix) and the penalized likelihood-ratio P value (the test of main Figure 2)."""
    out = {"log_or": np.nan, "se": np.nan, "p": np.nan, "converged": 0, "n": int(len(y)), "events": int(y.sum())}
    if not len(y) or not 0 < y.sum() < len(y):
        out["note"] = "no events or only events"
        return out
    try:
        beta, ll_full, ok_full, _ = module.fit_firth_logistic_damped(x, y)
        _, ll_null, ok_null, _ = module.fit_firth_logistic_damped(x, y, fixed_zero_index=index)
        information = module._firth_state(x, y, beta)[0]
        se = float(np.sqrt(np.linalg.inv(information)[index, index]))
    except (np.linalg.LinAlgError, FloatingPointError, ValueError) as error:
        out["note"] = f"model failure: {type(error).__name__}"
        return out
    if not (ok_full and ok_null):
        out["note"] = "model failure: not converged"
        return out
    from math import erfc, sqrt
    out.update(log_or=float(beta[index]), se=se, converged=1,
               p=float(erfc(sqrt(max(0.0, 2.0 * (ll_full - ll_null)) / 2.0))))
    return out


def or_columns(result: dict) -> dict:
    """Odds ratio and CI from firth_term."""
    if not result["converged"]:
        return {"OR": np.nan, "CI_low": np.nan, "CI_high": np.nan}
    return {"OR": float(np.exp(result["log_or"])),
            "CI_low": float(np.exp(result["log_or"] - 1.959964 * result["se"])),
            "CI_high": float(np.exp(result["log_or"] + 1.959964 * result["se"]))}


MODEL_COLUMNS = ["Age", "Sex", "Tumor_purity", "Smoking", "Alcohol", "Primary_site", "Tumor_stage"]
MODEL_TEXT = ("age, sex, tumour purity, ever/never smoking, ever/never drinking, primary site "
              "(buccal / tongue / other) and stage (early / late)")


# ============================================================================ ED2-C
LOLLIPOP_GENES = ["TP53", "FAT1", "CDKN2A", "HRAS"]
UPSET_ORDER = ["Pooled", "TW", "Mutographs", "TCGA"]
RUN_ORDER = ["Pooled", "TW", "TCGA", "Mutographs"]


def intogen_calls():
    """Called genes per run (METHODS other than 'combination' only) and the run sizes."""
    sets, removed, sizes = {}, {}, {}
    for run in RUN_ORDER:
        table = pd.read_csv(need(f"intogen/{run}_drivers.tsv"), sep="\t")
        keep = table[table["METHODS"] != "combination"]
        sets[run] = set(keep["SYMBOL"])
        removed[run] = len(table) - len(keep)
        sizes[run] = int(pd.read_csv(need(f"intogen/{run}_cohorts.tsv"), sep="\t")["SAMPLES"].iloc[0])
    return sets, removed, sizes


def lollipop_events():
    """Mutations that count as a hit in main Figure 2, one row per tumour, gene, residue and class."""
    item_re = re.compile(r"^([A-Z_]+):([A-Za-z_]+):([^:]*):tx=")
    rows, unplaced, sizes, lengths, transcripts, mutated = [], Counter(), {}, {}, {}, {}
    for cohort in COHORTS:
        table = status_table(cohort)
        sizes[cohort] = len(table)
        for gene in LOLLIPOP_GENES:
            column = f"{gene}_protein_altering" if f"{gene}_protein_altering" in table else f"{gene}_mutation"
            intervals = str(table[f"{gene}_CDS_intervals"].iloc[0]).split(",")
            cds = sum(int(b) - int(a) + 1 for a, b in (x.split(":")[1].split("-") for x in intervals))
            if cds % 3:
                raise ValueError(f"{gene}: coding length {cds} is not a multiple of 3")
            if lengths.setdefault(gene, cds // 3) != cds // 3:
                raise ValueError(f"{gene}: the cohorts give different coding lengths")
            transcripts[gene] = str(table[f"{gene}_driver_transcript"].iloc[0])
            mutated[(gene, cohort)] = int(has_entry(table[column]).sum())
            for sample, value in zip(table["sample"], table[column].astype(str)):
                if value in (".", "nan", ""):
                    continue
                for item in value.split("|"):
                    match = item_re.match(item)
                    if not match:
                        raise ValueError(f"unexpected mutation entry in {column}: {item}")
                    kind, _, protein = match.groups()
                    cls = STATUS_CLASS.get(kind, "In-frame / other")
                    residue = re.match(r"p\.([A-Za-z]{3}|[A-Z*])(\d+)", protein)
                    if not residue:
                        unplaced[(gene, cohort)] += 1
                        continue
                    label = AA3.get(residue.group(1), residue.group(1)) + residue.group(2)
                    if "splice" in protein:
                        label = residue.group(2) + " splice"
                    rows.append((cohort, sample, gene, int(residue.group(2)), cls, label))
    events = pd.DataFrame(rows, columns=["cohort", "sample", "gene", "position", "class", "residue"])
    events = events.drop_duplicates(["cohort", "sample", "gene", "position", "class"])
    return events, unplaced, sizes, lengths, transcripts, mutated


def hotspot_residues(gene: str):
    table = pd.read_csv(need("v2_multi_type_residue.txt"), sep="\t", dtype=str)
    points = set()
    for residue in table.loc[table["Hugo_Symbol"] == gene, "Residue"].dropna():
        if not re.fullmatch(r"\d+-\d+", residue):       # ranges are indel hotspots, not single residues
            number = re.search(r"(\d+)", residue)
            if number:
                points.add(int(number.group(1)))
    return sorted(points)


def edc_upset(fig, box, sets):
    left, bottom, width, height = box
    union = sorted(set().union(*sets.values()))
    patterns = defaultdict(list)
    for gene in union:
        patterns[tuple(gene in sets[run] for run in UPSET_ORDER)].append(gene)
    columns = sorted(patterns.items(), key=lambda kv: (-len(kv[1]), -sum(kv[0]), kv[0]))
    n = len(columns)
    longest = max(len(genes) for _, genes in columns)
    label_w = 0.135                      # set names and set-size bars
    line_h = 0.0098                      # one gene name (figure fraction)
    genes_h = longest * line_h + 0.004
    matrix_h = 0.052
    bars_h = height - genes_h - matrix_h - 0.012
    x0, w = left + label_w, width - label_w

    ax_bar = fig.add_axes([x0, bottom + genes_h + matrix_h + 0.006, w, bars_h])
    counts = [len(genes) for _, genes in columns]
    ax_bar.bar(range(n), counts, width=0.62, color=COLORS["Pooled"], lw=0)
    for i, c in enumerate(counts):
        ax_bar.text(i, c + 0.2, str(c), ha="center", va="bottom", fontsize=5.5)
    ax_bar.set_xlim(-0.6, n - 0.4)
    ax_bar.set_ylim(0, max(counts) * 1.18)
    ax_bar.set_xticks([])
    ax_bar.set_ylabel("Driver genes", labelpad=2)
    for side in ("top", "right"):
        ax_bar.spines[side].set_visible(False)

    ax_m = fig.add_axes([x0, bottom + genes_h, w, matrix_h], sharex=ax_bar)
    for r, run in enumerate(UPSET_ORDER):
        y = len(UPSET_ORDER) - 1 - r
        ax_m.add_patch(Rectangle((-0.6, y - 0.5), n + 0.2, 1, color=COLORS[run], alpha=0.10, lw=0))
        for i, (pattern, _) in enumerate(columns):
            ax_m.scatter(i, y, s=17 if pattern[r] else 6, color=COLORS[run] if pattern[r] else OFF, lw=0, zorder=3)
    for i, (pattern, _) in enumerate(columns):
        ys = [len(UPSET_ORDER) - 1 - r for r, on in enumerate(pattern) if on]
        if len(ys) > 1:
            ax_m.plot([i, i], [min(ys), max(ys)], color=COLORS["Pooled"], lw=0.8, zorder=2)
    ax_m.set_ylim(-0.5, len(UPSET_ORDER) - 0.5)
    ax_m.axis("off")

    ax_s = fig.add_axes([left + 0.066, bottom + genes_h, label_w - 0.070, matrix_h])
    for r, run in enumerate(UPSET_ORDER):
        y = len(UPSET_ORDER) - 1 - r
        ax_s.barh(y, len(sets[run]), height=0.62, color=COLORS[run], lw=0)
        ax_s.text(len(sets[run]) + 1.5, y, str(len(sets[run])), ha="right", va="center", fontsize=5.2)
        fig.text(left + 0.062, bottom + genes_h + matrix_h * (y + 0.5) / len(UPSET_ORDER), run,
                 ha="right", va="center", fontsize=5.5, color=COLORS[run], fontweight="bold")
    ax_s.set_xlim(max(len(s) for s in sets.values()) * 1.30, 0)
    ax_s.set_ylim(-0.5, len(UPSET_ORDER) - 0.5)
    ax_s.axis("off")

    ax_g = fig.add_axes([x0, bottom, w, genes_h], sharex=ax_bar)
    ax_g.set_ylim(longest + 0.2, -0.4)
    for i, (_, genes) in enumerate(columns):
        for j, gene in enumerate(sorted(genes)):
            ax_g.text(i, j + 0.5, gene, ha="center", va="center", fontsize=4.9, fontstyle="italic")
    ax_g.axis("off")
    return [("+".join(run for run, on in zip(UPSET_ORDER, pattern) if on), sorted(genes)) for pattern, genes in columns]


def edc_table(fig, box, sets):
    left, bottom, width, height = box
    order = pd.read_csv(need("OSCC_Figure2.main.gene_order.tsv"), sep="\t")
    freq = pd.read_csv(need("OSCC_Figure2.main.panel_b_frequencies.tsv"), sep="\t").set_index(["gene", "group"])
    scored = list(order["gene"])
    extra_pooled = sorted(g for g in sets["Pooled"] if g not in scored)
    extra_cohort = sorted(g for g in set().union(*sets.values()) if g not in scored and g not in extra_pooled)
    not_called = [g for g in scored if not any(g in s for s in sets.values())]
    if not_called:
        raise ValueError(f"scored genes without an IntOGen call in any run: {not_called}")
    rows = [("header", "Tumour suppressors")] + [("gene", g) for g in order.loc[order.role == "TSG", "gene"]]
    rows += [("header", "Oncogenes")] + [("gene", g) for g in order.loc[order.role != "TSG", "gene"]]
    rows += [("header", "Called, not scored")] + [("unscored", g) for g in extra_pooled + extra_cohort]
    eligible = set(order.loc[order.tested_in_panel_d == 1, "gene"])

    ax = fig.add_axes([left, bottom, width, height])
    gene_x = 2.25
    dot_x = {"Pooled": 2.75, "TW": 3.35, "TCGA": 3.95, "Mutographs": 4.55}
    cell_w = 1.55
    cell_x = {"TW": 5.15, "TCGA": 5.15 + cell_w, "Mutographs": 5.15 + 2 * cell_w, "All": 5.15 + 3 * cell_w + 0.12}
    elig_x = cell_x["All"] + cell_w + 0.42
    ax.set_xlim(0, elig_x + 0.45)
    top = 6.3                             # header rows: run names (vertical) under "IntOGen call"
    ax.set_ylim(len(rows) + 0.1, -top)

    for run, x in dot_x.items():
        ax.text(x, -0.25, run, rotation=90, ha="center", va="bottom", fontsize=5.3, color=COLORS[run], fontweight="bold")
    dots_mid = np.mean(list(dot_x.values()))
    ax.text(dots_mid, -top + 0.05, "IntOGen call", ha="center", va="top", fontsize=5.5)
    ax.plot([dot_x["Pooled"] - 0.25, dot_x["Mutographs"] + 0.25], [-top + 0.95] * 2, color=COLORS["Pooled"], lw=0.4)
    for group, x in cell_x.items():
        ax.text(x + cell_w / 2, -0.25, group, ha="center", va="bottom", fontsize=5.3, color=COLORS[group], fontweight="bold")
    ax.plot([cell_x["TW"] + 0.05, cell_x["All"] + cell_w - 0.05], [-1.15] * 2, color=COLORS["Pooled"], lw=0.4)
    ax.text((cell_x["TW"] + cell_x["All"] + cell_w) / 2, -1.3, "Tumours with a qualifying event, n (%)",
            ha="center", va="bottom", fontsize=5.5)
    ax.text(elig_x, -0.25, "≥ 5%", ha="center", va="bottom", fontsize=5.3, fontweight="bold")

    records = []
    for y, (kind, name) in enumerate(rows):
        yc = y + 0.5
        if kind == "header":
            ax.text(0.02, yc + 0.08, name, ha="left", va="center", fontsize=5.3, fontweight="bold")
            ax.plot([0.02, elig_x + 0.4], [y + 0.97] * 2, color=COLORS["Pooled"], lw=0.4)
            continue
        ax.text(gene_x, yc, name, ha="right", va="center", fontsize=5.3, fontstyle="italic")
        for run, x in dot_x.items():
            on = name in sets[run]
            ax.scatter(x, yc, s=13 if on else 3, color=COLORS[run] if on else OFF, lw=0)
        record = {"panel": "b", "gene": name, "scored": int(kind == "gene"),
                  **{f"intogen_{run}": int(name in sets[run]) for run in dot_x}}
        if kind == "gene":
            record["role"] = order.set_index("gene").loc[name, "role"]
            for group, x in cell_x.items():
                row = freq.loc[(name, group)]
                pct = float(row["percent_altered"])
                alpha = 0.10 + 0.80 * min(pct, 80) / 80
                ax.add_patch(Rectangle((x + 0.03, y + 0.06), cell_w - 0.06, 0.88, color=COLORS[group], alpha=alpha, lw=0))
                ax.text(x + cell_w / 2, yc, f"{int(row['n_altered'])} ({pct:.0f})", ha="center", va="center",
                        fontsize=4.9, color="white" if alpha > 0.55 else INK)
                record[f"n_altered_{group}"] = int(row["n_altered"])
                record[f"n_evaluable_{group}"] = int(row["n_evaluable"])
                record[f"percent_altered_{group}"] = round(pct, 2)
            on = name in eligible
            ax.scatter(elig_x, yc, s=15 if on else 3, marker="s" if on else "o", color=INK if on else OFF, lw=0)
            record["eligible_5pct"] = int(on)
        else:
            x_a, x_b = cell_x["TW"], cell_x["All"] + cell_w
            ax.add_patch(Rectangle((x_a + 0.03, y + 0.06), x_b - x_a - 0.06, 0.88, color="#EFEFF1", lw=0))
            reason = "in the pooled list, not scored" if name in sets["Pooled"] else "cohort run only, not in the pooled list"
            ax.text((x_a + x_b) / 2, yc, reason, ha="center", va="center", fontsize=4.8, color=MUTED)
            record["not_scored_reason"] = reason
        records.append(record)
    ax.axis("off")
    return pd.DataFrame(records)


def edc_lollipops(fig, box, events, unplaced, sizes, lengths, transcripts, mutated):
    left, bottom, width, height = box
    ncol, gap_x, gap_y = 2, 0.065, 0.030
    block_w = (width - gap_x) / ncol
    block_h = (height - gap_y) / 2
    title_h, bar_h, bar_gap = 0.016, 0.013, 0.014
    row_h = (block_h - title_h - bar_h - bar_gap) / 3
    HEADROOM = 1.60        # the cohort name and the tumour count sit above the tallest lollipop
    summary = []
    for index, gene in enumerate(LOLLIPOP_GENES):
        bx = left + (index % ncol) * (block_w + gap_x)
        by = bottom + (1 - index // ncol) * (block_h + gap_y)
        length = lengths[gene]
        sub = events[events.gene == gene]
        counts = (sub.groupby(["cohort", "position", "class"])
                  .agg(n=("sample", "nunique"), residue=("residue", "first")).reset_index())
        ymax = max(2, int(counts["n"].max()))
        fig.text(bx, by + block_h - 0.002, gene, fontsize=6.5, fontstyle="italic", fontweight="bold", ha="left", va="top")
        fig.text(bx + block_w, by + block_h - 0.003, f"{transcripts[gene]}, {length:,} aa",
                 fontsize=5, ha="right", va="top", color=MUTED)
        for r, cohort in enumerate(COHORTS):
            ax = fig.add_axes([bx, by + bar_h + bar_gap + (2 - r) * row_h, block_w, row_h * 0.90])
            ax.set_facecolor(matplotlib.colors.to_rgba(COLORS[cohort], 0.07))
            rows = counts[counts.cohort == cohort].sort_values("n")
            ax.vlines(rows["position"], 0, rows["n"], color="#8E8E96", lw=0.4, zorder=2)
            ax.scatter(rows["position"], rows["n"], s=7, c=[CLASS_COLORS[c] for c in rows["class"]],
                       lw=0.2, edgecolor="white", zorder=3)
            per_pos = rows.groupby("position").agg(n=("n", "max"), residue=("residue", "first")).reset_index()
            labelled = per_pos[per_pos.n >= max(3, 0.34 * ymax)].sort_values("n", ascending=False).head(4)
            labelled = labelled.sort_values("position").reset_index(drop=True)
            for k, item in labelled.iterrows():
                to_left = item["position"] > 0.85 * length
                if k + 1 < len(labelled) and labelled.loc[k + 1, "position"] - item["position"] < 0.09 * length:
                    to_left = True      # the next label sits close on the right
                if to_left and item["position"] < 0.06 * length:
                    # no room on the left of a residue at the start of the protein: write it above
                    ax.text(item["position"], item["n"] + 0.07 * ymax, item["residue"], ha="center", va="bottom", fontsize=4.6)
                    continue
                ax.text(item["position"] + (-0.012 if to_left else 0.012) * length, item["n"], item["residue"],
                        ha="right" if to_left else "left", va="center", fontsize=4.6)
            n_mut = mutated[(gene, cohort)]
            ax.text(0.008, 0.965, cohort, transform=ax.transAxes, ha="left", va="top", fontsize=5.5,
                    fontweight="bold", color=COLORS[cohort])
            ax.text(0.992, 0.965, f"{n_mut}/{sizes[cohort]} tumours ({100 * n_mut / sizes[cohort]:.0f}%)",
                    transform=ax.transAxes, ha="right", va="top", fontsize=5, color=COLORS[cohort])
            ax.set_xlim(-0.012 * length, 1.012 * length)
            ax.set_ylim(0, ymax * HEADROOM)
            ax.set_yticks(sorted({0, ymax // 2, ymax}) if ymax >= 4 else [0, ymax])
            ax.tick_params(axis="x", bottom=False, labelbottom=False)
            ax.tick_params(axis="y", pad=1.5, labelsize=5)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            if r == 1:
                ax.set_ylabel("Tumours", labelpad=2, fontsize=5.5)
            for _, item in rows.iterrows():
                summary.append({"panel": "c", "gene": gene, "cohort": cohort, "transcript": transcripts[gene],
                                "protein_length": length, "position": int(item["position"]),
                                "residue": item["residue"], "class": item["class"], "tumours": int(item["n"])})
            summary.append({"panel": "c_total", "gene": gene, "cohort": cohort, "transcript": transcripts[gene],
                            "protein_length": length, "tumours_in_cohort": sizes[cohort], "tumours_mutated": n_mut,
                            "mutations_without_residue_number": unplaced.get((gene, cohort), 0)})
        # protein bar: curated hotspot residues above the bar, position axis below
        axp = fig.add_axes([bx, by + 0.010, block_w, bar_h])
        axp.add_patch(Rectangle((1, 0.0), length - 1, 0.50, color="#C9CCD6", lw=0))
        if gene == "TP53":
            axp.add_patch(Rectangle((100, 0.0), 188, 0.50, color="#7C8399", lw=0))
            axp.text(194, 0.25, "DNA-binding domain (residues 100–288)", ha="center", va="center",
                     fontsize=4.4, color="white")
        axp.vlines(hotspot_residues(gene), 0.60, 1.0, color=INK, lw=0.35)
        axp.set_xlim(-0.012 * length, 1.012 * length)
        axp.set_ylim(0, 1)
        axp.set_yticks([])
        step = next(s for s in (25, 50, 100, 250, 500, 1000) if length / s <= 6)
        ticks = [1] + list(range(step, length, step))
        if length - ticks[-1] < 0.45 * step:
            ticks = ticks[:-1]
        axp.set_xticks(ticks + [length])
        axp.tick_params(axis="x", pad=1, labelsize=5, length=1.5)
        for side in ("top", "right", "left", "bottom"):
            axp.spines[side].set_visible(False)
    return pd.DataFrame(summary)


def figure_c(dpi: int) -> None:
    name = "EDF2C_driver_discovery_hotspots"
    sets, removed, run_sizes = intogen_calls()
    events, unplaced, sizes, lengths, transcripts, mutated = lollipop_events()
    for cohort in COHORTS:
        if run_sizes[cohort] != sizes[cohort]:
            raise ValueError(f"{cohort}: IntOGen run has {run_sizes[cohort]} tumours, the status table {sizes[cohort]}")
    fig = plt.figure(figsize=(7.2, 9.0))
    top_bottom, top_h = 0.545, 0.415
    upset = edc_upset(fig, (0.012, top_bottom, 0.50, top_h), sets)
    table = edc_table(fig, (0.555, top_bottom - 0.004, 0.437, top_h + 0.036), sets)
    lolli = edc_lollipops(fig, (0.060, 0.048, 0.925, 0.452), events, unplaced, sizes, lengths, transcripts, mutated)
    panel_letter(fig, "a", 0.008, 0.992)
    panel_letter(fig, "b", 0.540, 0.992)
    panel_letter(fig, "c", 0.008, 0.512)
    handles = [plt.Line2D([], [], marker="o", ls="", ms=3.2, color=c, label=k) for k, c in CLASS_COLORS.items()]
    handles.append(plt.Line2D([], [], marker="|", ls="", ms=4.5, mew=0.5, color=INK, label="Cancer Hotspots v2 residue"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.52, 0.004), ncol=5, frameon=False,
               fontsize=5.5, handletextpad=0.3, columnspacing=1.4)
    fig.text(0.52, 0.027, "Amino-acid position", ha="center", va="bottom", fontsize=5.5)

    scored = table[table.scored == 1]
    eligible = scored[scored.eligible_5pct == 1]
    pooled_only = eligible[(eligible[["intogen_TW", "intogen_TCGA", "intogen_Mutographs"]].sum(axis=1) == 0)]
    all_runs = next(genes for label, genes in upset if label == "+".join(UPSET_ORDER))
    cohort_only = sorted(set().union(*(sets[c] for c in COHORTS)) - sets["Pooled"])
    not_scored_pooled = sorted(table[(table.scored == 0) & (table.intogen_Pooled == 1)].gene)
    totals = lolli[lolli.panel == "c_total"]
    n_unplaced = int(totals["mutations_without_residue_number"].sum())
    unplaced_text = "; ".join(f"{g} {c} {n}" for (g, c), n in sorted(unplaced.items()))
    legend = f"""
Extended Data Fig. 2C (Figure 2 block) | Driver discovery and hotspots.

a, Driver genes called by IntOGen in the pooled run ({run_sizes['Pooled']} tumours; {len(sets['Pooled'])} genes) and in the runs of each cohort (TW, {run_sizes['TW']} tumours, {len(sets['TW'])} genes; TCGA, {run_sizes['TCGA']}, {len(sets['TCGA'])}; Mutographs, {run_sizes['Mutographs']}, {len(sets['Mutographs'])}). Bars, number of genes in each combination of runs (filled circles), with the genes listed below. Genes significant only in the combined q value (IntOGen METHODS "combination") are not counted as called (pooled {removed['Pooled']}, TW {removed['TW']}, TCGA {removed['TCGA']}, Mutographs {removed['Mutographs']}). {len(all_runs)} genes are called in all four runs ({join_names(all_runs)}).
b, The same genes against the driver calls of Fig. 2. Circles, IntOGen call in each run. Shaded cells, tumours with at least one qualifying event in the gene (one hit, as in Fig. 2a,b), n (%) of the cohort; a darker cell is a higher percentage. Squares, genes altered in at least 5% of all tumours, which enter the frequency comparison and the pair tests: {len(eligible)} of the {len(scored)} scored genes. {len(pooled_only)} of these are called only in the pooled run ({join_names(pooled_only.gene)}). {join_names(not_scored_pooled)} are in the pooled list but are not scored; {join_names(cohort_only)} are called only in the TW run and are not in the pooled list. The reconciliation of the driver list, including FAT4, is in Supplementary Table 4.
c, Position of the mutations in TP53, FAT1, CDKN2A and HRAS that count as an event in Fig. 2, on the transcript used for scoring (given above each gene), by cohort. Height, number of tumours of the cohort with that class of mutation at that residue; the y axis is the same for the three cohorts of a gene. For HRAS only activating hotspot mutations are scored. Numbers at the right, tumours with a mutation / tumours in the cohort. Labels, residues mutated in at least three tumours of the cohort (at most four per row). Ticks above the protein bar, residues listed in Cancer Hotspots v2; the dark segment of TP53 marks residues 100–288, in which missense and in-frame mutations qualify as driver mutations. {n_unplaced} splice-site mutations have no residue number and are counted in the tumour totals but not drawn ({unplaced_text}).
"""
    statistics = pd.concat([
        pd.DataFrame([{"panel": "a", "runs": label, "n_genes": len(genes), "genes": ";".join(genes)} for label, genes in upset]),
        pd.DataFrame([{"panel": "a_run", "runs": run, "tumours_in_run": run_sizes[run], "n_genes": len(sets[run]),
                       "combination_only_removed": removed[run]} for run in RUN_ORDER]),
        table, lolli], ignore_index=True)
    save(fig, name, legend, statistics, dpi)
    print(f"  ED2-C: called {dict((k, len(v)) for k, v in sets.items())}; eligible {len(eligible)} of {len(scored)} scored; "
          f"pooled-only eligible: {list(pooled_only.gene)}; mutations not drawn: {n_unplaced}")


# ============================================================================ oncoprint (ED2-A, ED2-B)
CELL_BACKGROUND = "#EFEFEF"
ROLE_GAP = 0.55          # empty rows between tumour suppressors and oncogenes
BLOCK_GAP = 3            # empty tumour columns between two blocks
GROUPS = ["TW chewers", "TW never-chewers", "TCGA", "Mutographs"]
GROUP_COHORT = {"TW chewers": "TW", "TW never-chewers": "TW", "TCGA": "TCGA", "Mutographs": "Mutographs"}


def gene_rows(genes, roles):
    """y position (row centre) of every gene: tumour suppressors, a gap, oncogenes."""
    y, rows = 0.0, {}
    previous = None
    for gene in genes:
        if previous is not None and roles[gene] != previous:
            y += ROLE_GAP
        rows[gene] = y + 0.5
        y += 1
        previous = roles[gene]
    return rows, y


def memo_sort(frame, genes, altered):
    """Altered tumours first for the first gene, then the second, ...; ties by TMB, then tumour ID."""
    keys = pd.DataFrame({f"k{i}": ~altered[gene].loc[frame.index] for i, gene in enumerate(genes)})
    keys["tmb"] = -frame["TMB"].astype(float)
    keys["id"] = frame["sample"].astype(str)
    return list(keys.sort_values(list(keys.columns)).index)


def draw_oncoprint(fig, box, blocks, genes, roles, cell_class, colours, half_height=None, tracks=(), track_h=0.022,
                   header_h=0.032, stacked_track=None):
    """Tumours in blocks (label, colour, index list) by genes.

    cell_class[gene]   Series (index = tumour) with the class of the cell, missing = no call
    half_height[gene]  boolean Series: the cell is drawn at half height (inferred / uncertain call)
    tracks             (label, Series, colour map) drawn above the genes
    stacked_track      (label, DataFrame of proportions, colour map): one stacked bar per tumour
    Returns (axes of the gene matrix, gene -> row centre, total rows, x position of every tumour)."""
    left, bottom, width, height = box
    rows, n_rows = gene_rows(genes, roles)
    x_of, x = {}, 0
    spans = []
    for label, colour, index in blocks:
        start = x
        for tumour in index:
            x_of[tumour] = x
            x += 1
        spans.append((label, colour, start, x))
        x += BLOCK_GAP
    n_cols = x - BLOCK_GAP
    stacked_h = 2.4 * track_h if stacked_track is not None else 0
    top_h = header_h + 0.006 + len(tracks) * track_h + stacked_h + 0.008
    matrix_h = height - top_h

    ax = fig.add_axes([left, bottom, width, matrix_h])
    for gene in genes:
        yc = rows[gene]
        for _, _, start, end in spans:
            ax.add_patch(Rectangle((start, yc - 0.42), end - start, 0.84, color=CELL_BACKGROUND, lw=0, zorder=1))
        values = cell_class[gene].dropna()
        for tumour, value in values.items():
            if tumour not in x_of:
                continue
            half = bool(half_height is not None and half_height[gene].get(tumour, False))
            ax.add_patch(Rectangle((x_of[tumour], yc - (0.0 if half else 0.42)), 1, 0.42 if half else 0.84,
                                   color=colours[value], lw=0, zorder=2))
    ax.set_xlim(0, n_cols)
    ax.set_ylim(n_rows, 0)
    ax.set_xticks([])
    ax.set_yticks([rows[g] for g in genes])
    ax.set_yticklabels(genes, fontstyle="italic", fontsize=5.5)
    ax.tick_params(axis="y", length=0, pad=2)
    for side in ax.spines.values():
        side.set_visible(False)

    y_top = bottom + matrix_h + 0.008
    for label, series, cmap in reversed(list(tracks)):
        axt = fig.add_axes([left, y_top, width, track_h * 0.80])
        for tumour, value in series.items():
            if tumour in x_of:
                axt.add_patch(Rectangle((x_of[tumour], 0), 1, 1, color=cmap[value], lw=0))
        axt.set_xlim(0, n_cols)
        axt.set_ylim(0, 1)
        axt.axis("off")
        fig.text(left - 0.008, y_top + track_h * 0.40, label, ha="right", va="center", fontsize=5.5)
        y_top += track_h
    if stacked_track is not None:
        label, table, cmap = stacked_track
        axt = fig.add_axes([left, y_top, width, stacked_h * 0.90])
        for tumour, row in table.iterrows():
            if tumour not in x_of:
                continue
            base = 0.0
            for column in table.columns:
                axt.add_patch(Rectangle((x_of[tumour], base), 1, float(row[column]), color=cmap[column], lw=0))
                base += float(row[column])
        axt.set_xlim(0, n_cols)
        axt.set_ylim(0, 1)
        axt.axis("off")
        fig.text(left - 0.008, y_top + stacked_h * 0.45, label, ha="right", va="center", fontsize=5.5, linespacing=0.95)
        y_top += stacked_h
    axh = fig.add_axes([left, y_top + 0.004, width, header_h])
    for label, colour, start, end in spans:
        axh.add_patch(Rectangle((start, 0), end - start, 1, color=colour, lw=0))
        if (end - start) / n_cols > 0.09:
            axh.text((start + end) / 2, 0.47, label, ha="center", va="center", fontsize=5.8, color="white")
        else:
            axh.text((start + end) / 2, 1.12, label, ha="center", va="bottom", fontsize=5.0, color=colour)
    axh.set_xlim(0, n_cols)
    axh.set_ylim(0, 1)
    axh.axis("off")

    # role brackets
    for role, text in (("TSG", "Tumour suppressors"), ("Oncogene", "Oncogenes")):
        ys = [rows[g] for g in genes if roles[g] == role]
        if not ys:
            continue
        y0 = bottom + matrix_h * (1 - (max(ys) + 0.45) / n_rows)
        y1 = bottom + matrix_h * (1 - (min(ys) - 0.45) / n_rows)
        x_line = left - 0.078
        fig.add_artist(plt.Line2D([x_line, x_line], [y0, y1], color=INK, lw=0.6))
        fig.text(x_line - 0.006, (y0 + y1) / 2, f"{text} ({len(ys)})", rotation=90, ha="right", va="center", fontsize=5.5)
    return ax, rows, n_rows, x_of


def aligned_axes(fig, box, n_rows):
    """Axes with the row coordinates of the gene matrix (for panels beside the oncoprint)."""
    ax = fig.add_axes(box)
    ax.set_ylim(n_rows, 0)
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    return ax


def group_of(df, module):
    return pd.Series([module.main_group_label(c, b) for c, b in zip(df["cohort"], df["Betel"])], index=df.index)


def class_legend(fig, anchor, title, classes, colours, labels=None, ncol=3):
    handles = [Rectangle((0, 0), 1, 1, color=colours[c], lw=0) for c in classes]
    legend = fig.legend(handles, [(labels or {}).get(c, c) for c in classes], loc="upper left", bbox_to_anchor=anchor,
                        ncol=ncol, frameon=False, fontsize=5.5, title=title, title_fontsize=5.5, handlelength=0.9,
                        handleheight=0.9, handletextpad=0.5, columnspacing=1.4, labelspacing=0.3, borderaxespad=0)
    legend._legend_box.align = "left"
    return legend


# ============================================================================ ED2-A
FUNCTIONAL_ORDER = ["Loss + Mutation", "Loss + CDS-disrupting SV", "Homozygous deletion", "Partial homozygous deletion",
                    "Germline + Somatic Mutation", "Germline + Loss", "Germline + CDS-disrupting SV",
                    "Hemizygous (X-linked, male)", "Hotspot mutation", "Amplification", "Multiple"]
FUNCTIONAL_LABELS = {
    "Loss + Mutation": "Loss + mutation", "Loss + CDS-disrupting SV": "Loss + coding-disrupting SV",
    "Homozygous deletion": "Homozygous deletion (whole gene)", "Partial homozygous deletion": "Homozygous deletion (partial)",
    "Germline + Somatic Mutation": "Germline + somatic mutation", "Germline + Loss": "Germline + loss",
    "Germline + CDS-disrupting SV": "Germline + coding-disrupting SV",
    "Hemizygous (X-linked, male)": "Hit on the single X copy (male)", "Hotspot mutation": "Hotspot mutation",
    "Amplification": "Amplification", "Multiple": "Hotspot mutation + amplification",
}
LOW_CONFIDENCE = ("INFERRED", "UNCERTAIN")


def functional_calls(df, genes, roles):
    """Functional class per tumour and gene, and whether the call is inferred or uncertain."""
    cls, low = {}, {}
    for gene in genes:
        functional = df[f"__{gene}_functional"].eq(1)
        if roles[gene] == "TSG":
            values = df[f"__{gene}_two_hit"].where(functional)
            label = df[f"__{gene}_confidence"].astype(str).str.split(":").str[0]
            low[gene] = functional & label.isin(LOW_CONFIDENCE)
        else:
            values = df[f"__{gene}_summary"].where(functional)
            low[gene] = pd.Series(False, index=df.index)
        cls[gene] = values.where(values.notna() & ~values.astype(str).isin([".", "nan", "None"]))
        if int(cls[gene].notna().sum()) != int(functional.sum()):
            raise ValueError(f"{gene}: functional calls without a mechanism")
    return cls, low


def figure_a(dpi: int) -> None:
    name = "EDF2A_functional_driver_landscape"
    df, roles, genes, module = load_patients()
    colours = dict(module.BIALLELIC_MECHANISM_COLORS)
    cls, low = functional_calls(df, genes, roles)
    unknown = sorted({v for g in genes for v in cls[g].dropna().unique()} - set(colours))
    if unknown:
        raise ValueError(f"functional classes without a colour: {unknown}")
    order = pd.read_csv(need("OSCC_Figure2.main.patient_order.tsv"), sep="\t")
    by_sample = pd.Series(df.index, index=df["sample"].astype(str))
    if set(order["sample"].astype(str)) != set(by_sample.index):
        raise ValueError("inputs/OSCC_Figure2.main.patient_order.tsv lists other tumours than the status tables")
    blocks = [(f"{c} (n = {int((order.cohort == c).sum())})", COLORS[c],
               list(by_sample.loc[order.loc[order.cohort == c, "sample"].astype(str)])) for c in COHORTS]
    binary = dict(module.MAIN_STYLES["previous"]["binary"])
    sex_colours = dict(module.MAIN_STYLES["previous"]["sex"])
    yes_no = lambda series: series.map({"Ever": "Yes", "Never": "No"}).fillna("Not recorded")
    tracks = [("Sex", df["Sex"].where(df["Sex"].isin(["Male", "Female"]), "Not recorded"), sex_colours),
              ("Smoking", yes_no(df["Smoking"]), binary), ("Alcohol", yes_no(df["Alcohol"]), binary),
              ("Betel quid", yes_no(df["Betel"]), binary)]

    fig = plt.figure(figsize=(7.2, 4.75))
    box = (0.118, 0.150, 0.552, 0.815)
    ax, rows, n_rows, _ = draw_oncoprint(fig, box, blocks, genes, roles, cls, colours, half_height=low, tracks=tracks)
    matrix_bottom, matrix_h = ax.get_position().y0, ax.get_position().height
    fig.text(box[0] - 0.008, ax.get_position().y1 + 0.008 + 4 * 0.022 + 0.004 + 0.016, "Cohort", ha="right", va="center", fontsize=5.5)

    # b, left: functional calls as a percentage of all tumours, by class
    axb = aligned_axes(fig, [0.688, matrix_bottom, 0.118, matrix_h], n_rows)
    records = []
    n_all = len(df)
    for gene in genes:
        counts = cls[gene].value_counts()
        base = 0.0
        for c in FUNCTIONAL_ORDER:
            k = int(counts.get(c, 0))
            if k:
                axb.barh(rows[gene], 100 * k / n_all, left=base, height=0.84, color=colours[c], lw=0)
                base += 100 * k / n_all
        total = int(cls[gene].notna().sum())
        n_low = int(low[gene].sum())
        axb.text(base + 1.2, rows[gene], f"{total} ({100 * total / n_all:.0f}%)", ha="left", va="center", fontsize=5)
        records.append({"panel": "b", "gene": gene, "role": roles[gene], "group": "All", "n": n_all,
                        "n_evaluable": int(df[f"__{gene}_evaluable_functional"].sum()), "n_functional": total,
                        "percent_of_all": round(100 * total / n_all, 2), "n_inferred_or_uncertain": n_low,
                        "n_one_hit": int(df[f"__{gene}_summary"].notna().sum()),
                        **{f"n_{c}": int(counts.get(c, 0)) for c in FUNCTIONAL_ORDER}})
    xmax = max(r["percent_of_all"] for r in records)
    axb.set_xlim(0, xmax * 1.55)
    axb.set_xticks([0, 25, 50])
    axb.xaxis.tick_top()
    axb.xaxis.set_label_position("top")
    axb.set_xlabel(f"Functional alteration\n(% of {n_all})", labelpad=3, fontsize=5.5)
    axb.spines["bottom"].set_visible(False)
    axb.spines["top"].set_visible(True)
    axb.spines["left"].set_visible(True)

    # b, right: percentage in each group (evaluable tumours as denominator)
    groups = group_of(df, module)
    axg = aligned_axes(fig, [0.845, matrix_bottom, 0.150, matrix_h], n_rows)
    axg.spines["bottom"].set_visible(False)
    axg.set_xticks([])
    axg.set_xlim(0, len(GROUPS))
    for i, group in enumerate(GROUPS):
        members = groups.eq(group)
        x_text = 0.845 + 0.150 * (i + 0.5) / len(GROUPS)
        fig.text(x_text, matrix_bottom + matrix_h + 0.006, f"n = {int(members.sum())}", ha="center", va="bottom", fontsize=4.8)
        fig.text(x_text, matrix_bottom + matrix_h + 0.030, group.replace("never-", "never-\n"), rotation=90, ha="center",
                 va="bottom", fontsize=5.3, color=COLORS[GROUP_COHORT[group]], fontweight="bold", linespacing=1.0,
                 multialignment="left")
        for gene in genes:
            evaluable = members & df[f"__{gene}_evaluable_functional"].eq(1)
            k, n = int((evaluable & cls[gene].notna()).sum()), int(evaluable.sum())
            pct = 100 * k / n if n else np.nan
            alpha = 0.06 + 0.84 * min(pct, 80) / 80
            axg.add_patch(Rectangle((i + 0.02, rows[gene] - 0.44), 0.96, 0.88, color=COLORS[GROUP_COHORT[group]], alpha=alpha, lw=0))
            axg.text(i + 0.5, rows[gene], f"{pct:.0f}", ha="center", va="center", fontsize=5,
                     color="white" if alpha > 0.55 else INK)
            records.append({"panel": "b", "gene": gene, "role": roles[gene], "group": group, "n": int(members.sum()),
                            "n_evaluable": n, "n_functional": k, "percent_of_evaluable": round(pct, 2)})
    fig.text(0.845 + 0.075, matrix_bottom - 0.012, "Functional alteration in group (%)", ha="center", va="top", fontsize=5.5)

    present = [c for c in FUNCTIONAL_ORDER if any(int(cls[g].eq(c).sum()) for g in genes)]
    tsg_classes = [c for c in present if c not in ("Hotspot mutation", "Amplification", "Multiple")]
    onc_classes = [c for c in present if c in ("Hotspot mutation", "Amplification", "Multiple")]
    class_legend(fig, (0.012, 0.118), "Tumour suppressor: mechanism of inactivation", tsg_classes, colours, FUNCTIONAL_LABELS, ncol=2)
    class_legend(fig, (0.385, 0.118), "Oncogene: activation", onc_classes, colours, FUNCTIONAL_LABELS, ncol=1)
    axk = fig.add_axes([0.600, 0.030, 0.012, 0.062])
    axk.add_patch(Rectangle((0, 0.56), 1, 0.44, color="#6E6E78", lw=0))
    axk.add_patch(Rectangle((0, 0.0), 1, 0.22, color="#6E6E78", lw=0))
    axk.set_xlim(0, 1); axk.set_ylim(0, 1); axk.axis("off")
    fig.text(0.600, 0.118, "Confidence of the call", fontsize=5.5, ha="left", va="top")
    fig.text(0.617, 0.079, "full cell: observed or confirmed", fontsize=5.5, ha="left", va="center")
    fig.text(0.617, 0.037, "half cell: inferred or uncertain", fontsize=5.5, ha="left", va="center")
    class_legend(fig, (0.815, 0.118), "Smoking, alcohol, betel quid", ["No", "Yes", "Not recorded"], binary,
                 {"No": "Never", "Yes": "Ever", "Not recorded": "NA"}, ncol=3)
    class_legend(fig, (0.815, 0.062), "Sex", ["Male", "Female"], sex_colours, ncol=2)
    panel_letter(fig, "a", 0.006, 0.990)
    panel_letter(fig, "b", 0.676, 0.990)

    table = pd.DataFrame(records)
    all_rows = table[table.group == "All"]
    tsg = all_rows[all_rows.role == "TSG"]
    onc = all_rows[all_rows.role != "TSG"]
    if not (onc.n_functional == onc.n_one_hit).all():
        raise ValueError("oncogene functional and one-hit counts differ: the legend sentence would be wrong")
    n_calls, n_low = int(tsg.n_functional.sum()), int(tsg.n_inferred_or_uncertain.sum())
    x_male = int(tsg["n_Hemizygous (X-linked, male)"].sum())
    germline = int(sum(tsg[f"n_{c}"].sum() for c in FUNCTIONAL_ORDER if c.startswith("Germline")))
    not_evaluable = int((n_all - all_rows.n_evaluable).sum())
    top = tsg.sort_values("n_functional", ascending=False).head(3)
    sizes = groups.value_counts()
    legend = f"""
Extended Data Fig. 2A (Figure 2 block) | Functional driver landscape.

a, The oncoprint of Fig. 2a (same {len(genes)} genes, gene order, tumour order and tracks) with functional alterations in place of single hits. Tumour suppressors ({len(tsg)}): inferred inactivation of both alleles, coloured by the primary mechanism (loss of the other allele with a mutation or with a coding-disrupting structural variant, homozygous deletion of the whole or of part of the coding sequence, combinations with a rare germline truncating variant), or, for the X-linked genes HUWE1 and USP9X in male patients, a hit on the single X copy. Oncogenes ({len(onc)}): hotspot mutation or amplification; activation is the same definition as in Fig. 2a, so the oncogene counts equal the one-hit counts. Full cells, calls that are observed (no copy left) or confirmed by the read counts (mutation on every retained copy); half cells, calls that are inferred or uncertain (allele phase or structural-variant read support not established, or mutation not on every retained copy): {n_low} of {n_calls} tumour-suppressor calls. Tracks as in Fig. 2a (orange, ever; green, never; grey, not recorded); betel-quid chewing was recorded in the TW cohort only.
b, Left, tumours with a functional alteration as a percentage of all {n_all} tumours, by mechanism (number and percentage at the bar); the most frequent are {join_names(f'{r.gene} ({r.n_functional})' for r in top.itertuples())}. Right, percentage in TW chewers (n = {sizes['TW chewers']}), TW never-chewers (n = {sizes['TW never-chewers']}), TCGA (n = {sizes['TCGA']}) and Mutographs (n = {sizes['Mutographs']}), shaded in the cohort colour (full colour at 80% or more). {x_male} calls are hits on the single X copy of a male patient and {germline} involve a germline variant. Gene and tumour combinations that could not be evaluated: {not_evaluable}.
"""
    save(fig, name, legend, table, dpi)
    print(f"  ED2-A: {n_calls} tumour-suppressor functional calls, {n_low} inferred or uncertain, {x_male} X male, {germline} germline")


# ============================================================================ ED2-B
ANCESTRY_ORDER = ["EUR", "AFR", "EAS", "AMR"]
ANCESTRY_NAMES = {"EUR": "European", "AFR": "African", "EAS": "East Asian", "AMR": "Admixed American"}
MIN_ANCESTRY_GROUP = 10        # smaller groups are shown, not summarized with an interval
EUR_HIGH = 0.90                # prespecified threshold of the Figure 1 ancestry analysis


def ancestry_table(df):
    """ADMIXTURE proportions of ancestry_audit.csv, one row per tumour of df."""
    audit = pd.read_csv(need("ancestry_audit.csv"))
    key = lambda values: pd.Series(values).astype(str).str.replace(r"_A$", "", regex=True).to_numpy()
    audit.index = key(audit["patient"])
    if audit.index.duplicated().any():
        raise ValueError("ancestry_audit.csv lists a patient twice")
    ids = key(df["sample"])
    missing = sorted(set(ids) - set(audit.index))
    if missing:
        raise ValueError(f"{len(missing)} tumours without an ancestry result, e.g. {missing[:5]}")
    out = audit.loc[ids, ["EUR_proportion", "AFR_proportion", "EAS_proportion", "AMR_proportion", "assigned", "run"]].copy()
    out.index = df.index
    out.columns = ["EUR", "AFR", "EAS", "AMR", "assigned", "run"]
    if not (out["assigned"] == df["Ancestry"]).all():
        raise ValueError("ancestry_audit.csv and the profile tables give different ancestry groups")
    return out


def figure_b(dpi: int) -> None:
    name = "EDF2B_driver_landscape_by_ancestry"
    full, roles, genes, module = load_patients()
    tested = eligible_genes()
    chewers = full["cohort"].eq("TW") & full["Betel"].eq("Ever")
    unknown_tw = full["cohort"].eq("TW") & ~full["Betel"].isin(["Ever", "Never"])
    if int(unknown_tw.sum()):
        raise ValueError("TW tumours without a recorded chewing status: decide how to treat them")
    df = full[~chewers].copy()
    anc = ancestry_table(df)
    altered = {gene: df[f"__{gene}_summary"].notna() for gene in genes}
    cell = {gene: df[f"__{gene}_summary"] for gene in genes}
    colours = dict(module.MECHANISM_COLORS)
    anc_colours = dict(module.ANCESTRY_COLORS)
    cohort_rank = {c: i for i, c in enumerate(COHORTS)}
    blocks = []
    for group in ANCESTRY_ORDER:
        members = df[df["Ancestry"] == group]
        ordered = []
        for cohort in sorted(members["cohort"].unique(), key=cohort_rank.get):
            ordered += memo_sort(members[members["cohort"] == cohort], genes, altered)
        blocks.append((f"{ANCESTRY_NAMES[group]} (n = {len(members)})" if len(members) > 30 else f"{group}\n{len(members)}",
                       anc_colours[group], ordered))
    fig = plt.figure(figsize=(7.2, 5.0))
    box = (0.118, 0.165, 0.440, 0.795)
    tracks = [("Cohort", df["cohort"], COLORS)]
    ax, rows, n_rows, _ = draw_oncoprint(fig, box, blocks, genes, roles, cell, colours, tracks=tracks,
                                         stacked_track=("Ancestry\nproportions", anc[["EUR", "AFR", "EAS", "AMR"]], anc_colours))
    matrix_bottom, matrix_h = ax.get_position().y0, ax.get_position().height
    fig.text(box[0] - 0.008, matrix_bottom + matrix_h + 0.008 + 0.022 + 2.4 * 0.022 + 0.004 + 0.016, "Ancestry group",
             ha="right", va="center", fontsize=5.5)

    # b: percentage altered with Wilson 95% CI in the groups with enough tumours
    shown = [g for g in ANCESTRY_ORDER if int(df["Ancestry"].eq(g).sum()) >= MIN_ANCESTRY_GROUP]
    high = df["Ancestry"].eq("EUR") & (anc["EUR"] >= EUR_HIGH)
    series = [(g, df["Ancestry"].eq(g), anc_colours[g], "o", 9, ANCESTRY_NAMES[g]) for g in shown]
    series.insert(1, ("EUR_high", high, anc_colours["EUR"], "D", 6, f"European, proportion ≥ {EUR_HIGH:.2f}"))
    offsets = np.linspace(-0.30, 0.30, len(series))
    axb = aligned_axes(fig, [0.585, matrix_bottom, 0.185, matrix_h], n_rows)
    records = []
    for r, gene in enumerate(genes):
        if r % 2 == 0:
            axb.add_patch(Rectangle((0, rows[gene] - 0.5), 100, 1, color="#F3F3F5", lw=0, zorder=0))
        for (key, members, colour, marker, size, label), dy in zip(series, offsets):
            evaluable = members & df[f"__{gene}_evaluable_one_hit"].eq(1)
            k, n = int((evaluable & altered[gene]).sum()), int(evaluable.sum())
            low, high_ci = wilson(k, n)
            y = rows[gene] + dy
            alpha = 0.45 if key == "EUR_high" else 1.0
            axb.plot([100 * low, 100 * high_ci], [y, y], color=colour, lw=0.6, alpha=alpha, solid_capstyle="butt", zorder=2)
            axb.scatter(100 * k / n, y, s=size, marker=marker, color=colour, alpha=alpha, lw=0.25, edgecolor="white", zorder=3)
            records.append({"panel": "b", "gene": gene, "role": roles[gene], "group": label, "n": n, "n_altered": k,
                            "percent": round(100 * k / n, 2), "CI_low": round(100 * low, 2), "CI_high": round(100 * high_ci, 2)})
        for group in ANCESTRY_ORDER:
            if group not in shown:
                evaluable = df["Ancestry"].eq(group) & df[f"__{gene}_evaluable_one_hit"].eq(1)
                records.append({"panel": "b_not_drawn", "gene": gene, "role": roles[gene], "group": ANCESTRY_NAMES[group],
                                "n": int(evaluable.sum()), "n_altered": int((evaluable & altered[gene]).sum())})
    axb.set_xlim(0, 100)
    axb.set_xticks([0, 25, 50, 75, 100])
    axb.set_xlabel("Altered tumours (%)", labelpad=2)
    axb.spines["left"].set_visible(True)
    handles = [plt.Line2D([], [], marker=marker, ls="-", lw=0.6, ms=np.sqrt(size) * 1.1, color=colour,
                          alpha=0.45 if key == "EUR_high" else 1.0, label=f"{label} (n = {int(members.sum())})")
               for key, members, colour, marker, size, label in series]
    axb.legend(handles=handles, loc="lower left", bbox_to_anchor=(-0.02, 1.005), frameon=False, fontsize=5.0,
               handletextpad=0.4, labelspacing=0.25, borderaxespad=0)

    # c: continuous ancestry within TCGA and Mutographs
    west = df[df["cohort"].isin(["TCGA", "Mutographs"])].copy()
    west["AFR10"], west["AMR10"] = anc.loc[west.index, "AFR"] * 10, anc.loc[west.index, "AMR"] * 10
    axc = aligned_axes(fig, [0.800, matrix_bottom, 0.190, matrix_h], n_rows)
    lo, hi = 1 / 4, 4
    terms = [("AFR10", "African proportion", anc_colours["AFR"], -0.17), ("AMR10", "Admixed American proportion", anc_colours["AMR"], 0.17)]
    for r, gene in enumerate(genes):
        if r % 2 == 0:
            axc.add_patch(Rectangle((np.log2(lo), rows[gene] - 0.5), np.log2(hi / lo), 1, color="#F3F3F5", lw=0, zorder=0))
        if gene not in tested:
            continue
        outcome = f"__{gene}_altered01"
        west[outcome] = altered[gene].loc[west.index].astype(int)
        data = west.loc[west[f"__{gene}_evaluable_one_hit"].eq(1), ["cohort", "AFR10", "AMR10", outcome] + MODEL_COLUMNS].dropna()
        x = module.build_adjusted_design_matrix(data, "cohort", "TCGA")
        x = np.column_stack([x, data["AFR10"].to_numpy(dtype=float), data["AMR10"].to_numpy(dtype=float)])
        y = data[outcome].to_numpy(dtype=float)
        for index, (column, label, colour, dy) in zip((x.shape[1] - 2, x.shape[1] - 1), terms):
            result = firth_term(module, x, y, index)
            est = or_columns(result)
            records.append({"panel": "c", "gene": gene, "role": roles[gene], "term": f"{label}, per 0.10", "n": len(data),
                            "n_altered": int(y.sum()), **est, "P": result["p"], "converged": result["converged"],
                            "note": result.get("note", ".")})
            if not result["converged"]:
                continue
            yy = rows[gene] + dy
            axc.plot([np.log2(max(est["CI_low"], lo)), np.log2(min(est["CI_high"], hi))], [yy, yy], color=colour, lw=0.7,
                     solid_capstyle="butt", zorder=2)
            for limit, edge, arrow in ((est["CI_low"], lo, "<"), (est["CI_high"], hi, ">")):
                if (arrow == "<" and limit < lo) or (arrow == ">" and limit > hi):
                    axc.scatter(np.log2(edge), yy, marker=arrow, s=5, color=colour, lw=0, zorder=3)
            axc.scatter(np.log2(min(max(est["OR"], lo), hi)), yy, s=9, color=colour, lw=0.25, edgecolor="white", zorder=4)
    axc.axvline(0, color=INK, lw=0.5, zorder=1)
    axc.set_xlim(np.log2(lo), np.log2(hi))
    axc.set_xticks(np.log2([1 / 4, 1 / 2, 1, 2, 4]))
    axc.set_xticklabels(["1/4", "1/2", "1", "2", "4"])
    axc.set_xlabel("Adjusted odds ratio per 0.10\nancestry proportion (log scale)", labelpad=2, linespacing=1.0)
    handles = [plt.Line2D([], [], marker="o", ls="-", lw=0.7, ms=3.2, color=colour, label=label) for _, label, colour, _ in terms]
    axc.legend(handles=handles, loc="lower left", bbox_to_anchor=(-0.02, 1.005), frameon=False, fontsize=5.0,
               handletextpad=0.4, labelspacing=0.25, borderaxespad=0, title=f"TCGA + Mutographs (n = {len(west)})",
               title_fontsize=5.0)._legend_box.align = "left"

    present = [c for c in module.MECHANISM_COLORS if any(int(cell[g].eq(c).sum()) for g in genes)]
    class_legend(fig, (0.012, 0.092), "Alteration class (one per tumour and gene)", present, colours,
                 getattr(module, "MAIN_ALTERATION_LABELS", {}), ncol=3)
    class_legend(fig, (0.585, 0.092), "Ancestry (group and proportions)", ANCESTRY_ORDER, anc_colours, ANCESTRY_NAMES, ncol=2)
    class_legend(fig, (0.835, 0.092), "Cohort", COHORTS, COLORS, ncol=1)
    panel_letter(fig, "a", 0.006, 0.992)
    panel_letter(fig, "b", 0.574, 0.992)
    panel_letter(fig, "c", 0.790, 0.992)

    table = pd.DataFrame(records)
    sizes = {g: int(df["Ancestry"].eq(g).sum()) for g in ANCESTRY_ORDER}
    by_cohort = pd.crosstab(df["cohort"], df["Ancestry"])
    cohort_text = "; ".join(f"{c}: " + ", ".join(f"{g} {int(by_cohort.loc[c, g])}" for g in ANCESTRY_ORDER if g in by_cohort.columns and by_cohort.loc[c, g])
                            for c in COHORTS if c in by_cohort.index)
    not_shown = [g for g in ANCESTRY_ORDER if g not in shown]
    runs = sorted(anc["run"].unique())
    c_rows = table[table.panel == "c"]
    n_afr10, n_amr10 = int((anc.loc[west.index, "AFR"] > 0.10).sum()), int((anc.loc[west.index, "AMR"] > 0.10).sum())
    n_afr_high = int((anc.loc[west.index, "AFR"] >= EUR_HIGH).sum())
    legend = f"""
Extended Data Fig. 2B (Figure 2 block) | Driver landscape by genetic ancestry, without the TW betel-quid chewers.

a, Oncoprint of the {len(genes)} driver genes (alteration classes and gene order as in Fig. 2a) in the {len(df)} tumours that remain after the {int(chewers.sum())} TW chewers are left out, grouped by genetic ancestry: {", ".join(f"{ANCESTRY_NAMES[g]} (n = {sizes[g]})" for g in ANCESTRY_ORDER)}. Cohorts by group: {cohort_text}. The group is the largest ADMIXTURE component (K = 4, 1000 Genomes reference; Fig. 1 ancestry audit); the track below it shows the four proportions of each tumour. Tumours are sorted by cohort and then by alteration pattern within a group.
b, Percentage of altered tumours with 95% confidence interval (Wilson) in the groups with at least {MIN_ANCESTRY_GROUP} tumours, and in the European tumours with a European proportion of at least {EUR_HIGH:.2f} (n = {int(high.sum())}; threshold of the Fig. 1 audit). {join_names(ANCESTRY_NAMES[g] for g in not_shown) if not_shown else "No group"} (n = {", ".join(str(sizes[g]) for g in not_shown)}) is too small for an interval; its counts are in the statistics table.
c, Ancestry as a continuous variable in TCGA and Mutographs (n = {len(west)}): odds ratio of alteration per 0.10 increase in the African and in the Admixed American proportion (both in one model), for the {len(tested)} genes altered in at least 5% of all tumours, from Firth logistic regression adjusted for cohort, {MODEL_TEXT}; lines, 95% confidence interval (Wald); arrowheads, interval beyond the axis. {n_afr10} of these tumours have an African and {n_amr10} an Admixed American proportion above 0.10; {n_afr_high} have an African proportion of at least {EUR_HIGH:.2f}, too few for a high-confidence African group.
Betel-quid chewing is recorded only in the TW cohort; tumours of TCGA and Mutographs are not assumed to be unexposed. The East Asian group is {int(by_cohort.loc['TW', 'EAS']) if 'TW' in by_cohort.index else 0} TW never-chewers plus {sizes['EAS'] - (int(by_cohort.loc['TW', 'EAS']) if 'TW' in by_cohort.index else 0)} tumours of the other cohorts, so ancestry and cohort cannot be separated for it. Proportions were estimated in separate ADMIXTURE runs ({len(runs)}: {", ".join(runs)}) on different marker panels and are not on one scale. The intervals are wide and the comparisons are descriptive: an interval that includes no difference is not evidence that frequencies are equal. The analysis of ancestry and exposure together is in Fig. 6.
"""
    save(fig, name, legend, table, dpi)
    print(f"  ED2-B: {len(df)} tumours; groups {sizes}; European >= {EUR_HIGH}: {int(high.sum())}; "
          f"continuous models not converged: {int((c_rows.converged == 0).sum())} of {len(c_rows)}")


# ============================================================================ ED2-D
TSG_EVENTS = ["Mutation", "LOH", "Isolated LOH", "Homozygous\ndeletion", "Coding SV", "Germline PTV"]
ONC_EVENTS = ["Hotspot\nmutation", "Amplification"]
MECHANISM_TOKENS = {
    "LOSS_MUTATION": "Loss + Mutation", "LOSS_CDS_DISRUPTING_SV": "Loss + CDS-disrupting SV",
    "HOMDEL_WHOLE_CDS": "Homozygous deletion", "HOMDEL_PARTIAL_CDS": "Partial homozygous deletion",
    "GERMLINE_SOMATIC_MUTATION": "Germline + Somatic Mutation", "GERMLINE_LOSS": "Germline + Loss",
    "GERMLINE_CDS_DISRUPTING_SV": "Germline + CDS-disrupting SV",
    "HEMIZYGOUS_X_MUTATION": "Hemizygous (X-linked, male)", "HEMIZYGOUS_X_COPY_LOSS": "Hemizygous (X-linked, male)",
    "HEMIZYGOUS_X_CDS_DISRUPTING_SV": "Hemizygous (X-linked, male)",
}
TWO_MECHANISMS = "Two mechanisms"
CONFIDENCE_ORDER = ["OBSERVED", "CONFIRMED", "INFERRED", "UNCERTAIN"]
CONFIDENCE_COLORS = {"OBSERVED": "#1F3B57", "CONFIRMED": "#3F7FB5", "INFERRED": "#E9A23B", "UNCERTAIN": "#C8553D"}
CONFIDENCE_LABELS = {"OBSERVED": "Observed (no copy left)", "CONFIRMED": "Confirmed by read counts",
                     "INFERRED": "Inferred (allele not verified)", "UNCERTAIN": "Uncertain"}


def single_events(df, gene, role, module):
    """Event flags per tumour (True / False / missing where the event cannot be assessed)."""
    evaluable = df[f"__{gene}_evaluable_one_hit"].eq(1)
    out = {}
    if role == "TSG":
        mutation = has_entry(df[f"{gene}_mutation"])
        loh = df[f"__{gene}_loh"]                              # missing: not assessed (male X copy, no segment)
        homdel = df[f"__{gene}_homdel_class"].astype(str).isin(["WHOLE", "PARTIAL"])
        sv = df[f"{gene}_SV"].map(lambda value: len(module.parse_strict_svs(value)) > 0)
        germline = has_entry(df[f"{gene}_germline"])
        isolated = loh.eq(1) & ~mutation & ~homdel & ~sv & ~germline
        out["Mutation"] = mutation.where(evaluable)
        out["LOH"] = loh.eq(1).where(loh.notna())
        out["Isolated LOH"] = isolated.where(loh.notna())
        out["Homozygous\ndeletion"] = homdel.where(evaluable)
        out["Coding SV"] = sv.where(evaluable)
        out["Germline PTV"] = germline.where(evaluable)
    else:
        types = df[f"__{gene}_hit_types"].astype(str)
        out["Hotspot\nmutation"] = types.str.contains("Hotspot mutation").where(evaluable)
        out["Amplification"] = types.str.contains("Amplification").where(evaluable)
    return out


def call_mechanisms(evidence: str):
    return [MECHANISM_TOKENS[token] for token in str(evidence).split("|") if token in MECHANISM_TOKENS]


def figure_d(dpi: int) -> None:
    name = "EDF2D_individual_events_composite_calls"
    df, roles, genes, module = load_patients()
    tested = eligible_genes()
    tsg = [g for g in tested if roles[g] == "TSG"]
    onc = [g for g in tested if roles[g] != "TSG"]
    groups = group_of(df, module)
    colours = dict(module.BIALLELIC_MECHANISM_COLORS)
    colours[TWO_MECHANISMS] = "#7B3294"
    rows, n_rows = gene_rows(tsg + onc, roles)
    records = []

    fig = plt.figure(figsize=(7.2, 5.1))
    bottom, top = 0.120, 0.826
    left, width = 0.092, 0.590
    ax = fig.add_axes([left, bottom, width, top - bottom])
    block = len(GROUPS) + 0.35                       # four cells and a gap
    ax.set_xlim(0, len(TSG_EVENTS) * block - 0.35)
    ax.set_ylim(n_rows, 0)
    for gene in tsg + onc:
        events = single_events(df, gene, roles[gene], module)
        names = TSG_EVENTS if roles[gene] == "TSG" else ONC_EVENTS
        for e, event in enumerate(names):
            flags = events[event]
            for i, group in enumerate(GROUPS):
                members = groups.eq(group) & flags.notna()
                n, k = int(members.sum()), int((members & flags.eq(True)).sum())
                pct = 100 * k / n if n else np.nan
                x = e * block + i
                if n == 0:
                    ax.add_patch(Rectangle((x + 0.03, rows[gene] - 0.44), 0.94, 0.88, color="#EFEFF1", lw=0))
                    ax.text(x + 0.5, rows[gene], "n.a.", ha="center", va="center", fontsize=4.2, color=MUTED)
                else:
                    alpha = 0.06 + 0.84 * min(pct, 80) / 80
                    ax.add_patch(Rectangle((x + 0.03, rows[gene] - 0.44), 0.94, 0.88, color=COLORS[GROUP_COHORT[group]],
                                           alpha=alpha, lw=0))
                    ax.text(x + 0.5, rows[gene], f"{pct:.0f}", ha="center", va="center", fontsize=4.8,
                            color="white" if alpha > 0.55 else INK)
                records.append({"panel": "a", "gene": gene, "role": roles[gene], "event": event.replace("\n", " "),
                                "group": group, "n_assessed": n, "n_with_event": k,
                                "percent": round(pct, 2) if n else np.nan})
    ax.set_yticks([rows[g] for g in tsg + onc])
    ax.set_yticklabels(tsg + onc, fontstyle="italic", fontsize=5.5)
    ax.tick_params(axis="y", length=0, pad=2)
    ax.set_xticks([])
    for side in ax.spines.values():
        side.set_visible(False)
    to_fig_x = lambda x: left + width * x / (len(TSG_EVENTS) * block - 0.35)
    to_fig_y = lambda y: bottom + (top - bottom) * (1 - y / n_rows)
    for e, event in enumerate(TSG_EVENTS):
        fig.text(to_fig_x(e * block + 2), top + 0.122, event, ha="center", va="bottom", fontsize=5.6, fontweight="bold",
                 linespacing=1.2)
        for i, group in enumerate(GROUPS):
            fig.text(to_fig_x(e * block + i + 0.5), top + 0.006, group, rotation=90, ha="center", va="bottom", fontsize=4.6,
                     color=COLORS[GROUP_COHORT[group]])
    y_onc = to_fig_y(min(rows[g] for g in onc) - 0.5) if onc else bottom
    for e, event in enumerate(ONC_EVENTS):
        fig.text(to_fig_x(e * block + 2), y_onc + 0.004, event.replace("\n", " "), ha="center", va="bottom", fontsize=5.3,
                 fontweight="bold")
    fig.text(left + width / 2, bottom - 0.012, "Tumours with the event (% of the tumours of the group in which it can be assessed)",
             ha="center", va="top", fontsize=5.5)

    # b: functional calls by supporting mechanism; c: confidence of the calls
    axb = aligned_axes(fig, [0.715, bottom, 0.125, top - bottom], n_rows)
    axc = aligned_axes(fig, [0.868, bottom, 0.125, top - bottom], n_rows)
    mech_order = [m for m in FUNCTIONAL_ORDER if m in colours] + [TWO_MECHANISMS]
    used_mech, used_conf = set(), set()
    xmax = 1
    for gene in tsg:
        called = df[df[f"__{gene}_functional"].eq(1)]
        mechs = called[f"{gene}_evidence"].map(call_mechanisms)
        if (mechs.map(len) == 0).any():
            raise ValueError(f"{gene}: a functional call without a known mechanism in {gene}_evidence")
        label = mechs.map(lambda items: items[0] if len(set(items)) == 1 else TWO_MECHANISMS)
        counts = label.value_counts()
        base = 0
        for mech in mech_order:
            k = int(counts.get(mech, 0))
            if k:
                axb.barh(rows[gene], k, left=base, height=0.80, color=colours[mech], lw=0)
                base += k
                used_mech.add(mech)
        axb.text(base + 2, rows[gene], str(base), ha="left", va="center", fontsize=4.8)
        xmax = max(xmax, base)
        tier = called[f"__{gene}_confidence"].astype(str).str.split(":").str[0]
        tiers = tier.value_counts()
        base_c = 0
        for level in CONFIDENCE_ORDER:
            k = int(tiers.get(level, 0))
            if k:
                axc.barh(rows[gene], k, left=base_c, height=0.80, color=CONFIDENCE_COLORS[level], lw=0)
                base_c += k
                used_conf.add(level)
        if base_c != base:
            raise ValueError(f"{gene}: confidence labels do not cover the functional calls")
        pairs = Counter(" & ".join(sorted(set(items))) for items in mechs if len(set(items)) > 1)
        records.append({"panel": "b_c", "gene": gene, "role": "TSG", "n_functional": base,
                        **{f"mechanism_{m}": int(counts.get(m, 0)) for m in mech_order},
                        **{f"confidence_{c}": int(tiers.get(c, 0)) for c in CONFIDENCE_ORDER},
                        "two_mechanism_combinations": "; ".join(f"{k}: {v}" for k, v in sorted(pairs.items())) or "."})
        for cohort in COHORTS:
            sub = called[called["cohort"] == cohort]
            sub_tier = sub[f"__{gene}_confidence"].astype(str).str.split(":").str[0].value_counts()
            records.append({"panel": "b_c_by_cohort", "gene": gene, "role": "TSG", "group": cohort, "n_functional": len(sub),
                            **{f"confidence_{c}": int(sub_tier.get(c, 0)) for c in CONFIDENCE_ORDER}})
    for axis, title in ((axb, "Functional calls\nby mechanism"), (axc, "Functional calls\nby confidence")):
        axis.set_xlim(0, xmax * 1.22)
        axis.set_xticks([0, 50, 100, 150])
        axis.set_xlabel("Tumours", labelpad=2)
        axis.spines["left"].set_visible(True)
        axis.set_title(title, fontsize=5.6, fontweight="bold", pad=4, linespacing=1.2)
    class_legend(fig, (0.012, 0.070), "b, mechanism supporting the call", [m for m in mech_order if m in used_mech], colours,
                 {**FUNCTIONAL_LABELS, TWO_MECHANISMS: "Two mechanisms in the same tumour"}, ncol=3)
    class_legend(fig, (0.640, 0.070), "c, confidence", [c for c in CONFIDENCE_ORDER if c in used_conf], CONFIDENCE_COLORS,
                 CONFIDENCE_LABELS, ncol=2)
    panel_letter(fig, "a", 0.006, 0.992)
    panel_letter(fig, "b", 0.700, 0.992)
    panel_letter(fig, "c", 0.853, 0.992)

    table = pd.DataFrame(records)
    calls = table[table.panel == "b_c"]
    n_calls = int(calls.n_functional.sum())
    n_two = int(calls[f"mechanism_{TWO_MECHANISMS}"].sum())
    combos = Counter()
    for text in calls.two_mechanism_combinations:
        for part in [x for x in str(text).split("; ") if x != "."]:
            key, value = part.rsplit(": ", 1)
            combos[key] += int(value)
    combo_text = "; ".join(f"{lower_first(FUNCTIONAL_LABELS.get(a, a))} with {lower_first(FUNCTIONAL_LABELS.get(b, b))}, {v}"
                           for (a, b), v in sorted(((tuple(k.split(' & ')), v) for k, v in combos.items()), key=lambda kv: -kv[1]))
    fat1 = df[df["__FAT1_functional"].eq(1) & df["__FAT1_two_hit"].eq("Loss + Mutation")]
    fat1_tier = fat1["__FAT1_confidence"].astype(str).str.split(":").str[0].value_counts()
    sizes = groups.value_counts()
    conf_total = {c: int(calls[f"confidence_{c}"].sum()) for c in CONFIDENCE_ORDER}
    germline_total = int(table[(table.panel == "a") & (table.event == "Germline PTV")].n_with_event.sum())
    legend = f"""
Extended Data Fig. 2D (Figure 2 block) | Individual events underlying the composite driver calls.

a, Single events in the {len(tested)} genes altered in at least 5% of all tumours, in TW chewers (n = {sizes['TW chewers']}), TW never-chewers (n = {sizes['TW never-chewers']}), TCGA (n = {sizes['TCGA']}) and Mutographs (n = {sizes['Mutographs']}). Cells, percentage of the tumours of the group with the event, shaded in the cohort colour (full colour at 80% or more); events are not mutually exclusive. Tumour suppressors: Mutation, qualifying somatic mutation (truncating, or missense / in-frame in a mutation cluster or curated region); LOH, minor allele copy number of zero at any coding base (includes homozygous deletion); Isolated LOH, LOH with none of the other events in the gene; Homozygous deletion, zero copies over the whole or part of the coding sequence; Coding SV, structural variant that disrupts the coding sequence; Germline PTV, rare germline protein-truncating variant ({germline_total} in these genes). Oncogenes: activating hotspot mutation; amplification of the whole coding sequence. LOH is not assessed for the X-linked gene HUWE1 in male patients (single copy), who are left out of its LOH denominators.
b, Tumours with a functional (composite) call in each tumour suppressor, by the mechanism that supports the call. {n_two} of {n_calls} calls are supported by two mechanisms in the same tumour ({combo_text}); all others by one.
c, The same calls by confidence: observed, {conf_total['OBSERVED']}; confirmed by the read counts (mutation on every retained copy), {conf_total['CONFIRMED']}; inferred (two events, allele not verified), {conf_total['INFERRED']}; uncertain, {conf_total['UNCERTAIN']}. For FAT1, {len(fat1)} calls are loss with a mutation: {int(fat1_tier.get('CONFIRMED', 0))} confirmed, {int(fat1_tier.get('INFERRED', 0))} inferred and {int(fat1_tier.get('UNCERTAIN', 0))} uncertain.
Descriptive; the adjusted comparisons between cohorts are in Extended Data Fig. 2F.
"""
    save(fig, name, legend, table, dpi)
    print(f"  ED2-D: {n_calls} functional calls in {len(tsg)} tumour suppressors; two mechanisms: {n_two}; confidence {conf_total}; "
          f"germline PTV events: {germline_total}")


# ============================================================================ ED2-E
X_CATEGORIES = ["Functional inactivation", "Single hit only", "LOH only", "No event"]
X_COLORS = {"Functional inactivation": "#4D4D4D", "Single hit only": "#E9A23B", "LOH only": "#9CC3E6", "No event": "#EFEFEF"}
FAT1_DEFINITIONS = [
    ("original_rule", "Rule before the audit"),
    ("locus", "Primary rule (loss at the variant)"),
    ("anyCDS", "Loss at any coding base"),
    ("CDS50", "Loss over ≥ 50% of the coding sequence"),
    ("CDS100", "Loss over 100% of the coding sequence"),
    ("locus_whole_homdel_only", "Primary, partial homozygous deletion not counted"),
    ("locus_no_boundary_SV", "Primary, SV at an LOH boundary not counted"),
]


E_MECHANISM_NAMES = {   # status token -> name in panel c (this order)
    "LOSS_LOSS": "Homozygous deletion",
    "HOMDEL_WHOLE_CDS": "Homozygous deletion, whole",
    "HOMDEL_PARTIAL_CDS": "Homozygous deletion, partial",
    "LOSS_CDS_DISRUPTING_SV": "Loss + coding SV",
    "LOSS_MUTATION": "Loss + mutation",
    "GERMLINE_SOMATIC_MUTATION": "Germline + somatic mutation",
}
E_MECHANISM_CLASS = {"LOSS_LOSS": "homdel", "HOMDEL_WHOLE_CDS": "homdel", "HOMDEL_PARTIAL_CDS": "homdel",
                     "LOSS_CDS_DISRUPTING_SV": "loss_sv", "LOSS_MUTATION": "loss_mutation",
                     "GERMLINE_SOMATIC_MUTATION": "germline_somatic"}
E_KIND_COLORS = {"same": "#3D3D46", "renamed": "#3F7FB5", "changed": "#C8553D"}
E_KIND_LABELS = {"same": "Same call and mechanism", "renamed": "Same call; deletion named whole or partial",
                 "changed": "Call changed"}


def lower_first(text: str) -> str:
    return text[0].lower() + text[1:]


def x_category(status: object) -> str:
    tokens = str(status).split("+")
    if tokens[0].startswith("INACTIVATED_"):
        return "Functional inactivation"
    if any(t in ("MUTATION_ONLY", "CDS_DISRUPTING_SV_ONLY", "GERMLINE_ONLY") for t in tokens):
        return "Single hit only"
    if "LOH_ONLY" in tokens:
        return "LOH only"
    return "No event"


def figure_e(dpi: int) -> None:
    name = "EDF2E_chrX_and_driver_definition_sensitivity"
    df, roles, genes, module = load_patients()
    x_genes = [g for g in genes if f"{g}_status_autosomal_rule" in df.columns]
    if sorted(x_genes) != ["HUWE1", "USP9X"]:
        raise ValueError(f"X-linked scored genes are {x_genes}: the figure and its legend expect HUWE1 and USP9X")
    records = []
    fig = plt.figure(figsize=(7.2, 5.4))

    # a: X-linked genes before and after the sex-aware rule
    strata = [(c, sex) for c in COHORTS for sex in ("Male", "Female")]
    for g, gene in enumerate(x_genes):
        ax = fig.add_axes([0.178 + g * 0.425, 0.640, 0.372, 0.270])
        y = 0
        ticks, labels = [], []
        for cohort, sex in strata:
            members = df[(df["cohort"] == cohort) & (df["Sex"] == sex)]
            for rule, column in (("Autosomal two-hit rule", f"{gene}_status_autosomal_rule"), ("Sex-aware rule", f"{gene}_status")):
                counts = members[column].map(x_category).value_counts()
                base = 0.0
                for category in X_CATEGORIES:
                    k = int(counts.get(category, 0))
                    share = 100 * k / len(members)
                    ax.barh(y, share, left=base, height=0.78, color=X_COLORS[category], lw=0)
                    if category != "No event" and k:
                        ax.text(base + share / 2, y, str(k), ha="center", va="center", fontsize=4.4,
                                color="white" if category == "Functional inactivation" else INK)
                    base += share
                    records.append({"panel": "a", "gene": gene, "cohort": cohort, "sex": sex, "rule": rule,
                                    "category": category, "n": k, "n_group": len(members), "percent": round(share, 2)})
                ax.text(-1.5, y, "before" if rule.startswith("Autosomal") else "after", ha="right", va="center", fontsize=4.8,
                        color=MUTED)
                y += 1
            ticks.append(y - 1.0)
            labels.append(f"{cohort}, {sex.lower()} (n = {len(members)})")
            y += 0.55
        ax.set_ylim(y - 0.55, -0.6)
        ax.set_xlim(0, 100)
        ax.set_yticks(ticks if g == 0 else [])
        if g == 0:
            ax.set_yticklabels(labels, fontsize=5.3)
            for tick, (cohort, _) in zip(ax.get_yticklabels(), strata):
                tick.set_color(COLORS[cohort])
        ax.tick_params(axis="y", length=0, pad=17)
        ax.set_xlabel("Tumours of the group (%)", labelpad=2)
        ax.set_title(gene, fontsize=6.5, fontstyle="italic", fontweight="bold", pad=3, loc="left")
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
    class_legend(fig, (0.178, 0.985), None, X_CATEGORIES, X_COLORS, ncol=4)

    # b: FAT1 functional calls under each definition
    flags = {}
    for key, _ in FAT1_DEFINITIONS:
        if key == "original_rule":
            flags[key] = df["FAT1_inactivated_original_rule"].astype(int)
        else:
            flags[key] = df["FAT1_definitions"].map(lambda text: int(dict(part.split("=") for part in str(text).split(";"))[key]))
    if not (flags["locus"] == df["FAT1_inactivated"].astype(int)).all():
        raise ValueError("FAT1: the primary definition differs from FAT1_inactivated")
    axb = fig.add_axes([0.300, 0.085, 0.300, 0.430])
    height = 0.26
    for d, (key, label) in enumerate(FAT1_DEFINITIONS):
        for c, cohort in enumerate(COHORTS):
            members = df["cohort"] == cohort
            k, n = int(flags[key][members].sum()), int(members.sum())
            yy = d + (c - 1) * height
            axb.barh(yy, 100 * k / n, height=height * 0.92, color=COLORS[cohort], lw=0)
            axb.text(100 * k / n + 0.6, yy, str(k), ha="left", va="center", fontsize=4.6, color=COLORS[cohort])
            records.append({"panel": "b", "gene": "FAT1", "definition": key, "definition_label": label, "cohort": cohort,
                            "n": k, "n_group": n, "percent": round(100 * k / n, 2)})
        if key == "locus":
            axb.add_patch(Rectangle((0, d - 0.5), 100, 1, color="#F3F3F5", lw=0, zorder=0))
    axb.set_ylim(len(FAT1_DEFINITIONS) - 0.45, -0.55)
    axb.set_yticks(range(len(FAT1_DEFINITIONS)))
    axb.set_yticklabels([label for _, label in FAT1_DEFINITIONS], fontsize=5.3)
    axb.tick_params(axis="y", length=0)
    top_pct = max(r["percent"] for r in records if r["panel"] == "b")
    axb.set_xlim(0, top_pct * 1.18)
    axb.set_xlabel("Tumours with functional FAT1 inactivation (%)", labelpad=2)
    for side in ("top", "right"):
        axb.spines[side].set_visible(False)
    axb.legend(handles=[Rectangle((0, 0), 1, 1, color=COLORS[c], lw=0) for c in COHORTS], labels=COHORTS, loc="lower right",
               bbox_to_anchor=(1.0, 1.0), ncol=3, frameon=False, fontsize=5.3, handlelength=0.9, handleheight=0.9,
               handletextpad=0.5, columnspacing=1.2, borderaxespad=0.2)

    # c: FAT1, call of the earlier rule against the current call (all tumours).
    # The earlier rule named a homozygous deletion LOSS_LOSS (any coding base at
    # zero copies) and listed every mechanism that held; the current rule names
    # one mechanism and separates whole-gene from partial deletions.
    def mechanisms_of(status):
        tokens = str(status).split("+")
        if not tokens[0].startswith("INACTIVATED_"):
            return ()
        tokens[0] = tokens[0][len("INACTIVATED_"):]
        unknown = [t for t in tokens if t not in E_MECHANISM_NAMES]
        if unknown:
            raise ValueError(f"FAT1: mechanism {unknown} of status {status} has no name in E_MECHANISM_NAMES")
        return tuple(tokens)

    def mechanism_label(items):
        if not items:
            return "Not called"
        names = [E_MECHANISM_NAMES[t] for t in items]
        return "\nand ".join([names[0]] + [n[0].lower() + n[1:] for n in names[1:]])

    def cell_kind(before_items, after_items):
        if before_items == after_items:
            return "same"
        if before_items and after_items and {E_MECHANISM_CLASS[t] for t in after_items} <= {E_MECHANISM_CLASS[t] for t in before_items}:
            return "renamed"          # same mechanism, named more precisely or given precedence
        return "changed"

    before_items = df["FAT1_status_original_rule"].map(mechanisms_of)
    after_items = df["FAT1_status"].map(mechanisms_of)
    order = list(E_MECHANISM_NAMES)
    rank = lambda items: (not items, [order.index(t) for t in items])
    row_keys = sorted(set(before_items), key=rank)
    col_keys = sorted(set(after_items), key=rank)
    pairs = Counter(zip(before_items, after_items))
    axc = fig.add_axes([0.752, 0.118, 0.200, 0.300])
    used_kinds = set()
    for i, row_key in enumerate(row_keys):
        for j, col_key in enumerate(col_keys):
            k = int(pairs.get((row_key, col_key), 0))
            kind = cell_kind(row_key, col_key)
            records.append({"panel": "c", "gene": "FAT1", "rule_before_the_audit": mechanism_label(row_key).replace("\n", " "),
                            "current_rule": mechanism_label(col_key).replace("\n", " "), "n": k, "comparison": kind})
            if k == 0 or (not row_key and not col_key):
                axc.add_patch(Rectangle((j + 0.03, i + 0.04), 0.94, 0.92, color="#EFEFF1", lw=0))
                axc.text(j + 0.5, i + 0.5, str(k), ha="center", va="center", fontsize=5, color=MUTED)
                continue
            used_kinds.add(kind)
            axc.add_patch(Rectangle((j + 0.03, i + 0.04), 0.94, 0.92, color=E_KIND_COLORS[kind], lw=0))
            axc.text(j + 0.5, i + 0.5, str(k), ha="center", va="center", fontsize=5, color="white")
    axc.set_xlim(0, len(col_keys))
    axc.set_ylim(len(row_keys), 0)
    axc.set_xticks(np.arange(len(col_keys)) + 0.5)
    axc.set_xticklabels([mechanism_label(k).replace("\n", " ") for k in col_keys], rotation=40, ha="left", fontsize=5.0,
                        rotation_mode="anchor")
    axc.xaxis.tick_top()
    axc.set_yticks(np.arange(len(row_keys)) + 0.5)
    axc.set_yticklabels([mechanism_label(k) for k in row_keys], fontsize=5.0, linespacing=0.95)
    axc.tick_params(length=0, pad=2)
    for side in axc.spines.values():
        side.set_visible(False)
    axc.set_ylabel("Rule before the audit", labelpad=3)
    fig.text(0.852, 0.108, "Current rule", ha="center", va="top", fontsize=5.5)
    class_legend(fig, (0.690, 0.078), None, [k for k in E_KIND_COLORS if k in used_kinds], E_KIND_COLORS, E_KIND_LABELS, ncol=1)
    panel_letter(fig, "a", 0.006, 0.992)
    panel_letter(fig, "b", 0.006, 0.560)
    panel_letter(fig, "c", 0.640, 0.560)

    table = pd.DataFrame(records)
    a = table[table.panel == "a"]
    def total(gene, rule, category, sex=None):
        rows_ = a[(a.gene == gene) & (a.rule == rule) & (a.category == category)]
        return int(rows_[rows_.sex == sex].n.sum() if sex else rows_.n.sum())
    x_text = "; ".join(
        f"{gene}: functional inactivation in {total(gene, 'Autosomal two-hit rule', 'Functional inactivation')} tumours before and "
        f"{total(gene, 'Sex-aware rule', 'Functional inactivation')} after, \"LOH only\" in "
        f"{total(gene, 'Autosomal two-hit rule', 'LOH only', 'Male')} male tumours before and {total(gene, 'Sex-aware rule', 'LOH only', 'Male')} after"
        for gene in x_genes)
    males = int((df["Sex"] == "Male").sum())
    male_text = "; ".join(f"{gene} {total(gene, 'Sex-aware rule', 'Functional inactivation', 'Male')} of {males} ("
                          f"{100 * total(gene, 'Sex-aware rule', 'Functional inactivation', 'Male') / males:.1f}%)" for gene in x_genes)
    # zero copies on the single X of a male tumour that were not called (oscc_driver_status.py)
    zero_flags = {"X_MALE_ZERO_COPY_NOT_CALLED_NO_DELETION_SV": "no deletion structural variant over the coding sequence",
                  "X_MALE_ZERO_COPY_NOT_CALLED_CHROMOSOME_SCALE": "zero copies over at least half of chromosome X (failed copy-number fit)"}
    zero_text = ""
    if all(f"{gene}_evidence" in df.columns for gene in x_genes):
        zero_counts = {}
        for gene in x_genes:
            for flag, reason in zero_flags.items():
                k = int(df[f"{gene}_evidence"].astype(str).map(lambda v: flag in v.split("|")).sum())
                zero_counts[(gene, flag)] = k
                records.append({"panel": "a_zero_copy_not_called", "gene": gene, "sex": "Male", "category": reason, "n": k})
        n_zero = sum(zero_counts.values())
        zero_text = (" Zero copies on the single X of a male tumour are called only when a deletion structural variant "
                     "overlaps a zero-copy coding base; " + (
                         "no ASCAT zero-copy state was left uncalled." if n_zero == 0 else
                         f"{n_zero} ASCAT zero-copy {'state was' if n_zero == 1 else 'states were'} not called ("
                         + "; ".join(f"{gene} {sum(zero_counts[(gene, f)] for f in zero_flags)}" for gene in x_genes) + "): "
                         + "; ".join(f"{sum(zero_counts[(g, flag)] for g in x_genes)}, {reason}"
                                     for flag, reason in zero_flags.items()) + ". These tumours stay in the denominators."))
        table = pd.DataFrame(records)
    b = table[table.panel == "b"]
    def_text = "; ".join(f"{lower_first(label)}, {int(b[b.definition == key].n.sum())}" for key, label in FAT1_DEFINITIONS)
    c_rows = table[table.panel == "c"]
    kinds = pd.Series([cell_kind(x, y) for x, y in zip(before_items, after_items)], index=df.index)
    n_renamed = int(kinds.eq("renamed").sum())
    n_other_change = int(kinds.eq("changed").sum())
    homdel_before = before_items.map(lambda items: "LOSS_LOSS" in items)
    n_homdel_before = int(homdel_before.sum())
    n_homdel_two = int((homdel_before & before_items.map(len).gt(1)).sum())
    n_whole = int(after_items.map(lambda items: "HOMDEL_WHOLE_CDS" in items).sum())
    n_partial = int(after_items.map(lambda items: "HOMDEL_PARTIAL_CDS" in items).sum())
    if int(c_rows.n.sum()) != len(df):
        raise ValueError("FAT1 panel c does not cover every tumour")
    call_changed = int(((df["FAT1_inactivated_original_rule"].astype(int)) != df["FAT1_inactivated"].astype(int)).sum())
    legend = f"""
Extended Data Fig. 2E (Figure 2 block) | Chromosome X and driver-definition sensitivity.

a, The two scored X-linked genes, HUWE1 and USP9X, before and after the sex-aware rule, by cohort and sex (sex from the clinical metadata). Bars, percentage of the tumours of the group; numbers, tumours. Before, the autosomal two-hit rule: a male tumour has one X copy, so its minor allele copy number is zero and every male tumour is read as having lost an allele ("LOH only", or "functional inactivation" when it also carries a hit). After, the sex-aware rule: in male patients a single hit on the single X copy is a functional inactivation and LOH is not scored; female patients keep the two-hit rule. {x_text}. In male patients only, functional inactivation after the correction: {male_text}.{zero_text} No other scored driver gene is on chromosome X.
b, Tumours with functional inactivation of FAT1 under each definition of the second hit, by cohort (number at the bar; all cohorts together: {def_text}). The primary rule (shaded) requires the loss of the other allele at the position of the mutation or structural variant; the alternatives require loss at any coding base, over at least 50% or over 100% of the coding sequence, leave out partial homozygous deletions, or leave out structural variants whose breakpoint coincides with the boundary of the LOH segment.
c, FAT1 call under the rule before the audit against the current call, all {len(df)} tumours. The call (inactivated or not) changes in {call_changed} {"tumour" if call_changed == 1 else "tumours"}, where the mutation lies outside the LOH segment. The earlier rule called a homozygous deletion when any coding base had zero copies ({n_homdel_before} tumours) and listed every mechanism that held; the current rule separates whole-gene ({n_whole}) from partial ({n_partial}) deletions and reports the deletion alone in the {n_homdel_two} tumours where the earlier rule also listed loss with a structural variant. All other calls keep their mechanism. The retained allele of the calls with a mutation is given in Extended Data Fig. 2D,c.
"""
    save(fig, name, legend, table, dpi)
    print(f"  ED2-E: {x_text}")
    print(f"  ED2-E FAT1 (all cohorts): {def_text}; call changed in {call_changed}; deletions renamed {n_renamed} "
          f"(two mechanisms before: {n_homdel_two}); other changes {n_other_change}")
    if n_other_change != call_changed:
        print("  NOTE ED2-E: a FAT1 mechanism changed without a change of the call; check panel c and its legend")


# ============================================================================ ED2-F
CONTRASTS = [("TW", "TCGA"), ("TW", "Mutographs"), ("TCGA", "Mutographs")]
F_MODELS = [   # key, label, marker, size
    ("primary", "Primary model", "o", 13),
    ("tmb", "+ mutation burden", "D", 8),
    ("tongue", "Tongue only", "^", 10),
    ("other_site", "Other sites only", "v", 10),
]
SPARSE_EVENTS = 5       # fewer events or non-events than this in a cohort: sparse


def cohort_contrast(module, df, gene, group_a, group_b, model):
    """One gene, one pair of cohorts, one model. Odds ratio of group_a against group_b."""
    outcome = f"__{gene}_altered01"
    pair = df.loc[df["cohort"].isin([group_a, group_b]) & df[f"__{gene}_evaluable_one_hit"].eq(1),
                  ["cohort", "log10_TMB", outcome] + MODEL_COLUMNS].copy()
    n_before = len(pair)
    pair = pair.dropna()
    n_dropped = n_before - len(pair)
    if model == "tongue":
        pair = pair[pair["Primary_site"] == "Tongue"]
    elif model == "other_site":
        pair = pair[pair["Primary_site"] == "Others"]
    y = pair[outcome].to_numpy(dtype=float)
    x = module.build_adjusted_design_matrix(pair, "cohort", group_a)
    if model == "tmb":
        extra = standardized(pair["log10_TMB"])
        if extra is not None and np.linalg.matrix_rank(np.column_stack([x, extra])) == x.shape[1] + 1:
            x = np.column_stack([x, extra])
    result = firth_term(module, x, y, 1)
    in_a, in_b = pair["cohort"].eq(group_a), pair["cohort"].eq(group_b)
    ev_a, ev_b = int(y[in_a.to_numpy()].sum()), int(y[in_b.to_numpy()].sum())
    n_a, n_b = int(in_a.sum()), int(in_b.sum())
    sparse = min(ev_a, n_a - ev_a, ev_b, n_b - ev_b) < SPARSE_EVENTS
    # covariate levels held by one cohort only (limited overlap)
    one_sided = []
    for column, _ in module.PANEL_B_CATEGORICAL_COVARIATES + [("Sex", None)]:
        for level, rows in pair.groupby(column):
            a, b = int(rows["cohort"].eq(group_a).sum()), int(rows["cohort"].eq(group_b).sum())
            if min(a, b) == 0 and max(a, b) >= 5:
                one_sided.append(f"{column}={level}")
    record = {"gene": gene, "contrast": f"{group_a} vs {group_b}", "model": model, "n": len(pair),
              "n_dropped_missing_covariate": n_dropped,
              "altered_first": ev_a, "n_first": n_a, "altered_second": ev_b, "n_second": n_b,
              "model_terms": x.shape[1], **or_columns(result), "P": result["p"], "converged": result["converged"],
              "sparse_data": int(sparse), "limited_overlap": ";".join(one_sided) or ".", "note": result.get("note", ".")}
    return record


def figure_f(dpi: int) -> None:
    name = "EDF2F_adjusted_driver_comparisons"
    df, roles, genes, module = load_patients()
    df = df.copy()
    tested = eligible_genes()
    for gene in tested:
        df[f"__{gene}_altered01"] = df[f"__{gene}_summary"].notna().astype(int)
    records = [cohort_contrast(module, df, gene, a, b, model)
               for gene in tested for a, b in CONTRASTS for model, *_ in F_MODELS]
    table = pd.DataFrame(records)
    table["q"] = np.nan
    for model, *_ in F_MODELS:                 # one family per model: genes x contrasts
        rows = table["model"] == model
        table.loc[rows, "q"] = benjamini_hochberg(table.loc[rows, "P"])
    table["role"] = table["gene"].map(roles)

    lo, hi = 1 / 32, 32
    fig = plt.figure(figsize=(7.2, 5.6))
    left, right, bottom, top, gap = 0.085, 0.995, 0.105, 0.925, 0.012
    width = (right - left - 2 * gap) / 3
    offsets = {"primary": -0.27, "tmb": -0.09, "tongue": 0.09, "other_site": 0.27}
    n = len(tested)
    for c, (a, b) in enumerate(CONTRASTS):
        ax = fig.add_axes([left + c * (width + gap), bottom, width, top - bottom])
        for r in range(n):
            if r % 2 == 0:
                ax.add_patch(Rectangle((np.log2(lo), r - 0.5), np.log2(hi / lo), 1, color="#F3F3F5", lw=0, zorder=0))
        ax.axvline(0, color=INK, lw=0.5, zorder=1)
        for r, gene in enumerate(tested):
            for model, _, marker, size in F_MODELS:
                row = table[(table.gene == gene) & (table.contrast == f"{a} vs {b}") & (table.model == model)].iloc[0]
                y = r + offsets[model]
                if not row["converged"]:
                    ax.text(np.log2(hi) - 0.1, y, "not estimated", ha="right", va="center", fontsize=4, color=MUTED)
                    continue
                colour = COLORS[a] if row["OR"] >= 1 else COLORS[b]
                alpha = 0.35 if row["sparse_data"] else 1.0
                x_lo, x_hi = np.log2(max(row["CI_low"], lo)), np.log2(min(row["CI_high"], hi))
                ax.plot([x_lo, x_hi], [y, y], color=colour, lw=0.9 if model == "primary" else 0.5, alpha=alpha, zorder=2,
                        solid_capstyle="butt")
                for limit, edge, arrow in ((row["CI_low"], lo, "<"), (row["CI_high"], hi, ">")):
                    if (arrow == "<" and limit < lo) or (arrow == ">" and limit > hi):
                        ax.scatter(np.log2(edge), y, marker=arrow, s=5, color=colour, alpha=alpha, lw=0, zorder=3)
                ax.scatter(np.log2(min(max(row["OR"], lo), hi)), y, marker=marker, s=size, color=colour, alpha=alpha,
                           lw=0.3, edgecolor="white", zorder=4)
                if model == "primary" and row["q"] < 0.1:
                    side = -1 if row["OR"] >= 1 else 1          # on the side away from the estimate
                    ax.text(side * (np.log2(hi) - 0.1), r - 0.27, f"q = {row['q']:.2g}",
                            ha="left" if side < 0 else "right", va="center", fontsize=4.6, fontweight="bold")
        ax.set_ylim(n - 0.5, -0.5)
        ax.set_xlim(np.log2(lo), np.log2(hi))
        ticks = [1 / 16, 1 / 4, 1, 4, 16]
        ax.set_xticks(np.log2(ticks))
        ax.set_xticklabels(["1/16", "1/4", "1", "4", "16"])
        ax.set_xlabel("Adjusted odds ratio (log scale)", labelpad=2)
        if c == 0:
            ax.set_yticks(range(n))
            ax.set_yticklabels(tested, fontstyle="italic", fontsize=5.5)
        else:
            ax.set_yticks([])
        ax.tick_params(axis="y", length=0)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        # title: more frequent in ... (cohort colours)
        ax.text(0.5, 1.045, f"{a} vs {b}", transform=ax.transAxes, ha="center", va="bottom", fontsize=6.5, fontweight="bold")
        ax.text(0.02, 1.008, f"← more in {b}", transform=ax.transAxes, ha="left", va="bottom", fontsize=5.3,
                color=COLORS[b], fontweight="bold")
        ax.text(0.98, 1.008, f"more in {a} →", transform=ax.transAxes, ha="right", va="bottom", fontsize=5.3,
                color=COLORS[a], fontweight="bold")
    handles = [plt.Line2D([], [], marker=marker, ls="-", lw=0.6, ms=np.sqrt(size) * 1.05, color=INK, label=label)
               for _, label, marker, size in F_MODELS]
    handles.append(plt.Line2D([], [], marker="o", ls="-", lw=0.6, ms=3.6, color=INK, alpha=0.35,
                              label=f"Sparse data (< {SPARSE_EVENTS} altered or unaltered tumours in a cohort)"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.54, 0.004), ncol=5, frameon=False, fontsize=5.5,
               handletextpad=0.4, columnspacing=1.5)

    primary = table[table.model == "primary"]
    hits = primary[primary.q < 0.1].sort_values("q")
    hit_text = "; ".join(f"{r.gene}, {r.contrast}, odds ratio {r.OR:.2f} (95% CI {r.CI_low:.2f}–{r.CI_high:.2f}), q = {r.q:.2g}"
                         for r in hits.itertuples()) or "none"
    counts = {m: (int((table[table.model == m].converged == 0).sum()), int(table[table.model == m].sparse_data.sum()),
                  int((table[table.model == m].limited_overlap != ".").sum())) for m, *_ in F_MODELS}
    sizes = df["cohort"].value_counts()
    site = pd.crosstab(df["cohort"], df["Primary_site"])
    dropped = int(df[MODEL_COLUMNS].isna().any(axis=1).sum())
    legend = f"""
Extended Data Fig. 2F (Figure 2 block) | Adjusted comparisons of driver alteration between cohorts.

Odds ratio of alteration (one hit, as in Fig. 2a,b) in the first against the second cohort for the {len(tested)} genes altered in at least 5% of all tumours (TW n = {sizes['TW']}, TCGA n = {sizes['TCGA']}, Mutographs n = {sizes['Mutographs']}), from Firth logistic regression adjusted for {MODEL_TEXT}. Points, odds ratio; lines, 95% confidence interval (Wald, penalized information matrix), in the colour of the cohort with the higher adjusted odds; arrowheads, interval beyond the axis. P values are penalized likelihood-ratio tests; q values are Benjamini–Hochberg across the {len(tested)} genes and three cohort pairs of a model ({len(primary)} tests) and are printed for the primary model when q < 0.1 ({hit_text}). Sensitivity models: the primary model with log10 mutation burden added; tongue tumours only (TW {site.loc['TW', 'Tongue']}, TCGA {site.loc['TCGA', 'Tongue']}, Mutographs {site.loc['Mutographs', 'Tongue']}); and tumours of other sites only (TW {site.loc['TW', 'Others']}, TCGA {site.loc['TCGA', 'Others']}, Mutographs {site.loc['Mutographs', 'Others']}); buccal tumours (TW {site.loc['TW', 'Buccal']}, TCGA {site.loc['TCGA', 'Buccal']}, Mutographs {site.loc['Mutographs', 'Buccal']}) are too few for a restricted model. Pale symbols, sparse data (fewer than {SPARSE_EVENTS} altered or unaltered tumours in one of the two cohorts); "not estimated", no events or a model that did not converge (primary {counts['primary'][0]}, mutation burden {counts['tmb'][0]}, tongue {counts['tongue'][0]}, other sites {counts['other_site'][0]} of {len(primary)} tests each). Betel quid chewing is recorded only in the TW cohort and is therefore not a covariate: tumours of the other cohorts are not treated as unexposed, and cohort differences cannot be separated from betel exposure in these models. {dropped} tumours without a recorded smoking status are left out. Covariate levels present in only one cohort of a pair (limited overlap) are listed for every model in the statistics table. The dose analysis within the TW cohort is in Fig. 6.
"""
    save(fig, name, legend, table, dpi)
    print(f"  ED2-F: {len(table)} models; primary q < 0.1: {hit_text}")
    print("  not converged / sparse / limited overlap per model:", counts)


# ============================================================================ main
FIGURES = {"A": figure_a, "B": figure_b, "C": figure_c, "D": figure_d, "E": figure_e, "F": figure_f}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--figures", nargs="+", default=sorted(FIGURES), choices=sorted(FIGURES),
                        help="figures to draw (default: all implemented)")
    parser.add_argument("--refresh-inputs", action="store_true", help="copy the inputs again from their sources")
    parser.add_argument("--dpi", type=int, default=600)
    args = parser.parse_args()
    if args.refresh_inputs or not INPUTS.exists():
        refresh_inputs()
    setup_fonts()
    for letter in args.figures:
        FIGURES[letter](args.dpi)


if __name__ == "__main__":
    main()
