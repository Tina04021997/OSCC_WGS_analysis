#!/usr/bin/env python3
"""Shared inputs, loaders, statistics and drawing helpers for the Figure 4
scripts make_figure4.py and make_ED7.py.

INPUT lists every file the scripts read. All of them are copies kept in
Figure4_revision/inputs/. ORIGIN records where each copy came from
(relative to the project folder Cancer_NIH_TCGA_Mutograph/).
Run `python fig4_common.py --refresh-inputs` to copy them again.
"""
from __future__ import annotations

import os
import re
import shutil
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from scipy import stats

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]       # Cancer_NIH_TCGA_Mutograph/
IN = HERE / "inputs"
OUT = HERE / "out"

_MS = "Mutational_signature/"
# SPA run used for SBS. Its activity table is the
# copy in Figure4/SBS/; the companion files come from the run folder it was copied from.
# The SPA_MSA/OSCC_decompose_fit_v3.6 run differs in one tumour (TCGA-IQ-A61G).
_SPA = _MS + "SPA/SBS288_OSCC_S16_cosmic_fit/Decompose_Solution/"
_MSA = _MS + "SPA_MSA/results/OSCC_COSMIC_v3.6/output_tables/OSCC_SBS_COSMIC/"
_SBSX = _MS + "output_extractor_OSCC_SBS288_30sig/SBS288/"
_BET = _MS + "betel_nut_TW/"


def _extractor(prefix: str, folder: str, ctx: str) -> dict[str, str]:
    """Files taken from one SigProfilerExtractor run (suggested solution)."""
    sug = f"{folder}/Suggested_Solution/"
    return {
        f"{prefix}_all_solutions": f"{folder}/All_solutions_stat.csv",
        f"{prefix}_denovo_signatures": f"{sug}{ctx}_De-Novo_Solution/Signatures/{ctx}_De-Novo_Signatures.txt",
        f"{prefix}_denovo_sample_stats": f"{sug}{ctx}_De-Novo_Solution/Solution_Stats/{ctx}_De-Novo_Samples_Stats_refit.txt",
        f"{prefix}_denovo_map": f"{sug}COSMIC_{ctx}_Decomposed_Solution/De_Novo_map_to_COSMIC_{ctx}.csv",
        f"{prefix}_cosmic_signatures": f"{sug}COSMIC_{ctx}_Decomposed_Solution/Signatures/COSMIC_{ctx}_Signatures.txt",
        f"{prefix}_activities": f"{sug}COSMIC_{ctx}_Decomposed_Solution/Activities/COSMIC_{ctx}_Activities.txt",
        f"{prefix}_sample_stats": f"{sug}COSMIC_{ctx}_Decomposed_Solution/Solution_Stats/COSMIC_{ctx}_Samples_Stats.txt",
    }


# ============================== INPUT =====================================
# key -> path of the original, relative to Cancer_NIH_TCGA_Mutograph/
ORIGIN: dict[str, str] = {
    # cohort tables and covariates
    "profile_TW": "Figures/inputs/profiles/profile_TW_OSCC.txt",
    "profile_TCGA": "Figures/inputs/profiles/profile_TCGA_OSCC.txt",
    "profile_Mutographs": "Figures/inputs/profiles/profile_Mutograph_OSCC.txt",
    "covariates": "Figures/inputs/derived/covariates.tsv",
    "figure3_per_tumour": "Figures/modules/genome_architecture/out/Figure3_per_tumour.tsv",
    # raw matrices (rows = channels, columns = tumours)
    "matrix_SBS": "Figure4/SBS/SBS96_merged_OSCC_raw.all",
    "matrix_DBS": "Figures/inputs/derived/DBS78_matrix_with_zero_tumours.all",
    "matrix_ID": "Figure4/ID/ID83_concatenated_OSCC.all",
    "matrix_CN": "CN_signature/SPMG_output/OSCC.CNV48.matrix.tsv",
    "matrix_SV": "SV_signature/SPMG_output/OSCC/OSCC.SV32.matrix.tsv",
    # SBS: pooled de novo extraction (16 signatures chosen by hand)
    "SBS_all_solutions": _SBSX + "All_solutions_stat.csv",
    "SBS_denovo_signatures": _SBSX + "All_Solutions/SBS288_16_Signatures/Signatures/SBS288_S16_Signatures.txt",
    "SBS_denovo_sample_stats": _SBSX + "All_Solutions/SBS288_16_Signatures/Solution_Stats/SBS288_S16_Samples_stats.txt",
    # SBS: SigProfilerAssignment (SPA) decompose_fit, COSMIC v3.6
    "SBS_SPA_activities": "Figure4/SBS/Decompose_Solution_Activities.txt",
    "SBS_cosmic_signatures": _SPA + "Signatures/Decompose_Solution_Signatures.txt",
    "SBS_denovo_map": _SPA + "De_Novo_map_to_COSMIC_SBS288.csv",
    "SBS_SPA_sample_stats": _SPA + "Solution_Stats/Decompose_Solution_Samples_Stats.txt",
    # SBS: MSA, run with the same COSMIC signatures except SBS10d (zero in every tumour in SPA)
    "SBS_MSA_activities": _MSA + "pruned_attribution_OSCC_SBS_COSMIC_SBS_abs_mutations.csv",
    "SBS_MSA_weights_unpruned": _MSA + "output_OSCC_SBS_COSMIC_SBS_weights_table.csv",
    "SBS_MSA_sample_stats": _MSA + "output_OSCC_SBS_COSMIC_SBS_stat_info.csv",
    "SBS_MSA_bootstrap_prevalence": _MSA + "signatures_prevalences_OSCC_SBS_COSMIC_SBS.csv",
    # other classes: SigProfilerExtractor suggested solution + its COSMIC decomposition
    **_extractor("DBS", _MS + "output_extractor_OSCC_DBS78/DBS78", "DBS78"),
    "DBS_activities": "Figures/inputs/derived/DBS78_activities_with_zero_tumours.txt",      # with the tumours that have no doublets (zeros)
    **_extractor("ID", _MS + "output_extractor_OSCC_ID83/ID83", "ID83"),
    **_extractor("CN", "CN_signature/SPE_output/OSCC/CNV48", "CNV48"),
    **_extractor("SV", "SV_signature/SPE_output/OSCC/SV32", "SV32"),
    # TW chewer-only and never-chewer-only extractions
    "chewer_list": _BET + "chewer.txt",
    "never_chewer_list": _BET + "nonchewer.txt",
    **_extractor("chewerSBS", _BET + "output_extractor_TW_betel_chewer_SBS288/SBS288", "SBS288"),
    **_extractor("neverSBS", _BET + "output_extractor_TW_betel_nonchewer_SBS288/SBS288", "SBS288"),
    **_extractor("chewerDBS", _BET + "output_extractor_NIH_chewer_DBS78/DBS78", "DBS78"),
    **_extractor("chewerID", _BET + "output_extractor_chewer_ID83/ID83", "ID83"),
}
INPUT: dict[str, Path] = {
    key: IN / (key + Path(path).suffix) for key, path in ORIGIN.items()
}
# ==========================================================================

COHORTS = ("TW", "TCGA", "Mutographs")
COHORT_COLOUR = {"TW": "#2B7CD7", "TCGA": "#1B946A", "Mutographs": "#AC6009"}
CLASSES = ("SBS", "DBS", "ID", "CN", "SV")
SBS_METHODS = ("SPA", "MSA")
# Hypermutated tumours left out of every class, panel and test.
HYPERMUTATORS = ("TCGA-F7-A624", "TCGA-D6-6516", "PD52703", "PD54138")
NEVER_USED = ("HNC3844",)
# Tumour mutational burden = (SBS + indels) / GENOME_MB, the same for all tumours.
GENOME_MB = 3300.0
ADJUSTED_NOTE = ("Adjusted for age, sex, tumour purity, coverage, smoking, alcohol, "
                 "primary site and stage")
# Unmatched de novo signatures kept in the catalogue under a clear name.
RENAME = {"CNV48G": "CN novel", "SV32E": "SV novel"}   # de novo names: CNV48G, SV32E


def stop(message: str) -> None:
    sys.exit("STOPPED: " + message)


def refresh_inputs() -> None:
    IN.mkdir(exist_ok=True)
    for key, rel in ORIGIN.items():
        src = PROJECT / rel
        if not src.exists():
            stop(f"original not found for {key}: {src}")
        shutil.copy2(src, INPUT[key])
    print(f"copied {len(ORIGIN)} files into {IN}")


def check_inputs(keys=None) -> None:
    missing = [str(INPUT[k]) for k in (keys or INPUT) if not INPUT[k].exists()]
    if missing:
        stop("missing input copies (run fig4_common.py --refresh-inputs):\n  " + "\n  ".join(missing))


# ------------------------------ fonts -------------------------------------
def use_arial() -> None:
    for ttf in sorted((HERE / "fonts").glob("*.ttf")):
        font_manager.fontManager.addfont(str(ttf))
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial"],
        "mathtext.fontset": "custom", "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "font.size": 6, "axes.labelsize": 6, "axes.titlesize": 6.5,
        "xtick.labelsize": 5.5, "ytick.labelsize": 5.5, "legend.fontsize": 5.5,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 2, "ytick.major.size": 2, "lines.linewidth": 0.7,
        "axes.spines.top": False, "axes.spines.right": False,
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })
    found = font_manager.findfont(font_manager.FontProperties(family=["sans-serif"]))
    if "arial" not in Path(found).name.lower():
        stop(f"Arial not found (matplotlib resolved {found}); check the fonts/ folder")


def panel_letter(fig, ax, letter: str, dx: float = -0.045, dy: float = 0.012) -> None:
    if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1":
        return
    box = ax.get_position()
    fig.text(box.x0 + dx, box.y1 + dy, letter, fontsize=9, fontweight="bold",
             ha="left", va="bottom")


# ------------------------------ loading -----------------------------------
# Two TW tumours carry a _2 suffix in the Delly / SV tables (as in make_figure3.py).
SV_NAME = {"HNC4041_2": "HNC4041", "HNC4046_2": "HNC4046"}


def norm_id(value: object) -> str:
    name = str(value).strip()
    return SV_NAME.get(name, re.sub(r"_A$", "", name))


def sig_key(name: str):
    m = re.match(r"([A-Za-z]+?)(\d+)([a-z]?)", name)
    if not m:
        return (name, 10**6, "")
    return (m.group(1), int(m.group(2)), m.group(3))


def load_cohorts() -> pd.DataFrame:
    """One row per tumour kept in Figure 4: cohort and the Figure 1-3 covariates."""
    cov = pd.read_csv(INPUT["covariates"], sep="\t")
    cov["patient"] = cov["patient"].map(norm_id)
    if cov["patient"].duplicated().any():
        stop("duplicated patients in the covariate table")
    cov["cohort"] = cov["cohort"].replace({"Mutograph": "Mutographs"})
    if set(cov["cohort"]) != set(COHORTS):
        stop(f"unexpected cohort labels {sorted(set(cov['cohort']))}")
    if cov["patient"].isin(NEVER_USED).any():
        stop("HNC3844 is in the covariate table")
    missing = [h for h in HYPERMUTATORS if h not in set(cov["patient"])]
    if missing:
        stop(f"hypermutators not found in the covariate table: {missing}")
    cov = cov[~cov["patient"].isin(HYPERMUTATORS)].copy()
    # profile tables give the same patients; checked here so a stale copy stops the run
    for cohort in COHORTS:
        prof = pd.read_csv(INPUT[f"profile_{cohort}"], sep="\t")
        ids = set(prof["Patient"].map(norm_id)) - set(HYPERMUTATORS)
        if ids != set(cov.loc[cov["cohort"] == cohort, "patient"]):
            stop(f"{cohort}: profile table and covariate table list different patients")
    cov = cov.set_index("patient")
    cov["age"] = pd.to_numeric(cov["Age"], errors="coerce")
    cov["purity"] = pd.to_numeric(cov["Tumor_purity"], errors="coerce")
    cov["coverage"] = pd.to_numeric(cov["Tumor_coverage"], errors="coerce")     # tumour coverage (x)
    cov["male"] = cov["Sex"].map({"Male": 1.0, "Female": 0.0})
    cov["smoking"] = cov["Smoking"].map({"Ever": 1.0, "Never": 0.0})
    cov["alcohol"] = cov["Alcohol"].map({"Ever": 1.0, "Never": 0.0})
    cov["site_buccal"] = (cov["Primary_site"] == "Buccal").astype(float)
    cov["site_tongue"] = (cov["Primary_site"] == "Tongue").astype(float)
    cov["stage_late"] = cov["Tumor_stage"].map({"Late": 1.0, "Early": 0.0})
    if not set(cov["Primary_site"].dropna()) <= {"Buccal", "Tongue", "Others"}:
        stop(f"unexpected primary sites {sorted(set(cov['Primary_site']))}")
    if cov["stage_late"].isna().any() or cov["male"].isna().any():
        stop("unexpected sex or stage labels in the covariate table")
    return cov


COVARIATES = ["age", "male", "purity", "coverage", "smoking", "alcohol",
              "site_buccal", "site_tongue", "stage_late"]


def load_matrix(cls: str, tumours: pd.Index) -> pd.DataFrame:
    """Raw count matrix as tumours x channels, restricted to the kept tumours."""
    m = pd.read_csv(INPUT[f"matrix_{cls}"], sep="\t", index_col=0).T
    m.index = m.index.map(norm_id)
    if m.index.duplicated().any():
        stop(f"{cls} matrix: duplicated tumours")
    extra = set(m.index) - set(tumours) - set(HYPERMUTATORS)
    if extra:
        stop(f"{cls} matrix: tumours not in the cohort tables, e.g. {sorted(extra)[:5]}")
    return m.loc[m.index.intersection(tumours)].astype(float)


def load_activity(key: str, tumours: pd.Index) -> pd.DataFrame:
    path = INPUT[key]
    a = pd.read_csv(path, sep="," if path.suffix == ".csv" else "\t", index_col=0)
    a = a[a.index.notna() & (a.index.astype(str).str.strip() != "")]      # blank last line
    a.index = a.index.map(norm_id)
    if a.index.duplicated().any():
        stop(f"{key}: duplicated tumours")
    extra = set(a.index) - set(tumours) - set(HYPERMUTATORS)
    if extra:
        stop(f"{key}: tumours not in the cohort tables, e.g. {sorted(extra)[:5]}")
    a = a.loc[a.index.intersection(tumours)].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    a = a.loc[:, a.sum(axis=0) > 0]                    # retained = at least one positive tumour
    a = a[sorted(a.columns, key=sig_key)].rename(columns=RENAME)
    return a


def load_activities(method: str, tumours: pd.Index) -> dict[str, pd.DataFrame]:
    """Activities of the five classes; `method` chooses the SBS table."""
    out = {"SBS": load_activity(f"SBS_{method}_activities", tumours)}
    for cls in CLASSES[1:]:
        out[cls] = load_activity(f"{cls}_activities", tumours)
    return out


def load_signatures(key: str) -> pd.DataFrame:
    s = pd.read_csv(INPUT[key], sep="\t", index_col=0)
    return s.rename(columns=RENAME)


def collapse_288_to_96(sig288: pd.DataFrame) -> pd.DataFrame:
    """Sum the three transcription-strand classes (T:, U:, N:) of SBS288."""
    idx = sig288.index.to_series().str.replace(r"^[TUNBQ]:", "", regex=True)
    return sig288.groupby(idx.to_numpy()).sum()


def cosine(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    return float(a @ b / (na * nb)) if na > 0 and nb > 0 else np.nan


def reconstruction(matrix: pd.DataFrame, activity: pd.DataFrame, signatures: pd.DataFrame) -> pd.DataFrame:
    """Per-tumour cosine similarity and relative L1 error of activities x signatures."""
    sig = signatures.reindex(matrix.columns)
    if sig.isna().any().any():
        stop("signature table and matrix have different channels")
    act = activity.reindex(columns=sig.columns).fillna(0.0)
    common = matrix.index.intersection(act.index)
    rec = act.loc[common].to_numpy() @ sig.to_numpy().T
    obs = matrix.loc[common].to_numpy()
    cos = [cosine(o, r) for o, r in zip(obs, rec)]
    l1 = np.abs(obs - rec).sum(axis=1) / np.where(obs.sum(axis=1) > 0, obs.sum(axis=1), np.nan)
    return pd.DataFrame({"cosine": cos, "L1_relative": l1, "total": obs.sum(axis=1),
                         "n_signatures": (act.loc[common] > 0).sum(axis=1).to_numpy()}, index=common)


# ------------------------------ statistics --------------------------------
def holm(p) -> np.ndarray:
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    order = np.argsort(p[ok])
    m = ok.sum()
    adj = np.maximum.accumulate((m - np.arange(m)) * p[ok][order])
    res = np.empty(m)
    res[order] = np.minimum(adj, 1.0)
    out[ok] = res
    return out


def stars(p: float) -> str:
    if not np.isfinite(p) or p >= 0.05:
        return ""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*"


def design(data: pd.DataFrame, first: np.ndarray) -> tuple[np.ndarray, list[str]]:
    """Intercept, the tested term, then the covariates (constant columns dropped)."""
    cols, names = [np.ones(len(data)), first], ["intercept", "tested"]
    for c in COVARIATES:
        v = data[c].to_numpy(float)
        if c in ("age", "purity"):
            v = (v - v.mean()) / v.std(ddof=0) if v.std(ddof=0) > 0 else v * 0
        if np.ptp(v) == 0:
            continue
        cols.append(v)
        names.append(c)
    X = np.column_stack(cols)
    while np.linalg.matrix_rank(X) < X.shape[1]:        # drop the last collinear covariate
        X, names = X[:, :-1], names[:-1]
    return X, names


def ols_hc3(X: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    """Coefficient, HC3 standard error and P value of column 1."""
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    resid = y - X @ beta
    h = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    w = (resid / np.clip(1 - h, 1e-8, None)) ** 2
    cov = XtX_inv @ (X.T * w) @ X @ XtX_inv
    se = float(np.sqrt(cov[1, 1]))
    df = len(y) - X.shape[1]
    p = float(2 * stats.t.sf(abs(beta[1] / se), df)) if se > 0 and df > 0 else np.nan
    return float(beta[1]), se, p


def pairwise_cohort_ols(values: pd.Series, cov: pd.DataFrame) -> pd.DataFrame:
    """log10 outcome ~ cohort + covariates within each cohort pair (complete cases),
    HC3 standard errors, Holm across the three pairs."""
    rows = []
    pairs = [("TW", "TCGA"), ("TCGA", "Mutographs"), ("TW", "Mutographs")]
    for a, b in pairs:
        d = cov[cov["cohort"].isin([a, b])].join(values.rename("y"), how="inner")
        d = d.dropna(subset=["y"] + COVARIATES)
        X, names = design(d, (d["cohort"] == b).to_numpy(float))
        beta, se, p = ols_hc3(X, d["y"].to_numpy(float))
        rows.append({"group_1": a, "group_2": b, "n_1": int((d["cohort"] == a).sum()),
                     "n_2": int((d["cohort"] == b).sum()),
                     "log10_difference_2_minus_1": beta, "SE": se,
                     "fold_2_over_1": 10 ** beta,
                     "CI95_low": 10 ** (beta - 1.96 * se), "CI95_high": 10 ** (beta + 1.96 * se),
                     "P": p, "covariates_in_model": ", ".join(names[2:])})
    out = pd.DataFrame(rows)
    out["P_holm"] = holm(out["P"])
    return out


# ------------------------------ drawing -----------------------------------
SBS96_COLOURS = {"C>A": "#03BCEE", "C>G": "#010101", "C>T": "#E32926",
                 "T>A": "#CAC9C9", "T>C": "#A1CE63", "T>G": "#EBC6C4"}


def sbs96_order(index) -> list[str]:
    def key(ch):
        return (ch[2:5], ch[0], ch[-1])
    return sorted(index, key=key)


def draw_bars(ax, values: np.ndarray, colours, ylabel: str | None = None, lw: float = 0.0) -> None:
    ax.bar(np.arange(len(values)), values, width=0.8, color=colours, linewidth=lw)
    ax.set_xlim(-0.8, len(values) - 0.2)
    ax.set_xticks([])
    if ylabel:
        ax.set_ylabel(ylabel)


def boxes(ax, groups: list[np.ndarray], colours: list[str], positions=None, width: float = 0.62,
          point_size: float = 1.6, seed: int = 1) -> None:
    """Filled boxes with every tumour drawn as a point (main-figure style)."""
    rng = np.random.default_rng(seed)
    positions = positions if positions is not None else list(range(len(groups)))
    for x, v, c in zip(positions, groups, colours):
        v = np.asarray(v, float)
        v = v[np.isfinite(v)]
        if len(v) == 0:
            continue
        ax.scatter(x + rng.uniform(-width * 0.33, width * 0.33, len(v)), v, s=point_size,
                   color=c, alpha=0.45, linewidths=0, zorder=2, rasterized=True)
        ax.boxplot([v], positions=[x], widths=width, showfliers=False, patch_artist=True,
                   boxprops=dict(facecolor=mpl.colors.to_rgba(c, 0.30), edgecolor=c, linewidth=0.6),
                   medianprops=dict(color="black", linewidth=0.8),
                   whiskerprops=dict(color=c, linewidth=0.6),
                   capprops=dict(color=c, linewidth=0.6), zorder=3)


def save(fig, stem: str, dpi: int = 600) -> None:
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{stem}.pdf")
    fig.savefig(OUT / f"{stem}.png", dpi=dpi)
    plt.close(fig)
    print("wrote", OUT / f"{stem}.png")


if __name__ == "__main__":
    if "--refresh-inputs" in sys.argv:
        refresh_inputs()
    check_inputs()
    print("all", len(INPUT), "inputs present")
