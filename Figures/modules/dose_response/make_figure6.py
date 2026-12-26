#!/usr/bin/env python3
"""Figure 6 - Betel-quid dose-response.

Run:   python make_figure6.py                      reads the copies in inputs/
       python make_figure6.py --refresh-inputs     first copies every input again from ORIGIN

Two versions are written, one per SBS assignment method; only panel e
differs between them:   out/Figure6_SPA.png/.pdf   and   out/Figure6_MSA.png/.pdf

All analyses are within TW (the only cohort with recorded betel quid exposure).

Exposures (TW clinical table)
  quid-years    R_CHEW_AVE_INTENSITY_MOD (quids per day) x R_CHEW_DURATION_MOD (years); 0 for never-chewers
  pack-years    R_CIG_AVE_INTENSITY_MOD (cigarettes per day) x R_CIG_DURATION_MOD (years) / 20; 0 for never-smokers
  drinks/week   ALCDPW_MOD; 0 for never-drinkers
  Zero handling: every exposure enters the models as log2(1 + dose), so never-exposed patients
  are kept at 0. One unit is a doubling of (1 + dose), which is close to a doubling of the
  dose itself only when the dose is well above 1. The ever-chewer-only models with
  log2(quid-years), a literal doubling, are written to the source tables as a sensitivity.

Panels
  a  Per-gene exposure effects: one Firth logistic model per driver (one-hit alteration) with
     the three exposures together; odds ratio per unit of log2(1 + dose). Filled symbols, the
     model that also contains log2 TMB; open symbols, the same model without TMB (TMB may lie
     on the causal path). TERT promoter included.
  b  Burden dose-response: TMB, FGA and SV by dose group (never-chewers and tertiles of
     quid-years among chewers) and the adjusted effect of each exposure on every burden.
  c  Driver burden (number of altered drivers per tumour) by dose group, one-hit and
     functional endpoints separately; Poisson regression with robust standard errors.
  d  Duration, intensity and time since quitting among ever-chewers, in one model.
  e  Signature dose-response: fold change in signature burden per unit of log2(1 + dose).

Models
  binary endpoint   Firth-penalised logistic regression (code of the Figure 2 oncoplot)
  count endpoint    Poisson regression (log link), robust (sandwich) standard errors
  burden endpoint   ordinary least squares, HC3 standard errors, on log10(x) / log10(x + 1);
                    fractions untransformed
  covariates        age, sex, tumour purity, primary site (Buccal / Tongue / Others), stage
                    (Early I-II / Late III-IV or unknown) and the other exposures; driver
                    endpoints with and without log2 TMB
  multiple testing  Benjamini-Hochberg within each panel, over all endpoint x exposure tests
                    of the displayed model (global q) and within each exposure (family q)
"""
import os
import shutil
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from scipy.stats import chi2, norm as normal, t as tdist

# ============================================================================ INPUT
HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]       # Cancer_NIH_TCGA_Mutograph/
IN = HERE / "inputs"
OUT = HERE / "out"
_X = "Mutational_signature/"
ORIGIN = {  # key: (file name in inputs/, where it comes from, relative to the project folder)
    "profile_TW":         ("profile_TW_OSCC.txt", "Figures/inputs/profiles/profile_TW_OSCC.txt"),                     # exposures
    "covariates":         ("covariates.tsv", "Figures/inputs/derived/covariates.tsv"),
    "figure2_per_sample": ("OSCC_Figure2.per_sample.tsv", "Figures/modules/driver_landscape/out/OSCC_Figure2.per_sample.tsv"),   # one-hit and biallelic driver calls
    "figure3_per_tumour": ("Figure3_per_tumour.tsv", "Figures/modules/genome_architecture/out/Figure3_per_tumour.tsv"),            # FGA, LOH, aneuploidy, SV
    "tert_calls":         ("TERT_calls_per_tumour.tsv", "Figure3_revision/TERT_promoter/out/TERT_calls_per_tumour.tsv"),
    "firth_code":         ("oncoplot_TSG_oncogene_seperated_ver.py", "Figure2/oncoplot_TSG_oncogene_seperated_ver.py"),
    # raw matrices and activities: the files of Figures 4 and 5
    "matrix_SBS":         ("matrix_SBS.all", "Figure4/SBS/SBS96_merged_OSCC_raw.all"),
    "matrix_DBS":         ("matrix_DBS.all", "Figures/inputs/derived/DBS78_matrix_with_zero_tumours.all"),
    "matrix_ID":          ("matrix_ID.all", "Figure4/ID/ID83_concatenated_OSCC.all"),
    "matrix_CN":          ("matrix_CN.tsv", "CN_signature/SPMG_output/OSCC.CNV48.matrix.tsv"),
    "SBS_SPA_activities": ("SBS_SPA_activities.txt", "Figure4/SBS/Decompose_Solution_Activities.txt"),
    "SBS_MSA_activities": ("SBS_MSA_activities.csv", _X + "SPA_MSA/results/OSCC_COSMIC_v3.6/output_tables/OSCC_SBS_COSMIC/pruned_attribution_OSCC_SBS_COSMIC_SBS_abs_mutations.csv"),
    "DBS_activities":     ("DBS_activities.txt", "Figures/inputs/derived/DBS78_activities_with_zero_tumours.txt"),
    "ID_activities":      ("ID_activities.txt", _X + "output_extractor_OSCC_ID83/ID83/Suggested_Solution/COSMIC_ID83_Decomposed_Solution/Activities/COSMIC_ID83_Activities.txt"),
}
INPUT = {k: IN / v[0] for k, v in ORIGIN.items()}


def stop(message):
    sys.exit(f"STOPPED: {message}")


if "--refresh-inputs" in sys.argv:
    IN.mkdir(exist_ok=True)
    for key_, (name_, source_) in ORIGIN.items():
        if not (PROJECT / source_).exists():
            stop(f"--refresh-inputs: {PROJECT / source_} not found")
        shutil.copy2(PROJECT / source_, IN / name_)
    print(f"copied {len(ORIGIN)} files into {IN}")
for key_, path_ in INPUT.items():
    if not path_.exists():
        stop(f"input '{key_}' not found: {path_} (run with --refresh-inputs on the Mac)")
OUT.mkdir(exist_ok=True)
warnings.filterwarnings("ignore")
sys.path.insert(0, str(IN))
from oncoplot_TSG_oncogene_seperated_ver import fit_firth_logistic, _firth_state  # noqa: E402

# ============================================================================ settings
METHODS = ("SPA", "MSA")
GENOME_MB = 3300.0
BASE = ["age", "male", "purity", "site_buccal", "site_tongue", "stage_late"]
EXPOSURES = [("l2_quid", "Betel quid", "quid-years", "#B5443F"),
             ("l2_pack", "Tobacco", "pack-years", "#7A4A2A"),
             ("l2_drinks", "Alcohol", "drinks/week", "#5C4A9C")]
EXPO_KEYS = [e[0] for e in EXPOSURES]
MIN_EVENTS = 5            # a binary endpoint is tested when >= 5 tumours have it and >= 5 do not
MIN_POSITIVE = 5          # a signature is tested when >= 5 TW tumours are above zero
ALPHA = 0.05
TSG = ["AJUBA", "ANKRD11", "CASP8", "CDKN2A", "ELAVL1", "EP300", "EPHA2", "FAT1", "FAT4", "FBXW7", "HUWE1", "KMT2B",
       "KMT2C", "KMT2D", "MYH9", "NOTCH1", "NSD1", "PARD3", "PTPN14", "PTPRB", "RASA1", "TGFBR2", "TP53", "USP9X"]
ONCOGENES = ["HRAS", "MAPK1", "NFE2L2", "PIK3CA", "RAC1"]
DRIVERS = sorted(TSG + ONCOGENES)                                   # the 29 drivers of Figure 2
BURDENS = [("log_tmb", "TMB", "log"), ("log_n_SBS", "SBS", "log"), ("log_n_DBS", "DBS", "log"), ("log_n_ID", "ID", "log"),
           ("log_n_CN", "CN segments", "log"), ("log_sv_total", "SV", "log"), ("fga", "Genome altered (%)", "linear"),
           ("loh", "LOH (%)", "linear"), ("aneuploidy", "Aneuploidy score", "linear")]
BOXES_B = [("tmb", "TMB (mutations per Mb)", True, "log_tmb"), ("fga", "Genome altered (%)", False, "fga"),
           ("sv_total", "Structural variants", True, "log_sv_total")]
PANEL_D = [("hit_FAT1", "binary"), ("hit_EPHA2", "binary"), ("hit_PIK3CA", "binary"), ("n_hit", "count"),
           ("log_tmb", "log"), ("log_sv_total", "log")]                # endpoints of panel d, fixed before the results
D_TERMS = [("duration10", "Duration", "per 10 years"), ("l2_intensity", "Intensity", "per doubling of quids/day"),
           ("quit10", "Time since quitting", "per 10 years")]
GROUPS = ["Never", "T1", "T2", "T3"]
GROUP_COLOUR = {"Never": "#BDBDBD", "T1": "#F1C9B8", "T2": "#D98568", "T3": "#B5443F"}
C_DRIVER, C_BURDEN = "#B5443F", "#A66A00"
FIG_W, FIG_H = 7.2, 9.3
CUT = 0.088               # empty strip cut from the bottom of the page when saving
NOTE_3 = "Adjusted for age, sex, tumour purity, primary site, stage and the other two exposures"


def ital(g):
    return f"$\\mathcal{{{g}}}$"


def plain(label):
    """Label without the mathtext italics."""
    return str(label).replace("$\\mathcal{", "").replace("}$", "")


def use_arial():
    for folder in (HERE / "fonts", PROJECT / "Figure4_revision" / "fonts", PROJECT / "Figure3_revision" / "fonts"):
        if folder.is_dir():
            for f in sorted(folder.glob("*.ttf")):
                font_manager.fontManager.addfont(str(f))
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.size": 5.5,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.cal": "Arial:italic", "mathtext.bf": "Arial:bold",
        "axes.linewidth": 0.5, "xtick.major.width": 0.45, "ytick.major.width": 0.45,
        "xtick.major.size": 2.0, "ytick.major.size": 2.0, "axes.spines.top": False, "axes.spines.right": False,
    })
    found = font_manager.findfont(font_manager.FontProperties(family=["Arial"]), fallback_to_default=False)
    if "arial" not in Path(found).name.lower():
        stop("Arial was not found (copy the fonts/ folder of Figure4_revision next to this script)")



# ============================================================================ loading
_RENAME = {"HNC4041_2": "HNC4041", "HNC4046_2": "HNC4046"}


def norm(s):
    s = str(s).strip()
    s = s[:-2] if s.endswith("_A") else s
    return _RENAME.get(s, s)


def load_table():
    """One row per TW tumour (112): covariates, exposures, driver calls and burdens."""
    cov = pd.read_csv(INPUT["covariates"], sep="\t")
    cov["key"] = cov["patient"].map(norm)
    cov = cov[cov["cohort"] == "TW"].set_index("key")
    if "HNC3844" in cov.index or cov.index.duplicated().any():
        stop("covariate table: HNC3844 present or duplicated patients")
    d = pd.DataFrame(index=cov.index)
    d["age"] = pd.to_numeric(cov["Age"], errors="coerce")
    d["male"] = cov["Sex"].map({"Male": 1.0, "Female": 0.0})
    d["purity"] = pd.to_numeric(cov["Tumor_purity"], errors="coerce")
    d["coverage"] = pd.to_numeric(cov["Tumor_coverage"], errors="coerce")       # tumour coverage (x)
    d["site_buccal"] = (cov["Primary_site"] == "Buccal").astype(float)
    d["site_tongue"] = (cov["Primary_site"] == "Tongue").astype(float)
    d["stage_late"] = cov["Tumor_stage"].map({"Late": 1.0, "Early": 0.0})
    # exposures
    tw = pd.read_csv(INPUT["profile_TW"], sep="\t", low_memory=False)
    tw["key"] = tw["Patient"].map(norm)
    tw = tw.set_index("key")
    if set(tw.index) != set(d.index):
        stop("TW profile and covariate table list different patients")
    tw = tw.reindex(d.index)
    num = lambda c: pd.to_numeric(tw[c], errors="coerce")            # noqa: E731
    d["chewer"], d["smoker"], d["drinker"] = num("R_CHEWEVER_MOD"), num("R_EVERSMOK_MOD"), num("R_EVERDRINK_MOD")
    d["intensity"] = num("R_CHEW_AVE_INTENSITY_MOD").where(d["chewer"] == 1)            # quids per day
    d["duration"] = num("R_CHEW_DURATION_MOD").where(d["chewer"] == 1)                  # years
    d["quid_years"] = (d["intensity"] * d["duration"]).where(d["chewer"] == 1, 0.0)
    d["pack_years"] = (num("R_CIG_AVE_INTENSITY_MOD") * num("R_CIG_DURATION_MOD") / 20.0).where(d["smoker"] == 1, 0.0)
    d["drinks_week"] = num("ALCDPW_MOD").where(d["drinker"] == 1, 0.0)
    if d["chewer"].isna().any() or (d.loc[d["chewer"] == 1, "quid_years"].fillna(0) <= 0).any():
        stop("chewing status missing, or an ever-chewer without a positive quid-years value")
    d["l2_quid"], d["l2_pack"], d["l2_drinks"] = np.log2(1 + d["quid_years"]), np.log2(1 + d["pack_years"]), np.log2(1 + d["drinks_week"])
    d["l2_quid_pos"] = np.log2(d["quid_years"].where(d["chewer"] == 1))                 # literal doubling, ever-chewers only
    cuts = d.loc[d["chewer"] == 1, "quid_years"].quantile([1 / 3, 2 / 3]).tolist()
    d["group"] = np.where(d["chewer"] == 0, "Never", np.where(d["quid_years"] <= cuts[0], "T1", np.where(d["quid_years"] <= cuts[1], "T2", "T3")))
    d.attrs["cuts"] = cuts
    current = tw["R_CHEWCURR_MOD"].astype(str).str.strip().eq("1")
    d["current_chewer"] = current.astype(float).where(d["chewer"] == 1)
    d["years_since_quit"] = (d["age"] - num("R_CHEWQUIT_MOD")).where(~current, 0.0).where(d["chewer"] == 1)
    if (d["years_since_quit"] < 0).any():
        stop("a quitting age above the age at recruitment")
    d["duration10"], d["quit10"] = d["duration"] / 10.0, d["years_since_quit"] / 10.0
    d["l2_intensity"] = np.log2(d["intensity"])
    # Figure 2: one-hit calls and functional (biallelic) calls
    ps = pd.read_csv(INPUT["figure2_per_sample"], sep="\t", low_memory=False)
    ps["key"] = ps["sample"].map(norm)
    ps = ps.set_index("key").reindex(d.index)
    for g in DRIVERS:
        hit = ps[f"{g}_hit_types"].astype(str).str.strip().ne(".").astype(float)
        d[f"hit_{g}"] = hit.where(pd.to_numeric(ps[f"{g}_evaluable_one_hit"], errors="coerce").eq(1))
        if g in TSG:      # functional = biallelic inactivation of a tumour suppressor
            fun = pd.to_numeric(ps[f"{g}_biallelic"], errors="coerce").eq(1).astype(float)
        else:             # functional = activating alteration of an oncogene (the one-hit call)
            fun = hit
        d[f"fun_{g}"] = fun.where(pd.to_numeric(ps[f"{g}_evaluable_functional"], errors="coerce").eq(1))
    if d[[f"hit_{g}" for g in DRIVERS] + [f"fun_{g}" for g in DRIVERS]].isna().any().any():
        stop("a driver that is not evaluable in a TW tumour: the driver counts of panel c would not be comparable")
    d["n_hit"] = d[[f"hit_{g}" for g in DRIVERS]].sum(axis=1)
    d["n_fun"] = d[[f"fun_{g}" for g in DRIVERS]].sum(axis=1)
    tert = pd.read_csv(INPUT["tert_calls"], sep="\t")
    tert["key"] = tert["tumour"].map(norm)
    d["hit_TERT"] = tert.set_index("key")["C228T_or_C250T_status"].map({"mutant": 1.0, "wild_type": 0.0}).reindex(d.index)
    # Figure 3 burdens
    f3 = pd.read_csv(INPUT["figure3_per_tumour"], sep="\t", low_memory=False)
    f3["key"] = f3["patient"].map(norm)
    f3 = f3.set_index("key").reindex(d.index)
    ok = f3["CN_evaluable"].astype(str).str.lower().eq("true")
    n3 = lambda c: pd.to_numeric(f3[c], errors="coerce")             # noqa: E731
    d["fga"], d["loh"] = (100 * n3("FGA")).where(ok), (100 * n3("LOH_burden")).where(ok)
    d["aneuploidy"], d["sv_total"] = n3("aneuploidy_score").where(ok), n3("SV_total")
    for cls in ("SBS", "DBS", "ID", "CN"):
        m = pd.read_csv(INPUT[f"matrix_{cls}"], sep="\t", index_col=0)
        m.columns = [norm(c) for c in m.columns]
        d[f"n_{cls}"] = m.sum().reindex(d.index)
    d["tmb"] = (d["n_SBS"] + d["n_ID"]) / GENOME_MB
    d["log_tmb"], d["l2_tmb"] = np.log10(d["tmb"]), np.log2(d["tmb"])
    for c in ("n_SBS", "n_DBS", "n_ID", "n_CN", "sv_total"):
        d[f"log_{c}"] = np.log10(d[c] + 1)
    return d


def load_signatures(method, d):
    """log10(mutations + 1) of every SBS, DBS and ID signature; returns (table, list of (key, name, class))."""
    t, sigs = d.copy(), []
    for cls, key, sep in (("SBS", f"SBS_{method}_activities", "\t" if method == "SPA" else ","), ("DBS", "DBS_activities", "\t"), ("ID", "ID_activities", "\t")):
        a = pd.read_csv(INPUT[key], sep=sep, index_col=0)
        a.index = [norm(i) for i in a.index]
        a = a.reindex(d.index)
        for s in a.columns:
            if (a[s] > 0).sum() >= MIN_POSITIVE:
                t[f"sig_{s}"] = np.log10(a[s] + 1)
                sigs.append((f"sig_{s}", s, cls))
    return t, sigs


# ============================================================================ models
def design(sub, cols):
    X, names = [np.ones(len(sub))], ["intercept"]
    for c in cols:
        v = sub[c].to_numpy(float)
        if np.nanstd(v) > 0:
            X.append(v); names.append(c)
    X = np.column_stack(X)
    keep = [0]
    for j in range(1, X.shape[1]):
        if np.linalg.matrix_rank(X[:, keep + [j]]) > len(keep):
            keep.append(j)
    return X[:, keep], [names[j] for j in keep]


def _firth(X, y, fixed=None):
    beta, llf, ok, _ = fit_firth_logistic(X, y, fixed_zero_index=fixed)
    if ok:
        return beta, llf, True
    free = [i for i in range(X.shape[1]) if i != fixed]
    beta = np.array(beta, float)
    for _ in range(2000):                               # half steps on the same Firth score equations
        info, score, _ll = _firth_state(X, y, beta)
        if np.max(np.abs(score[free])) < 1e-8:
            ok = True
            break
        step = np.linalg.solve(info[np.ix_(free, free)], score[free])
        if np.max(np.abs(step)) > 5:
            step *= 5 / np.max(np.abs(step))
        beta[free] += 0.5 * step
    return beta, float(_firth_state(X, y, beta)[2]), ok


EMPTY = dict(beta=np.nan, se=np.nan, p=np.nan, n=0, note="")


def fit_binary(df, y, x, covs):
    """Firth logistic regression of y on x. beta = log odds ratio."""
    sub = df.dropna(subset=[y, x] + covs)
    yy = sub[y].to_numpy(float)
    res = dict(EMPTY, n=len(sub))
    for level, tag in ((1, "exposed"), (0, "unexposed")):
        g = sub[sub[x] == level]
        res[f"n_{tag}"], res[f"events_{tag}"] = len(g), int(g[y].sum())
    if yy.sum() < MIN_EVENTS or (1 - yy).sum() < MIN_EVENTS:
        return dict(res, note=f"not tested: fewer than {MIN_EVENTS} tumours with or without the event")
    X, names = design(sub, [x] + covs)
    if x not in names:
        return dict(res, note="not tested: exposure does not vary")
    j = names.index(x)
    beta, llf, ok1 = _firth(X, yy)
    se = float(np.sqrt(np.linalg.inv(_firth_state(X, yy, beta)[0])[j, j]))
    _, ll0, ok2 = _firth(X, yy, fixed=j)
    return dict(res, beta=float(beta[j]), se=se, p=float(chi2.sf(max(0.0, 2 * (llf - ll0)), 1)),
                note="" if (ok1 and ok2) else "Firth fit did not converge")


def fit_quant(df, y, x, covs):
    """OLS of y on x with HC3 standard errors. beta = difference in y (exposed - unexposed)."""
    sub = df.dropna(subset=[y, x] + covs)
    yy = sub[y].to_numpy(float)
    res = dict(EMPTY, n=len(sub), n_exposed=int((sub[x] == 1).sum()), n_unexposed=int((sub[x] == 0).sum()))
    res["median_exposed"] = float(sub.loc[sub[x] == 1, y].median()) if res["n_exposed"] else np.nan
    res["median_unexposed"] = float(sub.loc[sub[x] == 0, y].median()) if res["n_unexposed"] else np.nan
    X, names = design(sub, [x] + covs)
    dfree = len(yy) - X.shape[1]
    if x not in names or dfree < 5 or np.std(yy) == 0:
        return dict(res, note="not tested: exposure or endpoint does not vary")
    j = names.index(x)
    xtx = np.linalg.inv(X.T @ X)
    beta = xtx @ X.T @ yy
    resid = yy - X @ beta
    h = np.einsum("ij,jk,ik->i", X, xtx, X)
    meat = (X * (resid / (1 - h))[:, None] ** 2).T @ X
    se = float(np.sqrt((xtx @ meat @ xtx)[j, j]))
    return dict(res, beta=float(beta[j]), se=se, p=float(2 * tdist.sf(abs(beta[j] / se), dfree)), sd_y=float(np.std(yy, ddof=1)))




def fit_count(df, y, x, covs):
    """Poisson regression (log link) of a count on x, robust (sandwich, HC0) standard errors. beta = log rate ratio."""
    sub = df.dropna(subset=[y, x] + covs)
    yy = sub[y].to_numpy(float)
    X, names = design(sub, [x] + covs)
    res = dict(EMPTY, n=len(sub))
    if x not in names or yy.sum() == 0:
        return dict(res, note="not tested")
    beta = np.zeros(X.shape[1]); beta[0] = np.log(yy.mean())
    for _ in range(200):
        mu = np.exp(X @ beta)
        step = np.linalg.solve(X.T @ (X * mu[:, None]), X.T @ (yy - mu))
        beta = beta + step
        if np.max(np.abs(step)) < 1e-10:
            break
    mu = np.exp(X @ beta)
    bread = np.linalg.inv(X.T @ (X * mu[:, None]))
    cov = bread @ (X.T @ (X * ((yy - mu) ** 2)[:, None])) @ bread
    j = names.index(x)
    se = float(np.sqrt(cov[j, j]))
    return dict(res, beta=float(beta[j]), se=se, p=float(2 * normal.sf(abs(beta[j] / se))))


def bh(p):
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    ok = np.where(~np.isnan(p))[0]
    if len(ok):
        order = ok[np.argsort(p[ok])]
        ranked = p[order] * len(ok) / np.arange(1, len(ok) + 1)
        q[order] = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1.0)
    return q




FIT = {"binary": fit_binary, "count": fit_count, "log": fit_quant, "linear": fit_quant}


def effect(kind, beta, se):
    """Effect and 95% CI on the reporting scale: ratio for binary / count / log endpoints, difference for linear."""
    lo, hi = beta - 1.96 * se, beta + 1.96 * se
    if kind in ("binary", "count"):
        return np.exp(beta), np.exp(lo), np.exp(hi)
    if kind == "log":
        return 10 ** beta, 10 ** lo, 10 ** hi
    return beta, lo, hi


EFFECT_NAME = {"binary": "odds ratio", "count": "rate ratio", "log": "fold change", "linear": "difference"}


def exposure_models(t, endpoints, extra=(), label=""):
    """Each endpoint in one model with the three exposures; one row per endpoint x exposure."""
    rows = []
    for key, name, kind in endpoints:
        for x, habit, unit, _ in EXPOSURES:
            covs = [k for k in EXPO_KEYS if k != x] + BASE + list(extra)
            f = FIT[kind](t, key, x, covs)
            est, lo, hi = effect(kind, f["beta"], f["se"])
            rows.append(dict(endpoint=key, label=name, kind=kind, exposure=habit, unit=f"per unit of log2(1 + {unit})", model=label,
                             n=f["n"], events=int(t.loc[t[[key, x] + covs].notna().all(axis=1), key].sum()) if kind == "binary" else np.nan,
                             beta=f["beta"], se=f["se"], effect=est, ci_low=lo, ci_high=hi, effect_name=EFFECT_NAME[kind], p=f["p"],
                             sd_y=f.get("sd_y", np.nan), covariates=", ".join(covs), note=f["note"]))
    res = pd.DataFrame(rows)
    res["q_global"] = bh(res["p"])
    res["q_family"] = np.nan
    for h in res["exposure"].unique():
        m = res["exposure"] == h
        res.loc[m, "q_family"] = bh(res.loc[m, "p"])
    return res


def panel_a(t):
    genes = [(f"hit_{g}", g, "binary") for g in DRIVERS + ["TERT"]]
    with_tmb = exposure_models(t, genes, extra=["l2_tmb"], label="with log2 TMB (displayed, filled)")
    without = exposure_models(t, genes, label="without TMB (displayed, open)")
    functional = exposure_models(t, [(f"fun_{g}", g, "binary") for g in TSG], extra=["l2_tmb"], label="functional (biallelic) endpoint, with log2 TMB")
    # sensitivity: ever-chewers only, log2(quid-years) = a literal doubling
    ch = t[t["chewer"] == 1]
    rows = []
    for key, name, kind in genes:
        for extra, lab in ((["l2_tmb"], "ever-chewers only, log2(quid-years), with log2 TMB"), ([], "ever-chewers only, log2(quid-years), without TMB")):
            covs = ["l2_pack", "l2_drinks"] + BASE + extra
            f = fit_binary(ch, key, "l2_quid_pos", covs)
            est, lo, hi = effect(kind, f["beta"], f["se"])
            rows.append(dict(endpoint=key, label=name, kind=kind, exposure="Betel quid", unit="per doubling of quid-years", model=lab, n=f["n"],
                             events=int(ch.loc[ch[[key, "l2_quid_pos"] + covs].notna().all(axis=1), key].sum()), beta=f["beta"], se=f["se"],
                             effect=est, ci_low=lo, ci_high=hi, effect_name="odds ratio", p=f["p"], covariates=", ".join(covs), note=f["note"]))
    return with_tmb, without, pd.concat([with_tmb, without, functional, pd.DataFrame(rows)], ignore_index=True)


def panel_c(t):
    rows = []
    for key, name in (("n_hit", "One-hit alterations"), ("n_fun", "Functional alterations")):
        for extra, lab in ((["l2_tmb"], "with log2 TMB"), ([], "without TMB")):
            r = exposure_models(t, [(key, name, "count")], extra=extra, label=lab)
            rows.append(r)
    res = pd.concat(rows, ignore_index=True)
    summ = t.groupby("group")[["n_hit", "n_fun", "quid_years"]].agg(["count", "median", "mean", "min", "max"]).reindex(GROUPS)
    summ.columns = ["_".join(c) for c in summ.columns]
    return res, summ.reset_index()


def panel_d(t):
    """Ever-chewers: duration, intensity and time since quitting in the same model."""
    ch = t[t["chewer"] == 1]
    names = {"hit_FAT1": "$\\mathcal{FAT1}$", "hit_EPHA2": "$\\mathcal{EPHA2}$", "hit_PIK3CA": "$\\mathcal{PIK3CA}$",
             "n_hit": "Altered drivers (n)", "log_tmb": "TMB", "log_sv_total": "SV"}
    rows = []
    for key, kind in PANEL_D:
        variants = (("displayed", ["l2_tmb"] if kind in ("binary", "count") else []),) + ((("without TMB", []),) if kind in ("binary", "count") else ())
        for lab, extra in variants:
            for x, term, unit in D_TERMS:
                covs = [k for k, _, _ in D_TERMS if k != x] + ["l2_pack", "l2_drinks"] + BASE + extra
                f = FIT[kind](ch, key, x, covs)
                est, lo, hi = effect(kind, f["beta"], f["se"])
                rows.append(dict(endpoint=key, label=names[key], kind=kind, term=term, unit=unit, model=lab, n=f["n"], beta=f["beta"], se=f["se"],
                                 effect=est, ci_low=lo, ci_high=hi, effect_name=EFFECT_NAME[kind], p=f["p"], covariates=", ".join(covs), note=f["note"]))
    res = pd.DataFrame(rows)
    shown = res["model"] == "displayed"
    res["q_global"] = np.nan
    res.loc[shown, "q_global"] = bh(res.loc[shown, "p"])
    return res


# ============================================================================ drawing
def letter(fig, x, y, s):
    if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1":
        return
    fig.text(x, y, s, fontsize=9, fontweight="bold", ha="left", va="bottom")


def note(fig, x, y, s):
    fig.text(x, y, s, fontsize=5.0, style="italic", ha="right", va="bottom")


def p_text(p):
    return "P < 0.001" if p < 0.001 else f"P = {p:.3f}" if p < 0.01 else f"P = {p:.2f}"


def clipped_bar(ax, y, est, lo, hi, xlo, xhi, colour, size=3.2, hollow=False):
    if np.isnan(est):
        return
    ax.plot([max(lo, xlo), min(hi, xhi)], [y, y], color=colour, linewidth=0.8, solid_capstyle="butt", zorder=2)
    if lo < xlo:
        ax.plot(xlo, y, marker="<", markersize=2.4, color=colour, clip_on=False, zorder=3)
    if hi > xhi:
        ax.plot(xhi, y, marker=">", markersize=2.4, color=colour, clip_on=False, zorder=3)
    if xlo <= est <= xhi:
        ax.plot(est, y, marker="s", markersize=size, color=colour, markerfacecolor="white" if hollow else colour,
                markeredgewidth=0.7, zorder=4)




def ratio_axis(ax, lo, hi, ticks):
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    ax.axvline(1, color="0.6", linewidth=0.5)
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)


def draw_panel_a(fig, with_tmb, without):
    tested = with_tmb[(with_tmb["exposure"] == "Betel quid") & with_tmb["p"].notna()].sort_values("beta", ascending=False)
    genes = tested["endpoint"].tolist()
    left, width, gap, bottom, height = 0.105, 0.108, 0.014, 0.632, 0.300
    xlo, xhi = 0.4, 2.5
    for k, (x, habit, unit, col) in enumerate(EXPOSURES):
        ax = fig.add_axes([left + k * (width + gap), bottom, width, height])
        for i, g in enumerate(genes):
            # only the TMB-adjusted model is drawn; the model without TMB is in the source table
            r = with_tmb[(with_tmb["endpoint"] == g) & (with_tmb["exposure"] == habit)].iloc[0]
            clipped_bar(ax, i, r["effect"], r["ci_low"], r["ci_high"], xlo, xhi, col, size=2.8)
            if r["p"] < ALPHA:      # nominal effects: the global q, written on the side away from the estimate
                right = r["effect"] < 1
                ax.text(0.985 if right else 0.015, i, f"q = {r['q_global']:.2f}", transform=ax.get_yaxis_transform(),
                        fontsize=4.6, va="center", ha="right" if right else "left", color=col)
        ax.set_ylim(len(genes) - 0.4, -0.7)
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels([ital(with_tmb.loc[with_tmb["endpoint"] == g, "label"].iloc[0]) for g in genes] if k == 0 else [], fontsize=5.3)
        ratio_axis(ax, xlo, xhi, [0.5, 1, 2])
        ax.set_title(f"{habit}\n({unit})", fontsize=5.8, pad=3, color=col)
        if k == 1:
            ax.set_xlabel("Odds ratio per unit of $\\log_{2}$(1 + dose)")
    note(fig, 0.485, 0.972, "Adjusted for age, sex, tumour purity, primary site, stage, the other two exposures and TMB")
    letter(fig, 0.008, 0.972, "a")
    return genes


def boxes(ax, t, col, logy):
    for i, g in enumerate(GROUPS):
        v = t.loc[t["group"] == g, col].dropna().to_numpy(float)
        ax.boxplot([v], positions=[i], widths=0.62, patch_artist=True, showfliers=False, medianprops=dict(color="black", linewidth=0.8),
                   boxprops=dict(facecolor=GROUP_COLOUR[g], edgecolor="0.2", linewidth=0.5), whiskerprops=dict(color="0.2", linewidth=0.5),
                   capprops=dict(color="0.2", linewidth=0.5))
        rng = np.random.default_rng(7 + i)
        ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=2.2, color="0.15", alpha=0.55, linewidths=0, zorder=3)
    if logy:
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_xticks(range(len(GROUPS)))
    ax.set_xticklabels(GROUPS, fontsize=5.3)
    ax.set_xlim(-0.6, len(GROUPS) - 0.4)


def draw_panel_b(fig, t, res):
    left, width, gap = 0.585, 0.105, 0.040
    for k, (col, ylabel, logy, key) in enumerate(BOXES_B):
        ax = fig.add_axes([left + k * (width + gap), 0.812, width, 0.120])
        boxes(ax, t, col, logy)
        ax.set_ylabel(ylabel, labelpad=1.5)
        r = res[(res["endpoint"] == key) & (res["exposure"] == "Betel quid")].iloc[0]
        txt = (f"{r['effect']:.2f}-fold per unit" if r["kind"] == "log" else f"{r['effect']:+.1f} per unit") + f"\n{p_text(r['p'])}"
        ax.set_title(txt, fontsize=5.0, pad=2.5, color="#B5443F" if r["p"] < ALPHA else "0.25")
        if k == 1:
            ax.set_xlabel("Betel quid dose (never-chewers; tertiles of quid-years)")
    # adjusted effect of each exposure on every burden, in SD of the endpoint
    ax = fig.add_axes([0.640, 0.632, 0.300, 0.104])
    shown = [b for b in BURDENS if b[0] not in ("log_n_CN", "aneuploidy")]
    for i, (key, name, kind) in enumerate(shown):
        for (x, habit, unit, col), dy in zip(EXPOSURES, (-0.26, 0.0, 0.26)):
            r = res[(res["endpoint"] == key) & (res["exposure"] == habit)].iloc[0]
            b, lo, hi = r["beta"] / r["sd_y"], (r["beta"] - 1.96 * r["se"]) / r["sd_y"], (r["beta"] + 1.96 * r["se"]) / r["sd_y"]
            ax.plot([i + dy, i + dy], [lo, hi], color=col, linewidth=0.8, zorder=2)
            ax.plot(i + dy, b, marker="s", markersize=2.6, color=col, zorder=3)
            if r["p"] < ALPHA:
                ax.text(i + dy, hi + 0.012, "*", fontsize=5.6, ha="center", va="bottom", color=col)
    ax.axhline(0, color="0.6", linewidth=0.5)
    ax.set_xticks(range(len(shown)))
    ax.set_xticklabels([b[1].replace(" (%)", "").replace("Genome altered", "FGA").replace("Aneuploidy score", "Aneuploidy") for b in shown], fontsize=5.0, rotation=35, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(shown) - 0.4)
    ax.set_ylabel("Standardised effect\nper unit of $\\log_{2}$(1 + dose)", labelpad=1.5)
    handles = [Line2D([0], [0], marker="s", linestyle="-", linewidth=0.8, markersize=2.8, color=c, label=f"{h} ({u})") for _, h, u, c in EXPOSURES]
    fig.legend(handles=handles, loc="lower right", bbox_to_anchor=(0.985, 0.741), ncol=3, frameon=False, fontsize=5.2, handletextpad=0.3, columnspacing=0.9, borderaxespad=0)   # key of the lower plot
    note(fig, 0.985, 0.972, NOTE_3)
    if os.environ.get("OSCC_PANEL_B_LOWER_NOTE") == "1":          # set in run_main_figures.sh
        fig.text(0.985, 0.757, NOTE_3, fontsize=4.5, style="italic", ha="right", va="bottom")   # 5.6 pt at 1.25 x
    letter(fig, 0.515, 0.972, "b")


def draw_panel_c(fig, t, res):
    for k, (col, title) in enumerate((("n_hit", "One-hit alterations"), ("n_fun", "Functional alterations"))):
        ax = fig.add_axes([0.075 + k * 0.215, 0.390, 0.175, 0.150])
        boxes(ax, t, col, False)
        ax.set_ylim(-0.4, max(t["n_hit"].max(), t["n_fun"].max()) + 0.6)
        if k == 0:
            ax.set_ylabel("Altered drivers per tumour", labelpad=1.5)
        # the TMB-adjusted model only (the model without TMB is in the source table)
        r = res[(res["endpoint"] == col) & (res["exposure"] == "Betel quid") & (res["model"] == "with log2 TMB")].iloc[0]
        trend = p_text(r["p"]).replace("P ", "$P_{\\mathrm{trend}}$ ", 1)
        ax.set_title(title + "\n" + (trend if r["p"] < ALPHA else "$\\,$"), fontsize=5.4, pad=2.5, loc="left")      # trend P of the dose, written when below 0.05; an empty second line otherwise, so both titles sit at the same height
    fig.text(0.270, 0.368, "Betel quid dose (never-chewers; tertiles of quid-years)", fontsize=5.5, ha="center", va="top")
    note(fig, 0.455, 0.568, "Adjusted for age, sex, tumour purity, primary site, stage,\npack-years, drinks/week and TMB")
    letter(fig, 0.008, 0.568, "c")


def draw_panel_d(fig, res):
    shown = res[res["model"] == "displayed"]
    keys = [k for k, _ in PANEL_D]
    left, width, gap = 0.640, 0.098, 0.016
    xlo, xhi = 0.25, 4.0
    for k, (x, term, unit) in enumerate(D_TERMS):
        ax = fig.add_axes([left + k * (width + gap), 0.390, width, 0.140])
        for i, key in enumerate(keys):
            r = shown[(shown["endpoint"] == key) & (shown["term"] == term)].iloc[0]
            col = C_DRIVER if r["kind"] in ("binary", "count") else C_BURDEN
            if np.isnan(r["p"]):
                ax.text(1, i, "not estimable", fontsize=4.6, ha="center", va="center", color="0.45")
            else:
                clipped_bar(ax, i, r["effect"], r["ci_low"], r["ci_high"], xlo, xhi, col, size=2.8)
                if r["p"] < ALPHA:
                    ax.text(1.02, i, "*", transform=ax.get_yaxis_transform(), fontsize=5.6, va="center", ha="left", color=col, clip_on=False)
        ax.set_ylim(len(keys) - 0.4, -0.7)
        ax.set_yticks(range(len(keys)))
        ax.set_yticklabels([shown.loc[shown["endpoint"] == key, "label"].iloc[0] for key in keys] if k == 0 else [], fontsize=5.3)
        ratio_axis(ax, xlo, xhi, [0.5, 1, 2])
        ax.set_title(f"{term}\n({unit})", fontsize=5.4, pad=3)
        if k == 1:
            ax.set_xlabel("Odds ratio, rate ratio or fold change")
    note(fig, 0.985, 0.568, "Adjusted for age, sex, tumour purity, primary site, stage, pack-years,\ndrinks/week and the other two terms; driver endpoints also for TMB")
    letter(fig, 0.515, 0.568, "d")


def draw_panel_e(fig, res, sigs):
    ax = fig.add_axes([0.075, 0.138, 0.910, 0.190])
    ylo, yhi = 0.4, 2.5
    names = [s[1] for s in sigs]
    for i, (key, name, cls) in enumerate(sigs):
        for (x, habit, unit, col), dx in zip(EXPOSURES, (-0.26, 0.0, 0.26)):
            r = res[(res["endpoint"] == key) & (res["exposure"] == habit)].iloc[0]
            lo, hi = max(r["ci_low"], ylo), min(r["ci_high"], yhi)
            ax.plot([i + dx, i + dx], [lo, hi], color=col, linewidth=0.8, zorder=2)
            if r["ci_high"] > yhi:
                ax.plot(i + dx, yhi, marker="^", markersize=2.4, color=col, clip_on=False, zorder=3)
            if r["ci_low"] < ylo:
                ax.plot(i + dx, ylo, marker="v", markersize=2.4, color=col, clip_on=False, zorder=3)
            if ylo <= r["effect"] <= yhi:
                ax.plot(i + dx, r["effect"], marker="s", markersize=2.6, color=col, zorder=4)
            if r["p"] < ALPHA:
                ax.text(i + dx, min(hi * 1.03, yhi * 1.03), "q" if r["q_global"] < ALPHA else "*", fontsize=5.6 if r["q_global"] >= ALPHA else 5.0,
                        fontweight="bold" if r["q_global"] < ALPHA else "normal", ha="center", va="bottom", color=col, clip_on=False)
    ax.axhline(1, color="0.6", linewidth=0.5)
    classes = [s[2] for s in sigs]
    for i in range(1, len(sigs)):
        if classes[i] != classes[i - 1]:
            ax.axvline(i - 0.5, color="0.8", linewidth=0.5, linestyle=(0, (3, 2)))
    ax.set_yscale("log")
    ax.set_ylim(ylo, yhi)
    ax.set_yticks([0.5, 1, 2])
    ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.set_xticks(range(len(sigs)))
    ax.set_xticklabels(names, fontsize=5.2, rotation=90)
    ax.set_xlim(-0.7, len(sigs) - 0.3)
    ax.set_ylabel("Fold change in signature burden\nper unit of $\\log_{2}$(1 + dose)", labelpad=1.5)
    note(fig, 0.985, 0.338, NOTE_3)
    handles = [Line2D([0], [0], marker="s", linestyle="-", linewidth=0.8, markersize=2.8, color=c, label=f"{h} ({u})") for _, h, u, c in EXPOSURES]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.075, 0.337), ncol=3, frameon=False, fontsize=5.2, handletextpad=0.3, columnspacing=0.9, borderaxespad=0)   # same key as the lower plot of panel b
    letter(fig, 0.008, 0.338, "e")


# ============================================================================ legend
def write_legend(method, t, a_with, a_without, a_all, b, c, d, e, sigs, genes):
    cuts = t.attrs["cuts"]
    n = {g: int((t["group"] == g).sum()) for g in GROUPS}
    comp = t.dropna(subset=EXPO_KEYS + BASE)

    def top(res, k=4):
        s = res[res["p"].notna()].sort_values("p").head(k)
        return "; ".join(f"{plain(r['label'])} ~ {r['exposure'].lower()} {r['effect']:.2f} ({r['ci_low']:.2f}-{r['ci_high']:.2f}), P = {r['p']:.2g}, q = {r['q_global']:.2g}" for _, r in s.iterrows())

    def row(res, endpoint, exposure="Betel quid", **kw):
        m = (res["endpoint"] == endpoint) & (res["exposure"] == exposure)
        for k_, v_ in kw.items():
            m &= res[k_] == v_
        r = res[m].iloc[0]
        return f"{r['effect']:.2f} ({r['ci_low']:.2f}-{r['ci_high']:.2f}), P = {r['p']:.2g}"

    nq = lambda res: int((res["q_global"] < ALPHA).sum())           # noqa: E731
    dshown = d[d["model"] == "displayed"]
    d_txt = "; ".join(f"{plain(r['label'])} ~ {r['term'].lower()} {r['effect']:.2f} ({r['ci_low']:.2f}-{r['ci_high']:.2f}), P = {r['p']:.2g}"
                      for _, r in dshown[dshown["p"] < ALPHA].iterrows()) or "none"
    ch = t[t["chewer"] == 1]
    text = f"""Figure 6 | Betel-quid dose-response ({method} assignment of SBS signatures; only panel e depends on it).
All analyses are within TW ({len(t)} tumours: {int((t.chewer == 1).sum())} ever-chewers, {int((t.chewer == 0).sum())} never-chewers; {len(comp)} with complete exposure data, {len(t) - len(comp)} without a drinks/week value are left out of the models). Cumulative exposures: betel quid in quid-years (quids per day x years; median among chewers {ch.quid_years.median():.0f}, range {ch.quid_years.min():.0f}-{ch.quid_years.max():.0f}), tobacco in pack-years and alcohol in drinks per week. Zero handling: each exposure enters as log2(1 + dose), never-exposed patients at 0; one unit is a doubling of (1 + dose), close to a doubling of the dose only for doses well above 1. Dose groups: never-chewers (n = {n['Never']}) and tertiles of quid-years among chewers (T1 <= {cuts[0]:.0f}, n = {n['T1']}; T2 <= {cuts[1]:.0f}, n = {n['T2']}; T3 above, n = {n['T3']}); the groups are descriptive, every test uses the continuous exposure.

a, Per-gene exposure effects. One Firth-penalised logistic model per driver (one-hit alteration, at least {MIN_EVENTS} altered and {MIN_EVENTS} unaltered tumours; {len(genes)} of {len(DRIVERS) + 1} genes including the TERT promoter) with the three exposures together. Squares and lines, odds ratio and 95% CI per unit of log2(1 + dose), from the model that also contains log2 TMB; the same model without TMB (TMB may lie on the causal path from exposure to driver) is in the source table, Extended Data Fig. 10 and Supplementary Fig. 10. Genes are ordered by the betel quid effect. For effects with P < 0.05 the global q is printed (Benjamini-Hochberg over the {int(a_with.p.notna().sum())} gene x exposure tests; {nq(a_with)} with q < 0.05). Smallest P, TMB-adjusted: {top(a_with)}. FAT1 and betel quid: with TMB {row(a_with, 'hit_FAT1')}; without TMB {row(a_without, 'hit_FAT1')}. EPHA2: with TMB {row(a_with, 'hit_EPHA2')}; without {row(a_without, 'hit_EPHA2')}. PIK3CA: with TMB {row(a_with, 'hit_PIK3CA')}; without {row(a_without, 'hit_PIK3CA')}. {NOTE_3} and log2 TMB.

b, Burden dose-response. Top, TMB ((SBS + indels) / 3300 Mb), genome altered and structural variants by dose group (boxes, median and quartiles; whiskers, 1.5 x IQR; points, tumours); above each plot, the adjusted effect of betel quid per unit of log2(1 + quid-years) (fold change, or percentage points for genome altered) and its P. Bottom, adjusted effect of each exposure on every burden, in standard deviations of the endpoint per unit of log2(1 + dose) (ordinary least squares, HC3 standard errors; counts and TMB on the log10 scale; lines, 95% CI; asterisk, P < 0.05). Global q < 0.05 in {nq(b)} of {int(b.p.notna().sum())} tests. Smallest P: {top(b)}. {NOTE_3}.

c, Driver burden. Number of the {len(DRIVERS)} drivers altered per tumour by dose group: left, one-hit alterations; right, functional alterations (biallelic inactivation of a tumour suppressor, or activating alteration of an oncogene). Above each plot, rate ratio (95% CI) per unit of log2(1 + quid-years) from Poisson regression with robust standard errors, with log2 TMB in the model; P for trend (the dose term) is written under the title when below 0.05. One-hit: {row(c, 'n_hit', model='with log2 TMB')}; without TMB {row(c, 'n_hit', model='without TMB')}. Functional: {row(c, 'n_fun', model='with log2 TMB')}; without TMB {row(c, 'n_fun', model='without TMB')}. Adjusted for age, sex, tumour purity, primary site, stage, pack-years, drinks/week and log2 TMB.

d, Duration, intensity and cessation among ever-chewers (n = {int(dshown.n.max())}; {int(ch.current_chewer.sum())} current chewers, time since quitting 0; quitters, median {ch.loc[ch.current_chewer == 0, 'years_since_quit'].median():.1f} years). Years of chewing (per 10 years), intensity (per doubling of quids per day) and time since quitting (per 10 years) are in the same model. Squares and lines, effect and 95% CI: odds ratio for the three genes, rate ratio for the number of altered drivers, fold change for TMB and SV. Asterisk, P < 0.05; global q < 0.05 (Benjamini-Hochberg over the {int(dshown.p.notna().sum())} tests) in {nq(dshown)}. Nominal P < 0.05: {d_txt}. Adjusted for age, sex, tumour purity, primary site, stage, pack-years, drinks/week and the other two terms; driver endpoints also for log2 TMB.

e, Signature dose-response. Fold change in signature burden (log10(mutations + 1)) per unit of log2(1 + dose), for each SBS, DBS and ID signature present in at least {MIN_POSITIVE} TW tumours ({len(sigs)} signatures), from the same three-exposure model as a (without TMB). Lines, 95% CI; asterisk, P < 0.05; q, global q < 0.05 (Benjamini-Hochberg over the {int(e.p.notna().sum())} signature x exposure tests; n = {nq(e)}). Smallest P: {top(e, 6)}. {NOTE_3}.

Method notes. Source tables hold every model: the functional (biallelic) endpoint per gene, the ever-chewer-only models with log2(quid-years) (a literal doubling), the family q (within each exposure) and the models with and without TMB. Exposure coefficients should be compared by their estimates and intervals, not by which of them reaches significance.
"""
    (OUT / f"Figure6_{method}_legend.txt").write_text(text)


# ============================================================================ main
def main():
    use_arial()
    d = load_table()
    print("TW tumours:", len(d), "| chewers / never:", int((d.chewer == 1).sum()), "/", int((d.chewer == 0).sum()),
          "| tertile cut-offs (quid-years):", [round(c, 1) for c in d.attrs["cuts"]], "| groups:", d["group"].value_counts().reindex(GROUPS).to_dict())
    a_with, a_without, a_all = panel_a(d)
    b = exposure_models(d, BURDENS, label="without TMB")
    c, c_groups = panel_c(d)
    dd = panel_d(d)
    a_all.to_csv(OUT / "Figure6_panel_a_driver_effects.csv", index=False)
    b.to_csv(OUT / "Figure6_panel_b_burden_effects.csv", index=False)
    c.to_csv(OUT / "Figure6_panel_c_driver_burden.csv", index=False)
    c_groups.to_csv(OUT / "Figure6_dose_groups.csv", index=False)
    dd.to_csv(OUT / "Figure6_panel_d_duration_intensity_cessation.csv", index=False)
    for method in METHODS:
        t, sigs = load_signatures(method, d)
        t.attrs["cuts"] = d.attrs["cuts"]
        e = exposure_models(t, [(k_, n_, "log") for k_, n_, _ in sigs], label="without TMB")
        fig = plt.figure(figsize=(FIG_W, FIG_H))
        genes = draw_panel_a(fig, a_with, a_without)
        draw_panel_b(fig, d, b)
        draw_panel_c(fig, d, c)
        draw_panel_d(fig, dd)
        draw_panel_e(fig, e, sigs)
        for ext in ("png", "pdf"):
            fig.savefig(OUT / f"Figure6_{method}.{ext}", dpi=600, bbox_inches=mpl.transforms.Bbox.from_extents(0, CUT * FIG_H, FIG_W, FIG_H))
        plt.close(fig)
        e.to_csv(OUT / f"Figure6_{method}_panel_e_signature_effects.csv", index=False)
        write_legend(method, t, a_with, a_without, a_all, b, c, dd, e, sigs, genes)
        print(f"{method}: {len(sigs)} signatures; wrote {OUT / f'Figure6_{method}.png'}")
    print("done")


if __name__ == "__main__":
    main()
