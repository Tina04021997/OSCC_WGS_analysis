#!/usr/bin/env python3
"""Figure 5 - Exposures and the genome.

Run:   python make_figure5.py                      reads the copies in inputs/
       python make_figure5.py --refresh-inputs     first copies every input again from ORIGIN
       python make_figure5.py --rerun-simulation   repeats the panel c simulation (a few minutes)

Two versions are written, one per SBS assignment method:
  out/Figure5_SPA.png/.pdf   and   out/Figure5_MSA.png/.pdf

Panels
  a  Binary chewing comparison within TW (ever-chewers against never-chewers), one model per
     endpoint: drivers and TERT, genome structure (CN, SV, WGD, ecDNA, complex events,
     clustered mutations; Y loss is left out), burdens and signatures. Two aligned volcano plots, because the
     effect scales differ: binary endpoints (odds ratio) and quantitative endpoints
     (standardised difference).
  b  Positive controls: tobacco (SBS92, SBS109, ID3 against smoking) and alcohol (DBS4, SBS16
     against drinking), in TW with the panel a covariates, in TCGA, in Mutographs and pooled.
  c  Betel signature null: chewing effect and 95% CI for every SBS, DBS and ID signature with
     the minimum detectable effect (80% power), and a spike-in simulation of how large a novel
     chewing signature would have to be to be recovered.
  d  Forest of the prespecified driver and signature endpoints plus the leading other
     endpoints of panel a: effect, 95% CI, n and q.
  e  ALDH2 x alcohol is evaluated here: SBS16 assignment
     and the drinking x rs671 interaction (out/Figure5_<method>_ALDH2_alcohol.csv) and the
     transcriptional strand bias of T>C at ATN, the SBS16 channels, from the SBS288 matrix
     (out/Figure5_ALDH2_strand_bias_models.csv and _groups.csv). It is not drawn (see the
     legend for why).

Models (endpoint-appropriate, one common covariate set)
  binary endpoint        Firth-penalised logistic regression (code of the Figure 2 oncoplot):
                         odds ratio, Wald 95% CI, penalised likelihood-ratio P
  quantitative endpoint  ordinary least squares, HC3 standard errors (as Figure 4 panel d);
                         counts and burdens as log10(x + 1) or log10(x), fractions untransformed
  covariates             age, sex, tumour purity, smoking, alcohol, primary site (Buccal /
                         Tongue / Others), stage (Early I-II / Late III-IV or unknown): the
                         coding of Figures 1-3. No TMB (TMB may lie on the causal path).
  multiple testing       Benjamini-Hochberg over every tested endpoint of panel a (global q)
                         and within each endpoint family (family q)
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
from scipy.optimize import nnls
from scipy.stats import chi2, mannwhitneyu, norm as normal, t as tdist

# ============================================================================ INPUT
HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]       # Cancer_NIH_TCGA_Mutograph/
IN = HERE / "inputs"
OUT = HERE / "out"
_F4 = "Figure4_revision/inputs/"         # the Figure 4 copies (byte-identical to their originals)
_X = "Mutational_signature/"
ORIGIN = {  # key: (file name in inputs/, where it comes from, relative to the project folder)
    "profile_TW":         ("profile_TW_OSCC.txt", "Figures/inputs/profiles/profile_TW_OSCC.txt"),                     # chewing (R_CHEWEVER_MOD)
    "covariates":         ("covariates.tsv", "Figures/inputs/derived/covariates.tsv"),
    "figure2_per_sample": ("OSCC_Figure2.per_sample.tsv", "Figures/modules/driver_landscape/out/OSCC_Figure2.per_sample.tsv"),   # one-hit driver calls, CDKN2A homdel
    "figure3_per_tumour": ("Figure3_per_tumour.tsv", "Figures/modules/genome_architecture/out/Figure3_per_tumour.tsv"),            # WGD, FGA, LOH, SV, ecDNA, complex events, Y, clusters
    "tert_calls":         ("TERT_calls_per_tumour.tsv", "Figure3_revision/TERT_promoter/out/TERT_calls_per_tumour.tsv"),
    "gistic_lesions":     ("gistic_pooled_all_lesions.conf_95.txt", "GISTIC2/OSCC_pooled/all_lesions.conf_95.txt"),
    "gistic_samples":     ("gistic_pooled_sample_map.tsv", "GISTIC2/OSCC_pooled/OSCC_pooled.sample_map.tsv"),
    "peak_calls":         ("Figure3_peak_calls_per_tumour.tsv", "Figures/modules/genome_architecture/out/Figure3_peak_calls_per_tumour.tsv"),   # ASCAT event of each tumour at each pooled peak
    "firth_code":         ("oncoplot_TSG_oncogene_seperated_ver.py", "Figure2/oncoplot_TSG_oncogene_seperated_ver.py"),
    "rs671":              ("rs671_genotype_summary.csv", "Figure4/rs671_genotype_summary.csv"),
    # raw matrices and activities: the files of Figure 4
    "matrix_SBS":         ("matrix_SBS.all", "Figure4/SBS/SBS96_merged_OSCC_raw.all"),
    "matrix_SBS288":      ("matrix_SBS288.txt", _X + "output_extractor_OSCC_SBS288_30sig/SBS288/Samples.txt"),   # strand-resolved counts (the extractor's copy of its input matrix)
    "matrix_DBS":         ("matrix_DBS.all", "Figures/inputs/derived/DBS78_matrix_with_zero_tumours.all"),
    "matrix_ID":          ("matrix_ID.all", "Figure4/ID/ID83_concatenated_OSCC.all"),
    "matrix_CN":          ("matrix_CN.tsv", "CN_signature/SPMG_output/OSCC.CNV48.matrix.tsv"),
    "SBS_SPA_activities": ("SBS_SPA_activities.txt", "Figure4/SBS/Decompose_Solution_Activities.txt"),
    "SBS_MSA_activities": ("SBS_MSA_activities.csv", _X + "SPA_MSA/results/OSCC_COSMIC_v3.6/output_tables/OSCC_SBS_COSMIC/pruned_attribution_OSCC_SBS_COSMIC_SBS_abs_mutations.csv"),
    "SBS_fit_signatures": ("SBS_cosmic_signatures.txt", _X + "SPA/SBS288_OSCC_S16_cosmic_fit/Decompose_Solution/Signatures/Decompose_Solution_Signatures.txt"),
    "DBS_activities":     ("DBS_activities.txt", "Figures/inputs/derived/DBS78_activities_with_zero_tumours.txt"),
    "ID_activities":      ("ID_activities.txt", _X + "output_extractor_OSCC_ID83/ID83/Suggested_Solution/COSMIC_ID83_Decomposed_Solution/Activities/COSMIC_ID83_Activities.txt"),
    "CN_activities":      ("CN_activities.txt", "CN_signature/SPE_output/OSCC/CNV48/Suggested_Solution/COSMIC_CNV48_Decomposed_Solution/Activities/COSMIC_CNV48_Activities.txt"),
    "SV_activities":      ("SV_activities.txt", "SV_signature/SPE_output/OSCC/SV32/Suggested_Solution/COSMIC_SV32_Decomposed_Solution/Activities/COSMIC_SV32_Activities.txt"),
    # COSMIC v3.3 reference (only for SBS29, the tobacco-chewing signature spiked in panel c);
    # this file ships with SigProfilerAssignment and is copied into inputs/ once.
    "cosmic_reference":   ("COSMIC_v3.3_SBS_GRCh38.txt", None),
}
INPUT = {k: IN / v[0] for k, v in ORIGIN.items()}
COSMIC_REFERENCE_SOURCE = Path.home() / "opt/anaconda3/lib/python3.9/site-packages/SigProfilerAssignment/data/Reference_Signatures/GRCh38/COSMIC_v3.3_SBS_GRCh38.txt"


def stop(message):
    sys.exit(f"STOPPED: {message}")


if "--refresh-inputs" in sys.argv:
    IN.mkdir(exist_ok=True)
    for key_, (name_, source_) in ORIGIN.items():
        src = COSMIC_REFERENCE_SOURCE if source_ is None else PROJECT / source_
        if not src.exists():
            stop(f"--refresh-inputs: {src} not found")
        shutil.copy2(src, IN / name_)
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
HYPERMUTATORS = ("TCGA-F7-A624", "TCGA-D6-6516", "PD52703", "PD54138")      # dropped, as in Figure 4
GENOME_MB = 3300.0
COVS = ["age", "male", "purity", "smoking", "alcohol", "site_buccal", "site_tongue", "stage_late"]
ADJ_NOTE = "Adjusted for age, sex, tumour purity, smoking, alcohol, primary site and stage"
MIN_EVENTS = 5            # a binary endpoint is tested when >= 5 tumours have it and >= 5 do not
MIN_POSITIVE = 5          # a signature / count endpoint is tested when >= 5 tumours are above zero
ALPHA = 0.05
POWER = 0.80
TSG = ["AJUBA", "ANKRD11", "CASP8", "CDKN2A", "ELAVL1", "EP300", "EPHA2", "FAT1", "FAT4", "FBXW7", "HUWE1", "KMT2B",
       "KMT2C", "KMT2D", "MYH9", "NOTCH1", "NSD1", "PARD3", "PTPN14", "PTPRB", "RASA1", "TGFBR2", "TP53", "USP9X"]
ONCOGENES = ["HRAS", "MAPK1", "NFE2L2", "PIK3CA", "RAC1"]
DRIVERS = sorted(TSG + ONCOGENES)                                   # the 29 drivers of Figure 2
FOCAL = [("1q44 amp", "AMP", "1q44", None), ("2q21.2 del", "DEL", "2q21.2", None), ("3p14.2 del", "DEL", "3p14.2", None),
         ("4q35.2 del", "DEL", "4q35.2", 186_700_000), ("7p11.2 amp", "AMP", "7p11.2", None), ("8p23.2 del", "DEL", "8p23.2", None),
         ("9p21.3 del", "DEL", "9p21.3", None), ("11q13.3 amp", "AMP", "11q13.3", None), ("16q23.3 del", "DEL", "16q23.3", None)]
FAMILIES = ["Drivers", "Genome structure", "Burdens", "Signatures"]
FAMILY_COLOUR = {"Drivers": "#B5443F", "Genome structure": "#1B6F67", "Burdens": "#A66A00", "Signatures": "#5C4A9C"}
# panel d: endpoints fixed before looking at the results (keys of the endpoint table)
PRESPECIFIED = ["hit_FAT1", "hit_EPHA2", "hit_PIK3CA", "hit_KMT2B", "hit_TP53", "hit_CDKN2A", "hit_CASP8", "hit_NOTCH1",
                "hit_HRAS", "tert", "sig_SBS2", "sig_SBS13", "sig_SBS18", "sig_SBS92", "sig_SBS109", "sig_ID3",
                "sig_DBS4", "sig_SBS16"]
N_LEADING = 5             # other endpoints of panel a added to panel d, by smallest P
CONTROLS = [("Tobacco", "smoking", ["SBS92", "SBS109", "ID3"]), ("Alcohol", "alcohol", ["DBS4", "SBS16"])]
C_TOBACCO, C_ALCOHOL, C_BETEL = "#7A4A2A", "#5C4A9C", "#B5443F"
COHORT_COLOUR = {"TW": "#2B7CD7", "TCGA": "#1B946A", "Mutographs": "#AC6009", "Pooled": "#222222"}
# panel c simulation
SIM_SEED = 20261218
SIM_LEVELS = [0, 50, 100, 200, 400, 800, 1600]       # mean spiked mutations per chewer tumour
SIM_REPS = 20
SIM_RANKS = (7, 8)        # the TW chewer-only extraction chose 7 SBS signatures; 8 = one more
SIM_COSINE = 0.80         # a de novo component counts as the spiked signature at cosine >= 0.80
SIM_GAMMA_SHAPE = 2.0     # between-tumour spread of the spiked load (gamma, mean 1, CV 0.71)
FIG_W, FIG_H = 7.2, 9.3
D_UP = 0.024              # panel d is moved up by this share of the page; the same strip is cut from the bottom when saving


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
    """One row per tumour (339): covariates, chewing (TW only) and every non-signature endpoint."""
    cov = pd.read_csv(INPUT["covariates"], sep="\t")
    cov["key"] = cov["patient"].map(norm)
    cov["cohort"] = cov["cohort"].replace({"Mutograph": "Mutographs"})
    cov = cov[~cov["key"].isin(HYPERMUTATORS)].set_index("key")
    if "HNC3844" in cov.index or cov.index.duplicated().any():
        stop("covariate table: HNC3844 present or duplicated patients")
    d = pd.DataFrame(index=cov.index)
    d["cohort"] = cov["cohort"]
    d["age"] = pd.to_numeric(cov["Age"], errors="coerce")
    d["male"] = cov["Sex"].map({"Male": 1.0, "Female": 0.0})
    d["purity"] = pd.to_numeric(cov["Tumor_purity"], errors="coerce")
    d["coverage"] = pd.to_numeric(cov["Tumor_coverage"], errors="coerce")       # tumour coverage (x)
    d["smoking"] = cov["Smoking"].map({"Ever": 1.0, "Never": 0.0})
    d["alcohol"] = cov["Alcohol"].map({"Ever": 1.0, "Never": 0.0})
    d["site_buccal"] = (cov["Primary_site"] == "Buccal").astype(float)
    d["site_tongue"] = (cov["Primary_site"] == "Tongue").astype(float)
    d["stage_late"] = cov["Tumor_stage"].map({"Late": 1.0, "Early": 0.0})
    d["cohort_TCGA"] = (d["cohort"] == "TCGA").astype(float)
    d["cohort_Mutographs"] = (d["cohort"] == "Mutographs").astype(float)
    # chewing: recorded in TW only
    tw = pd.read_csv(INPUT["profile_TW"], sep="\t", low_memory=False)
    tw["key"] = tw["Patient"].map(norm)
    chew = pd.to_numeric(tw.set_index("key")["R_CHEWEVER_MOD"], errors="coerce")
    d["chewer"] = chew.reindex(d.index)
    if set(chew.index) != set(d.index[d["cohort"] == "TW"]) or chew.isna().any():
        stop("TW profile and covariate table list different patients, or chewing is missing")
    # Figure 2: one-hit driver calls, CDKN2A homozygous deletion
    ps = pd.read_csv(INPUT["figure2_per_sample"], sep="\t", low_memory=False)
    ps["key"] = ps["sample"].map(norm)
    ps = ps.set_index("key").reindex(d.index)
    for g in DRIVERS:
        hit = ps[f"{g}_hit_types"].astype(str).str.strip().ne(".").astype(float)
        d[f"hit_{g}"] = hit.where(pd.to_numeric(ps[f"{g}_evaluable_one_hit"], errors="coerce").eq(1))
    d["cdkn2a_homdel"] = ps["CDKN2A_homdel_class"].astype(str).ne("NONE").astype(float)
    # TERT promoter
    tert = pd.read_csv(INPUT["tert_calls"], sep="\t")
    tert["key"] = tert["tumour"].map(norm)
    d["tert"] = tert.set_index("key")["C228T_or_C250T_status"].map({"mutant": 1.0, "wild_type": 0.0}).reindex(d.index)
    # Figure 3
    f3 = pd.read_csv(INPUT["figure3_per_tumour"], sep="\t", low_memory=False)
    f3["key"] = f3["patient"].map(norm)
    f3 = f3.set_index("key").reindex(d.index)
    if f3["cohort"].isna().any():
        stop("tumours missing from the Figure 3 per-tumour table")
    ok = f3["CN_evaluable"].astype(str).str.lower().eq("true")
    num = lambda c: pd.to_numeric(f3[c], errors="coerce")            # noqa: E731
    d["wgd"] = (num("WGD") >= 1).astype(float).where(num("WGD").notna() & ok)
    d["fga"] = (100 * num("FGA")).where(ok)
    d["loh"] = (100 * num("LOH_burden")).where(ok)
    d["aneuploidy"] = num("aneuploidy_score").where(ok)
    d["sv_total"] = num("SV_total")
    d["ecdna"] = (num("amplicons_ecDNA") > 0).astype(float)
    d["bfb"] = (num("amplicons_BFB") > 0).astype(float)
    d["complex_amp"] = (num("amplicons_Complex_non-cyclic") > 0).astype(float)
    ct_ok = f3["chromothripsis_evaluable"].astype(str).str.lower().eq("true")
    d["chromothripsis"] = f3["chromothripsis_call"].astype(str).eq("high confidence").astype(float).where(ct_ok)
    d["y_loss"] = f3["Y_status"].map({"whole loss": 1.0, "partial loss": 1.0, "retained": 0.0})     # males with a result only
    d["kataegis"] = num("kataegis_events")
    d["omikli"] = num("omikli_events")
    # focal peaks of the pooled GISTIC2 run; call of a tumour = ASCAT event at the wide peak (Figures/peak_events.py)
    pc = pd.read_csv(INPUT["peak_calls"], sep="\t", dtype={"patient": str})
    pc["value"] = pc["event"].map(lambda e: np.nan if e == "not covered" else float(e != "none"))
    peak_call = pc.assign(patient=pc["patient"].map(norm)).pivot(index="patient", columns="peak", values="value")
    raw = pd.read_csv(INPUT["gistic_lesions"], sep="\t", dtype=str)
    raw = raw.loc[:, [c for c in raw.columns if c.strip() and not c.startswith("Unnamed")]]
    raw.columns = [c.strip() for c in raw.columns]
    raw = raw[~raw["Unique Name"].str.contains("CN values")].reset_index(drop=True)
    gmap = pd.read_csv(INPUT["gistic_samples"], sep="\t", dtype=str).set_index("gistic_sample")["patient"]
    calls = raw.drop(columns=list(raw.columns[:9])).apply(pd.to_numeric, errors="coerce")
    if calls.columns.map(gmap).isna().any():
        stop("pooled GISTIC samples that are not in its sample map")
    calls.columns = [norm(v) for v in calls.columns.map(gmap)]
    import re
    for label, kind, band, inside in FOCAL:
        rows = []
        for i, r in raw.iterrows():
            k = "AMP" if r.iloc[0].strip().startswith("Amplification") else "DEL"
            m = re.match(r"\s*chr(\w+):(\d+)-(\d+)", str(r.iloc[2]))
            if k == kind and r.iloc[1].strip() == band and (inside is None or int(m.group(2)) <= inside <= int(m.group(3))):
                rows.append(i)
        if len(rows) != 1:
            stop(f"{label}: {len(rows)} pooled GISTIC peaks match; expected one")
        d[f"focal_{label}"] = peak_call[("amp " if kind == "AMP" else "del ") + raw.iloc[rows[0], 0].split()[-1]].reindex(d.index)
        if d[f"focal_{label}"].isna().all():
            stop(f"{label}: no tumour has an ASCAT call at this peak")
    # burdens from the raw matrices (the Figure 4 definitions)
    tot = {}
    for cls in ("SBS", "DBS", "ID", "CN"):
        m = pd.read_csv(INPUT[f"matrix_{cls}"], sep="\t", index_col=0)
        m.columns = [norm(c) for c in m.columns]
        tot[cls] = m.sum().reindex(d.index)
    d["n_SBS"], d["n_DBS"], d["n_ID"], d["n_CN"] = tot["SBS"], tot["DBS"], tot["ID"], tot["CN"]
    d["tmb"] = (d["n_SBS"] + d["n_ID"]) / GENOME_MB
    # transcriptional strand of T>C: at ATN (the SBS16 channels) and at the other contexts (control)
    m = pd.read_csv(INPUT["matrix_SBS288"], sep="\t", index_col=0)
    m.columns = [norm(c) for c in m.columns]
    strand, channel = m.index.str[0], m.index.str[2:]
    if not m.groupby(channel).sum().loc[:, d.index].eq(
            pd.read_csv(INPUT["matrix_SBS"], sep="\t", index_col=0).rename(columns=norm).loc[:, d.index]).all().all():
        stop("the SBS288 matrix does not add up to the SBS96 matrix")
    for name, pick in (("atn", channel.str.startswith("A[T>C]")),
                       ("other", channel.str.contains("[T>C]", regex=False) & ~channel.str.startswith("A[T>C]"))):
        tr = m[(strand == "T") & pick].sum().reindex(d.index)
        un = m[(strand == "U") & pick].sum().reindex(d.index)
        d[f"tc_{name}_T"], d[f"tc_{name}_U"] = tr, un
        d[f"tc_{name}_log2TU"] = np.log2((tr + 0.5) / (un + 0.5))
    # ALDH2 rs671
    rs = pd.read_csv(INPUT["rs671"])
    rs["key"] = rs["sample"].map(norm)
    d["rs671_carrier"] = rs.set_index("key")["rs671_genotype"].map({"GG": 0.0, "GA": 1.0, "AA": 1.0}).reindex(d.index)
    return d


def load_activities(method, index):
    out = {}
    files = {"SBS": (f"SBS_{method}_activities", "\t" if method == "SPA" else ","), "DBS": ("DBS_activities", "\t"),
             "ID": ("ID_activities", "\t"), "CN": ("CN_activities", "\t"), "SV": ("SV_activities", "\t")}
    for cls, (key, sep) in files.items():
        a = pd.read_csv(INPUT[key], sep=sep, index_col=0)
        a.index = [norm(i) for i in a.index]
        a = a.rename(columns={"CNV48G": "CN novel", "SV32E": "SV novel"})
        out[cls] = a.reindex(index)                      # tumours without a matrix of the class stay NaN
    return out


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


def bh(p):
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    ok = np.where(~np.isnan(p))[0]
    if len(ok):
        order = ok[np.argsort(p[ok])]
        ranked = p[order] * len(ok) / np.arange(1, len(ok) + 1)
        q[order] = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1.0)
    return q


def mde_factor():
    """Multiple of the standard error that is detectable with POWER at two-sided ALPHA."""
    return float(normal.ppf(1 - ALPHA / 2) + normal.ppf(POWER))


# ============================================================================ endpoints of panel a
def build_endpoints(d, act):
    """Return (table with one column per endpoint, list of endpoint definitions)."""
    t = d.copy()
    eps = []

    def add(key, label, family, kind, scale=""):
        eps.append(dict(key=key, label=label, family=family, kind=kind, scale=scale))

    for g in DRIVERS:
        add(f"hit_{g}", ital(g), "Drivers", "binary")
    add("tert", f"{ital('TERT')} promoter", "Drivers", "binary")
    add("cdkn2a_homdel", f"{ital('CDKN2A')} homdel", "Genome structure", "binary")
    for label, *_ in FOCAL:
        add(f"focal_{label}", label, "Genome structure", "binary")
    for key, label in (("wgd", "WGD"), ("ecdna", "ecDNA"), ("bfb", "BFB amplicon"), ("complex_amp", "Complex amplicon"),
                       ("chromothripsis", "Chromothripsis")):      # Y loss is left out
        add(key, label, "Genome structure", "binary")
    for key, label in (("fga", "Genome altered (%)"), ("loh", "LOH (% of genome)"), ("aneuploidy", "Aneuploidy score")):
        add(key, label, "Genome structure", "linear", "units of the endpoint")
    for key, label in (("kataegis", "Kataegis events"), ("omikli", "Omikli events")):
        t[f"log_{key}"] = np.log10(t[key] + 1)
        add(f"log_{key}", label, "Genome structure", "log", "log10(x + 1)")
    for key, label in (("tmb", "TMB"), ("n_SBS", "SBS burden"), ("n_DBS", "DBS burden"), ("n_ID", "ID burden"),
                       ("n_CN", "CN segments"), ("sv_total", "SV burden")):
        t[f"log_{key}"] = np.log10(t[key]) if key == "tmb" else np.log10(t[key] + 1)
        add(f"log_{key}", label, "Burdens", "log", "log10(x)" if key == "tmb" else "log10(x + 1)")
    for cls in ("SBS", "DBS", "ID", "CN", "SV"):
        for s in act[cls].columns:
            t[f"sig_{s}"] = np.log10(act[cls][s] + 1)
            t[f"pos_{s}"] = (act[cls][s] > 0).astype(float).where(act[cls][s].notna())
            add(f"sig_{s}", s, "Signatures", "log", "log10(mutations + 1)")
            eps[-1]["class"] = cls
    return t, eps


def chewing_associations(t, eps):
    tw = t[t["cohort"] == "TW"]
    rows = []
    for e in eps:
        fit = fit_binary if e["kind"] == "binary" else fit_quant
        adj, crude = fit(tw, e["key"], "chewer", COVS), fit(tw, e["key"], "chewer", [])
        if e["kind"] != "binary" and e["key"].startswith(("sig_", "log_kataegis", "log_omikli")):
            if (tw[e["key"]] > 0).sum() < MIN_POSITIVE:
                adj = dict(adj, beta=np.nan, se=np.nan, p=np.nan, note=f"not tested: above zero in fewer than {MIN_POSITIVE} TW tumours")
        r = dict(endpoint=e["key"], label=e["label"], family=e["family"], kind=e["kind"], scale=e["scale"],
                 sig_class=e.get("class", ""), n=adj["n"], n_chewers=adj["n_exposed"], n_never=adj["n_unexposed"],
                 beta=adj["beta"], se=adj["se"], p=adj["p"], note=adj["note"],
                 crude_beta=crude["beta"], crude_se=crude["se"], crude_p=crude["p"])
        if e["kind"] == "binary":
            r.update(events_chewers=adj["events_exposed"], events_never=adj["events_unexposed"],
                     effect=np.exp(adj["beta"]), ci_low=np.exp(adj["beta"] - 1.96 * adj["se"]), ci_high=np.exp(adj["beta"] + 1.96 * adj["se"]),
                     effect_name="odds ratio", volcano_x=adj["beta"] / np.log(2))
        else:
            r.update(median_chewers=adj["median_exposed"], median_never=adj["median_unexposed"],
                     volcano_x=adj["beta"] / adj.get("sd_y", np.nan) if not np.isnan(adj["beta"]) else np.nan)
            if e["kind"] == "log":
                r.update(effect=10 ** adj["beta"], ci_low=10 ** (adj["beta"] - 1.96 * adj["se"]),
                         ci_high=10 ** (adj["beta"] + 1.96 * adj["se"]), effect_name="fold change",
                         mde_fold=10 ** (mde_factor() * adj["se"]))
            else:
                r.update(effect=adj["beta"], ci_low=adj["beta"] - 1.96 * adj["se"], ci_high=adj["beta"] + 1.96 * adj["se"],
                         effect_name="difference")
        if e["key"].startswith("sig_"):                 # presence model: sensitivity only, not in the FDR universe
            pres = fit_binary(tw, "pos_" + e["key"][4:], "chewer", COVS)
            r.update(positive_chewers=pres["events_exposed"], positive_never=pres["events_unexposed"],
                     presence_OR=np.exp(pres["beta"]), presence_P=pres["p"])
        rows.append(r)
    res = pd.DataFrame(rows)
    res["q_global"] = bh(res["p"])
    res["q_family"] = np.nan
    for fam in FAMILIES:
        m = res["family"] == fam
        res.loc[m, "q_family"] = bh(res.loc[m, "p"])
    res["covariates"] = ", ".join(COVS)
    return res


# ============================================================================ panel b: positive controls
def positive_controls(t):
    rows = []
    for habit_name, habit, sigs in CONTROLS:
        other = "alcohol" if habit == "smoking" else "smoking"
        base = ["age", "male", "purity", other, "site_buccal", "site_tongue", "stage_late"]
        for s in sigs:
            if f"sig_{s}" not in t:
                rows.append(dict(habit=habit_name, signature=s, group="", note="signature not in this assignment"))
                continue
            for group in ("TW", "TCGA", "Mutographs", "Pooled"):
                sub = t if group == "Pooled" else t[t["cohort"] == group]
                covs = base + (["chewer"] if group == "TW" else []) + (["cohort_TCGA", "cohort_Mutographs"] if group == "Pooled" else [])
                f = fit_quant(sub, f"sig_{s}", habit, covs)
                pos = sub.dropna(subset=[f"sig_{s}", habit] + covs)
                npos = int((pos[f"sig_{s}"] > 0).sum())
                if npos < MIN_POSITIVE:
                    f = dict(f, beta=np.nan, se=np.nan, p=np.nan, note=f"not tested: fewer than {MIN_POSITIVE} positive tumours")
                rows.append(dict(habit=habit_name, exposure=habit, signature=s, group=group, n=f["n"], n_exposed=f["n_exposed"],
                                 n_unexposed=f["n_unexposed"], n_positive=npos, fold=10 ** f["beta"],
                                 ci_low=10 ** (f["beta"] - 1.96 * f["se"]), ci_high=10 ** (f["beta"] + 1.96 * f["se"]),
                                 p=f["p"], covariates=", ".join(covs), note=f["note"]))
    return pd.DataFrame(rows)


# ============================================================================ panel c: simulation
def cosine(a, b):
    den = np.linalg.norm(a) * np.linalg.norm(b)
    return float(a @ b / den) if den else 0.0


def spike_profiles(channels, fitted):
    """Profiles of a hypothetical chewing signature that is not in the fitted set."""
    rng = np.random.default_rng(SIM_SEED)
    ref = pd.read_csv(INPUT["cosmic_reference"], sep="\t", index_col=0).reindex(channels)
    if ref["SBS29"].isna().any():
        stop("COSMIC reference: channels do not match the SBS96 matrix")
    prof = {"SBS29 (tobacco chewing)": ref["SBS29"].to_numpy(float),
            "Synthetic, peaked": rng.dirichlet(np.full(96, 0.08)),
            "Synthetic, flat": rng.dirichlet(np.full(96, 6.0))}
    info = {}
    for k, v in prof.items():
        prof[k] = v / v.sum()
        cs = {s: cosine(prof[k], fitted[s].to_numpy(float)) for s in fitted.columns}
        best = max(cs, key=cs.get)
        info[k] = (best, cs[best])
    return prof, info


def run_simulation(d):
    """Spike a hypothetical chewing signature into the TW chewers and try to find it again."""
    from sklearn.decomposition import NMF
    m = pd.read_csv(INPUT["matrix_SBS"], sep="\t", index_col=0)
    m.columns = [norm(c) for c in m.columns]
    tw = d.index[d["cohort"] == "TW"]
    M = m[tw].T.to_numpy(float)
    chew = d.loc[tw, "chewer"].to_numpy() == 1
    fitted = pd.read_csv(INPUT["SBS_fit_signatures"], sep="\t", index_col=0).reindex(m.index)
    if fitted.isna().any().any():
        stop("fitted COSMIC signatures: channels do not match the SBS96 matrix")
    profiles, info = spike_profiles(m.index, fitted)
    rng = np.random.default_rng(SIM_SEED + 1)
    i_c, i_n = np.where(chew)[0], np.where(~chew)[0]
    rows = []
    for name, P in profiles.items():
        A = np.column_stack([fitted.to_numpy(float), P])
        for level in SIM_LEVELS:
            for rep in range(SIM_REPS):
                idx = np.concatenate([rng.choice(i_c, len(i_c)), rng.choice(i_n, len(i_n))])   # bootstrap within groups
                is_c = np.arange(len(idx)) < len(i_c)
                X = M[idx].copy()
                load = rng.poisson(level * rng.gamma(SIM_GAMMA_SHAPE, 1 / SIM_GAMMA_SHAPE, is_c.sum())) if level else np.zeros(is_c.sum(), int)
                for j, n_add in zip(np.where(is_c)[0], load):
                    if n_add:
                        X[j] += rng.multinomial(n_add, P)
                # route 1: de novo discovery, blind to exposure
                best = 0.0
                for rank in SIM_RANKS:
                    nmf = NMF(n_components=rank, init="nndsvda", solver="mu", beta_loss="kullback-leibler", max_iter=300, tol=1e-4)
                    nmf.fit(X)
                    best = max(best, max(cosine(c, P) for c in nmf.components_))
                # route 2: the profile is known and fitted with the catalogue signatures
                fit = np.array([nnls(A, x)[0][-1] for x in X])
                p_fit = mannwhitneyu(fit[is_c], fit[~is_c], alternative="greater").pvalue
                rows.append(dict(profile=name, closest_fitted_signature=info[name][0], cosine_to_closest=info[name][1],
                                 mean_spiked_mutations=level, replicate=rep, best_denovo_cosine=best,
                                 denovo_recovered=int(best >= SIM_COSINE), fitted_P=p_fit, fitted_detected=int(p_fit < ALPHA),
                                 median_SBS_of_TW=float(np.median(M.sum(axis=1)))))
        print(f"  simulation: {name} done")
    return pd.DataFrame(rows)


def simulation(d):
    cache = OUT / "Figure5_simulation_replicates.csv"
    if cache.exists() and "--rerun-simulation" not in sys.argv:
        sim = pd.read_csv(cache)
        if sorted(sim["mean_spiked_mutations"].unique()) == SIM_LEVELS and sim["replicate"].max() + 1 == SIM_REPS:
            return sim
    print("running the panel c simulation (a few minutes; cached afterwards)")
    sim = run_simulation(d)
    sim.to_csv(cache, index=False)
    return sim


# ============================================================================ ALDH2 x alcohol (not drawn)
def aldh2(t, method):
    tw = t[t["cohort"] == "TW"].copy()
    rows = []
    for s in ("SBS16",):
        if f"sig_{s}" not in tw:
            rows.append(dict(method=method, signature=s, note="signature not in this assignment"))
            continue
        tw["inter"] = tw["alcohol"] * tw["rs671_carrier"]
        covs = ["alcohol", "rs671_carrier", "age", "male", "purity", "smoking", "chewer", "site_buccal", "site_tongue", "stage_late"]
        f = fit_quant(tw, f"sig_{s}", "inter", covs)
        counts = tw.groupby(["alcohol", "rs671_carrier"])[f"pos_{s}"].agg(["sum", "count"])
        rows.append(dict(method=method, signature=s, n=f["n"], positive_tumours_TW=int(tw[f"pos_{s}"].sum()),
                         interaction_fold=10 ** f["beta"], ci_low=10 ** (f["beta"] - 1.96 * f["se"]),
                         ci_high=10 ** (f["beta"] + 1.96 * f["se"]), interaction_P=f["p"],
                         positive_by_group="; ".join(f"drinker={int(a)},carrier={int(c)}: {int(r['sum'])}/{int(r['count'])}" for (a, c), r in counts.iterrows()),
                         strand_bias="see Figure5_ALDH2_strand_bias_models.csv"))
    return pd.DataFrame(rows)


STRAND_LABEL = {"atn": "T>C at ATN (SBS16 channels)", "other": "T>C at other contexts (control)"}


def strand_bias(d):
    """Transcribed against untranscribed strand for T>C, by drinking and rs671 (does not depend on the
    assignment method). Endpoint: log2((transcribed + 0.5) / (untranscribed + 0.5)) per tumour."""
    tw = d[d["cohort"] == "TW"].copy()
    tw["inter"] = tw["alcohol"] * tw["rs671_carrier"]
    base = ["age", "male", "purity", "smoking", "site_buccal", "site_tongue", "stage_late"]
    models = [("TW: drinking x rs671 interaction", tw, "inter", ["alcohol", "rs671_carrier", "chewer"] + base),
              ("TW: ever- against never-drinkers", tw, "alcohol", ["rs671_carrier", "chewer"] + base),
              ("TW drinkers: rs671 carriers against non-carriers", tw[tw["alcohol"] == 1], "rs671_carrier", ["chewer"] + base),
              ("TW never-drinkers: rs671 carriers against non-carriers", tw[tw["alcohol"] == 0], "rs671_carrier", ["chewer"] + base),
              ("Pooled cohorts: ever- against never-drinkers", d, "alcohol", base + ["cohort_TCGA", "cohort_Mutographs"])]
    rows, groups = [], []
    for name in ("atn", "other"):
        for label, sub, x, covs in models:
            f = fit_quant(sub, f"tc_{name}_log2TU", x, covs)
            rows.append(dict(endpoint=STRAND_LABEL[name], model=label, n=f["n"], n_exposed=f["n_exposed"], n_unexposed=f["n_unexposed"],
                             ratio_of_strand_ratios=2 ** f["beta"], ci_low=2 ** (f["beta"] - 1.96 * f["se"]),
                             ci_high=2 ** (f["beta"] + 1.96 * f["se"]), p=f["p"], covariates=", ".join(covs), note=f["note"]))
        for (a, c), g in tw.dropna(subset=["alcohol", "rs671_carrier"]).groupby(["alcohol", "rs671_carrier"]):
            tr, un = g[f"tc_{name}_T"].sum(), g[f"tc_{name}_U"].sum()
            groups.append(dict(endpoint=STRAND_LABEL[name], drinker=int(a), rs671_carrier=int(c), tumours=len(g),
                               transcribed=int(tr), untranscribed=int(un), transcribed_over_untranscribed=tr / un,
                               median_per_tumour_ratio=float(2 ** g[f"tc_{name}_log2TU"].median())))
    return pd.DataFrame(rows), pd.DataFrame(groups)


# ============================================================================ drawing
def letter(fig, x, y, s):
    if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1":
        return
    fig.text(x, y, s, fontsize=9, fontweight="bold", ha="left", va="bottom")


def q_text(q):
    return "n.t." if np.isnan(q) else ("<0.001" if q < 0.001 else f"{q:.2f}" if q >= 0.01 else f"{q:.3f}")


def volcano(ax, res, binary):
    sub = res[(res["kind"] == "binary") == binary].dropna(subset=["p"])
    xmax = max(1.0, np.ceil(sub["volcano_x"].abs().max() * 1.6 * 2) / 2) if len(sub) else 1.0
    ymax = max(2.2, -np.log10(sub["p"].min()) * 1.18) if len(sub) else 2.2
    for fam in FAMILIES:
        s = sub[sub["family"] == fam]
        glob = s["q_global"] < ALPHA
        famq = (s["q_family"] < ALPHA) & ~glob
        rest = ~glob & ~famq
        y = -np.log10(s["p"])
        ax.scatter(s["volcano_x"][rest], y[rest], s=9, color=FAMILY_COLOUR[fam], alpha=0.55, linewidths=0, zorder=2)
        ax.scatter(s["volcano_x"][famq], y[famq], s=14, facecolors="white", edgecolors=FAMILY_COLOUR[fam], linewidths=0.9, zorder=3)
        ax.scatter(s["volcano_x"][glob], y[glob], s=16, color=FAMILY_COLOUR[fam], edgecolors="black", linewidths=0.5, zorder=4)
    ax.axhline(-np.log10(ALPHA), color="0.45", linewidth=0.5, linestyle=(0, (4, 3)))
    ax.axvline(0, color="0.75", linewidth=0.5)
    ax.text(-xmax * 0.98, -np.log10(ALPHA) + ymax * 0.012, "P = 0.05", ha="left", va="bottom", fontsize=5.1, color="0.4")
    ax.set_xlim(-xmax, xmax)
    ax.set_ylim(0, ymax)
    ax.set_ylabel("$-\\log_{10}$ P")
    ax.set_xlabel("$\\log_{2}$ odds ratio, chewers against never-chewers" if binary
                  else "Standardised difference, chewers against never-chewers")
    ax.set_title("Binary endpoints" if binary else "Quantitative endpoints",
                 fontsize=6.2, pad=3, loc="left")
    # labels: endpoints with P < 0.05, at most 9, placed in two columns with leader lines
    lab = sub[sub["p"] < ALPHA].nsmallest(9, "p")
    for side in (-1, 1):
        part = lab[np.sign(lab["volcano_x"]).replace(0, 1) == side].sort_values("p")
        y_next = ymax * 0.97
        for _, r in part.iterrows():
            y0 = -np.log10(r["p"])
            y_text = min(y_next, max(y0, -np.log10(ALPHA) + ymax * 0.06))
            y_next = y_text - ymax * 0.075
            x_text = side * xmax * 0.97
            ax.annotate(r["label"], xy=(r["volcano_x"], y0), xytext=(x_text, y_text), fontsize=5.2,
                        ha="right" if side > 0 else "left", va="center", color=FAMILY_COLOUR[r["family"]],
                        arrowprops=dict(arrowstyle="-", color="0.6", linewidth=0.35, shrinkA=0.5, shrinkB=1.5), zorder=5)
    return len(sub)


def draw_panel_a(fig, res):
    short = os.environ.get("OSCC_SHORT_VOLCANO") == "1"                         # set in run_main_figures.sh
    low, top = (0.811, 0.955) if short else (0.762, 0.942)
    ax1 = fig.add_axes([0.075, low, 0.395, top - low])
    ax2 = fig.add_axes([0.585, low, 0.395, top - low])
    volcano(ax1, res, True)
    volcano(ax2, res, False)
    handles = [Line2D([0], [0], marker="o", linestyle="", markersize=3.6, color=FAMILY_COLOUR[f], label=f) for f in FAMILIES]
    handles += [Line2D([0], [0], marker="o", linestyle="", markersize=4.2, markerfacecolor="0.5", markeredgecolor="black", markeredgewidth=0.5, label="Global q < 0.05"),
                Line2D([0], [0], marker="o", linestyle="", markersize=4.0, markerfacecolor="white", markeredgecolor="0.4", markeredgewidth=0.9, label="Family q < 0.05 only")]
    # a key of the ring styles only when a point is drawn that way
    handles = handles[:-2] + [h for h, shown in zip(handles[-2:], ((res["q_global"] < 0.05).any(),
                              ((res["q_family"] < 0.05) & ~(res["q_global"] < 0.05)).any())) if shown]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.055 if short else 0.075, 0.972), ncol=6, frameon=False,
               fontsize=5.5, handletextpad=0.2, columnspacing=0.9 if short else 1.2)
    fig.text(0.98, 0.9805 if short else 0.957, ADJ_NOTE, fontsize=5.5 if short else 5.0, style="italic", ha="right", va="bottom")
    letter(fig, 0.008, 0.972, "a")


def forest_axis(ax, lo, hi, label):
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    ax.axvline(1, color="0.6", linewidth=0.5)
    ax.set_xlabel(label)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())          # no minor tick marks on the log axis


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


def draw_panel_b(fig, ctrl):
    ax = fig.add_axes([0.135, 0.405, 0.215, 0.255])
    xlo, xhi = 0.05, 200
    y, ticks, labels, bands = 0, [], [], []
    for habit_name, habit, sigs in CONTROLS:
        for s in sigs:
            rows = ctrl[(ctrl["signature"] == s) & (ctrl["group"] != "")]
            start = y
            for group in ("TW", "TCGA", "Mutographs", "Pooled"):
                r = rows[rows["group"] == group]
                if len(r):
                    r = r.iloc[0]
                    clipped_bar(ax, y, r["fold"], r["ci_low"], r["ci_high"], xlo, xhi, COHORT_COLOUR[group])
                    txt = "n.t." if np.isnan(r["fold"]) else ((f"{r['fold']:.0f}" if r["fold"] >= 10 else f"{r['fold']:.1f}") + ("*" if r["p"] < ALPHA else ""))
                    ax.text(xhi * 1.5, y, f"{txt}", fontsize=5.1, va="center", ha="left", color=COHORT_COLOUR[group], clip_on=False)
                y += 1
            if not len(rows):
                ax.text(1, start + 1.5, "not assigned by this method", fontsize=5.1, ha="center", va="center", color="0.45")
            ticks.append(start + 1.5)
            labels.append(f"{s}\n{'smoking' if habit == 'smoking' else 'alcohol'}")
            bands.append((start, habit))
            y += 0.7
    for start, habit in bands:
        ax.axhspan(start - 0.5, start + 3.5, color=C_TOBACCO if habit == "smoking" else C_ALCOHOL, alpha=0.07, linewidth=0)
    ax.set_ylim(y - 0.6, -0.9)
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels, fontsize=5.5)
    forest_axis(ax, xlo, xhi, "Fold change in signature burden,\never against never")
    ax.set_xticks([0.1, 1, 10, 100])
    ax.text(xhi * 1.5, -1.0, "Fold", fontsize=5.1, ha="left", va="bottom", clip_on=False)
    handles = [Line2D([0], [0], marker="s", linestyle="-", linewidth=0.8, markersize=3, color=COHORT_COLOUR[g], label=g)
               for g in ("TW", "TCGA", "Mutographs", "Pooled")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.06, 0.668), ncol=4, frameon=False, fontsize=5.2,
               handletextpad=0.3, columnspacing=0.9, handlelength=1.4, borderaxespad=0)
    fig.text(0.40, 0.692, "Adjusted for age, sex, tumour purity, the other habit, primary site\nand stage; chewing in TW; cohort when pooled"
             + ("" if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1" else ". * P < 0.05; n.t., not tested"),
             fontsize=5.0, style="italic", ha="right", va="bottom")
    letter(fig, 0.008, 0.690, "b")


def below(fig, ax, handles, right=None, **kw):
    """A legend directly under the x-axis label of ax: centred, or with its right edge at `right`."""
    fig.canvas.draw()
    box = ax.xaxis.label.get_window_extent().transformed(fig.transFigure.inverted())
    axbox = ax.get_position()
    fig.legend(handles=handles, loc="upper center" if right is None else "upper right",
               bbox_to_anchor=((axbox.x0 + axbox.x1) / 2 if right is None else right, box.y0 - 0.010), frameon=False,
               fontsize=5.1, handletextpad=0.3, columnspacing=0.8, borderaxespad=0, borderpad=0.2, **kw)


def draw_panel_c(fig, res, sim):
    # left: chewing effect on every SBS / DBS / ID signature, with the minimum detectable effect
    s = res[(res["family"] == "Signatures") & res["sig_class"].isin(["SBS", "DBS", "ID"])].dropna(subset=["p"]).reset_index(drop=True)
    ax = fig.add_axes([0.505, 0.405, 0.175, 0.255])
    xlo, xhi = 0.02, 50
    for i, r in s.iterrows():
        clipped_bar(ax, i, r["effect"], r["ci_low"], r["ci_high"], xlo, xhi, C_BETEL if r["p"] < ALPHA else "0.25", size=2.8)
        for v in (r["mde_fold"], 1 / r["mde_fold"]):
            if xlo < v < xhi:
                ax.plot([v, v], [i - 0.36, i + 0.36], color="#E08A00", linewidth=0.9, zorder=1)
    ax.set_ylim(len(s) - 0.4, -0.9)
    ax.set_yticks(range(len(s)))
    ax.set_yticklabels(s["label"], fontsize=5.1)
    forest_axis(ax, xlo, xhi, "Fold change in signature burden,\nchewers against never-chewers")
    ax.set_xticks([0.1, 1, 10])
    ax.set_title("Known signatures", fontsize=6.0, pad=3)
    ax_left = ax
    handles = [Line2D([0], [0], marker="s", linestyle="-", linewidth=0.8, markersize=2.8, color="0.25", label="Estimate, 95% CI"),
               Line2D([0], [0], marker="|", linestyle="", markersize=5, markeredgewidth=0.9, color="#E08A00", label="Minimum detectable\n(80% power)")]
    below(fig, ax_left, handles, ncol=2)
    # right: simulated novel signature
    ax2 = fig.add_axes([0.775, 0.455, 0.205, 0.233 if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1" else 0.205])
    colours = ["#1F4E79", "#C0504D", "#7F7F7F"]
    med = float(sim["median_SBS_of_TW"].iloc[0])
    xs = np.arange(len(SIM_LEVELS))
    for (name, g), col in zip(sim.groupby("profile", sort=False), colours):
        rate = g.groupby("mean_spiked_mutations")[["denovo_recovered", "fitted_detected"]].mean().reindex(SIM_LEVELS)
        ax2.plot(xs, 100 * rate["denovo_recovered"], color=col, linewidth=1.0, marker="o", markersize=2.4, label=name)
        ax2.plot(xs, 100 * rate["fitted_detected"], color=col, linewidth=0.8, linestyle=(0, (2, 1.5)), marker="^", markersize=2.2)
    ax2.axhline(100 * POWER, color="0.6", linewidth=0.4, linestyle=":")
    ax2.set_xticks(xs)
    main_cut = os.environ.get("OSCC_NO_PANEL_LETTERS") == "1"
    ax2.set_xticklabels([f"{v}" if main_cut else f"{v}\n{100 * v / med:.1f}%" if v else "0\n0%" for v in SIM_LEVELS], fontsize=5.1)
    ax2.set_ylim(-4, 104)
    ax2.set_yticks([0, 25, 50, 75, 100])
    ax2.set_ylabel("Replicates detected (%)")
    ax2.set_xlabel("Mean spiked mutations per chewer tumour"
                   + ("" if main_cut else "\n(and share of the median TW SBS burden)"),
                   labelpad=plt.rcParams["axes.labelpad"] - (2.0 if main_cut else 0.0))     # on the line of the label of 3g
    ax2.set_title("Simulated novel chewing signature", fontsize=6.0, pad=3)
    h1 = ax2.get_legend_handles_labels()[0]
    h2 = [Line2D([0], [0], color="0.3", linewidth=1.0, marker="o", markersize=2.4, label="De novo recovery (NMF)"),
          Line2D([0], [0], color="0.3", linewidth=0.8, linestyle=(0, (2, 1.5)), marker="^", markersize=2.2, label="Fitted as a known profile")]
    split = os.environ.get("OSCC_SPLIT_PANEL_C") == "1"          # set in run_main_figures.sh
    below(fig, ax2, h1 + h2, right=0.992, ncol=1 if split else 2, handlelength=1.8)
    if split:
        fig.text(0.682, 0.692, ADJ_NOTE.replace("purity, ", "purity,\n"), fontsize=5.0, style="italic", ha="right",
                 va="bottom", linespacing=1.05)
    else:
        fig.text(0.98, 0.692, ADJ_NOTE, fontsize=5.0, style="italic", ha="right", va="bottom")
    letter(fig, 0.447, 0.690, "c")


def panel_d_rows(res):
    tested = res.dropna(subset=["p"])
    pre = [k for k in PRESPECIFIED if k in set(res["endpoint"])]
    lead = tested[~tested["endpoint"].isin(pre) & (tested["kind"] != "linear")].nsmallest(N_LEADING, "p")["endpoint"].tolist()
    rows = res.set_index("endpoint").loc[pre + lead].reset_index()
    rows["set"] = ["Prespecified"] * len(pre) + ["Leading other endpoints"] * len(lead)
    return rows


def draw_panel_d(fig, res):
    rows = panel_d_rows(res)
    blocks = [("binary", "Odds ratio (95% CI)", (0.02, 60), [0.1, 1, 10]),
              ("quant", "Fold change (95% CI)", (0.05, 30), [0.1, 1, 10])]
    lefts = [0.125, 0.615]
    nmax = 0
    out = []
    for (kind, xlabel, (xlo, xhi), xt), left in zip(blocks, lefts):
        part = rows[(rows["kind"] == "binary") == (kind == "binary")]
        part = part[(part["kind"] != "linear")].reset_index(drop=True)
        out.append(part)
        nmax = max(nmax, len(part))
    for (kind, xlabel, (xlo, xhi), xt), left, part in zip(blocks, lefts, out):
        ax = fig.add_axes([left, 0.050 + D_UP, 0.190, 0.224])
        for i, r in part.iterrows():
            col = FAMILY_COLOUR[r["family"]]
            if np.isnan(r["p"]):
                ax.text(1, i, "not tested", fontsize=5.1, ha="center", va="center", color="0.45")
            else:
                clipped_bar(ax, i, r["effect"], r["ci_low"], r["ci_high"], xlo, xhi, col)
            eff = "" if np.isnan(r["p"]) else f"{r['effect']:.2f} ({r['ci_low']:.2f}\u2013{r['ci_high']:.2f})"
            ax.text(1.05, i, eff, transform=ax.get_yaxis_transform(), fontsize=5.1, va="center", ha="left")
            ax.text(1.60, i, q_text(r["q_global"]), transform=ax.get_yaxis_transform(), fontsize=5.1, va="center", ha="left",
                    fontweight="bold" if r["q_global"] < ALPHA else "normal")
        npre = int((part["set"] == "Prespecified").sum())
        if 0 < npre < len(part):
            ax.plot([-0.52, 1.80], [npre - 0.5, npre - 0.5], transform=ax.get_yaxis_transform(), color="0.6", linewidth=0.4,
                    linestyle=(0, (3, 2)), clip_on=False)
        ax.set_ylim(nmax - 0.4, -0.9)
        ax.set_yticks(range(len(part)))
        ax.set_yticklabels(part["label"], fontsize=5.2)
        for tick, fam in zip(ax.get_yticklabels(), part["family"]):
            tick.set_color(FAMILY_COLOUR[fam])
        forest_axis(ax, xlo, xhi, xlabel + ",\nchewers against never-chewers")
        ax.set_xticks(xt)
        for x, s in ((1.05, "Effect (95% CI)"), (1.60, "Global q")):
            ax.text(x, -1.0, s, transform=ax.get_yaxis_transform(), fontsize=5.1, va="bottom", ha="left", color="0.25")
        ax.set_title("Binary endpoints" if kind == "binary" else "Quantitative endpoints (burden)", fontsize=6.0, pad=4, loc="left")
    fig.text(0.98, 0.303 + D_UP, ADJ_NOTE, fontsize=5.0, style="italic", ha="right", va="bottom")
    letter(fig, 0.008, 0.303 + D_UP, "d")
    return rows


# ============================================================================ legend
def write_legend(method, t, res, ctrl, sim, ald, rows_d, sb, sbg):
    tw = t[t["cohort"] == "TW"]
    tested = res.dropna(subset=["p"])
    fam = "; ".join(f"{f} {int((tested['family'] == f).sum())}" for f in FAMILIES)
    nom = tested[tested["p"] < ALPHA].sort_values("p")
    nom_txt = ", ".join(f"{plain(r['label'])} (P = {r['p']:.2g}, q = {r['q_global']:.2g})"
                        for _, r in nom.iterrows()) or "none"
    nq, nf = int((tested["q_global"] < ALPHA).sum()), int((tested["q_family"] < ALPHA).sum())
    nbin = int((tested["kind"] == "binary").sum())
    pooled = (ctrl[ctrl["group"].isin(["TW", "TCGA", "Mutographs", "Pooled"])]       # largest model of each habit and group
              .sort_values("n", ascending=False).drop_duplicates(["exposure", "group"]))
    pooled = pooled.set_index("group").loc[["TW", "TCGA", "Mutographs", "Pooled"]].reset_index()
    expo_txt = "; ".join(f"{'smokers' if e == 'smoking' else 'drinkers'} " + ", ".join(
        f"{r['group']} {int(r['n_exposed'])}/{int(r['n_unexposed'])}" for _, r in pooled[pooled["exposure"] == e].iterrows())
        for e in ("smoking", "alcohol"))
    nt = ctrl[ctrl["note"].astype(str).str.startswith("not tested")]
    nt_txt = ", ".join(f"{r['signature']} in {r['group']} ({int(r['n_positive'])} positive)" for _, r in nt.iterrows()) or "none"
    sig = res[(res["family"] == "Signatures") & res["sig_class"].isin(["SBS", "DBS", "ID"])].dropna(subset=["p"])
    med = float(sim["median_SBS_of_TW"].iloc[0])
    lines = []
    for name, g in sim.groupby("profile", sort=False):
        rate = g.groupby("mean_spiked_mutations")[["denovo_recovered", "fitted_detected"]].mean()
        first = lambda c: next((int(v) for v in SIM_LEVELS if v and rate.loc[v, c] >= POWER), None)       # noqa: E731
        a, b = first("denovo_recovered"), first("fitted_detected")
        lines.append(f"{name} (cosine {g['cosine_to_closest'].iloc[0]:.2f} to {g['closest_fitted_signature'].iloc[0]}): "
                     f"de novo recovery in >= {int(100 * POWER)}% of replicates from {a if a else 'none of the tested loads'}"
                     f"{' mutations' if a else ''}; fitted detection from {b if b else 'none of the tested loads'}{' mutations' if b else ''}; "
                     f"at zero load {100 * rate.loc[0, 'denovo_recovered']:.0f}% and {100 * rate.loc[0, 'fitted_detected']:.0f}%")
    ald_txt = "; ".join(f"{r['signature']}: {r.get('note', '')}" if isinstance(r.get("note", np.nan), str) and r.get("note", "")
                        else f"{r['signature']} positive in {int(r['positive_tumours_TW'])} of {int(r['n'])} TW tumours, "
                             f"drinking x rs671 interaction fold {r['interaction_fold']:.2f} "
                             f"({r['ci_low']:.2f}-{r['ci_high']:.2f}), P = {r['interaction_P']:.2g}" for _, r in ald.iterrows())
    def sb_txt(endpoint, model):
        r = sb[(sb["endpoint"] == STRAND_LABEL[endpoint]) & (sb["model"] == model)].iloc[0]
        return f"{r['ratio_of_strand_ratios']:.2f} ({r['ci_low']:.2f}-{r['ci_high']:.2f}), P = {r['p']:.2g}"
    g_txt = "; ".join(f"{'drinkers' if r['drinker'] else 'never-drinkers'}, {'carriers' if r['rs671_carrier'] else 'non-carriers'} "
                      f"{r['transcribed_over_untranscribed']:.2f} (n = {int(r['tumours'])})"
                      for _, r in sbg[sbg["endpoint"] == STRAND_LABEL["atn"]].iterrows())
    m_int, m_alc, m_car, m_car0, m_pool = list(dict.fromkeys(sb["model"]))
    text = f"""Figure 5 | Exposures and the genome ({method} assignment of SBS signatures).
Tumours: TW {len(tw)} ({int((tw.chewer == 1).sum())} ever-chewers, {int((tw.chewer == 0).sum())} never-chewers); panel b also uses TCGA and Mutographs (339 tumours after removal of four hypermutators). Betel quid exposure is recorded in TW only.

a, Betel quid chewing and the genome within TW. Each point is one endpoint, tested in its own model for ever-chewers against never-chewers. Left, binary endpoints (Firth-penalised logistic regression; x axis, log2 odds ratio). Right, quantitative endpoints (ordinary least squares with HC3 standard errors on log10-transformed counts and burdens or untransformed fractions; x axis, standardised difference: the adjusted difference between chewers and never-chewers divided by the standard deviation of the endpoint in TW). {len(tested)} endpoints were tested ({nbin} binary and {len(tested) - nbin} quantitative; {fam}); {len(res) - len(tested)} were not tested because fewer than {MIN_EVENTS} tumours had or lacked the event, or a signature was above zero in fewer than {MIN_POSITIVE} TW tumours. Dashed line, nominal P = 0.05. Filled points with a black edge, global q < 0.05 (Benjamini-Hochberg over all {len(tested)} tests; n = {nq}); open points, q < 0.05 within the endpoint family only (n = {nf - nq if nf >= nq else 0}). Labelled: endpoints with nominal P < 0.05. Nominal P < 0.05: {nom_txt}. {ADJ_NOTE}.

b, Positive controls. Fold change in signature burden (log10(mutations + 1)) for ever- against never-smokers (SBS92, SBS109, ID3) and ever- against never-drinkers (DBS4, SBS16), in TW, TCGA, Mutographs and all cohorts pooled. Squares, estimate; lines, 95% CI. Column: fold change (asterisk, P < 0.05). Ever / never exposed tumours: {expo_txt}. A signature assigned to fewer than {MIN_POSITIVE} tumours of a group is not tested (n.t.): {nt_txt}. Models are adjusted for age, sex, tumour purity, the other habit, primary site and stage; the TW model also for chewing; the pooled model also for cohort (chewing is not recorded outside TW). TW has {int((tw.smoking == 0).sum())} never-smokers and {int((tw.alcohol == 0).sum())} never-drinkers.

c, What the analysis can exclude for a chewing signature. Left, fold change in burden for chewers against never-chewers for each of the {len(sig)} SBS, DBS and ID signatures tested in panel a (squares and lines, estimate and 95% CI; red, nominal P < 0.05). Orange ticks, the smallest fold change in either direction that this comparison would detect with {int(100 * POWER)}% power at two-sided P = 0.05 (minimum detectable effect; {mde_factor():.2f} standard errors). Median minimum detectable fold change {sig['mde_fold'].median():.1f} (range {sig['mde_fold'].min():.1f}-{sig['mde_fold'].max():.1f}). Right, spike-in simulation. A hypothetical signature absent from the fitted catalogue was added to the SBS96 catalogues of the TW chewers (load per tumour: Poisson with a gamma-distributed mean, shape {SIM_GAMMA_SHAPE:g}); x axis, mean spiked mutations per chewer tumour and its share of the median TW SBS burden ({med:,.0f}). {SIM_REPS} replicates per load, each a bootstrap of chewers and never-chewers. Solid lines, share of replicates in which exposure-blind de novo extraction (non-negative matrix factorisation, Kullback-Leibler loss, ranks {SIM_RANKS[0]} and {SIM_RANKS[1]}) returned a component with cosine similarity >= {SIM_COSINE} to the spiked profile. Dashed lines, share in which the profile, fitted together with the catalogue signatures by non-negative least squares, was higher in chewers (one-sided Mann-Whitney P < 0.05). Dotted line, {int(100 * POWER)}%. {' '.join(l + '.' for l in lines)} The adjustment note of this panel applies to the left plot ({ADJ_NOTE[0].lower() + ADJ_NOTE[1:]}); the simulation compares chewers with never-chewers without covariates. Absence of a detected enrichment is not evidence that chewing is not mutagenic.

d, Prespecified driver and signature endpoints, and the {N_LEADING} other endpoints of panel a with the smallest P (below the dashed line). Left, binary endpoints (odds ratio); right, signature and other burden endpoints (fold change). Squares and lines, estimate and 95% CI, coloured by endpoint family as in a. Columns: effect with 95% CI; global q of panel a. n.t., not tested. The numbers of altered or signature-positive tumours among chewers and never-chewers are in the source table (Figure5_{method}_panel_d_forest.csv). Y loss is not among the endpoints of this figure: its definition is being confirmed. {ADJ_NOTE}.

Panel e of the outline (ALDH2 x alcohol) is conditional on assignment, interaction and strand-bias evidence and is not drawn, because the three lines of evidence do not all support it. Assignment and interaction: {ald_txt}. Strand bias (SBS288 matrix; transcribed over untranscribed strand for T>C at ATN, the SBS16 channels; ratios of strand ratios from ordinary least squares with HC3 standard errors on log2((transcribed + 0.5) / (untranscribed + 0.5)), adjusted for age, sex, tumour purity, smoking, chewing, primary site and stage, and for cohort in the pooled model): pooled transcribed / untranscribed in TW, {g_txt}. Ever- against never-drinkers in TW {sb_txt('atn', m_alc)}; all cohorts pooled {sb_txt('atn', m_pool)}. rs671 carriers against non-carriers among TW drinkers {sb_txt('atn', m_car)}; among TW never-drinkers {sb_txt('atn', m_car0)}. Drinking x rs671 interaction {sb_txt('atn', m_int)}. Control, T>C at the other contexts: drinkers in TW {sb_txt('other', m_alc)}; carriers among TW drinkers {sb_txt('other', m_car)}; interaction {sb_txt('other', m_int)}. Results are in Figure5_{method}_ALDH2_alcohol.csv, Figure5_ALDH2_strand_bias_models.csv and Figure5_ALDH2_strand_bias_groups.csv.

Method notes. The simulation uses non-negative matrix factorisation as a stand-in for SigProfilerExtractor, which was used for the real extractions; it should be repeated with SigProfilerExtractor before the detection limits are quoted. Fold changes are of (count + 1). Signature presence models (Firth) are in the source table as a sensitivity analysis and are not part of the tested universe.
"""
    (OUT / f"Figure5_{method}_legend.txt").write_text(text)


# ============================================================================ main
def build(method, d, sim, sb, sbg):
    act = load_activities(method, d.index)
    t, eps = build_endpoints(d, act)
    res = chewing_associations(t, eps)
    ctrl = positive_controls(t)
    ald = aldh2(t, method)
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    draw_panel_a(fig, res)
    draw_panel_b(fig, ctrl)
    draw_panel_c(fig, res, sim)
    rows_d = draw_panel_d(fig, res)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"Figure5_{method}.{ext}", dpi=600,
                    bbox_inches=mpl.transforms.Bbox.from_extents(0, D_UP * FIG_H, FIG_W, FIG_H))
    plt.close(fig)
    res.to_csv(OUT / f"Figure5_{method}_chewing_associations.csv", index=False)
    ctrl.to_csv(OUT / f"Figure5_{method}_positive_controls.csv", index=False)
    rows_d.to_csv(OUT / f"Figure5_{method}_panel_d_forest.csv", index=False)
    ald.to_csv(OUT / f"Figure5_{method}_ALDH2_alcohol.csv", index=False)
    write_legend(method, t, res, ctrl, sim, ald, rows_d, sb, sbg)
    tested = res.dropna(subset=["p"])
    print(f"{method}: {len(tested)} endpoints tested, {int((tested.p < ALPHA).sum())} with P < 0.05, "
          f"{int((tested.q_global < ALPHA).sum())} with global q < 0.05; wrote {OUT / f'Figure5_{method}.png'}")


def main():
    use_arial()
    d = load_table()
    print("tumours:", d["cohort"].value_counts().to_dict(), "| TW chewers / never:",
          int((d.chewer == 1).sum()), "/", int((d.chewer == 0).sum()))
    sim = simulation(d)
    summary = sim.groupby(["profile", "mean_spiked_mutations"])[["denovo_recovered", "fitted_detected", "best_denovo_cosine"]].mean().reset_index()
    summary.to_csv(OUT / "Figure5_simulation_summary.csv", index=False)
    sb, sbg = strand_bias(d)
    sb.to_csv(OUT / "Figure5_ALDH2_strand_bias_models.csv", index=False)
    sbg.to_csv(OUT / "Figure5_ALDH2_strand_bias_groups.csv", index=False)
    for method in METHODS:
        build(method, d, sim, sb, sbg)
    print("done")


if __name__ == "__main__":
    main()
