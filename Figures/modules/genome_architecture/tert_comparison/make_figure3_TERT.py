#!/usr/bin/env python3
"""OSCC Figure 3 redrawn by TERT promoter status (exploratory): TERT mutant against TERT wild type.

    python make_figure3_TERT.py            draw the figure and write the tables

Question: do tumours with a TERT promoter mutation (C228T or C250T) have a quieter genome (lower
mutation burden, less copy-number change, fewer SVs) than tumours without, and does that hold
inside each cohort?

Same definitions as make_figure3.py (this script is a copy of it; the `collect` step is left out:
the tables of ../inputs are read, nothing is written there). What differs:

    groups     TERT mutant against TERT wild type: the callable tumours of panel a (status mutant or
               wild type with enough power). Uncertain, not evaluable and low-power tumours are left
               out of panels b-g. Panel a is the panel a of Figure 3, unchanged (by cohort group).
    tests      one adjusted model per measure, TERT mutant against wild type:
               yes / no measures   Firth logistic regression (as in ED2-F), penalised likelihood-ratio P
               counts, continuous  linear model on the plotted scale (log10(value + 1) for counts)
               covariates          cohort + the Figure 2 set: age, sex, purity, smoking, alcohol,
                                   primary site, stage (coded as in Figure 2; inputs/figure2_covariates.tsv)
               stars               Benjamini-Hochberg q over all measures of the figure
               also in the tables  the same model without cohort, the plain unadjusted test, the model
                                   inside each cohort, and the cohort (TW) coefficient with and
                                   without TERT status in the model
    panel e    no chromosome Y and no telomere length; tumour mutation
               burden (profile column, as in Figure 2) is added
    panel f    kataegis signatures: APOBEC3A and APOBEC3B are shown as one class, APOBEC, as for omikli
    panel g    new: the TERT coefficient inside each cohort and over all cohorts, for the main measures

Tumour coverage is not a covariate. HNC3844 is never used.
Every definition is written to out/Figure3_TERT_definitions.md at each run.
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent

# =============================================================================================
# INPUT: the tables of Figure 3 (../inputs, written by `make_figure3.py collect`; read only) and
# the covariates of the Figure 2 models (COVARIATES_FILE).
# =============================================================================================
INPUTS_DIR = HERE.parent / "inputs"
COVARIATES_FILE = HERE.parents[2] / "inputs" / "derived" / "covariates.tsv"
OUT_DIR = HERE / "out"
INPUT_FILES = {
    "profile_TW": "profile_TW_OSCC.txt",
    "profile_TCGA": "profile_TCGA_OSCC.txt",
    "profile_Mutographs": "profile_Mutograph_OSCC.txt",
    "sources": "sources_per_patient.tsv",          # which file was used for which patient
    "missing": "missing_inputs.tsv",                # expected files not found or not readable
    "ascat": "ascat_segments.tsv.gz",               # ASCAT segments, chr1-22 and X
    "tert_tumour": "TERT_calls_per_tumour.tsv",
    "tert_group": "TERT_group_frequencies.tsv",
    "sv": "sv_records.tsv.gz",                      # Delly PASS somatic records, one per row
    "driver_sv": "driver_sv.tsv",                   # SV entries of the Figure 2 driver status tables
    "figure2_cn": "figure2_ploidy_wgd.tsv",         # Ploidy and WGD of the same tables (check only)
    "amplicon_features": "amplicon_features.tsv",   # AmpliconSuite: one row per classified feature
    "amplicon_genes": "amplicon_genes.tsv",         # AmpliconSuite gene lists
    "clustered": "clustered_mutations.tsv.gz",      # kataegis and omikli mutations
    "kataegis_matrix": "Kateagis.SBS96.all",
    "omikli_matrix": "Omikli.SBS96.all",
    "kataegis_activities": "kataegis_S3_NMF_Activities.txt",
    "kataegis_signatures": "kataegis_S3_Signatures.txt",
    "omikli_activities": "omikli_S6_NMF_Activities.txt",
    "omikli_signatures": "omikli_S6_Signatures.txt",
    "sbs_total": "sbs_total_per_tumour.tsv",
    "gistic_lesions": "gistic_pooled_all_lesions.conf_95.txt",   # pooled GISTIC2 run: peaks and calls
    "gistic_scores": "gistic_pooled_scores.gistic",              # pooled GISTIC2 run: G-score and q along the genome
    "gistic_samples": "gistic_pooled_sample_map.tsv",            # pooled GISTIC2 run: sample name -> patient
    "shatterseek_tumours": "shatterseek_per_tumour.tsv",         # ShatterSeek run: one row per tumour
    "shatterseek_calls": "shatterseek_calls.tsv",                # ShatterSeek run: one row per called chromosome
    "shatterseek_summary": "shatterseek_summary.txt",            # ShatterSeek run: version, criteria, warnings
}
# Without the ShatterSeek result panel d can be drawn without chromothripsis (--allow-missing).
INPUTS_FROM_A_LATER_RUN = {"shatterseek_tumours", "shatterseek_calls", "shatterseek_summary"}
RUN_INFO = {"shatterseek": "ShatterSeek (version not read)"}     # filled from shatterseek_summary.txt

# =============================================================================================
# SETTINGS
# =============================================================================================
COHORTS = ["TW", "TCGA", "Mutographs"]
# Panel a (unchanged from Figure 3): the four cohort groups, TW chewers against each other group.
COHORT_GROUPS = ["TW chewers", "TW never-chewers", "TCGA", "Mutographs"]
COHORT_GROUP_COLOURS = {"TW chewers": "#2B7CD7", "TW never-chewers": "#8FBBEA", "TCGA": "#1B946A",
                        "Mutographs": "#AC6009"}
COHORT_AXIS_LABEL = {"TW chewers": "TW-C", "TW never-chewers": "TW-N", "TCGA": "TCGA", "Mutographs": "Mut"}
COHORT_COLOURS = {"TW": "#2B7CD7", "TCGA": "#1B946A", "Mutographs": "#AC6009"}     # panel g
# Panels b-g: the two TERT groups. The first is the reference of every model.
TERT_GROUPS = ["TERT wild type", "TERT mutant"]
TERT_GROUP_COLOURS = {"TERT wild type": "#9AA0A6", "TERT mutant": "#00798C"}
TERT_AXIS_LABEL = {"TERT wild type": "WT", "TERT mutant": "Mutant"}
TERT_STATUS_GROUP = {"wild_type": "TERT wild type", "mutant": "TERT mutant"}       # status in TERT_calls_per_tumour.tsv
GROUPS = list(TERT_GROUPS)
GROUP_COLOURS = dict(TERT_GROUP_COLOURS)
GROUP_AXIS_LABEL = dict(TERT_AXIS_LABEL)
REFERENCE_GROUP = TERT_GROUPS[0]
TESTED_GROUP = TERT_GROUPS[1]


def use_groups(which):
    """Panel a is drawn with the cohort groups, everything else with the TERT groups."""
    global REFERENCE_GROUP
    groups, colours, labels = ((COHORT_GROUPS, COHORT_GROUP_COLOURS, COHORT_AXIS_LABEL) if which == "cohort"
                               else (TERT_GROUPS, TERT_GROUP_COLOURS, TERT_AXIS_LABEL))
    GROUPS[:] = groups
    for target, source in ((GROUP_COLOURS, colours), (GROUP_AXIS_LABEL, labels)):
        target.clear()
        target.update(source)
    REFERENCE_GROUP = groups[0]


# ---- models ----
# Covariates of the Figure 2 models (oncoplot_one_hit.build_adjusted_design_matrix), in its order.
CONTINUOUS_COVARIATES = ["Age", "Tumor_purity"]                 # standardised
CATEGORICAL_COVARIATES = [("Smoking", ["Never", "Ever"]), ("Alcohol", ["Never", "Ever"]),
                          ("Primary_site", ["Others", "Buccal", "Tongue"]), ("Tumor_stage", ["Early", "Late"])]
COVARIATE_COLUMNS = CONTINUOUS_COVARIATES + ["Sex"] + [c for c, _ in CATEGORICAL_COVARIATES]
SPARSE_EVENTS = 5                         # fewer events or non-events than this in a TERT group: flagged
Q_SHOWN = 0.05                            # stars: Benjamini-Hochberg q over the measures of the figure

EXCLUDED_PATIENTS = {"HNC3844"}           # not OSCC: never used
# Patients for which the file named by the patient ID must be used and the sequencing sample
# name of convert.txt must not.
NEVER_CONVERT = {"HNC4041", "HNC4046"}
# Delly names the tumours of these two patients differently.
DELLY_NAME = {"HNC4041": "HNC4041_2", "HNC4046": "HNC4046_2"}

# ---- copy number ----
AUTOSOMAL_REFERENCE_BP = 2_875_001_522
WGD_MINIMUM_AUTOSOMAL_COVERAGE = 0.90     # share of the autosomes ASCAT must cover
ARM_EVENT_FRACTION = 0.50                 # share of the covered arm in a state for an arm call
ARM_MINIMUM_COVERAGE = 0.70               # share of the arm ASCAT must cover
FOCAL_MAX_BP = 3_000_000                  # event at a locus shorter than this = focal (as in the FAT1 audit)
# high-level amplification: total CN > 2 x ploidy + 1 (rule of Figure2/oscc_driver_status.py)
# Loci of panel b. Their intervals are not typed here: each is the wide peak
# of the pooled GISTIC2 run (the common region set), found from the gene span below (resolve_loci).
LOCUS_GENES = [                           # GRCh38; name shown, gene, chromosome, gene start, gene end, direction
    ("FAT1", "FAT1", "4", 186_587_783, 186_726_696, "del"),
    ("CDKN2A", "CDKN2A", "9", 21_967_752, 21_995_301, "del"),
    ("8p23.2 (CSMD1)", "CSMD1", "8", 2_935_353, 4_994_972, "del"),
    ("CCND1", "CCND1", "11", 69_641_156, 69_654_474, "amp"),
    ("EGFR", "EGFR", "7", 55_019_017, 55_211_628, "amp"),
]
LOCI = []                                 # name, chromosome, start, end, direction: filled by resolve_loci
LOCUS_INFO = {}                           # name -> gene span, GISTIC peak and how the interval was chosen
GISTIC_Q = 0.25                           # q cut-off of the GISTIC2 run (-qvt 0.25): peaks, full colour of the track
SHOW_GISTIC_TRACK = True                  # False: panel b without the pooled GISTIC track (loci are not changed)
CHR_LEN = {
    1: 248956422, 2: 242193529, 3: 198295559, 4: 190214555, 5: 181538259, 6: 170805979,
    7: 159345973, 8: 145138636, 9: 138394717, 10: 133797422, 11: 135086622, 12: 133275309,
    13: 114364328, 14: 107043718, 15: 101991189, 16: 90338345, 17: 83257441, 18: 80373285,
    19: 58617616, 20: 64444167, 21: 46709983, 22: 50818468,
}
CENTROMERE = {
    1: 123_400_000, 2: 93_900_000, 3: 90_900_000, 4: 50_000_000, 5: 48_750_000, 6: 60_550_000,
    7: 60_100_000, 8: 45_200_000, 9: 43_850_000, 10: 39_800_000, 11: 53_400_000, 12: 35_500_000,
    13: 17_700_000, 14: 17_150_000, 15: 19_000_000, 16: 36_850_000, 17: 25_050_000,
    18: 18_450_000, 19: 26_150_000, 20: 28_050_000, 21: 11_950_000, 22: 15_550_000,
}
ACROCENTRIC = {13, 14, 15, 21, 22}        # short arms not called
ARMS = []
for _c in range(1, 23):
    if _c not in ACROCENTRIC:
        ARMS.append((f"{_c}p", _c, 0, CENTROMERE[_c]))
    ARMS.append((f"{_c}q", _c, CENTROMERE[_c], CHR_LEN[_c]))

# ---- structural variants ----
SV_CLASSES = [("DEL", "Deletion"), ("DUP", "Tandem dupl."), ("INV", "Inversion"), ("BND", "Transloc.")]
SV_SIZE_CLASSES = ["DEL", "DUP", "INV"]
# SV classes of the driver status tables that disrupt the coding sequence (Figure 2 rules); the
# record must be PRECISE, as required there. A whole-gene inversion or duplication is not counted.
DRIVER_DISRUPTING_SV = {"CDS_DISRUPTING_SV", "CDS_DELETING_SV", "CDS_REORDERING_SV"}
DRIVER_SV_MIN_TUMOURS = 3
DRIVER_SV_MAX_GENES = 8

# ---- amplicons ----
CHROMOTHRIPSIS_SHOWN = "high confidence"   # class of the ShatterSeek tutorial drawn in panel d (low: tables, Extended Data)
AMPLICON_CLASSES = ["ecDNA", "BFB", "Complex non-cyclic", "Linear"]
AMPLICON_COLOURS = {"ecDNA": "#C94C4C", "BFB": "#7A3E78", "Complex non-cyclic": "#D9962B",
                    "Linear": "#8C8C8C", "Unresolved": "#C8C8C8"}
ONCOGENE_ROWS_FIRST = ["EGFR", "CCND1"]
ONCOGENE_MAX_ROWS = 10

# ---- clustered mutations ----
CLUSTER_SOLUTIONS = {
    "kataegis": {"cutoff": 20, "labels": {"SBS96A": "APOBEC", "SBS96B": "APOBEC"}},   # 3A + 3B merged
    "omikli": {"cutoff": 50, "labels": {"SBS96A": "APOBEC", "SBS96B": "APOBEC"}},
}
APOBEC_MIN_TCW_SHARE = 0.40               # check of the APOBEC labels
REFIT_MAX_MEDIAN_DIFFERENCE = 0.02
SV_NEAR_BP = 10_000                       # cluster within this distance of an SV breakpoint

FIGURE_WIDTH_IN = 7.2                     # 183 mm
FIGURE_HEIGHT_IN = 11.75                  # Figure 3 (9.47) + panel g
PANEL_A_DROP_PT = 18.0                    # the bars of panel a are drawn this much lower (points)
PANEL_A_SCHEME_DROP_PT = 3.0              # and its scheme this much
FONT_SIZE = 5.5
FIGURE_FONT_RC = {                        # the Figure 1 font block
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Helvetica Neue", "Liberation Sans", "DejaVu Sans"],
    "mathtext.default": "regular", "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.cal": "Arial:italic",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
}


# =============================================================================================
# Small helpers
# =============================================================================================
def base_id(value) -> str:
    """HNC8307_A, PD52651_A_final, PD54171_tumor -> patient ID as in the profiles."""
    s = str(value).strip()
    s = re.sub(r"_final$", "", s)
    s = re.sub(r"_(tumou?r|normal)(_recal)?$", "", s, flags=re.I)
    return re.sub(r"_A$", "", s)


def as_list(value):
    return list(value) if isinstance(value, (list, tuple)) else [value]


def chrom_name(value) -> str:
    return re.sub(r"^chr", "", str(value).strip(), flags=re.I)


def to_float(value):
    try:
        return float(str(value).replace("%", "").replace(",", ""))
    except (TypeError, ValueError):
        return float("nan")


def exact_ci(k, n, level=0.95):
    """Exact (Clopper-Pearson) interval of a proportion."""
    from scipy.stats import beta
    if n == 0:
        return float("nan"), float("nan")
    a = (1 - level) / 2
    low = 0.0 if k == 0 else float(beta.ppf(a, k, n - k + 1))
    high = 1.0 if k == n else float(beta.ppf(1 - a, k + 1, n - k))
    return low, high


def holm(p_values):
    p = np.asarray(p_values, float)
    out = np.full(len(p), np.nan)
    ok = np.where(np.isfinite(p))[0]
    order = ok[np.argsort(p[ok])]
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(order) - rank) * p[i]))
        out[i] = running
    return out


def stars(p):
    if not np.isfinite(p):
        return ""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def read_patients(profile_paths) -> pd.DataFrame:
    """One row per tumour of the current cohort, from the three profiles."""
    rows = []
    for cohort in COHORTS:
        path = Path(profile_paths[cohort])
        if not path.exists():
            sys.exit(f"ERROR: profile not found: {path}")
        table = pd.read_csv(path, sep="\t", dtype=str)
        for record in table.to_dict("records"):
            patient = base_id(record.get("Patient", ""))
            if not patient or patient == "nan" or patient in EXCLUDED_PATIENTS:
                continue
            group = cohort
            if cohort == "TW":
                chew = str(record.get("Chewer", "")).strip().lower()
                if chew == "chewer":
                    group = "TW chewers"
                elif chew == "never_chewer":
                    group = "TW never-chewers"
                else:
                    sys.exit(f"ERROR: {path}: patient {patient} has Chewer = {record.get('Chewer')!r}")
            sex = str(record.get("Sex", "")).strip().upper()[:1]
            rows.append({
                "cohort": cohort, "patient": patient, "group": group,
                "sex": sex if sex in ("M", "F") else "",
                "age": to_float(record.get("Age")), "purity": to_float(record.get("Purity")),
                "ploidy_profile": to_float(record.get("Ploidy")),
                "tumour_coverage": to_float(record.get("Tumor_Coverage")),
                "normal_coverage": to_float(record.get("Normal_Coverage")),
                "ecDNA_count_profile": to_float(record.get("ecDNA counts")),
            })
    patients = pd.DataFrame(rows)
    if patients["patient"].duplicated().any():
        sys.exit("ERROR: a patient occurs twice in the profiles: "
                 + ", ".join(patients.loc[patients["patient"].duplicated(), "patient"]))
    return patients


# =============================================================================================
# STEP 2: analysis
# =============================================================================================
STATS = []        # every test and model of panels b-g: out/Figure3_TERT_tests.tsv
STATS_A = []      # the cohort tests of panel a, as in Figure 3: out/Figure3_TERT_panel_a_tests.tsv
SUMMARY = []      # numbers shown in the figure: out/Figure3_TERT_group_summary.tsv
MODEL = {"table": None}   # patient -> cohort, TERT group and the Figure 2 covariates (set by step_figure)
Q_VALUES = {}     # (panel, measure) -> Benjamini-Hochberg q of the main model (filled after the first pass)
MAIN_MODEL = "adjusted: cohort + Figure 2 covariates"
# Measures of panel g: name in the tests table, label in the panel.
FOREST_CONTINUOUS = [
    ("Tumour mutation burden (log10 per Mb)", "Mutation burden"),
    ("FGA (% of autosomes)", "Fraction of genome altered"),
    ("LOH burden (% of autosomes)", "LOH burden"),
    ("Ploidy", "Ploidy"),
    ("Aneuploidy score (arms gained or lost)", "Arms gained or lost"),
    ("SVs per tumour", "SVs per tumour"),
    ("Kataegis events per tumour", "Kataegis events"),
    ("Omikli SBSs per tumour", "Omikli SBSs"),
]
FOREST_BINARY = [
    ("WGD (one or two doublings)", "WGD"),
    ("Chromothripsis (ShatterSeek, high confidence): tumours with >= 1 chromosome", "Chromothripsis"),
    ("ecDNA: tumours with >= 1", "ecDNA"),
    ("BFB: tumours with >= 1", "BFB"),
    ("Complex non-cyclic: tumours with >= 1", "Complex non-cyclic"),
    ("Linear: tumours with >= 1", "Linear amplicon"),
    ("Tumours with kataegis", "Kataegis"),
]


def cohort_tests(panel, measure, values, kind):
    """Panel a, as in Figure 3: every pair of cohort groups, Fisher's exact test,
    Holm-adjusted over the six comparisons. values: group -> (events, n)."""
    from itertools import combinations
    from scipy import stats
    rows = []
    for first, group in combinations(GROUPS, 2):
        (k1, n1), (k2, n2) = values[first], values[group]
        p = estimate = np.nan
        if n1 > 0 and n2 > 0:
            p = float(stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1])
            add = 0.5 if 0 in (k1, n1 - k1, k2, n2 - k2) else 0.0
            estimate = ((k1 + add) / (n1 - k1 + add)) / ((k2 + add) / (n2 - k2 + add))
        rows.append({"panel": panel, "measure": measure, "comparison": f"{first} vs {group}",
                     "first_group": first, "group": group, "test": "Fisher exact", "estimate": estimate,
                     "estimate_is": "odds ratio (first group / second group; 0.5 added if a cell is 0)",
                     "reference": f"{k1}/{n1}", "other": f"{k2}/{n2}", "p": p})
    marks = {}
    for row, value in zip(rows, holm([r["p"] for r in rows])):
        row["p_holm"] = value
        marks[(row["first_group"], row["group"])] = stars(value)
        STATS_A.append(row)
    return marks


def benjamini_hochberg(p_values):
    p = np.asarray(p_values, float)
    q = np.full(len(p), np.nan)
    ok = np.where(np.isfinite(p))[0]
    if len(ok):
        order = ok[np.argsort(p[ok])]
        ranked = p[order] * len(ok) / np.arange(1, len(ok) + 1)
        q[order] = np.minimum(1.0, np.minimum.accumulate(ranked[::-1])[::-1])
    return q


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


def design_matrix(frame, required, optional=()):
    """Intercept, the `required` columns (the first one is the term reported; None is returned if they
    are not identifiable), then the `optional` columns and the Figure 2 covariates in the order of
    oncoplot_one_hit.build_adjusted_design_matrix; each of those is added only if the matrix keeps
    full rank. Returns the matrix and the names of the columns that were left out."""
    columns = [np.ones(len(frame))] + [np.asarray(c, float) for _, c in required]
    if np.linalg.matrix_rank(np.column_stack(columns)) < len(columns):
        return None, []
    left_out = []

    def add(name, values):
        proposed = np.column_stack(columns + [np.asarray(values, float)])
        if np.linalg.matrix_rank(proposed) == proposed.shape[1]:
            columns.append(np.asarray(values, float))
        else:
            left_out.append(name)

    for name, values in optional:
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
            sys.exit(f"ERROR: unexpected {column} value(s) in {COVARIATES_FILE}: {unexpected}")
        observed = [level for level in levels if frame[column].eq(level).any()]
        for level in observed[1:]:
            add(f"{column}={level}", frame[column].eq(level))
    return np.column_stack(columns), left_out


def fit_first_term(frame, kind, required, optional=()):
    """One model; the coefficient of the first `required` column with SE and P.
    Binary: Firth logistic regression, penalised likelihood-ratio P, Wald interval (as ED2-F).
    Continuous: ordinary least squares on frame['y'], t test."""
    from scipy import stats
    out = {"n": int(len(frame)), "estimate": np.nan, "se": np.nan, "p": np.nan, "note": ""}
    if len(frame) < 10:
        out["note"] = "fewer than 10 tumours"
        return out
    y = frame["y"].to_numpy(float)
    if kind == "binary" and not 0 < y.sum() < len(y):
        out["note"] = "no events or only events"
        return out
    x, left_out = design_matrix(frame, required, optional)
    if x is None:
        out["note"] = "term not identifiable (one group only)"
        return out
    out["model_terms"] = int(x.shape[1])
    if left_out:
        out["note"] = "left out (not identifiable): " + ", ".join(left_out)
    if len(y) - x.shape[1] < 3:
        out["note"] = "too few tumours for the model"
        return out
    try:
        if kind == "binary":
            beta, ll_full, information, ok_full = firth_fit(x, y)
            _, ll_null, _, ok_null = firth_fit(x, y, fixed=1)
            if not (ok_full and ok_null):
                out["note"] = (out["note"] + "; " if out["note"] else "") + "model failure: not converged"
                return out
            out.update(estimate=float(beta[1]), se=float(np.sqrt(np.linalg.inv(information)[1, 1])),
                       p=float(stats.chi2.sf(max(0.0, 2.0 * (ll_full - ll_null)), 1)))
        else:
            beta, *_ = np.linalg.lstsq(x, y, rcond=None)
            dof = len(y) - x.shape[1]
            residual = y - x @ beta
            se = float(np.sqrt((residual @ residual / dof) * np.linalg.inv(x.T @ x)[1, 1]))
            out.update(estimate=float(beta[1]), se=se,
                       p=float(2 * stats.t.sf(abs(beta[1] / se), dof)) if se > 0 else np.nan)
    except (np.linalg.LinAlgError, FloatingPointError, ValueError) as error:
        out["note"] = (out["note"] + "; " if out["note"] else "") + f"model failure: {type(error).__name__}"
    return out


def group_tests(panel, measure, values, kind, flags=None, count=False, percent=False):
    """TERT mutant against TERT wild type for one measure; every row goes to STATS.

    kind "continuous": values = group -> Series (index: patient). Modelled on the plotted scale:
        x 100 if percent, log10(value + 1) if count.
    kind "binary": flags = Series (index: the evaluable patients, value 0 / 1).
    Rows: the plain test (Mann-Whitney U or Fisher), the main model (cohort + Figure 2 covariates),
    the same without cohort, the model inside each cohort, and the coefficient of TW (against TCGA
    and Mutographs) without and with TERT status in the model.
    Returns {TERT mutant: stars}: from the Benjamini-Hochberg q of the main model once the first pass
    has filled Q_VALUES."""
    from scipy import stats
    table = MODEL["table"]
    if kind == "binary":
        y = pd.Series(flags).astype(float)
        scale = "yes / no"
    else:
        y = pd.concat([pd.Series(values[g]) for g in GROUPS]).astype(float)
        if percent:
            y = y * 100
        if count:
            y = np.log10(y + 1)
        scale = "log10(value + 1)" if count else ("percent" if percent else "as plotted")
    y = y[np.isfinite(y) & y.index.isin(table.index)]
    frame = table.loc[y.index].copy()
    frame["y"] = y.to_numpy(float)
    mutant = frame["group"] == TESTED_GROUP
    a, b = frame.loc[mutant, "y"], frame.loc[~mutant, "y"]
    base = {"panel": panel, "measure": measure, "kind": kind, "scale": scale}
    if kind == "binary":
        k1, n1, k2, n2 = int(a.sum()), len(a), int(b.sum()), len(b)
        described = {"mutant": f"{k1}/{n1}", "wild_type": f"{k2}/{n2}"}
        sparse = int(min(k1, n1 - k1, k2, n2 - k2) < SPARSE_EVENTS)
        p = estimate = np.nan
        if n1 and n2:
            p = float(stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])[1])
            add = 0.5 if 0 in (k1, n1 - k1, k2, n2 - k2) else 0.0
            estimate = float(np.log(((k1 + add) / (n1 - k1 + add)) / ((k2 + add) / (n2 - k2 + add))))
        unadjusted = {"model": "unadjusted: Fisher exact", "estimate": estimate,
                      "estimate_is": "log odds ratio (mutant / wild type; 0.5 added if a cell is 0)"}
        estimate_is = "log odds ratio (mutant / wild type)"
    else:
        described = {"mutant": f"median {a.median():.4g} (n={len(a)})" if len(a) else "n=0",
                     "wild_type": f"median {b.median():.4g} (n={len(b)})" if len(b) else "n=0"}
        sparse = 0
        p = estimate = np.nan
        if len(a) >= 3 and len(b) >= 3:
            p = float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue)
            estimate = float(a.median() - b.median())
        unadjusted = {"model": "unadjusted: Mann-Whitney U", "estimate": estimate,
                      "estimate_is": f"difference of medians (mutant - wild type; {scale})"}
        estimate_is = f"difference (mutant - wild type; {scale})"
    STATS.append({**base, **unadjusted, "term": "TERT mutant vs wild type", "n": len(frame), **described, "p": p,
                  "sparse_data": sparse})

    complete = frame.dropna(subset=COVARIATE_COLUMNS)
    dropped = len(frame) - len(complete)
    sd = float(complete["y"].std()) if kind == "continuous" and len(complete) > 2 else np.nan

    def record(model, term, sub, required, optional=(), term_is=estimate_is):
        fit = fit_first_term(sub, kind, required(sub), optional(sub) if optional else ())
        is_mutant = sub["group"] == TESTED_GROUP
        row = {**base, "model": model, "term": term, "n": fit["n"], "estimate": fit["estimate"], "se": fit["se"],
               "ci95_low": fit["estimate"] - 1.959964 * fit["se"], "ci95_high": fit["estimate"] + 1.959964 * fit["se"],
               "estimate_is": term_is, "p": fit["p"], "model_terms": fit.get("model_terms", np.nan),
               "dropped_missing_covariate": dropped, "note": fit["note"]}
        if kind == "binary":
            k1, n1 = int(sub.loc[is_mutant, "y"].sum()), int(is_mutant.sum())
            k2, n2 = int(sub.loc[~is_mutant, "y"].sum()), int((~is_mutant).sum())
            row.update(mutant=f"{k1}/{n1}", wild_type=f"{k2}/{n2}", odds_ratio=float(np.exp(fit["estimate"])),
                       sparse_data=int(min(k1, n1 - k1, k2, n2 - k2) < SPARSE_EVENTS))
        else:
            row.update(mutant=f"n={int(is_mutant.sum())}", wild_type=f"n={int((~is_mutant).sum())}",
                       standardised_estimate=fit["estimate"] / sd if sd and sd > 0 else np.nan,
                       standardised_se=fit["se"] / sd if sd and sd > 0 else np.nan, sparse_data=0)
        STATS.append(row)
        return row

    tert_term = lambda sub: [("TERT", sub["group"] == TESTED_GROUP)]                           # noqa: E731
    cohort_terms = lambda sub: [(f"cohort={c}", sub["cohort"] == c) for c in COHORTS[1:]]      # noqa: E731
    main = record(MAIN_MODEL, "TERT mutant vs wild type", complete, tert_term, cohort_terms)
    record("adjusted: Figure 2 covariates, no cohort", "TERT mutant vs wild type", complete, tert_term)
    for cohort in COHORTS:
        record(f"within {cohort}: Figure 2 covariates", "TERT mutant vs wild type",
               complete[complete["cohort"] == cohort], tert_term)
    cohort_is = estimate_is.replace("mutant / wild type", "TW / other cohorts").replace(
        "mutant - wild type", "TW - other cohorts")
    record("cohort effect, Figure 2 covariates, without TERT", "TW vs TCGA and Mutographs", complete,
           lambda sub: [("TW", sub["cohort"] == "TW")], term_is=cohort_is)
    record("cohort effect, Figure 2 covariates, with TERT", "TW vs TCGA and Mutographs", complete,
           lambda sub: [("TW", sub["cohort"] == "TW"), ("TERT", sub["group"] == TESTED_GROUP)], term_is=cohort_is)
    shown = Q_VALUES.get((panel, measure), main["p"]) if Q_VALUES else main["p"]
    return {TESTED_GROUP: stars(shown)}


def classify_wgd(ploidy, p_loh):
    """Whole-genome doubling: 0, 1 or 2 doublings.

    ploidy = the Ploidy column of the profile (the value Figure 2 uses);
    p_loh  = share of the covered autosomal bases of the ASCAT segments with nMinor = 0.
    Nothing is read from a WGD column. Figure2/oscc_driver_status.py computes WGD the same way
    (its function compute_wgd); the figure step checks that both give the same value.
    """
    if ploidy > -2.5 * p_loh + 5:        # two doublings: tested first
        return 2
    if ploidy > -1.5 * p_loh + 3:        # one doubling
        return 1
    return 0


def locus_event(chrom_segments, start, end, direction, neutral, ploidy, arm):
    """Copy-number event of one tumour at one locus: (class, extent, depth, run bp, arm share, minor).

    minor = nMinor of the segment the call is made on: the allelic state, kept apart from the extent."""
    s = chrom_segments
    if s is None or s.empty:
        return "not covered", "", np.nan, np.nan, np.nan, np.nan
    seg_start, seg_end = s["startpos"].to_numpy(), s["endpos"].to_numpy()
    total = (s["nmajor"] + s["nminor"]).to_numpy()
    touching = np.where((seg_end >= start) & (seg_start <= end))[0]
    if len(touching) == 0:
        return "not covered", "", np.nan, np.nan, np.nan, np.nan
    if direction == "del":
        i = touching[np.argmin(total[touching])]
        in_state = total < neutral
        deep = total[i] == 0
    else:
        i = touching[np.argmax(total[touching])]
        in_state = total > neutral
        deep = total[i] > 2 * ploidy + 1
    depth = float(total[i])
    minor = float(s["nminor"].to_numpy()[i])
    if not in_state[i]:
        return "none", "", depth, 0.0, 0.0, minor
    left = right = i
    while left > 0 and in_state[left - 1]:
        left -= 1
    while right < len(total) - 1 and in_state[right + 1]:
        right += 1
    run_bp = float(seg_end[right] - seg_start[left] + 1)
    overlap = np.clip(np.minimum(seg_end, arm[1]) - np.maximum(seg_start, arm[0]) + 1, 0, None)
    arm_share = float(overlap[in_state].sum() / overlap.sum()) if overlap.sum() > 0 else np.nan
    if arm_share >= ARM_EVENT_FRACTION:
        extent = "arm-level"
    elif run_bp < FOCAL_MAX_BP:
        extent = "focal"
    else:
        extent = "sub-arm"
    return ("deep" if deep else extent), extent, depth, run_bp, arm_share, minor


def allelic_state(total, minor, neutral):
    """Allelic state of a segment, with the classes of the LOH burden: independent of the event extent."""
    if not np.isfinite(total) or not np.isfinite(minor):
        return "not covered"
    if total == 0:
        return "homozygous deletion"
    if minor > 0:
        return "heterozygous"
    return "copy-neutral LOH" if total == neutral else ("LOH with loss" if total < neutral else "LOH with gain")


def parse_limits(text):
    """'chr4:186547793-187310242(probes 77132:77140)' -> ('4', 186547793, 187310242)."""
    match = re.match(r"\s*chr(\w+):(\d+)-(\d+)", str(text))
    if not match:
        raise ValueError(f"GISTIC limits not understood: {text!r}")
    return match.group(1), int(match.group(2)), int(match.group(3))


def read_gistic_lesions(path):
    """all_lesions file of GISTIC2 -> (peaks, calls).

    peaks: one row per peak. calls: peak x sample table of 0 (no event), 1 (beyond the low
    threshold of GISTIC) and 2 (beyond the high threshold). The '- CN values' rows are not used.
    """
    raw = pd.read_csv(path, sep="\t", dtype=str)
    raw = raw.loc[:, [c for c in raw.columns if c.strip() and not c.startswith("Unnamed")]]
    raw.columns = [c.strip() for c in raw.columns]
    raw = raw[~raw["Unique Name"].str.contains("CN values")].reset_index(drop=True)
    fixed = list(raw.columns[:9])
    rows = []
    for r in raw.itertuples(index=False):
        kind = "amp" if r[0].strip().startswith("Amplification") else "del"
        chrom, wide_start, wide_end = parse_limits(r[2])
        _, peak_start, peak_end = parse_limits(r[3])
        _, region_start, region_end = parse_limits(r[4])
        rows.append({"peak": f"{kind} {r[0].split()[-1]}", "direction": kind, "band": r[1].strip(), "chr": chrom,
                     "wide_start": wide_start, "wide_end": wide_end, "peak_start": peak_start,
                     "peak_end": peak_end, "region_start": region_start, "region_end": region_end,
                     "q": float(r[5]), "residual_q": float(r[6])})
    peaks = pd.DataFrame(rows)
    calls = raw.drop(columns=fixed).apply(pd.to_numeric, errors="coerce")
    calls.index = peaks["peak"]
    return peaks, calls


def resolve_loci(peaks):
    """Fill LOCI: the interval of each locus of LOCUS_GENES is the wide peak of the pooled GISTIC2 run.

    1. the significant peak (q < GISTIC_Q) of the same direction whose wide peak overlaps the gene;
    2. else the significant peak whose region holds the gene and whose wide peak is the nearest: the
       locus is then named by the band of the peak, with the gene in brackets;
    3. else the gene span, with a WARNING in the notes.
    Returns the notes.
    """
    LOCI.clear()
    LOCUS_INFO.clear()
    notes = []
    for name, gene, chrom, gene_start, gene_end, direction in LOCUS_GENES:
        info = {"gene": gene, "gene_start": gene_start, "gene_end": gene_end, "peak": "", "band": "", "q": np.nan}
        candidates = peaks[(peaks["direction"] == direction) & (peaks["chr"] == chrom) & (peaks["q"] < GISTIC_Q)]
        inside = candidates[(candidates["wide_start"] <= gene_end) & (candidates["wide_end"] >= gene_start)]
        around = candidates[(candidates["region_start"] <= gene_end) & (candidates["region_end"] >= gene_start)]
        if len(inside):
            peak = inside.sort_values("q").iloc[0]
            shown, how = name, f"{gene} overlaps the wide peak"
        elif len(around):
            gap = np.maximum(around["wide_start"] - gene_end, gene_start - around["wide_end"])
            peak = around.loc[gap.idxmin()]
            shown = f"{peak['band']} ({gene})"
            how = (f"{gene} is {gap.min() / 1e6:.2f} Mb outside the wide peak and inside the region of the peak "
                   f"(chr{chrom}:{peak['region_start']:,}-{peak['region_end']:,})")
        else:
            peak = None
            shown, how = name, "no pooled GISTIC peak at this gene: gene span used"
            notes.append(f"WARNING: {name}: no significant pooled GISTIC {direction} peak holds {gene}; "
                         "the gene span is used as the interval.")
        if peak is None:
            start, end = gene_start, gene_end
        else:
            start, end = int(peak["wide_start"]), int(peak["wide_end"])
            info.update(peak=peak["peak"], band=peak["band"], q=float(peak["q"]))
        info.update(start=start, end=end, how=how, direction=direction, chr=chrom)
        LOCI.append((shown, chrom, start, end, direction))
        LOCUS_INFO[shown] = info
    return notes


def arm_axis_x(chrom, position):
    """x of genomic positions on the axis of the arm heat map: one column per arm of ARMS, all of the
    same width, linear inside an arm. Short arms that are not drawn fall on the left edge of the long arm."""
    chrom = np.atleast_1d(np.asarray(chrom)).astype(int)
    position = np.atleast_1d(np.asarray(position, float))
    x = np.full(len(position), np.nan)
    for i, (_, c, arm_start, arm_end) in enumerate(ARMS):
        first = all(other != c for _, other, _, _ in ARMS[:i])
        last = all(other != c for _, other, _, _ in ARMS[i + 1:])
        mask = (chrom == c) & (position >= (-np.inf if first else arm_start)) & (position < (np.inf if last else arm_end))
        x[mask] = i - 0.5 + np.clip((position[mask] - arm_start) / (arm_end - arm_start), 0.0, 1.0)
    return x


def analyse_copy_number(patients, ascat):
    """Per tumour: ploidy, pLOH, WGD, FGA, LOH classes, arm calls, aneuploidy score, locus events."""
    ascat = ascat.copy()
    ascat["chr"] = ascat["chr"].astype(str)
    for column in ("startpos", "endpos", "nmajor", "nminor"):
        ascat[column] = pd.to_numeric(ascat[column], errors="coerce")
    ascat = ascat.dropna(subset=["startpos", "endpos", "nmajor", "nminor"])
    autosomes = [str(i) for i in range(1, 23)]
    by_patient = {p: t for p, t in ascat.groupby("patient")}
    rows, arm_rows, locus_rows = [], [], []
    for row in patients.itertuples():
        seg = by_patient.get(row.patient)
        if seg is None:
            rows.append({"patient": row.patient, "CN_evaluable": False, "CN_note": "no ASCAT segments"})
            continue
        auto = seg[seg["chr"].isin(autosomes)].sort_values(["chr", "startpos"])
        length = (auto["endpos"] - auto["startpos"] + 1).to_numpy(float)
        covered = length.sum()
        major, minor = auto["nmajor"].to_numpy(float), auto["nminor"].to_numpy(float)
        total = major + minor
        coverage = covered / AUTOSOMAL_REFERENCE_BP
        if covered <= 0 or coverage < WGD_MINIMUM_AUTOSOMAL_COVERAGE:
            rows.append({"patient": row.patient, "CN_evaluable": False,
                         "CN_note": f"ASCAT covers {coverage:.1%} of the autosomes (< {WGD_MINIMUM_AUTOSOMAL_COVERAGE:.0%})"})
            continue
        # Ploidy: the profile value, as in Figure 2. The
        # length-weighted mean total copy number of the segments is kept for comparison only.
        ploidy_segments = float(np.average(total, weights=length))
        ploidy = float(row.ploidy_profile)
        ploidy_source = "profile"
        if not np.isfinite(ploidy) or ploidy <= 0:
            ploidy, ploidy_source = ploidy_segments, "ASCAT segments (no Ploidy in the profile)"
        # WGD: profile ploidy and the pLOH of the segments (see classify_wgd)
        p_loh = float(length[minor == 0].sum() / covered)
        wgd = classify_wgd(ploidy, p_loh)
        neutral = 2 * 2 ** wgd
        record = {
            "patient": row.patient, "CN_evaluable": True, "CN_note": "",
            "ASCAT_autosome_coverage": coverage, "ploidy": ploidy, "ploidy_source": ploidy_source,
            "ploidy_from_segments": ploidy_segments, "WGD": wgd, "neutral_total_CN": neutral,
            "FGA": float(length[total != neutral].sum() / covered),
            "FGA_gain": float(length[total > neutral].sum() / covered),
            "FGA_loss": float(length[total < neutral].sum() / covered),
            "genome_aberration_existing_definition": float(
                length[~((major == neutral / 2) & (minor == neutral / 2))].sum() / covered),
            "LOH_burden": p_loh,
            "LOH_copy_neutral": float(length[(minor == 0) & (total == neutral)].sum() / covered),
            "LOH_deletion_associated": float(length[(minor == 0) & (total < neutral) & (total > 0)].sum() / covered),
            "LOH_with_gain": float(length[(minor == 0) & (total > neutral)].sum() / covered),
            "homozygous_deletion": float(length[total == 0].sum() / covered),
        }
        by_chrom = {c: t for c, t in auto.groupby("chr")}
        n_arm_events = n_arms = 0
        for label, chrom, arm_start, arm_end in ARMS:
            s = by_chrom.get(str(chrom))
            if s is None:
                arm_rows.append({"patient": row.patient, "arm": label, "evaluable": False})
                continue
            overlap = np.clip(np.minimum(s["endpos"], arm_end) - np.maximum(s["startpos"], arm_start) + 1,
                              0, None).to_numpy(float)
            arm_cov = overlap.sum()
            evaluable = arm_cov >= ARM_MINIMUM_COVERAGE * (arm_end - arm_start + 1)
            s_total = (s["nmajor"] + s["nminor"]).to_numpy(float)
            share = (lambda mask: float(overlap[mask].sum() / arm_cov) if arm_cov > 0 else np.nan)
            gain, loss = share(s_total > neutral), share(s_total < neutral)
            loh = share(s["nminor"].to_numpy(float) == 0)
            call = {"patient": row.patient, "arm": label, "evaluable": bool(evaluable),
                    "gain_share": gain, "loss_share": loss, "LOH_share": loh,
                    "gain": bool(evaluable and gain >= ARM_EVENT_FRACTION),
                    "loss": bool(evaluable and loss >= ARM_EVENT_FRACTION),
                    "LOH": bool(evaluable and loh >= ARM_EVENT_FRACTION)}
            arm_rows.append(call)
            if evaluable:
                n_arms += 1
                n_arm_events += int(call["gain"] or call["loss"])
        record["arms_evaluable"] = n_arms
        record["aneuploidy_score"] = n_arm_events
        for name, chrom, start, end, direction in LOCI:
            middle = (start + end) / 2
            arm = next(((a0, a1) for _, c, a0, a1 in ARMS if c == int(chrom) and a0 <= middle <= a1),
                       (0, CHR_LEN[int(chrom)]))
            cls, extent, depth, run_bp, arm_share, minor_cn = locus_event(by_chrom.get(chrom), start, end,
                                                                          direction, neutral, ploidy, arm)
            info = LOCUS_INFO.get(name)
            at_gene = (locus_event(by_chrom.get(chrom), info["gene_start"], info["gene_end"], direction,
                                   neutral, ploidy, arm)[0] if info else "")
            locus_rows.append({"patient": row.patient, "locus": name, "interval": f"chr{chrom}:{start}-{end}",
                               "direction": direction, "event": cls,
                               "extent_of_event": extent, "total_CN_at_locus": depth, "event_run_bp": run_bp,
                               "arm_share_in_state": arm_share, "minor_CN_at_locus": minor_cn,
                               "allelic_state": allelic_state(depth, minor_cn, neutral),
                               "event_at_gene_span": at_gene})
        rows.append(record)
    return pd.DataFrame(rows), pd.DataFrame(arm_rows), pd.DataFrame(locus_rows), by_patient


def patient_id_series(names):
    return [base_id(n) for n in names]


def fit_signatures(counts, signatures):
    """Non-negative least squares, scaled to the tumour's
    total and rounded to whole mutations (largest remainders)."""
    from scipy.optimize import nnls
    design = (signatures / signatures.sum()).to_numpy(float)
    rows = []
    for tumour in counts.columns:
        observed = counts[tumour].to_numpy(float)
        total = int(round(observed.sum()))
        weights = nnls(design, observed)[0]
        if total == 0 or weights.sum() <= 0:
            rows.append(np.zeros(design.shape[1]))
            continue
        exact = weights * total / weights.sum()
        whole = np.floor(exact)
        left = int(total - whole.sum())
        if left:
            whole[np.argsort(-(exact - whole), kind="stable")[:left]] += 1
        rows.append(whole)
    return pd.DataFrame(rows, index=counts.columns, columns=signatures.columns)


def load_cluster_signatures(cls, files, patients, notes):
    """Mutations of each tumour attributed to the signatures of the solution used.

    Tumours of the extraction: the activities of the solution. Tumours below the extraction
    cut-off: the same signatures fitted to their counts (fit_signatures).
    """
    setting = CLUSTER_SOLUTIONS[cls]
    matrix = pd.read_csv(files[f"{cls}_matrix"], sep="\t", index_col=0)
    matrix.columns = patient_id_series(matrix.columns)
    activities = pd.read_csv(files[f"{cls}_activities"], sep="\t", index_col=0)
    activities.index = patient_id_series(activities.index)
    signatures = pd.read_csv(files[f"{cls}_signatures"], sep="\t", index_col=0)[activities.columns]
    context = signatures.index.to_series()
    tcw = ((context.str[0] == "T") & context.str[6].isin(["A", "T"]) & context.str[2:5].isin(["C>T", "C>G"]))
    share = signatures[tcw.to_numpy()].sum()
    found = sorted(share.index[share >= APOBEC_MIN_TCW_SHARE])
    notes.append(f"{cls}: share of each signature at T[C>T/G]W: "
                 + ", ".join(f"{n} {v:.2f}" for n, v in share.items()))
    if found != sorted(setting["labels"]):
        notes.append(f"WARNING: {cls}: APOBEC labels are set for {sorted(setting['labels'])} but the signatures "
                     f"concentrated at T[C>T/G]W are {found}")
    matrix = matrix.reindex(signatures.index)
    below = [t for t in matrix.columns if t not in activities.index]
    refit = fit_signatures(matrix[below], signatures)
    check = fit_signatures(matrix[[t for t in activities.index if t in matrix.columns]], signatures)
    moved = ((check - activities.reindex(check.index)).abs().sum(axis=1) / 2
             / activities.reindex(check.index).sum(axis=1)).median()
    notes.append(f"{cls}: {len(activities)} tumours in the extraction (>= {setting['cutoff']} mutations), "
                 f"{len(below)} below the cut-off fitted to the same signatures; the same fit on the extracted "
                 f"tumours assigns {moved:.1%} of the mutations of the median tumour differently")
    if moved > REFIT_MAX_MEDIAN_DIFFERENCE:
        notes.append(f"WARNING: {cls}: the fit does not reproduce the activities of the solution "
                     f"({moved:.1%} > {REFIT_MAX_MEDIAN_DIFFERENCE:.0%})")
    attributed = pd.concat([activities.astype(float), refit])
    out = pd.DataFrame(index=patients)
    out[f"{cls}_SBS_matrix"] = matrix.sum().reindex(patients).fillna(0.0)
    out[f"{cls}_attribution"] = np.where(pd.Index(patients).isin(activities.index), "solution",
                                         np.where(pd.Index(patients).isin(refit.index), "fitted (below cut-off)",
                                                  "no mutations"))
    per_signature = attributed.reindex(patients).fillna(0.0)
    labels = sorted(set(setting["labels"].values()))
    for label in labels:
        members = [s for s, l in setting["labels"].items() if l == label]
        out[f"{cls}_{label}"] = per_signature[members].sum(axis=1)
    out[f"{cls}_other"] = per_signature[[s for s in per_signature.columns if s not in setting["labels"]]].sum(axis=1)
    return out, labels + ["other"]


def merge_intervals(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def cn_weight_in(intervals_by_chrom, segments):
    """Sum of (bases x total copy number) of the ASCAT segments, inside the intervals and overall."""
    inside = overall = 0.0
    for chrom, s in segments.groupby("chr"):
        start, end = s["startpos"].to_numpy(float), s["endpos"].to_numpy(float)
        total = (s["nmajor"] + s["nminor"]).to_numpy(float)
        overall += float(((end - start + 1) * total).sum())
        for a, b in intervals_by_chrom.get(chrom, []):
            overlap = np.clip(np.minimum(end, b) - np.maximum(start, a) + 1, 0, None)
            inside += float((overlap * total).sum())
    return inside, overall


def parse_locations(text):
    return [(chrom_name(c), int(a), int(b)) for c, a, b in re.findall(r"(chr[\w]+|[\dXY]+):(\d+)-(\d+)", str(text))]


def analyse_cluster_context(clustered, sv, features, segments_by_patient):
    """Clusters near SV breakpoints and inside ecDNA intervals, with the share expected from the
    tumour's own copy-number-weighted genome (ASCAT segments, chr1-22 and X)."""
    events = (clustered.groupby(["patient", "class", "cluster"])
              .agg(chrom=("chrom", "first"), start=("pos", "min"), end=("pos", "max"), n=("pos", "size"))
              .reset_index())
    events["mid"] = (events["start"] + events["end"]) / 2
    breakpoints = {}
    for record in sv.itertuples():
        breakpoints.setdefault(record.patient, {}).setdefault(record.chrom, []).append(record.pos)
        if record.svtype != "INS":
            breakpoints.setdefault(record.patient, {}).setdefault(record.chrom2, []).append(record.pos2)
    ecdna = {}
    for record in features.itertuples():
        if amplicon_class(record.classification) == "ecDNA":
            for chrom, a, b in parse_locations(record.location):
                ecdna.setdefault(record.patient, {}).setdefault(chrom, []).append((a, b))
    events["nearest_breakpoint_bp"] = np.nan
    events["in_ecDNA"] = False
    rows = []
    for patient, sub in events.groupby("patient"):
        seg = segments_by_patient.get(patient)
        bp = {c: np.sort(np.asarray(v, float)) for c, v in breakpoints.get(patient, {}).items()}
        distance = np.full(len(sub), np.inf)
        for j, event in enumerate(sub.itertuples()):
            positions = bp.get(event.chrom)
            if positions is not None and len(positions):
                k = np.searchsorted(positions, event.mid)
                near = positions[max(0, k - 1):k + 1]
                distance[j] = float(np.min(np.abs(near - event.mid)))
        events.loc[sub.index, "nearest_breakpoint_bp"] = distance
        inside = np.array([any(a <= e.mid <= b for a, b in ecdna.get(patient, {}).get(e.chrom, []))
                           for e in sub.itertuples()], dtype=bool)
        events.loc[sub.index, "in_ecDNA"] = inside
        expected_sv = expected_ecdna = np.nan
        if seg is not None:
            seg = seg[seg["chr"].isin([str(i) for i in range(1, 23)] + ["X"])]
            windows = {c: merge_intervals([(p - SV_NEAR_BP, p + SV_NEAR_BP) for p in v]) for c, v in bp.items()}
            inside_w, overall = cn_weight_in(windows, seg)
            expected_sv = inside_w / overall if overall > 0 else np.nan
            if patient in ecdna:
                inside_e, overall = cn_weight_in({c: merge_intervals(v) for c, v in ecdna[patient].items()}, seg)
                expected_ecdna = inside_e / overall if overall > 0 else np.nan
        for cls, part in sub.groupby("class"):
            index = part.index
            rows.append({"patient": patient, "class": cls, "events": len(part),
                         "events_near_SV": int((events.loc[index, "nearest_breakpoint_bp"] <= SV_NEAR_BP).sum()),
                         "expected_share_near_SV": expected_sv,
                         "has_ecDNA": patient in ecdna,
                         "events_in_ecDNA": int(events.loc[index, "in_ecDNA"].sum()),
                         "expected_share_in_ecDNA": expected_ecdna})
    return events, pd.DataFrame(rows)


def amplicon_class(text):
    key = re.sub(r"[^a-z]", "", str(text).lower())
    if key == "ecdna":
        return "ecDNA"
    if key == "bfb":
        return "BFB"
    if key.startswith("complex"):
        return "Complex non-cyclic"
    if key.startswith("linear"):
        return "Linear"
    if key.startswith("unknown") or key.startswith("unresolved"):
        return "Unresolved"
    return None


def ols(y, columns):
    """Ordinary least squares with an intercept; returns coefficient, SE and P per column."""
    from scipy import stats
    names = list(columns)
    x = np.column_stack([np.ones(len(y))] + [np.asarray(columns[n], float) for n in names])
    keep = np.isfinite(y) & np.isfinite(x).all(axis=1)
    x, yy = x[keep], np.asarray(y, float)[keep]
    beta, *_ = np.linalg.lstsq(x, yy, rcond=None)
    dof = len(yy) - x.shape[1]
    if dof <= 0:
        return {}
    residual = yy - x @ beta
    cov = (residual @ residual / dof) * np.linalg.pinv(x.T @ x)
    se = np.sqrt(np.diag(cov))
    return {n: (float(beta[i + 1]), float(se[i + 1]),
                float(2 * stats.t.sf(abs(beta[i + 1] / se[i + 1]), dof)) if se[i + 1] > 0 else np.nan, int(len(yy)))
            for i, n in enumerate(names)}


# =============================================================================================
# STEP 2: drawing helpers
# =============================================================================================
def text_colour(fill):
    r, g, b = (int(fill[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return "black" if 0.299 * r + 0.587 * g + 0.114 * b > 0.6 else "white"


def points_to_axes(ax, points):
    return points / (ax.get_position().height * ax.figure.get_figheight() * 72)


def table_row(ax, xs, texts, row, fills=None, label=None, width=0.8, fontsize=4.5, colour="#222222", shift=0.0):
    """One row of the small table under an axis. Plain numbers by default; with `fills` the cells are
    filled (group colours: only used where the marks above are not drawn in the group colours)."""
    from matplotlib.patches import Rectangle
    from matplotlib.transforms import blended_transform_factory
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    top = -points_to_axes(ax, 3.0 + row * 6.3 + shift)       # shift: room of the strips of group_axis
    height = points_to_axes(ax, 5.6)
    xs, texts = list(xs), [str(t) for t in texts]
    label_fontsize = fontsize
    x0, x1 = ax.get_xlim()
    cell_points = width / abs(x1 - x0) * ax.get_position().width * ax.figure.get_figwidth() * 72
    longest = max((len(t) for t in texts), default=0)
    if longest:
        fontsize = min(fontsize, max(3.0, cell_points / (0.58 * longest)))
    for i, (x, text) in enumerate(zip(xs, texts)):
        fill = fills[i] if fills else None
        if fill:
            ax.add_patch(Rectangle((x - width / 2, top - height), width, height, transform=transform,
                                   facecolor=fill, edgecolor="none", clip_on=False))
        ax.text(x, top - height / 2, str(text), transform=transform, ha="center", va="center",
                fontsize=fontsize, color=text_colour(fill) if fill else colour, clip_on=False)
    if label:
        ax.text(-0.02, top - height / 2, label, transform=ax.transAxes, ha="right", va="center",
                fontsize=label_fontsize, color="#222222", clip_on=False)


AXIS_LABEL_FONT = 4.6                     # short group names on the axes (points)
AXIS_LABEL_PT = 16.0                      # room of the longest of them, written upwards (points)


def group_ticks(ax, xs, groups, width=0.8, row=0, labels=True):
    """The x axis of a plot by group: under every bar, box or point a thin strip in the group colour
    and the short name of the group (GROUP_AXIS_LABEL), written upwards."""
    from matplotlib.patches import Rectangle
    from matplotlib.transforms import blended_transform_factory
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    top = -points_to_axes(ax, 1.6 + row * 6.3)
    height = points_to_axes(ax, 2.2)
    for x, group in zip(xs, groups):
        ax.add_patch(Rectangle((x - width / 2, top - height), width, height, transform=transform,
                               facecolor=GROUP_COLOURS[group], edgecolor="none", clip_on=False))
        if labels:
            ax.text(x, top - height - points_to_axes(ax, 1.0), GROUP_AXIS_LABEL[group], transform=transform,
                    rotation=90, ha="center", va="top", fontsize=AXIS_LABEL_FONT, color="#222222", clip_on=False)


STRIP_PT = 2.8 + 1.0 + AXIS_LABEL_PT      # room the strips and names of group_axis take under an axis (points)


def group_axis(ax, xs, width=0.58):
    """The x axis of a plot by group: strip and short name under every box, bar or point (positions in
    the order of GROUPS, repeated for every cluster). Rows of numbers and cluster names under it
    are moved down by STRIP_PT."""
    xs = list(xs)
    group_ticks(ax, xs, [GROUPS[i % len(GROUPS)] for i in range(len(xs))], width=width)


def draw_gistic_track(ax, scores):
    """q of the pooled GISTIC2 run on the axis of the arm heat map: amplification up, deletion down,
    height = square root of -log10(q) (column `height`), full colour where q < GISTIC_Q.
    Returns the highest amplification and the highest deletion height."""
    colours = {"amp": ("#C0392B", "#EDC9C4"), "del": ("#2E6DB4", "#C6D8EC")}
    tops = {}
    for kind, sign in (("amp", 1.0), ("del", -1.0)):
        part = scores[scores["direction"] == kind].sort_values(["chr", "start"])
        x0, x1 = arm_axis_x(part["chr"], part["start"]), arm_axis_x(part["chr"], part["end"])
        g = part["height"].to_numpy(float) * sign
        significant = (part["q"] < GISTIC_Q).to_numpy()
        xs, ys, full = [], [], []
        previous = None
        for a, b, y, s in zip(x0, x1, g, significant):
            if b <= a:                               # on a short arm that is not drawn
                continue
            if previous is not None and a - previous > 0.02:     # stretch without a score: back to zero
                xs += [previous, a]
                ys += [0.0, 0.0]
                full += [False, False]
            xs += [a, b]
            ys += [y, y]
            full += [s, s]
            previous = b
        xs, ys, full = np.array(xs), np.array(ys), np.array(full, bool)
        ax.fill_between(xs, 0, ys, where=~full, color=colours[kind][1], linewidth=0)
        ax.fill_between(xs, 0, ys, where=full, facecolor=colours[kind][0], edgecolor=colours[kind][0],
                        linewidth=0.3)                     # the edge keeps peaks narrower than a pixel visible
        tops[kind] = float(np.abs(ys).max()) if len(ys) else 1.0
    return tops["amp"], tops["del"]


def style_axis(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="both", length=2.0, width=0.45, pad=1.5)
    ax.set_xticks([])


def count_scale(values):
    return np.log10(np.asarray(values, float) + 1)


def set_count_axis(ax, top_value):
    ticks = [t for t in (0, 1, 10, 100, 1000, 10000, 100000) if t <= max(top_value, 10) * 1.01]
    ax.set_yticks(count_scale(ticks))
    ax.set_yticklabels([f"{t:,}" for t in ticks])
    ax.set_ylim(-0.05, count_scale(max(top_value, 10)) * 1.12)


BRACKET_STEP_PT = 5.0                     # one bracket and its stars (points)


def draw_brackets(ax, x_of, marks, base_points=1.5):
    """Says which pair a star belongs to: a bracket between the two groups compared, drawn above the axis
    (a full line with a short tick down at each end), with the stars centred just above the line.
    Only significant comparisons are drawn. Short spans are the lowest; brackets that do not overlap
    share a level. Call after the x limits are set.
    x_of: group -> x position. marks: (group, group) -> stars, or group -> stars (against the reference
    group). Returns the height used above the axis (points)."""
    from matplotlib.transforms import blended_transform_factory
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    pairs = []
    for key, mark in marks.items():
        if not mark:
            continue
        g1, g2 = key if isinstance(key, tuple) else (REFERENCE_GROUP, key)
        left, right = sorted((x_of[g1], x_of[g2]))
        pairs.append((right - left, left, right, mark))
    pairs.sort()
    positions = sorted(set(x_of.values()))
    inset = 0.10 * min([b - a for a, b in zip(positions, positions[1:])] or [1.0])   # neighbours do not touch
    tick = points_to_axes(ax, 1.5)
    font = 5.6
    levels = []                                                 # per level: the spans already drawn
    for _, left, right, mark in pairs:
        left, right = left + inset, right - inset
        level = next((i for i, spans in enumerate(levels) if all(right < a or left > b for a, b in spans)),
                     len(levels))
        if level == len(levels):
            levels.append([])
        levels[level].append((left, right))
        y = 1.0 + points_to_axes(ax, base_points + 1.5 + level * BRACKET_STEP_PT)
        ax.plot([left, left, right, right], [y - tick, y, y, y - tick], transform=transform, color="black",
                linewidth=0.45, clip_on=False, solid_capstyle="butt", solid_joinstyle="miter")
        # the asterisk sits high above its baseline, so the baseline goes a little under the line
        ax.text((left + right) / 2, y - points_to_axes(ax, 0.30 * font), mark, transform=transform,
                ha="center", va="baseline", fontsize=font, clip_on=False)
    return base_points + 1.5 + len(levels) * BRACKET_STEP_PT if levels else 0.0


def draw_boxes(ax, panel, measures, ylabel, count=False, percent=False, ylim=None, test=True, reference=None,
               show_n=False):
    """Filled boxes by group. measures: list of (name, {group: values}) or
    (name, {group: values}, short label under the axis); several measures are drawn side by side.
    The name is what the summary and tests tables call the measure. The group sizes are in the key of
    the figure; show_n adds a row of numbers under the axis (for measures with another denominator).
    Returns the height used by the brackets above the axis (points)."""
    rng = np.random.default_rng(1)
    xs, ns, top_value, all_marks = [], [], 0.0, []
    for m, measure in enumerate(measures):
        name, values = measure[0], measure[1]
        marks = group_tests(panel, name, values, "continuous", count=count, percent=percent) if test else {}
        x_of = {}
        for g, group in enumerate(GROUPS):
            x = m * (len(GROUPS) + 0.9) + g
            x_of[group] = x
            raw = np.asarray(values[group], float)
            raw = raw[np.isfinite(raw)]
            xs.append(x)
            ns.append(len(raw))
            shown = raw * 100 if percent else raw
            SUMMARY.append({"panel": panel, "measure": name, "group": group, "n": len(raw),
                            "median": float(np.median(shown)) if len(raw) else np.nan,
                            "q1": float(np.percentile(shown, 25)) if len(raw) else np.nan,
                            "q3": float(np.percentile(shown, 75)) if len(raw) else np.nan})
            if len(raw) == 0:
                continue
            top_value = max(top_value, float(shown.max()))
            y = count_scale(shown) if count else shown
            ax.scatter(x + rng.uniform(-0.20, 0.20, len(y)), y, s=0.9, color=GROUP_COLOURS[group],
                       alpha=0.32, linewidths=0, zorder=2, rasterized=True)
            box = ax.boxplot([y], positions=[x], widths=0.58, patch_artist=True, showfliers=False, zorder=3,
                             medianprops={"color": "black", "linewidth": 0.75},
                             whiskerprops={"linewidth": 0.45, "color": "#333333"},
                             capprops={"linewidth": 0.0}, boxprops={"linewidth": 0.0})
            box["boxes"][0].set_facecolor(GROUP_COLOURS[group])
            box["boxes"][0].set_alpha(0.85)
        all_marks.append((x_of, marks))
    style_axis(ax)
    ax.set_xlim(min(xs) - 0.65, max(xs) + 0.65)
    ax.set_ylabel(ylabel, labelpad=1.5)
    if count:
        set_count_axis(ax, top_value)
    elif ylim:
        ax.set_ylim(*ylim)
    else:
        ax.set_ylim(0, top_value * 1.12 if top_value > 0 else 1)
    if reference is not None:
        ax.axhline(reference, color="#888888", linewidth=0.4, linestyle=(0, (3, 2)), zorder=1)
    used = max([draw_brackets(ax, x_of, marks) for x_of, marks in all_marks] + [0.0])
    group_axis(ax, xs)
    if show_n:
        table_row(ax, xs, ns, 0, label="n", shift=STRIP_PT)
    if len(measures) > 1:
        for m, measure in enumerate(measures):
            ax.text(m * (len(GROUPS) + 0.9) + (len(GROUPS) - 1) / 2, -points_to_axes(ax, (9.5 if show_n else 3.0) + STRIP_PT),
                    measure[-1] if len(measure) > 2 else measure[0], ha="center", va="top",
                    transform=ax.get_xaxis_transform(), fontsize=5.0)
    return used


def draw_point(ax, x, share, low, high, colour):
    """One prevalence: point with its exact 95% confidence interval."""
    ax.plot([x, x], [low, high], color=colour, linewidth=0.9, zorder=2, solid_capstyle="butt")
    ax.scatter([x], [share], s=11, color=colour, linewidths=0, zorder=3, clip_on=False)


def draw_prevalence(ax, panel, measure, counts, ylabel, extra_rows=None, ymax=None, test=True,
                    events_label="events", group_n=None, flags=None):
    """Prevalence by group: point and exact 95% CI. counts: group -> (events, evaluable).
    The row of denominators is drawn only if they are not the group sizes of the key (group_n)."""
    marks = group_tests(panel, measure, counts, "binary", flags=flags) if test else {}
    xs = list(range(len(GROUPS)))
    top = 0.0
    for x, group in zip(xs, GROUPS):
        k, n = counts[group]
        share = k / n * 100 if n else np.nan
        low, high = (v * 100 for v in exact_ci(k, n))
        SUMMARY.append({"panel": panel, "measure": measure, "group": group, "n": n, "events": k,
                        "percent": share, "ci95_low": low, "ci95_high": high})
        if not n:
            continue
        draw_point(ax, x, share, low, high, GROUP_COLOURS[group])
        top = max(top, high)
    style_axis(ax)
    ax.set_xlim(-0.65, len(GROUPS) - 0.35)
    ax.set_ylim(0, ymax or min(100, max(10, top * 1.18)))
    ax.set_ylabel(ylabel, labelpad=1.5)
    used = draw_brackets(ax, dict(zip(GROUPS, xs)), marks)
    rows = []
    if group_n is None or any(counts[g][1] != group_n[g] for g in GROUPS):
        rows.append(("n", [counts[g][1] for g in GROUPS]))
    if events_label:
        rows.append((events_label, [counts[g][0] for g in GROUPS]))
    rows.extend(extra_rows or [])
    group_axis(ax, xs)
    for i, (label, values) in enumerate(rows):
        table_row(ax, xs, values, i, label=label, shift=STRIP_PT)
    return used


ADJUSTED_NOTE = "Adjusted for cohort, age, sex, tumour purity, smoking, alcohol, primary site and stage"
ADJUSTED_NOTE_G = ("Adjusted for age, sex, tumour purity, smoking, alcohol, primary site and stage; "
                   "all cohorts: also for cohort")
NOTE_LINE_PT = 6.4                        # the title moves up by this much when a note is written under it


def panel_label(ax, letter, title, dx=-24, dy=7, note=None):
    """Panel letter and title; `note` (what the tests of the panel are adjusted for) is a small line
    under the title, at the place the title has without a note."""
    if note:
        ax.annotate(note, xy=(0, 1), xycoords="axes fraction", xytext=(dx + 9, dy + 0.8), textcoords="offset points",
                    fontsize=4.7, color="#333333", ha="left", va="bottom", annotation_clip=False)
        dy += NOTE_LINE_PT
    if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1":
        letter = ""
    ax.annotate(letter, xy=(0, 1), xycoords="axes fraction", xytext=(dx, dy), textcoords="offset points",
                fontsize=8.5, fontweight="bold", ha="left", va="bottom", annotation_clip=False)
    ax.annotate(title, xy=(0, 1), xycoords="axes fraction", xytext=(dx + 9, dy + 0.8), textcoords="offset points",
                fontsize=6.2, ha="left", va="bottom", annotation_clip=False)


def by_group(table, column, scale=1.0):
    """group -> values of the column (a Series: its index, the patient, is what the models need)."""
    return {g: table.loc[table["group"] == g, column].astype(float) * scale for g in GROUPS}


def empty_note(ax, text):
    ax.text(0.5, 0.5, text, transform=ax.transAxes, ha="center", va="center", fontsize=5.0, color="#666666")
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ax.spines.values():
        side.set_linewidth(0.4)
        side.set_color("#BBBBBB")


# =============================================================================================
# STEP 2: figure
# =============================================================================================
def step_figure(args, final=True) -> int:
    """final=False: first pass, only to get the P values of all measures (for the q of the stars)."""
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    from matplotlib.ticker import FuncFormatter, NullFormatter

    inputs = Path(args.inputs_dir)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    files = {key: inputs / name for key, name in INPUT_FILES.items()}
    files["covariates"] = COVARIATES_FILE
    STATS.clear()
    STATS_A.clear()
    SUMMARY.clear()
    use_groups("TERT")
    NG = len(TERT_GROUPS)                 # bars, boxes or points per cluster
    STEP, MID = NG + 0.9, (NG - 1) / 2    # distance between clusters; centre of a cluster
    print("INPUT (read by figure):")
    absent, later = [], []
    for key, path in files.items():
        print(f"  {key:<22} {path}")
        if not path.exists():
            (later if key in INPUTS_FROM_A_LATER_RUN else absent).append(str(path))
    if absent:
        sys.exit("ERROR: input file(s) not found (Figure 3 tables: `python ../make_figure3.py collect`; "
                 "covariates: `python make_covariates.py`):\n  " + "\n  ".join(absent))
    has_shatterseek = not later
    if later:
        print("\nWARNING: the ShatterSeek result is not in the inputs folder:\n  " + "\n  ".join(later)
              + "\n  They are written by the ShatterSeek step of Figure 3 (../ShatterSeek).")
        if not args.allow_missing:
            sys.exit("STOPPED: panel d needs the ShatterSeek result; to draw it without chromothripsis use --allow-missing.")
    missing = pd.read_csv(files["missing"], sep="\t", dtype=str)
    if len(missing):
        print(f"\nWARNING: {len(missing)} expected file(s) were not found or not readable in collect "
              f"(see {files['missing']}):")
        for source, n in missing["source"].value_counts().items():
            print(f"  {source}: {n}")
        if not args.allow_missing:
            sys.exit("STOPPED: the Figure 3 inputs are not complete; draw anyway with --allow-missing.")
    notes = []          # written to out/Figure3_TERT_notes.txt
    if later:
        notes.append("WARNING: panel d drawn WITHOUT chromothripsis: the ShatterSeek result was not found ("
                     + ", ".join(Path(p).name for p in later) + ").")
    if len(missing):
        notes.append(f"WARNING: drawn although {len(missing)} expected file(s) were missing: "
                     + ", ".join(f"{s} {n}" for s, n in missing["source"].value_counts().items()))

    fonts_dir = HERE.parent / "fonts"
    if fonts_dir.is_dir():
        for path in sorted(fonts_dir.iterdir()):
            if path.suffix.lower() in (".ttf", ".otf"):
                font_manager.fontManager.addfont(str(path))
    mpl.rcParams.update({**FIGURE_FONT_RC, "font.size": FONT_SIZE, "axes.linewidth": 0.55,
                         "axes.labelsize": FONT_SIZE, "xtick.labelsize": 5.0, "ytick.labelsize": 5.0,
                         "xtick.major.width": 0.45, "ytick.major.width": 0.45, "hatch.linewidth": 0.4})
    font_used = Path(font_manager.findfont(font_manager.FontProperties(family=["sans-serif"]))).name
    print(f"\nFont used: {font_used}")
    if "arial" not in font_used.lower():
        print("WARNING: Arial was not found; put the four Arial .ttf files in ../fonts/.")
        notes.append(f"WARNING: figure drawn in {font_used}, not Arial.")

    # ---------------------------------------------------------------- data
    all_patients = read_patients({c: files["profile_" + c] for c in COHORTS}).set_index("patient", drop=False)
    cohort_group_of = all_patients["group"].to_dict()
    # TERT status: mutant or wild type at C228T / C250T with enough power (the callable tumours of panel a)
    tert = pd.read_csv(files["tert_tumour"], sep="\t", dtype=str)
    tert["patient"] = tert["tumour"].map(base_id)
    tert = tert[tert["patient"].isin(all_patients.index)].copy()
    if tert["patient"].duplicated().any():
        sys.exit("ERROR: a tumour occurs twice in " + str(files["tert_tumour"]))
    no_call = sorted(set(all_patients.index) - set(tert["patient"]))
    if no_call:
        notes.append("WARNING: no row in TERT_calls_per_tumour.tsv (left out): " + ", ".join(no_call))
    tert_status = tert.set_index("patient")["C228T_or_C250T_status"]
    tert_power = tert.set_index("patient")["C228T_or_C250T_power_ok"] == "True"
    tert_group = tert_status[tert_status.isin(list(TERT_STATUS_GROUP)) & tert_power].map(TERT_STATUS_GROUP)
    left_out = all_patients[~all_patients.index.isin(tert_group.index)]
    notes.append(f"TERT groups: {int((tert_group == TESTED_GROUP).sum())} mutant and "
                 f"{int((tert_group == REFERENCE_GROUP).sum())} wild type of {len(all_patients)} tumours; "
                 f"{len(left_out)} left out of panels b-g (not callable): "
                 + ", ".join(f"{p} ({tert_status.get(p, 'no call')}"
                             f"{'' if tert_power.get(p, False) else ', low power'})" for p in left_out.index))
    patients = all_patients[all_patients.index.isin(tert_group.index)].copy()
    patients["cohort_group"] = patients["group"]
    patients["group"] = tert_group.reindex(patients.index)
    notes.append("TERT groups by cohort (mutant / wild type): " + "; ".join(
        f"{g} {int(((patients['cohort_group'] == g) & (patients['group'] == TESTED_GROUP)).sum())} / "
        f"{int(((patients['cohort_group'] == g) & (patients['group'] == REFERENCE_GROUP)).sum())}"
        for g in COHORT_GROUPS))
    group_of = patients["group"].to_dict()
    # covariates of the Figure 2 models
    covariates = pd.read_csv(files["covariates"], sep="\t", dtype={"patient": str}).set_index("patient")
    without = sorted(set(patients.index) - set(covariates.index))
    if without:
        sys.exit(f"ERROR: tumours without a row in {files['covariates']}: " + ", ".join(without))
    other_cohort = [p for p in patients.index if covariates.loc[p, "cohort"] != patients.loc[p, "cohort"]]
    if other_cohort:
        sys.exit(f"ERROR: another cohort in {files['covariates']} for: " + ", ".join(other_cohort))
    patients["TMB"] = pd.to_numeric(covariates["TMB"], errors="coerce").reindex(patients.index)
    MODEL["table"] = patients[["cohort", "group"]].join(covariates[COVARIATE_COLUMNS])
    incomplete = MODEL["table"][MODEL["table"][COVARIATE_COLUMNS].isna().any(axis=1)]
    notes.append(f"Models: {len(incomplete)} tumour(s) without a covariate are left out of every adjusted model"
                 + (": " + ", ".join(f"{p} ({', '.join(c for c in COVARIATE_COLUMNS if pd.isna(r[c]))})"
                                     for p, r in incomplete.iterrows()) if len(incomplete) else "."))
    sources = pd.read_csv(files["sources"], sep="\t", dtype=str).fillna("")

    def found(source):
        sub = sources[(sources["source"] == source) & (sources["status"] == "found")]
        return set(sub["patient"])

    # copy number
    # pooled GISTIC2 run: peaks (the common region set of the loci), calls and scores
    gistic_peaks, gistic_calls = read_gistic_lesions(files["gistic_lesions"])
    gistic_scores = pd.read_csv(files["gistic_scores"], sep="\t")
    gistic_scores.columns = ["direction", "chr", "start", "end", "minus_log10_q", "G", "amplitude", "frequency"]
    gistic_scores["direction"] = gistic_scores["direction"].str.lower().str[:3]
    gistic_scores["q"] = 10.0 ** -gistic_scores["minus_log10_q"]
    gistic_scores["height"] = np.sqrt(gistic_scores["minus_log10_q"].clip(lower=0))     # of the track of panel b
    gistic_map = pd.read_csv(files["gistic_samples"], sep="\t", dtype=str).set_index("gistic_sample")["patient"]
    gistic_patient = pd.Series(gistic_calls.columns, index=gistic_calls.columns).map(gistic_map)
    if gistic_patient.isna().any():
        notes.append("WARNING: pooled GISTIC samples that are not in its sample map: "
                     + ", ".join(gistic_patient[gistic_patient.isna()].index))
    not_in_gistic = sorted(set(all_patients.index) - set(gistic_patient.dropna()))
    not_in_figure = sorted(set(gistic_patient.dropna()) - set(all_patients.index))
    if not_in_gistic or not_in_figure:
        notes.append("WARNING: the pooled GISTIC run and this figure do not hold the same tumours"
                     + (f"; not in GISTIC: {', '.join(not_in_gistic)}" if not_in_gistic else "")
                     + (f"; in GISTIC only: {', '.join(not_in_figure)}" if not_in_figure else ""))
    notes.extend(resolve_loci(gistic_peaks))
    notes.append(f"Pooled GISTIC2 run: {gistic_calls.shape[1]} tumours, "
                 f"{int(((gistic_peaks['direction'] == 'amp') & (gistic_peaks['q'] < GISTIC_Q)).sum())} amplification and "
                 f"{int(((gistic_peaks['direction'] == 'del') & (gistic_peaks['q'] < GISTIC_Q)).sum())} deletion peaks "
                 f"with q < {GISTIC_Q:g}. Intervals of the loci of panel b (wide peaks): "
                 + "; ".join(f"{name} chr{chrom}:{start:,}-{end:,} ({LOCUS_INFO[name]['peak'] or 'no peak'}, "
                             f"q = {LOCUS_INFO[name]['q']:.1e}; {LOCUS_INFO[name]['how']})"
                             for name, chrom, start, end, _ in LOCI))

    ascat = pd.read_csv(files["ascat"], sep="\t", dtype={"chr": str, "patient": str})
    cn, arms, loci, segments_by_patient = analyse_copy_number(patients, ascat)
    # call of every tumour at every pooled peak from the ASCAT segments (peak_events.py)
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
    import peak_events
    peak_calls = peak_events.calls(gistic_peaks, cn.set_index("patient"), segments_by_patient, sys.modules[__name__])
    for name, info in LOCUS_INFO.items():                 # the loci of panel b must come out the same
        if info["peak"]:
            own = loci[loci["locus"] == name].set_index("patient")["event"]
            if (own != peak_calls[peak_calls["peak"] == info["peak"]].set_index("patient")["event"].reindex(own.index)).any():
                sys.exit(f"ERROR: {name}: the peak calls of peak_events.py differ from the locus calls")
    changed = []
    for name, *_ in LOCI:
        sub = loci[loci["locus"] == name]
        in_state = lambda column: ~sub[column].isin(["none", "not covered"])       # noqa: E731
        changed.append(f"{name} {int((sub['event'] != sub['event_at_gene_span']).sum())} "
                       f"(with an event: {int(in_state('event').sum())} in the peak interval, "
                       f"{int(in_state('event_at_gene_span').sum())} at the gene span)")
    notes.append("Loci: tumours whose class differs between the pooled GISTIC interval (used) and the gene span: "
                 + "; ".join(changed))
    # every pooled peak with the ASCAT calls by group (no tests: for the Extended Data table)
    locus_of_peak = {info["peak"]: name for name, info in LOCUS_INFO.items() if info["peak"]}
    gistic_group = gistic_patient.map(group_of)
    gistic_rows = []
    for peak in gistic_peaks.itertuples(index=False):
        record = peak._asdict()
        record["locus_of_panel_b"] = locus_of_peak.get(peak.peak, "")
        at_peak = peak_calls[(peak_calls["peak"] == peak.peak) & (peak_calls["event"] != "not covered")]
        peak_group = at_peak["patient"].map(group_of).to_numpy()
        for group in GROUPS:
            events = at_peak.loc[peak_group == group, "event"]
            tag = group.replace(" ", "_").replace("-", "_")
            record[f"n_{tag}"] = int(len(events))
            record[f"events_{tag}"] = int((events != "none").sum())
            # high level: amplification peaks only (more than 2 x ploidy + 1 copies)
            record[f"high_level_{tag}"] = int((events == "deep").sum()) if peak.direction == "amp" else np.nan
            record[f"percent_{tag}"] = float((events != "none").mean() * 100) if len(events) else np.nan
        gistic_rows.append(record)
    gistic_table = pd.DataFrame(gistic_rows)
    cn = cn.set_index("patient")
    per_tumour = patients.join(cn.drop(columns=[c for c in cn.columns if c in patients.columns], errors="ignore"))
    evaluable_cn = per_tumour[per_tumour["CN_evaluable"] == True]          # noqa: E712
    not_evaluable = per_tumour[per_tumour["CN_evaluable"] != True]         # noqa: E712
    if len(not_evaluable):
        notes.append("Copy number not evaluable: " + "; ".join(
            f"{p} ({n})" for p, n in zip(not_evaluable["patient"], not_evaluable["CN_note"])))
    notes.append("WGD: computed from the Ploidy column of the profile and the pLOH of the ASCAT segments "
                 "(two doublings if ploidy > -2.5 x pLOH + 5, else one if ploidy > -1.5 x pLOH + 3, else none); "
                 "no WGD column is read. Same calculation as compute_wgd in Figure2/oscc_driver_status.py.")
    figure2_cn = pd.read_csv(files["figure2_cn"], sep="\t", dtype={"patient": str}).set_index("patient")
    for column in ("ploidy_Figure2", "WGD_Figure2"):
        per_tumour[column] = pd.to_numeric(figure2_cn[column], errors="coerce").reindex(per_tumour.index)
    evaluable_cn = per_tumour[per_tumour["CN_evaluable"] == True]          # noqa: E712
    for column, label, differs in (
            ("WGD_Figure2", "WGD", lambda t: t["WGD"] != t["WGD_Figure2"]),
            ("ploidy_Figure2", "Ploidy", lambda t: (t["ploidy"] - t["ploidy_Figure2"]).abs() > 1e-6)):
        compared = evaluable_cn[evaluable_cn[column].notna()]
        different = compared[differs(compared)]
        own = "WGD" if label == "WGD" else "ploidy"
        notes.append(f"{label} check against the Figure 2 driver status tables: equal in "
                     f"{len(compared) - len(different)} of {len(compared)} tumours with a value there"
                     + ("." if different.empty else "; WARNING, different in: " + ", ".join(
                         f"{r.patient} (here {getattr(r, own):g}, Figure 2 {getattr(r, column):g})"
                         for r in different.itertuples()))
                     + (f" WARNING: {len(evaluable_cn) - len(compared)} tumours have no {label} in those tables."
                        if len(compared) < len(evaluable_cn) else ""))
    no_profile_ploidy = evaluable_cn[evaluable_cn["ploidy_source"] != "profile"]
    if len(no_profile_ploidy):
        notes.append("WARNING: no Ploidy in the profile, ploidy of the ASCAT segments used: "
                     + ", ".join(no_profile_ploidy["patient"]))
    ploidy_gap = evaluable_cn[(evaluable_cn["ploidy"] - evaluable_cn["ploidy_from_segments"]).abs() > 0.5]
    if len(ploidy_gap):
        notes.append(f"WARNING: profile ploidy and the mean total copy number of the ASCAT segments differ by more "
                     f"than 0.5 in {len(ploidy_gap)} tumours (the profile and the segment files seem to hold "
                     "different ASCAT solutions; FGA, arm calls and locus calls of these tumours compare the "
                     "segments with a baseline taken from the profile ploidy): "
                     + ", ".join(f"{r.patient} (profile {r.ploidy:.2f}, segments {r.ploidy_from_segments:.2f}, "
                                 f"WGD {int(r.WGD)}, FGA {r.FGA:.0%})" for r in ploidy_gap.itertuples()))

    # ---------------------------------------------------------------- figure frame
    # Rules of the layout: (1) a group is one colour everywhere and the key is drawn once, under the
    # panels; (2) prevalences are points with their 95% CI and distributions are slim boxes, both in the
    # group colour, so they need no colour blocks under the axis; (3) a thin strip in the group colour
    # is drawn only under bars that are filled with other colours (stacked classes); (4) the group sizes
    # are in the key, a row of n is printed only where the denominator is another one; (5) the stars sit
    # above a bracket that joins the two groups compared.
    fig = plt.figure(figsize=(FIGURE_WIDTH_IN, FIGURE_HEIGHT_IN))
    # rows 0, 2, 4 hold the panels; rows 1 and 3 are the gaps (the first is taller: the titles of c and d sit
    # just above the brackets; the second holds the labels under panels c and d and the titles of e and f)
    # rows 5 and 6: the gap under panels e and f, and panel g
    outer = fig.add_gridspec(7, 1, height_ratios=[1.22 if SHOW_GISTIC_TRACK else 1.0, 0.39, 1.10, 0.30, 1.04,
                                                  0.40, 0.98],
                             left=0.062, right=0.992,
                             top=0.9774, bottom=0.0477, hspace=0.0)
    group_n = {g: int((patients["group"] == g).sum()) for g in GROUPS}
    handles = [Patch(facecolor=TERT_GROUP_COLOURS[g], edgecolor="none",
                     label=f"{TERT_AXIS_LABEL[g]}: {g} (n = {group_n[g]})") for g in TERT_GROUPS]
    handles += [Patch(facecolor=COHORT_GROUP_COLOURS[g], edgecolor="none",
                      label=g if COHORT_AXIS_LABEL[g] == g else f"{COHORT_AXIS_LABEL[g]}: {g}") for g in COHORT_GROUPS]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.002), ncol=6, frameon=False,
               fontsize=5.6, handlelength=1.2, handleheight=0.9, columnspacing=1.4)
    small_legend = {"frameon": False, "fontsize": 4.4, "handlelength": 0.8, "handleheight": 0.7,
                    "columnspacing": 0.7, "labelspacing": 0.2, "handletextpad": 0.4, "borderaxespad": 0.1}

    # ================================================================ panel a: TERT
    row1 = outer[0].subgridspec(1, 2, width_ratios=[0.25, 0.75], wspace=0.20)
    grid_a = row1[0].subgridspec(3, 1, height_ratios=[0.31, 0.54, 0.15], hspace=0.44)   # last row: room for the table
    ax_scheme, ax_tert = fig.add_subplot(grid_a[0]), fig.add_subplot(grid_a[1])
    # the bars move down, towards panel c; the scheme moves less: room for the brackets of the six pairs
    for ax, drop in ((ax_scheme, PANEL_A_SCHEME_DROP_PT), (ax_tert, PANEL_A_DROP_PT)):
        box = ax.get_position()
        ax.set_position([box.x0, box.y0 - drop / 72 / FIGURE_HEIGHT_IN, box.width, box.height])
    use_groups("cohort")                      # panel a: as in Figure 3, all tumours, by cohort group
    tert["group"] = tert["patient"].map(cohort_group_of)
    combined_ok = (tert["C228T_or_C250T_power_ok"] == "True") & tert["C228T_or_C250T_status"].isin(["mutant", "wild_type"])
    hotspot_colours = {"C228T": "#B2182B", "C250T": "#F4A259", "both": "#555555"}
    tert_counts, tert_rows = {}, {"C228T": [], "C250T": [], "both": []}
    for group in GROUPS:
        sub = tert[combined_ok & (tert["group"] == group)]
        mutant = sub[sub["C228T_or_C250T_status"] == "mutant"]
        a, b = mutant["C228T_status"] == "mutant", mutant["C250T_status"] == "mutant"
        tert_counts[group] = (len(mutant), len(sub))
        tert_rows["C228T"].append(int((a & ~b).sum()))
        tert_rows["C250T"].append(int((b & ~a).sum()))
        tert_rows["both"].append(int((a & b).sum()))
    reference_table = pd.read_csv(files["tert_group"], sep="\t")
    reference_table = reference_table[reference_table["endpoint"] == "C228T or C250T"].set_index("group")
    for group in GROUPS:
        if group in reference_table.index:
            expected = (int(reference_table.loc[group, "mutant"]), int(reference_table.loc[group, "evaluable"]))
            if expected != tert_counts[group]:
                notes.append(f"WARNING: TERT {group}: {tert_counts[group]} here, {expected} in TERT_group_frequencies.tsv")
    marks = cohort_tests("a", "TERT C228T or C250T", tert_counts, "binary")
    for x, group in enumerate(GROUPS):
        k, n = tert_counts[group]
        bottom = 0.0
        for hotspot in ("C228T", "C250T", "both"):
            value = tert_rows[hotspot][x] / n * 100 if n else 0
            if value:
                ax_tert.bar(x, value, bottom=bottom, width=0.62, color=hotspot_colours[hotspot], linewidth=0, zorder=2)
            SUMMARY.append({"panel": "a", "measure": f"TERT {hotspot} (of the evaluable tumours)", "group": group,
                            "n": n, "events": tert_rows[hotspot][x], "percent": value})
            bottom += value
        low, high = (v * 100 for v in exact_ci(k, n))
        ax_tert.plot([x, x], [low, high], color="black", linewidth=0.6, zorder=3)
        SUMMARY.append({"panel": "a", "measure": "TERT C228T or C250T", "group": group, "n": n, "events": k,
                        "percent": k / n * 100 if n else np.nan, "ci95_low": low, "ci95_high": high})
    style_axis(ax_tert)
    ax_tert.set_xlim(-0.65, 3.65)
    ax_tert.set_ylim(0, 100)
    ax_tert.set_ylabel("Tumours with C228T or C250T (%)", labelpad=1.5)
    xs = list(range(4))
    draw_brackets(ax_tert, dict(zip(GROUPS, xs)), marks)
    group_ticks(ax_tert, xs, GROUPS, width=0.62)
    table_row(ax_tert, xs, [tert_counts[g][1] for g in GROUPS], 0, label="callable n", shift=STRIP_PT)
    table_row(ax_tert, xs, [tert_counts[g][0] for g in GROUPS], 1, label="mutant", shift=STRIP_PT)
    table_row(ax_tert, xs, tert_rows["C228T"], 2, label="C228T", shift=STRIP_PT)
    table_row(ax_tert, xs, tert_rows["C250T"], 3, label="C250T", shift=STRIP_PT)
    if sum(tert_rows["both"]):
        table_row(ax_tert, xs, tert_rows["both"], 4, label="both", shift=STRIP_PT)
    # schematic: positions relative to the ATG
    ax_scheme.set_xlim(-190, 40)
    ax_scheme.set_ylim(-0.55, 1.45)
    ax_scheme.axis("off")
    ax_scheme.plot([-180, 0], [0, 0], color="black", linewidth=0.9, solid_capstyle="butt")
    ax_scheme.add_patch(Rectangle((0, -0.16), 34, 0.32, facecolor="#444444", edgecolor="none"))
    ax_scheme.text(17, 0, "TERT", color="white", ha="center", va="center", fontsize=4.8, fontstyle="italic")
    ax_scheme.text(0, -0.24, "ATG", ha="center", va="top", fontsize=4.5)
    total_mutant = {h: sum(tert_rows[h]) + sum(tert_rows["both"]) for h in ("C228T", "C250T")}
    tallest = max(max(total_mutant.values()), 1)
    for hotspot, position, label in (("C228T", -124, "C228T\nc.\u2212124C>T"), ("C250T", -146, "C250T\nc.\u2212146C>T")):
        height = 0.25 + 0.75 * total_mutant[hotspot] / tallest
        ax_scheme.plot([position, position], [0, height], color="#555555", linewidth=0.6)
        ax_scheme.scatter([position], [height], s=22, color=hotspot_colours[hotspot], zorder=3, linewidths=0)
        ax_scheme.text(position + (9 if hotspot == "C228T" else -9), height, f"{label}\nn = {total_mutant[hotspot]}",
                       ha="left" if hotspot == "C228T" else "right", va="center", fontsize=4.8)
    ax_scheme.text(-180, -0.24, "promoter", ha="left", va="top", fontsize=4.5, color="#555555")
    panel_label(ax_scheme, "a", "$\mathcal{TERT}$ promoter hotspots", dx=-30, dy=2 + PANEL_A_SCHEME_DROP_PT)
    use_groups("TERT")                        # every panel below: TERT mutant against wild type

    # ================================================================ panel b: copy number
    if SHOW_GISTIC_TRACK:
        grid_b = row1[1].subgridspec(2, 1, height_ratios=[0.615, 0.385], hspace=0.38)
        grid_b1 = grid_b[0].subgridspec(2, 2, height_ratios=[12.7, 10.2], width_ratios=[1, 0.045], wspace=0.0,
                                        hspace=0.035)
        ax_arm, ax_gistic = fig.add_subplot(grid_b1[0, 0]), fig.add_subplot(grid_b1[1, 0])
    else:
        grid_b = row1[1].subgridspec(2, 1, height_ratios=[0.50, 0.50], hspace=0.44)
        ax_arm = fig.add_subplot(grid_b[0].subgridspec(1, 2, width_ratios=[1, 0.045], wspace=0.0)[0])
    arms = arms[arms["patient"].isin(evaluable_cn.index)].copy()
    arms["group"] = arms["patient"].map(group_of)
    arm_labels = [a[0] for a in ARMS]
    events = [("gain", "Gain", "#C0392B"), ("loss", "Loss", "#2E6DB4"), ("LOH", "LOH", "#6B4C9A")]
    arm_frequency = []
    matrix_rows, row_groups = [], []
    for event, _, _ in events:
        for group in GROUPS:
            sub = arms[(arms["group"] == group) & (arms["evaluable"] == True)]      # noqa: E712
            values = []
            for label in arm_labels:
                part = sub[sub["arm"] == label]
                share = float(part[event].mean() * 100) if len(part) else np.nan
                values.append(share)
                arm_frequency.append({"event": event, "group": group, "arm": label, "evaluable_n": len(part),
                                      "events": int(part[event].sum()) if len(part) else 0, "percent": share})
            matrix_rows.append(values)
            row_groups.append(group)
    matrix = np.array(matrix_rows, float)
    BLOCK = NG + 0.35                     # rows of one event block of the heat map, with its gap
    ARM_ROWS = 3 * BLOCK - 0.35
    vmax = float(np.ceil(np.nanmax(matrix) / 10) * 10) if np.isfinite(matrix).any() else 100.0
    for e, (event, label, colour) in enumerate(events):
        cmap = LinearSegmentedColormap.from_list(event, ["#FFFFFF", colour])
        block = matrix[e * NG:(e + 1) * NG]
        ax_arm.imshow(block, cmap=cmap, vmin=0, vmax=vmax, aspect="auto",
                      extent=(-0.5, len(arm_labels) - 0.5, e * BLOCK + NG, e * BLOCK), interpolation="nearest")
        ax_arm.text(-3.2, e * BLOCK + NG / 2, label, ha="right", va="center", fontsize=5.5)
        for g, group in enumerate(GROUPS):          # thin strip: the row's group
            ax_arm.add_patch(Rectangle((-1.15, e * BLOCK + g + 0.10), 0.42, 0.80, facecolor=GROUP_COLOURS[group],
                                       edgecolor="none", clip_on=False))
            ax_arm.text(-1.32, e * BLOCK + g + 0.52, GROUP_AXIS_LABEL[group], ha="right", va="center", fontsize=3.9,
                        color="#222222", clip_on=False)
        inset = ax_arm.inset_axes([1.008, 1 - (e * BLOCK + NG - 0.2) / ARM_ROWS, 0.012, (NG - 0.4) / ARM_ROWS])
        inset.imshow(np.linspace(vmax, 0, 50).reshape(-1, 1), cmap=cmap, vmin=0, vmax=vmax, aspect="auto",
                     extent=(0, 1, 0, vmax))
        inset.set_xticks([])
        inset.yaxis.tick_right()
        inset.set_yticks([0, vmax])
        inset.tick_params(length=1.2, width=0.4, pad=1, labelsize=4.3)
        for side in inset.spines.values():
            side.set_linewidth(0.3)
    ax_arm.set_xlim(-0.5, len(arm_labels) - 0.5)
    ax_arm.set_ylim(ARM_ROWS, 0)
    ax_arm.set_yticks([])
    ax_arm.set_xticks(range(len(arm_labels)))
    ax_arm.set_xticklabels(arm_labels, rotation=90, fontsize=4.6)
    ax_arm.tick_params(axis="x", length=1.2, width=0.4, pad=1)
    for side in ax_arm.spines.values():
        side.set_visible(False)
    for i, label in enumerate(arm_labels[:-1]):
        if re.sub(r"[pq]", "", label) != re.sub(r"[pq]", "", arm_labels[i + 1]):
            ax_arm.axvline(i + 0.5, color="white", linewidth=0.7)
    ax_arm.text(1.045, 1.02, "% of tumours", transform=ax_arm.transAxes, ha="right", va="bottom", fontsize=4.5)
    panel_label(ax_arm, "b", "Copy-number architecture", dx=-34, dy=3, note=ADJUSTED_NOTE)

    if SHOW_GISTIC_TRACK:
        # pooled GISTIC2 track on the same axis as the heat map: one column per arm
        ax_arm.set_xticks([])
        amp_top, del_top = draw_gistic_track(ax_gistic, gistic_scores)
        span = amp_top + del_top
        ax_gistic.set_xlim(ax_arm.get_xlim())
        ax_gistic.set_ylim(-del_top - 0.24 * span, amp_top + 0.24 * span)
        ax_gistic.axhline(0, color="#555555", linewidth=0.35)
        for i, label in enumerate(arm_labels[:-1]):
            if re.sub(r"[pq]", "", label) != re.sub(r"[pq]", "", arm_labels[i + 1]):
                ax_gistic.axvline(i + 0.5, color="#E3E3E3", linewidth=0.3, zorder=0)
        for name, chrom, start, end, direction in LOCI:
            here = gistic_scores[(gistic_scores["direction"] == direction) & (gistic_scores["chr"] == int(chrom))
                                 & (gistic_scores["end"] >= start) & (gistic_scores["start"] <= end)]
            tip = float(here["height"].max()) if len(here) else 0.0
            best = here.loc[here["height"].idxmax()] if len(here) else None
            x = float(arm_axis_x([int(chrom)], [(start + end) / 2 if best is None
                                                else (best["start"] + best["end"]) / 2])[0])
            short = name.split(" (")[0]
            up = direction == "amp"
            ax_gistic.plot([x], [tip if up else -tip], marker="o", markersize=2.3, markerfacecolor="white",
                           markeredgecolor="#222222", markeredgewidth=0.45, linestyle="none", zorder=5,
                           clip_on=False)
            ax_gistic.annotate(short, xy=(x, tip if up else -tip), xytext=(0, 2.6 if up else -2.6),
                               textcoords="offset points", ha="center", va="bottom" if up else "top",
                               fontsize=4.5, fontstyle="normal" if short[0].isdigit() else "italic")
        ax_gistic.text(-1.15, (amp_top - del_top) / 2, "GISTIC", ha="right", va="center", fontsize=5.5)
        ax_gistic.set_xticks(range(len(arm_labels)))
        ax_gistic.set_xticklabels(arm_labels, rotation=90, fontsize=4.6)
        ax_gistic.tick_params(axis="x", length=1.2, width=0.4, pad=1)
        ax_gistic.yaxis.tick_right()
        q_ticks = [(sign * np.sqrt(power), power) for sign, top in ((1, amp_top), (-1, del_top))
                   for power in (10, 100) if np.sqrt(power) <= top]
        g_ticks = sorted(t for t, _ in q_ticks)
        ax_gistic.set_yticks([t for t, _ in q_ticks])
        ax_gistic.set_yticklabels([f"$10^{{-{power}}}$" for _, power in q_ticks])
        ax_gistic.tick_params(axis="y", length=1.2, width=0.4, pad=1, labelsize=4.3)
        for side in ("top", "left", "bottom"):
            ax_gistic.spines[side].set_visible(False)
        ax_gistic.spines["right"].set_linewidth(0.3)
        ax_gistic.spines["right"].set_bounds(min(g_ticks), max(g_ticks))
        ax_gistic.text(1.045, 0.07, "GISTIC q", transform=ax_gistic.transAxes, ha="right", va="top", fontsize=4.5)

    grid_b2 = grid_b[1].subgridspec(1, 3, width_ratios=[1, 1, 3.5], wspace=0.42)
    ax_fga, ax_loh, ax_loci = (fig.add_subplot(grid_b2[i]) for i in range(3))
    ax_loci.set_position(ax_loci.get_position().shrunk(0.69, 1.0))     # room for the legend
    draw_boxes(ax_fga, "b", [("FGA (% of autosomes)", by_group(evaluable_cn, "FGA"))],
               "Fraction of genome\naltered (%)", percent=True, ylim=(0, 100))
    draw_boxes(ax_loh, "b", [("LOH burden (% of autosomes)", by_group(evaluable_cn, "LOH_burden"))],
               "LOH burden (%)", percent=True, ylim=(0, 100))
    loci = loci[loci["patient"].isin(evaluable_cn.index)].copy()
    loci["group"] = loci["patient"].map(group_of)
    # three shades per direction: deep event, focal (shallow) event, broad event (sub-arm or arm-level;
    # the two are separate rows of the summary table)
    shades = {"del": {"deep": "#12365F", "focal": "#5C92CB", "sub-arm": "#D3E2F2", "arm-level": "#D3E2F2"},
              "amp": {"deep": "#7A1712", "focal": "#D8776C", "sub-arm": "#F6D9D5", "arm-level": "#F6D9D5"}}
    xs, bar_groups = [], []
    locus_marks = []
    for l, (name, _, _, _, direction) in enumerate(LOCI):
        for g, group in enumerate(GROUPS):
            x = l * STEP + g
            sub = loci[(loci["locus"] == name) & (loci["group"] == group) & (loci["event"] != "not covered")]
            n = len(sub)
            xs.append(x)
            bar_groups.append(group)
            bottom = 0.0
            for cls in ("deep", "focal", "sub-arm", "arm-level"):
                k = int((sub["event"] == cls).sum())
                share = k / n * 100 if n else 0.0
                if share:
                    ax_loci.bar(x, share, bottom=bottom, width=0.70, color=shades[direction][cls], linewidth=0)
                bottom += share
                label = {("del", "deep"): "homozygous deletion", ("amp", "deep"): "amplification"}.get(
                    (direction, cls), f"{cls} {'loss' if direction == 'del' else 'gain'}")
                SUMMARY.append({"panel": "b", "measure": f"{name}: {label}", "group": group, "n": n, "events": k,
                                "percent": share})
        for cls, label in (("deep", "homozygous deletion" if direction == "del" else "amplification"),
                           ("focal", "focal event (deep or shallow, < 3 Mb)")):
            covered = loci[(loci["locus"] == name) & (loci["event"] != "not covered")]
            hit = (covered["event"] == "deep") if cls == "deep" else (covered["extent_of_event"] == "focal")
            marks = group_tests("b", f"{name}: {label}", None, "binary",
                                flags=pd.Series(hit.to_numpy(int), index=covered["patient"].to_numpy()))
            if cls == "deep":
                locus_marks.append(({group: l * STEP + g for g, group in enumerate(GROUPS)}, marks))
        ax_loci.text(l * STEP + MID, -points_to_axes(ax_loci, 4.6 + STRIP_PT), name.replace(" (", "\n("), ha="center", va="top",
                     transform=ax_loci.get_xaxis_transform(), fontsize=5.0,
                     fontstyle="normal" if name[0].isdigit() else "italic")
    for name, *_ in LOCI:                         # allelic state by group: tables only, not drawn
        for group in GROUPS:
            sub = loci[(loci["locus"] == name) & (loci["group"] == group) & (loci["event"] != "not covered")]
            for state in ("homozygous deletion", "LOH with loss", "copy-neutral LOH", "LOH with gain", "heterozygous"):
                k = int((sub["allelic_state"] == state).sum())
                SUMMARY.append({"panel": "b (table only)", "measure": f"{name}: allelic state, {state}",
                                "group": group, "n": len(sub), "events": k,
                                "percent": k / len(sub) * 100 if len(sub) else np.nan})
    style_axis(ax_loci)
    ax_loci.set_xlim(-0.7, (len(LOCI) - 1) * STEP + NG - 0.3)
    ax_loci.set_ylim(0, 100)
    ax_loci.set_ylabel("Tumours (%)", labelpad=1.5)
    for x_of, marks in locus_marks:               # stars: homozygous deletion / amplification
        draw_brackets(ax_loci, x_of, marks)
    group_ticks(ax_loci, xs, bar_groups, width=0.70)
    ax_loci.legend(handles=[Patch(facecolor="#2E6DB4", label="Loss"), Patch(facecolor="#C0392B", label="Gain"),
                            Patch(facecolor="#333333", label="Homozygous deletion\nor amplification"),
                            Patch(facecolor="#8C8C8C", label="Focal (< 3 Mb)"),
                            Patch(facecolor="#DCDCDC", label="Broad")],
                   ncol=1, loc="upper left", bbox_to_anchor=(1.01, 1.0), **{**small_legend, "labelspacing": 0.35})

    # ================================================================ panel c: structural variants
    row2 = outer[2].subgridspec(1, 2, width_ratios=[0.57, 0.43], wspace=0.17)
    grid_c = row2[0].subgridspec(2, 1, hspace=0.80)
    grid_c1 = grid_c[0].subgridspec(1, 2, width_ratios=[3.4, 1.0], wspace=0.16)
    ax_sv, ax_comp = fig.add_subplot(grid_c1[0]), fig.add_subplot(grid_c1[1])
    sv = pd.read_csv(files["sv"], sep="\t", dtype={"chrom": str, "chrom2": str, "patient": str})
    sv_patients = [p for p in patients.index if p in found("Delly SV calls")]
    sv_counts = pd.DataFrame(index=sv_patients)
    sv_counts["SV_total"] = sv.groupby("patient").size().reindex(sv_patients).fillna(0)
    for code, _ in SV_CLASSES + [("INS", "Insertion")]:
        sv_counts[f"SV_{code}"] = sv[sv["svtype"] == code].groupby("patient").size().reindex(sv_patients).fillna(0)
    sv_counts["SV_breakends"] = 2 * sv_counts["SV_total"] - sv_counts["SV_INS"]
    sv_counts["SV_precise"] = sv[sv["precise"].astype(str) == "True"].groupby("patient").size().reindex(sv_patients).fillna(0)
    per_tumour = per_tumour.join(sv_counts)
    sv_table = per_tumour.loc[sv_patients]
    sv_n = {g: int((sv_table["group"] == g).sum()) for g in GROUPS}
    used_c = draw_boxes(ax_sv, "c", [("SVs per tumour", by_group(sv_table, "SV_total"), "All SVs")]
               + [(f"SVs per tumour: {label}", by_group(sv_table, f"SV_{code}"), label) for code, label in SV_CLASSES],
               "SVs per tumour", count=True, show_n=sv_n != group_n)
    # composition: one thin horizontal bar per group
    class_colours = {"DEL": "#6F8FB0", "DUP": "#CF8A86", "INV": "#9CC3B8", "BND": "#B29E8C", "INS": "#D5D5D5"}
    with_sv = sv_table[sv_table["SV_total"] > 0]
    for y, group in enumerate(GROUPS):
        sub = with_sv[with_sv["group"] == group]
        left = 0.0
        for code, label in SV_CLASSES + [("INS", "Insertion")]:
            share = float((sub[f"SV_{code}"] / sub["SV_total"]).mean() * 100) if len(sub) else 0.0
            ax_comp.barh(y, share, left=left, height=0.62, color=class_colours[code], linewidth=0)
            left += share
            SUMMARY.append({"panel": "c", "measure": f"SV composition: {label} (mean share per tumour)",
                            "group": group, "n": len(sub), "percent": share})
        ax_comp.add_patch(Rectangle((-4.5, y - 0.31), 2.6, 0.62, facecolor=GROUP_COLOURS[group], edgecolor="none",
                                    clip_on=False))
        ax_comp.text(-6.5, y, GROUP_AXIS_LABEL[group], ha="right", va="center", fontsize=AXIS_LABEL_FONT,
                     color="#222222", clip_on=False)
    ax_comp.set_xlim(0, 100)
    ax_comp.set_ylim(NG - 0.4, -0.6)
    ax_comp.set_yticks([])
    ax_comp.set_xticks([0, 50, 100])
    ax_comp.tick_params(axis="both", length=2.0, width=0.45, pad=1.5)
    for side in ("top", "right", "left"):
        ax_comp.spines[side].set_visible(False)
    ax_comp.set_xlabel("Mean share of a\ntumour's SVs (%)", labelpad=1.5)
    ax_comp.legend(handles=[Patch(facecolor=class_colours[c], label=l) for c, l in
                            (("DEL", "Del."), ("DUP", "Dupl."), ("INV", "Inv."), ("BND", "Transl."), ("INS", "Ins."))],
                   loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, **small_legend)
    position = ax_comp.get_position()
    ax_comp.set_position([position.x0, position.y0 + position.height * 0.30, position.width, position.height * 0.50])

    grid_c2 = grid_c[1].subgridspec(1, 2, width_ratios=[2.35, 2.15], wspace=0.30)
    grid_size = grid_c2[0].subgridspec(1, 3, wspace=0.10)
    sv["group"] = sv["patient"].map(group_of)
    bins = np.linspace(1.25, 8.5, 30)     # every record is drawn (smallest 19 bp)
    size_axes = []
    for i, code in enumerate(SV_SIZE_CLASSES):
        ax = fig.add_subplot(grid_size[i], sharey=size_axes[0] if size_axes else None)
        size_axes.append(ax)
        top = 0.0
        for group in GROUPS:
            sizes = sv.loc[(sv["svtype"] == code) & (sv["group"] == group), "size_bp"].to_numpy(float)
            sizes = sizes[np.isfinite(sizes) & (sizes > 0)]
            SUMMARY.append({"panel": "c", "measure": f"{code} size (bp), pooled events", "group": group,
                            "n": len(sizes), "median": float(np.median(sizes)) if len(sizes) else np.nan,
                            "q1": float(np.percentile(sizes, 25)) if len(sizes) else np.nan,
                            "q3": float(np.percentile(sizes, 75)) if len(sizes) else np.nan})
            if len(sizes) == 0:
                continue
            hist, edges = np.histogram(np.log10(sizes), bins=bins)
            if hist.sum() == 0:
                continue
            share = hist / hist.sum() * 100
            ax.step(edges[:-1], share, where="post", color=GROUP_COLOURS[group], linewidth=0.7)
            top = max(top, share.max())
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=2.0, width=0.45, pad=1.5)
        ax.set_xticks([2, 4, 6, 8])
        ax.set_xticklabels(["$10^2$", "$10^4$", "$10^6$", "$10^8$"], fontsize=4.6)
        ax.set_title(dict(SV_CLASSES)[code], fontsize=5.2, pad=2)
        if i:
            plt.setp(ax.get_yticklabels(), visible=False)
        else:
            ax.set_ylabel("Events (%)", labelpad=1.5)
    size_axes[1].set_xlabel("Event size (bp)", labelpad=1.5)

    # drivers disrupted by an SV: one circle per gene and group, area = share of the group's tumours
    ax_driver = fig.add_subplot(grid_c2[1])
    driver = pd.read_csv(files["driver_sv"], sep="\t", dtype=str).fillna("")
    driver_patients = [p for p in patients.index if p in found("Driver status table")]
    hits = driver[(driver["entry"] == "sv") & driver["sv_class"].isin(DRIVER_DISRUPTING_SV)
                  & (driver["precise"] == "True")]
    pairs = hits.drop_duplicates(["patient", "gene"])
    pairs = pairs[pairs["patient"].isin(driver_patients)]
    gene_n = pairs["gene"].value_counts()
    gene_n = gene_n.iloc[np.lexsort((gene_n.index.to_numpy(str), -gene_n.to_numpy()))]  # ties: alphabetical
    shown_genes = list(gene_n[gene_n >= DRIVER_SV_MIN_TUMOURS].index[:DRIVER_SV_MAX_GENES])
    per_tumour["driver_genes_disrupted_by_SV"] = pairs.groupby("patient")["gene"].apply(
        lambda g: ";".join(sorted(g))).reindex(per_tumour.index).fillna("")
    driver_n = {g: sum(group_of[p] == g for p in driver_patients) for g in GROUPS}
    ax_driver.set_xlim(-0.5, NG - 0.5)
    ax_driver.set_ylim(len(shown_genes) - 0.5 if shown_genes else 0.5, -0.5)
    top_share = 1.0
    cells = {}
    for r, gene in enumerate(shown_genes):
        for x, group in enumerate(GROUPS):
            k = int(((pairs["gene"] == gene) & (pairs["patient"].map(group_of) == group)).sum())
            share = k / driver_n[group] * 100 if driver_n[group] else 0.0
            cells[(r, x)] = (k, share)
            top_share = max(top_share, share)
            SUMMARY.append({"panel": "c", "measure": f"{gene}: tumours with a coding-sequence-disrupting SV",
                            "group": group, "n": driver_n[group], "events": k, "percent": share})
        with_hit = set(pairs.loc[pairs["gene"] == gene, "patient"])
        group_tests("c", f"{gene}: tumours with a coding-sequence-disrupting SV", None, "binary",
                    flags=pd.Series([int(p in with_hit) for p in driver_patients], index=driver_patients))
    for (r, x), (k, share) in cells.items():
        if k:
            ax_driver.scatter([x - 0.33], [r], s=3.0 + 30.0 * share / top_share, color=GROUP_COLOURS[GROUPS[x]],
                              linewidths=0, zorder=2)
        ax_driver.text(x - 0.15, r, f"{k} ({share:.0f}%)" if k else "0", ha="left", va="center", fontsize=4.2,
                       color="#222222" if k else "#999999")
    ax_driver.set_yticks(range(len(shown_genes)))
    ax_driver.set_yticklabels(shown_genes, fontstyle="italic", fontsize=5.0)
    ax_driver.set_xticks([])
    ax_driver.tick_params(length=0, pad=1.5)
    for side in ax_driver.spines.values():
        side.set_visible(False)
    ax_driver.set_title("Drivers disrupted by an SV,\ntumours (%; circle area = %)", fontsize=5.2, pad=2)
    group_ticks(ax_driver, range(NG), GROUPS, width=0.80)
    if driver_n != group_n:
        table_row(ax_driver, range(NG), [driver_n[g] for g in GROUPS], 0, label="n", shift=STRIP_PT)
    if not shown_genes:
        empty_note(ax_driver, "no driver with\n>= 3 tumours")
    status_pairs = driver[(driver["entry"] == "status") & driver["gene_status"].str.contains("CDS_DISRUPTING_SV")]
    notes.append(f"Driver-disrupting SVs: {len(pairs)} tumour-gene pairs with a PRECISE record of class "
                 f"{sorted(DRIVER_DISRUPTING_SV)}; the Figure 2 status names a CDS-disrupting SV as the call for "
                 f"{len(status_pairs.drop_duplicates(['patient', 'gene']))} pairs (one primary mechanism per call there).")

    # ================================================================ panel d: amplicons / ecDNA
    grid_d = row2[1].subgridspec(2, 1, hspace=1.05)      # room for a two-line class name
    ax_amp = fig.add_subplot(grid_d[0])
    features = pd.read_csv(files["amplicon_features"], sep="\t", dtype=str).fillna("")
    features["class"] = features["classification"].map(amplicon_class)
    unknown_classes = sorted(set(features.loc[features["class"].isna(), "classification"]))
    if unknown_classes:
        notes.append("AmpliconSuite classifications not shown in panel d: " + ", ".join(unknown_classes))
    amp_patients = [p for p in patients.index
                    if p in set(sources.loc[(sources["source"] == "AmpliconSuite folder")
                                            & sources["status"].str.startswith("found"), "patient"])]
    amp_n = {g: sum(group_of[p] == g for p in amp_patients) for g in GROUPS}
    amp_counts = pd.DataFrame(0, index=amp_patients, columns=AMPLICON_CLASSES)
    for (patient, cls), n in features.dropna(subset=["class"]).groupby(["patient", "class"]).size().items():
        if patient in amp_counts.index and cls in amp_counts.columns:
            amp_counts.loc[patient, cls] = n
    for cls in AMPLICON_CLASSES:
        per_tumour[f"amplicons_{cls.replace(' ', '_')}"] = amp_counts[cls].reindex(per_tumour.index)
    disagree = [p for p in amp_patients
                if np.isfinite(patients.loc[p, "ecDNA_count_profile"])
                and int(patients.loc[p, "ecDNA_count_profile"]) != int(amp_counts.loc[p, "ecDNA"])]
    notes.append(f"ecDNA count from the AmpliconSuite tables differs from the profile column in {len(disagree)} "
                 f"of {len(amp_patients)} tumours" + (": " + ", ".join(disagree[:30]) if disagree else "."))
    # chromothripsis: ShatterSeek calls (ShatterSeek/run_shatterseek.R). A tumour counts if at least one
    # chromosome is called at the level CHROMOTHRIPSIS_SHOWN; an event = one called chromosome.
    # complex_classes: name, label under the axis, measure, group -> (tumours with >= 1, evaluable n), group -> events,
    # patient -> 0 / 1 over the evaluable tumours (for the models)
    complex_classes = []
    ct_n = dict(group_n)
    if has_shatterseek:
        ct = pd.read_csv(files["shatterseek_tumours"], sep="\t", dtype=str).fillna("").set_index("patient")
        ct_calls = pd.read_csv(files["shatterseek_calls"], sep="\t", dtype=str).fillna("")
        not_run = sorted(set(all_patients.index) - set(ct.index))
        extra = sorted(set(ct.index) - set(all_patients.index))
        other_group = [p for p in patients.index if p in ct.index and ct.loc[p, "group"] != cohort_group_of[p]]
        if not_run or extra or other_group:
            notes.append("WARNING: the ShatterSeek tables and the profiles do not hold the same tumours"
                         + (f"; not in ShatterSeek (not evaluable in panel d): {', '.join(not_run)}" if not_run else "")
                         + (f"; only in ShatterSeek (ignored): {', '.join(extra)}" if extra else "")
                         + (f"; another group in ShatterSeek: {', '.join(other_group)}" if other_group else "")
                         + ". Run the ShatterSeek step of Figure 3 again.")
        ct = ct.reindex(patients.index)
        ct_evaluable = ct["evaluable"].fillna("").str.upper() == "TRUE"
        ct_high = pd.to_numeric(ct["n_high_confidence"], errors="coerce").where(ct_evaluable)
        ct_low = pd.to_numeric(ct["n_low_confidence"], errors="coerce").where(ct_evaluable)
        if (ct_evaluable & ct_high.isna()).any():
            notes.append("WARNING: ShatterSeek table without a number of calls for: "
                         + ", ".join(ct_evaluable.index[ct_evaluable & ct_high.isna()]))
        from_calls = ct_calls[ct_calls["call"] == "high confidence"].groupby("patient").size()
        if not from_calls.reindex(patients.index).fillna(0).eq(ct_high.fillna(0)).all():
            notes.append("WARNING: shatterseek_per_tumour.tsv and shatterseek_calls.tsv do not give the same number "
                         "of high-confidence chromosomes; copy both files of one run.")
        per_tumour["chromothripsis_evaluable"] = ct_evaluable.reindex(per_tumour.index)
        per_tumour["chromothripsis_high_confidence_chromosomes"] = ct_high.reindex(per_tumour.index)
        per_tumour["chromothripsis_low_confidence_chromosomes"] = ct_low.reindex(per_tumour.index)
        per_tumour["chromothripsis_call"] = ct["chromothripsis"].where(ct_evaluable).reindex(per_tumour.index)
        ct_shown = ct_high if CHROMOTHRIPSIS_SHOWN == "high confidence" else ct_high + ct_low
        ct_n = {g: int((ct_evaluable & (patients["group"] == g)).sum()) for g in GROUPS}
        members_of = {g: ct_evaluable & (patients["group"] == g) for g in GROUPS}
        complex_classes.append((
            "Chromothripsis", "Chromothripsis",
            f"Chromothripsis (ShatterSeek, {CHROMOTHRIPSIS_SHOWN}): tumours with >= 1 chromosome",
            {g: (int((ct_shown[members_of[g]] > 0).sum()), ct_n[g]) for g in GROUPS},
            {g: int(ct_shown[members_of[g]].sum()) for g in GROUPS},
            (ct_shown[ct_evaluable] > 0).astype(int)))
        for g in GROUPS:                     # table only: either level
            k = int(((ct_high + ct_low)[members_of[g]] > 0).sum())
            low, high = (v * 100 for v in exact_ci(k, ct_n[g]))
            SUMMARY.append({"panel": "d (table only)", "group": g, "n": ct_n[g], "events": k,
                            "measure": "Chromothripsis (ShatterSeek, high or low confidence): tumours with >= 1 chromosome",
                            "percent": k / ct_n[g] * 100 if ct_n[g] else np.nan, "ci95_low": low, "ci95_high": high})
        run_text = files["shatterseek_summary"].read_text()
        versions = sorted(set(re.findall(r"ShatterSeek ([0-9][0-9.]*[0-9])", run_text)))
        if versions:
            RUN_INFO["shatterseek"] = "ShatterSeek " + " / ".join(versions)
        run_warnings = [line.strip(" -") for line in run_text.splitlines() if "WARNING" in line]
        if run_warnings:
            notes.append("WARNING(S) of the ShatterSeek run: " + " | ".join(run_warnings))
        notes.append(f"Panel d, chromothripsis: {RUN_INFO['shatterseek']} on the "
                     f"Delly records and ASCAT segments of this figure; {int(ct_evaluable.sum())} evaluable tumours; "
                     f"{int((ct_high > 0).sum())} with a high-confidence call ({int(ct_high.sum())} chromosomes), "
                     f"{int(((ct_high + ct_low) > 0).sum())} with a high- or low-confidence call. Drawn: "
                     f"{CHROMOTHRIPSIS_SHOWN}. The P cut-offs (0.05) of the three tests are ours; the calls have "
                     "not been curated by eye.")
    for cls in AMPLICON_CLASSES:
        members = {g: [p for p in amp_patients if group_of[p] == g] for g in GROUPS}
        complex_classes.append((
            cls, cls.replace("Complex non-cyclic", "Complex\nnon-cyclic"), f"{cls}: tumours with >= 1",
            {g: (int((amp_counts.loc[members[g], cls] > 0).sum()), amp_n[g]) for g in GROUPS},
            {g: int(amp_counts.loc[members[g], cls].sum()) for g in GROUPS},
            (amp_counts[cls] > 0).astype(int)))
    top = 0.0
    amp_cells, event_cells, amp_marks = [], [], []
    for c, (cls, class_label, measure, counts, events, flags) in enumerate(complex_classes):
        marks = group_tests("d", measure, counts, "binary", flags=flags)
        amp_marks.append(({group: c * STEP + g for g, group in enumerate(GROUPS)}, marks))
        for g, group in enumerate(GROUPS):
            k, n = counts[group]
            x = c * STEP + g
            share = k / n * 100 if n else np.nan
            low, high = (v * 100 for v in exact_ci(k, n))
            SUMMARY.append({"panel": "d", "measure": measure, "group": group, "n": n,
                            "events": k, "percent": share, "ci95_low": low, "ci95_high": high})
            SUMMARY.append({"panel": "d", "measure": f"{cls}: events (called chromosomes or amplicons)",
                            "group": group, "n": n, "events": events[group]})
            if not n:
                continue
            draw_point(ax_amp, x, share, low, high, GROUP_COLOURS[group])
            top = max(top, high)
        amp_cells.extend(counts[g][0] for g in GROUPS)
        event_cells.extend(events[g] for g in GROUPS)
        ax_amp.text(c * STEP + MID, -points_to_axes(ax_amp, 3.7 + STRIP_PT), class_label, ha="center", va="top",
                    transform=ax_amp.get_xaxis_transform(), fontsize=5.0, linespacing=1.0)
    style_axis(ax_amp)
    ax_amp.set_xlim(-0.7, (len(complex_classes) - 1) * STEP + NG - 0.3)
    ax_amp.set_ylim(0, min(100, max(10, top * 1.08)))
    ax_amp.set_ylabel("Tumours with \u2265 1 (%)", labelpad=1.5)
    used_d = max([draw_brackets(ax_amp, x_of, marks) for x_of, marks in amp_marks] + [0.0])
    amp_xs = [c * STEP + g for c in range(len(complex_classes)) for g in range(len(GROUPS))]
    group_axis(ax_amp, amp_xs)
    # tumour level and event level are given apart (the classes can co-occur in a tumour)
    other_n = [f"{name} " + ", ".join(f"{GROUP_AXIS_LABEL[g]} {n[g]}" for g in GROUPS)
               for name, n in (("chromothripsis", ct_n), ("amplicons", amp_n)) if n != group_n]
    if other_n:
        ax_amp.text(1.0, 1.02, "evaluable n: " + "; ".join(other_n),
                    transform=ax_amp.transAxes, ha="right", va="bottom", fontsize=4.4, color="#444444")
    lift = max(used_c, used_d)            # the two titles stay on one line, just above the star lines
    title_dy = lift - 1.0 if lift else 5.0
    panel_label(ax_sv, "c", "Structural variants", dx=-24, dy=title_dy, note=ADJUSTED_NOTE)
    panel_label(ax_amp, "d", "Complex rearrangements and ecDNA", dx=-24, dy=title_dy, note=ADJUSTED_NOTE)

    grid_d2 = grid_d[1].subgridspec(1, 3, width_ratios=[0.6, 2.1, 1.3], wspace=0.50)
    ax_ecn, ax_onc, ax_cn = (fig.add_subplot(grid_d2[i]) for i in range(3))
    shade_levels = [("1", 0.40), ("2", 0.70), ("\u2265 3", 1.0)]
    for x, group in enumerate(GROUPS):
        members = [p for p in amp_patients if group_of[p] == group]
        values = amp_counts.loc[members, "ecDNA"] if members else pd.Series(dtype=float)
        bottom = 0.0
        for (label, alpha), mask in zip(shade_levels, [values == 1, values == 2, values >= 3]):
            k = int(mask.sum())
            share = k / len(members) * 100 if members else 0.0
            colour = tuple(1 - alpha * (1 - c) for c in mpl.colors.to_rgb(GROUP_COLOURS[group]))
            ax_ecn.bar(x, share, bottom=bottom, width=0.62, color=colour, linewidth=0)
            bottom += share
            SUMMARY.append({"panel": "d", "measure": f"tumours with {label} ecDNA amplicon(s)", "group": group,
                            "n": len(members), "events": k, "percent": share})
    style_axis(ax_ecn)
    ax_ecn.set_xlim(-0.65, NG - 0.35)
    ax_ecn.set_ylabel("Tumours (%)", labelpad=1.5)
    ax_ecn.set_title("ecDNA amplicons\nper tumour", fontsize=5.2, pad=9)
    group_axis(ax_ecn, range(NG), width=0.62)
    if amp_n != group_n:
        table_row(ax_ecn, range(NG), [amp_n[g] for g in GROUPS], 0, label="n", shift=STRIP_PT)
    ax_ecn.legend(handles=[Patch(facecolor=str(1 - a * 0.75), label=l) for l, a in shade_levels],
                  loc="lower center", bbox_to_anchor=(0.5, 0.99), ncol=3, **{**small_legend, "borderaxespad": 0.0})

    genes = pd.read_csv(files["amplicon_genes"], sep="\t", dtype=str).fillna("")
    genes["class"] = genes["feature"].map(lambda f: amplicon_class(re.sub(r"_\d+$", "", str(f))))
    driver_genes = set(driver["gene"]) | set(ONCOGENE_ROWS_FIRST)
    genes = genes[genes["patient"].isin(amp_patients) & genes["class"].notna()
                  & ((genes["is_canonical_oncogene"].str.lower() == "true") | genes["gene"].isin(driver_genes))]
    columns = AMPLICON_CLASSES + (["Unresolved"] if (genes["class"] == "Unresolved").any() else [])
    gene_pairs = genes.drop_duplicates(["patient", "gene", "class"])
    order = gene_pairs.drop_duplicates(["patient", "gene"])["gene"].value_counts()
    order = order.iloc[np.lexsort((order.index.to_numpy(str), -order.to_numpy()))]     # ties: alphabetical
    onc_rows = [g for g in ONCOGENE_ROWS_FIRST] + [g for g in order.index if g not in ONCOGENE_ROWS_FIRST]
    onc_rows = onc_rows[:ONCOGENE_MAX_ROWS]
    oncogene_table = []
    # one pair of columns (TERT wild type, TERT mutant) per amplicon class; number = tumours of the group,
    # shade = share of the group's tumours with an AmpliconSuite result
    onc_columns = columns + ["\u2265 2 classes"]
    gene_pairs = gene_pairs.assign(group=gene_pairs["patient"].map(group_of))
    onc_x = {(c, g): c * (NG + 0.35) + g for c in range(len(onc_columns)) for g in range(NG)}
    onc_cells, top_share = {}, 0.0
    for r, gene in enumerate(onc_rows):
        for g, group in enumerate(GROUPS):
            sub = gene_pairs[(gene_pairs["gene"] == gene) & (gene_pairs["group"] == group)]
            per_patient = sub.groupby("patient")["class"].nunique()
            for c, cls in enumerate(onc_columns):
                k = int((per_patient >= 2).sum()) if c == len(columns) else int((sub["class"] == cls).sum())
                share = k / amp_n[group] * 100 if amp_n[group] else 0.0
                onc_cells[(r, c, g)] = (k, share)
                top_share = max(top_share, share)
                oncogene_table.append({"gene": gene, "amplicon_class": cls, "group": group, "tumours": k,
                                       "n_group": amp_n[group], "percent_of_group": share,
                                       "median_gene_CN": float(pd.to_numeric(
                                           sub.loc[sub["class"] == cls, "gene_cn"], errors="coerce").median())
                                       if c < len(columns) and k else np.nan})
    for (r, c, g), (k, share) in onc_cells.items():
        alpha = 0.10 + 0.80 * share / top_share if k and top_share else 0.0
        if k:
            ax_onc.add_patch(Rectangle((onc_x[(c, g)] - 0.48, r - 0.43), 0.96, 0.86, edgecolor="none", facecolor=tuple(
                1 - alpha * (1 - v) for v in mpl.colors.to_rgb(GROUP_COLOURS[GROUPS[g]]))))
        ax_onc.text(onc_x[(c, g)], r, str(k), ha="center", va="center", fontsize=4.0,
                    color="white" if alpha > 0.60 else ("black" if k else "#AAAAAA"))
    ax_onc.set_xlim(-0.6, max(onc_x.values()) + 0.6)
    ax_onc.set_ylim(len(onc_rows) - 0.5, -0.5)
    ax_onc.set_yticks(range(len(onc_rows)))
    ax_onc.set_yticklabels(onc_rows, fontstyle="italic", fontsize=5.0)
    ax_onc.set_xticks([])
    ax_onc.tick_params(length=0, pad=1.5)
    for side in ax_onc.spines.values():
        side.set_visible(False)
    ax_onc.set_title("Oncogenes / drivers on amplicons\n(tumours; shade = % of the group)", fontsize=5.2, pad=2)
    group_ticks(ax_onc, list(onc_x.values()), [GROUPS[g] for (_, g) in onc_x], width=0.96, labels=False)
    for c, cls in enumerate(onc_columns):
        ax_onc.text(c * (NG + 0.35) + MID + 0.3, -points_to_axes(ax_onc, 5.5),
                    cls.replace("Complex non-cyclic", "Complex").replace("\u2265 2 classes", "\u2265 2"),
                    transform=ax_onc.get_xaxis_transform(), ha="right", va="top", fontsize=4.5, rotation=35,
                    rotation_mode="anchor")

    # copy number of the amplicons, by class and TERT group (amplicon level: no test)
    rng = np.random.default_rng(2)
    features["median_cn_value"] = pd.to_numeric(features["median_cn"], errors="coerce")
    features["group"] = features["patient"].map(group_of)
    top = 1.0
    cn_xs, cn_n = [], []
    for c, cls in enumerate(AMPLICON_CLASSES):
        for g, group in enumerate(GROUPS):
            x = c * (NG + 0.6) + g
            values = features.loc[(features["class"] == cls) & features["patient"].isin(amp_patients)
                                  & (features["group"] == group), "median_cn_value"].dropna().to_numpy(float)
            cn_xs.append(x)
            cn_n.append(len(values))
            SUMMARY.append({"panel": "d", "measure": f"{cls}: median copy number of the amplicon", "group": group,
                            "n": len(values), "median": float(np.median(values)) if len(values) else np.nan,
                            "q1": float(np.percentile(values, 25)) if len(values) else np.nan,
                            "q3": float(np.percentile(values, 75)) if len(values) else np.nan})
            if len(values) == 0:
                continue
            top = max(top, values.max())
            ax_cn.scatter(x + rng.uniform(-0.20, 0.20, len(values)), values, s=0.9, color=GROUP_COLOURS[group],
                          alpha=0.32, linewidths=0, zorder=2, rasterized=True)
            box = ax_cn.boxplot([values], positions=[x], widths=0.62, patch_artist=True, showfliers=False, zorder=3,
                                medianprops={"color": "black", "linewidth": 0.75},
                                whiskerprops={"linewidth": 0.45, "color": "#333333"},
                                capprops={"linewidth": 0.0}, boxprops={"linewidth": 0.0})
            box["boxes"][0].set_facecolor(GROUP_COLOURS[group])
            box["boxes"][0].set_alpha(0.85)
    style_axis(ax_cn)
    ax_cn.set_yscale("log")
    ax_cn.set_ylim(1, max(10, top * 1.5))
    ax_cn.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax_cn.yaxis.set_minor_formatter(NullFormatter())
    ax_cn.set_xlim(-0.7, max(cn_xs) + 0.7)
    ax_cn.set_ylabel("Amplicon copy number", labelpad=1.5)
    ax_cn.set_title("Amplification level", fontsize=5.2, pad=2)
    group_ticks(ax_cn, cn_xs, [GROUPS[i % NG] for i in range(len(cn_xs))], width=0.62, labels=False)
    for c, short in enumerate(("ecDNA", "BFB", "Complex", "Linear")):
        ax_cn.text(c * (NG + 0.6) + MID + 0.3, -points_to_axes(ax_cn, 7.2), short,
                   transform=ax_cn.get_xaxis_transform(), ha="right", va="top", fontsize=4.5, rotation=35,
                   rotation_mode="anchor")
    if not sum(amp_n.values()):
        ax_ecn.set_ylim(0, 10)
        ax_amp.text(0.5, 0.5, "no AmpliconSuite result", transform=ax_amp.transAxes, ha="center", va="center",
                    fontsize=5.0, color="#666666")
        notes.append("Panel d is EMPTY: no AmpliconSuite result table was collected.")
    notes.append("Panel d: chromoplexy is not shown because no caller has been run; ecDNA, BFB, complex "
                 "non-cyclic and linear are the classes of AmpliconSuite (AmpliconClassifier)."
                 + ("" if has_shatterseek else " Chromothripsis is NOT shown: no ShatterSeek result in the inputs."))
    if len(features):
        notes.append("AmpliconSuite versions in the tables: " + "; ".join(sorted(set(features["versions"]))))

    # ================================================================ panel e: WGD, ploidy, arms, mutation burden
    row3 = outer[4].subgridspec(1, 2, width_ratios=[0.44, 0.56], wspace=0.17)
    grid_e = row3[0].subgridspec(2, 1, hspace=0.88)
    grid_e1 = grid_e[0].subgridspec(1, 2, wspace=0.50)      # two plots per row (no chromosome Y, no telomeres)
    grid_e2 = grid_e[1].subgridspec(1, 2, wspace=0.50)
    ax_wgd, ax_ploidy = fig.add_subplot(grid_e1[0]), fig.add_subplot(grid_e1[1])
    ax_aneu, ax_tmb = fig.add_subplot(grid_e2[0]), fig.add_subplot(grid_e2[1])
    cn_n = {g: int((evaluable_cn["group"] == g).sum()) for g in GROUPS}
    wgd_counts = {g: (int((evaluable_cn.loc[evaluable_cn["group"] == g, "WGD"] >= 1).sum()), cn_n[g]) for g in GROUPS}
    wgd2 = []
    for group in GROUPS:
        sub = evaluable_cn[evaluable_cn["group"] == group]
        two = int((sub["WGD"] == 2).sum())
        wgd2.append(two)
        SUMMARY.append({"panel": "e", "measure": "WGD, two doublings", "group": group, "n": len(sub), "events": two,
                        "percent": two / len(sub) * 100 if len(sub) else np.nan})
    draw_prevalence(ax_wgd, "e", "WGD (one or two doublings)", wgd_counts, "Tumours with WGD (%)", ymax=100,
                    events_label=None, group_n=group_n,
                    extra_rows=[("WGD = 1", [wgd_counts[g][0] - two for g, two in zip(GROUPS, wgd2)]), ("WGD = 2", wgd2)],
                    flags=(evaluable_cn["WGD"] >= 1).astype(int))
    draw_boxes(ax_ploidy, "e", [("Ploidy", by_group(evaluable_cn, "ploidy"))], "Ploidy", ylim=(1, None))
    ax_ploidy.set_ylim(1, max(6.0, float(evaluable_cn["ploidy"].max()) * 1.08))
    draw_boxes(ax_aneu, "e", [("Aneuploidy score (arms gained or lost)", by_group(evaluable_cn, "aneuploidy_score"))],
               "Arms gained or lost (n of 39)", ylim=(0, 40))
    panel_label(ax_wgd, "e", "Genome doubling, aneuploidy and mutation burden", dx=-24, note=ADJUSTED_NOTE)

    # tumour mutation burden: the profile column "TMB (per Mb)", as read by Figure 2; drawn and modelled as log10
    with_tmb = per_tumour[np.isfinite(per_tumour["TMB"]) & (per_tumour["TMB"] > 0)]
    with_tmb = with_tmb.assign(log10_TMB=np.log10(with_tmb["TMB"]))
    no_tmb = sorted(set(per_tumour.index) - set(with_tmb.index))
    if no_tmb:
        notes.append("WARNING: no mutation burden above 0 (left out of the TMB plot): " + ", ".join(no_tmb))
    tmb_n = {g: int((with_tmb["group"] == g).sum()) for g in GROUPS}
    tmb_low, tmb_high = float(with_tmb["log10_TMB"].min()), float(with_tmb["log10_TMB"].max())
    draw_boxes(ax_tmb, "e", [("Tumour mutation burden (log10 per Mb)", by_group(with_tmb, "log10_TMB"))],
               "Mutation burden\n(mutations per Mb)", ylim=(tmb_low - 0.1, tmb_high + 0.1), show_n=tmb_n != group_n)
    tmb_ticks = [t for t in (0.01, 0.1, 1, 10, 100, 1000) if tmb_low - 0.1 <= np.log10(t) <= tmb_high + 0.1]
    ax_tmb.set_yticks(np.log10(tmb_ticks))
    ax_tmb.set_yticklabels([f"{t:g}" for t in tmb_ticks])
    for g in GROUPS:                          # the summary table also gets the burden itself (not log10)
        values = with_tmb.loc[with_tmb["group"] == g, "TMB"]
        SUMMARY.append({"panel": "e", "measure": "Tumour mutation burden (per Mb)", "group": g, "n": len(values),
                        "median": float(values.median()), "q1": float(values.quantile(0.25)),
                        "q3": float(values.quantile(0.75))})

    # ================================================================ panel f: clustered mutations
    grid_f = row3[1].subgridspec(2, 1, hspace=0.88)
    grid_f1 = grid_f[0].subgridspec(1, 2, width_ratios=[1.0, 1.75], wspace=0.30)
    ax_kprev, ax_kcount = fig.add_subplot(grid_f1[0]), fig.add_subplot(grid_f1[1])
    clustered = pd.read_csv(files["clustered"], sep="\t", dtype={"chrom": str, "patient": str, "cluster": str})
    sbs_total = pd.read_csv(files["sbs_total"], sep="\t").drop_duplicates("patient").set_index("patient")["total_SBS"]
    per_tumour["total_SBS"] = sbs_total.reindex(per_tumour.index)
    for cls in ("kataegis", "omikli"):
        sub = clustered[clustered["class"] == cls]
        per_tumour[f"{cls}_SBS"] = sub.groupby("patient").size().reindex(per_tumour.index).fillna(0)
        per_tumour[f"{cls}_events"] = sub.groupby("patient")["cluster"].nunique().reindex(per_tumour.index).fillna(0)
        per_tumour[f"{cls}_share_of_SBS"] = per_tumour[f"{cls}_SBS"] / per_tumour["total_SBS"]
        signature_table, labels = load_cluster_signatures(cls, files, list(per_tumour.index), notes)
        per_tumour = per_tumour.join(signature_table)
        differ = per_tumour[(per_tumour[f"{cls}_SBS"] - per_tumour[f"{cls}_SBS_matrix"]).abs() > 0.5]
        notes.append(f"{cls}: mutation count of the VCFs and of the SBS96 matrix differ in {len(differ)} tumours"
                     + (": " + ", ".join(differ['patient'][:20]) if len(differ) else "."))
        CLUSTER_SOLUTIONS[cls]["columns"] = labels
        without = per_tumour[per_tumour[f"{cls}_SBS"] == 0]
        notes.append(f"{cls}: {len(without)} tumours have no VCF or no mutation and are counted as none ("
                     + ", ".join(f"{g} {int((without['group'] == g).sum())}" for g in GROUPS) + ").")
    k_counts = {g: (int((per_tumour.loc[per_tumour["group"] == g, "kataegis_events"] > 0).sum()),
                    int((per_tumour["group"] == g).sum())) for g in GROUPS}
    o_counts = {g: (int((per_tumour.loc[per_tumour["group"] == g, "omikli_events"] > 0).sum()),
                    int((per_tumour["group"] == g).sum())) for g in GROUPS}
    xs, cells = [], []
    for m, (label, counts) in enumerate((("Kataegis", k_counts), ("Omikli", o_counts))):
        measure = f"Tumours with {label.lower()}"
        marks = group_tests("f", measure, counts, "binary",
                            flags=(per_tumour[f"{label.lower()}_events"] > 0).astype(int))
        x_of = {}
        for g, group in enumerate(GROUPS):
            x = m * STEP + g
            x_of[group] = x
            k, n = counts[group]
            share = k / n * 100 if n else np.nan
            low, high = (v * 100 for v in exact_ci(k, n))
            row = {"panel": "f", "measure": measure, "group": group, "n": n, "events": k, "percent": share}
            if label == "Kataegis":
                row.update({"ci95_low": low, "ci95_high": high})
            SUMMARY.append(row)
            xs.append(x)
            cells.append(k)
            if n:
                draw_point(ax_kprev, x, share, low, high, GROUP_COLOURS[group])
        ax_kprev.text(m * STEP + MID, -points_to_axes(ax_kprev, 3.7 + STRIP_PT), label, ha="center", va="top",
                      transform=ax_kprev.get_xaxis_transform(), fontsize=5.0)
        if m == 0:
            style_axis(ax_kprev)
            ax_kprev.set_xlim(-0.7, STEP + NG - 0.3)
            ax_kprev.set_ylim(0, 100)
        draw_brackets(ax_kprev, x_of, marks)
    ax_kprev.set_ylabel("Tumours with \u2265 1 event (%)", labelpad=1.5)
    group_axis(ax_kprev, xs)
    draw_boxes(ax_kcount, "f", [("Kataegis events per tumour", by_group(per_tumour, "kataegis_events"),
                                 "Kataegis\nevents"),
                                ("Kataegis SBSs per tumour", by_group(per_tumour, "kataegis_SBS"), "Kataegis\nSBSs"),
                                ("Omikli SBSs per tumour", by_group(per_tumour, "omikli_SBS"), "Omikli\nSBSs")],
               "Count per tumour", count=True)
    group_tests("f", "Omikli events per tumour", by_group(per_tumour, "omikli_events"), "continuous", count=True)
    panel_label(ax_kprev, "f", "Clustered mutagenesis", dx=-27, note=ADJUSTED_NOTE)

    grid_f2 = grid_f[1].subgridspec(1, 3, width_ratios=[1.15, 1.25, 1.25], wspace=0.55)
    ax_share, ax_sig, ax_context = (fig.add_subplot(grid_f2[i]) for i in range(3))
    with_total = per_tumour[np.isfinite(per_tumour["total_SBS"]) & (per_tumour["total_SBS"] > 0)]
    draw_boxes(ax_share, "f", [("Kataegis SBSs, share of all SBSs (%)", by_group(with_total, "kataegis_share_of_SBS"),
                                "Kataegis"),
                               ("Omikli SBSs, share of all SBSs (%)", by_group(with_total, "omikli_share_of_SBS"),
                                "Omikli")],
               "Share of all SBSs\nin clusters (%)", percent=True)
    # signatures: one thin horizontal bar per group, kataegis above omikli
    signature_colours = {"APOBEC": "#8E3B6E", "other": "#CFCFCF"}
    sig_rows = []
    for m, cls in enumerate(("kataegis", "omikli")):
        for g, group in enumerate(GROUPS):
            y = m * (NG + 1) + g
            sub = per_tumour[(per_tumour["group"] == group) & (per_tumour[f"{cls}_SBS_matrix"] > 0)]
            sig_rows.append((y, len(sub)))
            left = 0.0
            total = sub[[f"{cls}_{l}" for l in CLUSTER_SOLUTIONS[cls]["columns"]]].sum().sum()
            for label in CLUSTER_SOLUTIONS[cls]["columns"]:
                share = float(sub[f"{cls}_{label}"].sum() / total * 100) if total > 0 else 0.0
                ax_sig.barh(y, share, left=left, height=0.66, color=signature_colours[label], linewidth=0)
                left += share
                SUMMARY.append({"panel": "f", "measure": f"{cls}: share of the group's clustered SBSs, {label}",
                                "group": group, "n": len(sub), "events": float(sub[f"{cls}_{label}"].sum()),
                                "percent": share})
            ax_sig.add_patch(Rectangle((-5.2, y - 0.33), 3.0, 0.66, facecolor=GROUP_COLOURS[group], edgecolor="none",
                                       clip_on=False))
            ax_sig.text(-6.6, y, GROUP_AXIS_LABEL[group], ha="right", va="center", fontsize=4.2, color="#222222",
                        clip_on=False)
            ax_sig.text(101.5, y, str(len(sub)), ha="left", va="center", fontsize=4.2, color="#222222", clip_on=False)
        ax_sig.text(-33.0, m * (NG + 1) + MID, cls.capitalize(), ha="right", va="center", rotation=90, fontsize=5.0)
        apobec_columns = [f"{cls}_{l}" for l in CLUSTER_SOLUTIONS[cls]["columns"] if l != "other"]
        fraction = per_tumour[apobec_columns].sum(axis=1) / per_tumour[f"{cls}_SBS_matrix"].where(
            per_tumour[f"{cls}_SBS_matrix"] >= CLUSTER_SOLUTIONS[cls]["cutoff"])
        group_tests("f", f"{cls}: APOBEC share of a tumour's clustered SBSs (tumours of the extraction only)",
                    {g: fraction[per_tumour["group"] == g] for g in GROUPS}, "continuous", percent=True)
    ax_sig.set_xlim(0, 100)
    ax_sig.set_ylim(2 * NG + 0.7, -0.7)
    ax_sig.set_yticks([])
    ax_sig.set_xticks([0, 50, 100])
    ax_sig.tick_params(axis="both", length=2.0, width=0.45, pad=1.5)
    for side in ("top", "right", "left"):
        ax_sig.spines[side].set_visible(False)
    ax_sig.set_xlabel("Clustered SBSs by signature (%)", labelpad=1.5)
    ax_sig.text(101.5, -0.95, "n", ha="left", va="center", fontsize=4.2, color="#222222", clip_on=False)
    ax_sig.legend(handles=[Patch(facecolor=signature_colours["APOBEC"], label="APOBEC"),
                           Patch(facecolor=signature_colours["other"], label="Other")],
                  loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, **{**small_legend, "labelspacing": 0.15})

    cluster_events, context = analyse_cluster_context(clustered, sv, features, segments_by_patient)
    context["group"] = context["patient"].map(group_of)
    kat = context[(context["class"] == "kataegis") & context["patient"].isin(sv_patients)]
    from scipy import stats as _stats2
    xs, context_top = [], 0.0
    for m, (label, observed_col, expected_col, restrict) in enumerate(
            (("\u2264 10 kb from an SV breakpoint", "events_near_SV", "expected_share_near_SV", None),
             ("inside an ecDNA interval", "events_in_ecDNA", "expected_share_in_ecDNA", "has_ecDNA"))):
        short_label = ("Near an SV\n(\u2264 10 kb)", "In ecDNA\ninterval")[m]
        for g, group in enumerate(GROUPS):
            x = m * (NG + 0.8) + g
            sub = kat[kat["group"] == group]
            if restrict:
                sub = sub[sub[restrict] == True]                       # noqa: E712
            sub = sub[np.isfinite(sub[expected_col])]
            n_events = int(sub["events"].sum())
            observed = int(sub[observed_col].sum())
            expected = float((sub["events"] * sub[expected_col]).sum())
            obs_share = observed / n_events * 100 if n_events else np.nan
            exp_share = expected / n_events * 100 if n_events else np.nan
            p = np.nan
            if n_events and expected > 0:
                share_expected = min(1.0, expected / n_events)
                if hasattr(_stats2, "binomtest"):
                    p = float(_stats2.binomtest(observed, n_events, share_expected).pvalue)
                else:                                   # SciPy older than 1.7
                    p = float(_stats2.binom_test(observed, n_events, share_expected))
            low, high = (v * 100 for v in exact_ci(observed, n_events))
            SUMMARY.append({"panel": "f", "measure": f"kataegis events {label}",
                            "group": group, "n": n_events, "events": observed, "percent": obs_share,
                            "ci95_low": low, "ci95_high": high, "expected_percent": exp_share,
                            "tumours": len(sub)})
            STATS.append({"panel": "f", "measure": f"kataegis events {label}", "kind": "events", "scale": "share",
                          "model": "observed vs expected from the copy-number-weighted genome: binomial "
                                   "(approximate: pooled expected share)",
                          "term": f"inside {group}", "n": n_events,
                          "estimate": obs_share / exp_share if exp_share and exp_share > 0 else np.nan,
                          "estimate_is": "observed / expected", "p": p,
                          "note": f"observed {observed}/{n_events}; expected {expected:.1f}"})
            xs.append(x)
            if not n_events:
                continue
            draw_point(ax_context, x, obs_share, low, high, GROUP_COLOURS[group])
            context_top = max(context_top, high, exp_share)
            ax_context.plot([x - 0.36, x + 0.36], [exp_share, exp_share], color="black", linewidth=0.8, zorder=4)
        ax_context.text(m * (NG + 0.8) + MID, -points_to_axes(ax_context, 3.5 + STRIP_PT), short_label, ha="center", va="top",
                        transform=ax_context.get_xaxis_transform(), fontsize=4.8)
    style_axis(ax_context)
    ax_context.set_xlim(-0.7, NG + 0.8 + NG - 0.3)
    ax_context.set_ylim(0, max(10.0, min(105.0, context_top * 1.12)))
    ax_context.set_ylabel("Kataegis events (%)", labelpad=1.5)
    group_axis(ax_context, xs)
    ax_context.legend(handles=[Line2D([0], [0], color="black", linewidth=0.8, label="expected")],
                      loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False, fontsize=4.4, handlelength=1.2,
                      borderaxespad=0.1)

    # ================================================================ panel g: TERT effect inside each cohort
    tests = pd.DataFrame(STATS)
    main_rows = tests["model"] == MAIN_MODEL
    if not final:                             # first pass: q over all measures, for the stars of the second
        Q_VALUES.clear()
        for row, q in zip(tests[main_rows].itertuples(), benjamini_hochberg(tests.loc[main_rows, "p"])):
            Q_VALUES[(row.panel, row.measure)] = float(q)
        plt.close(fig)
        return 0
    tests["q_BH"] = [Q_VALUES.get((r.panel, r.measure), np.nan) if r.model == MAIN_MODEL else np.nan
                     for r in tests.itertuples()]
    slot = outer[6].get_position(fig)       # left: names of the measures; right: key and star thresholds
    FOREST_LABELS, FOREST_WIDTH, FOREST_GAP = 0.105, 0.27, 0.125
    forest_models = [(c, f"within {c}: Figure 2 covariates", COHORT_COLOURS[c], "o") for c in COHORTS]
    forest_models.append(("All cohorts", MAIN_MODEL, "black", "D"))
    offsets = np.linspace(-0.30, 0.30, len(forest_models))
    forest_axes = []
    for i, (measures, kind, xlabel, title) in enumerate((
            (FOREST_CONTINUOUS, "continuous", "Adjusted difference, $\mathcal{TERT}$ mutant \u2212 wild type (SD)",
             "Counts and continuous measures"),
            (FOREST_BINARY, "binary", "Adjusted odds ratio, $\mathcal{TERT}$ mutant / wild type", "Yes / no measures"))):
        ax = fig.add_axes([slot.x0 + FOREST_LABELS + i * (FOREST_WIDTH + FOREST_GAP), slot.y0, FOREST_WIDTH,
                           slot.height])
        forest_axes.append(ax)
        limit = 1.0 if kind == "continuous" else 3.0
        drawn = []
        for r, (measure, label) in enumerate(measures):
            rows = tests[tests["measure"] == measure]
            if rows.empty:
                notes.append(f"WARNING: panel g: no test named {measure!r}; the row is empty.")
            for (name, model, colour, marker), dy in zip(forest_models, offsets):
                row = rows[rows["model"] == model]
                if row.empty or not np.isfinite(row["estimate"].iloc[0]):
                    continue
                row = row.iloc[0]
                if kind == "continuous":
                    centre, se = row["standardised_estimate"], row["standardised_se"]
                else:
                    centre, se = row["estimate"] / np.log(2), row["se"] / np.log(2)
                drawn.append((r + dy, centre, centre - 1.959964 * se, centre + 1.959964 * se, colour, marker))
                limit = max(limit, min(abs(centre) * 1.15, 6.0))
            q = rows.loc[rows["model"] == MAIN_MODEL, "q_BH"]
            if len(q) and stars(float(q.iloc[0])):
                ax.text(1.01, r + offsets[-1], stars(float(q.iloc[0])), transform=ax.get_yaxis_transform(),
                        ha="left", va="center", fontsize=5.6, clip_on=False)
        limit = float(np.ceil(limit * 2) / 2)
        for y, centre, low, high, colour, marker in drawn:      # intervals are cut at the axis limits
            ax.plot([max(low, -limit), min(high, limit)], [y, y], color=colour, linewidth=0.7, zorder=2,
                    solid_capstyle="butt")
            if high > limit:                                    # the interval runs past the axis (arrow inside the plot)
                ax.plot([limit * 0.975], [y], marker=">", markersize=2.4, color=colour, linestyle="none", zorder=3)
            if low < -limit:
                ax.plot([-limit * 0.975], [y], marker="<", markersize=2.4, color=colour, linestyle="none", zorder=3)
            if abs(centre) <= limit:
                ax.scatter([centre], [y], s=9 if marker == "D" else 7, marker=marker, color=colour, linewidths=0,
                           zorder=3)
        ax.axvline(0, color="#888888", linewidth=0.4, linestyle=(0, (3, 2)), zorder=1)
        ax.set_xlim(-limit, limit)
        ax.set_ylim(len(measures) - 0.5, -0.5)
        ax.set_yticks(range(len(measures)))
        ax.set_yticklabels([label for _, label in measures], fontsize=5.0)
        if kind == "binary":
            ticks = [t for t in (-6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6) if abs(t) <= limit]
            ax.set_xticks(ticks)
            ax.set_xticklabels([f"{2.0 ** t:g}" for t in ticks])
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.tick_params(axis="both", length=2.0, width=0.45, pad=1.5)
        ax.tick_params(axis="y", length=0)
        for r in range(1, len(measures)):
            ax.axhline(r - 0.5, color="#EEEEEE", linewidth=0.4, zorder=0)
        ax.set_xlabel(xlabel, labelpad=1.5)
        ax.set_title(title, fontsize=5.2, pad=2)
    forest_axes[1].legend(
        handles=[Line2D([0], [0], color=colour, marker=marker, markersize=3.0, linewidth=0.8, label=(
            name))
                 for name, _, colour, marker in forest_models],
        loc="upper left", bbox_to_anchor=(1.13, 1.0), ncol=1, frameon=False, fontsize=5.2, handlelength=1.6,
        labelspacing=0.55, handletextpad=0.6, borderaxespad=0.0)
    forest_axes[1].text(1.13, 0.71, "* q < 0.05\n** q < 0.01\n*** q < 0.001", transform=forest_axes[1].transAxes,
                        ha="left", va="top", fontsize=5.2, color="#222222", linespacing=1.5, clip_on=False)
    main_figure = os.environ.get("OSCC_NO_PANEL_LETTERS") == "1"
    panel_label(forest_axes[0], "g", "" if main_figure else "$\mathcal{TERT}$ mutant against wild type inside each cohort",
                dx=-24 - 0.105 * FIGURE_WIDTH_IN * 72, dy=9 + (NOTE_LINE_PT if main_figure else 0),
                note=None if main_figure else ADJUSTED_NOTE_G)
    if main_figure:                 # the note over each of the two plots (Figure 5d and 5e), on two lines; the title is in the legend
        for forest_ax, right in zip(forest_axes, (1.0, 1.40)):
            forest_ax.annotate(ADJUSTED_NOTE_G.replace("alcohol, ", "alcohol,\n"), xy=(right, 1), xycoords="axes fraction",
                               xytext=(0, 9 + 1.4), textcoords="offset points", fontsize=5.0, style="italic", ha="right",
                               va="bottom", linespacing=1.05, annotation_clip=False)

    # ---------------------------------------------------------------- output
    fig.savefig(out / "Figure3_TERT.pdf", dpi=600)
    fig.savefig(out / "Figure3_TERT.png", dpi=450)
    plt.close(fig)

    # cohort effect (TW against TCGA and Mutographs) without and with TERT status in the model
    effect = []
    for (panel, measure), rows in tests.groupby(["panel", "measure"], sort=False):
        without = rows[rows["model"] == "cohort effect, Figure 2 covariates, without TERT"]
        with_ = rows[rows["model"] == "cohort effect, Figure 2 covariates, with TERT"]
        tert_row = rows[rows["model"] == MAIN_MODEL]
        if without.empty or with_.empty:
            continue
        a, b = float(without["estimate"].iloc[0]), float(with_["estimate"].iloc[0])
        effect.append({"panel": panel, "measure": measure, "kind": rows["kind"].iloc[0], "scale": rows["scale"].iloc[0],
                       "estimate_is": without["estimate_is"].iloc[0], "n": int(without["n"].iloc[0]),
                       "TW_estimate_without_TERT": a, "TW_p_without_TERT": float(without["p"].iloc[0]),
                       "TW_estimate_with_TERT": b, "TW_p_with_TERT": float(with_["p"].iloc[0]),
                       "percent_of_TW_effect_removed_by_TERT": (1 - b / a) * 100 if np.isfinite(a) and a != 0 else np.nan,
                       "TERT_estimate_with_cohort": float(tert_row["estimate"].iloc[0]) if len(tert_row) else np.nan,
                       "TERT_p_with_cohort": float(tert_row["p"].iloc[0]) if len(tert_row) else np.nan,
                       "TERT_q_BH": float(tert_row["q_BH"].iloc[0]) if len(tert_row) else np.nan})
    first = ["panel", "measure", "kind", "scale", "model", "term", "n", "mutant", "wild_type", "estimate", "se",
             "ci95_low", "ci95_high", "estimate_is", "odds_ratio", "standardised_estimate", "standardised_se",
             "p", "q_BH", "sparse_data", "model_terms", "dropped_missing_covariate", "note"]
    tests = tests[[c for c in first if c in tests.columns] + [c for c in tests.columns if c not in first]]
    n_main = int(main_rows.sum())
    n_sig = int((tests["q_BH"] < Q_SHOWN).sum())
    failed = tests[main_rows.to_numpy() & ~np.isfinite(tests["p"])]
    notes.append(f"Main model ({MAIN_MODEL}): {n_main} measures, {n_sig} with q < {Q_SHOWN:g} "
                 f"(Benjamini-Hochberg over the {int(np.isfinite(tests.loc[main_rows.to_numpy(), 'p']).sum())} "
                 "measures with a P value): "
                 + ("; ".join(f"{r.measure} (q = {r.q_BH:.2g})" for r in tests[tests["q_BH"] < Q_SHOWN].itertuples())
                    or "none") + ".")
    if len(failed):
        notes.append("Main model without a P value: " + "; ".join(f"{r.measure} ({r.note})" for r in failed.itertuples()))

    per_tumour.to_csv(out / "Figure3_TERT_per_tumour.tsv", sep="\t", index=False)
    pd.DataFrame(SUMMARY).to_csv(out / "Figure3_TERT_group_summary.tsv", sep="\t", index=False)
    tests.to_csv(out / "Figure3_TERT_tests.tsv", sep="\t", index=False)
    pd.DataFrame(effect).to_csv(out / "Figure3_TERT_cohort_effect_with_and_without_TERT.tsv", sep="\t", index=False)
    pd.DataFrame(STATS_A).to_csv(out / "Figure3_TERT_panel_a_tests.tsv", sep="\t", index=False)
    pd.DataFrame(arm_frequency).to_csv(out / "Figure3_TERT_arm_frequencies.tsv", sep="\t", index=False)
    loci.to_csv(out / "Figure3_TERT_focal_loci_per_tumour.tsv", sep="\t", index=False)
    gistic_table.to_csv(out / "Figure3_TERT_gistic_pooled_peaks.tsv", sep="\t", index=False)
    peak_calls.assign(group=peak_calls["patient"].map(group_of)).to_csv(out / "Figure3_TERT_peak_calls_per_tumour.tsv", sep="\t", index=False)
    pd.DataFrame(oncogene_table).to_csv(out / "Figure3_TERT_amplicon_oncogenes.tsv", sep="\t", index=False)
    context.to_csv(out / "Figure3_TERT_cluster_context_per_tumour.tsv", sep="\t", index=False)
    (out / "Figure3_TERT_notes.txt").write_text("\n".join(notes) + "\n")
    (out / "Figure3_TERT_definitions.md").write_text(definitions_text())
    (out / "Figure3_TERT_legend.txt").write_text(legend_text(all_patients, patients, len(evaluable_cn)))
    print("\nNotes (also in out/Figure3_TERT_notes.txt):")
    for note in notes:
        print("  - " + note)
    print(f"\nWritten to {out}:")
    for path in sorted(out.iterdir()):
        if path.name.startswith("Figure3_TERT"):
            print(f"  {path.name}")
    return 0


def definitions_text() -> str:
    loci = "\n".join(f"| {name} | chr{chrom}:{start:,}-{end:,} | {'deletion' if d == 'del' else 'amplification'} | "
                     f"{LOCUS_INFO[name]['peak'] or '-'} | {LOCUS_INFO[name]['q']:.1e} | {LOCUS_INFO[name]['how']} |"
                     for name, chrom, start, end, d in LOCI)
    return f"""# Figure 3 by TERT promoter status: definitions used by make_figure3_TERT.py

Written by the script at each run, from its SETTINGS block. Items marked **proposal** were chosen
while building the figure.

## Groups
- Two groups in panels b-g: {TERT_GROUPS[1]} and {TERT_GROUPS[0]}, from TERT_calls_per_tumour.tsv
  (TERT_promoter/tert_promoter.py): status mutant or wild type at C228T / C250T with enough power, the
  callable tumours of Figure 3a. Tumours with status uncertain or not evaluable, and mutant calls
  without power, are left out of panels b-g (listed in Figure3_TERT_notes.txt).
- Panel a is the panel a of Figure 3, unchanged: the four cohort groups ({", ".join(COHORT_GROUPS)}),
  Fisher's exact test of every pair of cohort groups, Holm-adjusted over the six pairs.
- {", ".join(sorted(EXCLUDED_PATIENTS))} is never used.

## Tests of panels b-g
- One model per measure, {TERT_GROUPS[1]} against {TERT_GROUPS[0]} (reference).
- Yes / no measures: Firth logistic regression; P from the penalised likelihood-ratio test, interval
  from the penalised information matrix (Wald), as in ED2-F. Counts and continuous measures: linear
  model on the plotted scale (log10(value + 1) for counts, log10 for the mutation burden, % for shares).
- Covariates of the main model: cohort (TW, TCGA, Mutographs) and the covariates of the Figure 2
  models, coded as there: age and purity (standardised), sex, smoking (never / ever), alcohol
  (never / ever), primary site (others / buccal / tongue), stage (early / late). A covariate column is
  left out of a model only if the design matrix would lose full rank (written in the note column).
  Tumours without a covariate are left out of the adjusted models. Tumour coverage, WGD, ploidy and
  mutation burden are not covariates. Betel quid is not a covariate; chewers and never-chewers of TW
  are one cohort in the models.
- Stars: Benjamini-Hochberg q over all measures of panels b-g that have a main model
  (* q < 0.05, ** q < 0.01, *** q < 0.001).
- Figure3_TERT_tests.tsv also holds, for every measure: the plain test (Mann-Whitney U or Fisher's
  exact), the same model without cohort, the model inside each cohort (no cohort term; panel g), and
  the coefficient of TW against TCGA and Mutographs without and with TERT status in the model
  (side by side in Figure3_TERT_cohort_effect_with_and_without_TERT.tsv).
- Panel g: the TERT coefficient of the model inside each cohort and of the main model. Continuous
  measures: coefficient divided by the SD of the measure (plotted scale) over the tumours of the main
  model. Yes / no measures: odds ratio. Lines: Wald 95% interval, cut at the axis limits.
- These are associations: a model cannot say whether a TERT mutation leads to a quieter genome or a
  quieter genome favours TERT activation. TW has few TERT wild-type tumours, so the estimate inside TW
  is imprecise.
- The comparison of kataegis events with the expected share (panel f) is done inside each TERT group,
  as in Figure 3.

## Copy number (ASCAT segments, chromosomes 1-22)
- LOH: nMinor = 0. LOH burden (pLOH): share of the covered autosomal bases at nMinor = 0.
- Ploidy: the Ploidy column of the profile, the value Figure 2 uses.
  The length-weighted mean total copy number of the segments is in the per-tumour table as
  `ploidy_from_segments`, for comparison only.
- WGD: computed, not read. Two doublings if ploidy > -2.5 x pLOH + 5; otherwise one if
  ploidy > -1.5 x pLOH + 3; otherwise none, with the profile ploidy and the pLOH of the segments.
  Baseline total copy number: 2, 4 or 8. No WGD column is read. Figure2/oscc_driver_status.py
  computes WGD the same way (compute_wgd); the Ploidy and WGD columns of its status tables are
  compared with the values here and any difference is a WARNING in Figure3_TERT_notes.txt.
  A tumour needs ASCAT segments over >= {WGD_MINIMUM_AUTOSOMAL_COVERAGE:.0%} of the autosomes.
- FGA (**proposal**): share of the covered autosomal bases whose total copy number differs
  from the WGD baseline. Copy-neutral LOH is therefore not in FGA; it is in the LOH burden.
  The earlier "genome aberration" (anything but nMajor = nMinor = baseline / 2) is kept in the
  per-tumour table as `genome_aberration_existing_definition`.
- LOH classes in the per-tumour table: copy-neutral (total = baseline), deletion-associated
  (0 < total < baseline), with gain (total > baseline); homozygous deletion (total = 0) is its
  own class and is not counted as LOH class.
- Chromosome X is not part of FGA, LOH burden, ploidy or WGD.
- Arm call: an arm is evaluable if ASCAT covers >= {ARM_MINIMUM_COVERAGE:.0%} of it; gain, loss or LOH
  is called if >= {ARM_EVENT_FRACTION:.0%} of the covered arm is above the baseline, below the baseline, or
  at nMinor = 0. Short arms of 13, 14, 15, 21, 22 are not called (39 arms).
- Aneuploidy score: number of evaluable arms with a gain or a loss call (0-39).
- Loci (GRCh38):

| Locus | Interval (wide peak of the pooled GISTIC2 run) | Direction shown | Pooled peak | q | Choice |
|---|---|---|---|---|---|
{loci}

  For a deletion locus the segment with the lowest total copy number that touches the interval
  is used; for an amplification locus the highest. Homozygous deletion: total = 0.
  Amplification: total > 2 x ploidy + 1 (rule of Figure 2). Otherwise loss / gain relative to the
  WGD baseline, by extent (**proposal**, cut-offs of the FAT1 audit): arm-level if >= {ARM_EVENT_FRACTION:.0%} of the
  arm is in that state; focal if the run of adjacent segments in that state is < {FOCAL_MAX_BP / 1e6:g} Mb;
  sub-arm otherwise.
- Allelic state at a locus (tables only; independent of the extent): from total and minor copy number
  of the same segment: homozygous deletion (total 0), LOH with loss, copy-neutral LOH, LOH with gain
  (minor 0 and total below, at, above the baseline), heterozygous (minor > 0). Columns
  minor_CN_at_locus and allelic_state of Figure3_TERT_focal_loci_per_tumour.tsv; counts by group in
  Figure3_TERT_group_summary.tsv.
- Common region set: the interval of a locus is the wide peak of the pooled GISTIC2 run (all tumours
  of the three cohorts in one run; GISTIC2/run_gistic_pooled_interactive.sh) that overlaps the gene. If
  the gene is outside every wide peak, the peak whose region holds the gene is used and the locus is
  named by the band of that peak, with the gene in brackets. The same interval is used for both
  groups. The intervals are wider than the coding sequence, so homozygous deletions at CDKN2A are a
  few more than in Figure 2, which counts coding bases. The call at the gene span alone is kept in
  the column event_at_gene_span of Figure3_TERT_focal_loci_per_tumour.tsv.
- GISTIC track of panel b (**proposal**): q value of the pooled run (scores.gistic), amplifications up
  and deletions down, in full colour where q < {GISTIC_Q:g}. The height is the square root of -log10(q), so
  that the weaker peaks stay visible next to CDKN2A and 11q13.3; the axis is labelled in q. It is drawn on the axis of the arm heat map: one column
  per arm, all columns of the same width, so the genomic scale differs between arms; the short
  arms of 13, 14, 15, 21 and 22 are not drawn. GISTIC2 centres every tumour on its own median
  copy number, which is not the same baseline as the genome-doubling baseline (2, 4, 8) of the heat
  map and of the locus bars. Cohort-specific GISTIC profiles are not in the main figure
  (Extended Data). All pooled peaks with the counts by group: Figure3_TERT_gistic_pooled_peaks.tsv.

## Structural variants (Delly 1.7.2, somatic, PASS)
- One Delly record = one junction = one SV event; an event has two breakends (an insertion one).
  The per-tumour table gives both counts. A simple inversion can appear as two records.
- Classes: DEL, DUP (tandem duplication), INV, BND (inter-chromosomal translocation), INS.
  Size = END - POS for DEL, DUP, INV. Complex events are not resolved into one event.
- Driver disruption: SV entries of the Figure 2 driver status tables with class
  {", ".join(sorted(DRIVER_DISRUPTING_SV))} and a PRECISE breakpoint. Whole-gene inversions and
  duplications are not counted. Genes shown: >= {DRIVER_SV_MIN_TUMOURS} tumours, at most {DRIVER_SV_MAX_GENES}.

## Amplicons (AmpliconSuite / AmpliconClassifier)
- A tumour is evaluable if its AmpliconSuite folder exists and the run finished. A finished run
  without a result table is counted as no amplicon and is listed in inputs/collect_report.txt;
  a folder without a result table whose finish flag is absent or reports a failure is reported as
  missing and the tumour is not evaluable.
- Classes: ecDNA, BFB, complex non-cyclic, linear. They can co-occur in a tumour; the prevalences
  are not exclusive. Inference from WGS, not a physical validation.
- "events" under the panel: number of amplicons of the class in the group (a tumour can have several).

## Chromothripsis (ShatterSeek)
- {RUN_INFO["shatterseek"]} (genome hg38) on the Delly PASS records of this figure (chromosomes 1-22 and X,
  insertions left out) and the total copy number of the ASCAT segments (equal neighbours merged):
  ShatterSeek/run_shatterseek.R. A tumour is evaluable if it has Delly calls and ASCAT copy number.
- Confidence classes of the ShatterSeek tutorial ("Recommended cut-off values"), per chromosome:
  high confidence = (>= 6 interleaved intrachromosomal SVs, >= 7 contiguous segments oscillating
  between 2 copy-number states, fragment joins test, and chromosomal enrichment or exponential
  distribution of breakpoints test) or (>= 3 interleaved intrachromosomal and >= 4 interchromosomal
  SVs, >= 7 oscillating segments, fragment joins test); low confidence = >= 6 interleaved
  intrachromosomal SVs, 4 to 6 oscillating segments, fragment joins test, and enrichment or
  exponential test. The tutorial gives no P cut-off: fragment joins P > 0.05, the other two
  P < 0.05, without correction over chromosomes (**our choice**).
- Panel d shows tumours with at least one {CHROMOTHRIPSIS_SHOWN} chromosome; "events" = called
  chromosomes at that level (chromosomes linked by translocations are counted one by one). Low
  confidence is in Figure3_TERT_group_summary.tsv, Figure3_TERT_per_tumour.tsv and the Extended Data.
- The calls have not been curated by eye (the tutorial advises it). Inference from WGS.
- Chromothripsis and the amplicon classes can co-occur in a tumour; nothing is summed over classes.
- Chromoplexy: not shown, no caller has been run.

## Tumour mutation burden
- The profile column "TMB (per Mb)", as read by Figure 2 (inputs/figure2_covariates.tsv); drawn and
  modelled as log10.

## Clustered mutations (SigProfilerClusters)
- A tumour without a kataegis (omikli) VCF has no kataegis (omikli).
- Event = one `groupNumber` of a tumour. Share of all SBSs = clustered SBSs / total SBSs of the
  tumour (SBS96 matrix of all 343 tumours).
- Signatures: the chosen solutions, 3 signatures for kataegis (SBS96A, the APOBEC3A-like
  signature, + SBS96B, the APOBEC3B-like one, = APOBEC; shown as one class here) and 6 for omikli
  (SBS96A + SBS96B = APOBEC). Tumours of the extraction (>= {CLUSTER_SOLUTIONS['kataegis']['cutoff']} kataegis,
  >= {CLUSTER_SOLUTIONS['omikli']['cutoff']} omikli mutations) use the activities of the solution; the others are fitted to the
  same signatures (method of germline_deletion_kataegis.py).
- SV breakpoints (**proposal**): a kataegis event is near an SV if its midpoint is within
  {SV_NEAR_BP / 1000:g} kb of a Delly breakpoint of the same tumour. ecDNA: midpoint inside an ecDNA interval
  of the same tumour (tumours with ecDNA only). Expected share: the share of the tumour's genome,
  weighted by ASCAT total copy number (chr1-22 and X), that lies within {SV_NEAR_BP / 1000:g} kb of a breakpoint
  or inside the ecDNA intervals. This accounts for callable sequence and local copy number, not
  for local mutation density. Overlap does not show that the mutations arose on ecDNA.
"""


def legend_text(all_patients, patients, n_cn) -> str:
    sizes = ", ".join(f"{g} n = {int((patients['group'] == g).sum())}" for g in TERT_GROUPS)
    loci_names = ", ".join(name for name, *_ in LOCI)
    return f"""Figure 3 by TERT promoter status (exploratory) | Genomes of TERT promoter mutant and wild-type OSCC.
Groups of panels b-g: {sizes} (C228T or C250T; callable tumours of panel a; {len(all_patients) - len(patients)}
of {len(all_patients)} tumours are not callable and are left out). WT, TERT wild type; Mutant, TERT mutant.
Points: prevalence with exact 95% CI. Boxes: median and quartiles, whiskers to 1.5 x the interquartile
range, dots = tumours. Numbers under an axis are counts of tumours (or events); a row of n is given where
the denominator is not the group size.
Stars: TERT mutant against wild type in a model with cohort, age, sex, purity, smoking, alcohol, primary
site and stage (Firth logistic regression for prevalences, linear model on the plotted scale for
distributions); Benjamini-Hochberg q over all measures (* < 0.05, ** < 0.01, *** < 0.001).
a, As Figure 3a (all {len(all_patients)} tumours, by cohort group): TERT promoter hotspots C228T and C250T,
and prevalence among callable tumours (stars: Fisher's exact test of every pair of groups, Holm-adjusted over the six pairs).
b, Chromosome-arm gain, loss and LOH (% of {n_cn} tumours with ASCAT copy number; baseline adjusted for
genome doubling); q value of the pooled GISTIC2 run of all tumours; fraction of the genome altered; LOH
burden; events at the pooled GISTIC peaks {loci_names} by extent (stars: homozygous deletion or
amplification).
c, Somatic structural variants (Delly, PASS): events per tumour, all and by class, mean composition,
size distributions, and tumours with a coding-sequence-disrupting SV in a driver gene.
d, Chromothripsis (ShatterSeek, {CHROMOTHRIPSIS_SHOWN} calls) and AmpliconSuite amplicon classes: tumours
with at least one; ecDNA amplicons per tumour; oncogenes and drivers on amplicons by class and TERT
group (number of tumours; shade: % of the group); amplicon copy number by class and TERT group (not tested).
e, Whole-genome doubling, ploidy, chromosome arms gained or lost and tumour mutation burden.
f, Kataegis and omikli: tumours with at least one event, events and clustered SBSs per tumour, share of
all SBSs, signature composition, and kataegis events near SV breakpoints or inside ecDNA intervals
against the share expected from the copy-number-weighted genome (black line).
g, TERT mutant against wild type inside each cohort (same model without the cohort term) and over all
cohorts (black diamonds; the model of the stars). Left: difference in units of the SD of the measure.
Right: odds ratio. Lines: 95% CI, cut at the axis limits.
Definitions: Figure3_TERT_definitions.md. Numbers: Figure3_TERT_group_summary.tsv. Tests:
Figure3_TERT_tests.tsv and Figure3_TERT_cohort_effect_with_and_without_TERT.tsv.
"""


def main() -> int:
    import contextlib
    import io
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--allow-missing", action="store_true",
                        help="go on although expected Figure 3 files were not found")
    parser.add_argument("--inputs-dir", default=str(INPUTS_DIR), help="folder of the Figure 3 tables (read only)")
    parser.add_argument("--out-dir", default=str(OUT_DIR), help="folder of the figure and its tables")
    args = parser.parse_args()
    # first pass: every test, to get the q values of the stars (its messages are not printed twice)
    with contextlib.redirect_stdout(io.StringIO()):
        code = step_figure(args, final=False)
    if code:
        return code
    return step_figure(args, final=True)


if __name__ == "__main__":
    sys.exit(main())
