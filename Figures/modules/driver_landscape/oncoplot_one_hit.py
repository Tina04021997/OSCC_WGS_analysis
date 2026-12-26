#!/usr/bin/env python3
r"""OSCC one-hit gene-alteration oncoplot (TW, TCGA, Mutographs).

Companion to oncoplot_TSG_oncogene_seperated_ver.py. The primary
gene-alteration frequencies do not require two hits: a tumour suppressor is
"altered" when it carries at least one somatic hit, and an oncogene keeps its
gene-appropriate activation criteria. Biallelic (inferred two-hit)
inactivation is shown separately; LOH alone is not a hit and is kept as a
table column. Layout, fonts, tracks, legends and the
panel b cohort tests are those of the oncoplot (its make_figure function is
reused with targeted edits, and its helpers are imported from the module).

One hit per gene (inputs: oscc_driver_status.py status tables)
-------------------------------------------------------------
Tumour suppressors - altered if >= 1 of
    Truncating        stop-gained, frameshift, canonical splice site,
                      start-loss                  ({gene}_protein_altering)
    Missense          missense                    ({gene}_protein_altering)
    In-frame / other  in-frame indel, protein-altering, stop-loss
    HomDel            nMajor = nMinor = 0 over the whole CDS    ({gene}_CN)
    HomDel (partial)  nMajor = nMinor = 0 over part of the CDS (own category;
                      status tables without {gene}_definitions: one
                      HomDel category, any CDS base)
    Coding SV         strict CDS-disrupting SV (PRECISE)        ({gene}_SV);
                      deletions or inversions enclosing the whole gene are
                      not counted (copy loss is shown as LOH / HomDel)
  Protein-altering mutations are judged on the preferred driver transcript
  (requires a status table from the driver-script version that writes
  {gene}_protein_altering).
Oncogenes - activated if >= 1 of (unchanged from the two-hit figure)
    Hotspot mutation  Cancer Hotspots v2 / curated activating   ({gene}_mutation)
    Amplification     all CDS total CN > 2 x ploidy + 1          ({gene}_CN)
A cell with >= 2 different hit types is "Multiple".

Shown separately (tumour suppressors)
    LOH        any CDS base with nMinor = 0 (includes HomDel). Not a hit and
               not drawn by default (it is displayed in Figure 3); it stays
               in the tables ({gene}_LOH, LOH columns of
               the frequency and summary tables). --loh-style and
               --panel-b-loh draw it (grey cell background or line in
               panel a, grey diamond in panel b).
    Biallelic  inferred two-hit inactivation ({gene}_inactivated == 1, using
               the driver-grade qualifying-mutation definition): the
               biallelic_only figure, coloured by the primary mechanism.

Composite calls (rules in oscc_driver_status.py, header
"Composite calls")
    One primary mechanism per call: HomDel (whole gene, standalone), HomDel
    (partial), Loss + Mutation (nMinor = 0 at the mutation position), Loss +
    CDS-disrupting SV (independent events), germline combinations. The status
    tables also give the call under each loss definition ({gene}_definitions:
    locus = primary, anyCDS, CDS50, CDS100, locus_whole_homdel_only,
    locus_no_boundary_SV), the call of the original rule
    ({gene}_status_original_rule) and a confidence label ({gene}_confidence:
    OBSERVED / CONFIRMED / INFERRED / UNCERTAIN; it never changes a call).
    Status tables without {gene}_definitions are read with the original rule;
    the composite-call tables are then not written.

Self-checks (the run stops on any failure)
    * every qualifying mutation is also listed as protein-altering;
    * the mechanisms of the original rule, rebuilt from single
      events, equal {gene}_status_original_rule ({gene}_status in tables
      without {gene}_definitions) and its flag;
    * composite calls: the primary mechanism, every mechanism of the evidence
      column, the call under each loss definition, the conflict notes and the
      confidence label, rebuilt from the fields of the status table, equal
      the status table; multiplicity and the retained-allele class are
      recomputed from the read counts, purity and locus copy number written
      there. Taken from the status table as given (they need the ASCAT
      segments, the DELLY calls and the read-count files): the CDS base
      counts, the copy number at each variant, the read counts, and the
      pairs_with_LOH / LOH_boundary_at_breakend fields of the SVs (checked
      only for consistency with the other fields);
    * oncogene activation rebuilt from single events matches {gene}_activated.

Panel a display options
-----------------------
--loh-style none|background|strip   LOH not drawn in panel a (default), as
                                    grey cell background, or as a thin grey
                                    line under the cell.
--panel-b-loh                       draw the LOH diamonds in panel b (default:
                                    not drawn).
--sample-order tp53|oncoprint       within each cohort: TP53 status then number
                                    of altered genes (default), or oncoprint
                                    order (altered first for each displayed
                                    gene in turn). Recommended for the main
                                    figure: --loh-style none --sample-order
                                    oncoprint.

Panel b grouping (--panel-b-groups betel|cohort, default betel)
--------------------------------------------------------------
betel   (default) the main figure's panel b shows four groups: "TW chewer"
        (Betel = Ever), "TW non-chewer" (Betel = Never), TCGA and Mutographs.
        TW patients with unknown chewing status are left out of panel b only
        (panel a shows every patient). All six group pairs are tested per gene
        and Holm-corrected within the gene.
cohort  the three cohorts TW, TCGA and Mutographs; the three cohort pairs are
        tested per gene.
--extra-panel-b additionally writes the other grouping as a standalone panel b
(<prefix>.panel_b_<grouping>.png/.pdf/.svg and its test table). In both
layouts the bars, biallelic lines, covariates, Holm correction
within gene and bracket layout are identical; genes shown are those altered
(one hit) in at least --panel-b-min-percent (default 5) per cent of all
patients. The set is fixed once per run from the one-hit counts, is the same
in every figure, and does not depend on the test results (--bottom-top-n is
not used).

Statistics (panel b)
--------------------
For every gene and pair of panel b groups, a Firth logistic regression of
"altered" on group, adjusted for age, sex, tumour purity, ever/never smoking,
ever/never drinking, primary site (Buccal / Tongue / Others) and tumour stage
(Early = I-II; Late = III-IV and unknown stage). Primary site and stage are read from
the cohort metadata tables given as --profile-* (same source columns and raw
labels as Figure 1, make_figure1.py: TW primary_site / cstage1, TCGA
PRIMARY_SITE_PATIENT / CLINICAL_STAGE, Mutographs primary_site / stage);
penalized likelihood-ratio test; Holm across the
group pairs within each gene (six pairs for the betel grouping, three for the
cohort grouping; as in the oncoplot). Sensitivity: the same tests, for the main
figure's grouping, excluding tumours with TMB > --hypermutator-tmb (default
50 mut/Mb). LOH and biallelic frequencies are descriptive.

Figures (three are written per run; <v> is the name in brackets)
----------------------------------------------------------------
[one_hit_only]    one-hit alterations, three cohorts; no biallelic (two-hit)
                  annotations in panel a, panel b or the legend.
[biallelic_only]  three cohorts; a tumour suppressor is altered only when it
                  is biallelically inactivated ({gene}_inactivated == 1), cells
                  coloured by the two-hit mechanism; oncogenes unchanged.
[ancestry]        patients grouped by genetic ancestry (EAS, EUR, AFR, ...)
                  instead of cohort; from the TW cohort only never-chewers
                  (Betel = Never) are included. Panel b compares the ancestry
                  groups with at least --ancestry-min-patients patients.
                  --ancestry-alteration one_hit|biallelic (default one_hit).

Main Figure 2, panels a-d (<prefix>.main.*)
-------------------------------------------
Written by every run, before the other figures. All of its code is in this
script.
a  Oncoprint of every scored driver: tumour suppressors and oncogenes
   separated, ordered by pooled frequency within role; tumours grouped by
   cohort and sorted by alteration pattern within cohort (memo sort, whatever
   --sample-order says). One alteration class per tumour and gene; two or
   more classes in a gene = "Two or more classes". Tracks: cohort, sex,
   smoking, alcohol, betel quid (betel quid is not recorded outside the TW
   cohort) and, with --hpv-table, WGS HPV status. Colours: --main-style
   previous (default; alteration classes as in MECHANISM_COLORS, one track cell
   per tumour) or pi (black yes / white no / grey not recorded, alteration
   palette kept away from the cohort colours); see MAIN_STYLES.
b  Aligned with a: stacked bar of the classes (each tumour once; n and %),
   and the percentage altered in TW chewers, TW never-chewers, TCGA and
   Mutographs (evaluable tumours as denominator), shaded in the cohort
   colour.
c  Altered driver genes per tumour by group: one hit and functional (tumour
   suppressor: two-hit inactivation, or a hit on the single X copy of a male
   patient; oncogene: activation). Descriptive, no test.
d  Co-occurrence / mutual exclusivity of the genes altered in >=
   --panel-b-min-percent of tumours: matrix of all pairs and forest plot of
   the pairs with q < --interaction-fdr (cohort-specific and pooled odds
   ratios). The P and q values come from the table given with
   --interaction-pairs; without it panel d is a preview (null model fitted
   here, plain Benjamini-Hochberg) and is labelled as such.
Definitions, families, estimators and the numbers of the run:
<prefix>.main.methods.txt.

Pair tests of panel d: `python oncoplot_one_hit.py interactions ...`
-------------------------------------------------------------------
Reads <prefix>.per_sample.tsv of a figure run; needs numpy, pandas, scipy and
the DISCOVER package (conda environment "discover" on the cluster), not matplotlib
and not the oncoplot module. Genome-wide background from one MAF per tumour
(--maf-dir; or an existing matrix with --background-matrix). Analyses: main
(one hit, background fitted within cohort), unstratified, no_hypermutators,
functional. Two one-sided tests per pair, each direction its own family
(discrete Benjamini-Hochberg of the package). Odds ratios: per cohort
Haldane-Anscombe, pooled Mantel-Haenszel stratified by cohort. Writes
<out-prefix>.interaction_pairs.tsv (every pair of every analysis),
<out-prefix>.interaction_families.tsv and, when built here,
<out-prefix>.background_allgenes.tsv (+ .summary.tsv, .sample_to_maf.tsv).
Validation of the main analysis (needs the background matrix; --skip-validation
leaves it out), tables <out-prefix>.validation.*.tsv:
  permutation_test    stratified permutation test of every pair (strata: cohort
                      x burden class; --permutations, default 20000); its main
                      columns perm_* are also added to interaction_pairs.tsv
  null_fit_by_burden  tested-gene alterations and pair overlaps, observed and
                      expected under the DISCOVER null, by tumour burden
  null_calibration, null_pairs
                      the DISCOVER test rerun on --null-datasets (default 200)
                      data sets of each of two kinds without pair relationships
                      (--jobs processes; about 4 s per data set and process)
The figure is not changed by the validation; the figure run reports it in
<prefix>.main.methods.txt.
--engine builtin runs the same null model without the package (plain BH).
Order of the steps: figure run (writes per_sample.tsv) -> interactions ->
figure run again with --interaction-pairs (it stops if the table was computed
on other driver calls).

Outputs (<prefix> = --output-prefix)
------------------------------------
<prefix>.main.png / .pdf / .svg                main Figure 2, panels a-d
<prefix>.main.legend.txt / .methods.txt        legend; definitions and numbers
<prefix>.main.patient_order.tsv                column order of panel a (use it
<prefix>.main.gene_order.tsv                   and the row order unchanged for
                                               the functional oncoprint)
<prefix>.main.panel_b_frequencies.tsv          gene x group: evaluable, altered,
                                               %, display class, event counts
<prefix>.main.panel_c_driver_burden.tsv        per tumour; _summary.tsv: n,
<prefix>.main.panel_c_summary.tsv              median, quartiles by group
<prefix>.main.panel_d_pairs.tsv                every pair as drawn, with the
                                               sensitivity analyses
The outputs below are kept for the Extended Data; --main-figure-only skips
them.
<prefix>.<v>.png / .pdf / .svg                 figure (panels a and b)
<prefix>.<v>.panel_b_pairwise_firth_holm.tsv   panel b tests of that figure
<prefix>.<v>.validation.txt                    validation report
<prefix>.<v>.legend.txt                        concise figure legend, with the
                                               driver-gene counts (discovered,
                                               scored, compared in panel b)
<prefix>.sensitivity_no_hypermutators.tsv      tests excluding TMB > threshold
<prefix>.frequencies.tsv                       per gene x cohort counts
<prefix>.per_sample.tsv                        per-sample hit matrix (audit);
                                               {gene}_hit_types keeps the name
                                               "Homozygous deletion" for whole
                                               and partial, the class is in
                                               {gene}_homdel_class
Composite calls (status tables with {gene}_definitions):
<prefix>.driver_definition_transitions.tsv     per tumour and gene: original-rule
                                               call, final call, reason
<prefix>.driver_definition_summary.tsv         gene x group x definition counts
                                               (FAT1 first): one-hit, mutation,
                                               LOH extent, inactivation under
                                               each definition, mechanism,
                                               confidence
<prefix>.driver_call_conflicts.tsv             conflicting / incomplete evidence
<prefix>.SV_audit.tsv                          every SV record in a tumour
                                               suppressor, with pairing fields
<prefix>.composite_calls_README.txt            rule, counts of the run, limits
With --extra-panel-b (additional; <g> = the grouping not used in the main figure):
<prefix>.panel_b_<g>.png / .pdf / .svg         standalone panel b
<prefix>.panel_b_<g>_pairwise_firth_holm.tsv   its pairwise tests
<prefix>.panel_b_<g>.legend.txt                its legend

Example
-------
python oncoplot_one_hit.py \
  --status-tw ./driver_status/TW_TSG_oncogene_status.csv \
  --status-tcga ./driver_status/TCGA_TSG_oncogene_status.csv \
  --status-Mutographs ./driver_status/Mutograph_TSG_oncogene_status.csv \
  --profile-tw ./profile_TW_OSCC.txt \
  --profile-tcga ./profile_TCGA_OSCC.txt \
  --profile-Mutographs ./profile_Mutograph_OSCC.txt \
  --oncoplot-module ./oncoplot_TSG_oncogene_seperated_ver.py \
  --output-prefix OSCC_Figure2 \
  --panel-b-min-percent 5 --loh-style none --sample-order oncoprint \
  --panel-b-groups betel --extra-panel-b --dpi 900 \
  --interaction-pairs ./main_figure/OSCC_Figure2.interaction_pairs.tsv

Pair tests (after a first figure run):
python oncoplot_one_hit.py interactions \
  --per-sample ./main_figure/OSCC_Figure2.per_sample.tsv \
  --out-prefix ./main_figure/OSCC_Figure2 --engine discover
"""
from __future__ import annotations

import argparse
import gzip
import importlib.util
import itertools
import math
import os
import re
import sys
from pathlib import Path
from types import ModuleType
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

try:
    import matplotlib

    matplotlib.use("Agg")

    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.gridspec import GridSpec
    from matplotlib.patches import Rectangle
except ImportError:
    # The `interactions` command (pair tests of panel d) runs without
    # matplotlib, e.g. in a conda environment that only holds the DISCOVER
    # package; the figures need it (checked in main).
    matplotlib = mpl = plt = font_manager = GridSpec = Rectangle = None


# =============================================================================
# One-hit categories (used by the reused make_figure as its "mechanisms")
# =============================================================================

PROTEIN_ALTERING_CATEGORIES = {
    "TRUNCATING": "Truncating",
    "MISSENSE": "Missense",
    "INFRAME": "In-frame / other",
}

# Homozygous deletion over part of the coding sequence: a category of its own
# (composite-call status tables only; see COMPOSITE_DEFINITIONS below).
PARTIAL_HOMDEL = "Partial homozygous deletion"
PARTIAL_HOMDEL_COLOR = "#F0E442"

MECHANISM_ORDER = [
    "Truncating",
    "Missense",
    "In-frame / other",
    "Homozygous deletion",
    PARTIAL_HOMDEL,
    "Coding SV",
    "Hotspot mutation",
    "Amplification",
    "Multiple",
]

MECHANISM_COLORS = {
    "Truncating": "#D55E00",
    "Missense": "#009E73",
    "In-frame / other": "#E69F00",
    "Homozygous deletion": "#56B4E9",
    PARTIAL_HOMDEL: PARTIAL_HOMDEL_COLOR,
    "Coding SV": "#8C564B",
    "Hotspot mutation": "#0072B2",
    "Amplification": "#CC79A7",
    "Multiple": "#7B3294",
}

MECHANISM_DISPLAY_LABELS = {
    "Homozygous deletion": "HomDel",
    PARTIAL_HOMDEL: "HomDel (partial)",
    "Coding SV": "Coding-disrupting SV",
    "Multiple": "Multiple hit types",
}

LOH_COLOR = "#CFCFCF"

# Panel a display options (set from --loh-style / --sample-order in main).
#   LOH_MATRIX_STYLE: "background" = grey cell background; "strip" = thin grey
#   line under the cell; "none" = LOH shown in panel b only.
#   SAMPLE_ORDER: "tp53" = TP53 status, then number of altered genes;
#   "oncoprint" = within each cohort, by altered status of each displayed gene
#   in display order (altered cells form blocks).
LOH_MATRIX_STYLE = "none"
SAMPLE_ORDER = "tp53"
# LOH diamonds in panel b: off (isolated LOH is kept as an
# evidence field of the tables and is displayed in Figure 3). --panel-b-loh
# switches them on.
PANEL_B_SHOW_LOH = False

# Genes shown in panel b: one-hit altered in at least --panel-b-min-percent of
# all patients. Set once in main(); the same set is used in every figure of a
# run.
PANEL_B_GENES: set = set()
PANEL_B_RULE = ""
PANEL_B_MIN_PERCENT = 5.0
PANEL_B_MIN_COUNT = 0
N_PATIENTS_ALL = 0
# Font: the same settings as Figure 1 (make_figure1.py). Nature asks for a
# sans-serif face, preferably Helvetica or Arial, with editable text (TrueType,
# fonttype 42). The fallbacks keep the script running where Arial is missing;
# main() prints the font actually used.
FIGURE_FONT_RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Helvetica Neue", "Liberation Sans", "DejaVu Sans"],
    "mathtext.default": "regular",   # sub/superscripts (log10) in the text font
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
}


def register_local_fonts(folder: Path) -> List[str]:
    """Register the .ttf / .otf files of `folder` with matplotlib and return
    their names. For a machine without Arial (e.g. the cluster): put the
    Arial files in the folder fonts/ next to this script. Nothing happens
    when the folder does not exist."""
    names: List[str] = []
    if folder.is_dir():
        for path in sorted(folder.iterdir()):
            if path.suffix.lower() in (".ttf", ".otf"):
                font_manager.fontManager.addfont(str(path))
                names.append(path.name)
    return names
# Driver-gene accounting quoted in the figure legends. IntOGen (pooled cohort)
# called these two genes as well, but oscc_driver_status.py does not evaluate
# them (status HLA_SPECIAL_NOT_EVALUATED), so they have no row in the figure.
DISCOVERY_GENES_NOT_SCORED = ["HLA-A", "HLA-B"]
N_SCORED_GENES = 0
LOH_LEGEND_TEXT = {
    "background": "LOH (a: grey cell background; b: grey diamond)",
    "strip": "LOH (a: grey line under the cell; b: grey diamond)",
    "none": "LOH (b: grey diamond)",
}
# Legend text when a figure has no LOH diamond in panel b (biallelic figure).
LOH_LEGEND_TEXT_PANEL_A_ONLY = {
    "background": "LOH (a: grey cell background)",
    "strip": "LOH (a: grey line under the cell)",
}
# Marker area in pt^2. Each patient column is ~0.95 pt wide (344 patients in
# the 183-mm layout), so the dot (~0.55 pt) stays inside its cell.
BIALLELIC_DOT_SIZE = 0.30

# Covariates for the panel b Firth models: age, sex, tumour purity,
# ever/never smoking, ever/never drinking, primary site and tumour stage.
# TMB is not a covariate: it is itself exposure-associated,
# so adjusting for it would remove part of the effect under study.
PANEL_B_COVARIATE_LABEL = (
    "Adjusted for sex, age, tumor purity, smoking status,\n"
    "drinking status, primary site and tumor stage"
)
PANEL_B_COVARIATE_DESCRIPTION = (
    "age+sex+tumor_purity+ever_smoking+ever_drinking"
    "+primary_site(Buccal/Tongue/Others)"
    "+tumor_stage(Early=I-II/Late=III-IV or unknown)"
)

# Clinical covariates read from the cohort metadata tables (--profile-*), with
# the source columns and raw labels of Figure 1 (make_figure1.py).
SITE_COLUMNS = {
    "TW": "primary_site",
    "TCGA": "PRIMARY_SITE_PATIENT",
    "Mutographs": "primary_site",
}
STAGE_COLUMNS = {
    "TW": "cstage1",
    "TCGA": "CLINICAL_STAGE",
    "Mutographs": "stage",
}
STAGE_MISSING_TOKENS = {
    "888", "999", "BBB", "MISSING", "NA", "NAN", "", "'--", "--",
    "NOT REPORTED", "UNKNOWN", "NONE",
}
# Primary site in three categories. Raw labels (lower-cased) are those known
# to Figure 1; an unknown label stops the run rather than falling into Others.
SITE_RAW_LABELS = {
    "Tongue": ["tongue", "oral tongue", "other and unspecified parts of tongue"],
    "Buccal": ["buccal", "buccal mucosa"],
    "Others": [
        "floor of mouth", "gum", "alveolar ridge", "hard palate", "soft palate",
        "palate", "lip", "retromolar", "oral cavity",
        "other and unspecified parts of mouth", "multifocal", "other",
    ],
}
# Categorical covariates of the panel b models: (column, levels). The first
# level present in a pair of groups is the reference level.
PANEL_B_CATEGORICAL_COVARIATES = [
    ("Smoking", ["Never", "Ever"]),
    ("Alcohol", ["Never", "Ever"]),
    ("Primary_site", ["Others", "Buccal", "Tongue"]),
    ("Tumor_stage", ["Early", "Late"]),
]

DEFAULT_HYPERMUTATOR_TMB = 50.0

# Panel b groupings (--panel-b-groups). "betel" splits the TW cohort by
# betel-quid chewing status; group names are display labels and the column is
# added to a copy of the data table, so panel a and the other outputs are
# unaffected. "cohort" is the three-cohort layout.
PANEL_B_GROUPING_NAMES = ["betel", "cohort"]
COHORT_PANEL_OFFSETS = {"TW": -0.26, "TCGA": 0.0, "Mutographs": 0.26}
COHORT_PANEL_BAR_WIDTH = 0.205
BETEL_PANEL_GROUP_COLUMN = "betel_panel_group"
BETEL_PANEL_GROUPS = ["TW chewer", "TW non-chewer", "TCGA", "Mutographs"]
BETEL_PANEL_COMPARISONS = [
    ("TW chewer", "TW non-chewer"),
    ("TW chewer", "TCGA"),
    ("TW chewer", "Mutographs"),
    ("TW non-chewer", "TCGA"),
    ("TW non-chewer", "Mutographs"),
    ("TCGA", "Mutographs"),
]

# Ancestry figure: patients are grouped by genetic ancestry (in this order)
# instead of cohort; of the TW cohort only never-chewers are included. Panel b
# compares the ancestry groups with at least --ancestry-min-patients patients.
ANCESTRY_FIGURE_ORDER = ["EAS", "EUR", "AFR", "AMR", "SAS", "Other/Unknown"]
DEFAULT_ANCESTRY_MIN_PATIENTS = 10
# A block narrower than this fraction of panel a has no room for its label;
# its size is listed above the block row instead.
NARROW_BLOCK_FRACTION = 0.12

# Chromosome X. Sex is the sex recorded in the cohort metadata
# (--profile-*). A male tumour carries one X: that single copy is
# constitutional, not acquired LOH, and a qualifying alteration of it is
# enough to inactivate a tumour suppressor. Such calls are a category of their
# own, not "biallelic". In female tumours the autosomal rules are kept; a hit
# without LOH is flagged because the active allele is unknown. A gene inside
# a pseudoautosomal region (GRCh38 coordinates below) is treated as autosomal.
#
# The rule is applied by oscc_driver_status.py (its header: "Chromosome X"),
# which writes the calls of this rule and keeps the calls of the autosomal rules
# in {gene}_status_autosomal_rule / {gene}_inactivated_autosomal_rule. This
# script rebuilds both calls from the single events and stops if they differ
# from the status tables. Status tables without
# *_autosomal_rule columns are accepted: the rule is then applied here.
X_PAR_GRCH38 = [(10_001, 2_781_479), (155_701_383, 156_030_895)]
X_MALE_MECHANISM = "Hemizygous (X-linked, male)"
# Same cut-off as X_MALE_GAIN_MIN_TOTAL_CN in oscc_driver_status.py.
X_MALE_GAIN_MIN_TOTAL_CN = 1.5
# Single-copy events of a male tumour -> mechanism tokens of the status table.
X_MALE_STATUS_TOKENS = {
    "deletion of the single copy": "HEMIZYGOUS_X_COPY_LOSS",
    "mutation": "HEMIZYGOUS_X_MUTATION",
    "CDS-disrupting SV": "HEMIZYGOUS_X_CDS_DISRUPTING_SV",
}
X_MALE_CN_LABELS = {"X_MALE_SINGLE_COPY", "X_MALE_COPY_GAIN"}
X_RULE_SOURCES: set = set()                  # where the X rule was applied (per run)
X_LINKED_GENES: set = set()                  # set by assemble_one_hit_data
X_AUDIT_ROWS: List[Dict[str, object]] = []   # one row per patient x X-linked gene

# Gene roles that differ from the IntOGen ROLE label (tumour suppressor /
# oncogene assignments are resolved before calling functional status).
# The role itself is set in oscc_driver_status.py
# (TSG_GENES / ONCOGENE_GENES); this record is checked against the status
# tables and written to <prefix>.role_decisions.tsv with the event counts.
# Recorded: HUWE1. The other hand-set roles (NSD1, MYH9, NOTCH1,
# PTPRB) are not listed.
ROLE_DECISIONS = {
    "HUWE1": {
        "role_used": "TSG",
        "IntOGen_role": "Act",
        "decided": "2026-12-04",
        "basis": (
            "Loss-of-function pattern in the pooled IntOGen run "
            "(IntoGen/ALL/result/drivers.tsv): excess of truncating mutations "
            "0.87 (missense 0.61); called by cbase and mutpanning; no 2D/3D "
            "mutation clusters; no hotspot residues; deletions of the single X "
            "copy in male tumours. Not in the Cancer Gene Census."
        ),
        "caveat": (
            "Most altered tumours carry only missense or in-frame variants of "
            "uncertain effect: the one-hit count overstates inactivation."
        ),
    },
}
# One-hit types that disrupt the coding sequence (the others are missense or
# in-frame variants).
DISRUPTIVE_HIT_TYPES = {"Truncating", "Homozygous deletion", PARTIAL_HOMDEL, "Coding SV"}

# Composite calls. oscc_driver_status.py (its header:
# "Composite calls") names one primary mechanism per call, requires LOH at the
# mutation position for Loss + Mutation, separates whole-gene from partial
# homozygous deletion, and writes the call under each loss definition
# ({gene}_definitions), the call of the original rule
# ({gene}_status_original_rule) and a confidence label ({gene}_confidence).
# This script rebuilds all of them from the single events and stops if they
# differ from the status tables. Status tables without a
# {gene}_definitions column are read with the original rule; the
# composite-call tables are then not written.
COMPOSITE_PRIMARY_DISPLAY = {     # in order of precedence
    "HOMDEL_WHOLE_CDS": "Homozygous deletion",
    "HOMDEL_PARTIAL_CDS": PARTIAL_HOMDEL,
    "LOSS_MUTATION": "Loss + Mutation",
    "LOSS_CDS_DISRUPTING_SV": "Loss + CDS-disrupting SV",
    "GERMLINE_SOMATIC_MUTATION": "Germline + Somatic Mutation",
    "GERMLINE_LOSS": "Germline + Loss",
    "GERMLINE_CDS_DISRUPTING_SV": "Germline + CDS-disrupting SV",
}
# name: (mutation rule, smallest nMinor = 0 CDS fraction, smallest zero-copy
# CDS fraction, SVs with the LOH boundary at a breakend do not pair). Same
# values as TSG_DEFINITIONS in oscc_driver_status.py.
COMPOSITE_DEFINITIONS = {
    "locus": ("LOCUS", 0.0, 0.0, False),
    "anyCDS": ("CDS_FRACTION", 0.0, 0.0, False),
    "CDS50": ("CDS_FRACTION", 0.5, 0.5, False),
    "CDS100": ("CDS_FRACTION", 1.0, 1.0, False),
    "locus_whole_homdel_only": ("LOCUS", 0.0, 1.0, False),
    "locus_no_boundary_SV": ("LOCUS", 0.0, 0.0, True),
}
COMPOSITE_DEFINITION_TEXT = {
    "locus": "primary: LOH at the mutation position",
    "anyCDS": "LOH / zero copies over any CDS base",
    "CDS50": "LOH / zero copies over >= 50% of the CDS",
    "CDS100": "LOH / zero copies over 100% of the CDS",
    "locus_whole_homdel_only": "primary, without the partial-homozygous-deletion mechanism",
    "locus_no_boundary_SV": "primary, without SVs whose breakend is the LOH boundary",
}
X_MALE_MULTICOPY_FLAGS = {
    "X_MALE_MULTICOPY_MULTIPLICITY_NOT_EVALUATED",
    "X_MALE_MULTICOPY_ALL_COPIES_MUTANT",
    "X_MALE_MULTICOPY_WILDTYPE_COPIES_REMAIN",
}
# Evidence notes of the status tables that report conflicting or incomplete
# evidence (written to <prefix>.driver_call_conflicts.tsv).
COMPOSITE_CONFLICT_NOTES = {
    "MUTATION_IN_ZERO_COPY_SEGMENT":
        "protein-altering mutation called where ASCAT reports zero copies",
    "MUTATION_OUTSIDE_LOH_SEGMENT":
        "LOH (a copy is left) covers part of the coding sequence but not the qualifying mutation",
    "MUTATION_LOCUS_CN_UNRESOLVED":
        "no copy-number state at a qualifying mutation",
    "STRICT_SV_WITH_WHOLE_GENE_HOMDEL":
        "coding-disrupting SV called in a gene with zero copies over the whole coding sequence",
    "HOMDEL_PARTIAL_NO_DELETION_SV":
        "partial homozygous deletion without a DELLY deletion in the gene",
    "HOMDEL_EXTENT_UNRESOLVED":
        "zero copies on part of the coding sequence; the rest lies between two copy-number "
        "segments and no precise deletion settles it (whole or partial not known; counted as partial)",
    "SV_LOH_BOUNDARY_AT_BREAKPOINT":
        "the LOH over the gene starts or ends at a breakend of every SV paired with it: "
        "the loss and the SV may be one event",
    "X_MALE_COPY_LOSS_PARTIAL_CDS":
        "male patient, zero copies over part of the X-linked coding sequence",
    "X_MALE_ZERO_COPY_NOT_CALLED_NO_DELETION_SV":
        "male patient, ASCAT reports zero copies over the X-linked coding sequence but no DELLY "
        "deletion overlaps it: not called (gene evaluated at the single constitutional copy)",
    "X_MALE_ZERO_COPY_NOT_CALLED_CHROMOSOME_SCALE":
        "male patient, ASCAT reports zero copies over at least half of chromosome X (failed fit): "
        "no copy-loss call on chromosome X",
    "GERMLINE_SOMATIC_SAME_VARIANT_NOT_TWO_HIT":
        "the somatic and the germline variant are the same variant",
}
# Retained-allele test of oscc_driver_status.py (classify_retained_allele).
RETAINED_ALLELE_ALPHA = 0.05
RETAINED_ALLELE_MIN_DEPTH = 10
RETAINED_ALLELE_MAX_EXPECTED_VAF = 0.95
RETAINED_CLASSES = {
    "CONFIRMED_ALL_RETAINED_COPIES", "READS_DO_NOT_DISCRIMINATE", "NOT_ALL_RETAINED_COPIES",
    "SUBCLONAL", "NOT_CONFIRMED_ESTIMATED_COUNTS", "NOT_IN_LOH", "NO_READ_COUNTS",
    "LOW_DEPTH", "NO_PURITY", "LOCUS_CN_UNRESOLVED",
}
COMPOSITE_FORMAT = False                          # set by assemble_one_hit_data
COMPOSITE_ROWS: List[Dict[str, object]] = []      # one row per patient x tumour suppressor
SV_AUDIT_ROWS: List[Dict[str, object]] = []       # one row per SV record of a tumour suppressor

# Two-hit (biallelic) mechanisms of the biallelic-only figure: the tumour
# suppressor categories and colours of the two-hit oncoplot; oncogene
# categories as in the one-hit figure.
BIALLELIC_MECHANISM_ORDER = [
    "Loss + Mutation",
    "Homozygous deletion",
    PARTIAL_HOMDEL,
    "Loss + CDS-disrupting SV",
    "Germline + Somatic Mutation",
    "Germline + Loss",
    "Germline + CDS-disrupting SV",
    X_MALE_MECHANISM,
    "Hotspot mutation",
    "Amplification",
    "Multiple",
]
BIALLELIC_MECHANISM_COLORS = {
    "Loss + Mutation": "#009E73",
    "Homozygous deletion": "#56B4E9",
    PARTIAL_HOMDEL: PARTIAL_HOMDEL_COLOR,
    "Loss + CDS-disrupting SV": "#D55E00",
    "Germline + Somatic Mutation": "#E69F00",
    "Germline + Loss": "#8C564B",
    "Germline + CDS-disrupting SV": "#17BECF",
    X_MALE_MECHANISM: "#4D4D4D",
    "Hotspot mutation": "#0072B2",
    "Amplification": "#CC79A7",
    "Multiple": "#7B3294",
}
BIALLELIC_MECHANISM_DISPLAY_LABELS = {
    X_MALE_MECHANISM: "Single X copy hit (male)",
    "Homozygous deletion": "HomDel",
    PARTIAL_HOMDEL: "HomDel (partial)",
    "Multiple": "Multiple mechanisms",
}
# Alteration definitions a figure can show (set_alteration_mode switches the
# categories used by the drawing functions).
ALTERATION_MODES = {
    "one_hit": {
        "order": MECHANISM_ORDER,
        "colors": MECHANISM_COLORS,
        "display_labels": MECHANISM_DISPLAY_LABELS,
        "legend_title": "Alteration (one hit)",
        "outcome": "altered (one hit)",
        "definition": (
            "Altered = >= 1 hit: TSG protein-altering mutation "
            "(preferred transcript), homozygous deletion (whole coding "
            "sequence or part of it) or strict coding-disrupting SV; LOH "
            "alone is not a hit; oncogene hotspot mutation or "
            "high-level amplification"
        ),
    },
    "biallelic": {
        "order": BIALLELIC_MECHANISM_ORDER,
        "colors": BIALLELIC_MECHANISM_COLORS,
        "display_labels": BIALLELIC_MECHANISM_DISPLAY_LABELS,
        "legend_title": "Alteration (biallelic two-hit)",
        "outcome": "altered (TSG biallelic two-hit; oncogene activated)",
        "definition": (
            "Altered = TSG strict two-hit (biallelic) inactivation "
            "({gene}_inactivated == 1), coloured by two-hit mechanism; "
            "X-linked TSG in a male patient: qualifying mutation, strict "
            "coding-disrupting SV or deletion of the single X copy (own "
            "category, not two-hit); "
            "oncogene hotspot mutation or high-level amplification"
        ),
    },
}

STRICT_SV_KINDS = {
    "CDS_DISRUPTING_SV",
    "CDS_DELETING_SV",
    "CDS_REORDERING_SV",
}
FUSION_SV_KINDS = {
    "PREDICTED_IN_FRAME_FUSION_CANDIDATE",
    "PREDICTED_EXONIC_FUSION_CANDIDATE_FRAME_UNRESOLVED",
}
LOH_SUBTYPES = ["DELETION_LOH", "COPY_NEUTRAL_LOH", "AMPLIFIED_LOH"]
TSG_MUTATION_KINDS = {"PTV", "DRIVER_MUTATION"}
ONCOGENE_MUTATION_KINDS = {"ACTIVATING_MUTATION", "ACTIVATING_INFRAME_INDEL"}

COHORT_FILE_LABEL = {"TW": "tw", "TCGA": "tcga", "Mutographs": "Mutographs"}

# Oncoplot names used unchanged by the reused functions below; bound from the
# oncoplot module at run time (bind_oncoplot_names).
ONCOPLOT_SHARED_NAMES = [
    "AGE_COLORS", "AGE_ORDER", "ALCOHOL_COLORS", "ANCESTRY_COLORS",
    "BETEL_COLORS", "COHORT_COLORS", "COHORT_ORDER",
    "ECDNA_COLORS", "PAIRWISE_COHORT_COMPARISONS", "PAIRWISE_HOLM_ALPHA",
    "SEX_COLORS", "SIGNIFICANCE_LEVEL_SPACING", "SIGNIFICANCE_LINE_BASE_OFFSET",
    "SIGNIFICANCE_TEXT_OFFSET", "SIGNIFICANCE_TOP_PADDING", "SMOKING_COLORS",
    "WGD_COLORS", "build_pairwise_design_matrix", "cohort_ranges",
    "draw_track", "fit_firth_logistic", "holm_adjust", "require_columns",
    "significance_stars", "strip_axis", "_firth_state",
]


# =============================================================================
# Oncoplot module
# =============================================================================

def load_oncoplot_module(path: Path) -> ModuleType:
    if not path.is_file():
        raise FileNotFoundError(
            f"Oncoplot module not found: {path}. Pass --oncoplot-module."
        )
    spec = importlib.util.spec_from_file_location("oncoplot_house_module", str(path))
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot import oncoplot module from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    required = ONCOPLOT_SHARED_NAMES + [
        "load_status", "load_profile", "infer_roles", "parse_mechanisms",
        "normalize_sample_id",
    ]
    missing = [name for name in required if not hasattr(module, name)]
    if missing:
        raise ImportError(f"Oncoplot module {path} lacks: {missing}")
    if list(module.COHORT_ORDER) != ["TW", "TCGA", "Mutographs"]:
        raise ValueError(f"Unexpected COHORT_ORDER {module.COHORT_ORDER}")
    return module


def bind_oncoplot_names(onco: ModuleType) -> None:
    """Make the oncoplot's palettes, constants and helpers module globals."""
    globals().update({name: getattr(onco, name) for name in ONCOPLOT_SHARED_NAMES})


# =============================================================================
# Parsing of the driver-status columns
# =============================================================================

def _entries(value: object) -> List[str]:
    """Split a '|'-joined hit column into entries ('.' / blank -> none)."""
    if pd.isna(value):
        return []
    text = str(value).strip()
    if text in {"", "."}:
        return []
    return [entry for entry in text.split("|") if entry.strip()]


def _cn_fields(value: object) -> Dict[str, str]:
    if pd.isna(value):
        return {}
    fields = {}
    for part in str(value).split(";"):
        if "=" in part:
            key, field_value = part.split("=", 1)
            fields[key.strip()] = field_value.strip()
    return fields


def parse_cn(value: object, context: str) -> Dict[str, object]:
    fields = _cn_fields(value)
    if fields.get("GENE_MODEL") != "PREFERRED_TRANSCRIPT_CDS_RESOLVED":
        raise ValueError(
            f"{context}: gene model not resolved "
            f"({fields.get('GENE_MODEL', 'missing')}); single events cannot "
            "be called on the preferred-transcript CDS"
        )
    ascat = fields.get("ASCAT")
    if ascat is None:
        raise ValueError(f"{context}: no ASCAT field in CN column")
    if ascat == "MISSING_LOCUS":
        # No ASCAT segment overlaps the CDS: CN events cannot be assessed.
        return {
            "CN_EVALUABLE": False,
            "LOH": False,
            "RAW_MINOR_ZERO": False,
            "HOMDEL": False,
            "AMP": False,
            "LOH_SUBTYPES": set(),
            "LOH_FRACTION": float("nan"),
            "LOH_CLASS": "NONE",
            "LOH_BP": (0, 0, 0),
            "HOMDEL_CLASS": "NONE",
            "HOMDEL_BP": (0, 0, 0),
            "HOMDEL_BP_BY_SV": 0,
        }
    fraction = float(fields["minor_zero_CDS_fraction"])
    homdel = ascat == "HOMDEL"

    def base_counts(name: str) -> Optional[Tuple[int, int, int]]:
        if name not in fields:
            return None
        parts = fields[name].split(",")
        if len(parts) != 3 or not all(part.isdigit() for part in parts):
            raise ValueError(f"{context}: unexpected {name}={fields[name]!r} in CN column")
        return int(parts[0]), int(parts[1]), int(parts[2])

    # Composite-call tables: CDS bases with nMinor = 0 and at zero copies
    # (yes, no, unresolved: bases between two ASCAT segments are counted by
    # the status script) and the classes NONE / PARTIAL / WHOLE; None in
    # other tables. LOH_FRACTION is the fraction of the original rule (bases
    # inside segments only).
    extent = {
        "LOH_FRACTION": fraction,
        "LOH_CLASS": fields.get("minor_zero_CDS_class"),
        "LOH_BP": base_counts("minor_zero_CDS_bp"),
        "HOMDEL_CLASS": fields.get("homdel_CDS_class"),
        "HOMDEL_BP": base_counts("homdel_CDS_bp"),
        "HOMDEL_BP_BY_SV": int(fields.get("homdel_CDS_bp_set_by_deletion_SV", 0)),
    }
    for key, counts_key in (("LOH_CLASS", "LOH_BP"), ("HOMDEL_CLASS", "HOMDEL_BP")):
        if extent[key] not in {None, "NONE", "PARTIAL", "WHOLE"}:
            raise ValueError(f"{context}: unexpected {key} {extent[key]!r} in CN column")
        if extent[key] is not None and extent[counts_key] is not None:
            yes, no, unresolved = extent[counts_key]
            expected_class = (
                "NONE" if yes == 0 else "WHOLE" if no == 0 and unresolved == 0 else "PARTIAL"
            )
            if extent[key] != expected_class:
                raise ValueError(
                    f"{context}: {key} {extent[key]} disagrees with the CDS base counts "
                    f"{extent[counts_key]} in the CN column"
                )
    if extent["LOH_BP"] is not None and extent["HOMDEL_BP"] is not None:
        if sum(extent["LOH_BP"]) != sum(extent["HOMDEL_BP"]) or extent["HOMDEL_BP"][0] > extent["LOH_BP"][0]:
            raise ValueError(
                f"{context}: zero-copy CDS bases {extent['HOMDEL_BP']} are not a subset of "
                f"the nMinor = 0 CDS bases {extent['LOH_BP']}"
            )
    if extent["HOMDEL_CLASS"] is not None and homdel != (extent["HOMDEL_CLASS"] != "NONE"):
        raise ValueError(
            f"{context}: homdel_CDS_class={extent['HOMDEL_CLASS']} disagrees with ASCAT={ascat}"
        )
    if extent["LOH_CLASS"] is not None and fraction > 0.0 and extent["LOH_CLASS"] == "NONE":
        raise ValueError(
            f"{context}: minor_zero_CDS_class={extent['LOH_CLASS']} disagrees with "
            f"minor_zero_CDS_fraction={fraction}"
        )
    if X_MALE_CN_LABELS.intersection(ascat.split("+")):
        # X-linked gene in a male patient, labelled by oscc_driver_status.py:
        # nMinor == 0 is the constitutional single copy, not LOH.
        # RAW_MINOR_ZERO keeps what the autosomal rule would have called LOH.
        if fields.get("X_linked") != "1" or fields.get("sex") != "Male":
            raise ValueError(f"{context}: ASCAT={ascat} without X_linked=1;sex=Male")
        return {
            "CN_EVALUABLE": True,
            "LOH": False,
            "RAW_MINOR_ZERO": fraction > 0.0,
            "HOMDEL": False,
            "AMP": fields.get("patient_full_CDS_gain") == "1",
            "LOH_SUBTYPES": set(),
            **extent,
        }
    loh = fraction > 0.0
    labelled_loh = homdel or any(
        token in LOH_SUBTYPES for token in ascat.split("+")
    )
    if loh != labelled_loh:
        raise ValueError(
            f"{context}: minor_zero_CDS_fraction={fraction} disagrees with "
            f"ASCAT={ascat}"
        )
    return {
        "CN_EVALUABLE": True,
        "LOH": loh,
        "RAW_MINOR_ZERO": loh,
        "HOMDEL": homdel,
        "AMP": fields.get("patient_full_CDS_gain") == "1",
        "LOH_SUBTYPES": set(ascat.split("+")) if loh and not homdel else set(),
        **extent,
    }


def parse_mutations(value: object, allowed: set, context: str) -> List[str]:
    kinds = []
    for entry in _entries(value):
        kind = entry.split(":", 1)[0]
        if kind not in allowed:
            raise ValueError(f"{context}: unexpected mutation kind {kind!r}")
        kinds.append(kind)
    return kinds


def parse_strict_svs(value: object) -> List[str]:
    """Return the kinds of the strict CDS-disrupting SVs in an SV column."""
    strict_kinds = []
    for entry in _entries(value):
        parts = entry.split(";")
        kind = parts[0].split(":", 1)[0]
        precise = len(parts) > 1 and parts[1] == "PRECISE"
        match = re.search(r"breakend_region=([A-Z_]+)", entry)
        region = match.group(1) if match else ""
        consequence_strict = kind in STRICT_SV_KINDS or (
            kind in FUSION_SV_KINDS and region == "CDS"
        )
        if precise and consequence_strict:
            strict_kinds.append(kind)
    return strict_kinds


def parse_loss_pairable_svs(value: object, context: str = "") -> List[str]:
    """Strict SVs that may pair with LOH as an independent second hit.

    Driver output records this per strict SV (;pairs_with_LOH=YES/NO; a
    deletion pairs only with LOH outside the deleted interval). In labels without
    the field every strict SV pairs.
    Strictness is judged per SV record, exactly as in parse_strict_svs (a
    non-strict record of the same type, e.g. IMPRECISE, never pairs).
    """
    entries = _entries(value)
    has_markers = any(";pairs_with_LOH=" in entry for entry in entries)
    pairable = []
    for entry in entries:
        kinds = parse_strict_svs(entry)
        if not kinds:
            continue
        if has_markers and ";pairs_with_LOH=" not in entry:
            raise ValueError(
                f"{context}: strict SV record without a pairs_with_LOH marker "
                "next to records that have one; the driver and this script "
                f"disagree on its strictness: {entry}"
            )
        if ";pairs_with_LOH=NO" not in entry:
            pairable.extend(kinds)
    return pairable


def _germline_keys(value: object) -> List[str]:
    keys = []
    for entry in _entries(value):
        match = re.search(r"@([^;]+?:\d+:[^;:]+>[^;:]+)", entry)
        keys.append(match.group(1) if match else entry)
    return keys


def _mutation_keys(value: object) -> List[str]:
    keys = []
    for entry in _entries(value):
        match = re.search(r"@([^;]+?:\d+:[^;:]+>[^;:]+)", entry)
        keys.append(match.group(1) if match else entry)
    return keys


def rebuild_tsg_mechanisms(events: Dict[str, object]) -> Tuple[str, ...]:
    """Strict two-hit mechanisms from single events (driver-script rules)."""
    mechanisms = []
    if events["HOMDEL"]:
        mechanisms.append("Homozygous deletion")
    if events["LOH"] and events["MUTATION"]:
        mechanisms.append("Loss + Mutation")
    if events["LOH"] and events.get("SV_LOSS_PAIRABLE", events["SV"]):
        # LOH plus a strict SV that is independent of it (driver rule: a
        # deletion needs LOH outside the deleted interval).
        mechanisms.append("Loss + CDS-disrupting SV")
    if events["GERMLINE"] and events["DISTINCT_SOMATIC"]:
        mechanisms.append("Germline + Somatic Mutation")
    if events["GERMLINE"] and events["LOH"]:
        mechanisms.append("Germline + Loss")
    if events["GERMLINE"] and events["SV"]:
        mechanisms.append("Germline + CDS-disrupting SV")
    return tuple(mechanisms)


# -----------------------------------------------------------------------------
# Composite calls (status tables that carry {gene}_definitions)
# -----------------------------------------------------------------------------

def status_primary(status: object, context: str) -> Optional[str]:
    """Primary mechanism of an inactivated status (None if not inactivated)."""
    text = str(status)
    if not text.startswith("INACTIVATED_"):
        return None
    token = text[len("INACTIVATED_"):]
    if "+" in token:
        raise ValueError(
            f"{context}: status {text} names more than one mechanism; a "
            "composite-call status table names one primary mechanism"
        )
    return token


def parse_evidence_entries(value: object, context: str) -> List[Dict[str, str]]:
    """{gene}_mutation_evidence / {gene}_germline_evidence: one dict per
    variant (key = chrom:pos:ref>alt, then the key=value fields)."""
    records = []
    for entry in _entries(value):
        pieces = entry.split(";")
        record = {"key": pieces[0]}
        for piece in pieces[1:]:
            if "=" in piece:
                name, field_value = piece.split("=", 1)
                record[name] = field_value
        if record.get("locus_state") not in {
            "LOH", "NO_LOH", "ZERO_COPY", "UNRESOLVED", "X_MALE_SINGLE_ALLELE",
        }:
            raise ValueError(f"{context}: unexpected locus_state in evidence entry {entry}")
        # The copy number written for the variant must be the one of its state.
        major, minor = locus_copy_number(record, context)
        state = record["locus_state"]
        consistent = {
            "UNRESOLVED": major is None and minor is None,
            "ZERO_COPY": major == 0 and minor == 0,
            "NO_LOH": minor is None or minor > 0,
            "LOH": minor == 0 and (major is None or major > 0),
            "X_MALE_SINGLE_ALLELE": minor == 0 and (major is None or major > 0),
        }[state]
        if not consistent:
            raise ValueError(
                f"{context}: locus_CN={record.get('locus_CN')} disagrees with "
                f"locus_state={state} in evidence entry {entry}"
            )
        records.append(record)
    return records


def locus_copy_number(record: Mapping[str, str], context: str) -> Tuple[Optional[float], Optional[float]]:
    """(nMajor, nMinor) of an evidence entry; None where "." (not resolved)."""
    value = str(record.get("locus_CN", "."))
    if value == ".":
        return None, None
    parts = value.split(",")
    if len(parts) != 2:
        raise ValueError(f"{context}: unexpected locus_CN={value!r}")
    return tuple(None if part == "." else float(part) for part in parts)  # type: ignore[return-value]


def _binomial_cdf(successes: int, trials: int, probability: float) -> float:
    """P(X <= successes) for X ~ Binomial(trials, probability)."""
    if trials <= 0 or successes >= trials or probability <= 0.0:
        return 1.0
    if successes < 0:
        return 0.0
    if probability >= 1.0:
        return 0.0
    log_p, log_q = math.log(probability), math.log1p(-probability)
    return min(
        1.0,
        sum(
            math.exp(
                math.lgamma(trials + 1) - math.lgamma(k + 1) - math.lgamma(trials - k + 1)
                + k * log_p + (trials - k) * log_q
            )
            for k in range(0, successes + 1)
        ),
    )


def check_retained_allele(record: Mapping[str, str], normal_copies: int, context: str) -> None:
    """Recompute multiplicity and the retained-allele class of one mutation
    evidence entry from its read counts, purity and locus copy number
    (classify_retained_allele in oscc_driver_status.py) and stop if the entry
    disagrees. The entry prints purity to 4 significant digits, so a test
    result within 0.01 of the threshold is not compared."""
    entry = ";".join(f"{k}={v}" for k, v in record.items() if k != "key")
    retained = record.get("retained", ".")
    if retained not in RETAINED_CLASSES:
        raise ValueError(f"{context}: unexpected retained class in evidence entry {record['key']};{entry}")

    def number(name: str) -> Optional[float]:
        value = record.get(name, ".")
        return None if value in {".", ""} else float(value)

    def fail(expected: str) -> None:
        raise AssertionError(
            f"{context}: retained-allele class recomputed from the evidence fields "
            f"({expected}) != status table ({retained}): {record['key']};{entry}"
        )

    alt, depth, purity, written = number("t_alt"), number("t_depth"), number("purity"), number("multiplicity")
    state = record["locus_state"]
    major, minor = locus_copy_number(record, context)
    source = str(record.get("read_source", "."))
    if alt is None or depth is None:
        if retained != "NO_READ_COUNTS" or written is not None:
            fail("NO_READ_COUNTS")
        return
    single_allele = state in {"LOH", "X_MALE_SINGLE_ALLELE"}
    if state == "UNRESOLVED" or (single_allele and (major is None or minor is None)):
        if retained != "LOCUS_CN_UNRESOLVED":
            fail("LOCUS_CN_UNRESOLVED")
        return
    multiplicity: Optional[float] = None
    denominator = 0.0
    if major is not None and minor is not None and purity is not None and purity > 0:
        denominator = purity * (major + minor) + normal_copies * (1.0 - purity)
        if depth > 0 and denominator > 0:
            multiplicity = (alt / depth) * denominator / purity
    if (multiplicity is None) != (written is None) or (
        multiplicity is not None and abs(multiplicity - written) > 0.002 + 0.001 * multiplicity
    ):
        raise AssertionError(
            f"{context}: multiplicity recomputed from the evidence fields "
            f"({multiplicity}) != status table ({written}): {record['key']};{entry}"
        )
    if not single_allele or major is None or major <= 0:
        expected = "NOT_IN_LOH"
    elif purity is None:
        expected = "NO_PURITY"
    elif multiplicity is None or depth < RETAINED_ALLELE_MIN_DEPTH:
        expected = "LOW_DEPTH"
    else:
        alt_reads, reads = int(round(alt)), int(round(depth))
        expected_all = min(purity * major / denominator, RETAINED_ALLELE_MAX_EXPECTED_VAF)
        expected_one = min(purity / denominator, RETAINED_ALLELE_MAX_EXPECTED_VAF)
        p_all = _binomial_cdf(alt_reads, reads, expected_all)
        p_one = _binomial_cdf(alt_reads, reads, expected_one)
        near = lambda value, threshold: abs(value - threshold) < 0.01
        if near(p_all, RETAINED_ALLELE_ALPHA) or near(multiplicity, major - 0.5):
            return
        fits_all = p_all >= RETAINED_ALLELE_ALPHA
        if fits_all and multiplicity >= major - 0.5:
            expected = "CONFIRMED_ALL_RETAINED_COPIES"
        elif source.startswith("MUTECT2_"):
            expected = "NOT_CONFIRMED_ESTIMATED_COUNTS"
        elif fits_all:
            expected = "READS_DO_NOT_DISCRIMINATE"
        else:
            if near(p_one, RETAINED_ALLELE_ALPHA):
                return
            expected = "SUBCLONAL" if p_one < RETAINED_ALLELE_ALPHA else "NOT_ALL_RETAINED_COPIES"
    if retained != expected:
        fail(expected)


def autosomal_locus_state(record: Mapping[str, str]) -> str:
    """Copy-number state at a variant as the autosomal rules read it: the
    single X of a male patient (X_MALE_SINGLE_ALLELE) is nMinor = 0, i.e. LOH."""
    state = record["locus_state"]
    return "LOH" if state == "X_MALE_SINGLE_ALLELE" else state


def parse_sv_records(value: object, context: str, composite: bool) -> List[Dict[str, object]]:
    """One dict per SV record of an SV column. strict: PRECISE with a coding
    consequence (as parse_strict_svs). pairs / boundary: the pairing fields
    written by oscc_driver_status.py for strict SVs."""
    records = []
    for entry in _entries(value):
        pieces = entry.split(";")
        head = pieces[0].split(":")
        fields: Dict[str, str] = {}
        for piece in pieces[1:]:
            if "=" in piece:
                name, field_value = piece.split("=", 1)
                fields.setdefault(name, field_value)
        strict = bool(parse_strict_svs(entry))
        pairs = fields.get("pairs_with_LOH")
        boundary = fields.get("LOH_boundary_at_breakend")
        if composite and strict and (
            pairs not in {"YES", "NO"} or boundary not in {"YES", "NO", "."}
        ):
            raise ValueError(
                f"{context}: strict SV record without pairs_with_LOH / "
                f"LOH_boundary_at_breakend fields: {entry}"
            )
        if composite and strict:
            # LOH_boundary_at_breakend against the copy-number states written
            # next to it (flank_CN, "nMajor,nMinor" left>right of each breakend):
            # YES needs a breakend with nMinor = 0 on one side only; "." means
            # no breakend with a segment on both sides.
            flanks = [
                tuple(side.split(",") for side in breakend.split(">"))
                for breakend in str(fields.get("flank_CN", "")).split("/")
                if ">" in breakend
            ]
            evaluable = [f for f in flanks if all(len(side) == 2 for side in f)]
            changes = [
                f for f in evaluable if (float(f[0][1]) == 0.0) != (float(f[1][1]) == 0.0)
            ]
            if (
                (boundary == "." and evaluable)
                or (boundary in {"YES", "NO"} and not evaluable)
                or (boundary == "YES" and not changes)
            ):
                raise ValueError(
                    f"{context}: LOH_boundary_at_breakend={boundary} disagrees with "
                    f"flank_CN={fields.get('flank_CN', '.')}: {entry}"
                )
        if composite and not strict and pairs is not None:
            raise ValueError(
                f"{context}: SV record with a pairs_with_LOH field that this script "
                f"does not read as strict: {entry}"
            )
        records.append(
            {
                "kind": head[0],
                "svtype": head[1] if len(head) > 1 else ".",
                "coordinates": ":".join(head[2:]) if len(head) > 2 else ".",
                "precise": len(pieces) > 1 and pieces[1] == "PRECISE",
                "strict": strict,
                "pairs": pairs == "YES",
                "boundary": boundary == "YES",
                "fields": fields,
                "label": entry,
            }
        )
    return records


def _extent_at_least(counts: Sequence[int], minimum: float) -> bool:
    """CDS bases (yes, no, unresolved): yes > 0 and yes >= minimum * all CDS
    bases; minimum 1.0 = every CDS base (CdsExtent.at_least in the status script)."""
    yes, total = counts[0], sum(counts)
    if yes <= 0:
        return False
    if minimum >= 1.0:
        return yes == total
    return yes >= minimum * total


def rebuild_composite_mechanisms(events: Mapping[str, object], definition: str) -> List[str]:
    """Mechanisms that hold under one loss definition, in order of precedence
    (rules of oscc_driver_status.py, header "Composite calls")."""
    rule, min_loh, min_homdel, drop_boundary = COMPOSITE_DEFINITIONS[definition]
    if events["HOMDEL_CLASS"] == "WHOLE":
        return ["HOMDEL_WHOLE_CDS"]      # standalone: nothing is combined with it
    found = set()
    if min_homdel < 1.0 and _extent_at_least(events["HOMDEL_BP"], min_homdel):
        found.add("HOMDEL_PARTIAL_CDS")
    by_locus = rule == "LOCUS"
    loss = _extent_at_least(events["LOH_BP"], min_loh)
    if by_locus:
        if "LOH" in events["MUTATION_STATES"]:
            found.add("LOSS_MUTATION")
    elif events["MUTATION_STATES"] and loss:
        found.add("LOSS_MUTATION")
    strict = [record for record in events["SVS"] if record["strict"]]
    pairing = [
        record for record in strict
        if record["pairs"] and not (drop_boundary and record["boundary"])
    ]
    if pairing and (by_locus or loss):
        found.add("LOSS_CDS_DISRUPTING_SV")
    if events["GERMLINE"] and events["DISTINCT_SOMATIC"]:
        found.add("GERMLINE_SOMATIC_MUTATION")
    if events["GERMLINE"]:
        if by_locus:
            if "LOH" in events["GERMLINE_STATES"]:
                found.add("GERMLINE_LOSS")
        elif loss:
            found.add("GERMLINE_LOSS")
    if events["GERMLINE"] and strict:
        found.add("GERMLINE_CDS_DISRUPTING_SV")
    return [name for name in COMPOSITE_PRIMARY_DISPLAY if name in found]


def rebuild_composite_notes(events: Mapping[str, object], mechanisms: Sequence[str]) -> Dict[str, bool]:
    """Conflict and audit notes of the primary rule that follow from the fields
    of the status table (classify_tsg_definition in oscc_driver_status.py)."""
    states = events["MUTATION_STATES"]
    svs = events["SVS"]
    partial = "HOMDEL_PARTIAL_CDS" in mechanisms
    yes, no, unresolved = events["HOMDEL_BP"]
    return {
        "MUTATION_OUTSIDE_LOH_SEGMENT": (
            events["LOH_BP"][0] > yes and "LOSS_MUTATION" not in mechanisms and "NO_LOH" in states
        ),
        "MUTATION_LOCUS_CN_UNRESOLVED": "UNRESOLVED" in states,
        "HOMDEL_PARTIAL_NO_DELETION_SV": partial and not any(r["svtype"].upper() == "DEL" for r in svs),
        "HOMDEL_EXTENT_UNRESOLVED": partial and yes > 0 and no == 0 and unresolved > 0,
        "STRICT_SV_WITH_WHOLE_GENE_HOMDEL": (
            list(mechanisms[:1]) == ["HOMDEL_WHOLE_CDS"] and any(r["strict"] for r in svs)
        ),
    }


def rebuild_x_male_mechanisms(
    events: Mapping[str, object], definition: str, somatic_mutation: bool
) -> List[str]:
    """Single-copy mechanisms of an X-linked gene in a male patient under one
    loss definition, in order of precedence (copy loss, mutation, SV)."""
    min_homdel = COMPOSITE_DEFINITIONS[definition][2]
    whole = events["HOMDEL_CLASS"] == "WHOLE"
    if whole:
        return ["HEMIZYGOUS_X_COPY_LOSS"]
    mechanisms = []
    if min_homdel < 1.0 and _extent_at_least(events["HOMDEL_BP"], min_homdel):
        mechanisms.append("HEMIZYGOUS_X_COPY_LOSS")
    if somatic_mutation:
        mechanisms.append("HEMIZYGOUS_X_MUTATION")
    if any(record["strict"] for record in events["SVS"]):
        mechanisms.append("HEMIZYGOUS_X_CDS_DISRUPTING_SV")
    return mechanisms


def rebuild_confidence(
    primary: Optional[str],
    mutation_records: Sequence[Mapping[str, str]],
    boundary_note: bool,
) -> str:
    """Confidence label of an inactivated call (tsg_call_confidence in
    oscc_driver_status.py), from the evidence fields of the status table."""
    if primary is None:
        return "."
    if primary in {"HOMDEL_WHOLE_CDS", "HOMDEL_PARTIAL_CDS", "HEMIZYGOUS_X_COPY_LOSS"}:
        return "OBSERVED:ZERO_COPIES"
    if primary in {"LOSS_MUTATION", "HEMIZYGOUS_X_MUTATION"}:
        classes = [
            record.get("retained", ".")
            for record in mutation_records
            if record["locus_state"] in {"LOH", "X_MALE_SINGLE_ALLELE"}
        ]
        confirmed = [
            record for record in mutation_records
            if record.get("retained") == "CONFIRMED_ALL_RETAINED_COPIES"
        ]
        if confirmed:
            estimated = all(
                str(record.get("read_source", ".")).startswith("MUTECT2_") for record in confirmed
            )
            return "CONFIRMED:MUTANT_ON_ALL_RETAINED_COPIES" + (
                "_ESTIMATED_COUNTS" if estimated else ""
            )
        if classes and all(c in {"NOT_ALL_RETAINED_COPIES", "SUBCLONAL"} for c in classes):
            return (
                "UNCERTAIN:MUTANT_NOT_ON_ALL_RETAINED_COPIES"
                if "NOT_ALL_RETAINED_COPIES" in classes
                else "UNCERTAIN:SUBCLONAL_MUTATION"
            )
        for reason in (
            "NO_READ_COUNTS", "NOT_CONFIRMED_ESTIMATED_COUNTS", "LOW_DEPTH",
            "READS_DO_NOT_DISCRIMINATE", "NO_PURITY", "LOCUS_CN_UNRESOLVED",
        ):
            if reason in classes:
                return "INFERRED:" + reason
        return "INFERRED:RETAINED_ALLELE_NOT_EVALUABLE"
    if primary in {"LOSS_CDS_DISRUPTING_SV", "HEMIZYGOUS_X_CDS_DISRUPTING_SV"}:
        if boundary_note:
            return "UNCERTAIN:LOH_BOUNDARY_AT_SV_BREAKPOINT"
        return "INFERRED:SV_READ_SUPPORT_NOT_EVALUATED"
    if primary.startswith("GERMLINE_"):
        return "INFERRED:UNPHASED_GERMLINE"
    return "INFERRED:NOT_EVALUATED"


def parse_definition_flags(value: object, context: str) -> Dict[str, int]:
    """{gene}_definitions ("locus=1;anyCDS=1;...") -> {definition: 0/1}."""
    flags = {}
    for piece in str(value).split(";"):
        name, _, flag = piece.partition("=")
        flags[name] = int(flag)
    if list(flags) != list(COMPOSITE_DEFINITIONS):
        raise ValueError(
            f"{context}: loss definitions {list(flags)} differ from those of this "
            f"script {list(COMPOSITE_DEFINITIONS)}; use the matching versions of "
            "oscc_driver_status.py and oncoplot_one_hit.py"
        )
    return flags



def is_x_linked(df: pd.DataFrame, gene: str) -> bool:
    """True if the preferred-transcript CDS ({gene}_CDS_intervals of the status
    table) lies on chromosome X outside the pseudoautosomal regions."""
    column = f"{gene}_CDS_intervals"
    if column not in df.columns:
        return False
    values = [v for v in df[column].astype(str).unique() if v not in {"", ".", "nan"}]
    if not values:
        return False
    intervals = []
    for value in values:
        for part in value.split(","):
            chrom, span = part.strip().rsplit(":", 1)
            start, end = span.split("-")
            intervals.append((chrom.replace("chr", ""), int(start), int(end)))
    if {chrom for chrom, _, _ in intervals} != {"X"}:
        return False
    return not any(
        start <= par_end and end >= par_start
        for _, start, end in intervals
        for par_start, par_end in X_PAR_GRCH38
    )


def variant_key(entry: str) -> str:
    """chrom:pos:ref>alt of a driver-script mutation label."""
    match = re.search(r"@([^;]+?:\d+:[^;:]*>[^;:]*)", entry)
    if not match:
        raise ValueError(f"No genomic key in mutation label {entry!r}")
    return match.group(1)


def parse_protein_altering(value: object, context: str) -> List[Tuple[str, str]]:
    """(one-hit category, genomic key) for each protein-altering mutation."""
    out = []
    for entry in _entries(value):
        kind = entry.split(":", 1)[0]
        if kind not in PROTEIN_ALTERING_CATEGORIES:
            raise ValueError(f"{context}: unexpected protein-altering kind {kind!r}")
        out.append((PROTEIN_ALTERING_CATEGORIES[kind], variant_key(entry)))
    return out


# =============================================================================
# Clinical covariates (primary site, tumour stage) from the metadata tables
# =============================================================================

_STAGE_PATTERN = re.compile(r"^(IV|III|II|I|[1-4])")
_STAGE_GROUP = {
    "I": "Early", "II": "Early", "1": "Early", "2": "Early",
    "III": "Late", "IV": "Late", "3": "Late", "4": "Late",
}
_SITE_LOOKUP = {
    raw: site for site, raw_labels in SITE_RAW_LABELS.items() for raw in raw_labels
}


def harmonize_tumor_stage(value: object) -> str:
    """Early (stage I-II) or Late (stage III-IV and unknown stage).

    Raw values as in Figure 1: '4A', '2', 'Stage IVA', 'IV', ...; sub-stage
    letters are dropped; the cohort missing codes (TW 888 / 999, Mutographs
    'Missing', blanks) and unparsable values are unknown stage, which is
    counted in the Late category.
    """
    if pd.isna(value):
        return "Late"
    text = str(value).strip().upper()
    if text.endswith(".0"):
        text = text[:-2]
    if text in STAGE_MISSING_TOKENS:
        return "Late"
    match = _STAGE_PATTERN.match(text.replace("STAGE", "").strip())
    if not match:
        return "Late"
    return _STAGE_GROUP[match.group(1)]


def harmonize_primary_site(value: object) -> str:
    """Buccal, Tongue or Others (blank -> Others; an unknown label raises)."""
    if pd.isna(value) or not str(value).strip():
        return "Others"
    text = str(value).strip().lower()
    if text not in _SITE_LOOKUP:
        raise ValueError(
            f"Unmapped primary-site label {value!r}: add it to SITE_RAW_LABELS"
        )
    return _SITE_LOOKUP[text]


def load_clinical_covariates(
    path: Path,
    cohort: str,
    normalize_sample_id,
) -> pd.DataFrame:
    """sample_key, Primary_site and Tumor_stage from a cohort metadata table."""
    table = pd.read_csv(path, sep="\t", low_memory=False)
    site_column = SITE_COLUMNS[cohort]
    stage_column = STAGE_COLUMNS[cohort]
    missing = [
        column
        for column in ["Patient", site_column, stage_column]
        if column not in table.columns
    ]
    if missing:
        raise ValueError(
            f"{cohort} metadata table {path} lacks column(s) {missing}, needed "
            "for the panel b covariates primary site and tumour stage. Pass "
            "the new metadata table for this cohort as --profile-*."
        )
    return pd.DataFrame(
        {
            "sample_key": table["Patient"].map(normalize_sample_id),
            "Primary_site": table[site_column].map(harmonize_primary_site),
            "Tumor_stage": table[stage_column].map(harmonize_tumor_stage),
        }
    )


# =============================================================================
# Data assembly
# =============================================================================

def assemble_one_hit_data(
    onco: ModuleType,
    status_paths: Mapping[str, Path],
    profile_paths: Mapping[str, Path],
    minimum_count: int,
) -> Tuple[pd.DataFrame, Dict[str, str], List[str], Dict[str, object]]:
    """Merge status and profile tables and derive one-hit, LOH and biallelic layers."""
    status_tables = [onco.load_status(status_paths[c], c) for c in COHORT_ORDER]
    profile_tables = [onco.load_profile(profile_paths[c], c) for c in COHORT_ORDER]
    clinical_tables = [
        load_clinical_covariates(profile_paths[c], c, onco.normalize_sample_id)
        for c in COHORT_ORDER
    ]
    roles = onco.infer_roles(status_tables)

    # Composite-call status tables carry {gene}_definitions for every tumour
    # suppressor. The three cohorts must come from the same driver-script version.
    global COMPOSITE_FORMAT
    tsg_genes = [gene for gene, role in roles.items() if role == "TSG"]
    has_definitions = {
        cohort: [f"{gene}_definitions" in table.columns for gene in tsg_genes]
        for cohort, table in zip(COHORT_ORDER, status_tables)
    }
    if any(any(flags) != all(flags) for flags in has_definitions.values()) or len(
        {all(flags) for flags in has_definitions.values()}
    ) != 1:
        raise ValueError(
            "The status tables come from different versions of oscc_driver_status.py "
            "({gene}_definitions present in: "
            + ", ".join(c for c, flags in has_definitions.items() if any(flags))
            + "). Rerun oscc_driver_status.py for all three cohorts."
        )
    COMPOSITE_FORMAT = all(next(iter(has_definitions.values())))
    COMPOSITE_ROWS.clear()
    SV_AUDIT_ROWS.clear()
    if COMPOSITE_FORMAT:
        # Whole-gene and partial homozygous deletion are separate categories.
        MECHANISM_DISPLAY_LABELS["Homozygous deletion"] = "HomDel (whole gene)"
        BIALLELIC_MECHANISM_DISPLAY_LABELS["Homozygous deletion"] = "HomDel (whole gene)"

    merged = []
    status_without_metadata: List[str] = []
    for cohort, status_df, profile_df, clinical_df in zip(
        COHORT_ORDER, status_tables, profile_tables, clinical_tables
    ):
        # Checked per cohort: after concatenation, another cohort's columns
        # would mask a missing column.
        missing_columns = [
            f"{gene}_protein_altering"
            for gene, role in roles.items()
            if role == "TSG" and f"{gene}_protein_altering" not in status_df.columns
        ]
        if missing_columns:
            raise ValueError(
                f"{cohort} status table {status_paths[cohort]} lacks protein-"
                f"altering columns ({', '.join(missing_columns[:3])}, ...). Rerun "
                "oscc_driver_status.py with the version that writes "
                "{gene}_protein_altering."
            )
        status_ids = set(status_df["sample_key"])
        profile_ids = set(profile_df["sample_key"])
        if (status_ids - profile_ids) and not (profile_ids - status_ids):
            # Patients with a status row but no row in the metadata
            # table are left out of every figure and table, and reported.
            absent = ~status_df["sample_key"].isin(profile_ids)
            status_without_metadata.extend(
                f"{cohort}:{sample}" for sample in status_df.loc[absent, "sample_original"]
            )
            status_df = status_df.loc[~absent].copy()
            status_ids = set(status_df["sample_key"])
        if status_ids != profile_ids:
            raise ValueError(
                f"{cohort} status/profile mismatch. Missing profile IDs: "
                f"{sorted(status_ids - profile_ids)[:10]}; extra profile IDs: "
                f"{sorted(profile_ids - status_ids)[:10]}"
            )
        profile_payload = profile_df.drop(columns="cohort").merge(
            clinical_df, on="sample_key", how="left", validate="one_to_one"
        )
        overlap = sorted(
            (set(profile_payload.columns) - {"sample_key"}).intersection(status_df.columns)
        )
        merged.append(
            status_df.drop(columns=overlap, errors="ignore").merge(
                profile_payload, on="sample_key", how="left", validate="one_to_one"
            )
        )
    df = pd.concat(merged, ignore_index=True)

    derived: Dict[str, list] = {}
    audit = {
        "cn_missing": [],
        "not_preferred": 0,
        "germline_only_biallelic": [],
        "incomplete": {},
        "status_without_metadata": status_without_metadata,
    }

    def put(key: str, value) -> None:
        derived.setdefault(key, []).append(value)

    global X_LINKED_GENES, X_AUDIT_ROWS
    X_LINKED_GENES = {gene for gene in roles if is_x_linked(df, gene)}
    X_AUDIT_ROWS = []
    X_RULE_SOURCES.clear()
    audit["x_linked_genes"] = sorted(X_LINKED_GENES)
    audit["x_linked_oncogenes"] = sorted(g for g in X_LINKED_GENES if roles[g] != "TSG")

    for _, row in df.iterrows():
        sample = row["sample_original"]
        for gene, role in roles.items():
            context = f"{row['cohort']} {sample} / {gene}"
            missing_sources = str(row.get(f"{gene}_missing_sources", ".")).strip()
            if missing_sources not in {"", ".", "nan"}:
                # Counted as not altered for the missing layer; reported below.
                for source in missing_sources.split("|"):
                    audit["incomplete"][source] = audit["incomplete"].get(source, 0) + 1
            cn = parse_cn(row[f"{gene}_CN"], context)
            if not cn["CN_EVALUABLE"]:
                audit["cn_missing"].append(context)
            hit_types = []

            if role == "TSG":
                qualifying = parse_mutations(row[f"{gene}_mutation"], TSG_MUTATION_KINDS, context)
                protein_altering = parse_protein_altering(
                    row[f"{gene}_protein_altering"], context
                )
                missing_keys = set(_mutation_keys(row[f"{gene}_mutation"])) - {
                    key for _, key in protein_altering
                }
                if missing_keys:
                    raise AssertionError(
                        f"{context}: qualifying mutation(s) {sorted(missing_keys)} "
                        "are not listed as protein-altering"
                    )
                audit["not_preferred"] += len(
                    _entries(row.get(f"{gene}_protein_altering_not_preferred", "."))
                )
                strict_svs = parse_strict_svs(row[f"{gene}_SV"])
                germline = _germline_keys(row.get(f"{gene}_germline", "."))
                somatic = _mutation_keys(row[f"{gene}_mutation"])

                # Call of the autosomal rules: the status table's own call, or
                # for an X-linked gene its *_autosomal_rule columns, if present.
                x_in_status = bool(
                    gene in X_LINKED_GENES
                    and f"{gene}_status_autosomal_rule" in row.index
                    and pd.notna(row[f"{gene}_status_autosomal_rule"])
                )
                autosomal_status = row[
                    f"{gene}_status_autosomal_rule" if x_in_status else f"{gene}_status"
                ]
                autosomal_flag = row[
                    f"{gene}_inactivated_autosomal_rule" if x_in_status else f"{gene}_inactivated"
                ]
                table_evidence = _entries(row.get(f"{gene}_evidence", "."))
                # The original rule (LOH / zero copies
                # over any CDS base, several mechanisms per call) is rebuilt and
                # compared with the table: its own call or, in a composite-call
                # table, {gene}_status_original_rule.
                original_status = (
                    row[f"{gene}_status_original_rule"] if COMPOSITE_FORMAT else autosomal_status
                )
                original_flag = (
                    row[f"{gene}_inactivated_original_rule"] if COMPOSITE_FORMAT else autosomal_flag
                )
                rebuilt = rebuild_tsg_mechanisms(
                    {
                        "LOH": cn["RAW_MINOR_ZERO"],
                        "HOMDEL": cn["HOMDEL"],
                        "MUTATION": bool(qualifying),
                        "SV": bool(strict_svs),
                        "SV_LOSS_PAIRABLE": bool(
                            parse_loss_pairable_svs(row[f"{gene}_SV"], context)
                        ),
                        "GERMLINE": bool(germline),
                        "DISTINCT_SOMATIC": any(key not in germline for key in somatic),
                    }
                )
                expected = onco.parse_mechanisms(original_status, "TSG")
                if set(rebuilt) != set(expected):
                    raise AssertionError(
                        f"{context}: mechanisms rebuilt from single events "
                        f"{sorted(rebuilt)} != status {sorted(expected)} "
                        f"({original_status})"
                    )
                biallelic = int(pd.to_numeric(original_flag) == 1)
                if biallelic != int(bool(expected)):
                    raise AssertionError(f"{context}: inactivated flag disagrees with status")
                original_call = {
                    "flag": biallelic,
                    "status": str(original_status),
                    "mechanisms": tuple(expected),
                }
                composite_events: Dict[str, object] = {}
                mutation_records: List[Dict[str, str]] = []
                sv_records: List[Dict[str, object]] = []
                boundary_note = False
                if COMPOSITE_FORMAT:
                    # Composite calls: primary mechanism, every mechanism and
                    # the boundary note are rebuilt from the single events.
                    mutation_records = parse_evidence_entries(
                        row[f"{gene}_mutation_evidence"], context
                    )
                    germline_records = parse_evidence_entries(
                        row.get(f"{gene}_germline_evidence", "."), context
                    )
                    # The same variants (two rows of one variant give one
                    # evidence entry: the variant sets are compared).
                    if {r["key"] for r in mutation_records} != set(somatic) or {
                        r["key"] for r in germline_records
                    } != set(germline):
                        raise AssertionError(
                            f"{context}: the evidence columns do not list the same "
                            "variants as the mutation / germline columns"
                        )
                    x_male_gene = gene in X_LINKED_GENES and str(row["Sex"]) == "Male"
                    for record in mutation_records:
                        check_retained_allele(record, 1 if x_male_gene else 2, context)
                    sv_records = parse_sv_records(row[f"{gene}_SV"], context, True)
                    if cn["CN_EVALUABLE"] and (
                        cn["HOMDEL_CLASS"] is None or cn["LOH_CLASS"] is None
                        or cn["HOMDEL_BP"] is None or cn["LOH_BP"] is None
                    ):
                        raise ValueError(
                            f"{context}: no minor_zero_CDS_bp / homdel_CDS_bp / class fields in "
                            "the CN column; rerun oscc_driver_status.py (current version)"
                        )
                    for record in sv_records:
                        # Pairing needs nMinor = 0 inside a segment over the CDS
                        # (any strict SV); a strict SV that is not a deletion
                        # pairs exactly then.
                        if record["strict"] and (
                            (record["pairs"] and not cn["RAW_MINOR_ZERO"])
                            or (
                                record["svtype"].upper() != "DEL"
                                and record["pairs"] != bool(cn["RAW_MINOR_ZERO"])
                            )
                        ):
                            raise AssertionError(
                                f"{context}: pairs_with_LOH disagrees with the CN column "
                                f"(minor_zero_CDS_fraction={cn['LOH_FRACTION']}): {record['label']}"
                            )
                    composite_events = {
                        "HOMDEL_CLASS": cn["HOMDEL_CLASS"],
                        "HOMDEL_BP": cn["HOMDEL_BP"],
                        "LOH_CLASS": cn["LOH_CLASS"],
                        "LOH_BP": cn["LOH_BP"],
                        "MUTATION_STATES": [autosomal_locus_state(r) for r in mutation_records],
                        "GERMLINE_STATES": [autosomal_locus_state(r) for r in germline_records],
                        "SVS": sv_records,
                        "GERMLINE": bool(germline),
                        "DISTINCT_SOMATIC": any(key not in germline for key in somatic),
                    }
                    rebuilt_composite = rebuild_composite_mechanisms(composite_events, "locus")
                    table_primary = status_primary(autosomal_status, context)
                    if (rebuilt_composite[0] if rebuilt_composite else None) != table_primary:
                        raise AssertionError(
                            f"{context}: primary mechanism rebuilt from single events "
                            f"{rebuilt_composite[:1]} != status {autosomal_status}"
                        )
                    biallelic = int(pd.to_numeric(autosomal_flag) == 1)
                    if biallelic != int(bool(rebuilt_composite)):
                        raise AssertionError(f"{context}: inactivated flag disagrees with status")
                    pairing = [r for r in sv_records if r["strict"] and r["pairs"]]
                    boundary_note = bool(
                        "LOSS_CDS_DISRUPTING_SV" in rebuilt_composite
                        and all(r["boundary"] for r in pairing)
                    )
                    if not (gene in X_LINKED_GENES and str(row["Sex"]) == "Male"):
                        # The evidence column holds the call of the autosomal
                        # rules (in a male patient, of the X rule: checked below).
                        table_mechanisms = [
                            token for token in table_evidence if token in COMPOSITE_PRIMARY_DISPLAY
                        ]
                        if table_mechanisms != rebuilt_composite:
                            raise AssertionError(
                                f"{context}: mechanisms rebuilt from single events "
                                f"{rebuilt_composite} != evidence column {table_mechanisms}"
                            )
                        if boundary_note != ("SV_LOH_BOUNDARY_AT_BREAKPOINT" in table_evidence):
                            raise AssertionError(
                                f"{context}: LOH-boundary note rebuilt from the SV fields "
                                "differs from the evidence column"
                            )
                    # Conflict notes that follow from the fields of the table.
                    for note, holds in rebuild_composite_notes(
                        composite_events, rebuilt_composite
                    ).items():
                        if gene in X_LINKED_GENES and str(row["Sex"]) == "Male" and (
                            note == "MUTATION_OUTSIDE_LOH_SEGMENT"
                        ):
                            holds = False      # no LOH on the single X of a male patient
                        if holds != (note in table_evidence):
                            raise AssertionError(
                                f"{context}: note {note} rebuilt from the fields of the status "
                                f"table ({int(holds)}) differs from the evidence column"
                            )
                    if "ZERO_COPY" in composite_events["MUTATION_STATES"] and (
                        "MUTATION_IN_ZERO_COPY_SEGMENT" not in table_evidence
                    ):
                        raise AssertionError(
                            f"{context}: qualifying mutation at a zero-copy position without "
                            "the MUTATION_IN_ZERO_COPY_SEGMENT note"
                        )
                    expected = tuple(
                        COMPOSITE_PRIMARY_DISPLAY[name] for name in rebuilt_composite[:1]
                    )

                hit_types.extend(
                    label
                    for label in PROTEIN_ALTERING_CATEGORIES.values()
                    if any(category == label for category, _ in protein_altering)
                )
                if cn["HOMDEL"]:
                    hit_types.append(
                        PARTIAL_HOMDEL
                        if COMPOSITE_FORMAT and cn["HOMDEL_CLASS"] == "PARTIAL"
                        else "Homozygous deletion"
                    )
                if strict_svs:
                    hit_types.append("Coding SV")
                loh_value = np.nan if not cn["CN_EVALUABLE"] else int(cn["RAW_MINOR_ZERO"])
                somatic_mutation = False
                copies = np.nan
                two_hit = tuple(expected)
                inactivation_class = "biallelic" if biallelic else "."
                x_note = "."
                if gene in X_LINKED_GENES:
                    # Chromosome X: see the note at X_PAR_GRCH38.
                    cn_fields = _cn_fields(row[f"{gene}_CN"])
                    sex = str(row["Sex"])
                    before = {
                        "LOH": loh_value,
                        "inactivated": biallelic,
                        "mechanism": "|".join(expected) if expected else ".",
                    }
                    single_copy_events: List[str] = []
                    if sex == "Male":
                        # One constitutional copy: LOH is not defined; any
                        # qualifying alteration of that copy inactivates.
                        loh_value = np.nan
                        # Somatic events only; the mutation kinds are those of
                        # the two-hit rule. A mutation that is also a germline
                        # variant of the patient is not somatic: the status
                        # table says so if it carries the X rule, otherwise
                        # the variant keys are compared (as for Germline +
                        # Somatic Mutation).
                        if x_in_status:
                            somatic_mutation = bool(qualifying) and (
                                "X_MALE_MUTATION_SAME_AS_GERMLINE_NOT_COUNTED"
                                not in table_evidence
                            )
                        else:
                            somatic_mutation = bool(qualifying) and any(
                                key not in germline for key in somatic
                            )
                        # Composite-call tables: zero copies over the whole
                        # coding sequence is a standalone call (a mutation or
                        # SV reported with it is conflicting evidence).
                        whole_copy_loss = COMPOSITE_FORMAT and cn["HOMDEL_CLASS"] == "WHOLE"
                        single_copy_events = [
                            name
                            for name, present in (
                                ("deletion of the single copy", cn["HOMDEL"]),
                                ("mutation", somatic_mutation and not whole_copy_loss),
                                ("CDS-disrupting SV", bool(strict_svs) and not whole_copy_loss),
                            )
                            if present
                        ]
                        biallelic = int(bool(single_copy_events))
                        two_hit = (X_MALE_MECHANISM,) if biallelic else ()
                        inactivation_class = "hemizygous_X_male" if biallelic else "."
                        copies = pd.to_numeric(cn_fields.get("total_max"), errors="coerce")
                        if biallelic and not cn["HOMDEL"]:
                            if pd.isna(copies):
                                x_note = "uncertain: X copy number not evaluable"
                            elif copies >= X_MALE_GAIN_MIN_TOTAL_CN:
                                x_note = (
                                    f"uncertain: {copies:g} X copies at the gene; not "
                                    "evaluated whether every copy carries the alteration"
                                )
                        elif germline and not biallelic:
                            x_note = (
                                "uncertain: germline variant on the single X copy, "
                                "no somatic event; not counted"
                            )
                    elif sex == "Female":
                        if hit_types and not biallelic:
                            if not cn["CN_EVALUABLE"]:
                                x_note = "uncertain: X copy number not evaluable"
                            elif not cn["RAW_MINOR_ZERO"]:
                                x_note = (
                                    "uncertain: one hit without LOH; active-allele "
                                    "status unknown"
                                )
                            elif qualifying or strict_svs:
                                # Not two-hit although nMinor == 0: the LOH is
                                # the deletion called as the SV (one event).
                                x_note = (
                                    "uncertain: one hit, the LOH is the deletion "
                                    "itself; active-allele status unknown"
                                )
                    else:
                        # Sex not recorded: the call of the status table is
                        # kept but labelled, and LOH is not evaluable.
                        loh_value = np.nan
                        inactivation_class = "sex_not_recorded" if biallelic else "."
                        x_note = "uncertain: sex not recorded"
                    if x_in_status:
                        # The status table already carries the X rule: its
                        # call must equal the call rebuilt here.
                        X_RULE_SOURCES.add("oscc_driver_status.py (status tables)")
                        table_sex = str(row.get("profile_sex", "Unknown"))
                        if table_sex != sex:
                            raise ValueError(
                                f"{context}: the status table was made with sex "
                                f"{table_sex}, the profile table says {sex}. Rerun "
                                "oscc_driver_status.py with the current profile tables."
                            )
                        table_status = str(row[f"{gene}_status"])
                        table_flag = int(pd.to_numeric(row[f"{gene}_inactivated"]) == 1)
                        table_tokens = (
                            set(table_status[len("INACTIVATED_"):].split("+"))
                            if table_status.startswith("INACTIVATED_")
                            else set()
                        )
                        if sex == "Male":
                            rebuilt_tokens = {X_MALE_STATUS_TOKENS[e] for e in single_copy_events}
                            if COMPOSITE_FORMAT:
                                # Every mechanism is in the evidence column;
                                # the status names the first one (copy loss,
                                # mutation, SV).
                                evidence_tokens = set(table_evidence).intersection(
                                    X_MALE_STATUS_TOKENS.values()
                                )
                                if evidence_tokens != rebuilt_tokens:
                                    raise AssertionError(
                                        f"{context} (Male): single-copy events rebuilt "
                                        f"{sorted(rebuilt_tokens)} != evidence column "
                                        f"{sorted(evidence_tokens)}"
                                    )
                                rebuilt_tokens = {
                                    X_MALE_STATUS_TOKENS[e] for e in single_copy_events[:1]
                                }
                                if ("X_MALE_COPY_LOSS_PARTIAL_CDS" in table_evidence) != (
                                    cn["HOMDEL_CLASS"] == "PARTIAL"
                                ):
                                    raise AssertionError(
                                        f"{context}: partial X copy-loss flag differs from "
                                        "the CN column"
                                    )
                        else:
                            rebuilt_tokens = (
                                set(str(autosomal_status)[len("INACTIVATED_"):].split("+"))
                                if str(autosomal_status).startswith("INACTIVATED_")
                                else set()
                            )
                        if table_flag != biallelic or table_tokens != rebuilt_tokens:
                            raise AssertionError(
                                f"{context} ({sex}): X-rule call rebuilt from single events "
                                f"{sorted(rebuilt_tokens)} != status table "
                                f"{table_status} (inactivated={table_flag})"
                            )
                        multicopy_flags = X_MALE_MULTICOPY_FLAGS.intersection(table_evidence)
                        if bool(multicopy_flags) != ("X copies at the gene" in x_note):
                            raise AssertionError(
                                f"{context}: multi-copy flag differs from the status table"
                            )
                        # Composite-call tables answer the question from the
                        # read counts where they can.
                        if "X_MALE_MULTICOPY_ALL_COPIES_MUTANT" in multicopy_flags:
                            x_note = (
                                f"confirmed: {copies:g} X copies at the gene; the read "
                                "counts place the mutation on every copy"
                            )
                        elif "X_MALE_MULTICOPY_WILDTYPE_COPIES_REMAIN" in multicopy_flags:
                            x_note = (
                                f"uncertain: {copies:g} X copies at the gene; the read "
                                "counts show copies without the mutation"
                            )
                        # The status table flags a female single hit for the
                        # events it scores (qualifying mutation, strict SV);
                        # the note above also covers other one-hit alterations.
                        table_female_flag = (
                            "X_FEMALE_SINGLE_HIT_ACTIVE_ALLELE_UNKNOWN" in table_evidence
                        )
                        rebuilt_female_flag = bool(
                            sex == "Female" and not biallelic and (qualifying or strict_svs)
                        )
                        if table_female_flag != rebuilt_female_flag:
                            raise AssertionError(
                                f"{context}: female single-hit flag differs from the "
                                "status table"
                            )
                    else:
                        X_RULE_SOURCES.add(
                            "oncoplot_one_hit.py (status tables written before the X rule)"
                        )
                    X_AUDIT_ROWS.append(
                        {
                            "gene": gene,
                            "cohort": row["cohort"],
                            "sample": sample,
                            "sex": sex,
                            "X_copies_min": cn_fields.get("total_min", "NA"),
                            "X_copies_max": cn_fields.get("total_max", "NA"),
                            "nMajor_min": cn_fields.get("major_min", "NA"),
                            "nMinor_min": cn_fields.get("minor_min", "NA"),
                            "minor_zero_CDS_fraction": cn_fields.get(
                                "minor_zero_CDS_fraction", "NA"
                            ),
                            "WGD": cn_fields.get("WGD", "NA"),
                            "ploidy": cn_fields.get("ploidy", "NA"),
                            "ASCAT_label_status_table": cn_fields.get("ASCAT", "NA"),
                            "status_autosomal_rule": autosomal_status,
                            "status_status_table": row[f"{gene}_status"],
                            "one_hit": "+".join(hit_types) if hit_types else ".",
                            "LOH_before": before["LOH"],
                            "LOH_after": loh_value,
                            "inactivated_before": before["inactivated"],
                            "mechanism_before": before["mechanism"],
                            "inactivated_after": biallelic,
                            "class_after": inactivation_class,
                            "mechanism_after": (
                                "; ".join(single_copy_events)
                                if single_copy_events
                                else ("|".join(two_hit) if two_hit else ".")
                            ),
                            "note": x_note,
                        }
                    )
                if biallelic and not hit_types:
                    audit["germline_only_biallelic"].append(context)
                primary_token = "."
                confidence = "."
                if COMPOSITE_FORMAT:
                    # Final call, every loss definition and the confidence
                    # label, against the status table.
                    x_male = gene in X_LINKED_GENES and str(row["Sex"]) == "Male"
                    table_status = str(row[f"{gene}_status"])
                    table_flag = int(pd.to_numeric(row[f"{gene}_inactivated"]) == 1)
                    if table_flag != biallelic:
                        raise AssertionError(
                            f"{context}: final call rebuilt from single events ({biallelic}) "
                            f"!= {gene}_inactivated ({table_flag})"
                        )
                    primary_token = status_primary(table_status, context) or "."
                    definition_flags = parse_definition_flags(row[f"{gene}_definitions"], context)
                    for name in COMPOSITE_DEFINITIONS:
                        mechanisms = (
                            rebuild_x_male_mechanisms(composite_events, name, somatic_mutation)
                            if x_male
                            else rebuild_composite_mechanisms(composite_events, name)
                        )
                        if int(bool(mechanisms)) != definition_flags[name]:
                            raise AssertionError(
                                f"{context}: call under definition {name} rebuilt from single "
                                f"events ({int(bool(mechanisms))}) != status table "
                                f"({definition_flags[name]})"
                            )
                    if definition_flags["locus"] != biallelic:
                        raise AssertionError(
                            f"{context}: {gene}_definitions locus flag differs from the call"
                        )
                    confidence = str(row[f"{gene}_confidence"])
                    rebuilt_confidence = rebuild_confidence(
                        None if primary_token == "." else primary_token,
                        mutation_records,
                        boundary_note and not x_male,
                    )
                    if confidence != rebuilt_confidence:
                        raise AssertionError(
                            f"{context}: confidence rebuilt from the evidence fields "
                            f"({rebuilt_confidence}) != status table ({confidence})"
                        )
                    all_mechanisms = [
                        token for token in table_evidence
                        if token in COMPOSITE_PRIMARY_DISPLAY
                        or token in X_MALE_STATUS_TOKENS.values()
                    ]
                    notes = [token for token in table_evidence if token not in all_mechanisms]
                    panel_group = betel_panel_group(str(row["cohort"]), str(row["Betel"]))
                    COMPOSITE_ROWS.append(
                        {
                            "gene": gene,
                            "transcript": row.get(f"{gene}_driver_transcript", "."),
                            "cohort": row["cohort"],
                            "sample": sample,
                            "panel_group": panel_group or "TW (chewing status unknown)",
                            "X_linked": int(gene in X_LINKED_GENES),
                            "sex": str(row["Sex"]) if gene in X_LINKED_GENES else ".",
                            "one_hit": "+".join(hit_types) if hit_types else ".",
                            "qualifying_mutation": int(bool(qualifying)),
                            "LOH_any_CDS": loh_value,
                            "minor_zero_CDS_fraction": cn["LOH_FRACTION"],
                            "minor_zero_CDS_bp": ",".join(map(str, cn["LOH_BP"])),
                            "minor_zero_CDS_class": cn["LOH_CLASS"],
                            "minor_zero_CDS_50pct": int(_extent_at_least(cn["LOH_BP"], 0.5)),
                            "homdel_CDS_bp": ",".join(map(str, cn["HOMDEL_BP"])),
                            "homdel_CDS_bp_set_by_deletion_SV": cn["HOMDEL_BP_BY_SV"],
                            "homdel_CDS_class": cn["HOMDEL_CLASS"],
                            "status_original_rule": original_call["status"],
                            "inactivated_original_rule": original_call["flag"],
                            "status": table_status,
                            "inactivated": biallelic,
                            "inactivation_class": inactivation_class,
                            "primary_mechanism": primary_token,
                            "mechanisms_all": "+".join(all_mechanisms) if all_mechanisms else ".",
                            "notes": "|".join(notes) if notes else ".",
                            "confidence": confidence,
                            **{f"def_{name}": flag for name, flag in definition_flags.items()},
                            "mutation_evidence": row[f"{gene}_mutation_evidence"],
                            "SV": row[f"{gene}_SV"],
                            "germline": row.get(f"{gene}_germline", "."),
                        }
                    )
                    for record in sv_records:
                        fields = record["fields"]
                        SV_AUDIT_ROWS.append(
                            {
                                "gene": gene,
                                "transcript": row.get(f"{gene}_driver_transcript", "."),
                                "cohort": row["cohort"],
                                "sample": sample,
                                "SV_kind": record["kind"],
                                "SV_type": record["svtype"],
                                "coordinates": record["coordinates"],
                                "precise": int(record["precise"]),
                                "coding_disrupting_strict": int(record["strict"]),
                                "breakend_region": str(fields.get("consequence", ".")).replace(
                                    "breakend_region=", ""
                                ),
                                "mate_region_in_gene": fields.get("mate_region_in_driver", "."),
                                "interval_CDS_overlap_bp": fields.get("interval_CDS_overlap_bp", "."),
                                "read_support": fields.get("support", "."),
                                "pairs_with_LOH": fields.get("pairs_with_LOH", "."),
                                "LOH_boundary_at_breakend": fields.get(
                                    "LOH_boundary_at_breakend", "."
                                ),
                                "flank_CN": fields.get("flank_CN", "."),
                                "deleted_interval_min_total_CN": fields.get(
                                    "interval_in_CDS_span_min_total_CN", "."
                                ),
                                "gene_minor_zero_CDS_fraction": cn["LOH_FRACTION"],
                                "gene_homdel_CDS_class": cn["HOMDEL_CLASS"],
                                "gene_status": table_status,
                                "SV_is_primary_mechanism": int(
                                    record["strict"]
                                    and primary_token
                                    in {"LOSS_CDS_DISRUPTING_SV", "HEMIZYGOUS_X_CDS_DISRUPTING_SV"}
                                ),
                                "gene_confidence": confidence,
                                "SV_record": record["label"],
                            }
                        )
                put(f"__{gene}_loh", loh_value)
                put(f"__{gene}_biallelic", biallelic)
                # Two-hit mechanisms, for the biallelic-only figure.
                put(f"__{gene}_two_hit", "|".join(two_hit) if two_hit else ".")
                put(f"__{gene}_inactivation_class", inactivation_class)
                put(f"__{gene}_x_note", x_note)
                put(f"__{gene}_primary", primary_token)
                put(f"__{gene}_confidence", confidence)
                put(
                    f"__{gene}_homdel_class",
                    (cn["HOMDEL_CLASS"] or "NA") if COMPOSITE_FORMAT else "NA",
                )
            else:
                activating = parse_mutations(
                    row[f"{gene}_mutation"], ONCOGENE_MUTATION_KINDS, context
                )
                if activating:
                    hit_types.append("Hotspot mutation")
                if cn["AMP"]:
                    hit_types.append("Amplification")
                activated = int(pd.to_numeric(row[f"{gene}_activated"]) == 1)
                if activated != int(bool(hit_types)):
                    raise AssertionError(
                        f"{context}: hotspot/amplification {hit_types} disagree with "
                        f"{gene}_activated={activated} ({row[f'{gene}_status']})"
                    )
                put(f"__{gene}_loh", np.nan)
                put(f"__{gene}_biallelic", np.nan)
                put(f"__{gene}_two_hit", ".")
                put(f"__{gene}_inactivation_class", ".")
                put(f"__{gene}_x_note", ".")
                put(f"__{gene}_primary", ".")
                put(f"__{gene}_confidence", ".")
                put(f"__{gene}_homdel_class", "NA")

            summary = (
                None if not hit_types
                else hit_types[0] if len(hit_types) == 1
                else "Multiple"
            )
            put(f"__{gene}_summary", summary)
            put(f"__{gene}_strict", bool(hit_types))
            put(f"__{gene}_n_hit_types", len(hit_types))
            put(f"__{gene}_hit_types", "+".join(hit_types) if hit_types else ".")

    derived["log10_TMB"] = list(np.log10(df["TMB"].astype(float) + 1.0))
    # Added in one step (and copied) to avoid fragmenting the wide table.
    df = pd.concat([df, pd.DataFrame(derived, index=df.index)], axis=1).copy()

    # Genes: every panel gene altered in >= minimum_count patients, TSGs first,
    # each group by pooled altered count (as the oncoplot orders strict calls).
    pooled = {gene: int(df[f"__{gene}_strict"].sum()) for gene in roles}
    def ordered(role: str) -> List[str]:
        return sorted(
            [g for g, r in roles.items() if r == role and pooled[g] >= minimum_count],
            key=lambda g: (-pooled[g], g),
        )
    genes = ordered("TSG") + ordered("Oncogene")
    if not genes:
        raise ValueError("No genes passed --minimum-count")

    # Samples: cohort, TP53 altered, number of altered genes, TMB, ID.
    df["altered_gene_count_all"] = df[[f"__{g}_strict" for g in roles]].sum(axis=1)
    df["TP53_altered"] = df["__TP53_strict"].astype(int) if "__TP53_strict" in df else 0
    df["cohort_rank"] = df["cohort"].map({c: i for i, c in enumerate(COHORT_ORDER)})
    if SAMPLE_ORDER == "oncoprint":
        # Altered patients first for the first displayed gene, then the second,
        # and so on; TMB and ID break remaining ties.
        order_columns = [f"__{g}_strict" for g in genes]
        df = df.sort_values(
            ["cohort_rank"] + order_columns + ["TMB", "sample_key"],
            ascending=[True] + [False] * len(order_columns) + [False, True],
        ).reset_index(drop=True)
    else:
        df = df.sort_values(
            ["cohort_rank", "TP53_altered", "altered_gene_count_all", "TMB", "sample_key"],
            ascending=[True, False, False, False, True],
        ).reset_index(drop=True)
    return df, roles, genes, audit


# =============================================================================
# Figure variants: alteration definition, patient set and patient grouping
# =============================================================================

def set_alteration_mode(mode: str) -> None:
    """Switch the alteration categories used by the drawing functions."""
    global MECHANISM_ORDER, MECHANISM_COLORS, MECHANISM_DISPLAY_LABELS
    MECHANISM_ORDER = ALTERATION_MODES[mode]["order"]
    MECHANISM_COLORS = ALTERATION_MODES[mode]["colors"]
    MECHANISM_DISPLAY_LABELS = ALTERATION_MODES[mode]["display_labels"]


def biallelic_view(df: pd.DataFrame, roles: Mapping[str, str]) -> pd.DataFrame:
    """Copy of the table in which a tumour suppressor is altered only when it
    is biallelically inactivated (strict two-hit); cells carry the two-hit
    mechanism. Oncogene columns are unchanged."""
    out = df.copy()
    replaced = {}
    for gene, role in roles.items():
        if role != "TSG":
            continue
        mechanisms = [
            [] if value == "." else str(value).split("|")
            for value in df[f"__{gene}_two_hit"]
        ]
        altered = [bool(m) for m in mechanisms]
        if altered != list(df[f"__{gene}_biallelic"].astype(int).eq(1)):
            raise AssertionError(f"{gene}: two-hit mechanisms disagree with biallelic flag")
        replaced[f"__{gene}_summary"] = [
            None if not m else m[0] if len(m) == 1 else "Multiple" for m in mechanisms
        ]
        replaced[f"__{gene}_strict"] = altered
        replaced[f"__{gene}_n_hit_types"] = [len(m) for m in mechanisms]
        replaced[f"__{gene}_hit_types"] = [" | ".join(m) if m else "." for m in mechanisms]
    out = out.drop(columns=list(replaced))
    return pd.concat([out, pd.DataFrame(replaced, index=out.index)], axis=1).copy()


def ancestry_view(df: pd.DataFrame) -> pd.DataFrame:
    """Patients of the ancestry figure: TCGA and Mutographs, and of the TW
    cohort only never-chewers (Betel = Never)."""
    keep = df["cohort"].ne("TW") | df["Betel"].eq("Never")
    return df.loc[keep].copy()


def order_samples_and_genes(
    df: pd.DataFrame,
    roles: Mapping[str, str],
    minimum_count: int,
    block_column: str = "cohort",
    block_order: Sequence[str] = (),
) -> Tuple[pd.DataFrame, List[str]]:
    """Gene selection and patient order of assemble_one_hit_data, recomputed
    for a table whose alteration columns or patient set changed; patients are
    grouped by block_column (cohort, or ancestry for the ancestry figure)."""
    block_order = list(block_order) if len(block_order) else list(COHORT_ORDER)
    df = df.copy()
    pooled = {gene: int(df[f"__{gene}_strict"].sum()) for gene in roles}

    def ordered(role: str) -> List[str]:
        return sorted(
            [g for g, r in roles.items() if r == role and pooled[g] >= minimum_count],
            key=lambda g: (-pooled[g], g),
        )

    genes = ordered("TSG") + ordered("Oncogene")
    if not genes:
        raise ValueError("No genes passed --minimum-count")

    df["altered_gene_count_all"] = df[[f"__{g}_strict" for g in roles]].sum(axis=1)
    df["TP53_altered"] = df["__TP53_strict"].astype(int) if "__TP53_strict" in df else 0
    df["block_rank"] = df[block_column].map({b: i for i, b in enumerate(block_order)})
    if df["block_rank"].isna().any():
        raise ValueError(
            f"{block_column} values outside {block_order}: "
            f"{sorted(set(df.loc[df['block_rank'].isna(), block_column].astype(str)))}"
        )
    if SAMPLE_ORDER == "oncoprint":
        order_columns = [f"__{g}_strict" for g in genes]
        df = df.sort_values(
            ["block_rank"] + order_columns + ["TMB", "sample_key"],
            ascending=[True] + [False] * len(order_columns) + [False, True],
        ).reset_index(drop=True)
    else:
        df = df.sort_values(
            ["block_rank", "TP53_altered", "altered_gene_count_all", "TMB", "sample_key"],
            ascending=[True, False, False, False, True],
        ).reset_index(drop=True)
    return df, genes


def block_ranges(
    df: pd.DataFrame,
    column: str,
    order: Sequence[str],
) -> Tuple[List[Tuple[str, int, int]], List[int]]:
    """cohort_ranges for an arbitrary grouping column (patients already sorted)."""
    ranges = []
    boundaries = []
    start = 0
    for block in order:
        end = start + int(df[column].eq(block).sum())
        ranges.append((block, start, end))
        if end < len(df):
            boundaries.append(end)
        start = end
    return ranges, boundaries


# =============================================================================
# Statistics (oncoplot panel b method; covariates: age, sex, purity,
# ever/never smoking, ever/never drinking, primary site, tumour stage)
# =============================================================================

def build_adjusted_design_matrix(
    pair: pd.DataFrame,
    group_column: str,
    group_a: str,
) -> np.ndarray:
    """Identifiable adjusted design matrix for one group pair.

    The oncoplot's build_pairwise_design_matrix (intercept, group, age,
    purity, sex, smoking) with the additional categorical covariates of
    PANEL_B_CATEGORICAL_COVARIATES. A column is added only if the matrix
    keeps full rank.
    """
    columns = [
        np.ones(len(pair), dtype=float),
        pair[group_column].eq(group_a).astype(float).to_numpy(),
    ]

    def append_if_identifiable(values: np.ndarray) -> None:
        candidate = np.asarray(values, dtype=float)
        proposed = np.column_stack(columns + [candidate])
        if np.linalg.matrix_rank(proposed) == proposed.shape[1]:
            columns.append(candidate)

    for column in ["Age", "Tumor_purity"]:
        values = pair[column].to_numpy(dtype=float)
        standard_deviation = float(np.std(values))
        if standard_deviation > 0:
            append_if_identifiable(
                (values - float(np.mean(values))) / standard_deviation
            )

    append_if_identifiable(pair["Sex"].eq("Female").astype(float).to_numpy())

    for column, levels in PANEL_B_CATEGORICAL_COVARIATES:
        unexpected = sorted(set(pair[column].astype(str)) - set(levels))
        if unexpected:
            raise ValueError(f"Unexpected {column} value(s) {unexpected}")
        observed_levels = [level for level in levels if pair[column].eq(level).any()]
        for level in observed_levels[1:]:
            append_if_identifiable(pair[column].eq(level).astype(float).to_numpy())

    return np.column_stack(columns)


def fit_firth_logistic_damped(
    x: np.ndarray,
    y: np.ndarray,
    fixed_zero_index: object = None,
    maximum_iterations: int = 2000,
    tolerance: float = 1e-8,
) -> Tuple[np.ndarray, float, bool, int]:
    """The oncoplot's fit_firth_logistic, finished with half steps if needed.

    With the additional categorical covariates a level can be carried by a
    single patient of a group pair. That patient has leverage 1, for which the full
    Fisher-scoring step of fit_firth_logistic is twice the Newton step: the
    coefficient then alternates between two values and the fit never meets
    its convergence criterion. Half steps solve the same Firth score
    equations (same criterion: largest absolute adjusted score < tolerance)
    and converge; they are used only when the standard fit has not converged.
    """
    beta, penalized_log_likelihood, converged, iterations = fit_firth_logistic(
        x, y, fixed_zero_index=fixed_zero_index
    )
    if converged:
        return beta, penalized_log_likelihood, converged, iterations

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    free_indices = [
        index for index in range(x.shape[1]) if index != fixed_zero_index
    ]
    beta = np.array(beta, dtype=float)
    extra_iterations = 0
    for extra_iterations in range(1, maximum_iterations + 1):
        information, adjusted_score, _ = _firth_state(x, y, beta)
        score_free = adjusted_score[free_indices]
        if np.max(np.abs(score_free)) < tolerance:
            converged = True
            break
        step_free = np.linalg.solve(
            information[np.ix_(free_indices, free_indices)],
            score_free,
        )
        largest_step = float(np.max(np.abs(step_free)))
        if largest_step > 5.0:
            step_free *= 5.0 / largest_step
        beta[free_indices] += 0.5 * step_free
    penalized_log_likelihood = float(_firth_state(x, y, beta)[2])
    return beta, penalized_log_likelihood, converged, iterations + extra_iterations


def pairwise_firth_driver_tests_by_group(
    df: pd.DataFrame,
    genes: Sequence[str],
    group_column: str,
    group_label: str,
    comparisons: Sequence[Tuple[str, str]],
) -> pd.DataFrame:
    """Pairwise adjusted Firth tests for an arbitrary grouping variable.

    The oncoplot panel b model with covariates age, sex, tumour purity,
    ever/never smoking, ever/never drinking, primary site (Buccal / Tongue /
    Others) and tumour stage (Early / Late, unknown stage counted as Late).
    """
    required = [
        group_column,
        "Age",
        "Sex",
        "Tumor_purity",
        "Smoking",
        "Alcohol",
        "Primary_site",
        "Tumor_stage",
    ]
    require_columns(
        df,
        required,
        "combined table for pairwise Firth tests",
    )

    rows = []

    for gene in genes:
        outcome_column = f"__{gene}_strict"
        require_columns(
            df,
            [outcome_column],
            "combined table for pairwise Firth tests",
        )

        for group_a, group_b in comparisons:
            pair = df.loc[
                df[group_column].isin(
                    [group_a, group_b]
                ),
                [
                    group_column,
                    "Age",
                    "Sex",
                    "Tumor_purity",
                    "Smoking",
                    "Alcohol",
                    "Primary_site",
                    "Tumor_stage",
                    outcome_column,
                ],
            ].copy()

            pair = pair.loc[
                pair["Sex"].isin(
                    ["Male", "Female"]
                )
            ].dropna()

            y = pair[
                outcome_column
            ].astype(int).to_numpy(dtype=float)
            x = build_adjusted_design_matrix(
                pair,
                group_column,
                group_a,
            )

            event_a = int(
                pair.loc[
                    pair[group_column].eq(group_a),
                    outcome_column,
                ].sum()
            )
            event_b = int(
                pair.loc[
                    pair[group_column].eq(group_b),
                    outcome_column,
                ].sum()
            )
            n_a = int(
                pair[group_column].eq(group_a).sum()
            )
            n_b = int(
                pair[group_column].eq(group_b).sum()
            )

            coefficient = 0.0
            odds_ratio = 1.0
            p_value = 1.0
            converged = True
            full_iterations = 0
            restricted_iterations = 0

            if len(y) and 0 < int(y.sum()) < len(y):
                try:
                    (
                        full_beta,
                        full_log_likelihood,
                        full_converged,
                        full_iterations,
                    ) = fit_firth_logistic_damped(
                        x,
                        y,
                    )
                    (
                        _,
                        restricted_log_likelihood,
                        restricted_converged,
                        restricted_iterations,
                    ) = fit_firth_logistic_damped(
                        x,
                        y,
                        fixed_zero_index=1,
                    )
                    coefficient = float(
                        full_beta[1]
                    )
                    odds_ratio = float(
                        np.exp(
                            np.clip(
                                coefficient,
                                -50.0,
                                50.0,
                            )
                        )
                    )
                    likelihood_ratio = max(
                        0.0,
                        2.0
                        * (
                            full_log_likelihood
                            - restricted_log_likelihood
                        ),
                    )
                    p_value = float(
                        math.erfc(
                            math.sqrt(
                                likelihood_ratio / 2.0
                            )
                        )
                    )
                    converged = bool(
                        full_converged
                        and restricted_converged
                    )
                    if not converged:
                        p_value = np.nan
                except (
                    np.linalg.LinAlgError,
                    FloatingPointError,
                    ValueError,
                ):
                    converged = False
                    p_value = np.nan

            higher_group = (
                group_a
                if coefficient > 0
                else group_b
                if coefficient < 0
                else "."
            )

            rows.append(
                {
                    "gene": gene,
                    f"{group_label}_a": group_a,
                    f"{group_label}_b": group_b,
                    "n_a": n_a,
                    "events_a": event_a,
                    "frequency_a": (
                        event_a / n_a
                        if n_a
                        else np.nan
                    ),
                    "n_b": n_b,
                    "events_b": event_b,
                    "frequency_b": (
                        event_b / n_b
                        if n_b
                        else np.nan
                    ),
                    f"{group_label}_a_log_odds_coefficient": coefficient,
                    f"{group_label}_a_odds_ratio": odds_ratio,
                    "higher_adjusted_frequency": higher_group,
                    "p_value_penalized_lrt": p_value,
                    "model_converged": int(converged),
                    "full_iterations": full_iterations,
                    "restricted_iterations": restricted_iterations,
                }
            )

    results = pd.DataFrame(rows)
    results["p_value_holm_within_gene"] = np.nan

    for gene, group in results.groupby(
        "gene",
        sort=False,
    ):
        if len(group) != len(comparisons):
            raise AssertionError(
                f"Expected {len(comparisons)} pairwise tests for "
                f"{gene}; observed {len(group)}"
            )
        results.loc[
            group.index,
            "p_value_holm_within_gene",
        ] = holm_adjust(
            group["p_value_penalized_lrt"]
        )

    results["significant_holm_0.05"] = (
        results["model_converged"].eq(1)
        & results["p_value_holm_within_gene"].lt(
            PAIRWISE_HOLM_ALPHA
        )
    ).astype(int)
    results["figure_mark"] = results[
        "p_value_holm_within_gene"
    ].map(
        significance_stars
    )
    return results


def pairwise_firth_driver_tests(
    df: pd.DataFrame,
    genes: Sequence[str],
) -> pd.DataFrame:
    """Cohort-pair Firth tests of one-hit alteration (oncoplot panel b method)."""
    return pairwise_firth_driver_tests_by_group(
        df=df,
        genes=genes,
        group_column="cohort",
        group_label="cohort",
        comparisons=PAIRWISE_COHORT_COMPARISONS,
    )


# Copied unchanged from the oncoplot (uses this module's one-hit categories).
def mechanism_counts(
    df: pd.DataFrame,
    genes: Sequence[str],
):

    counts = pd.DataFrame(
        0,
        index=genes,
        columns=MECHANISM_ORDER,
        dtype=int,
    )

    totals = pd.Series(
        0,
        index=genes,
        dtype=int,
    )

    for gene in genes:

        values = (
            df[
                f"__{gene}_summary"
            ]
        )

        for (
            category,
            number,
        ) in values.value_counts(
            dropna=True
        ).items():

            counts.loc[
                gene,
                category,
            ] = int(number)

        totals.loc[
            gene
        ] = int(
            values.notna().sum()
        )

        if (
            int(
                counts.loc[
                    gene
                ].sum()
            )
            != int(
                totals.loc[
                    gene
                ]
            )
        ):

            raise AssertionError(
                f"Mechanism counts do not "
                f"sum for {gene}"
            )

    return (
        counts,
        totals,
    )


# =============================================================================
# Figure (oncoplot make_figure, reused with targeted edits)
# =============================================================================

def make_one_hit_figure(
    df: pd.DataFrame,
    roles: Mapping[str, str],
    genes: Sequence[str],
    output_prefix: Path,
    bottom_top_n: int,
    dpi: int,
    panel_b_groups: str = "betel",
    show_biallelic: bool = True,
    alteration: str = "one_hit",
    block_layout: str = "cohort",
    ancestry_groups: Sequence[str] = (),
    show_loh: bool = True,
) -> None:
    """Oncoplot make_figure with one-hit categories, LOH/biallelic layers.

    Figure variants: show_biallelic=False leaves out the biallelic dot
    (panel a), line (panel b) and legend entry. show_loh=False leaves out
    the LOH diamonds of panel b (and their legend entry); LOH in panel a
    still follows --loh-style. alteration ("one_hit" or
    "biallelic") names the alteration definition of df; the caller sets the
    matching categories with set_alteration_mode. block_layout="ancestry"
    groups the patients (already sorted) by ancestry instead of cohort and
    shows the cohort as a track. ancestry_groups: the panel b groups when
    panel_b_groups == "ancestry".

    Copied from oncoplot_TSG_oncogene_seperated_ver.py. Edits: no ancestry
    panel; LOH cell background and biallelic dot in panel a; LOH and biallelic
    markers in panel b; legend for these layers; one-hit validation. Panel b
    is drawn by draw_panel_b for the grouping panel_b_groups ("betel": TW
    chewer / TW non-chewer / TCGA / Mutographs; "cohort": TW / TCGA /
    Mutographs).
    """

    mpl.rcParams.update(
        {
            **FIGURE_FONT_RC,

            "font.size":
                5.5,

            "axes.linewidth":
                0.55,

            "xtick.major.width":
                0.45,

            "ytick.major.width":
                0.45,

            "xtick.major.size":
                2.0,

            "ytick.major.size":
                2.0,
        }
    )

    n_samples = len(df)

    n_genes = len(
        genes
    )

    counts, totals = (
        mechanism_counts(
            df,
            genes,
        )
    )

    # Panel b grouping, data (a copy; panel a uses df itself) and tests.
    grouping = panel_b_grouping(panel_b_groups, ancestry_groups)
    panel_df, panel_excluded, panel_group_sizes = prepare_panel_b_data(
        df,
        grouping,
    )
    pairwise_results = panel_b_tests(
        panel_df,
        genes,
        grouping,
    )

    significant_genes = set(
        pairwise_results.loc[
            pairwise_results[
                "significant_holm_0.05"
            ].eq(1),
            "gene",
        ]
    )

    # Patient blocks of panel a: cohorts, or ancestry groups.
    if block_layout == "ancestry":
        block_column = "Ancestry"
        block_colors = ANCESTRY_COLORS
        block_label = "Ancestry"
        ranges, boundaries = block_ranges(
            df,
            "Ancestry",
            [a for a in ANCESTRY_FIGURE_ORDER if df["Ancestry"].eq(a).any()],
        )
    else:
        block_column = "cohort"
        block_colors = COHORT_COLORS
        block_label = "Cohort"
        ranges, boundaries = (
            cohort_ranges(
                df
            )
        )

    # -------------------------------------------------------------------------
    # Figure canvas
    # -------------------------------------------------------------------------

    fig = plt.figure(
        figsize=(
            183 / 25.4,
            168 / 25.4,
        ),
        facecolor="white",
    )

    outer = GridSpec(
        6,
        2,
        figure=fig,

        height_ratios=[
            1.55,   # metadata tracks
            2.84,   # panel a
            0.18,   # small gap between a and b
            1.22,   # panel b
            0.83,   # cohort-label / legend breathing room
            1.22,   # legends
        ],

        width_ratios=[
            5.20,
            1.70,
        ],

        left=0.128,
        right=0.985,
        top=0.978,
        bottom=0.035,

        hspace=0.080,
        wspace=0.145,
    )

    # -------------------------------------------------------------------------
    # Top metadata tracks
    # -------------------------------------------------------------------------

    top_grid = (
        outer[
            0,
            0,
        ]
        .subgridspec(
            10,
            1,

            height_ratios=[
                0.43,
                1.18,
                0.31,
                0.31,
                0.31,
                0.31,
                0.31,
                0.31,
                0.31,
                0.31,
            ],

            hspace=0.035,
        )
    )

    top_axes = [
        fig.add_subplot(
            top_grid[index]
        )
        for index in range(10)
    ]

    (
        ax_cohort,
        ax_tmb,
        ax_ecdna,
        ax_wgd,
        ax_ancestry,
        ax_sex,
        ax_age,
        ax_smoking,
        ax_alcohol,
        ax_betel,
    ) = top_axes

    ax_matrix = fig.add_subplot(
        outer[
            1,
            0,
        ]
    )

    ax_right = fig.add_subplot(
        outer[
            1,
            1,
        ],
        sharey=ax_matrix,
    )

    ax_bottom = fig.add_subplot(
        outer[
            3,
            :,
        ]
    )

    ax_bottom_labels = fig.add_subplot(
        outer[
            4,
            :,
        ],
        sharex=ax_bottom,
    )

    ax_legend = fig.add_subplot(
        outer[
            5,
            :,
        ]
    )

    # -------------------------------------------------------------------------
    # Panel label a
    # -------------------------------------------------------------------------

    fig.text(
        0.010,
        0.986,
        "a",
        ha="left",
        va="top",
        fontsize=7.2,
        fontweight="normal",
    )

    # -------------------------------------------------------------------------
    # Metadata-label helper
    # -------------------------------------------------------------------------

    def track_label(
        ax: plt.Axes,
        label: str,
    ) -> None:

        ax.text(
            -0.020,
            0.5,
            label,
            transform=ax.transAxes,
            ha="right",
            va="center",
            fontsize=5.2,
            fontweight="normal",
            linespacing=0.9,
        )

    # -------------------------------------------------------------------------
    # Cohort track
    # -------------------------------------------------------------------------

    strip_axis(
        ax_cohort
    )

    ax_cohort.set_xlim(
        -0.5,
        n_samples - 0.5,
    )

    ax_cohort.set_ylim(
        0,
        1,
    )

    narrow_blocks = []

    for (
        cohort,
        start,
        end,
    ) in ranges:

        ax_cohort.add_patch(
            Rectangle(
                (
                    start - 0.5,
                    0,
                ),
                end - start,
                1,
                facecolor=(
                    block_colors[
                        cohort
                    ]
                ),
                edgecolor="white",
                linewidth=0.35,
            )
        )

        if (end - start) < NARROW_BLOCK_FRACTION * n_samples:
            # No room for the label inside the block: listed above the row.
            narrow_blocks.append(f"{cohort} n={end - start}")
            continue

        ax_cohort.text(
            (
                start
                + end
                - 1
            ) / 2,
            0.5,
            f"{cohort}  n={end - start}",
            ha="center",
            va="center",
            color="white",
            fontsize=5.6,
            fontweight="normal",
        )

    if narrow_blocks:
        ax_cohort.text(
            1.0,
            1.22,
            "   ".join(narrow_blocks),
            transform=ax_cohort.transAxes,
            ha="right",
            va="bottom",
            fontsize=4.6,
            color="0.25",
            clip_on=False,
        )

    track_label(
        ax_cohort,
        block_label,
    )

    # -------------------------------------------------------------------------
    # TMB
    # -------------------------------------------------------------------------

    strip_axis(
        ax_tmb
    )

    ax_tmb.set_xlim(
        -0.5,
        n_samples - 0.5,
    )

    tmb_log = np.log10(
        df["TMB"].to_numpy()
        + 1
    )

    ax_tmb.set_ylim(
        0,
        max(
            float(
                tmb_log.max()
            ),
            1e-6,
        )
        * 1.02,
    )

    ax_tmb.bar(
        np.arange(
            n_samples
        ),
        tmb_log,
        width=0.84,
        color=[
            block_colors[
                cohort
            ]
            for cohort
            in df[block_column]
        ],
        edgecolor="none",
    )

    # Display label: simply log10 rather than log10(x+1)
    track_label(
        ax_tmb,
        "TMB\nlog$_{10}$",
    )

    # -------------------------------------------------------------------------
    # Categorical tracks
    # -------------------------------------------------------------------------

    draw_track(
        ax_ecdna,
        df[
            "ecDNA_bin"
        ].tolist(),
        ECDNA_COLORS,
    )

    track_label(
        ax_ecdna,
        "ecDNA count",
    )


    draw_track(
        ax_wgd,
        df[
            "WGD"
        ].tolist(),
        WGD_COLORS,
    )

    track_label(
        ax_wgd,
        "WGD",
    )


    if block_layout == "ancestry":
        # Ancestry is the block row; this track shows the cohort instead.
        draw_track(
            ax_ancestry,
            df["cohort"].tolist(),
            COHORT_COLORS,
        )
        track_label(
            ax_ancestry,
            "Cohort",
        )
    else:
        draw_track(
            ax_ancestry,
            df[
                "Ancestry"
            ].tolist(),
            ANCESTRY_COLORS,
        )

        track_label(
            ax_ancestry,
            "Ancestry",
        )


    draw_track(
        ax_sex,
        df[
            "Sex"
        ].tolist(),
        SEX_COLORS,
    )

    track_label(
        ax_sex,
        "Sex",
    )


    draw_track(
        ax_age,
        df[
            "Age_bin"
        ].tolist(),
        AGE_COLORS,
    )

    track_label(
        ax_age,
        "Age",
    )


    draw_track(
        ax_smoking,
        df[
            "Smoking"
        ].tolist(),
        SMOKING_COLORS,
    )

    track_label(
        ax_smoking,
        "Smoking",
    )


    draw_track(
        ax_alcohol,
        df[
            "Alcohol"
        ].tolist(),
        ALCOHOL_COLORS,
    )

    track_label(
        ax_alcohol,
        "Alcohol",
    )


    draw_track(
        ax_betel,
        df[
            "Betel"
        ].tolist(),
        BETEL_COLORS,
    )

    track_label(
        ax_betel,
        "Betel quid",
    )

    # -------------------------------------------------------------------------
    # Cohort separators
    # -------------------------------------------------------------------------

    for boundary in boundaries:

        for ax in top_axes:

            ax.axvline(
                boundary - 0.5,
                color="black",
                linewidth=0.45,
            )

    # =========================================================================
    # PANEL A — ONCOPLOT
    # =========================================================================

    ax_matrix.set_xlim(
        -0.5,
        n_samples - 0.5,
    )

    ax_matrix.set_ylim(
        n_genes - 0.5,
        -0.5,
    )

    ax_matrix.set_xticks([])

    ax_matrix.set_yticks(
        np.arange(
            n_genes
        )
    )

    # Gene names on left.
    ax_matrix.set_yticklabels(
        genes,
        fontstyle="italic",
        fontsize=5.3,
    )

    ax_matrix.tick_params(
        axis="y",
        length=0,
        pad=3.2,
    )

    for spine in (
        "top",
        "right",
        "bottom",
    ):
        ax_matrix.spines[
            spine
        ].set_visible(False)

    ax_matrix.spines[
        "left"
    ].set_linewidth(0.5)

    # -------------------------------------------------------------------------
    # Matrix cells
    # -------------------------------------------------------------------------

    for (
        gene_index,
        gene,
    ) in enumerate(genes):

        # Alternating row background.
        if gene_index % 2 == 0:

            ax_matrix.add_patch(
                Rectangle(
                    (
                        -0.5,
                        gene_index - 0.5,
                    ),
                    n_samples,
                    1,
                    facecolor="#F6F6F6",
                    edgecolor="none",
                    zorder=0,
                )
            )

        for (
            sample_index,
            summary,
        ) in enumerate(
            df[
                f"__{gene}_summary"
            ]
        ):

            if pd.notna(summary):

                ax_matrix.add_patch(
                    Rectangle(
                        (
                            sample_index - 0.39,
                            gene_index - 0.34,
                        ),
                        0.78,
                        0.68,
                        facecolor=(
                            MECHANISM_COLORS[
                                str(summary)
                            ]
                        ),
                        edgecolor="none",
                        zorder=2,
                    )
                )

        # LOH (grey cell background) and biallelic inactivation (dot), TSGs.
        if roles[gene] == "TSG":
            loh_indices = np.flatnonzero(
                df[f"__{gene}_loh"].fillna(0).to_numpy() == 1
            )
            for sample_index in loh_indices:
                if LOH_MATRIX_STYLE == "background":
                    ax_matrix.add_patch(
                        Rectangle(
                            (
                                sample_index - 0.5,
                                gene_index - 0.5,
                            ),
                            1,
                            1,
                            facecolor=LOH_COLOR,
                            edgecolor="none",
                            zorder=1,
                        )
                    )
                elif LOH_MATRIX_STYLE == "strip":
                    # Thin line below the hit rectangle (y axis is inverted).
                    ax_matrix.add_patch(
                        Rectangle(
                            (
                                sample_index - 0.5,
                                gene_index + 0.37,
                            ),
                            1,
                            0.11,
                            facecolor="0.55",
                            edgecolor="none",
                            zorder=1,
                        )
                    )
            biallelic_indices = np.flatnonzero(
                df[f"__{gene}_biallelic"].fillna(0).to_numpy() == 1
            )
            if show_biallelic and len(biallelic_indices):
                ax_matrix.scatter(
                    biallelic_indices,
                    np.full(len(biallelic_indices), gene_index),
                    s=BIALLELIC_DOT_SIZE,
                    facecolor="white",
                    edgecolor="black",
                    linewidths=0.12,
                    zorder=4,
                )

    # -------------------------------------------------------------------------
    # Cohort separators inside oncoplot
    # -------------------------------------------------------------------------

    for boundary in boundaries:

        ax_matrix.axvline(
            boundary - 0.5,
            color="black",
            linewidth=0.55,
            zorder=5,
        )

    # -------------------------------------------------------------------------
    # TSG / oncogene group annotations
    # -------------------------------------------------------------------------

    tsg_count = sum(
        roles[gene] == "TSG"
        for gene in genes
    )

    if (
        0
        < tsg_count
        < n_genes
    ):

        ax_matrix.axhline(
            tsg_count - 0.5,
            color="black",
            linewidth=0.65,
            zorder=6,
        )

        # Category labels sit far enough left
        # not to crowd the individual gene labels.
        group_label_x = -0.108

        ax_matrix.text(
            group_label_x,
            (
                tsg_count
                - 1
            ) / 2,
            "Tumour suppressor genes",
            transform=(
                ax_matrix
                .get_yaxis_transform()
            ),
            rotation=90,
            ha="center",
            va="center",
            fontsize=5.2,
            fontweight="normal",
        )

        # Matrix y-axis is inverted.
        # Subtracting moves this label visually upward.
        oncogene_label_y = (
            tsg_count
            + (
                n_genes
                - tsg_count
                - 1
            ) / 2
            - 0.60
        )

        ax_matrix.text(
            group_label_x,
            oncogene_label_y,
            "Oncogenes",
            transform=(
                ax_matrix
                .get_yaxis_transform()
            ),
            rotation=90,
            ha="center",
            va="center",
            fontsize=5.2,
            fontweight="normal",
        )

    # =========================================================================
    # RIGHT-SIDE POOLED MECHANISM BARS
    # =========================================================================

    maximum_total = max(
        int(
            totals.max()
        ),
        1,
    )

    ax_right.set_ylim(
        n_genes - 0.5,
        -0.5,
    )

    # Must start at zero.
    ax_right.set_xlim(
        0,
        maximum_total * 1.16,
    )

    ax_right.set_yticks(
        np.arange(
            n_genes
        )
    )

    ax_right.tick_params(
        axis="y",
        left=False,
        labelleft=False,
        length=0,
    )

    ax_right.xaxis.tick_top()

    ax_right.xaxis.set_label_position(
        "top"
    )

    ax_right.tick_params(
        axis="x",
        labelsize=5.0,
        pad=1.5,
    )

    ax_right.set_xlabel(
        "Number of patients",
        fontsize=5.1,
        labelpad=2.5,
    )

    for spine in (
        "left",
        "right",
        "bottom",
    ):

        ax_right.spines[
            spine
        ].set_visible(False)

    ax_right.spines[
        "top"
    ].set_linewidth(0.5)

    # -------------------------------------------------------------------------
    # Pooled stacked bars
    # -------------------------------------------------------------------------

    for (
        gene_index,
        gene,
    ) in enumerate(genes):

        # Gene labels positioned outside plot without needing negative x values.
        ax_right.text(
            -0.055,
            gene_index,
            gene,
            transform=(
                ax_right
                .get_yaxis_transform()
            ),
            ha="right",
            va="center",
            fontsize=5.1,
            fontstyle="italic",
            clip_on=False,
        )

        left = 0

        for mechanism in MECHANISM_ORDER:

            value = int(
                counts.loc[
                    gene,
                    mechanism,
                ]
            )

            if value:

                ax_right.barh(
                    gene_index,
                    value,
                    left=left,
                    height=0.63,
                    color=(
                        MECHANISM_COLORS[
                            mechanism
                        ]
                    ),
                    edgecolor="white",
                    linewidth=0.25,
                )

                left += value

        ax_right.text(
            (
                int(
                    totals.loc[
                        gene
                    ]
                )
                + maximum_total
                * 0.017
            ),
            gene_index,
            str(
                int(
                    totals.loc[
                        gene
                    ]
                )
            ),
            ha="left",
            va="center",
            fontsize=5.0,
        )

    if (
        0
        < tsg_count
        < n_genes
    ):

        ax_right.axhline(
            tsg_count - 0.5,
            color="black",
            linewidth=0.65,
        )

    if not np.array_equal(
        ax_matrix.get_yticks(),
        ax_right.get_yticks(),
    ):

        raise AssertionError(
            "Matrix and pooled bars do not "
            "share identical row coordinates"
        )

    # =========================================================================
    # PANEL B (draw_panel_b; grouping from --panel-b-groups)
    # =========================================================================

    panel_b = draw_panel_b(
        ax=ax_bottom,
        ax_labels=ax_bottom_labels,
        panel_df=panel_df,
        grouping=grouping,
        roles=roles,
        genes=genes,
        totals=totals,
        results=pairwise_results,
        bottom_top_n=bottom_top_n,
        note=(
            "   ".join(
                f"{group} n={panel_group_sizes[group]}"
                for group in grouping["groups"]
            )
            if grouping["name"] == "ancestry"
            else None
        ),
        show_biallelic=show_biallelic,
        show_loh=show_loh,
    )
    selected_bottom = panel_b["selected"]
    ranked_bottom = panel_b["ranked"]

    # -------------------------------------------------------------------------
    # Panel b label
    # -------------------------------------------------------------------------

    matrix_bottom = (
        ax_matrix
        .get_position()
        .y0
    )

    bottom_top = (
        ax_bottom
        .get_position()
        .y1
    )

    fig.text(
        0.010,
        (
            matrix_bottom
            + bottom_top
        ) / 2,
        "b",
        ha="left",
        va="center",
        fontsize=7.2,
        fontweight="normal",
    )

    # =========================================================================
    # LEGENDS
    # =========================================================================

    ax_legend.axis(
        "off"
    )

    def observed(
        column: str,
        palette: Mapping[str, str],
        order: Sequence[str],
    ):

        present = set(
            df[column]
            .dropna()
            .astype(str)
        )

        return [
            (
                label,
                palette[
                    label
                ],
            )
            for label in order
            if label in present
        ]

    # -------------------------------------------------------------------------
    # Legend group helper
    # -------------------------------------------------------------------------

    def legend_group(
        title: str,
        items,
        x: float,
        y: float,
        group_width: float,
        columns: int = 1,
        column_width: float = 0.10,
        row_height: float = 0.105,
        item_left_pad: float = 0.0,
        label_fontsize: float = 4.9,
    ) -> None:
        """
        Draw a legend category:

                   Category title

        ____________________________________

        ■ item 1                 ■ item 2
        ■ item 3                 ■ item 4

        The title is centered over the complete category width.
        The separator line spans the full category footprint.
        """

        # Center the title over the category.
        title_x = (
            x
            + group_width / 2
        )

        # Keep the title slightly above its separator.
        title_y = (
            y
            + 0.005
        )

        ax_legend.text(
            title_x,
            title_y,
            title,
            transform=(
                ax_legend.transAxes
            ),
            ha="center",
            va="bottom",
            fontsize=5.3,
            fontweight="normal",
        )

        # Full-width separator rule.
        underline_y = (
            y
            - 0.032
        )

        ax_legend.plot(
            [
                x,
                x + group_width,
            ],
            [
                underline_y,
                underline_y,
            ],
            transform=(
                ax_legend.transAxes
            ),
            color="black",
            linewidth=0.45,
            clip_on=False,
        )

        # ---------------------------------------------------------------------
        # Items
        # ---------------------------------------------------------------------

        for (
            index,
            (
                label,
                color,
            ),
        ) in enumerate(items):

            row, column = divmod(
                index,
                columns,
            )

            item_x = (
                x
                + item_left_pad
                + column
                * column_width
            )

            item_y = (
                y
                - 0.155
                - row
                * row_height
            )

            ax_legend.add_patch(
                Rectangle(
                    (
                        item_x,
                        item_y
                        - 0.021,
                    ),
                    0.010,
                    0.042,
                    transform=(
                        ax_legend.transAxes
                    ),
                    facecolor=color,
                    edgecolor=(
                        "0.55"
                        if color
                        in {
                            "#F7F7F7",
                            "#F1F1F1",
                        }
                        else "none"
                    ),
                    linewidth=0.3,
                    clip_on=False,
                )
            )

            ax_legend.text(
                item_x
                + 0.014,
                item_y,
                label,
                transform=(
                    ax_legend.transAxes
                ),
                ha="left",
                va="center",
                fontsize=label_fontsize,
            )

    # -------------------------------------------------------------------------
    # Strict mechanism legend
    # -------------------------------------------------------------------------

    strict_items = [
        (
            MECHANISM_DISPLAY_LABELS.get(
                mechanism,
                mechanism,
            ),
            MECHANISM_COLORS[
                mechanism
            ],
        )
        for mechanism
        in MECHANISM_ORDER
        if (
            int(
                counts[
                    mechanism
                ].sum()
            )
            > 0
        )
    ]

    # -------------------------------------------------------------------------
    # Top legend row
    # -------------------------------------------------------------------------

    # Use the otherwise empty page margin to give the long strict-mechanism
    # labels more room. Reuse this exact footprint for the combined exposure
    # legend below so both left-hand legend sections align perfectly.
    left_legend_x = -0.075
    left_legend_width = 0.380

    legend_group(
        ALTERATION_MODES[alteration]["legend_title"],
        strict_items,

        x=left_legend_x,
        y=0.97,

        group_width=left_legend_width,

        columns=2,
        column_width=0.185,
        # Four rows fill the space above the exposure legend; with more
        # categories the rows are set closer so that the block keeps its height.
        row_height=0.105 * min(1.0, 4.0 / max(1, math.ceil(len(strict_items) / 2))),

        item_left_pad=0.008,

        label_fontsize=4.65,
    )


    legend_group(
        "WGD",

        observed(
            "WGD",
            WGD_COLORS,
            [
                "No",
                "Yes",
                "Unknown",
            ],
        ),

        x=0.325,
        y=0.97,

        group_width=0.065,

        item_left_pad=0.008,
    )


    legend_group(
        "Ancestry",

        observed(
            "Ancestry",
            ANCESTRY_COLORS,
            [
                "EAS",
                "EUR",
                "AFR",
                "AMR",
                "SAS",
                "Other/Unknown",
            ],
        ),

        x=0.410,
        y=0.97,

        group_width=0.155,

        columns=2,
        column_width=0.073,

        item_left_pad=0.006,
    )


    legend_group(
        "Sex",

        observed(
            "Sex",
            SEX_COLORS,
            [
                "Male",
                "Female",
                "Unknown",
            ],
        ),

        x=0.590,
        y=0.97,

        group_width=0.075,

        item_left_pad=0.010,
    )


    legend_group(
        "ecDNA count",

        [
            (
                key,
                ECDNA_COLORS[
                    key
                ],
            )
            for key in [
                "0",
                "1",
                "2-3",
                "4+",
            ]
        ],

        x=0.700,
        y=0.97,

        group_width=0.145,

        columns=2,
        column_width=0.068,

        item_left_pad=0.008,
    )


    legend_group(
        "Age (years)",

        observed(
            "Age_bin",
            AGE_COLORS,
            AGE_ORDER,
        ),

        x=0.865,
        y=0.97,

        group_width=0.135,

        columns=2,
        column_width=0.063,

        item_left_pad=0.004,
    )

    # -------------------------------------------------------------------------
    # Bottom legend row
    # -------------------------------------------------------------------------

    legend_group(
        "Smoking / Alcohol / Betel quid",

        [
            (
                "Never",
                SMOKING_COLORS["Never"],
            ),
            (
                "Ever",
                SMOKING_COLORS["Ever"],
            ),
            (
                "NA",
                BETEL_COLORS["Unknown"],
            ),
        ],

        x=left_legend_x,
        y=0.29,

        group_width=left_legend_width,

        columns=3,
        column_width=0.112,

        item_left_pad=0.018,
    )

    # LOH / biallelic legend: same geometry as legend_group, custom glyphs.
    layer_x = 0.410
    layer_width = 0.420
    layer_y = 0.29
    if show_loh:
        layer_items = [
            (LOH_LEGEND_TEXT[LOH_MATRIX_STYLE], "loh"),
        ]
    elif LOH_MATRIX_STYLE != "none":
        # No panel b diamond in this figure; LOH is drawn in panel a only.
        layer_items = [
            (LOH_LEGEND_TEXT_PANEL_A_ONLY[LOH_MATRIX_STYLE], "loh"),
        ]
    else:
        layer_items = []
    if layer_items or show_biallelic:
        ax_legend.text(
            layer_x + layer_width / 2,
            layer_y + 0.005,
            "Shown separately (tumour suppressors)",
            transform=ax_legend.transAxes,
            ha="center",
            va="bottom",
            fontsize=5.3,
            fontweight="normal",
        )
        ax_legend.plot(
            [layer_x, layer_x + layer_width],
            [layer_y - 0.032, layer_y - 0.032],
            transform=ax_legend.transAxes,
            color="black",
            linewidth=0.45,
            clip_on=False,
        )
    if show_biallelic:
        layer_items.append(
            ("Biallelic, strict two-hit (a: dot; b: black line)", "biallelic")
        )

    if block_layout == "ancestry":
        # Colours of the cohort track (the block row is keyed by "Ancestry").
        legend_group(
            "Cohort",
            [
                (cohort, COHORT_COLORS[cohort])
                for cohort in COHORT_ORDER
                if df["cohort"].eq(cohort).any()
            ],
            x=0.865,
            y=0.29,
            group_width=0.135,
            item_left_pad=0.008,
        )
    for item_index, (label, glyph) in enumerate(layer_items):
        item_x = layer_x + 0.008
        item_y = layer_y - 0.155 - item_index * 0.105
        if glyph == "loh":
            ax_legend.add_patch(
                Rectangle(
                    (item_x, item_y - 0.021),
                    0.010,
                    0.042,
                    transform=ax_legend.transAxes,
                    facecolor=LOH_COLOR,
                    edgecolor="none",
                    clip_on=False,
                )
            )
        else:
            ax_legend.scatter(
                [item_x + 0.005],
                [item_y],
                transform=ax_legend.transAxes,
                s=6.0,
                facecolor="white",
                edgecolor="black",
                linewidths=0.4,
                clip_on=False,
            )
        ax_legend.text(
            item_x + 0.014,
            item_y,
            label,
            transform=ax_legend.transAxes,
            ha="left",
            va="center",
            fontsize=4.9,
        )

    # =========================================================================
    # FINAL VALIDATION
    # =========================================================================

    if (
        ax_right.get_xlim()[0]
        != 0
    ):

        raise AssertionError(
            "Pooled patient-count axis "
            "must start at zero"
        )

    # -------------------------------------------------------------------------
    # Confirm all purple cells are real explicit multi-mechanism statuses
    # -------------------------------------------------------------------------

    multi_rows = []

    for gene in genes:
        n_types = df[f"__{gene}_n_hit_types"].to_numpy()
        is_multiple = df[f"__{gene}_summary"].eq("Multiple").to_numpy()
        if not np.array_equal(is_multiple, n_types >= 2):
            raise AssertionError(
                f"{gene}: 'Multiple' cells do not match >= 2 hit types"
            )
        for _, row in df.loc[is_multiple, ["sample_original", f"__{gene}_hit_types"]].iterrows():
            multi_rows.append(
                f"{row['sample_original']}\t{gene}\t{row[f'__{gene}_hit_types']}"
            )

    # =========================================================================
    # OUTPUT
    # =========================================================================

    output_prefix.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    paths = {
        "png":
            Path(
                f"{output_prefix}.png"
            ),

        "pdf":
            Path(
                f"{output_prefix}.pdf"
            ),

        "svg":
            Path(
                f"{output_prefix}.svg"
            ),

        "validation":
            Path(
                f"{output_prefix}.validation.txt"
            ),

        "pairwise_firth":
            Path(
                f"{output_prefix}.panel_b_pairwise_firth_holm.tsv"
            ),

        "legend":
            Path(
                f"{output_prefix}.legend.txt"
            ),
    }

    fig.savefig(
        paths[
            "png"
        ],
        dpi=dpi,
        facecolor="white",
    )

    fig.savefig(
        paths[
            "pdf"
        ],
        facecolor="white",
    )

    fig.savefig(
        paths[
            "svg"
        ],
        facecolor="white",
    )

    pairwise_results.insert(0, "panel_b_grouping", grouping["name"])
    pairwise_results.to_csv(
        paths["pairwise_firth"],
        sep="\t",
        index=False,
    )

    plt.close(
        fig
    )

    for key in [
        "png",
        "pdf",
        "svg",
        "pairwise_firth",
    ]:

        if (
            not paths[
                key
            ].is_file()
            or paths[
                key
            ].stat().st_size
            == 0
        ):

            raise IOError(
                f"Output not written correctly: "
                f"{paths[key]}"
            )

    # -------------------------------------------------------------------------
    # Validation report
    # -------------------------------------------------------------------------

    paths["legend"].write_text(
        figure_legend_text(
            n_patients=len(df),
            genes=genes,
            tsg_count=tsg_count,
            ranges=ranges,
            block_layout=block_layout,
            alteration=alteration,
            samples=list(df["sample_original"].astype(str)),
            panel_b_sentence=panel_b_legend_sentence(
                grouping,
                panel_group_sizes,
                len(panel_excluded),
                selected_bottom,
                alteration,
                show_loh,
            ),
        ),
        encoding="utf-8",
    )

    label_a = f"{grouping['label']}_a"
    label_b = f"{grouping['label']}_b"
    label_or = f"{grouping['label']}_a_odds_ratio"

    paths[
        "validation"
    ].write_text(
        "\n".join(
            [
                "OSCC one-hit gene-alteration figure validation report",
                "Authored size: 183 x 168 mm",
                f"Samples: {len(df)}",
                f"Displayed genes: {len(genes)}",
                f"TSGs: {tsg_count}",
                f"Oncogenes: {len(genes) - tsg_count}",
                (
                    "Patient blocks in panel a: "
                    + ", ".join(
                        f"{block} n={end - start}" for block, start, end in ranges
                    )
                    + (
                        " (ancestry figure: of the TW cohort only "
                        "never-chewers are included)"
                        if block_layout == "ancestry"
                        else ""
                    )
                ),
                ALTERATION_MODES[alteration]["definition"],
                (
                    "LOH and biallelic (strict two-hit) shown separately: PASS"
                    if show_biallelic
                    else "LOH shown separately; no biallelic (two-hit) "
                    "annotations in this figure"
                    if show_loh
                    else "No LOH diamonds in panel b and no biallelic "
                    "(two-hit) annotations in this figure"
                ),
                "Qualifying mutations contained in protein-altering set: PASS",
                "Strict mechanisms rebuilt from single events: PASS",
                (
                    "Composite calls (one primary mechanism; LOH at the mutation "
                    "position; whole-gene homozygous deletion standalone): primary "
                    "mechanism, every loss definition, conflict notes, multiplicity, "
                    "retained-allele class and confidence label recomputed from the "
                    "fields of the status tables: PASS (copy number, read counts and "
                    "SV pairing fields are taken from the status tables)"
                    if COMPOSITE_FORMAT
                    else "Composite calls: status tables written before the "
                    "composite-call revision (earlier rule; not rechecked)"
                ),
                "Oncogene activation rebuilt from single events: PASS",
                "'Multiple' cells have >= 2 hit types: PASS",
                "Status/profile joins: PASS",
                "Pooled alteration totals: PASS",
                "Matrix/right-bar row alignment: PASS",
                "Pooled patient-count axis starts at zero: PASS",
                "Panel b y-axis contains all bars, markers and brackets: PASS",
                (
                    f"Panel b grouping: {grouping['name']} ("
                    + ", ".join(
                        f"{group} n={panel_group_sizes[group]}"
                        for group in grouping["groups"]
                    )
                    + ")"
                ),
                (
                    "Panel b patients left out ("
                    + str(grouping.get("left_out_label", "TW, unknown chewing status"))
                    + "): "
                    + (
                        ", ".join(panel_excluded["sample_original"].astype(str))
                        if len(panel_excluded)
                        else "none"
                    )
                ),
                (
                    f"Panel b pairwise method: {len(grouping['comparisons'])} "
                    "direct Firth logistic regressions per gene; "
                    f"outcome={ALTERATION_MODES[alteration]['outcome']}; "
                    f"covariates={PANEL_B_COVARIATE_DESCRIPTION}; "
                    "test=penalized LRT; multiplicity=Holm "
                    f"across the {len(grouping['comparisons'])} group pairs "
                    "within each gene only"
                ),
                (
                    "Panel b genes shown: "
                    f"{len(selected_bottom)} "
                    f"({PANEL_B_RULE})"
                ),
                (
                    "Panel b significant genes: "
                    + (
                        ",".join(g for g in ranked_bottom if g in significant_genes)
                        if significant_genes
                        else "None"
                    )
                ),
                (
                    "Pairwise Firth model convergence: "
                    f"{int(pairwise_results['model_converged'].sum())}/"
                    f"{len(pairwise_results)}"
                ),
                "Output checks: PASS",
                "",
                "Significant adjusted pairwise comparisons:",
                *(
                    [
                        (
                            f"{row['gene']}\t{row[label_a]}_vs_{row[label_b]}"
                            f"\thigher={row['higher_adjusted_frequency']}"
                            f"\tOR_for_{row[label_a]}={row[label_or]:.6g}"
                            f"\tp={row['p_value_penalized_lrt']:.6g}"
                            f"\tp_holm={row['p_value_holm_within_gene']:.6g}"
                            f"\t{row['figure_mark']}"
                        )
                        for _, row in pairwise_results.loc[
                            pairwise_results["significant_holm_0.05"].eq(1)
                        ].iterrows()
                    ]
                    or ["None"]
                ),
                "",
                "Cells with multiple hit types:",
                *(multi_rows if multi_rows else ["None"]),
            ]
        )
        + "\n"
    )

    for path in paths.values():

        print(
            f"Wrote: {path}"
        )


# =============================================================================
# Panel b groupings: cohort (TW / TCGA / Mutographs) or betel (TW split by
# chewing status). Shared by the main figure and the standalone panel b.
# =============================================================================

def betel_panel_group(cohort: str, betel: str) -> object:
    """Panel group for one patient; None for TW with unknown chewing status."""
    if cohort != "TW":
        return cohort
    if betel == "Ever":
        return "TW chewer"
    if betel == "Never":
        return "TW non-chewer"
    return None


def panel_b_grouping(
    name: str,
    ancestry_groups: Sequence[str] = (),
) -> Dict[str, object]:
    """Describe a panel b grouping (resolved at run time: COHORT_ORDER is bound
    from the oncoplot module). ancestry_groups: the groups of the "ancestry"
    grouping (all pairs are compared)."""
    if name == "ancestry":
        groups = list(ancestry_groups)
        if len(groups) < 2:
            raise ValueError(
                "The ancestry panel b needs at least two ancestry groups; "
                f"got {groups}. Lower --ancestry-min-patients."
            )
        bar_width = min(0.205, 0.72 / len(groups))
        step = bar_width * 1.12
        return {
            "name": "ancestry",
            "column": "Ancestry",
            "groups": groups,
            "comparisons": [
                (groups[i], groups[j])
                for i in range(len(groups))
                for j in range(i + 1, len(groups))
            ],
            "label": "ancestry",
            "ylabel": "% of ancestry group",
            "offsets": {
                group: (index - (len(groups) - 1) / 2.0) * step
                for index, group in enumerate(groups)
            },
            "bar_width": bar_width,
            "left_out_label": "ancestry group below --ancestry-min-patients",
        }
    if name == "cohort":
        return {
            "name": "cohort",
            "column": "cohort",
            "groups": list(COHORT_ORDER),
            "comparisons": list(PAIRWISE_COHORT_COMPARISONS),
            "label": "cohort",
            "ylabel": "% of cohort",
            "offsets": dict(COHORT_PANEL_OFFSETS),
            "bar_width": COHORT_PANEL_BAR_WIDTH,
        }
    if name == "betel":
        groups = list(BETEL_PANEL_GROUPS)
        bar_width = min(0.205, 0.72 / len(groups))
        step = bar_width * 1.12
        return {
            "name": "betel",
            "column": BETEL_PANEL_GROUP_COLUMN,
            "groups": groups,
            "comparisons": list(BETEL_PANEL_COMPARISONS),
            "label": "group",
            "ylabel": "% of group",
            "offsets": {
                group: (index - (len(groups) - 1) / 2.0) * step
                for index, group in enumerate(groups)
            },
            "bar_width": bar_width,
        }
    raise ValueError(f"Unknown panel b grouping: {name}")


def prepare_panel_b_data(
    df: pd.DataFrame,
    grouping: Mapping[str, object],
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, int]]:
    """Table for panel b (a copy), patients left out, and group sizes."""
    column = str(grouping["column"])
    groups = list(grouping["groups"])

    if grouping["name"] == "cohort":
        panel = df.copy()
        excluded = df.iloc[0:0][["cohort", "sample_original"]].copy()
    elif grouping["name"] == "ancestry":
        in_groups = df[column].isin(groups)
        excluded = df.loc[~in_groups, ["cohort", "sample_original", column]].copy()
        panel = df.loc[in_groups].copy()
    else:
        require_columns(df, ["cohort", "Betel"], "combined table for the betel panel b")
        assigned = pd.Series(
            [betel_panel_group(c, b) for c, b in zip(df["cohort"], df["Betel"])],
            index=df.index,
            dtype=object,
        )
        excluded = df.loc[assigned.isna(), ["cohort", "sample_original", "Betel"]].copy()
        panel = df.loc[assigned.notna()].copy()
        panel[column] = assigned.loc[assigned.notna()].astype(str)

    missing = [group for group in groups if not panel[column].eq(group).any()]
    if missing:
        detail = (
            f" TW Betel values: "
            f"{df.loc[df['cohort'].eq('TW'), 'Betel'].value_counts().to_dict()}"
            if "Betel" in df.columns
            else ""
        )
        raise ValueError(
            f"Cannot draw panel b ({grouping['name']}): no patients in group(s) "
            f"{missing}.{detail}"
        )
    sizes = {group: int(panel[column].eq(group).sum()) for group in groups}
    return panel.reset_index(drop=True), excluded, sizes


def panel_b_tests(
    panel_df: pd.DataFrame,
    genes: Sequence[str],
    grouping: Mapping[str, object],
) -> pd.DataFrame:
    """Pairwise Firth tests for a panel b grouping (one row per gene and pair)."""
    return pairwise_firth_driver_tests_by_group(
        df=panel_df,
        genes=genes,
        group_column=str(grouping["column"]),
        group_label=str(grouping["label"]),
        comparisons=list(grouping["comparisons"]),
    )


def draw_panel_b(
    ax: plt.Axes,
    ax_labels: plt.Axes,
    panel_df: pd.DataFrame,
    grouping: Mapping[str, object],
    roles: Mapping[str, str],
    genes: Sequence[str],
    totals: Mapping[str, int],
    results: pd.DataFrame,
    bottom_top_n: int,
    note: object = None,
    show_biallelic: bool = True,
    show_loh: bool = True,
) -> Dict[str, object]:
    """Draw panel b (stacked one-hit bars per group, LOH diamonds, biallelic
    lines, significance brackets, group labels) into ax / ax_labels.
    show_biallelic=False leaves out the biallelic lines; show_loh=False
    leaves out the LOH diamonds.

    totals: pooled one-hit totals per gene, used to rank genes (so the gene
    set matches between groupings). Returns the genes shown, the ranking and
    the axis maximum.
    """
    column = str(grouping["column"])
    groups = list(grouping["groups"])
    comparisons = list(grouping["comparisons"])
    label = str(grouping["label"])
    offsets = dict(grouping["offsets"])
    bar_width = float(grouping["bar_width"])

    significant_genes = set(results.loc[results["significant_holm_0.05"].eq(1), "gene"])
    ranked = sorted(genes, key=lambda gene: (-int(totals[gene]), genes.index(gene)))
    # Prespecified rule (set in main()): genes one-hit altered in at least
    # --panel-b-min-percent of all patients; not the top N, not "if significant".
    selected = [gene for gene in ranked if gene in PANEL_B_GENES]

    def group_rows(group: str) -> pd.Series:
        return panel_df[column] == group

    def percentage(gene: str, group: str) -> float:
        rows = group_rows(group)
        return (
            100.0
            * int(panel_df.loc[rows, f"__{gene}_summary"].notna().sum())
            / int(rows.sum())
        )

    def layer_percentage(gene: str, group: str, layer: str) -> float:
        rows = group_rows(group)
        return (
            100.0
            * float(panel_df.loc[rows, f"__{gene}_{layer}"].fillna(0).sum())
            / int(rows.sum())
        )

    # The axis and the brackets must clear the highest bar or marker.
    tops = {
        (gene, group): max(
            [percentage(gene, group)]
            + (
                (
                    [layer_percentage(gene, group, "loh")]
                    if show_loh and gene not in X_LINKED_GENES
                    else []
                )
                + (
                    [layer_percentage(gene, group, "biallelic")]
                    if show_biallelic
                    else []
                )
                if roles[gene] == "TSG"
                else []
            )
        )
        for gene in selected
        for group in groups
    }

    significant_comparisons = {
        gene: results.loc[
            results["gene"].eq(gene) & results["significant_holm_0.05"].eq(1)
        ].set_index([f"{label}_a", f"{label}_b"])
        for gene in selected
    }

    # Bracket offsets are in percentage units, tuned for a 0-50% axis. When
    # the axis is taller they are scaled by axis_max / 50 so their physical
    # spacing stays the same. The headroom also covers the stars drawn above
    # the top bracket (text offset plus glyph height) so they cannot run into
    # the gene names.
    star_allowance = SIGNIFICANCE_TEXT_OFFSET + 3.0

    def axis_maximum(scale: float) -> float:
        content = max(
            max(tops[(gene, group)] for group in groups)
            + (
                scale
                * (
                    SIGNIFICANCE_LINE_BASE_OFFSET
                    + SIGNIFICANCE_TOP_PADDING
                    + star_allowance
                    + SIGNIFICANCE_LEVEL_SPACING
                    * (len(significant_comparisons[gene]) - 1)
                )
                if len(significant_comparisons[gene])
                else 0.0
            )
            for gene in selected
        )
        return max(50.0, float(np.ceil(content / 10.0) * 10.0))

    axis_max = axis_maximum(1.0)
    for _ in range(20):
        expanded = axis_maximum(axis_max / 50.0)
        if expanded <= axis_max:
            break
        axis_max = expanded
    bracket_scale = axis_max / 50.0
    line_base_offset = SIGNIFICANCE_LINE_BASE_OFFSET * bracket_scale
    level_spacing = SIGNIFICANCE_LEVEL_SPACING * bracket_scale
    text_offset = SIGNIFICANCE_TEXT_OFFSET * bracket_scale

    centers = np.arange(len(selected), dtype=float)

    ax.set_xlim(-0.55, len(selected) - 0.45)
    ax.set_ylim(0, axis_max)
    ax.set_xticks([])
    # Ticks and the axis line stop at 100%; space above is bracket headroom.
    ax.set_yticks(np.arange(0.0, min(axis_max, 100.0) + 0.1, 10.0))
    ax.tick_params(axis="y", labelsize=5.0, pad=1.5)
    ax.set_ylabel(str(grouping["ylabel"]), fontsize=5.2, labelpad=2)
    ax.grid(False)
    for spine in ("top", "right", "bottom"):
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_linewidth(0.5)
    ax.spines["left"].set_bounds(0.0, min(axis_max, 100.0))

    ax.text(
        0.995,
        0.985,
        PANEL_B_COVARIATE_LABEL + (f"\n{note}" if note else ""),
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=4.3,
        color="0.30",
        linespacing=1.3,
    )

    ax_labels.set_xlim(ax.get_xlim())
    ax_labels.set_ylim(0, 1)
    strip_axis(ax_labels)

    for gene_index, gene in enumerate(selected):
        center = centers[gene_index]
        ax.text(
            center,
            1.04,
            gene,
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="bottom",
            fontsize=5.1,
            fontstyle="italic",
            fontweight="normal",
            clip_on=False,
        )

        for group in groups:
            sub = panel_df.loc[group_rows(group)]
            value_counts = sub[f"__{gene}_summary"].value_counts(dropna=True)
            x_position = center + offsets[group]
            bottom = 0.0
            for mechanism in MECHANISM_ORDER:
                part = 100.0 * int(value_counts.get(mechanism, 0)) / len(sub)
                if part > 0:
                    ax.bar(
                        x_position,
                        part,
                        bottom=bottom,
                        width=bar_width,
                        color=MECHANISM_COLORS[mechanism],
                        edgecolor="white",
                        linewidth=0.25,
                    )
                bottom += part

            if roles[gene] == "TSG":
                # Biallelic: black line across the bar; LOH: grey diamond.
                biallelic_percentage = layer_percentage(gene, group, "biallelic")
                loh_percentage = layer_percentage(gene, group, "loh")
                if show_biallelic:
                    ax.plot(
                        [x_position - bar_width / 2.0, x_position + bar_width / 2.0],
                        [biallelic_percentage, biallelic_percentage],
                        color="black",
                        linewidth=0.75,
                        solid_capstyle="butt",
                        zorder=4,
                    )
                # No LOH diamond for X-linked genes (male patients carry one X).
                if show_loh and gene not in X_LINKED_GENES:
                    ax.scatter(
                        [x_position],
                        [loh_percentage],
                        marker="D",
                        s=4.0,
                        facecolor=LOH_COLOR,
                        edgecolor="0.35",
                        linewidths=0.35,
                        zorder=5,
                        clip_on=False,
                    )

            ax_labels.text(
                x_position,
                0.98,
                group,
                ha="center",
                va="top",
                rotation=90,
                fontsize=5.0,
                color="black",
            )

        bar_height = max(tops[(gene, group)] for group in groups)
        significance_level = 0
        for group_a, group_b in comparisons:
            if (group_a, group_b) not in significant_comparisons[gene].index:
                continue
            x_a = center + offsets[group_a]
            x_b = center + offsets[group_b]
            line_y = bar_height + line_base_offset + significance_level * level_spacing
            ax.plot(
                [x_a, x_b],
                [line_y, line_y],
                color="black",
                linewidth=0.55,
                solid_capstyle="butt",
                clip_on=False,
            )
            ax.text(
                (x_a + x_b) / 2.0,
                line_y + text_offset,
                significant_comparisons[gene].loc[(group_a, group_b), "figure_mark"],
                ha="center",
                va="bottom",
                fontsize=5.1,
                fontweight="normal",
                color="black",
                clip_on=False,
            )
            significance_level += 1

    return {
        "selected": selected,
        "ranked": ranked,
        "significant_genes": significant_genes,
        "axis_max": axis_max,
    }


def driver_count_sentence() -> str:
    """Why the gene numbers differ: discovered, scored, compared in panel b."""
    n_discovery = N_SCORED_GENES + len(DISCOVERY_GENES_NOT_SCORED)
    return (
        f"Driver genes: {n_discovery} called by IntOGen in the pooled cohort (at least "
        "one individual method; calls supported only by the combined score are "
        f"not used); {N_SCORED_GENES} scored ("
        + " and ".join(DISCOVERY_GENES_NOT_SCORED)
        + " are not evaluated by the driver-status pipeline); "
        f"{len(PANEL_B_GENES)} altered (one hit) in \u2265{PANEL_B_MIN_PERCENT:g}% of the "
        f"{N_PATIENTS_ALL} patients (\u2265{PANEL_B_MIN_COUNT}), which are the genes "
        "compared in b and tested for mutual exclusivity and co-occurrence."
    )


def x_linked_sentence(
    genes: Sequence[str], alteration: str, samples: Sequence[str] = ()
) -> str:
    """Legend sentence on the chromosome X rule and its limits ("" if no
    X-linked gene is shown). samples: the patients of the figure (for the
    count of uncertain male calls; all patients if empty)."""
    shown = [gene for gene in genes if gene in X_LINKED_GENES]
    if not shown:
        return ""
    names = " and ".join(shown) if len(shown) <= 2 else ", ".join(shown)
    verb = "is" if len(shown) == 1 else "are"
    sex_source = (
        " Sex is the recorded clinical sex and was not verified from the "
        "sequencing data."
    )
    if alteration == "one_hit":
        return (
            f"{names} {verb} X-linked: male patients carry one X chromosome, so "
            "LOH is not called in them"
            + (" and no LOH is shown for X-linked genes in b." if PANEL_B_SHOW_LOH else ".")
            + sex_source
        )
    keep = set(map(str, samples))
    male_calls = [
        row
        for row in X_AUDIT_ROWS
        if row["gene"] in shown
        and row["class_after"] == "hemizygous_X_male"
        and (not keep or str(row["sample"]) in keep)
    ]
    multicopy = sum("X copies at the gene" in str(row["note"]) for row in male_calls)
    on_every_copy = sum(str(row["note"]).startswith("confirmed:") for row in male_calls)
    not_on_every_copy = sum("copies without the mutation" in str(row["note"]) for row in male_calls)
    untested = multicopy - on_every_copy - not_on_every_copy
    no_sex = sum(
        row["gene"] in shown
        and row["class_after"] == "sex_not_recorded"
        and (not keep or str(row["sample"]) in keep)
        for row in X_AUDIT_ROWS
    )
    return (
        f"{names} {verb} X-linked: in male patients a somatic alteration of the "
        "single X copy is shown as its own category and is not a two-hit event; in "
        "female patients the two-hit rule applies."
        + sex_source
        + (
            f" Of the {len(male_calls)} male calls, {multicopy} are in tumours with "
            "more than one X copy at the gene"
            + (
                f": the read counts place the mutation on every copy in {on_every_copy}, "
                f"show copies without it in {not_on_every_copy} and do not resolve it "
                f"in {untested}."
                if on_every_copy or not_on_every_copy
                else ", where it was not tested that every copy carries the alteration."
            )
            if male_calls
            else ""
        )
        + (
            f" {no_sex} call(s) in patients without a recorded sex are shown under "
            "the two-hit rule."
            if no_sex
            else ""
        )
    )


def composite_sentence(genes: Sequence[str], samples: Sequence[str] = ()) -> str:
    """Legend sentence on the composite (inactivation) calls of a figure ("" for
    status tables without {gene}_definitions)."""
    if not COMPOSITE_FORMAT:
        return ""
    keep = set(map(str, samples))
    shown = set(genes)
    calls = [
        row
        for row in COMPOSITE_ROWS
        if row["inactivated"] == 1
        and row["gene"] in shown
        and (not keep or str(row["sample"]) in keep)
    ]
    tiers = {tier: 0 for tier in ("OBSERVED", "CONFIRMED", "INFERRED", "UNCERTAIN")}
    for row in calls:
        tiers[str(row["confidence"]).split(":")[0]] += 1
    return (
        "Inactivation calls name one mechanism each: homozygous deletion of the whole "
        "coding sequence or of part of it; loss of heterozygosity at the position of a "
        "qualifying mutation; or loss of heterozygosity with an independent "
        "coding-disrupting structural variant. Phase was not established. Of the "
        f"{len(calls)} calls, {tiers['OBSERVED']} are zero-copy deletions, "
        f"{tiers['CONFIRMED']} have read counts that place the mutation on every retained "
        f"copy, {tiers['INFERRED']} are inferred (the affected allele was not verified "
        f"from reads) and {tiers['UNCERTAIN']} are uncertain."
    )


def panel_b_legend_sentence(
    grouping: Mapping[str, object],
    group_sizes: Mapping[str, int],
    n_excluded: int,
    selected: Sequence[str],
    alteration: str,
    show_loh: bool,
    sex_adjusted: bool = True,
    show_biallelic: bool = False,
) -> str:
    """Legend text of panel b (also used for the standalone panel b)."""
    groups = ", ".join(f"{group} (n = {group_sizes[group]})" for group in grouping["groups"])
    if len(selected) == len(PANEL_B_GENES):
        shown = f"the {len(selected)} genes altered in \u2265{PANEL_B_MIN_PERCENT:g}% of all patients"
    else:
        shown = (
            f"the {len(selected)} of {len(PANEL_B_GENES)} genes altered in "
            f"\u2265{PANEL_B_MIN_PERCENT:g}% of all patients that have a row in this figure"
        )
    outcome = "altered" if alteration == "one_hit" else "altered (two-hit)"
    left_out = ""
    if n_excluded:
        reason = (
            "ancestry groups too small to compare"
            if grouping["name"] == "ancestry"
            else "TW, unknown chewing status"
        )
        left_out = f" Not in b: {n_excluded} patients ({reason})."
    return (
        f"b, Percentage of patients {outcome} in {groups} for {shown}"
        + ("; grey diamonds, LOH" if show_loh else "")
        + (
            "; black lines, tumour suppressor inactivated (two-hit"
            + (
                "; X-linked genes in male patients, hit of the single X copy)"
                if any(gene in X_LINKED_GENES for gene in selected)
                else ")"
            )
            if show_biallelic
            else ""
        )
        + ". Brackets, Firth logistic regression adjusted for age, "
        + ("sex, " if sex_adjusted else "")
        + "tumour "
        "purity, smoking, drinking, primary site and stage; Holm-corrected across "
        f"the {len(grouping['comparisons'])} pairs of groups within each gene "
        "(* P < 0.05, ** P < 0.01, *** P < 0.001)."
        + left_out
    )


def figure_legend_text(
    n_patients: int,
    genes: Sequence[str],
    tsg_count: int,
    ranges: Sequence[Tuple[str, int, int]],
    block_layout: str,
    alteration: str,
    panel_b_sentence: str,
    samples: Sequence[str] = (),
) -> str:
    """Concise legend of one figure (panels a and b)."""
    blocks = ", ".join(f"{block} (n = {end - start})" for block, start, end in ranges)
    if block_layout == "ancestry":
        title_by = "by genetic ancestry"
        blocks += "; TW never-chewers only"
    else:
        title_by = "by cohort"
    oncogene_rule = (
        "Oncogenes: hotspot mutation or amplification (coding sequence above "
        "2 \u00d7 ploidy + 1 copies)."
    )
    if alteration == "one_hit":
        title_def = "one-hit definition"
        definition = (
            "Tumour suppressors: at least one protein-altering mutation (preferred "
            "transcript), homozygous deletion"
            + (" (whole coding sequence or part of it)" if COMPOSITE_FORMAT else "")
            + " or coding-disrupting structural variant. Loss of heterozygosity alone "
            "is not counted. "
            + oncogene_rule
        )
    else:
        title_def = "biallelic two-hit definition"
        definition = (
            "Tumour suppressors: both alleles inactivated (inferred two-hit), coloured "
            "by "
            + ("primary mechanism. " if COMPOSITE_FORMAT else "mechanism. ")
            + oncogene_rule
        )
    composite_note = composite_sentence(genes, samples) if alteration != "one_hit" else ""
    return "\n".join(
        [
            f"Driver gene alterations in {n_patients} oral squamous cell carcinoma "
            f"genomes, {title_by} ({title_def}).",
            "",
            f"a, {len(genes)} driver genes ({tsg_count} tumour suppressors, "
            f"{len(genes) - tsg_count} oncogenes) in {blocks}; bars, number of altered "
            "patients. " + definition + " Tracks: mutation burden, ecDNA count, "
            "whole-genome doubling, ancestry, sex, age, smoking, alcohol, betel quid.",
            "",
            panel_b_sentence,
            "",
            driver_count_sentence(),
            "",
        ]
        + ([composite_note, ""] if composite_note else [])
        + (
            [x_linked_sentence(genes, alteration, samples), ""]
            if x_linked_sentence(genes, alteration, samples)
            else []
        )
    )


def make_standalone_panel_b_figure(
    df: pd.DataFrame,
    roles: Mapping[str, str],
    genes: Sequence[str],
    output_prefix: Path,
    bottom_top_n: int,
    dpi: int,
    grouping_name: str,
    subset_tag: str = "",
    subset_label: str = "",
) -> Dict[str, Path]:
    """Write panel b for one grouping as its own figure (183 x 70 mm).

    subset_tag / subset_label: df is a subset of the patients (e.g. male
    patients only); the tag goes into the file names and the label into the
    figure and legend. The genes are still the prespecified PANEL_B_GENES.
    """
    global PANEL_B_COVARIATE_LABEL
    mpl.rcParams.update(
        {
            **FIGURE_FONT_RC,
            "font.size": 5.5,
            "axes.linewidth": 0.55,
            "xtick.major.width": 0.45,
            "ytick.major.width": 0.45,
            "xtick.major.size": 2.0,
            "ytick.major.size": 2.0,
        }
    )

    grouping = panel_b_grouping(grouping_name)
    panel_df, excluded, group_sizes = prepare_panel_b_data(df, grouping)
    results = panel_b_tests(panel_df, genes, grouping)
    totals = {gene: int(df[f"__{gene}_summary"].notna().sum()) for gene in genes}
    # One sex only: the sex term is not identifiable and is not in the model.
    sex_adjusted = {"Male", "Female"}.issubset(set(panel_df["Sex"]))
    default_label = PANEL_B_COVARIATE_LABEL
    label = default_label if sex_adjusted else default_label.replace("sex, ", "")
    if subset_label:
        label = f"{subset_label}\n{label}"

    fig = plt.figure(figsize=(183 / 25.4, 70 / 25.4), facecolor="white")
    grid = GridSpec(
        2,
        1,
        figure=fig,
        height_ratios=[1.0, 0.36],
        left=0.075,
        right=0.990,
        top=0.900,
        bottom=0.030,
        hspace=0.0,
    )
    ax = fig.add_subplot(grid[0])
    ax_labels = fig.add_subplot(grid[1], sharex=ax)

    PANEL_B_COVARIATE_LABEL = label
    try:
        panel = draw_panel_b(
            ax=ax,
            ax_labels=ax_labels,
            panel_df=panel_df,
            grouping=grouping,
            roles=roles,
            genes=genes,
            totals=totals,
            results=results,
            bottom_top_n=bottom_top_n,
            show_loh=PANEL_B_SHOW_LOH,
        )
    finally:
        PANEL_B_COVARIATE_LABEL = default_label

    # Group sizes above the plotting area (clear of brackets and gene names).
    fig.text(
        0.990,
        0.985,
        "   ".join(f"{group} n={group_sizes[group]}" for group in grouping["groups"]),
        ha="right",
        va="top",
        fontsize=4.3,
        color="0.30",
    )
    fig.text(0.010, 0.955, "b", ha="left", va="top", fontsize=7.2, fontweight="normal")

    tag = f"{subset_tag}_{grouping_name}" if subset_tag else grouping_name
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    paths = {
        f"{tag}_png": Path(f"{output_prefix}.panel_b_{tag}.png"),
        f"{tag}_pdf": Path(f"{output_prefix}.panel_b_{tag}.pdf"),
        f"{tag}_svg": Path(f"{output_prefix}.panel_b_{tag}.svg"),
        f"{tag}_pairwise_firth": Path(
            f"{output_prefix}.panel_b_{tag}_pairwise_firth_holm.tsv"
        ),
        f"{tag}_legend": Path(f"{output_prefix}.panel_b_{tag}.legend.txt"),
    }
    paths[f"{tag}_legend"].write_text(
        "\n".join(
            [
                f"Driver gene alteration frequencies by {grouping['label']} "
                "(one-hit definition)"
                + (f", {subset_label[0].lower()}{subset_label[1:]} (n = {len(df)})." if subset_label else "."),
                "",
                panel_b_legend_sentence(
                    grouping,
                    group_sizes,
                    len(excluded),
                    panel["selected"],
                    "one_hit",
                    PANEL_B_SHOW_LOH,
                    sex_adjusted,
                    True,
                ),
                "",
                driver_count_sentence(),
                "",
            ]
            + (
                [x_linked_sentence(panel["selected"], "one_hit"), ""]
                if x_linked_sentence(panel["selected"], "one_hit")
                else []
            )
        ),
        encoding="utf-8",
    )
    fig.savefig(paths[f"{tag}_png"], dpi=dpi, facecolor="white")
    fig.savefig(paths[f"{tag}_pdf"], facecolor="white")
    fig.savefig(paths[f"{tag}_svg"], facecolor="white")
    plt.close(fig)

    results.insert(0, "panel_b_grouping", grouping_name)
    results.insert(1, "n_patients_excluded", len(excluded))
    if subset_label:
        results.insert(0, "patients", subset_label)
    results.to_csv(paths[f"{tag}_pairwise_firth"], sep="\t", index=False)

    for path in paths.values():
        if not path.is_file() or path.stat().st_size == 0:
            raise IOError(f"Output not written correctly: {path}")

    grouping_name = tag  # name used in the messages below
    print(
        f"Standalone panel b ({grouping_name}) groups: "
        + ", ".join(f"{group} n={group_sizes[group]}" for group in grouping["groups"])
    )
    if len(excluded):
        print(
            f"Standalone panel b ({grouping_name}) left out "
            f"{len(excluded)} patient(s): "
            + ", ".join(excluded["sample_original"].astype(str))
        )
    print(
        f"Standalone panel b ({grouping_name}) genes shown: {len(panel['selected'])} "
        f"({PANEL_B_RULE}); significant: "
        + (", ".join(g for g in panel["ranked"] if g in panel["significant_genes"]) or "none")
    )
    for path in paths.values():
        print(f"Wrote: {path}")
    return paths


# =============================================================================
# Tables
# =============================================================================

def frequency_table(df: pd.DataFrame, roles: Mapping[str, str], genes: Sequence[str]) -> pd.DataFrame:
    """Per gene x cohort: altered, each hit type, LOH and biallelic counts."""
    rows = []
    for gene in genes:
        for cohort in COHORT_ORDER:
            sub = df.loc[df["cohort"] == cohort]
            n = len(sub)
            if n == 0:
                continue  # possible only for a subset of the patients
            hit_types = sub[f"__{gene}_hit_types"].astype(str)
            row = {
                "gene": gene,
                "role": roles[gene],
                "cohort": cohort,
                "n": n,
                "altered": int(sub[f"__{gene}_strict"].sum()),
                "altered_percent": 100.0 * sub[f"__{gene}_strict"].sum() / n,
            }
            for category in MECHANISM_ORDER[:-1]:
                row[f"has_{category}"] = int(
                    hit_types.map(lambda value, c=category: c in value.split("+")).sum()
                )
            row["multiple_hit_types"] = int(sub[f"__{gene}_summary"].eq("Multiple").sum())
            if roles[gene] == "TSG":
                # Altered if a partial homozygous deletion is not counted as a hit.
                row["altered_without_partial_homdel"] = int(
                    hit_types.map(
                        lambda value: bool(set(value.split("+")) - {PARTIAL_HOMDEL, "."})
                    ).sum()
                )
                loh = sub[f"__{gene}_loh"]
                row["LOH"] = int(loh.fillna(0).sum())
                row["LOH_evaluable"] = int(loh.notna().sum())
                row["LOH_percent"] = 100.0 * row["LOH"] / n
                row["biallelic"] = int(sub[f"__{gene}_biallelic"].sum())
                row["biallelic_percent"] = 100.0 * row["biallelic"] / n
                if gene in X_LINKED_GENES:
                    # LOH is evaluable in female patients only; "biallelic"
                    # includes single-copy inactivation in male patients.
                    row["LOH_percent"] = (
                        100.0 * row["LOH"] / row["LOH_evaluable"]
                        if row["LOH_evaluable"]
                        else np.nan
                    )
            row["X_linked"] = int(gene in X_LINKED_GENES)
            row["of_which_hemizygous_X_male"] = (
                int(sub[f"__{gene}_inactivation_class"].eq("hemizygous_X_male").sum())
                if gene in X_LINKED_GENES
                else 0
            )
            rows.append(row)
    return pd.DataFrame(rows)


def per_sample_table(df: pd.DataFrame, roles: Mapping[str, str], genes: Sequence[str]) -> pd.DataFrame:
    columns = {
        "sample": df["sample_original"],
        "cohort": df["cohort"],
        "TMB": df["TMB"],
    }
    for gene in genes:
        # Hit-type names: a partial homozygous deletion is written as
        # "Homozygous deletion"; {gene}_homdel_class tells whole from partial.
        columns[f"{gene}_hit_types"] = df[f"__{gene}_hit_types"].map(
            lambda value: "+".join(
                "Homozygous deletion" if part == PARTIAL_HOMDEL else part
                for part in str(value).split("+")
            )
        )
        if roles[gene] == "TSG":
            columns[f"{gene}_LOH"] = df[f"__{gene}_loh"]
            columns[f"{gene}_biallelic"] = df[f"__{gene}_biallelic"]
            if COMPOSITE_FORMAT:
                columns[f"{gene}_homdel_class"] = df[f"__{gene}_homdel_class"]
                columns[f"{gene}_inactivation_mechanism"] = df[f"__{gene}_primary"]
                columns[f"{gene}_inactivation_confidence"] = df[f"__{gene}_confidence"]
            if gene in X_LINKED_GENES:
                # {gene}_biallelic = functionally inactivated; the class tells
                # two-hit (female) from single-copy inactivation (male).
                columns[f"{gene}_inactivation_class"] = df[f"__{gene}_inactivation_class"]
                columns[f"{gene}_X_note"] = df[f"__{gene}_x_note"]
        if f"__{gene}_evaluable_one_hit" in df:
            # 1 = the status can be called (read by the `interactions` command).
            columns[f"{gene}_evaluable_one_hit"] = df[f"__{gene}_evaluable_one_hit"]
            columns[f"{gene}_evaluable_functional"] = df[f"__{gene}_evaluable_functional"]
    return pd.DataFrame(columns)


def role_decision_table(df: pd.DataFrame, roles: Mapping[str, str]) -> pd.DataFrame:
    """ROLE_DECISIONS with the event counts behind each decision."""
    rows = []
    for gene, record in ROLE_DECISIONS.items():
        if gene not in roles:
            continue
        if roles[gene] != record["role_used"]:
            raise ValueError(
                f"{gene}: the status tables score it as {roles[gene]}, but "
                f"ROLE_DECISIONS records {record['role_used']}. Make "
                "oscc_driver_status.py and ROLE_DECISIONS agree."
            )
        hit_types = df[f"__{gene}_hit_types"].astype(str)
        altered = hit_types.ne(".")
        disruptive = altered & hit_types.map(
            lambda value: bool(DISRUPTIVE_HIT_TYPES.intersection(value.split("+")))
        )
        row = {
            "gene": gene,
            "role_used": record["role_used"],
            "IntOGen_role": record["IntOGen_role"],
            "decided": record["decided"],
            "X_linked": int(gene in X_LINKED_GENES),
            "n_patients": len(df),
            "altered_one_hit": int(altered.sum()),
            "with_truncating_deletion_or_SV": int(disruptive.sum()),
            "missense_or_inframe_only": int((altered & ~disruptive).sum()),
        }
        if record["role_used"] == "TSG":
            row["functionally_inactivated"] = int(df[f"__{gene}_biallelic"].sum())
        row["basis"] = record["basis"]
        row["caveat"] = record["caveat"]
        rows.append(row)
    return pd.DataFrame(rows)


def chrx_tables() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Chromosome X audit: per patient x X-linked gene, and before/after counts
    by gene, cohort and sex ("before" = the calls of the autosomal rules;
    *_status_table = as written in the status table read by this run)."""
    columns = [
        "gene", "cohort", "sample", "sex", "X_copies_min", "X_copies_max", "nMajor_min",
        "nMinor_min", "minor_zero_CDS_fraction", "WGD", "ploidy",
        "ASCAT_label_status_table", "status_autosomal_rule",
        "status_status_table", "one_hit",
        "LOH_before", "LOH_after", "inactivated_before", "mechanism_before",
        "inactivated_after", "class_after", "mechanism_after", "note",
    ]
    per_patient = pd.DataFrame(X_AUDIT_ROWS, columns=columns)
    rows = []
    if len(per_patient):
        work = per_patient.assign(
            altered=per_patient["one_hit"].ne("."),
            uncertain=per_patient["note"].astype(str).str.startswith("uncertain"),
        )
        cohorts = [c for c in COHORT_ORDER if work["cohort"].eq(c).any()]
        sexes = [x for x in ["Male", "Female", "Unknown"] if work["sex"].eq(x).any()]
        for gene in sorted(work["gene"].unique()):
            for cohort in cohorts + ["All"]:
                for sex in sexes + ["All"]:
                    sub = work.loc[
                        work["gene"].eq(gene)
                        & (work["cohort"].eq(cohort) if cohort != "All" else True)
                        & (work["sex"].eq(sex) if sex != "All" else True)
                    ]
                    rows.append(
                        {
                            "gene": gene,
                            "cohort": cohort,
                            "sex": sex,
                            "n": len(sub),
                            "one_hit_before": int(sub["altered"].sum()),
                            "one_hit_after": int(sub["altered"].sum()),
                            "LOH_before": int(sub["LOH_before"].fillna(0).sum()),
                            "LOH_after": int(sub["LOH_after"].fillna(0).sum()),
                            "LOH_evaluable_after": int(sub["LOH_after"].notna().sum()),
                            "biallelic_before": int(sub["inactivated_before"].sum()),
                            "two_hit_after": int(sub["class_after"].eq("biallelic").sum()),
                            "hemizygous_male_after": int(
                                sub["class_after"].eq("hemizygous_X_male").sum()
                            ),
                            "sex_not_recorded_after": int(
                                sub["class_after"].eq("sex_not_recorded").sum()
                            ),
                            "inactivated_after": int(sub["inactivated_after"].sum()),
                            "uncertain_calls": int(sub["uncertain"].sum()),
                        }
                    )
    return per_patient, pd.DataFrame(rows)


def chrx_readme_text(
    df: pd.DataFrame,
    before_after: pd.DataFrame,
    x_oncogenes: Sequence[str],
    male_panel_drawn: bool,
) -> str:
    """Rule, counts of this run and limitations of the chromosome X handling."""
    genes = sorted(set(X_LINKED_GENES) - set(x_oncogenes))
    audit = pd.DataFrame(X_AUDIT_ROWS)
    sex_counts = df["Sex"].value_counts().to_dict()
    males = audit.loc[audit["sex"].eq("Male")]
    male_ids = set(males["sample"])
    # Consistent with one X copy: nMinor == 0 over the whole coding sequence
    # of every X-linked gene (a gene without ASCAT segment does not count).
    fraction = pd.to_numeric(males["minor_zero_CDS_fraction"], errors="coerce")
    males_minor_zero = len(male_ids - set(males.loc[~fraction.eq(1.0), "sample"]))
    total = before_after.loc[before_after["cohort"].eq("All") & before_after["sex"].eq("All")]

    def n_notes(gene: str, text: str) -> int:
        rows = audit.loc[audit["gene"].eq(gene), "note"].astype(str)
        return int(rows.str.contains(text, regex=False).sum())

    def per_gene(text: str) -> str:
        return ", ".join(f"{gene} {n_notes(gene, text)}" for gene in genes)

    lines = [
        "Chromosome X handling in the driver calls",
        "Written by oncoplot_one_hit.py; every count is from this run.",
        "",
        "Rule",
        f"- X-linked genes scored: {', '.join(genes)} (whole coding sequence on chromosome X, "
        "outside the pseudoautosomal regions PAR1 X:10,001-2,781,479 and PAR2 "
        "X:155,701,383-156,030,895, GRCh38). A gene inside a pseudoautosomal region would be "
        "handled as autosomal.",
        "- Sex: the recorded sex of the profile tables ("
        + ", ".join(f"{sex} {count}" for sex, count in sex_counts.items())
        + ").",
        "- Male patients carry one constitutional X copy: nMinor = 0 over the gene is not "
        "called LOH. The gene is inactivated by one somatic event on that copy: a qualifying "
        "mutation, a strict coding-disrupting SV, or zero copies over any coding base. These "
        'calls are "single X copy hit (male)", not two-hit events.',
        "- Female patients: the same two-hit rules as for autosomal genes.",
        '- One-hit ("altered") calls do not depend on sex and are unchanged.',
        "- Rule applied by: " + "; ".join(sorted(X_RULE_SOURCES)) + ".",
        "",
        f"Counts (all {len(df)} patients)",
    ]
    for r in total.itertuples():
        lines.append(
            f"- {r.gene}: LOH {r.LOH_before} -> {r.LOH_after} of {r.LOH_evaluable_after} "
            f"evaluable female patients; inactivated {r.biallelic_before} by the autosomal "
            f"rules -> {r.two_hit_after} two-hit (female) + {r.hemizygous_male_after} single X "
            "copy hit (male)"
            + (
                f" + {r.sex_not_recorded_after} in patients without a recorded sex "
                "(autosomal rules kept)"
                if r.sex_not_recorded_after
                else ""
            )
            + f"; altered (one hit) {r.one_hit_after}, unchanged."
        )
    lines += [
        "",
        "Limitations",
        "1. Sex is the recorded clinical sex. It was not inferred from the sequencing data "
        "(germline X heterozygosity or X/Y read depth). The calls are consistent with it for "
        f"{males_minor_zero} of {len(male_ids)} recorded males (nMinor = 0 over the whole "
        "coding sequence of every X-linked gene scored); this does not verify the recorded "
        "females.",
        "2. Copy number on chromosome X is taken from the ASCAT segments as supplied. How "
        "ASCAT was run on chromosome X (sex setting, matched normal) was not checked. One "
        "guard is applied in oscc_driver_status.py: zero copies on the single X of a male "
        "tumour are called only when a DELLY deletion overlaps a zero-copy coding base, and "
        "never when at least half of chromosome X is at zero copies (flags "
        "X_MALE_ZERO_COPY_NOT_CALLED_* in the evidence column and in "
        "driver_call_conflicts.tsv; the tumour stays in the denominators).",
        "3. Male tumours with more than one X copy at the gene (total copy number >= "
        f"{X_MALE_GAIN_MIN_TOTAL_CN:g}): "
        + (
            "the read counts of the mutation are used where available to test that every "
            "copy carries it (not tested for SVs). Calls: "
            + per_gene("X copies at the gene")
            + "; of these confirmed on every copy: "
            + per_gene("confirmed:")
            + "; with copies without the mutation (kept, uncertain): "
            + per_gene("copies without the mutation")
            + "; the others are kept and flagged uncertain."
            if COMPOSITE_FORMAT
            else "allele fractions are not used, so it was not tested that every copy "
            "carries the alteration. These calls are kept and flagged uncertain: "
            + per_gene("X copies at the gene")
            + "."
        ),
        "4. Female tumours: X inactivation was not measured and escape from X inactivation is "
        "not assumed. A hit without LOH may lie on the active or the inactive X; such tumours "
        "are counted as altered (one hit), not as inactivated, and flagged uncertain: "
        + per_gene("active-allele status unknown")
        + ". Two-hit calls in female tumours are unphased, as for autosomal genes.",
        "5. A germline variant on the single X copy of a male patient is not counted as an "
        "event (flagged: " + per_gene("germline variant on the single X copy") + ").",
        "6. Sensitivity to detect somatic variants on chromosome X differs by sex (one copy, "
        "hence lower read depth, in male tumours; a variant on one of two or more copies in "
        "female tumours). This was not assessed.",
        "7. Oncogenes: "
        + (
            "X-linked: " + ", ".join(x_oncogenes) + "; amplification calls in male "
            "patients need review."
            if x_oncogenes
            else "no oncogene of the panel is X-linked."
        )
        + " The amplification threshold (2 x ploidy + 1 copies) assumes two germline copies "
        "and is not defined for chromosome X.",
        "8. Driver discovery (IntOGen) was not rerun or re-examined for chromosome X.",
        "",
        "Files",
        "- *.chrX_per_patient.tsv: one row per patient and X-linked gene, call before and "
        "after the rule, with the uncertainty note.",
        "- *.chrX_before_after.tsv: counts by gene, cohort and sex.",
        "- *.male_only.frequencies.tsv"
        + (", *.panel_b_male_only_*" if male_panel_drawn else "")
        + ": driver frequencies in male patients only.",
        "- *.frequencies.tsv: for the X-linked genes LOH_percent is the percentage of the "
        "evaluable (female) patients (LOH_evaluable), for all other genes of all patients; "
        '"biallelic" counts two-hit (female) and single X copy hit (male) calls '
        "(of_which_hemizygous_X_male).",
        "",
    ]
    return "\n".join(lines)


def _call_transition(row: Mapping[str, object]) -> Tuple[str, str]:
    """(change, reason) of one call: original rule -> final call."""
    before = int(row["inactivated_original_rule"])
    after = int(row["inactivated"])
    notes = set(str(row["notes"]).split("|"))
    original = str(row["status_original_rule"])
    original_tokens = (
        original[len("INACTIVATED_"):].split("+") if original.startswith("INACTIVATED_") else []
    )
    x_male = bool(row["X_linked"]) and row["sex"] == "Male"
    reasons: List[str] = []
    if before and not after:
        change = "lost"
        if x_male:
            reasons.append(
                "chromosome X rule: nMinor = 0 is the single X copy of a male patient, not LOH"
            )
        elif "MUTATION_OUTSIDE_LOH_SEGMENT" in notes:
            reasons.append("the LOH segment does not contain the mutation position")
        elif "MUTATION_LOCUS_CN_UNRESOLVED" in notes:
            reasons.append("no copy-number state at the mutation position")
        else:
            reasons.append("no second event under the revised rule")
    elif after and not before:
        change = "gained"
        reasons.append(
            "chromosome X rule: hit on the single X copy of a male patient"
            if x_male
            else "second event under the revised rule only"
        )
    elif after:
        change = "kept"
        if x_male:
            reasons.append("chromosome X rule: single-copy inactivation, not a two-hit event")
        else:
            if "LOSS_LOSS" in original_tokens:
                reasons.append(
                    "homozygous deletion over the whole coding sequence"
                    if row["primary_mechanism"] == "HOMDEL_WHOLE_CDS"
                    else "homozygous deletion over part of the coding sequence"
                )
            if "HOMDEL_EXTENT_UNRESOLVED" in notes:
                reasons.append(
                    "extent not resolved: the other coding bases lie between two "
                    "copy-number segments (counted as partial)"
                )
            if len(original_tokens) > 1:
                reasons.append(
                    f"one primary mechanism (was {len(original_tokens)}: "
                    + "+".join(original_tokens)
                    + ")"
                )
    else:
        change = "not inactivated"
    confidence = str(row["confidence"])
    if confidence.startswith("UNCERTAIN:"):
        reasons.append("uncertain: " + confidence.split(":", 1)[1])
    return change, "; ".join(reasons) if reasons else "."


def composite_tables(gene_order: Sequence[str]) -> Dict[str, pd.DataFrame]:
    """Tables of the composite calls, from COMPOSITE_ROWS
    and SV_AUDIT_ROWS: patient-level transitions, a summary by
    gene, group and definition, conflicting evidence, and the SV records."""
    calls = pd.DataFrame(COMPOSITE_ROWS)
    definition_columns = [f"def_{name}" for name in COMPOSITE_DEFINITIONS]
    transition = calls.apply(_call_transition, axis=1, result_type="expand")
    calls["change"], calls["reason"] = transition[0], transition[1]
    present = sorted(calls["gene"].unique())
    genes = (
        [gene for gene in ["FAT1"] if gene in present]
        + [gene for gene in gene_order if gene in present and gene != "FAT1"]
        + [gene for gene in present if gene not in gene_order and gene != "FAT1"]
    )
    rank = {gene: index for index, gene in enumerate(genes)}

    # 1. Patient-level transitions: every call made by any rule or definition,
    #    and every tumour with a conflict note.
    conflict = calls["notes"].map(
        lambda value: bool(COMPOSITE_CONFLICT_NOTES.keys() & set(str(value).split("|")))
    )
    keep = (
        calls["inactivated_original_rule"].eq(1)
        | calls["inactivated"].eq(1)
        | calls[definition_columns].eq(1).any(axis=1)
        | conflict
    )
    transitions = (
        calls.loc[keep]
        .assign(_rank=lambda t: t["gene"].map(rank))
        .sort_values(["_rank", "cohort", "sample"])
        .drop(columns="_rank")[
            [
                "gene", "transcript", "cohort", "sample", "panel_group", "X_linked", "sex",
                "status_original_rule", "inactivated_original_rule", "status", "inactivated",
                "change", "reason", "primary_mechanism", "mechanisms_all", "confidence",
            ]
            + definition_columns
            + [
                "notes", "one_hit", "minor_zero_CDS_fraction", "minor_zero_CDS_bp",
                "minor_zero_CDS_class", "homdel_CDS_bp", "homdel_CDS_bp_set_by_deletion_SV",
                "homdel_CDS_class", "mutation_evidence", "SV", "germline",
            ]
        ]
    )

    # 2. Summary: gene x group x measure x definition.
    group_masks = (
        [("All", pd.Series(True, index=calls.index))]
        + [(cohort, calls["cohort"].eq(cohort)) for cohort in COHORT_ORDER]
        + [(group, calls["panel_group"].eq(group)) for group in ("TW chewer", "TW non-chewer")]
    )
    protein_altering = set(PROTEIN_ALTERING_CATEGORIES.values())
    rows: List[Dict[str, object]] = []
    for gene in genes:
        of_gene = calls["gene"].eq(gene)
        for group, mask in group_masks:
            sub = calls.loc[of_gene & mask]
            n = len(sub)
            if n == 0:
                continue

            def add(measure: str, definition: str, count: int, evaluable: int = n) -> None:
                rows.append(
                    {
                        "gene": gene,
                        "group": group,
                        "n_patients": n,
                        "measure": measure,
                        "definition": definition,
                        "n_evaluable": int(evaluable),
                        "n": int(count),
                        "percent": 100.0 * count / evaluable if evaluable else np.nan,
                    }
                )

            hits = sub["one_hit"].astype(str).map(lambda value: set(value.split("+")) - {"."})
            add("one_hit", "any one-hit alteration", hits.map(bool).sum())
            add(
                "one_hit",
                "without partial homozygous deletions",
                hits.map(lambda value: bool(value - {PARTIAL_HOMDEL})).sum(),
            )
            add("mutation", "protein-altering mutation", hits.map(lambda v: bool(v & protein_altering)).sum())
            add("mutation", "qualifying mutation (two-hit rule)", sub["qualifying_mutation"].sum())
            loh = sub["LOH_any_CDS"]
            evaluable = int(loh.notna().sum())
            in_loh = loh.eq(1)
            half = sub["minor_zero_CDS_50pct"].eq(1)
            whole = sub["minor_zero_CDS_class"].eq("WHOLE")
            add("LOH", "nMinor = 0 over any CDS base (original)", in_loh.sum(), evaluable)
            add("LOH", "nMinor = 0 over >= 50% of the CDS", (in_loh & half).sum(), evaluable)
            add("LOH", "nMinor = 0 over 100% of the CDS", (in_loh & whole).sum(), evaluable)
            add("LOH", "isolated: any CDS base, no one-hit alteration", (in_loh & ~hits.map(bool)).sum(), evaluable)
            add("inactivated", "original rule (before the revision)", sub["inactivated_original_rule"].sum())
            for name in COMPOSITE_DEFINITIONS:
                add("inactivated", f"{name} ({COMPOSITE_DEFINITION_TEXT[name]})", sub[f"def_{name}"].sum())
            called = sub.loc[sub["inactivated"].eq(1)]
            for mechanism, count in called["primary_mechanism"].value_counts().items():
                add("primary_mechanism", str(mechanism), count)
            tiers = called["confidence"].astype(str).str.split(":").str[0]
            for tier in ("OBSERVED", "CONFIRMED", "INFERRED", "UNCERTAIN"):
                add("confidence_tier", tier, tiers.eq(tier).sum())
            for label, count in called["confidence"].value_counts().items():
                add("confidence", str(label), count)
    summary = pd.DataFrame(rows)

    # 3. Conflicting or incomplete evidence: one row per tumour, gene and issue.
    issues: List[Dict[str, object]] = []
    for row in calls.itertuples(index=False):
        found: List[Tuple[str, str, str]] = []
        for note in str(row.notes).split("|"):
            if note in COMPOSITE_CONFLICT_NOTES:
                found.append((note, COMPOSITE_CONFLICT_NOTES[note], "."))
        if "+" in str(row.mechanisms_all):
            found.append(
                (
                    "MORE_THAN_ONE_MECHANISM",
                    "more than one mechanism holds; the status names the first in the order of precedence",
                    str(row.mechanisms_all),
                )
            )
        for entry in _entries(row.mutation_evidence):
            match = re.search(r";retained=([A-Z_]+)", entry)
            if match and match.group(1) in {"NOT_ALL_RETAINED_COPIES", "SUBCLONAL"}:
                found.append(
                    (
                        "MUTATION_" + match.group(1),
                        "read counts: the mutation is not on every retained copy"
                        if match.group(1) == "NOT_ALL_RETAINED_COPIES"
                        else "read counts: the mutation is in a fraction of the tumour cells",
                        entry,
                    )
                )
        for issue, description, detail in found:
            issues.append(
                {
                    "gene": row.gene,
                    "cohort": row.cohort,
                    "sample": row.sample,
                    "issue": issue,
                    "description": description,
                    "status": row.status,
                    "inactivated": row.inactivated,
                    "primary_mechanism": row.primary_mechanism,
                    "confidence": row.confidence,
                    "detail": detail,
                    "notes": row.notes,
                    "mutation_evidence": row.mutation_evidence,
                    "SV": row.SV,
                    "minor_zero_CDS_bp": row.minor_zero_CDS_bp,
                    "homdel_CDS_bp": row.homdel_CDS_bp,
                }
            )
    conflicts = pd.DataFrame(
        issues,
        columns=[
            "gene", "cohort", "sample", "issue", "description", "status", "inactivated",
            "primary_mechanism", "confidence", "detail", "notes", "mutation_evidence", "SV",
            "minor_zero_CDS_bp", "homdel_CDS_bp",
        ],
    )
    if len(conflicts):
        conflicts = (
            conflicts.assign(_rank=conflicts["gene"].map(rank))
            .sort_values(["issue", "_rank", "cohort", "sample"])
            .drop(columns="_rank")
        )

    sv_audit = pd.DataFrame(SV_AUDIT_ROWS)
    if len(sv_audit):
        sv_audit = (
            sv_audit.assign(_rank=sv_audit["gene"].map(rank))
            .sort_values(
                ["coding_disrupting_strict", "_rank", "cohort", "sample"],
                ascending=[False, True, True, True],
            )
            .drop(columns="_rank")
        )
    return {
        "driver_definition_transitions": transitions,
        "driver_definition_summary": summary,
        "driver_call_conflicts": conflicts,
        "SV_audit": sv_audit,
    }


def composite_readme_text(tables: Mapping[str, pd.DataFrame]) -> str:
    """Rule, counts of this run and limitations of the composite calls."""
    calls = pd.DataFrame(COMPOSITE_ROWS)
    transitions = tables["driver_definition_transitions"]
    conflicts = tables["driver_call_conflicts"]
    names = list(COMPOSITE_DEFINITIONS)

    def counts(gene: object, group: str) -> str:
        sub = calls if gene is None else calls.loc[calls["gene"].eq(gene)]
        if group != "All":
            sub = sub.loc[sub["cohort"].eq(group) | sub["panel_group"].eq(group)]
        return (
            f"original {int(sub['inactivated_original_rule'].sum())} -> "
            + ", ".join(f"{name} {int(sub[f'def_{name}'].sum())}" for name in names)
            + f" (n = {sub['sample'].nunique()})"
        )

    def changed(gene: object) -> List[str]:
        sub = transitions.loc[transitions["change"].isin(["lost", "gained"])]
        if gene is not None:
            sub = sub.loc[sub["gene"].eq(gene)]
        return [
            f"  {r.cohort} {r.sample} {r.gene}: {r.change} ({r.status_original_rule} -> "
            f"{r.status}); {r.reason}"
            for r in sub.itertuples()
        ]

    called = calls.loc[calls["inactivated"].eq(1)]
    partial_calls = called.loc[called["primary_mechanism"].eq("HOMDEL_PARTIAL_CDS")]
    n_partial = len(partial_calls)
    n_partial_kept = int(partial_calls["def_locus_whole_homdel_only"].sum())
    n_gap_by_sv = int(pd.to_numeric(called["homdel_CDS_bp_set_by_deletion_SV"]).gt(0).sum())
    n_extent_unresolved = int(
        partial_calls["notes"].astype(str).str.contains("HOMDEL_EXTENT_UNRESOLVED").sum()
    )
    sources: Dict[str, int] = {}
    for value in calls["mutation_evidence"]:
        for entry in _entries(value):
            match = re.search(r";read_source=([^;]*)", entry)
            source = match.group(1) if match else "."
            key = (
                "no read counts" if source == "."
                else "Mutect2 estimate" if source.startswith("MUTECT2_")
                else "pileup counts"
            )
            sources[key] = sources.get(key, 0) + 1
    lines = [
        "Composite driver calls (tumour suppressors)",
        "Written by oncoplot_one_hit.py from the status tables of oscc_driver_status.py "
        '(rules: its header, "Composite calls"); every count is from this run.',
        "",
        "Rule",
        "- One primary mechanism per call, the first that holds: homozygous deletion of the "
        "whole coding sequence (standalone); homozygous deletion of part of it; Loss + "
        "Mutation (nMinor = 0 at the position of the qualifying mutation); Loss + "
        "coding-disrupting SV (independent events); germline combinations.",
        "- Loss definitions compared: "
        + "; ".join(f"{name} = {COMPOSITE_DEFINITION_TEXT[name]}" for name in names)
        + '. "original" = the rule before the revision (any CDS base, before the '
        "chromosome X rule).",
        "- Confidence does not change a call: OBSERVED (zero copies), CONFIRMED (read counts "
        "place the mutation on every retained copy), INFERRED (two events, allele not "
        "verified), UNCERTAIN (mutation not on every retained copy or subclonal; LOH "
        "boundary at the SV breakpoint).",
        "- LOH alone is not a hit. It stays in the tables (LOH columns; nMinor = 0, which "
        "includes homozygous deletions); the LOH diamonds of panel b are "
        + ("drawn (--panel-b-loh)." if PANEL_B_SHOW_LOH else "not drawn."),
        "",
    ]
    if calls["gene"].eq("FAT1").any():
        lines += ["FAT1, tumours inactivated: " + counts("FAT1", "All")]
        lines += [
            f"- {group}: " + counts("FAT1", group)
            for group in list(COHORT_ORDER) + ["TW chewer", "TW non-chewer"]
        ]
        lines += ["- changed calls: " + ("none" if not changed("FAT1") else "")] + changed("FAT1")
        fat1 = called.loc[called["gene"].eq("FAT1")]
        lines += [
            "- primary mechanism: "
            + ", ".join(f"{k} {v}" for k, v in fat1["primary_mechanism"].value_counts().items()),
            "- confidence: "
            + ", ".join(f"{k} {v}" for k, v in fat1["confidence"].value_counts().items()),
            "",
        ]
    lines += [
        f"All {calls['gene'].nunique()} tumour suppressors, calls: " + counts(None, "All"),
        "- changed calls: " + ("none" if not changed(None) else ""),
    ] + changed(None) + [
        "- primary mechanism: "
        + ", ".join(f"{k} {v}" for k, v in called["primary_mechanism"].value_counts().items()),
        "- calls with a second mechanism in the evidence: "
        + str(int(called["mechanisms_all"].astype(str).str.contains("+", regex=False).sum())),
        "- confidence: "
        + ", ".join(f"{k} {v}" for k, v in called["confidence"].value_counts().items()),
        "- read counts of the qualifying mutations: "
        + (", ".join(f"{k} {v}" for k, v in sorted(sources.items())) or "no qualifying mutation"),
        "- conflicting or incomplete evidence (rows of driver_call_conflicts.tsv, one "
        "per tumour, gene and issue): "
        + (
            ", ".join(f"{k} {v}" for k, v in conflicts["issue"].value_counts().items())
            if len(conflicts)
            else "none"
        ),
        "",
        "Limitations",
        "1. Phase is not established for any call; calls from two events are inferred.",
        "2. Read counts: SNVs from the pileup counts of the consensus variant tables; indels "
        "only where Mutect2 called them, estimated from its summary fields (they can confirm "
        "a call, not weaken it); other variants have none.",
        "3. Purity and allele-specific copy number are the ASCAT estimates; multiplicity "
        "depends on both.",
        "4. SV read support is reported (SV_audit.tsv) but not used to confirm the allele.",
        "5. Partial homozygous deletions are counted and shown as their own category "
        f"({n_partial} calls). \"locus_whole_homdel_only\" drops that mechanism: "
        f"{n_partial_kept} of the {n_partial} are still called there through another "
        f"mechanism (LOH with the deleting SV, or a mutation), {n_partial - n_partial_kept} "
        "are not.",
        "6. Neighbouring ASCAT segments do not touch; a copy-number change point lies in "
        "the stretch between them. Coding bases there take the state both neighbours share; "
        "between a zero-copy segment and a segment with copies left they are settled by a "
        "precise DELLY deletion where one reaches the zero-copy segment, otherwise they are "
        f"unresolved (calls with bases settled by a deletion: {n_gap_by_sv}; partial "
        f"deletions whose extent stays unresolved, note HOMDEL_EXTENT_UNRESOLVED: "
        f"{n_extent_unresolved}). A deletion SV never creates a zero-copy call.",
        "7. This script recomputes the calls from the fields of the status tables. It does "
        "not read the ASCAT segments, DELLY calls or read-count files: the CDS base counts, "
        "the copy number at each variant, the read counts and the SV pairing fields are "
        "taken from the status tables.",
        "8. The allele of a germline variant under LOH (Germline + Loss) is not assessed "
        "from tumour reads.",
        "",
        "Files",
        "- *.driver_definition_transitions.tsv: one row per tumour and gene called by any "
        "rule or definition, or with a conflict note; call before and after, reason.",
        "- *.driver_definition_summary.tsv: counts by gene, group and definition (one-hit, "
        "mutation, LOH extent, inactivation under each definition, mechanism, confidence).",
        "- *.driver_call_conflicts.tsv: conflicting or incomplete evidence, one row per issue.",
        "- *.SV_audit.tsv: every SV record in a tumour suppressor, with its pairing fields.",
        "",
    ]
    return "\n".join(lines)


# =============================================================================
# Main
# =============================================================================

# =============================================================================
# Driver co-occurrence and mutual exclusivity (Figure 2d)
#
# Two ways to run it:
#   * `python oncoplot_one_hit.py interactions ...` (on the cluster, conda env
#     "discover"): the authors' DISCOVER package, genome-wide background from
#     the per-tumour MAFs, main analysis plus sensitivity analyses. Writes
#     <out-prefix>.interaction_pairs.tsv, which the figure run reads with
#     --interaction-pairs.
#   * inside the figure run, when --interaction-pairs is not given: the same
#     null model fitted by this script (engine "builtin") with plain
#     Benjamini-Hochberg q-values. A preview only: the figure and its legend
#     say which engine was used.
# This part needs numpy, pandas and scipy only (and the discover package for
# --engine discover); the oncoplot module is not loaded.
# =============================================================================

MAF_ROOT = (
    "/path/to/projects/"
    "OSCC_NIH_TCGA_Mutograph/MAF"
)
# Per-sample cohort label -> MAF sub-folder searched first.
MAF_COHORT_DIRS = {"Mutographs": "Mutograph", "TW": "NIH", "TCGA": "TCGA"}
# vcf2maf Variant_Classification values that change the protein.
MAF_PROTEIN_ALTERING = [
    "Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Frame_Shift_Del",
    "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Splice_Site",
    "Translation_Start_Site",
]
MAF_PASS = {"", ".", "PASS", "NAN", "NONE"}            # FILTER values kept
MAF_SOMATIC = {"", ".", "NAN", "NONE", "SOMATIC"}      # Mutation_Status values kept

# A gene eligible by the frequency rule (>= --panel-b-min-percent of all
# tumours, one hit) is tested when it also has at least this many events in
# the matrix tested (matters for the sensitivity analyses only).
INTERACTION_MIN_ALTERED = 10
INTERACTION_ANALYSES = {
    "main": (
        "one-hit alterations; background fitted within each cohort"
    ),
    "unstratified": (
        "one-hit alterations; one background for all tumours (no cohort strata)"
    ),
    "no_hypermutators": (
        "one-hit alterations; tumours above the TMB threshold excluded; background "
        "fitted within each cohort"
    ),
    "functional": (
        "functional alterations (tumour suppressor: two-hit inactivation, or a hit on "
        "the single X copy of a male patient; oncogene: activation); background fitted "
        "within each cohort"
    ),
}
INTERACTION_TEST_NAME = {
    "discover": "DISCOVER (Canisius et al., Genome Biol 2016; authors' package)",
    "builtin": "DISCOVER null model fitted by this script (preview)",
}
INTERACTION_OR_COHORT = (
    "Haldane-Anscombe-corrected odds ratio (0.5 added to each cell), Woolf 95% CI"
)
INTERACTION_OR_POOLED = (
    "cohort-stratified Mantel-Haenszel odds ratio, Robins-Breslow-Greenland 95% CI"
)
# Named pairs: reported in <prefix>.main.methods.txt
# with their P, q, family and rank (they are drawn only if they pass the FDR
# threshold, like every other pair).
PI_NAMED_PAIRS = [
    ("TP53", "CASP8"), ("TP53", "HRAS"), ("CDKN2A", "KMT2B"),
    ("CASP8", "HRAS"), ("TP53", "EPHA2"),
]


def _maf_core_name(name):
    """File name without directory and without .maf/.gz-type suffixes, upper case."""
    core = os.path.basename(str(name).strip())
    while True:
        low = core.lower()
        suffix = next((s for s in (".gz", ".bgz", ".maf", ".txt", ".tsv") if low.endswith(s)), None)
        if suffix is None:
            break
        core = core[: -len(suffix)]
    return core.strip("._-").upper()


def _maf_token(name):
    return re.sub(r"[^A-Z0-9]", "", _maf_core_name(name))


def maf_sample_aliases(name):
    """Identifiers under which a tumour may appear as a MAF file name or
    Tumor_Sample_Barcode, as alphanumeric upper-case tokens: PD52651_A ->
    {PD52651A, PD52651}; TCGA-CV-A463_A -> {TCGACVA463A, TCGACVA463}."""
    core = _maf_core_name(name)
    out = {core}
    no_role = re.sub(r"[-_.](?:TUMOU?R|NORMAL)$", "", core)
    out.add(no_role)
    out.add(re.sub(r"[-_.][A-Z]$", "", no_role))             # trailing tumour label (_A, _B)
    match = re.match(r"^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})", core)   # TCGA participant barcode
    if match:
        out.add(match.group(1))
    return {re.sub(r"[^A-Z0-9]", "", alias) for alias in out if alias}


def maf_pick_name(sample, candidates):
    """Candidates (file paths or barcodes) naming `sample`: exact name first,
    then alias overlap."""
    exact = [c for c in candidates if _maf_token(c) == _maf_token(sample)]
    if len(exact) == 1:
        return exact
    aliases = maf_sample_aliases(sample)
    return [c for c in candidates if maf_sample_aliases(c) & aliases]


def _open_text(path):
    return gzip.open(path, "rt") if str(path).lower().endswith(".gz") else open(path, "rt")


def find_mafs(maf_dir):
    """All *.maf / *.maf.gz files below maf_dir: (path, sub-folder, alias set)."""
    found = []
    for root, _dirs, files in os.walk(maf_dir):
        for name in files:
            if name.lower().endswith((".maf", ".maf.gz")):
                path = os.path.join(root, name)
                found.append(
                    (path, os.path.relpath(root, maf_dir).split(os.sep)[0], maf_sample_aliases(name))
                )
    return found


def match_mafs(samples, cohorts, mafs, cohort_dirs):
    """{sample: path}; stops if a tumour has no MAF or several candidate MAFs."""
    by_alias = {}
    for path, sub, aliases in mafs:
        for alias in aliases:
            by_alias.setdefault(alias, []).append((path, sub))
    out, problems = {}, []
    for sample, cohort in zip(samples, cohorts):
        candidates = {p: sub for a in maf_sample_aliases(sample) for p, sub in by_alias.get(a, [])}
        if len(candidates) > 1:          # prefer the cohort's own folder, then the exact file name
            own = {p: sub for p, sub in candidates.items() if sub == cohort_dirs.get(cohort)}
            candidates = own or candidates
        if len(candidates) > 1:
            candidates = {p: candidates[p] for p in maf_pick_name(sample, list(candidates))}
        if len(candidates) == 1:
            out[sample] = next(iter(candidates))
        elif not candidates:
            problems.append(f"{sample} ({cohort}): no MAF found")
        else:
            problems.append(f"{sample} ({cohort}): several MAFs match: " + ", ".join(sorted(candidates)))
    if problems:
        sys.exit(
            "cannot assign MAFs unambiguously (fix with --sample-map sample<TAB>maf_path):\n  "
            + "\n  ".join(problems)
        )
    return out


def read_maf_genes(path, sample, classes):
    """Genes with >= 1 somatic PASS protein-altering variant for `sample` in
    one MAF, and the number of such variants."""
    with _open_text(path) as handle:     # leading '#version ...' lines
        skip = 0
        for line in handle:
            if line.startswith("#"):
                skip += 1
            else:
                break
    wanted = {"Hugo_Symbol", "Variant_Classification", "FILTER", "Mutation_Status", "Tumor_Sample_Barcode"}
    table = pd.read_csv(
        path, sep="\t", skiprows=skip, dtype=str, usecols=lambda c: c in wanted,
        compression="infer", low_memory=False, keep_default_na=False,
    )
    for column in ("Hugo_Symbol", "Variant_Classification"):
        if column not in table:
            sys.exit(f"{path}: column {column} missing")
    if "Tumor_Sample_Barcode" in table:
        barcodes = table["Tumor_Sample_Barcode"].str.strip().unique()
        if len(barcodes) > 1:
            keep = maf_pick_name(sample, list(barcodes))
            if len(keep) != 1:
                sys.exit(
                    f"{path}: {len(barcodes)} Tumor_Sample_Barcode values, {len(keep)} match "
                    f"{sample}: {list(barcodes)}"
                )
            table = table[table["Tumor_Sample_Barcode"].str.strip() == keep[0]]
    if "Mutation_Status" in table:
        table = table[table["Mutation_Status"].str.strip().str.upper().isin(MAF_SOMATIC)]
    if "FILTER" in table:
        table = table[table["FILTER"].str.strip().str.upper().isin(MAF_PASS)]
    table = table[table["Variant_Classification"].str.strip().str.upper().isin(classes)]
    genes = table["Hugo_Symbol"].str.strip().str.upper()
    genes = genes[~genes.isin({"", ".", "NAN", "UNKNOWN", "NONE"})]
    return set(genes), int(len(genes))


def build_background_matrix(per_sample, out_path, maf_dir, sample_map="", match_only=False):
    """Tumours x all genes binary matrix from one MAF per tumour: 1 = at least
    one somatic PASS protein-altering variant. Written to out_path (and
    <out_path minus extension>.summary.tsv, .sample_to_maf.tsv)."""
    samples = per_sample["sample"].astype(str).tolist()
    cohorts = per_sample["cohort"].astype(str).tolist()
    classes = {c.upper() for c in MAF_PROTEIN_ALTERING}
    if sample_map:
        table = pd.read_csv(sample_map, sep="\t", header=None, dtype=str, comment="#")
        mapping = dict(zip(table[0].str.strip(), table[1].str.strip()))
        missing = [s for s in samples if s not in mapping]
        if missing:
            sys.exit(f"--sample-map lacks {len(missing)} tumours, e.g. {missing[:5]}")
    else:
        mafs = find_mafs(maf_dir)
        if not mafs:
            sys.exit(f"no *.maf / *.maf.gz files below {maf_dir}")
        print(f"{len(mafs)} MAF files below {maf_dir}", file=sys.stderr)
        mapping = match_mafs(samples, cohorts, mafs, MAF_COHORT_DIRS)
    stem = os.path.splitext(out_path)[0]
    pd.DataFrame(
        {"sample": samples, "cohort": cohorts, "maf": [mapping[s] for s in samples]}
    ).to_csv(stem + ".sample_to_maf.tsv", sep="\t", index=False)
    if match_only:
        print(f"sample -> MAF table: {stem}.sample_to_maf.tsv (--match-only: stopping here)", file=sys.stderr)
        return None

    gene_sets, n_variants = {}, {}
    for k, sample in enumerate(samples):
        gene_sets[sample], n_variants[sample] = read_maf_genes(mapping[sample], sample, classes)
        if (k + 1) % 50 == 0 or k + 1 == len(samples):
            print(f"  read {k + 1}/{len(samples)} MAFs", file=sys.stderr)
    genes = sorted(set().union(*gene_sets.values()))
    index = {g: i for i, g in enumerate(genes)}
    matrix = np.zeros((len(samples), len(genes)), dtype=np.int8)
    for k, sample in enumerate(samples):
        matrix[k, [index[g] for g in gene_sets[sample]]] = 1
    out = pd.DataFrame(matrix, index=samples, columns=genes)
    out.index.name = "sample"
    out.to_csv(out_path, sep="\t")
    summary = pd.DataFrame(
        {
            "sample": samples,
            "cohort": cohorts,
            "maf": [mapping[s] for s in samples],
            "protein_altering_variants": [n_variants[s] for s in samples],
            "genes_mutated": [len(gene_sets[s]) for s in samples],
        }
    )
    if "TMB" in per_sample:
        summary["TMB"] = per_sample["TMB"].to_numpy()
    summary.to_csv(stem + ".summary.tsv", sep="\t", index=False)
    print(
        f"background matrix: {out.shape[0]} tumours x {out.shape[1]} genes -> {out_path}",
        file=sys.stderr,
    )
    for cohort in dict.fromkeys(cohorts):
        values = summary.loc[summary["cohort"] == cohort, "protein_altering_variants"]
        print(
            f"  {cohort}: median {values.median():.0f} protein-altering variants per tumour "
            f"(range {values.min()}-{values.max()})",
            file=sys.stderr,
        )
    return out


def load_background_matrix(path, samples):
    """Background matrix (first column 'sample') in the order of `samples`."""
    background = pd.read_csv(path, sep="\t").set_index("sample")
    background.index = background.index.astype(str)
    background = background.reindex([str(s) for s in samples])
    missing = int(background.isna().any(axis=1).sum())
    if missing:
        sys.exit(f"{missing} tumours of the per-sample table are absent from {path}")
    return background.astype(int)


def fit_discover_background(matrix):
    """matrix: genes x tumours binary. Returns p_ij = sigmoid(a_i + b_j) with
    expected per-gene and per-tumour totals equal to the observed ones (the
    DISCOVER null model; convex dual solved with L-BFGS)."""
    from scipy.optimize import minimize

    matrix = np.asarray(matrix, float)
    n_genes, n_tumours = matrix.shape
    row_total, column_total = matrix.sum(1), matrix.sum(0)
    row_ok, column_ok = np.ones(n_genes, bool), np.ones(n_tumours, bool)
    while True:
        # Genes never/always altered and tumours with no/all alterations have no
        # finite parameter: fixed at the observed value, repeated until stable.
        inner = matrix[row_ok][:, column_ok]
        r, c = inner.sum(1), inner.sum(0)
        bad_r = (r <= 0) | (r >= inner.shape[1])
        bad_c = (c <= 0) | (c >= inner.shape[0])
        if not bad_r.any() and not bad_c.any():
            break
        row_ok[np.where(row_ok)[0][bad_r]] = False
        column_ok[np.where(column_ok)[0][bad_c]] = False
    gi, nj = inner.shape
    probability = matrix.copy()
    if gi == 0 or nj == 0:
        return probability

    def dual(theta):
        a, b = theta[:gi], theta[gi:]
        z = a[:, None] + b[None, :]
        p = 1.0 / (1.0 + np.exp(-z))
        return np.logaddexp(0, z).sum() - a @ r - b @ c, np.concatenate([p.sum(1) - r, p.sum(0) - c])

    fit = minimize(
        dual, np.zeros(gi + nj), jac=True, method="L-BFGS-B",
        options=dict(maxiter=10000, gtol=1e-9, ftol=1e-15),
    )
    a, b = fit.x[:gi], fit.x[gi:]
    probability[np.ix_(row_ok, column_ok)] = 1.0 / (1.0 + np.exp(-(a[:, None] + b[None, :])))
    error = max(
        np.abs(probability.sum(1) - row_total).max(),
        np.abs(probability.sum(0) - column_total).max(),
    )
    if error > 1e-3:
        print(f"warning: background margins off by {error:.3g}", file=sys.stderr)
    return probability


def poisson_binomial_pmf(probabilities):
    pmf = np.zeros(len(probabilities) + 1)
    pmf[0] = 1.0
    for q in probabilities:
        pmf[1:] = pmf[1:] * (1 - q) + pmf[:-1] * q
        pmf[0] *= 1 - q
    return pmf


def benjamini_hochberg(p_values):
    p_values = np.asarray(p_values, float)
    n = len(p_values)
    if n == 0:
        return p_values
    order = np.argsort(p_values)
    ranked = p_values[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out


def odds_ratio_status(both, only_a, only_b, neither):
    """Whether the odds ratio of a 2x2 table (tumours altered in both genes,
    in A only, in B only, in neither) can be estimated."""
    n = both + only_a + only_b + neither
    if n == 0:
        return "not estimable: no evaluable tumour"
    if both + only_a == 0 or both + only_b == 0:
        return "not estimable: a gene is altered in no tumour"
    if only_b + neither == 0 or only_a + neither == 0:
        return "not estimable: a gene is altered in every tumour"
    if min(both, only_a, only_b, neither) == 0:
        return "estimable, zero cell"
    return "estimable"


def haldane_log2_or(both, only_a, only_b, neither):
    """Haldane-Anscombe-corrected log2 odds ratio with Woolf 95% CI."""
    a, b, c, d = (x + 0.5 for x in (both, only_a, only_b, neither))
    log_or = math.log(a * d / (b * c))
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return tuple(v / math.log(2) for v in (log_or, log_or - 1.96 * se, log_or + 1.96 * se))


def mantel_haenszel_log2_or(tables):
    """Mantel-Haenszel log2 odds ratio over strata with the Robins-Breslow-
    Greenland 95% CI. tables: (both, only_a, only_b, neither) per stratum.
    None when it cannot be estimated (no stratum with both discordant-free
    products above zero)."""
    r_sum = s_sum = pr = psqr = qs = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n == 0:
            continue
        r, s = a * d / n, b * c / n
        p, q = (a + d) / n, (b + c) / n
        r_sum += r
        s_sum += s
        pr += p * r
        psqr += p * s + q * r
        qs += q * s
    if r_sum <= 0 or s_sum <= 0:
        return None
    log_or = math.log(r_sum / s_sum)
    variance = pr / (2 * r_sum ** 2) + psqr / (2 * r_sum * s_sum) + qs / (2 * s_sum ** 2)
    se = math.sqrt(variance)
    return tuple(v / math.log(2) for v in (log_or, log_or - 1.96 * se, log_or + 1.96 * se))


def interaction_pair_counts(altered, evaluable, cohorts, tested):
    """One row per pair of tested genes: evaluable tumours, marginal counts,
    2x2 table and odds ratios, pooled and per cohort.

    altered, evaluable: tumours x genes tables (0/1), same index. A tumour
    enters the 2x2 table of a pair only when both genes are evaluable in it.
    """
    cohorts = np.asarray(cohorts).astype(str)
    cohort_names = list(dict.fromkeys(cohorts))
    rows = []
    for gene_a, gene_b in itertools.combinations(tested, 2):
        usable = (evaluable[gene_a].to_numpy() == 1) & (evaluable[gene_b].to_numpy() == 1)
        xa = altered[gene_a].to_numpy()[usable].astype(int)
        xb = altered[gene_b].to_numpy()[usable].astype(int)
        pair_cohorts = cohorts[usable]
        both = int((xa * xb).sum())
        only_a, only_b = int(xa.sum() - both), int(xb.sum() - both)
        n = int(usable.sum())
        neither = n - both - only_a - only_b
        row = {
            "gene_a": gene_a,
            "gene_b": gene_b,
            "n_evaluable": n,
            "n_a": both + only_a,
            "n_b": both + only_b,
            "percent_a": 100.0 * (both + only_a) / n if n else np.nan,
            "percent_b": 100.0 * (both + only_b) / n if n else np.nan,
            "both": both,
            "only_a": only_a,
            "only_b": only_b,
            "neither": neither,
        }
        strata_tables = []
        cohort_columns = {}
        for cohort in cohort_names:
            index = pair_cohorts == cohort
            b_ = int((xa[index] * xb[index]).sum())
            oa, ob = int(xa[index].sum() - b_), int(xb[index].sum() - b_)
            ne = int(index.sum()) - b_ - oa - ob
            strata_tables.append((b_, oa, ob, ne))
            status = odds_ratio_status(b_, oa, ob, ne)
            cohort_columns[f"{cohort}_n_evaluable"] = int(index.sum())
            cohort_columns[f"{cohort}_both"] = b_
            cohort_columns[f"{cohort}_only_a"] = oa
            cohort_columns[f"{cohort}_only_b"] = ob
            cohort_columns[f"{cohort}_neither"] = ne
            if status.startswith("estimable"):
                value, low, high = haldane_log2_or(b_, oa, ob, ne)
            else:
                value = low = high = np.nan
            cohort_columns[f"{cohort}_log2_OR"] = value
            cohort_columns[f"{cohort}_log2_OR_lo"] = low
            cohort_columns[f"{cohort}_log2_OR_hi"] = high
            cohort_columns[f"{cohort}_OR_status"] = status
        # Pooled: cohort-stratified Mantel-Haenszel; when that cannot be
        # estimated, the Haldane-Anscombe-corrected odds ratio of the pooled
        # table (not stratified), flagged in pooled_OR_estimator.
        pooled_status = odds_ratio_status(both, only_a, only_b, neither)
        stratified = mantel_haenszel_log2_or(strata_tables) if len(cohort_names) > 1 else None
        if not pooled_status.startswith("estimable"):
            value = low = high = np.nan
            estimator = pooled_status
        elif stratified is not None:
            value, low, high = stratified
            estimator = "Mantel-Haenszel (cohort-stratified)"
        else:
            value, low, high = haldane_log2_or(both, only_a, only_b, neither)
            estimator = (
                "Haldane-Anscombe (pooled table; Mantel-Haenszel not estimable)"
                if len(cohort_names) > 1
                else "Haldane-Anscombe (single cohort)"
            )
        row["pooled_log2_OR"] = value
        row["pooled_log2_OR_lo"] = low
        row["pooled_log2_OR_hi"] = high
        row["pooled_OR_estimator"] = estimator
        crude = (
            haldane_log2_or(both, only_a, only_b, neither)
            if pooled_status.startswith("estimable")
            else (np.nan, np.nan, np.nan)
        )
        row["crude_log2_OR_Haldane"] = crude[0]
        row["crude_log2_OR_Haldane_lo"] = crude[1]
        row["crude_log2_OR_Haldane_hi"] = crude[2]
        row.update(cohort_columns)
        rows.append(row)
    return pd.DataFrame(rows)


def silence_fd1():
    """The discover package's Fortran solver prints progress to file descriptor
    1; the interactions command writes its own messages to stderr, so fd 1 goes
    to /dev/null for the rest of the run."""
    sys.stdout.flush()
    os.dup2(os.open(os.devnull, os.O_WRONLY), 1)


def interaction_tests(
    altered,
    evaluable,
    cohorts,
    tested,
    stratify=True,
    background=None,
    engine="builtin",
    fdr_method="DBH",
    analysis="main",
    verbose=False,
    description="",
    quiet=False,
):
    """DISCOVER-type test of every pair of `tested` genes.

    altered / evaluable: tumours x scored genes (0/1). Entries that are not
    evaluable must be 0 in `altered`: the test needs a complete matrix, so an
    uncallable gene counts as not altered in the test, while the tumour is
    left out of the 2x2 table and odds ratios of the pairs with that gene.
    background: optional tumours x all genes matrix (same tumour order); the
    scored-gene columns are replaced by `altered` before the null model is
    fitted. Null model: p_ij = sigmoid(a_i + b_j), fitted within each cohort
    when stratify is true; the number of tumours altered in both genes is
    Poisson-binomial with q_j = p_Aj * p_Bj. Two one-sided tests per pair
    (mutual exclusivity: P(K <= observed); co-occurrence: P(K >= observed)),
    each direction corrected as its own family.
    description: text for the analysis (default: INTERACTION_ANALYSES).
    Returns (pairs table, description of the run).
    """
    cohorts = np.asarray(cohorts).astype(str)
    if ((altered.to_numpy() == 1) & (evaluable.to_numpy() != 1)).any():
        raise AssertionError("altered = 1 where the gene is not evaluable")
    counts = interaction_pair_counts(altered, evaluable, cohorts, tested)
    if not len(counts):
        raise ValueError(f"{analysis}: fewer than two genes to test")

    if background is not None:
        full = background.copy()
        full.index = altered.index
        for gene in altered.columns:
            full[gene] = altered[gene].to_numpy()
        full = full.astype(int)
        background_note = f"{full.shape[1]} genes (genome-wide)"
    else:
        full = altered.astype(int)
        background_note = (
            f"the {full.shape[1]} scored driver genes only (conservative for co-occurrence)"
        )
    matrix = full.to_numpy().T.astype(float)                 # genes x tumours
    gene_index = {gene: i for i, gene in enumerate(full.columns)}
    strata = cohorts if stratify else np.array(["all"] * len(cohorts))

    package_version = ""
    if engine == "discover":
        try:
            import discover
        except ImportError:
            sys.exit(
                "the DISCOVER package is not importable in this Python.\n"
                "  on TSCC: conda activate discover\n"
                "  or run with --engine builtin (same null model, plain BH q-values)"
            )
        events = pd.DataFrame(matrix.astype(int), index=list(full.columns), columns=list(full.index))
        if not verbose:
            silence_fd1()
        discover_matrix = discover.DiscoverMatrix(events, strata=strata if stratify else None)
        probability = np.asarray(discover_matrix.bg, float)
        subset = discover_matrix[np.asarray(tested, dtype=object)]
        package_version = str(getattr(discover, "__version__", "unknown"))
    else:
        probability = np.zeros_like(matrix)
        for stratum in np.unique(strata):
            index = strata == stratum
            probability[:, index] = fit_discover_background(matrix[:, index])

    expected, p_me, p_co = [], [], []
    for gene_a, gene_b in zip(counts["gene_a"], counts["gene_b"]):
        xa, xb = matrix[gene_index[gene_a]], matrix[gene_index[gene_b]]
        both = int((xa * xb).sum())
        q = probability[gene_index[gene_a]] * probability[gene_index[gene_b]]
        pmf = poisson_binomial_pmf(q)
        expected.append(float(q.sum()))
        p_me.append(float(pmf[: both + 1].sum()))
        p_co.append(float(pmf[both:].sum()))
    result = counts.copy()
    result.insert(0, "analysis", analysis)
    result["expected_both"] = expected
    # Sign of observed - expected (not the direction of the smaller P value).
    excess = result["both"].to_numpy(dtype=float) - result["expected_both"].to_numpy(dtype=float)
    result["direction_observed"] = np.where(
        excess > 1e-9, "co-occurrence", np.where(excess < -1e-9, "mutual exclusivity", "none")
    )
    result["p_ME"] = np.minimum(p_me, 1.0)
    result["p_CO"] = np.minimum(p_co, 1.0)

    pi0 = {"ME": np.nan, "CO": np.nan}
    if engine == "discover":
        def pick(table, a_, b_):                 # result matrices hold each pair once
            value = table.loc[a_, b_]
            return value if np.isfinite(value) else table.loc[b_, a_]

        for alternative, family in (("less", "ME"), ("greater", "CO")):
            test = discover.pairwise_discover_test(subset, alternative=alternative, fdr_method=fdr_method)
            p_package = np.array(
                [pick(test.pvalues, a_, b_) for a_, b_ in zip(result["gene_a"], result["gene_b"])], float
            )
            q_package = np.array(
                [pick(test.qvalues, a_, b_) for a_, b_ in zip(result["gene_a"], result["gene_b"])], float
            )
            difference = float(np.nanmax(np.abs(p_package - result[f"p_{family}"].to_numpy())))
            result[f"p_{family}"] = p_package
            # The package calls a pair significant when pi0 * q is below the threshold.
            result[f"q_{family}"] = np.minimum(test.pi0 * q_package, 1.0)
            result[f"q_{family}_before_pi0"] = q_package
            pi0[family] = float(test.pi0)
            if not quiet:
              print(
                f"  {analysis} / {family}: {fdr_method} q-values, pi0 = {test.pi0:.3f}; "
                f"max |p(package) - p(Poisson-binomial tail of this script on the package's "
                f"background probabilities)| = {difference:.1e}",
                file=sys.stderr,
              )
        correction = (
            "discrete Benjamini-Hochberg (DISCOVER package), q = pi0 x q"
            if fdr_method == "DBH"
            else "Benjamini-Hochberg (DISCOVER package), q = pi0 x q"
        )
    else:
        for family in ("ME", "CO"):
            result[f"q_{family}"] = benjamini_hochberg(result[f"p_{family}"])
            result[f"q_{family}_before_pi0"] = result[f"q_{family}"]
        correction = "Benjamini-Hochberg"
    # For comparison: plain Benjamini-Hochberg within each family, and one
    # family holding both directions (2 x pairs tests), plain BH.
    for family in ("ME", "CO"):
        result[f"q_{family}_plain_BH"] = benjamini_hochberg(result[f"p_{family}"])
    both_directions = benjamini_hochberg(
        np.concatenate([result["p_ME"].to_numpy(), result["p_CO"].to_numpy()])
    )
    result["q_ME_both_directions_BH"] = both_directions[: len(result)]
    result["q_CO_both_directions_BH"] = both_directions[len(result):]
    result["pi0_ME"], result["pi0_CO"] = pi0["ME"], pi0["CO"]
    result["family_ME"] = f"{analysis}:ME"
    result["family_CO"] = f"{analysis}:CO"
    result["family_size"] = len(result)
    result["test"] = INTERACTION_TEST_NAME[engine] + (f" {package_version}" if package_version else "")
    result["correction"] = correction
    result["strata"] = "cohort" if stratify else "none"
    result["background"] = background_note
    description = description or INTERACTION_ANALYSES.get(analysis, analysis)
    result["analysis_description"] = description
    result["n_tumours"] = int(len(altered))
    # The test needs a complete matrix: a tumour in which one gene of the pair
    # is not evaluable enters the test as not altered, but not the 2x2 table.
    not_in_table = (len(altered) - result["n_evaluable"]).astype(int)
    result["tumours_not_evaluable_unaltered_in_test"] = not_in_table
    if int(not_in_table.max()) > 0 and not quiet:
        print(
            f"WARNING {analysis}: {int((not_in_table > 0).sum())} of {len(result)} pairs have tumours "
            f"in which a gene is not evaluable (up to {int(not_in_table.max())} per pair). They are "
            "left out of the 2x2 table and odds ratios, but enter the pair test as not altered "
            "(column tumours_not_evaluable_unaltered_in_test).",
            file=sys.stderr,
        )

    info = {
        "analysis": analysis,
        "description": description,
        "engine": engine,
        "test": result["test"].iat[0],
        "correction": correction,
        "strata": "cohort" if stratify else "none",
        "background": background_note,
        "n_tumours": int(len(altered)),
        "n_genes": len(tested),
        "genes": ", ".join(tested),
        "n_pairs": int(len(result)),
        "pi0_ME": pi0["ME"],
        "pi0_CO": pi0["CO"],
    }
    return result, info


def interaction_family_table(pairs, infos):
    """One row per analysis and direction: the multiple-testing families."""
    rows = []
    for info in infos:
        sub = pairs.loc[pairs["analysis"] == info["analysis"]]
        for family, label in (("ME", "mutual exclusivity"), ("CO", "co-occurrence")):
            rows.append(
                {
                    "analysis": info["analysis"],
                    "analysis_description": info["description"],
                    "family": f"{info['analysis']}:{family}",
                    "direction": label,
                    "alternative": "fewer tumours altered in both genes than expected"
                    if family == "ME"
                    else "more tumours altered in both genes than expected",
                    "n_tumours": info["n_tumours"],
                    "n_genes": info["n_genes"],
                    "n_pairs": info["n_pairs"],
                    "n_tests_in_family": info["n_pairs"],
                    "test": info["test"],
                    "correction": info["correction"],
                    "pi0": info[f"pi0_{family}"],
                    "strata": info["strata"],
                    "background": info["background"],
                    "pairs_q_below_0.1": int((sub[f"q_{family}"] < 0.1).sum()),
                    "pairs_q_below_0.05": int((sub[f"q_{family}"] < 0.05).sum()),
                    "pairs_nominal_p_below_0.05": int((sub[f"p_{family}"] < 0.05).sum()),
                    "genes": info["genes"],
                }
            )
    return pd.DataFrame(rows)


def per_sample_interaction_matrices(per_sample, functional=False):
    """Altered and evaluable tables (tumours x scored genes) from the
    <prefix>.per_sample.tsv table of the figure run."""
    genes = [c[: -len("_hit_types")] for c in per_sample.columns if c.endswith("_hit_types")]
    altered, evaluable = {}, {}
    for gene in genes:
        one_hit = (per_sample[f"{gene}_hit_types"].astype(str) != ".").astype(int).to_numpy()
        if functional and f"{gene}_biallelic" in per_sample:
            altered[gene] = per_sample[f"{gene}_biallelic"].astype(float).eq(1).astype(int).to_numpy()
            column = f"{gene}_evaluable_functional"
        else:
            altered[gene] = one_hit
            column = f"{gene}_evaluable_one_hit"
        if column not in per_sample:
            sys.exit(
                f"the per-sample table lacks {column}: write it again with this version of "
                "oncoplot_one_hit.py"
            )
        evaluable[gene] = per_sample[column].astype(int).to_numpy()
    index = per_sample["sample"].astype(str).to_numpy()
    return pd.DataFrame(altered, index=index), pd.DataFrame(evaluable, index=index)


def eligible_interaction_genes(one_hit, min_percent):
    """Genes altered (one hit) in >= min_percent % of all tumours, in table order."""
    minimum = math.ceil(min_percent / 100 * len(one_hit) - 1e-9)
    return [g for g in one_hit.columns if int(one_hit[g].sum()) >= minimum], minimum


# -----------------------------------------------------------------------------
# Validation of the pair test (written by the `interactions` command)
#   1. stratified permutation test: needs no model of the alteration
#      probabilities; each gene is shuffled among tumours of the same cohort
#      and burden class;
#   2. fit of the DISCOVER null to the tested genes across tumour burden;
#   3. the DISCOVER test rerun on data sets without any pair relationship.
# -----------------------------------------------------------------------------
PERMUTATION_BURDEN_RATIO = 1.5            # burden class: max / min burden <= this factor
PERMUTATION_SENSITIVITY = (("burden1.25", 1.25), ("burden2", 2.0), ("cohort_only", float("inf")))
NULL_CALL_Q = 0.1                         # a "call" in the null data sets: q below this
NULL_KINDS = {
    "A_margins": (
        "whole tumour x gene matrix shuffled within cohort (curveball): every tumour keeps its number "
        "of altered genes and every gene its frequency in the cohort"
    ),
    "B_burden_class": (
        "each tested gene shuffled among tumours of the same cohort and burden class (burden within a "
        f"factor {PERMUTATION_BURDEN_RATIO:g}), independently of the other genes; background unchanged: "
        "every gene keeps its frequency and its observed relation to burden"
    ),
}


def burden_strata(cohorts, burden, ratio):
    """Label per tumour: cohort and burden class. Tumours of a cohort are
    ordered by burden; a new class starts when the burden exceeds `ratio`
    times the lowest burden of the current class (ratio = inf: cohort only)."""
    cohorts = np.asarray(cohorts).astype(str)
    burden = np.asarray(burden, float)
    labels = np.empty(len(cohorts), dtype=object)
    for cohort in pd.unique(cohorts):
        index = np.where(cohorts == cohort)[0]
        index = index[np.argsort(burden[index], kind="stable")]
        k, low = 0, burden[index[0]]
        for i in index:
            if burden[i] > ratio * max(low, 1.0):
                k, low = k + 1, burden[i]
            labels[i] = f"{cohort}:{k}"
    return labels


def _shuffle_within_strata(matrix, codes, rng):
    """Shuffle every column of `matrix` within strata; rows must be sorted by
    stratum and `codes` holds the stratum number of each row."""
    keys = codes[:, None] + rng.random(matrix.shape)
    return np.take_along_axis(matrix, np.argsort(keys, axis=0), axis=0)


def stratified_permutation_test(matrix, strata, n_permutations, seed):
    """matrix: tumours x genes (0/1). Null: within a stratum the alterations
    of two genes are independent. Each permutation shuffles every gene within
    strata. Returns for the gene pairs i < j (order of np.triu_indices):
    observed overlap, mean overlap of the permutations, and the one-sided
    P values (1 + number of permutations as or more extreme) / (1 + N)."""
    codes = pd.factorize(np.asarray(strata))[0]
    order = np.argsort(codes, kind="stable")
    x = np.asarray(matrix, dtype=np.int64)[order]
    codes = codes[order].astype(float)
    upper = np.triu_indices(x.shape[1], 1)
    observed = (x.T @ x)[upper]
    fewer = np.zeros(len(observed))
    more = np.zeros(len(observed))
    total = np.zeros(len(observed))
    rng = np.random.default_rng(seed)
    for _ in range(n_permutations):
        y = _shuffle_within_strata(x, codes, rng)
        both = (y.T @ y)[upper]
        fewer += both <= observed
        more += both >= observed
        total += both
    return (
        observed, total / n_permutations, (fewer + 1) / (n_permutations + 1),
        (more + 1) / (n_permutations + 1), len(np.unique(codes)),
    )


def validation_permutation_table(main_pairs, altered, cohorts, burden, tested, n_permutations, seed):
    """Permutation test of every pair of the main analysis, next to the
    DISCOVER result. Main strata: cohort x burden class (PERMUTATION_BURDEN_RATIO);
    other strata as sensitivity analyses. q: Benjamini-Hochberg within direction."""
    matrix = altered[tested].to_numpy()
    upper = np.triu_indices(len(tested), 1)
    position = {(tested[i], tested[j]): k for k, (i, j) in enumerate(zip(*upper))}
    rows = [position[(a, b)] if (a, b) in position else position[(b, a)]
            for a, b in zip(main_pairs["gene_a"], main_pairs["gene_b"])]
    out = main_pairs[["gene_a", "gene_b", "n_evaluable", "both"]].copy()
    for column in ("expected_both", "p_ME", "q_ME", "p_CO", "q_CO"):
        out[f"discover_{column}"] = main_pairs[column].to_numpy()
    descriptions = {}
    variants = (("", PERMUTATION_BURDEN_RATIO),) + tuple((f"_{tag}", ratio) for tag, ratio in PERMUTATION_SENSITIVITY)
    for tag, ratio in variants:
        strata = burden_strata(cohorts, burden, ratio)
        observed, mean_both, p_me, p_co, n_strata = stratified_permutation_test(matrix, strata, n_permutations, seed)
        if not (observed[rows] == main_pairs["both"].to_numpy()).all() and bool((main_pairs["n_evaluable"] == len(altered)).all()):
            raise AssertionError("permutation test: overlaps differ from the pair table")
        out[f"perm{tag}_expected_both"] = mean_both[rows]
        out[f"perm{tag}_p_ME"] = p_me[rows]
        out[f"perm{tag}_q_ME"] = benjamini_hochberg(p_me[rows])
        out[f"perm{tag}_p_CO"] = p_co[rows]
        out[f"perm{tag}_q_CO"] = benjamini_hochberg(p_co[rows])
        descriptions[tag] = (
            ("cohort" if np.isinf(ratio) else f"cohort x burden class (burden within a factor {ratio:g})")
            + f"; {n_strata} strata; {n_permutations} permutations; Benjamini-Hochberg within direction"
        )
        print(
            f"  permutation test, {descriptions[tag]}: q < {NULL_CALL_Q:g}: "
            f"{int((out[f'perm{tag}_q_ME'] < NULL_CALL_Q).sum())} exclusive, "
            f"{int((out[f'perm{tag}_q_CO'] < NULL_CALL_Q).sum())} co-occurring",
            file=sys.stderr,
        )
    out["perm_n_permutations"] = int(n_permutations)
    out["perm_strata"] = descriptions[""]
    for tag, _ratio in PERMUTATION_SENSITIVITY:
        out[f"perm_{tag}_strata"] = descriptions[f"_{tag}"]
    return out


def null_fit_by_burden(full, altered, cohorts, tested, burden, tmb, hypermutator_tmb):
    """How the DISCOVER null (fitted within cohort) sits on the tested genes
    across tumour burden: alterations of the tested genes and their pairwise
    overlaps, observed and expected, by burden class of the tumours."""
    cohorts = np.asarray(cohorts).astype(str)
    columns = {gene: k for k, gene in enumerate(full.columns)}
    position = [columns[g] for g in tested]
    values = full.to_numpy()
    probability = np.zeros((len(full), len(tested)))
    for cohort in pd.unique(cohorts):
        rows = np.where(cohorts == cohort)[0]
        probability[rows] = fit_discover_background(values[rows].T.astype(float))[position].T
    observed = altered[tested].to_numpy().astype(float)
    n_obs, n_exp = observed.sum(1), probability.sum(1)
    pairs_obs = n_obs * (n_obs - 1) / 2
    pairs_exp = (n_exp ** 2 - (probability ** 2).sum(1)) / 2
    order = np.argsort(burden, kind="stable")
    edges = [0, 0.25, 0.5, 0.75, 0.9, 0.97, 1.0]
    groups = [
        (f"burden {int(lo * 100)}-{int(hi * 100)}%", order[int(round(lo * len(order))): int(round(hi * len(order)))])
        for lo, hi in zip(edges[:-1], edges[1:])
    ]
    tmb = np.asarray(tmb, float)
    groups.append((f"TMB > {hypermutator_tmb:g} per Mb", np.where(tmb > hypermutator_tmb)[0]))
    groups.append(("all tumours", np.arange(len(order))))
    rows = []
    for label, index in groups:
        if not len(index):
            continue
        rows.append(
            {
                "tumours": label,
                "n_tumours": int(len(index)),
                "genes_altered_genome_wide_min": int(np.min(np.asarray(burden)[index])),
                "genes_altered_genome_wide_max": int(np.max(np.asarray(burden)[index])),
                "tested_gene_alterations_observed": int(n_obs[index].sum()),
                "tested_gene_alterations_expected": float(n_exp[index].sum()),
                "pair_overlaps_observed": int(pairs_obs[index].sum()),
                "pair_overlaps_expected": float(pairs_exp[index].sum()),
                "pair_overlaps_observed_minus_expected": float(pairs_obs[index].sum() - pairs_exp[index].sum()),
            }
        )
    return pd.DataFrame(rows)


def curveball_within_cohort(matrix, cohorts, rng, trades_per_tumour=40):
    """Shuffle a tumours x genes 0/1 matrix within each cohort, keeping every
    row total and every column total of the cohort (curveball: two tumours
    exchange a random part of the genes altered in only one of them)."""
    out = np.zeros_like(matrix)
    for cohort in pd.unique(cohorts):
        rows = np.where(cohorts == cohort)[0]
        if len(rows) < 2:
            out[rows] = matrix[rows]
            continue
        sets = [np.flatnonzero(matrix[r]) for r in rows]
        for _ in range(trades_per_tumour * len(rows)):
            i, j = rng.choice(len(rows), 2, replace=False)
            common = np.intersect1d(sets[i], sets[j], assume_unique=True)
            only_i = np.setdiff1d(sets[i], common, assume_unique=True)
            only_j = np.setdiff1d(sets[j], common, assume_unique=True)
            if not len(only_i) or not len(only_j):
                continue
            pool = np.concatenate([only_i, only_j])
            rng.shuffle(pool)
            sets[i] = np.concatenate([common, pool[: len(only_i)]])
            sets[j] = np.concatenate([common, pool[len(only_i):]])
        for r, members in zip(rows, sets):
            out[r, members] = 1
        if not ((out[rows].sum(0) == matrix[rows].sum(0)).all() and (out[rows].sum(1) == matrix[rows].sum(1)).all()):
            raise AssertionError("curveball: totals changed")
    return out


_NULL_STATE = {}


def _null_init(state):
    _NULL_STATE.clear()
    _NULL_STATE.update(state)


def _null_dataset(task):
    """One data set without pair relationships, tested like the real data."""
    kind, seed = task
    state = _NULL_STATE
    rng = np.random.default_rng(seed)
    altered, tested = state["altered"], state["tested"]
    if kind == "A_margins":
        shuffled = curveball_within_cohort(state["full"], state["cohorts"], rng)
        background = pd.DataFrame(shuffled, index=altered.index, columns=state["columns"])
        new = background[list(altered.columns)].astype(int)
    else:
        order, codes = state["order"], state["codes"]
        values = _shuffle_within_strata(altered[tested].to_numpy()[order], codes, rng)
        restored = np.empty_like(values)
        restored[order] = values
        new = altered.copy()
        new[tested] = restored
        background = state["background"]
    table, _info = interaction_tests(
        new, state["all_evaluable"], state["cohorts"], tested, stratify=True, background=background,
        engine=state["engine"], fdr_method=state["fdr_method"], analysis="main", quiet=True,
    )
    changed = float((new[tested].to_numpy() != altered[tested].to_numpy()).mean())
    return (kind, seed, changed) + tuple(
        table[column].to_numpy(dtype=float) for column in ("both", "expected_both", "p_ME", "p_CO", "q_ME", "q_CO")
    )


def run_null_datasets(state, n_datasets, jobs, seed):
    """n_datasets of each kind of NULL_KINDS; {kind: {name: array (data sets x pairs)}}."""
    tasks = [(kind, seed * 1000003 + 7919 * k + n) for k, kind in enumerate(NULL_KINDS) for n in range(n_datasets)]
    results = []

    def progress():
        if len(results) % 50 == 0 or len(results) == len(tasks):
            print(f"  null data sets tested: {len(results)}/{len(tasks)}", file=sys.stderr)

    if jobs <= 1:
        _null_init(state)
        for task in tasks:
            results.append(_null_dataset(task))
            progress()
    else:
        import multiprocessing

        with multiprocessing.get_context("spawn").Pool(jobs, initializer=_null_init, initargs=(state,)) as pool:
            for result in pool.imap_unordered(_null_dataset, tasks, chunksize=2):
                results.append(result)
                progress()
    results.sort(key=lambda r: (r[0], r[1]))
    names = ("changed", "both", "expected_both", "p_ME", "p_CO", "q_ME", "q_CO")
    return {
        kind: {name: np.array([r[2 + k] for r in results if r[0] == kind]) for k, name in enumerate(names)}
        for kind in NULL_KINDS
    }


def null_calibration_tables(nulls, main_pairs):
    """Summary of the DISCOVER test on the null data sets: one row per kind
    and direction, and one row per kind and pair."""
    names = {"ME": "mutual exclusivity", "CO": "co-occurrence"}
    summary, by_pair = [], []
    for kind, data in nulls.items():
        n_datasets = len(data["changed"])
        if not n_datasets:
            continue
        for family in ("ME", "CO"):
            p, q = data[f"p_{family}"], data[f"q_{family}"]
            calls = (q < NULL_CALL_Q).sum(1)
            real_calls = int((main_pairs[f"q_{family}"] < NULL_CALL_Q).sum())
            summary.append(
                {
                    "null": kind,
                    "null_description": NULL_KINDS[kind],
                    "direction": names[family],
                    "n_null_datasets": n_datasets,
                    "pairs_per_dataset": int(p.shape[1]),
                    "percent_tests_P_below_0.05": 100.0 * float((p < 0.05).mean()),
                    "percent_tests_P_below_0.01": 100.0 * float((p < 0.01).mean()),
                    "q_threshold": NULL_CALL_Q,
                    "calls_total": int(calls.sum()),
                    "calls_per_dataset_mean": float(calls.mean()),
                    "calls_per_dataset_max": int(calls.max()),
                    "percent_datasets_with_a_call": 100.0 * float((calls >= 1).mean()),
                    "calls_in_real_data": real_calls,
                    "percent_datasets_with_at_least_as_many_calls_as_real_data": (
                        100.0 * float((calls >= real_calls).mean()) if real_calls else np.nan
                    ),
                    "overlaps_summed_over_pairs_null_mean": float(data["both"].sum(1).mean()),
                    "overlaps_summed_over_pairs_null_sd": float(data["both"].sum(1).std()),
                    "overlaps_summed_over_pairs_expected_by_test": float(data["expected_both"].sum(1).mean()),
                    "overlaps_summed_over_pairs_real_data": int(main_pairs["both"].sum()),
                    "percent_tested_gene_entries_changed_by_shuffle": 100.0 * float(data["changed"].mean()),
                }
            )
        real_both = main_pairs["both"].to_numpy(dtype=float)
        table = main_pairs[["gene_a", "gene_b", "both", "expected_both", "q_ME", "q_CO"]].copy()
        table.insert(0, "null", kind)
        table["n_null_datasets"] = n_datasets
        table["null_both_mean"] = data["both"].mean(0)
        table["null_datasets_both_at_most_real"] = (data["both"] <= real_both).sum(0)
        table["null_datasets_both_at_least_real"] = (data["both"] >= real_both).sum(0)
        table["null_datasets_called_exclusive"] = (data["q_ME"] < NULL_CALL_Q).sum(0)
        table["null_datasets_called_co_occurring"] = (data["q_CO"] < NULL_CALL_Q).sum(0)
        by_pair.append(table)
    return pd.DataFrame(summary), (pd.concat(by_pair, ignore_index=True) if by_pair else pd.DataFrame())


def interaction_validation(args, pairs, per_sample, one_hit, background, cohorts, tested):
    """Validation tables of the main analysis; returns the pairs table with the
    permutation-test columns added to the rows of the main analysis."""
    prefix = args.out_prefix + ".validation"
    main = pairs.loc[pairs["analysis"].eq("main")].reset_index(drop=True)
    full = background.copy()
    full.index = one_hit.index
    for gene in one_hit.columns:
        full[gene] = one_hit[gene].to_numpy()
    full = full.astype(np.int8)
    burden = full.to_numpy().sum(1)
    print(f"validation of the main analysis ({len(tested)} genes, {len(main)} pairs)", file=sys.stderr)

    permutation = validation_permutation_table(main, one_hit, cohorts, burden, tested, args.permutations, args.seed)
    permutation.to_csv(prefix + ".permutation_test.tsv", sep="\t", index=False, float_format="%.6g")
    added = ["perm_expected_both", "perm_p_ME", "perm_q_ME", "perm_p_CO", "perm_q_CO", "perm_strata"]
    keyed = permutation.set_index(["gene_a", "gene_b"])
    is_main = pairs["analysis"].eq("main").to_numpy()
    keys = list(zip(pairs.loc[is_main, "gene_a"], pairs.loc[is_main, "gene_b"]))
    for column in added:
        pairs[column] = "" if column == "perm_strata" else np.nan
        pairs.loc[is_main, column] = keyed.loc[keys, column].to_numpy()

    tmb = pd.to_numeric(per_sample["TMB"], errors="coerce").to_numpy()
    fit = null_fit_by_burden(full, one_hit, cohorts, tested, burden, tmb, args.hypermutator_tmb)
    fit.to_csv(prefix + ".null_fit_by_burden.tsv", sep="\t", index=False, float_format="%.6g")
    written = [".permutation_test.tsv", ".null_fit_by_burden.tsv"]

    if args.null_datasets > 0:
        strata = burden_strata(cohorts, burden, PERMUTATION_BURDEN_RATIO)
        codes = pd.factorize(strata)[0]
        order = np.argsort(codes, kind="stable")
        state = {
            "altered": one_hit.astype(int),
            "all_evaluable": pd.DataFrame(1, index=one_hit.index, columns=one_hit.columns),
            "tested": list(tested),
            "cohorts": np.asarray(cohorts).astype(str),
            "full": full.to_numpy(),
            "columns": list(full.columns),
            "background": background,
            "order": order,
            "codes": codes[order].astype(float),
            "engine": args.engine,
            "fdr_method": args.fdr_method,
        }
        print(
            f"  DISCOVER test on {args.null_datasets} null data sets of each kind ({args.jobs} processes) ...",
            file=sys.stderr,
        )
        nulls = run_null_datasets(state, args.null_datasets, args.jobs, args.seed)
        summary, by_pair = null_calibration_tables(nulls, main)
        summary.to_csv(prefix + ".null_calibration.tsv", sep="\t", index=False, float_format="%.6g")
        by_pair.to_csv(prefix + ".null_pairs.tsv", sep="\t", index=False, float_format="%.6g")
        written += [".null_calibration.tsv", ".null_pairs.tsv"]
        for _, row in summary.iterrows():
            print(
                f"  null {row['null']}, {row['direction']}: P < 0.05 in {row['percent_tests_P_below_0.05']:.2f}% "
                f"of tests; data sets with a call at q < {NULL_CALL_Q:g}: {row['percent_datasets_with_a_call']:.1f}%",
                file=sys.stderr,
            )
    else:
        for name in (".null_calibration.tsv", ".null_pairs.tsv"):      # no stale tables next to new ones
            if os.path.exists(prefix + name):
                os.remove(prefix + name)
    print("wrote " + ", ".join(prefix + name for name in written), file=sys.stderr)
    return pairs


def interactions_main(argv):
    """`python oncoplot_one_hit.py interactions ...`: background matrix,
    main analysis and sensitivity analyses of Figure 2d."""
    parser = argparse.ArgumentParser(
        prog="oncoplot_one_hit.py interactions",
        description="Driver co-occurrence / mutual exclusivity tests of Figure 2d.",
    )
    parser.add_argument("--per-sample", required=True, help="<prefix>.per_sample.tsv of the figure run")
    parser.add_argument("--out-prefix", required=True, help="outputs: <out-prefix>.interaction_pairs.tsv, ...")
    parser.add_argument(
        "--background-matrix",
        default="",
        help="tumours x all genes binary TSV (first column 'sample'); built from the MAFs when not given",
    )
    parser.add_argument("--maf-dir", default=MAF_ROOT, help=f"MAFs, searched recursively (default {MAF_ROOT})")
    parser.add_argument("--sample-map", default="", help="optional TSV sample<TAB>maf_path")
    parser.add_argument("--match-only", action="store_true", help="write the sample -> MAF table and stop")
    parser.add_argument("--no-background", action="store_true", help="fit the null model on the driver genes only")
    parser.add_argument("--engine", choices=["discover", "builtin"], default="discover")
    parser.add_argument("--fdr-method", choices=["DBH", "BH"], default="DBH")
    parser.add_argument("--min-percent", type=float, default=5.0, help="eligible genes: altered in >= this %% of all tumours")
    parser.add_argument("--min-altered", type=int, default=INTERACTION_MIN_ALTERED)
    parser.add_argument("--hypermutator-tmb", type=float, default=50.0)
    parser.add_argument("--verbose", action="store_true", help="show the discover package's solver output")
    parser.add_argument(
        "--permutations", type=int, default=20000,
        help="validation: permutations of the stratified permutation test (default 20000)",
    )
    parser.add_argument(
        "--null-datasets", type=int, default=200,
        help="validation: data sets without pair relationships, of each of the two kinds, on which the "
        "test is rerun (default 200; 0 = skip this part)",
    )
    parser.add_argument("--jobs", type=int, default=min(4, os.cpu_count() or 1), help="processes for the null data sets")
    parser.add_argument("--seed", type=int, default=1, help="random seed of the validation")
    parser.add_argument("--skip-validation", action="store_true", help="pair tests only, no validation tables")
    args = parser.parse_args(argv)

    per_sample = pd.read_csv(args.per_sample, sep="\t")
    for column in ("sample", "cohort", "TMB"):
        if column not in per_sample:
            sys.exit(f"{args.per_sample}: column {column} missing")
    out_dir = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(out_dir, exist_ok=True)

    background = None
    if not args.no_background:
        if args.background_matrix:
            background = load_background_matrix(args.background_matrix, per_sample["sample"])
            print(f"background matrix: {args.background_matrix}", file=sys.stderr)
        else:
            built = build_background_matrix(
                per_sample, args.out_prefix + ".background_allgenes.tsv", args.maf_dir,
                args.sample_map, args.match_only,
            )
            if built is None:
                return
            background = built.astype(int)
    elif args.match_only:
        sys.exit("--match-only needs the MAFs (drop --no-background)")

    one_hit, one_hit_evaluable = per_sample_interaction_matrices(per_sample, functional=False)
    functional, functional_evaluable = per_sample_interaction_matrices(per_sample, functional=True)
    eligible, minimum = eligible_interaction_genes(one_hit, args.min_percent)
    print(
        f"{len(per_sample)} tumours; {one_hit.shape[1]} scored genes; {len(eligible)} altered (one hit) in "
        f">= {args.min_percent:g}% of all tumours (>= {minimum}): " + ", ".join(eligible),
        file=sys.stderr,
    )
    # A tumour without a TMB value is kept (it is not known to be hypermutated).
    tmb = pd.to_numeric(per_sample["TMB"], errors="coerce")
    keep = ~(tmb > args.hypermutator_tmb).to_numpy()
    if int(tmb.isna().sum()):
        print(
            f"WARNING: {int(tmb.isna().sum())} tumours without TMB are kept in no_hypermutators",
            file=sys.stderr,
        )
    cohorts = per_sample["cohort"].astype(str).to_numpy()
    runs = [
        ("main", one_hit, one_hit_evaluable, np.ones(len(per_sample), bool), True),
        ("unstratified", one_hit, one_hit_evaluable, np.ones(len(per_sample), bool), False),
        ("no_hypermutators", one_hit, one_hit_evaluable, keep, True),
        ("functional", functional, functional_evaluable, np.ones(len(per_sample), bool), True),
    ]
    tables, infos, tested_main = [], [], []
    for analysis, altered, evaluable, rows, stratify in runs:
        altered_run = altered.loc[rows]
        tested = [g for g in eligible if int(altered_run[g].sum()) >= args.min_altered]
        if analysis == "main":
            tested_main = list(tested)
        print(
            f"{analysis}: {int(rows.sum())} tumours, {len(tested)} genes tested "
            f"(eligible and >= {args.min_altered} events), {len(tested) * (len(tested) - 1) // 2} pairs",
            file=sys.stderr,
        )
        description = INTERACTION_ANALYSES[analysis]
        if analysis == "no_hypermutators":
            description = description.replace(
                "above the TMB threshold", f"with TMB > {args.hypermutator_tmb:g} per Mb"
            ) + f" ({int((~rows).sum())} excluded)"
        table, info = interaction_tests(
            altered_run,
            evaluable.loc[rows],
            cohorts[rows],
            tested,
            stratify=stratify,
            background=None if background is None else background.loc[rows],
            engine=args.engine,
            fdr_method=args.fdr_method,
            analysis=analysis,
            verbose=args.verbose,
            description=description,
        )
        tables.append(table)
        infos.append(info)
    pairs = pd.concat(tables, ignore_index=True, sort=False)
    pairs.insert(1, "min_percent_rule", args.min_percent)
    if args.skip_validation or background is None:
        print(
            "validation tables not written ("
            + ("--skip-validation" if args.skip_validation else "they need the genome-wide background matrix") + ")",
            file=sys.stderr,
        )
        for name in ("permutation_test", "null_fit_by_burden", "null_calibration", "null_pairs"):
            stale = f"{args.out_prefix}.validation.{name}.tsv"
            if os.path.exists(stale):
                os.remove(stale)
    else:
        if int((one_hit_evaluable[tested_main].to_numpy() != 1).sum()):
            print(
                "WARNING validation: tumours in which a tested gene is not evaluable count as not altered "
                "in the permutation test and in the null data sets.",
                file=sys.stderr,
            )
        pairs = interaction_validation(args, pairs, per_sample, one_hit, background, cohorts, tested_main)
    pairs.to_csv(args.out_prefix + ".interaction_pairs.tsv", sep="\t", index=False, float_format="%.6g")
    families = interaction_family_table(pairs, infos)
    families.to_csv(args.out_prefix + ".interaction_families.tsv", sep="\t", index=False, float_format="%.6g")
    for _, row in families.iterrows():
        print(
            f"  {row['family']}: {row['n_tests_in_family']} tests; q < 0.1: {row['pairs_q_below_0.1']}; "
            f"q < 0.05: {row['pairs_q_below_0.05']}; nominal P < 0.05: {row['pairs_nominal_p_below_0.05']}",
            file=sys.stderr,
        )
    print(
        f"wrote {args.out_prefix}.interaction_pairs.tsv ({len(pairs)} rows) and "
        f"{args.out_prefix}.interaction_families.tsv",
        file=sys.stderr,
    )


# =============================================================================
# Main Figure 2: panels a-d
#
#   a  driver oncoprint: every scored driver, tumour suppressors and oncogenes
#      separated, ordered by pooled frequency within role; tumours grouped by
#      cohort and sorted by alteration pattern within cohort (memo sort);
#      tracks: cohort, sex, smoking, alcohol, betel quid (and WGS HPV status
#      when --hpv-table is given).
#   b  per-gene frequency, aligned with a: stacked bar of the alteration
#      classes (one class per tumour, so the bar length is the percentage of
#      altered tumours) and the percentage altered in TW chewers, TW
#      never-chewers, TCGA and Mutographs.
#   c  altered driver genes per tumour, one hit and functional, by group.
#   d  pairwise co-occurrence / mutual exclusivity: matrix of all tested pairs
#      and forest plot of the pairs below the FDR threshold.
# =============================================================================

MAIN_GROUPS = ["TW chewers", "TW never-chewers", "TCGA", "Mutographs"]
MAIN_GROUP_COHORT = {"TW chewers": "TW", "TW never-chewers": "TW", "TCGA": "TCGA", "Mutographs": "Mutographs"}
# Alteration classes of the main figure: one class per tumour and gene. A
# tumour with two or more classes in a gene is shown as "Two or more classes"
# (an explicit class, so that bars and percentages count each tumour once).
# Colours are kept away from the cohort colours (blue, green, brown).
MAIN_ALTERATION_ORDER = [
    "Truncating", "Missense", "In-frame / other", "Homozygous deletion", PARTIAL_HOMDEL,
    "Coding SV", "Hotspot mutation", "Amplification", "Multiple",
]
MAIN_ALTERATION_COLORS = {
    "Truncating": "#D32F2F",
    "Missense": "#7E57C2",
    "In-frame / other": "#D1B3E8",
    "Homozygous deletion": "#1B1B1B",
    PARTIAL_HOMDEL: "#8C8C8C",
    "Coding SV": "#E6007E",
    "Hotspot mutation": "#F2C500",
    "Amplification": "#2FC4D6",
    "Multiple": "#F7A1B5",
}
MAIN_ALTERATION_LABELS = {
    "Truncating": "Truncating mutation",
    "Missense": "Missense mutation",
    "In-frame / other": "In-frame / other mutation",
    "Homozygous deletion": "Homozygous deletion (whole gene)",
    PARTIAL_HOMDEL: "Homozygous deletion (partial)",
    "Coding SV": "Coding-disrupting SV",
    "Hotspot mutation": "Hotspot mutation",
    "Amplification": "Amplification",
    "Multiple": "Two or more classes",
}
MAIN_CELL_BACKGROUND = "#F0F0F0"
# Binary tracks: black = yes, white with outline = no, mid-grey = not recorded.
MAIN_BINARY_COLORS = {"Yes": "#111111", "No": "#FFFFFF", "Not recorded": "#A8A8A8"}
MAIN_SEX_COLORS = {"Male": "#9ECAE1", "Female": "#FDAE6B", "Not recorded": "#A8A8A8"}
# TERT promoter status track of panel a (colours of the TERT hotspot panel).
MAIN_TERT_COLORS = {
    "C228T": "#B2182B", "C250T": "#F4A259", "Wild type": "#DDDDDD", "Not evaluable": "#FFFFFF",
}


def load_tert_track(path, data):
    """TERT promoter status of every tumour of `data`, from TERT_calls_per_tumour.tsv of
    Figure3_revision/TERT_promoter (mutant = C228T or C250T called; uncertain and not
    evaluable tumours are shown as 'Not evaluable')."""
    calls = pd.read_csv(path, sep="\t", dtype=str)
    calls["key"] = calls["tumour"].map(lambda s: re.sub(r"_A$", "", str(s).strip()))
    if calls["key"].duplicated().any():
        raise ValueError(f"{path}: a tumour occurs twice")
    calls = calls.set_index("key")
    keys = data["sample_original"].map(lambda s: re.sub(r"_A$", "", str(s).strip()))
    missing = sorted(set(keys) - set(calls.index))
    if missing:
        raise ValueError(f"{path}: no TERT call for {len(missing)} tumours, e.g. {missing[:5]}")

    def label(key):
        row = calls.loc[key]
        if row["C228T_status"] == "mutant":
            return "C228T"
        if row["C250T_status"] == "mutant":
            return "C250T"
        return "Wild type" if row["C228T_or_C250T_status"] == "wild_type" else "Not evaluable"

    return pd.Series([label(k) for k in keys], index=data.index)


MAIN_HPV_COLORS = {
    "Positive": "#111111", "Negative": "#FFFFFF", "Indeterminate": "#E6007E",
    "Not available": "#A8A8A8",
}
# Two looks of the main figure (--main-style):
#   "previous"  alteration classes as in
#               MECHANISM_COLORS; smoking / alcohol / betel quid orange = ever,
#               green = never, grey = NA; one cell per tumour in the tracks.
#   "pi"        black / outlined white /
#               mid-grey binary tracks and an alteration palette kept away
#               from the cohort colours.
MAIN_STYLES = {
    "previous": {
        "alteration": dict(MECHANISM_COLORS),
        "binary": {"Yes": "#D55E00", "No": "#009E73", "Not recorded": "#BDBDBD"},
        "binary_labels": {"Yes": "Ever", "No": "Never", "Not recorded": "NA"},
        "binary_order": ["No", "Yes", "Not recorded"],
        "binary_text": "orange, ever; green, never; grey, not recorded",
        "sex": {"Male": "#3B67A7", "Female": "#A55BB5", "Not recorded": "#BDBDBD"},
        "cells": True,
    },
    "pi": {
        "alteration": dict(MAIN_ALTERATION_COLORS),
        "binary": dict(MAIN_BINARY_COLORS),
        "binary_labels": {"Yes": "Yes", "No": "No", "Not recorded": "Not recorded"},
        "binary_order": ["Yes", "No", "Not recorded"],
        "binary_text": "black, yes; white, no; grey, not recorded",
        "sex": dict(MAIN_SEX_COLORS),
        "cells": False,
    },
}
MAIN_COHORT_GAP = 3            # empty patient columns between two cohorts
MAIN_ROLE_GAP = 0.55           # empty rows between tumour suppressors and oncogenes
INTERACTION_STARS = "* q < 0.1, ** q < 0.05, *** q < 0.01"


def main_group_label(cohort: str, betel: object) -> Optional[str]:
    """Group of panels b and c. TW patients without a recorded chewing status
    belong to no group (they stay in panel a)."""
    if cohort != "TW":
        return str(cohort)
    return {"Ever": "TW chewers", "Never": "TW never-chewers"}.get(str(betel))


def add_evaluability_columns(
    df: pd.DataFrame, roles: Mapping[str, str], audit: Mapping[str, object]
) -> pd.DataFrame:
    """Per gene: __{gene}_functional (tumour suppressor: two-hit inactivation or
    a hit on the single X copy of a male patient; oncogene: activation) and
    whether the one-hit and the functional status can be called.

    A gene is not evaluable in a tumour when an input layer is missing
    ({gene}_missing_sources, or no ASCAT segment over the coding sequence) and
    the status is not already positive from the layers that are present; an
    X-linked tumour suppressor is not functionally evaluable when the sex is
    not recorded. Not evaluable is never counted as not altered.
    """
    cn_missing = set(audit.get("cn_missing", []))
    columns = {}
    for gene, role in roles.items():
        source = f"{gene}_missing_sources"
        if source in df:
            incomplete = ~df[source].astype(str).str.strip().isin(["", ".", "nan"])
        else:
            incomplete = pd.Series(False, index=df.index)
        incomplete = incomplete | pd.Series(
            [
                f"{cohort} {sample} / {gene}" in cn_missing
                for cohort, sample in zip(df["cohort"], df["sample_original"])
            ],
            index=df.index,
        )
        altered = df[f"__{gene}_strict"].astype(bool)
        if role == "TSG":
            functional = df[f"__{gene}_biallelic"].astype(float).eq(1)
            functional_incomplete = incomplete.copy()
            if gene in X_LINKED_GENES:
                functional_incomplete |= ~df["Sex"].isin(["Male", "Female"])
        else:
            functional = altered
            functional_incomplete = incomplete
        columns[f"__{gene}_functional"] = functional.astype(int)
        columns[f"__{gene}_evaluable_one_hit"] = (altered | ~incomplete).astype(int)
        columns[f"__{gene}_evaluable_functional"] = (functional | ~functional_incomplete).astype(int)
    return pd.concat([df, pd.DataFrame(columns, index=df.index)], axis=1).copy()


def main_patient_order(df: pd.DataFrame, genes: Sequence[str]) -> pd.DataFrame:
    """Memo sort within cohort: altered tumours first for the first gene of the
    display order, then the second gene, and so on (no clinical variable);
    remaining ties by TMB, then by tumour ID."""
    keys = pd.DataFrame(
        {f"memo_{i:03d}": df[f"__{gene}_strict"].astype(int) for i, gene in enumerate(genes)},
        index=df.index,
    )
    work = pd.concat(
        [
            df["cohort"].map({c: i for i, c in enumerate(COHORT_ORDER)}).rename("cohort_position"),
            keys,
            df["TMB"].astype(float).rename("tmb_key"),
            df["sample_key"].astype(str).rename("id_key"),
        ],
        axis=1,
    )
    order = work.sort_values(
        ["cohort_position"] + list(keys.columns) + ["tmb_key", "id_key"],
        ascending=[True] + [False] * keys.shape[1] + [False, True],
        kind="mergesort",
    ).index
    return df.loc[order].reset_index(drop=True)


def load_hpv_table(path: Path, df: pd.DataFrame) -> pd.Series:
    """WGS HPV status per tumour from a TSV with the columns `sample` and
    `HPV` (positive / negative / indeterminate). Tumours not in the table are
    "Not available"."""
    table = pd.read_csv(path, sep="\t", dtype=str)
    table.columns = [c.strip() for c in table.columns]
    if "sample" not in table or "HPV" not in table:
        raise ValueError(f"{path}: needs the columns 'sample' and 'HPV'")
    labels = {"positive": "Positive", "negative": "Negative", "indeterminate": "Indeterminate"}
    status = {
        str(sample).strip(): labels.get(str(value).strip().lower(), "Not available")
        for sample, value in zip(table["sample"], table["HPV"])
    }
    unknown = sorted(set(status) - set(df["sample_original"].astype(str)))
    if unknown:
        raise ValueError(
            f"{path}: {len(unknown)} sample IDs are not tumours of the figure, e.g. {unknown[:5]}"
        )
    return df["sample_original"].astype(str).map(status).fillna("Not available")


def _inch_axes(fig, left: float, top: float, width: float, height: float):
    """Axes placed in inches; `top` is measured from the top edge of the figure."""
    fig_w, fig_h = fig.get_size_inches()
    return fig.add_axes([left / fig_w, 1 - (top + height) / fig_h, width / fig_w, height / fig_h])


def _blank_axis(ax) -> None:
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)


def _runs(values: Sequence[object]) -> List[Tuple[int, int, object]]:
    """(start, length, value) of every run of equal consecutive values."""
    runs: List[Tuple[int, int, object]] = []
    start = 0
    values = list(values)
    for i in range(1, len(values) + 1):
        if i == len(values) or values[i] != values[start]:
            runs.append((start, i - start, values[start]))
            start = i
    return runs


def format_p_value(value: float) -> str:
    """Two significant figures; small values as m x 10^e (mathtext superscript)."""
    if not np.isfinite(value):
        return "NA"
    if value == 0 or value >= 1e-3:
        return f"{value:.2g}"
    mantissa, exponent = f"{value:.1e}".split("e")
    return f"{mantissa} × 10$^{{{int(exponent)}}}$"


def format_p_plain(value: float) -> str:
    return "NA" if not np.isfinite(value) else f"{value:.2g}"


def interaction_stars(q: float) -> str:
    return "***" if q < 0.01 else "**" if q < 0.05 else "*" if q < 0.1 else ""


def main_frequency_table(
    df: pd.DataFrame, roles: Mapping[str, str], genes: Sequence[str]
) -> pd.DataFrame:
    """Gene x group: evaluable tumours, altered tumours (each tumour once),
    percentage, the display class of each altered tumour (mutually exclusive)
    and the event-level class counts (a tumour with two classes counts in
    both)."""
    groups = [("All", pd.Series(True, index=df.index))]
    groups += [(c, df["cohort"].eq(c)) for c in COHORT_ORDER]
    groups += [(g, df["main_group"].eq(g)) for g in MAIN_GROUPS[:2]]
    rows = []
    for gene in genes:
        for name, mask in groups:
            sub = df.loc[mask]
            evaluable = sub[f"__{gene}_evaluable_one_hit"].eq(1)
            altered = sub[f"__{gene}_strict"].astype(bool) & evaluable
            n_evaluable = int(evaluable.sum())
            row = {
                "gene": gene,
                "role": roles[gene],
                "group": name,
                "n_group": int(len(sub)),
                "n_evaluable": n_evaluable,
                "n_not_evaluable": int(len(sub) - n_evaluable),
                "n_altered": int(altered.sum()),
                "percent_altered": 100.0 * altered.sum() / n_evaluable if n_evaluable else np.nan,
                "n_functional": int(
                    (sub[f"__{gene}_functional"].eq(1) & sub[f"__{gene}_evaluable_functional"].eq(1)).sum()
                ),
                "n_evaluable_functional": int(sub[f"__{gene}_evaluable_functional"].eq(1).sum()),
            }
            summary = sub.loc[altered, f"__{gene}_summary"]
            hit_types = sub.loc[altered, f"__{gene}_hit_types"].astype(str)
            for category in MAIN_ALTERATION_ORDER:
                row[f"display_{category}"] = int(summary.eq(category).sum())
            for category in MAIN_ALTERATION_ORDER[:-1]:
                # Counted in Python: Series.map(...).sum() of an empty text
                # column is '' (not 0) in pandas 3.
                row[f"event_{category}"] = sum(category in str(value).split("+") for value in hit_types)
            shown = sum(row[f"display_{category}"] for category in MAIN_ALTERATION_ORDER)
            if shown != row["n_altered"]:
                raise AssertionError(f"{gene} / {name}: display classes {shown} != altered {row['n_altered']}")
            rows.append(row)
    return pd.DataFrame(rows)


BURDEN_MEASURES = (
    ("one_hit_burden", "genes_not_evaluable_one_hit"),
    ("functional_burden", "genes_not_evaluable_functional"),
)


def main_burden_tables(
    df: pd.DataFrame, roles: Mapping[str, str], genes: Sequence[str]
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Panel c: per tumour, the number of altered driver genes (one hit) and
    of functionally altered driver genes; each gene counts once. In the
    per-tumour table a gene that is not evaluable adds nothing to the count
    (the count is then a lower bound; genes_not_evaluable_* gives their
    number). Summary by group (n, median, quartiles) and the plot use only
    the tumours in which every gene is evaluable for that measure."""
    tsg = [g for g in genes if roles[g] == "TSG"]
    one_hit = pd.DataFrame({g: df[f"__{g}_strict"].astype(int) for g in genes})
    functional = pd.DataFrame({g: df[f"__{g}_functional"].astype(int) for g in genes})
    ev_one = pd.DataFrame({g: df[f"__{g}_evaluable_one_hit"].astype(int) for g in genes})
    ev_fun = pd.DataFrame({g: df[f"__{g}_evaluable_functional"].astype(int) for g in genes})
    per_tumour = pd.DataFrame(
        {
            "sample": df["sample_original"],
            "cohort": df["cohort"],
            "group": df["main_group"].fillna("TW, chewing status not recorded"),
            "driver_genes_scored": len(genes),
            "one_hit_burden": (one_hit * ev_one).sum(axis=1),
            "functional_burden": (functional * ev_fun).sum(axis=1),
            "functional_tumour_suppressors": (functional[tsg] * ev_fun[tsg]).sum(axis=1),
            "functional_oncogenes": (functional.drop(columns=tsg) * ev_fun.drop(columns=tsg)).sum(axis=1),
            "genes_not_evaluable_one_hit": (1 - ev_one).sum(axis=1),
            "genes_not_evaluable_functional": (1 - ev_fun).sum(axis=1),
            "functional_single_X_copy_male": sum(
                df[f"__{g}_inactivation_class"].eq("hemizygous_X_male").astype(int)
                for g in tsg
                if g in X_LINKED_GENES
            )
            if any(g in X_LINKED_GENES for g in tsg)
            else 0,
            "functional_calls_confidence_uncertain": sum(
                df[f"__{g}_confidence"].astype(str).str.startswith("UNCERTAIN").astype(int) for g in tsg
            ),
        }
    )
    rows = []
    for group in ["All"] + MAIN_GROUPS:
        sub = per_tumour if group == "All" else per_tumour.loc[per_tumour["group"].eq(group)]
        if not len(sub):
            continue
        for measure, missing in BURDEN_MEASURES:
            # A burden is a count over all genes: a tumour with a gene that is
            # not evaluable has no complete count and is left out.
            values = sub.loc[sub[missing].eq(0), measure].to_numpy(dtype=float)
            row = {
                "group": group,
                "measure": measure,
                "n_group": int(len(sub)),
                "n": int(len(values)),
                "tumours_excluded_gene_not_evaluable": int(len(sub) - len(values)),
            }
            if len(values):
                row.update(
                    {
                        "median": float(np.median(values)),
                        "q1": float(np.percentile(values, 25)),
                        "q3": float(np.percentile(values, 75)),
                        "min": float(values.min()),
                        "max": float(values.max()),
                        "mean": float(values.mean()),
                    }
                )
            else:
                row.update({k: np.nan for k in ("median", "q1", "q3", "min", "max", "mean")})
            rows.append(row)
    return per_tumour, pd.DataFrame(rows)


def main_interaction_results(
    df: pd.DataFrame,
    genes: Sequence[str],
    pairs_path: Optional[Path],
    background_path: Optional[Path],
) -> Tuple[pd.DataFrame, Dict[str, object], pd.DataFrame]:
    """Pairs table of panel d (main analysis), a description of the run, and
    the supplied table with every analysis (empty when none was supplied).

    With pairs_path (table written by `oncoplot_one_hit.py interactions`): the
    counts of the supplied main analysis are checked against the calls of
    this run and the run stops if they differ. Without it: the null model is
    fitted here (preview).
    """
    samples = df["sample_original"].astype(str).to_numpy()
    altered = pd.DataFrame({g: df[f"__{g}_strict"].astype(int).to_numpy() for g in genes}, index=samples)
    evaluable = pd.DataFrame(
        {g: df[f"__{g}_evaluable_one_hit"].astype(int).to_numpy() for g in genes}, index=samples
    )
    cohorts = df["cohort"].astype(str).to_numpy()
    tested = [
        g for g in genes if g in PANEL_B_GENES and int(altered[g].sum()) >= INTERACTION_MIN_ALTERED
    ]
    if pairs_path is None:
        background = None
        if background_path is not None:
            background = load_background_matrix(background_path, samples)
        pairs, info = interaction_tests(
            altered, evaluable, cohorts, tested, stratify=True, background=background,
            engine="builtin", analysis="main",
        )
        info["source"] = "computed in this run (preview; not the DISCOVER package)"
        return pairs, info, pd.DataFrame()

    supplied = pd.read_csv(pairs_path, sep="\t")
    main = supplied.loc[supplied["analysis"].eq("main")].reset_index(drop=True)
    if not len(main):
        raise ValueError(f"{pairs_path}: no rows with analysis = main")
    fresh = interaction_pair_counts(altered, evaluable, cohorts, tested)
    key = ["gene_a", "gene_b"]
    if main.duplicated(key).any():
        raise ValueError(
            f"{pairs_path}: {int(main.duplicated(key).sum())} gene pairs occur more than once in the "
            "main analysis. Run the `interactions` command again."
        )
    if set(map(tuple, main[key].to_numpy())) != set(map(tuple, fresh[key].to_numpy())):
        raise ValueError(
            f"{pairs_path}: the gene pairs differ from those of this run ({len(main)} supplied, "
            f"{len(fresh)} expected for the genes {', '.join(tested)}). Run the `interactions` "
            "command again on the per_sample.tsv table of this run."
        )
    main = main.set_index(key).loc[list(map(tuple, fresh[key].to_numpy()))].reset_index()
    count_columns = [
        c for c in fresh.columns
        if c in {"n_evaluable", "n_a", "n_b", "both", "only_a", "only_b", "neither"}
        or c.endswith(("_n_evaluable", "_both", "_only_a", "_only_b", "_neither"))
    ]
    missing = [c for c in count_columns if c not in main] + [
        c for c in ("p_ME", "q_ME", "p_CO", "q_CO", "q_ME_plain_BH", "q_CO_plain_BH",
                    "q_ME_both_directions_BH", "q_CO_both_directions_BH", "expected_both",
                    "pi0_ME", "pi0_CO", "test", "correction", "strata", "background")
        if c not in main
    ]
    if missing:
        raise ValueError(f"{pairs_path}: columns missing: {missing[:5]}")
    different = (main[count_columns].astype(int).to_numpy() != fresh[count_columns].astype(int).to_numpy()).any(axis=1)
    if different.any():
        examples = ", ".join(
            f"{a}-{b}" for a, b in main.loc[different, key].to_numpy()[:5]
        )
        raise ValueError(
            f"{pairs_path}: the counts of {int(different.sum())} pairs differ from the driver "
            f"calls of this run (e.g. {examples}). The table was computed on other calls: run "
            "the `interactions` command again on the per_sample.tsv table of this run."
        )
    # Counts and odds ratios of this run (identical counts), tests as supplied.
    test_columns = [c for c in main.columns if c not in fresh.columns]
    pairs = pd.concat([fresh, main[test_columns]], axis=1)
    info = {
        "analysis": "main",
        "description": str(main["analysis_description"].iat[0])
        if "analysis_description" in main
        else INTERACTION_ANALYSES["main"],
        "engine": "discover" if "package" in str(main["test"].iat[0]) else "builtin",
        "test": str(main["test"].iat[0]),
        "correction": str(main["correction"].iat[0]),
        "strata": str(main["strata"].iat[0]),
        "background": str(main["background"].iat[0]),
        "n_tumours": int(len(df)),
        "n_genes": len(tested),
        "genes": ", ".join(tested),
        "n_pairs": int(len(pairs)),
        "pi0_ME": float(main["pi0_ME"].iat[0]),
        "pi0_CO": float(main["pi0_CO"].iat[0]),
        "source": str(pairs_path),
    }
    return pairs, info, supplied


def select_forest_pairs(
    pairs: pd.DataFrame, fdr: float, max_pairs: int, extra_pairs: Sequence[Tuple[str, str]]
) -> Tuple[List[Tuple[str, pd.Series]], int]:
    """Pairs of the forest plot: (block label, row). Blocks: mutually exclusive
    and co-occurring pairs with q below fdr (smallest q first; at most
    max_pairs in total), then the extra pairs, labelled as not significant
    when they are not. Returns the list and the number of pairs below fdr."""
    work = pairs.copy()
    work["q_best"] = work[["q_ME", "q_CO"]].min(axis=1)
    work["p_best"] = work[["p_ME", "p_CO"]].min(axis=1)
    significant = work.loc[work["q_best"] < fdr].sort_values(["q_best", "p_best"])
    n_significant = int(len(significant))
    shown = significant.head(max_pairs)
    chosen: List[Tuple[str, pd.Series]] = []
    for label, column in (("Mutually exclusive", "q_ME"), ("Co-occurring", "q_CO")):
        block = shown.loc[shown[column] < fdr]
        chosen += [(f"{label}, q < {fdr:g}", row) for _, row in block.iterrows()]
    drawn = {frozenset((row["gene_a"], row["gene_b"])) for _, row in chosen}
    for gene_a, gene_b in extra_pairs:
        if frozenset((gene_a, gene_b)) in drawn:
            continue
        match = work.loc[
            (work["gene_a"].eq(gene_a) & work["gene_b"].eq(gene_b))
            | (work["gene_a"].eq(gene_b) & work["gene_b"].eq(gene_a))
        ]
        if not len(match):
            print(f"WARNING: --interaction-extra-pairs {gene_a}:{gene_b} is not a tested pair; not drawn")
            continue
        row = match.iloc[0]
        label = (
            f"Other pairs, q < {fdr:g}" if row["q_best"] < fdr else f"Not significant (q ≥ {fdr:g})"
        )
        chosen.append((label, row))
        drawn.add(frozenset((gene_a, gene_b)))
    return chosen, n_significant


FOREST_GAP = 0.8               # empty rows between two pairs
FOREST_HEADER = 1.55           # rows taken by a block title
FOREST_BLOCK_GAP = 0.35        # extra rows before the second and later blocks
FOREST_TOP_ROWS = 1.9          # rows above the first block (column header)


def forest_row_span(chosen: Sequence[Tuple[str, pd.Series]], rows_per_pair: int) -> float:
    """Height of the forest plot in rows (same bookkeeping as the drawing)."""
    y = 0.0
    current = None
    for block, _ in chosen:
        if block != current:
            y += FOREST_HEADER + (FOREST_BLOCK_GAP if current is not None else 0.0)
            current = block
        y += rows_per_pair + FOREST_GAP
    return y - FOREST_GAP - 0.3 + FOREST_TOP_ROWS


def pair_direction(row: Mapping[str, object]) -> str:
    """Direction with the smaller P value: 'ME' or 'CO'."""
    return "ME" if float(row["p_ME"]) < float(row["p_CO"]) else "CO"


def draw_main_panel_c(
    ax, per_tumour: pd.DataFrame, burden_summary: pd.DataFrame, group_colors: Mapping[str, str]
) -> None:
    """Altered driver genes per tumour. Per group two boxes filled in the group
    colour (dark = one hit, light = functional): median, quartiles, whiskers
    to 1.5 x IQR; one dot per tumour, dots of equal value side by side. n and
    median [IQR] are written in a small table under the axis."""
    import matplotlib.colors as mcolors
    from matplotlib.patches import Patch

    def tint(color: str, strength: float):
        return tuple(strength * np.array(mcolors.to_rgb(color)) + (1 - strength) * np.ones(3))

    def shade(color: str):
        return tuple(0.72 * np.array(mcolors.to_rgb(color)))       # darker, for the dots

    looks = ((-0.2, 0.62), (0.2, 0.22))        # x offset, strength of the box fill
    summary = burden_summary.set_index(["group", "measure"])
    y_max = int(max(per_tumour["one_hit_burden"].max(), per_tumour["functional_burden"].max()))
    half_width = 0.15
    for position, group in enumerate(MAIN_GROUPS):
        sub = per_tumour.loc[per_tumour["group"].eq(group)]
        color = group_colors[group]
        for (measure, missing), (offset, strength) in zip(BURDEN_MEASURES, looks):
            values = sub.loc[sub[missing].eq(0), measure].to_numpy(dtype=float)
            if not len(values):
                continue
            center = position + offset
            q1, median, q3 = np.percentile(values, [25, 50, 75])
            iqr = q3 - q1
            low = values[values >= q1 - 1.5 * iqr].min()
            high = values[values <= q3 + 1.5 * iqr].max()
            box_half = half_width + 0.025
            ax.add_patch(
                Rectangle((center - box_half, q1), 2 * box_half, q3 - q1, facecolor=tint(color, strength),
                          edgecolor=color, linewidth=0.6, zorder=1)
            )
            for a, b in ((low, q1), (q3, high)):
                ax.plot([center, center], [a, b], color=color, lw=0.6, zorder=1, solid_capstyle="butt")
            for cap in (low, high):
                ax.plot([center - 0.07, center + 0.07], [cap, cap], color=color, lw=0.6, zorder=1)
            counts = pd.Series(values).value_counts()
            widest = counts.max()
            for value, count in counts.items():
                spread = half_width * count / widest
                xs = center + (np.linspace(-spread, spread, count) if count > 1 else np.array([0.0]))
                ax.scatter(xs, np.full(count, value), s=2.6, facecolors=[shade(color)], edgecolors="none",
                           zorder=2)
            ax.plot([center - box_half, center + box_half], [median, median], color="#111111", lw=1.1,
                    zorder=3, solid_capstyle="butt")
    ax.set_xlim(-0.55, len(MAIN_GROUPS) - 0.45)
    ax.set_ylim(-0.6, y_max + 0.7)
    ax.set_yticks(np.arange(0, y_max + 1, 2))
    ax.set_xticks(range(len(MAIN_GROUPS)))
    names = {"TW chewers": "TW\nchewers", "TW never-chewers": "TW never-\nchewers"}
    ax.set_xticklabels([names.get(g, g + "\n") for g in MAIN_GROUPS], fontsize=5, linespacing=1.0)
    ax.set_ylabel("Altered driver genes per tumour", fontsize=5.5, labelpad=2)
    ax.tick_params(axis="y", labelsize=5, length=2, pad=1.5)
    ax.tick_params(axis="x", length=2, pad=1.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_bounds(0, y_max)
    # table under the axis: n and median [IQR] of the two measures
    rows = [("n", None, 20.5), ("One hit", "one_hit_burden", 27.0), ("Functional", "functional_burden", 33.5)]
    for label, measure, drop in rows:
        ax.annotate(label, xy=(0, 0), xycoords="axes fraction", xytext=(-2, -drop), textcoords="offset points",
                    ha="right", va="center", fontsize=4.4, color="#555555", annotation_clip=False)
        for position, group in enumerate(MAIN_GROUPS):
            key = (group, measure or "one_hit_burden")
            if key not in summary.index:
                text = "0" if measure is None else "NA"
            else:
                record = summary.loc[key]
                if measure is None:
                    text = f"{int(record['n_group'])}"
                elif np.isfinite(record["median"]):
                    text = f"{record['median']:g} [{record['q1']:g}–{record['q3']:g}]"
                else:
                    text = "NA"
            ax.annotate(text, xy=(position, 0), xycoords=("data", "axes fraction"), xytext=(0, -drop),
                        textcoords="offset points", ha="center", va="center", fontsize=4.4,
                        annotation_clip=False)
    handles = [
        Patch(facecolor=tint("#555555", 0.62), edgecolor="#555555", linewidth=0.5, label="One hit"),
        Patch(facecolor=tint("#555555", 0.22), edgecolor="#555555", linewidth=0.5, label="Functional"),
    ]
    ax.legend(
        handles=handles, loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2, fontsize=4.8, frameon=False,
        handlelength=0.9, handleheight=0.8, handletextpad=0.4, columnspacing=1.0, borderaxespad=0.0,
    )


def draw_interaction_matrix(ax, pairs: pd.DataFrame, altered_counts: Mapping[str, int], order: Sequence[str]):
    """All tested pairs. Upper triangle: signed -log10 P of the test (red =
    co-occurrence, blue = mutual exclusivity) with q stars; lower triangle:
    tumours altered in both genes; diagonal: tumours altered."""
    import matplotlib.colors as mcolors

    lookup = {}
    for _, row in pairs.iterrows():
        lookup[(row["gene_a"], row["gene_b"])] = lookup[(row["gene_b"], row["gene_a"])] = row
    count_map = plt.get_cmap("Greys")
    count_norm = mcolors.PowerNorm(gamma=0.5, vmin=0, vmax=max(float(pairs["both"].max()), 1.0) / 0.62)
    p_map = plt.get_cmap("RdBu_r")
    p_norm = mcolors.TwoSlopeNorm(vmin=-4, vcenter=0, vmax=4)
    n = len(order)
    for i, gene_i in enumerate(order):
        for j, gene_j in enumerate(order):
            if i == j:
                ax.add_patch(Rectangle((j, i), 1, 1, facecolor="#303030", edgecolor="white", linewidth=0.3))
                ax.text(j + 0.5, i + 0.52, str(int(altered_counts[gene_i])), ha="center", va="center",
                        fontsize=3.6, color="white")
                continue
            row = lookup.get((gene_i, gene_j))
            if row is None:
                ax.add_patch(Rectangle((j, i), 1, 1, facecolor="#EEEEEE", edgecolor="white", linewidth=0.3))
                continue
            if i > j:
                both = int(row["both"])
                color = count_map(count_norm(both))
                ax.add_patch(Rectangle((j, i), 1, 1, facecolor=color, edgecolor="white", linewidth=0.3))
                luminance = 0.299 * color[0] + 0.587 * color[1] + 0.114 * color[2]
                ax.text(j + 0.5, i + 0.52, str(both), ha="center", va="center", fontsize=3.6,
                        color="white" if luminance < 0.5 else "black")
            else:
                if pair_direction(row) == "CO":
                    value, q = -math.log10(max(float(row["p_CO"]), 1e-300)), float(row["q_CO"])
                else:
                    value, q = math.log10(max(float(row["p_ME"]), 1e-300)), float(row["q_ME"])
                ax.add_patch(
                    Rectangle((j, i), 1, 1, facecolor=p_map(p_norm(float(np.clip(value, -4, 4)))),
                              edgecolor="white", linewidth=0.3)
                )
                stars = interaction_stars(q)
                if stars:
                    ax.text(j + 0.5, i + 0.68, stars, ha="center", va="center", fontsize=5,
                            color="white" if abs(value) > 2.5 else "black", fontweight="bold")
    ax.set_xlim(0, n)
    ax.set_ylim(n, 0)
    ax.set_xticks(np.arange(n) + 0.5)
    ax.set_yticks(np.arange(n) + 0.5)
    ax.set_xticklabels(order, rotation=90, fontsize=5, fontstyle="italic")
    ax.set_yticklabels(order, fontsize=5, fontstyle="italic")
    ax.tick_params(length=0, pad=1.5)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_aspect("equal")
    return (count_map, count_norm), (p_map, p_norm)


def draw_interaction_forest(
    ax,
    chosen: Sequence[Tuple[str, pd.Series]],
    cohort_names: Sequence[str],
    label_width: float,
    count_width: float,
) -> None:
    """Forest plot of the chosen pairs: cohort-specific and pooled log2 odds
    ratios with 95% CIs. The CIs describe the odds ratios; P and q in the
    label column are those of the pair test. label_width / count_width: the
    columns left and right of the axes, in inches."""
    from matplotlib.lines import Line2D
    from matplotlib.transforms import blended_transform_factory

    fig_w, fig_h = ax.figure.get_size_inches()
    box = ax.get_position()
    plot_w, plot_h = box.width * fig_w, box.height * fig_h
    transform = blended_transform_factory(ax.transAxes, ax.transData)
    x_min, x_max = -6.5, 6.5
    label_right = -0.05 / plot_w                      # axes fraction, 0.05 in left of the axes
    label_left = -label_width / plot_w
    count_left = 1.0 + 0.05 / plot_w
    gap, header = FOREST_GAP, FOREST_HEADER
    y = 0.0
    current_block = None
    any_open = any_not_estimable = False
    for block, row in chosen:
        if block != current_block:
            if current_block is not None:
                y += FOREST_BLOCK_GAP
            ax.text(label_left, y + 0.35, block, transform=transform, fontsize=4.8, fontweight="bold",
                    ha="left", va="center", clip_on=False)
            y += header
            current_block = block
        else:
            ax.plot([label_left, 1 + count_width / plot_w], [y - gap / 2 - 0.5] * 2, transform=transform,
                    color="#D5D5D5", lw=0.35, clip_on=False, zorder=0)
        direction = pair_direction(row)
        p_value, q_value = float(row[f"p_{direction}"]), float(row[f"q_{direction}"])
        ax.text(label_right, y + 0.35, f"{row['gene_a']}–{row['gene_b']}", transform=transform,
                fontsize=5.4, fontstyle="italic", ha="right", va="center", clip_on=False)
        ax.text(label_right, y + 1.55, f"P = {format_p_value(p_value)}", transform=transform, fontsize=4.4,
                ha="right", va="center", color="#444444", clip_on=False)
        ax.text(label_right, y + 2.6, f"q = {format_p_value(q_value)}", transform=transform, fontsize=4.4,
                ha="right", va="center", color="#444444", clip_on=False)
        entries = []
        for cohort in cohort_names:
            entries.append(
                (
                    cohort, row[f"{cohort}_log2_OR"], row[f"{cohort}_log2_OR_lo"], row[f"{cohort}_log2_OR_hi"],
                    str(row[f"{cohort}_OR_status"]), int(row[f"{cohort}_both"]),
                    int(row[f"{cohort}_both"]) + int(row[f"{cohort}_only_a"]),
                    int(row[f"{cohort}_both"]) + int(row[f"{cohort}_only_b"]),
                    int(row[f"{cohort}_n_evaluable"]), COHORT_COLORS.get(cohort, "grey"), "o",
                )
            )
        pooled_status = str(row["pooled_OR_estimator"])
        entries.append(
            (
                "Pooled", row["pooled_log2_OR"], row["pooled_log2_OR_lo"], row["pooled_log2_OR_hi"],
                "estimable" if pooled_status.startswith("Mantel") else
                ("estimable, zero cell" if pooled_status.startswith("Haldane") else pooled_status),
                int(row["both"]), int(row["n_a"]), int(row["n_b"]), int(row["n_evaluable"]), "black", "s",
            )
        )
        for k, (_, value, low, high, status, both, n_a, n_b, n, color, marker) in enumerate(entries):
            yy = y + k
            if status.startswith("not estimable"):
                any_not_estimable = True
                ax.text(0, yy, "n.e.", fontsize=4.2, ha="center", va="center", color=color,
                        bbox=dict(facecolor="white", edgecolor="none", pad=0.4))
            else:
                ax.plot([max(low, x_min), min(high, x_max)], [yy, yy], color=color, lw=0.8,
                        solid_capstyle="butt")
                if low < x_min:
                    ax.plot(x_min, yy, marker="<", ms=2.3, color=color, mec="none")
                if high > x_max:
                    ax.plot(x_max, yy, marker=">", ms=2.3, color=color, mec="none")
                open_marker = status != "estimable"
                any_open = any_open or open_marker
                ax.plot(
                    float(np.clip(value, x_min, x_max)), yy, marker=marker,
                    ms=3.0 if marker == "s" else 2.5, mfc="white" if open_marker else color,
                    mec=color, mew=0.6, lw=0,
                )
            ax.text(count_left, yy, f"{both} | {n_a}, {n_b} | {n}", transform=transform, fontsize=4.2,
                    va="center", ha="left", color=color, clip_on=False)
        y += len(entries) + gap
    ax.axvline(0, color="grey", lw=0.5, ls="--", zorder=0)
    ax.set_yticks([])
    ax.set_ylim(y - gap - 0.3, -FOREST_TOP_ROWS)
    ax.set_xlim(x_min - 0.3, x_max + 0.3)
    ax.set_xticks([-6, -3, 0, 3, 6])
    ax.set_xlabel("log$_2$ odds ratio (95% CI)", fontsize=5.2, labelpad=8.5)
    ax.tick_params(axis="x", labelsize=4.8, length=2, pad=1.5)
    below = -0.16 / plot_h
    ax.text(0.0, below, "← exclusive", transform=ax.transAxes, fontsize=4.2, ha="left", va="top",
            color="#08306B")
    ax.text(1.0, below, "co-occurring →", transform=ax.transAxes, fontsize=4.2, ha="right", va="top",
            color="#99000D")
    ax.text(count_left, -1.0, "both | A, B | n", transform=transform, fontsize=4.2, ha="left",
            va="center", color="#555555", clip_on=False)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    handles = [
        Line2D([], [], marker="o", ms=2.6, lw=0.8, color=COHORT_COLORS.get(c, "grey"), label=c)
        for c in cohort_names
    ]
    handles.append(Line2D([], [], marker="s", ms=3.0, lw=0.8, color="black", label="Pooled"))
    if any_open:
        handles.append(
            Line2D([], [], marker="o", ms=2.6, lw=0, mfc="white", mec="#555555", mew=0.6,
                   label="zero cell")
        )
    if any_not_estimable:
        handles.append(Line2D([], [], lw=0, marker="", label="n.e., not estimable"))
    ax.legend(
        handles=handles, loc="lower left",
        bbox_to_anchor=(box.x0 - label_width / fig_w, box.y1 + 0.03 / fig_h),
        bbox_transform=ax.figure.transFigure, ncol=len(handles), fontsize=4.6, frameon=False,
        handlelength=1.2, columnspacing=0.8, handletextpad=0.35, borderaxespad=0.0, labelspacing=0.25,
    )


def null_model_overlap_text(table: pd.DataFrame) -> str:
    """Observed against expected overlap over all pairs of one analysis, and
    how the pooled odds ratios fall: numbers for judging the null model."""
    observed = int(table["both"].sum())
    expected = float(table["expected_both"].sum())
    below = int((table["both"] < table["expected_both"] - 1e-9).sum())
    text = (
        f"{len(table)} pairs; tumours altered in both genes, summed over pairs: observed {observed}, "
        f"expected {expected:.1f}; observed below expected in {below} pairs"
    )
    if {"pooled_log2_OR_lo", "pooled_log2_OR_hi"} <= set(table.columns):
        low = pd.to_numeric(table["pooled_log2_OR_lo"], errors="coerce")
        high = pd.to_numeric(table["pooled_log2_OR_hi"], errors="coerce")
        text += (
            f"; pooled odds ratio with 95% CI entirely above 1 in {int((low > 0).sum())} pairs, "
            f"entirely below 1 in {int((high < 0).sum())}"
        )
    return text


def named_pair_report(pairs: pd.DataFrame, fdr: float) -> List[str]:
    """The named pairs, from the pairs table of this run."""
    lines = []
    ranks = {family: pairs[f"p_{family}"].rank(method="min") for family in ("ME", "CO")}
    names = {"ME": "mutual exclusivity", "CO": "co-occurrence"}
    for gene_a, gene_b in PI_NAMED_PAIRS:
        match = pairs.loc[
            (pairs["gene_a"].eq(gene_a) & pairs["gene_b"].eq(gene_b))
            | (pairs["gene_a"].eq(gene_b) & pairs["gene_b"].eq(gene_a))
        ]
        if not len(match):
            lines.append(f"  {gene_a}-{gene_b}: not tested (a gene is below the frequency threshold)")
            continue
        row = match.iloc[0]
        family = pair_direction(row)
        other = "CO" if family == "ME" else "ME"
        lines.append(
            f"  {gene_a}-{gene_b}: altered in both {int(row['both'])} (expected {float(row['expected_both']):.1f}); "
            f"{names[family]} P = {format_p_plain(float(row[f'p_{family}']))}, rank {int(ranks[family][row.name])} of "
            f"{len(pairs)} in that family, q = {format_p_plain(float(row[f'q_{family}']))}"
            f" ({'q < ' if float(row[f'q_{family}']) < fdr else 'q >= '}{fdr:g}); "
            f"{names[other]} P = {format_p_plain(float(row[f'p_{other}']))}, q = {format_p_plain(float(row[f'q_{other}']))}"
            + (
                f"; stratified permutation test, {names[family]} P = "
                f"{format_p_plain(float(row[f'perm_p_{family}']))}, q = {format_p_plain(float(row[f'perm_q_{family}']))}"
                if f"perm_q_{family}" in row.index and np.isfinite(float(row[f"perm_q_{family}"])) else ""
            )
        )
    return lines


def read_validation_tables(pairs_path, pairs: pd.DataFrame) -> Dict[str, pd.DataFrame]:
    """Validation tables written by the `interactions` step next to its pairs
    table ({} when there are none). Stops when a table belongs to other calls."""
    suffix = ".interaction_pairs.tsv"
    if pairs_path is None or not str(pairs_path).endswith(suffix):
        return {}
    prefix = str(pairs_path)[: -len(suffix)] + ".validation."
    tables = {}
    for name in ("permutation_test", "null_fit_by_burden", "null_calibration", "null_pairs"):
        if os.path.exists(f"{prefix}{name}.tsv"):
            tables[name] = pd.read_csv(f"{prefix}{name}.tsv", sep="\t")
    key = ["gene_a", "gene_b"]
    wanted = list(map(tuple, pairs[key].to_numpy()))
    stale = ""
    if "permutation_test" in tables:
        table = tables["permutation_test"]
        if set(map(tuple, table[key].to_numpy())) != set(wanted):
            stale = "permutation_test"
        else:
            table = table.set_index(key).loc[wanted].reset_index()
            tables["permutation_test"] = table
            if (table["both"].to_numpy() != pairs["both"].to_numpy()).any() or not np.allclose(
                table["discover_q_ME"].to_numpy(float), pairs["q_ME"].to_numpy(float), rtol=1e-4, atol=1e-12
            ):
                stale = "permutation_test"
    if not stale and "null_calibration" in tables:
        if (tables["null_calibration"]["overlaps_summed_over_pairs_real_data"] != int(pairs["both"].sum())).any():
            stale = "null_calibration"
    if stale:
        raise ValueError(
            f"{prefix}{stale}.tsv was computed on other driver calls or tests than {pairs_path}. "
            "Run the `interactions` command again; it writes the pairs table and the validation tables together."
        )
    return tables


def validation_methods_lines(pairs: pd.DataFrame, tables: Dict[str, pd.DataFrame], fdr: float) -> List[str]:
    """Section of the methods note on the validation of the pair test."""
    words = {"ME": "exclusive", "CO": "co-occurring"}
    lines = [
        "",
        "Validation of the pair test (main analysis; tables <out-prefix>.validation.*.tsv, written by the "
        "`interactions` step)",
    ]
    if not tables:
        return lines + [
            "  Not available in this run: no validation tables next to the pairs table (they need the "
            "genome-wide background matrix)."
        ]
    lines.append(
        "- Panel d shows the DISCOVER test. Its P values depend on a fitted null model, so the test was "
        "checked in three ways on these data. The checks do not change the figure."
    )
    fit = tables.get("null_fit_by_burden")
    if fit is not None:
        lines.append(
            "- Check 1, fit of the null model across tumour burden (null_fit_by_burden.tsv). Burden = number of "
            "genes altered in the tumour, genome-wide. Alterations of the tested genes, and tumours altered in "
            "both genes summed over the pairs, observed / expected under the null:"
        )
        for _, row in fit.iterrows():
            lines.append(
                f"    {row['tumours']} ({int(row['n_tumours'])} tumours; "
                f"{int(row['genes_altered_genome_wide_min'])}-{int(row['genes_altered_genome_wide_max'])} genes altered): "
                f"alterations {int(row['tested_gene_alterations_observed'])} / "
                f"{float(row['tested_gene_alterations_expected']):.1f}; overlaps "
                f"{int(row['pair_overlaps_observed'])} / {float(row['pair_overlaps_expected']):.1f}"
            )
        classes = fit.loc[fit["tumours"].astype(str).str.startswith("burden")]
        if len(classes) and float(classes["pair_overlaps_observed_minus_expected"].iat[-1]) < 0:
            top = classes.iloc[-1]
            lines.append(
                f"  In the {int(top['n_tumours'])} tumours with the highest burden the null expects "
                f"{float(top['pair_overlaps_expected']):.0f} overlaps and {int(top['pair_overlaps_observed'])} are "
                "observed: the tested genes are altered there less often than the genome-wide burden predicts. "
                "An expected overlap that is too high makes the P values for exclusivity too small."
            )
    calibration = tables.get("null_calibration")
    if calibration is not None and len(calibration):
        threshold = float(calibration["q_threshold"].iat[0])
        lines.append(
            "- Check 2, the DISCOVER test on data sets without any pair relationship (null_calibration.tsv, "
            f"null_pairs.tsv); a call is a pair with q < {threshold:g}:"
        )
        for kind in calibration["null"].unique():
            sub = calibration.loc[calibration["null"].eq(kind)]
            lines.append(
                f"    {kind}: {sub['null_description'].iat[0]}. {int(sub['n_null_datasets'].iat[0])} data sets; "
                f"overlaps summed over pairs: mean {float(sub['overlaps_summed_over_pairs_null_mean'].iat[0]):.0f}, "
                f"expected by the test {float(sub['overlaps_summed_over_pairs_expected_by_test'].iat[0]):.0f}."
            )
            for _, row in sub.iterrows():
                real = int(row["calls_in_real_data"])
                lines.append(
                    f"      {row['direction']}: P < 0.05 in {float(row['percent_tests_P_below_0.05']):.2f}% of the "
                    f"tests and P < 0.01 in {float(row['percent_tests_P_below_0.01']):.2f}% (nominal 5% and 1%); "
                    f"data sets with a call {float(row['percent_datasets_with_a_call']):.1f}%; calls per data set "
                    f"mean {float(row['calls_per_dataset_mean']):.2f}, max {int(row['calls_per_dataset_max'])}"
                    + (
                        f"; real data {real} calls, at least as many in "
                        f"{float(row['percent_datasets_with_at_least_as_many_calls_as_real_data']):.1f}% of the data sets"
                        if real else "; real data no call"
                    )
                )
        inflated = calibration.loc[
            calibration["percent_tests_P_below_0.05"].gt(5.0) | calibration["percent_datasets_with_a_call"].gt(100 * threshold)
        ]
        if len(inflated):
            lines.append(
                "  The test is anti-conservative for: "
                + "; ".join(f"{row['direction']} under null {row['null']}" for _, row in inflated.iterrows())
                + ". There, a call of the DISCOVER test alone is not sufficient evidence in these data."
            )
        else:
            lines.append("  The test is not anti-conservative in either null (P below the nominal rate, few calls).")
        by_pair = tables.get("null_pairs")
        if by_pair is not None and len(by_pair):
            for family in ("ME", "CO"):
                for _, row in pairs.loc[pairs[f"q_{family}"] < fdr].iterrows():
                    match = by_pair.loc[by_pair["gene_a"].eq(row["gene_a"]) & by_pair["gene_b"].eq(row["gene_b"])]
                    called = "null_datasets_called_" + ("exclusive" if family == "ME" else "co_occurring")
                    extreme = "null_datasets_both_" + ("at_most_real" if family == "ME" else "at_least_real")
                    lines.append(
                        f"    {row['gene_a']}-{row['gene_b']} ({words[family]} in the real data, "
                        f"{int(row['both'])} tumours altered in both): "
                        + "; ".join(
                            f"null {m['null']}: called in {int(m[called])} of {int(m['n_null_datasets'])} data sets, "
                            f"overlap {'at most' if family == 'ME' else 'at least'} the real one in {int(m[extreme])}"
                            for _, m in match.iterrows()
                        )
                    )
    elif "permutation_test" in tables:
        lines.append("- Check 2 (DISCOVER test on null data sets): not run (--null-datasets 0).")
    permutation = tables.get("permutation_test")
    if permutation is not None:
        n_permutations = int(permutation["perm_n_permutations"].iat[0])
        lines += [
            "- Check 3, stratified permutation test (permutation_test.tsv; columns perm_* of panel_d_pairs.tsv). "
            "It uses no model of the alteration probabilities: each gene is shuffled among the tumours of the "
            f"same stratum. Strata: {permutation['perm_strata'].iat[0]}. Burden = number of genes altered in "
            "the tumour, genome-wide; classes are formed within cohort on the ordered burden. One-sided "
            "P = (1 + permutations with an overlap as or more extreme) / (1 + permutations); smallest possible "
            f"P = {1.0 / (n_permutations + 1):.1e}.",
            f"    tumours altered in both genes, summed over pairs: observed {int(permutation['both'].sum())}; "
            f"expected by the permutation test {float(permutation['perm_expected_both'].sum()):.1f}, by DISCOVER "
            f"{float(permutation['discover_expected_both'].sum()):.1f}",
            f"    q < {fdr:g}: {int((permutation['perm_q_ME'] < fdr).sum())} exclusive, "
            f"{int((permutation['perm_q_CO'] < fdr).sum())} co-occurring pairs (DISCOVER: "
            f"{int((permutation['discover_q_ME'] < fdr).sum())} and {int((permutation['discover_q_CO'] < fdr).sum())})",
            f"    pairs with q < {fdr:g} in either test:",
        ]
        groups = {"both tests": [], "DISCOVER only": [], "the permutation test only": []}
        for family in ("ME", "CO"):
            either = permutation.loc[
                (permutation[f"perm_q_{family}"] < fdr) | (permutation[f"discover_q_{family}"] < fdr)
            ].sort_values([f"perm_p_{family}", f"discover_p_{family}"])
            for _, row in either.iterrows():
                name = f"{row['gene_a']}-{row['gene_b']}"
                in_discover, in_permutation = row[f"discover_q_{family}"] < fdr, row[f"perm_q_{family}"] < fdr
                groups[
                    "both tests" if in_discover and in_permutation else "DISCOVER only" if in_discover
                    else "the permutation test only"
                ].append(f"{name} ({words[family]})")
                lines.append(
                    f"      {name}, {words[family]}: altered in both {int(row['both'])}; expected "
                    f"{float(row['discover_expected_both']):.1f} (DISCOVER), {float(row['perm_expected_both']):.1f} "
                    f"(permutation); DISCOVER P = {format_p_plain(float(row[f'discover_p_{family}']))}, "
                    f"q = {format_p_plain(float(row[f'discover_q_{family}']))}; permutation "
                    f"P = {format_p_plain(float(row[f'perm_p_{family}']))}, "
                    f"q = {format_p_plain(float(row[f'perm_q_{family}']))}"
                )
        for label, members in groups.items():
            lines.append(f"    q < {fdr:g} in {label}: " + (", ".join(members) if members else "none"))
        other = []
        for column in permutation.columns:
            if column.startswith("perm_") and column.endswith("_strata") and column != "perm_strata":
                tag = column[len("perm_"): -len("_strata")]
                other.append(
                    f"{str(permutation[column].iat[0]).split(';')[0]} ({str(permutation[column].iat[0]).split(';')[1].strip()}): "
                    f"{int((permutation[f'perm_{tag}_q_ME'] < fdr).sum())} exclusive, "
                    f"{int((permutation[f'perm_{tag}_q_CO'] < fdr).sum())} co-occurring"
                )
        if other:
            lines.append(f"    other strata, pairs with q < {fdr:g}: " + "; ".join(other))
        lines.append(
            "  The permutation test controls for cohort and burden class only; within a class the tumours are "
            "treated as exchangeable. It is reported next to the DISCOVER test, not in place of it."
        )
    return lines


def _legend_title_left(legend) -> None:
    """Left-align the title of a legend with its entries. Same result as
    legend(alignment="left"), which needs matplotlib >= 3.6."""
    legend._legend_box.align = "left"


def make_main_figure(
    df: pd.DataFrame,
    roles: Mapping[str, str],
    genes: Sequence[str],
    output_prefix: Path,
    dpi: int,
    pairs_path: Optional[Path] = None,
    background_path: Optional[Path] = None,
    fdr: float = 0.1,
    max_pairs: int = 9,
    extra_pairs: Sequence[Tuple[str, str]] = (),
    hpv_path: Optional[Path] = None,
    style: str = "previous",
) -> List[str]:
    """Draw the main Figure 2 (panels a-d) and write its tables, legend and
    methods note. Returns the names of the files written. style: a key of
    MAIN_STYLES (colours and drawing of the tracks)."""
    look = MAIN_STYLES[style]
    alteration_colors = look["alteration"]
    from matplotlib.cm import ScalarMappable
    from matplotlib.patches import Patch
    import matplotlib.colors as mcolors

    mpl.rcParams.update(
        {**FIGURE_FONT_RC, "font.size": 5.5, "axes.linewidth": 0.5, "xtick.major.width": 0.45,
         "ytick.major.width": 0.45, "hatch.linewidth": 0.3}
    )
    data = main_patient_order(df, genes)
    data["main_group"] = [main_group_label(c, b) for c, b in zip(data["cohort"], data["Betel"])]
    n_patients = len(data)
    tsg = [g for g in genes if roles[g] == "TSG"]
    oncogenes = [g for g in genes if roles[g] != "TSG"]
    tracks: List[Tuple[str, pd.Series, Mapping[str, str]]] = [
        ("Sex", data["Sex"].where(data["Sex"].isin(["Male", "Female"]), "Not recorded"), look["sex"]),
    ]
    for label, column in (("Smoking", "Smoking"), ("Alcohol", "Alcohol"), ("Betel quid", "Betel")):
        values = data[column].map({"Ever": "Yes", "Never": "No"}).fillna("Not recorded")
        if column == "Betel":
            # Chewing was recorded in the TW cohort only: never "No" elsewhere.
            values = values.where(data["cohort"].eq("TW"), "Not recorded")
        tracks.append((label, values, look["binary"]))
    tert_path = os.environ.get("OSCC_TERT_CALLS", "")
    tert_drawn = bool(tert_path)
    if tert_drawn:
        tracks.append(("TERT promoter", load_tert_track(tert_path, data), MAIN_TERT_COLORS))
    hpv_drawn = hpv_path is not None
    if hpv_drawn:
        tracks.append(("HPV (WGS)", load_hpv_table(hpv_path, data), MAIN_HPV_COLORS))

    frequency = main_frequency_table(data, roles, genes)
    per_tumour, burden_summary = main_burden_tables(data, roles, genes)
    pairs, info, supplied = main_interaction_results(data, genes, pairs_path, background_path)
    validation = read_validation_tables(pairs_path, pairs)
    chosen, n_significant = select_forest_pairs(pairs, fdr, max_pairs, extra_pairs)
    tested = [g for g in genes if g in set(pairs["gene_a"]) | set(pairs["gene_b"])]

    group_colors = {
        "TW chewers": COHORT_COLORS["TW"],
        "TW never-chewers": mcolors.to_hex(
            0.5 * np.array(mcolors.to_rgb(COHORT_COLORS["TW"])) + 0.5 * np.ones(3)
        ),
        "TCGA": COHORT_COLORS["TCGA"],
        "Mutographs": COHORT_COLORS["Mutographs"],
    }

    # ---- geometry (inches; figure width 183 mm) ---------------------------
    fig_w = 7.2
    left, onc_w = 0.76, 4.12
    bar_x, bar_w = left + onc_w + 0.09, 1.10
    mat_x, mat_cell = bar_x + bar_w + 0.06, 0.235
    mat_w = mat_cell * len(MAIN_GROUPS)
    top = 0.17
    cohort_h, track_h, track_gap = 0.125, 0.072, 0.016
    tracks_top = top + cohort_h + 0.03
    tracks_h = len(tracks) * (track_h + track_gap)
    matrix_top = tracks_top + tracks_h + 0.035
    row_h = 0.103
    n_rows = len(genes) + (MAIN_ROLE_GAP if tsg and oncogenes else 0.0)
    matrix_h = row_h * n_rows
    legend_top = matrix_top + matrix_h + 0.07
    legend_h = 0.44
    bottom_top = legend_top + legend_h + 0.15
    # Lower block (panels c and d): head (legends, colour bars), body, foot (axis labels).
    block_head, block_body, block_foot = 0.44, 2.05, 0.60
    heat_size = block_body
    forest_cohorts = [c for c in COHORT_ORDER if f"{c}_log2_OR" in pairs.columns]
    forest_rows = forest_row_span(chosen, len(forest_cohorts) + 1) if chosen else 1.0
    # Forest plot: rows spread over the height of the block (0.069 to 0.112 inches
    # per row); with many pairs the block grows instead.
    forest_offset = 0.30                      # top of the forest axes below the top of the block
    block_body = max(block_body, forest_rows * 0.069 - (block_head - forest_offset))
    forest_pitch = min(0.112, (block_head - forest_offset + block_body) / forest_rows)
    fig_h = bottom_top + block_head + block_body + block_foot
    fig = plt.figure(figsize=(fig_w, fig_h))

    cohort_rank = data["cohort"].map({c: i for i, c in enumerate(COHORT_ORDER)}).to_numpy()
    x_of = np.arange(n_patients) + MAIN_COHORT_GAP * cohort_rank
    x_total = n_patients + MAIN_COHORT_GAP * (len(COHORT_ORDER) - 1)
    blocks = []
    for cohort in COHORT_ORDER:
        index = np.where(data["cohort"].to_numpy() == cohort)[0]
        if len(index):
            blocks.append((cohort, float(x_of[index[0]]), float(x_of[index[-1]] + 1)))

    def block_runs(values: Sequence[object]) -> List[Tuple[float, int, object]]:
        """Runs of equal values that do not cross a cohort boundary."""
        keyed = list(zip(cohort_rank, values))
        return [(float(x_of[start]), length, value[1]) for start, length, value in _runs(keyed)]

    # ---- panel a: cohort bar and tracks ----------------------------------
    ax_cohort = _inch_axes(fig, left, top, onc_w, cohort_h)
    for cohort, start, end in blocks:
        ax_cohort.add_patch(Rectangle((start, 0), end - start, 1, facecolor=COHORT_COLORS[cohort], linewidth=0))
        ax_cohort.text((start + end) / 2, 0.47, f"{cohort} (n = {int(end - start)})", ha="center",
                       va="center", fontsize=5.6, color="white")
    ax_cohort.set_xlim(0, x_total)
    ax_cohort.set_ylim(0, 1)
    _blank_axis(ax_cohort)
    ax_cohort.text(-0.012, 0.47, "Cohort", transform=ax_cohort.transAxes, ha="right", va="center", fontsize=5.5)

    ax_tracks = _inch_axes(fig, left, tracks_top, onc_w, tracks_h)
    pitch = track_h + track_gap
    for k, (label, values, palette) in enumerate(tracks):
        y0 = k * pitch
        if look["cells"] and palette is not MAIN_HPV_COLORS:
            # one cell per tumour, thin white separators
            for x, value in zip(x_of, list(values)):
                ax_tracks.add_patch(
                    Rectangle((x, y0), 1, track_h, facecolor=palette[value], edgecolor="white", linewidth=0.12)
                )
        else:
            for start, length, value in block_runs(list(values)):
                ax_tracks.add_patch(Rectangle((start, y0), length, track_h, facecolor=palette[value], linewidth=0))
            for _, start, end in blocks:
                ax_tracks.add_patch(
                    Rectangle((start, y0), end - start, track_h, facecolor="none", edgecolor="#333333",
                              linewidth=0.3, clip_on=False)
                )
        ax_tracks.text(-0.012 * x_total, y0 + track_h / 2, label, ha="right", va="center", fontsize=5.5,
                       clip_on=False)
    ax_tracks.set_xlim(0, x_total)
    ax_tracks.set_ylim(tracks_h, 0)
    _blank_axis(ax_tracks)

    # ---- panel a: alteration matrix --------------------------------------
    row_top: Dict[str, float] = {}
    y = 0.0
    for gene in tsg:
        row_top[gene] = y
        y += 1
    if tsg and oncogenes:
        y += MAIN_ROLE_GAP
    for gene in oncogenes:
        row_top[gene] = y
        y += 1
    ax_matrix = _inch_axes(fig, left, matrix_top, onc_w, matrix_h)
    cell_pad, cell_h = 0.07, 0.86
    classes_seen = set()
    not_evaluable_drawn = False
    for gene in genes:
        y0 = row_top[gene] + cell_pad
        for _, start, end in blocks:
            ax_matrix.add_patch(
                Rectangle((start, y0), end - start, cell_h, facecolor=MAIN_CELL_BACKGROUND, linewidth=0)
            )
        # None for "no alteration" (a missing value stays NaN in a pandas 3 text column)
        summary = [value if isinstance(value, str) else None for value in data[f"__{gene}_summary"]]
        state = [
            "not evaluable" if not ok else value
            for ok, value in zip(data[f"__{gene}_evaluable_one_hit"].eq(1), summary)
        ]
        by_color: Dict[str, List[Tuple[float, float]]] = {}
        for start, length, value in block_runs(state):
            if value is None:
                continue
            if value == "not evaluable":
                not_evaluable_drawn = True
                by_color.setdefault("#FFFFFF", []).append((start, length))
                continue
            classes_seen.add(value)
            by_color.setdefault(alteration_colors[value], []).append((start, length))
        for color, spans in by_color.items():
            ax_matrix.broken_barh(spans, (y0, cell_h), facecolors=color, linewidth=0)
        ax_matrix.text(-0.012 * x_total, row_top[gene] + 0.5, gene, ha="right", va="center", fontsize=5.5,
                       fontstyle="italic", clip_on=False)
    ax_matrix.set_xlim(0, x_total)
    ax_matrix.set_ylim(n_rows, 0)
    _blank_axis(ax_matrix)
    role_x = -0.142 * x_total
    for label, members in (("Tumour suppressors", tsg), ("Oncogenes", oncogenes)):
        if not members:
            continue
        y_first, y_last = row_top[members[0]] + 0.1, row_top[members[-1]] + 0.9
        ax_matrix.plot([role_x + 0.012 * x_total] * 2, [y_first, y_last], color="black", lw=0.5, clip_on=False)
        ax_matrix.text(role_x, (y_first + y_last) / 2, label if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1" else f"{label} ({len(members)})", rotation=90, ha="center",
                       va="center", fontsize=5.5, clip_on=False)

    # ---- panel b: stacked bars, aligned with the rows of panel a ----------
    ax_bar = _inch_axes(fig, bar_x, matrix_top, bar_w, matrix_h)
    pooled = frequency.loc[frequency["group"].eq("All")].set_index("gene")
    # Percentages are altered / evaluable tumours; a dagger marks a reduced denominator.
    pooled_reduced = bool((pooled.loc[list(genes), "n_evaluable"] < pooled.loc[list(genes), "n_group"]).any())
    for gene in genes:
        record = pooled.loc[gene]
        offset = 0.0
        for category in MAIN_ALTERATION_ORDER:
            count = int(record[f"display_{category}"])
            if not count:
                continue
            width = 100.0 * count / record["n_evaluable"]
            ax_bar.barh(row_top[gene] + 0.5, width, left=offset, height=cell_h,
                        color=alteration_colors[category], linewidth=0)
            offset += width
        ax_bar.text(offset + 1.5, row_top[gene] + 0.52,
                    f"{int(record['n_altered'])} ({record['percent_altered']:.0f}%)"
                    + ("†" if record["n_evaluable"] < record["n_group"] else ""),
                    ha="left", va="center", fontsize=5.0)
    ax_bar.set_xlim(0, 118)
    ax_bar.set_ylim(n_rows, 0)
    ax_bar.set_yticks([])
    ax_bar.xaxis.tick_top()
    ax_bar.xaxis.set_label_position("top")
    ax_bar.set_xticks([0, 25, 50, 75])
    ax_bar.tick_params(axis="x", labelsize=5, length=2, pad=1)
    ax_bar.set_xlabel(
        "Altered tumours (% of evaluable)" if pooled_reduced else f"Altered tumours (% of {n_patients})",
        fontsize=5.3, labelpad=3,
    )
    for side in ("right", "bottom", "left"):
        ax_bar.spines[side].set_visible(False)
    ax_bar.spines["top"].set_bounds(0, 75)
    ax_bar.axvline(0, color="black", lw=0.5)

    # ---- panel b: percentage altered by group -----------------------------
    ax_groups = _inch_axes(fig, mat_x, matrix_top, mat_w, matrix_h)
    by_group = frequency.set_index(["gene", "group"])
    # Shade in the colour of the group's cohort: white at 0%, full colour at scale_max.
    scale_max = 80.0
    group_ramps = {
        group: mcolors.LinearSegmentedColormap.from_list(
            f"main_group_{k}", ["#FFFFFF", COHORT_COLORS[MAIN_GROUP_COHORT[group]]]
        )
        for k, group in enumerate(MAIN_GROUPS)
    }
    reduced_denominator = pooled_reduced
    for gene in genes:
        for k, group in enumerate(MAIN_GROUPS):
            record = by_group.loc[(gene, group)]
            percent = float(record["percent_altered"])
            color = (
                group_ramps[group](0.05 + 0.95 * min(percent, scale_max) / scale_max)
                if np.isfinite(percent) else "#FFFFFF"
            )
            ax_groups.add_patch(
                Rectangle((k, row_top[gene] + cell_pad), 1, cell_h, facecolor=color, edgecolor="white",
                          linewidth=0.4)
            )
            if not np.isfinite(percent):
                text = "NA"
            elif 0 < percent < 0.5:
                text = "<1"
            else:
                text = f"{percent:.0f}"
            if record["n_evaluable"] < record["n_group"]:
                text += "†"
                reduced_denominator = True
            red, green, blue = mcolors.to_rgb(color)
            ax_groups.text(k + 0.5, row_top[gene] + 0.52, text, ha="center", va="center", fontsize=5.0,
                           color="white" if 0.299 * red + 0.587 * green + 0.114 * blue < 0.5 else "black")
    ax_groups.set_xlim(0, len(MAIN_GROUPS))
    ax_groups.set_ylim(n_rows, 0)
    _blank_axis(ax_groups)
    group_sizes = {g: int(data["main_group"].eq(g).sum()) for g in MAIN_GROUPS}
    for k, group in enumerate(MAIN_GROUPS):
        ax_groups.text(k + 0.5, -0.35, f"{group}\nn = {group_sizes[group]}", rotation=90, ha="center", multialignment="left",
                       va="bottom", fontsize=5, linespacing=1.05, clip_on=False)
    ax_groups.text(len(MAIN_GROUPS) / 2, n_rows + 0.35, "Altered tumours in group (%)", ha="center", va="top",
                   fontsize=5.0, clip_on=False)

    # ---- legends of panels a and b ----------------------------------------
    ax_legend = _inch_axes(fig, left - 0.62, legend_top, onc_w + 0.62 + 0.09 + bar_w, legend_h)
    _blank_axis(ax_legend)
    ax_legend.set_xlim(0, 1)
    ax_legend.set_ylim(0, 1)
    shown_classes = [c for c in MAIN_ALTERATION_ORDER if c in classes_seen]
    labels = dict(MAIN_ALTERATION_LABELS)
    if not COMPOSITE_FORMAT:
        labels["Homozygous deletion"] = "Homozygous deletion"
    keyword = dict(frameon=False, fontsize=5.2, handlelength=0.9, handleheight=0.8, handletextpad=0.4,
                   columnspacing=1.0, borderaxespad=0.0, labelspacing=0.3)
    class_handles = [
        Patch(facecolor=alteration_colors[c], edgecolor="none", label=labels[c]) for c in shown_classes
    ]
    if not_evaluable_drawn:
        class_handles.append(Patch(facecolor="#FFFFFF", edgecolor="#333333", linewidth=0.3, label="Not evaluable"))
    first = ax_legend.legend(
        handles=class_handles,
        loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=3, title="Alteration class (one per tumour and gene)",
        title_fontsize=5.2, **keyword,
    )
    _legend_title_left(first)
    ax_legend.add_artist(first)
    track_edge = dict(edgecolor="none") if look["cells"] else dict(edgecolor="#333333", linewidth=0.3)
    binary = [
        Patch(facecolor=look["binary"][value], label=look["binary_labels"][value], **track_edge)
        for value in look["binary_order"]
    ]
    second = ax_legend.legend(
        handles=binary, loc="upper left", bbox_to_anchor=(0.60, 1.0), ncol=3,
        title="Smoking, alcohol, betel quid", title_fontsize=5.2, **keyword,
    )
    _legend_title_left(second)
    ax_legend.add_artist(second)
    sex_handles = [
        Patch(facecolor=look["sex"][s], label=s, **track_edge)
        for s in ("Male", "Female", "Not recorded")
        if (tracks[0][1] == s).any()
    ]
    third = ax_legend.legend(
        handles=sex_handles, loc="upper left", bbox_to_anchor=(0.60, 0.50), ncol=len(sex_handles), title="Sex",
        title_fontsize=5.2, **keyword,
    )
    _legend_title_left(third)
    ax_legend.add_artist(third)
    if tert_drawn:
        tert_handles = [
            Patch(facecolor=MAIN_TERT_COLORS[s], label=s, edgecolor="#999999", linewidth=0.25)
            for s in MAIN_TERT_COLORS
            if (tracks[4][1] == s).any()
        ]
        fifth = ax_legend.legend(
            handles=tert_handles, loc="upper left", bbox_to_anchor=(0.775, 1.0), ncol=2,
            title="TERT promoter", title_fontsize=5.2, **keyword,
        )
        _legend_title_left(fifth)
        if hpv_drawn:                       # otherwise it is the legend of the axes already: adding it again draws it twice
            ax_legend.add_artist(fifth)
    if hpv_drawn:
        hpv_handles = [
            Patch(facecolor=MAIN_HPV_COLORS[s], edgecolor="#333333", linewidth=0.3, label=s)
            for s in MAIN_HPV_COLORS
            if (tracks[-1][1] == s).any()
        ]
        fourth = ax_legend.legend(
            handles=hpv_handles, loc="upper left", bbox_to_anchor=(0.80, 0.50), ncol=2,
            title="HPV (WGS)", title_fontsize=5.2, **keyword,
        )
        _legend_title_left(fourth)
        ax_legend.add_artist(fourth)

    # ---- panel c -----------------------------------------------------------
    c_x, c_w, c_top = 0.47, 1.66, 0.24
    ax_c = _inch_axes(fig, c_x, bottom_top + c_top, c_w, block_head + heat_size - c_top)
    draw_main_panel_c(ax_c, per_tumour, burden_summary, group_colors)

    # ---- panel d: matrix and forest plot ------------------------------------
    heat_x = 2.72
    heat_top = bottom_top + block_head
    ax_heat = _inch_axes(fig, heat_x, heat_top, heat_size, heat_size)
    altered_counts = {g: int(data[f"__{g}_strict"].sum()) for g in tested}
    (count_map, count_norm), (p_map, p_norm) = draw_interaction_matrix(ax_heat, pairs, altered_counts, tested)
    bar_len = 0.86
    ax_p = _inch_axes(fig, heat_x + 0.02, bottom_top + 0.13, bar_len, 0.045)
    colorbar = fig.colorbar(ScalarMappable(norm=p_norm, cmap=p_map), cax=ax_p, orientation="horizontal")
    colorbar.set_ticks([-4, -2, 0, 2, 4])
    colorbar.set_ticklabels(["≥4", "2", "0", "2", "≥4"])
    colorbar.ax.tick_params(labelsize=4.4, length=1.5, pad=1)
    colorbar.outline.set_linewidth(0.3)
    ax_p.set_title("Upper: −log$_{10}$ P (pair test)", fontsize=4.6, pad=2)
    ax_p.text(0.0, -2.9, "exclusive", transform=ax_p.transAxes, fontsize=4.2, ha="left", va="top", color="#08306B")
    ax_p.text(1.0, -2.9, "co-occurring", transform=ax_p.transAxes, fontsize=4.2, ha="right", va="top", color="#99000D")
    ax_n = _inch_axes(fig, heat_x + heat_size - bar_len - 0.02, bottom_top + 0.13, bar_len, 0.045)
    colorbar_n = fig.colorbar(
        ScalarMappable(norm=mcolors.Normalize(0, float(pairs["both"].max())),
                       cmap=mcolors.LinearSegmentedColormap.from_list(
                           "main_both_scale",
                           [count_map(count_norm(v)) for v in np.linspace(0, float(pairs["both"].max()), 64)])),
        cax=ax_n, orientation="horizontal",
    )
    colorbar_n.ax.tick_params(labelsize=4.4, length=1.5, pad=1)
    colorbar_n.outline.set_linewidth(0.3)
    ax_n.set_title("Lower: tumours altered in both", fontsize=4.6, pad=2)
    ax_n.text(0.5, -2.9, INTERACTION_STARS, transform=ax_n.transAxes, fontsize=4.2, ha="center", va="top")

    forest_label_w, forest_count_w = 0.74, 0.60
    forest_x = heat_x + heat_size + 0.12 + forest_label_w
    forest_w = fig_w - 0.05 - forest_count_w - forest_x
    forest_h = forest_rows * forest_pitch
    ax_forest = _inch_axes(fig, forest_x, bottom_top + forest_offset, forest_w, forest_h)
    if chosen:
        draw_interaction_forest(ax_forest, chosen, forest_cohorts, forest_label_w, forest_count_w)
    else:
        _blank_axis(ax_forest)
        ax_forest.text(0.5, 0.6, f"No pair with q < {fdr:g}", transform=ax_forest.transAxes, ha="center",
                       va="center", fontsize=5.5)

    for letter, x_in, top_in in (
        ("a", 0.05, top - 0.07), ("b", bar_x - 0.03, top - 0.07),
        ("c", 0.05, bottom_top - 0.05), ("d", heat_x - 0.52, bottom_top - 0.05),
    ):
        if os.environ.get("OSCC_NO_PANEL_LETTERS") != "1":
            fig.text(x_in / fig_w, 1 - top_in / fig_h, letter, fontsize=9, fontweight="bold", ha="left", va="top")
    if info["engine"] != "discover":
        fig.text(
            (heat_x - 0.52 + 0.16) / fig_w, 1 - (bottom_top - 0.03) / fig_h,
            "preview: null model fitted by this script, Benjamini–Hochberg q; run the DISCOVER step for the final panel",
            fontsize=4.6, color="#B00020", ha="left", va="top",
        )

    written = []
    for extension in ("png", "pdf", "svg"):
        fig.savefig(f"{output_prefix}.{extension}", dpi=dpi)
        written.append(f"{Path(str(output_prefix)).name}.{extension}")
    plt.close(fig)

    # ---- tables ------------------------------------------------------------
    order_table = pd.DataFrame(
        {
            "position": np.arange(1, n_patients + 1),
            "cohort": data["cohort"],
            "sample": data["sample_original"],
            "group": data["main_group"].fillna("TW, chewing status not recorded"),
            "sex": tracks[0][1],
            "smoking": tracks[1][1],
            "alcohol": tracks[2][1],
            "betel_quid": tracks[3][1],
        }
    )
    if hpv_drawn:
        order_table["HPV_WGS"] = tracks[-1][1]
    gene_order_table = pd.DataFrame(
        {
            "row": np.arange(1, len(genes) + 1),
            "gene": list(genes),
            "role": [roles[g] for g in genes],
            "altered_tumours": [int(pooled.loc[g, "n_altered"]) for g in genes],
            "percent_altered": [float(pooled.loc[g, "percent_altered"]) for g in genes],
            "tested_in_panel_d": [int(g in tested) for g in genes],
        }
    )
    drawn_pairs = {frozenset((row["gene_a"], row["gene_b"])): block for block, row in chosen}
    pairs_out = pairs.copy()
    pairs_out["direction_tested_smaller_P"] = [
        "mutual exclusivity" if pair_direction(row) == "ME" else "co-occurrence" for _, row in pairs.iterrows()
    ]
    pairs_out["forest_plot_block"] = [
        drawn_pairs.get(frozenset((a, b)), "") for a, b in zip(pairs_out["gene_a"], pairs_out["gene_b"])
    ]
    if len(supplied):
        for analysis in [a for a in supplied["analysis"].unique() if a != "main"]:
            other = supplied.loc[supplied["analysis"].eq(analysis)]
            lookup = {}
            for _, row in other.iterrows():
                values = (row["p_ME"], row["q_ME"], row["p_CO"], row["q_CO"])
                lookup[(row["gene_a"], row["gene_b"])] = lookup[(row["gene_b"], row["gene_a"])] = values
            for k, name in enumerate(("p_ME", "q_ME", "p_CO", "q_CO")):
                pairs_out[f"{name}_{analysis}"] = [
                    lookup.get((a, b), (np.nan,) * 4)[k]
                    for a, b in zip(pairs_out["gene_a"], pairs_out["gene_b"])
                ]
    outputs = {
        "patient_order.tsv": order_table,
        "gene_order.tsv": gene_order_table,
        "panel_b_frequencies.tsv": frequency,
        "panel_c_driver_burden.tsv": per_tumour,
        "panel_c_summary.tsv": burden_summary,
        "panel_d_pairs.tsv": pairs_out,
    }
    for name, table in outputs.items():
        table.to_csv(f"{output_prefix}.{name}", sep="\t", index=False, float_format="%.6g")
        written.append(f"{Path(str(output_prefix)).name}.{name}")

    # ---- legend and methods note ---------------------------------------------
    cohort_sizes = ", ".join(f"{c} (n = {int(data['cohort'].eq(c).sum())})" for c in COHORT_ORDER)
    summary_lookup = burden_summary.set_index(["group", "measure"])

    def burden_text(group: str, measure: str) -> str:
        if (group, measure) not in summary_lookup.index:
            return "NA"
        record = summary_lookup.loc[(group, measure)]
        if not np.isfinite(record["median"]):
            return "NA"
        return f"{record['median']:g} [{record['q1']:g}–{record['q3']:g}]"

    all_rows = burden_summary.loc[burden_summary["group"].eq("All")].set_index("measure")
    burden_excluded = {
        measure: int(all_rows.loc[measure, "tumours_excluded_gene_not_evaluable"]) if measure in all_rows.index else 0
        for measure, _ in BURDEN_MEASURES
    }
    best_q = [min(float(row["q_ME"]), float(row["q_CO"])) for _, row in chosen]
    forest_significant = sum(q < fdr for q in best_q)
    forest_other = len(chosen) - forest_significant
    if forest_significant == n_significant:
        forest_pairs_text = f"the {forest_significant} pair{'' if forest_significant == 1 else 's'} with q < {fdr:g}"
    else:
        forest_pairs_text = (
            f"{forest_significant} of the {n_significant} pairs with q < {fdr:g} (smallest q first)"
        )
    if forest_other:
        forest_pairs_text = (
            (forest_pairs_text + " and " if forest_significant else "")
            + f"{forest_other} pair{'' if forest_other == 1 else 's'} shown although not significant "
            f"(q ≥ {fdr:g}), labelled as such"
        )
    genes_text = f"{len(genes)} driver genes" + (
        f" altered in at least one tumour (of {len(roles)} scored)" if len(roles) > len(genes) else ""
    )

    not_evaluable_one = int(sum((data[f"__{g}_evaluable_one_hit"].eq(0)).sum() for g in genes))
    not_evaluable_fun = int(sum((data[f"__{g}_evaluable_functional"].eq(0)).sum() for g in genes))
    unknown_group = int(data["main_group"].isna().sum())
    n_me = int((pairs["q_ME"] < fdr).sum())
    n_co = int((pairs["q_CO"] < fdr).sum())
    engine_sentence = (
        f"{info['test']}; {info['correction']}"
        if info["engine"] == "discover"
        else "PREVIEW: null model of the DISCOVER test fitted by this script, Benjamini-Hochberg q-values "
        "(run the `interactions` step with the DISCOVER package for the final panel)"
    )
    x_genes = sorted(g for g in genes if g in X_LINKED_GENES)
    legend = [
        f"Figure 2 | Driver gene alterations in {n_patients} oral squamous cell carcinoma genomes.",
        "",
        f"a, Oncoprint of {genes_text} ({len(tsg)} tumour suppressors, {len(oncogenes)} "
        f"oncogenes; ordered by pooled frequency within role) in {cohort_sizes}. Tumours are sorted by "
        "alteration pattern within cohort. One alteration class per tumour and gene; a tumour with two or "
        "more classes in a gene is shown as its own class. Tumour suppressors: protein-altering mutation "
        "(preferred transcript), homozygous deletion (whole coding sequence or part of it) or coding-disrupting "
        "structural variant; loss of heterozygosity alone is not counted. Oncogenes: hotspot mutation or "
        "amplification. Tracks: cohort, sex, smoking, alcohol, betel quid"
        + (", HPV status from whole-genome sequencing" if hpv_drawn else "")
        + f" ({look['binary_text']}). Betel-quid chewing was recorded in the TW cohort only."
        + (" White cell, gene not evaluable in the tumour." if not_evaluable_drawn else ""),
        "b, Left, altered tumours per gene as a percentage of "
        + ("the evaluable tumours" if pooled_reduced else f"all {n_patients} tumours")
        + ", coloured by alteration "
        "class; each tumour is counted once (number and percentage at the bar). Right, percentage of altered "
        "tumours in " + ", ".join(f"{g} (n = {group_sizes[g]})" for g in MAIN_GROUPS)
        + f", shaded in the cohort colour (full colour at ≥{scale_max:g}%)."
        + (" †, percentage of the evaluable tumours, fewer than all tumours of the group or study."
           if reduced_denominator else ""),
        "c, Number of altered driver genes per tumour, by group (each gene counted once): one hit (dark boxes) and "
        "functional (light boxes; tumour suppressor with inferred two-hit inactivation"
        + (f", or a hit on the single X copy of a male patient for {' and '.join(x_genes)}" if x_genes else "")
        + "; oncogene with hotspot mutation or amplification). Dots, tumours; box, median and quartiles; "
        "whiskers, 1.5 × interquartile range; below the axis, n and median [IQR]."
        + (
            f" Tumours with a gene that is not evaluable are not shown ({burden_excluded['one_hit_burden']} for "
            f"one hit, {burden_excluded['functional_burden']} for functional)."
            if any(burden_excluded.values()) else ""
        )
        + " Descriptive; no test.",
        f"d, Co-occurrence and mutual exclusivity of the {len(tested)} genes altered in ≥{PANEL_B_MIN_PERCENT:g}% "
        f"of tumours ({len(pairs)} pairs; {engine_sentence}). Left: upper triangle, signed −log10 P of the "
        f"pair test (red, co-occurrence; blue, mutual exclusivity; {INTERACTION_STARS}); lower triangle, "
        "tumours altered in both genes; diagonal, tumours altered. Right: "
        + (
            forest_pairs_text
            + "; log2 odds ratio with 95% confidence interval per cohort (0.5 added to each cell) and pooled "
            "(Mantel–Haenszel, stratified by cohort); open symbol, table with a zero cell (pooled: Mantel–Haenszel "
            "not estimable, 0.5 added to each cell of the pooled table); n.e., not "
            "estimable. P and q are those of the pair test, not of the odds ratio. Right column: tumours "
            "altered in both genes | in gene A, in gene B | evaluable tumours."
            if chosen
            else f"no pair with q < {fdr:g}."
        ),
        "",
    ]
    Path(f"{output_prefix}.legend.txt").write_text("\n".join(legend), encoding="utf-8")
    written.append(f"{Path(str(output_prefix)).name}.legend.txt")

    families = [
        ("ME", "mutual exclusivity (fewer tumours altered in both genes than expected)", n_me),
        ("CO", "co-occurrence (more tumours altered in both genes than expected)", n_co),
    ]
    methods = [
        "Main Figure 2, panels a-d: definitions and numbers of this run",
        "==============================================================",
        "",
        f"Tumours: {n_patients} ({cohort_sizes}). Genes: {genes_text} ({len(tsg)} tumour "
        f"suppressors, {len(oncogenes)} oncogenes). Files: patient_order.tsv and gene_order.tsv hold the "
        "column and row order of panel a; use them unchanged for the functional oncoprint.",
        "",
        "Panel a",
        "- Patient order: within cohort, memo sort on the altered/not altered status of the genes in display "
        "order; ties by TMB, then tumour ID. No clinical variable enters the order.",
        "- One alteration class per tumour and gene. Two or more classes in one gene: class 'Two or more "
        "classes' (no precedence among classes; the single classes are in the event_* columns of "
        "panel_b_frequencies.tsv).",
        "- Tracks: sex (recorded clinical sex); smoking, alcohol, betel quid as yes / no / not recorded. "
        "Betel quid was recorded in the TW cohort only: TCGA and Mutographs are 'not recorded', not 'no'.",
        "- HPV: " + (
            f"WGS HPV status from {hpv_path}." if hpv_drawn
            else "no track drawn (no WGS HPV table given; --hpv-table adds it)."
        ),
        "- Not drawn here: TMB, age, ecDNA, whole-genome doubling, ancestry, LOH.",
        f"- Colours: --main-style {style}. 'previous' = colours of the earlier Figure 2 (alteration classes; "
        "smoking / alcohol / betel quid orange = ever, green = never, grey = NA; one cell per tumour). 'pi' = "
        "the revision plan's wording: black / outlined white / mid-grey binary tracks and an alteration palette "
        "kept away from the cohort colours.",
        "",
        "Panel b",
        "- Bar: altered tumours / evaluable tumours; classes are mutually exclusive, so the bar length is the "
        "percentage of altered tumours. Event-level counts (a tumour with two classes counts twice) are in "
        "the event_* columns of panel_b_frequencies.tsv and are not plotted.",
        "- Group percentages: altered / evaluable tumours of the group ("
        + ", ".join(f"{g} n = {group_sizes[g]}" for g in MAIN_GROUPS) + ")."
        + (f" {unknown_group} TW tumours without a recorded chewing status are in no group." if unknown_group else ""),
        f"- Tumour-gene pairs not evaluable for the one-hit status: {not_evaluable_one} of {n_patients * len(genes)}"
        " (an input layer is missing and the layers present show no alteration; never counted as not altered).",
        "",
        "Panel c",
        f"- One-hit burden: number of the {len(genes)} genes altered in the tumour (a gene counts once, "
        "whatever the number of events in it).",
        "- Functional burden: tumour suppressors with inferred two-hit inactivation (primary rule of "
        "oscc_driver_status.py)"
        + (
            f"; for the X-linked {' and '.join(x_genes)}, a male patient has one X copy and a single "
            "qualifying hit counts as functional inactivation (not two-hit), a female patient needs two hits"
            if x_genes else ""
        )
        + "; oncogenes with a hotspot mutation or amplification, the same criteria as for the one-hit status, "
        "so an activated oncogene counts in both burdens.",
        f"- Tumour-gene pairs not evaluable for the functional status: {not_evaluable_fun} of "
        f"{n_patients * len(genes)}. Calls with confidence label UNCERTAIN are counted (the label never changes "
        "a call); their number per tumour is in panel_c_driver_burden.tsv.",
        "- Median [IQR], one hit / functional: "
        + "; ".join(
            f"{g} {burden_text(g, 'one_hit_burden')} / {burden_text(g, 'functional_burden')}"
            for g in ["All"] + MAIN_GROUPS
            if (g, "one_hit_burden") in summary_lookup.index
        ) + ".",
        "- A tumour with a gene that is not evaluable has no complete count: it is left out of the plot and of "
        f"median [IQR] for that measure ({burden_excluded['one_hit_burden']} tumours for one hit, "
        f"{burden_excluded['functional_burden']} for functional; panel_c_summary.tsv, column "
        "tumours_excluded_gene_not_evaluable). In panel_c_driver_burden.tsv such a gene adds nothing to the count.",
        "- Descriptive only: no test, and no claim of an exposure effect.",
        "",
        "Panel d",
        f"- Genes tested: altered (one hit) in >= {PANEL_B_MIN_PERCENT:g}% of all tumours (>= {PANEL_B_MIN_COUNT}) "
        f"and >= {INTERACTION_MIN_ALTERED} events: {len(tested)} genes ({', '.join(tested)}); all "
        f"{len(pairs)} pairs tested, none excluded. Threshold fixed before testing.",
        f"- Test: {info['test']}. Null model: every gene and tumour has its own alteration probability, fitted "
        f"within each cohort (strata: {info['strata']}), so differences in gene frequency, in the number of "
        "alterations per tumour and between cohorts are part of the null. Background fitted on "
        f"{info['background']}. Source of the P and q values: {info['source']}.",
    ]
    if "genome-wide" in str(info["background"]):
        methods.append(
            "- Background matrix: tumours x genes, 1 = at least one PASS somatic protein-altering variant of "
            "the gene in the MAF of the tumour. The columns of the scored driver genes are replaced by the "
            "driver calls of this figure, which also count homozygous deletions, coding-disrupting structural "
            "variants and amplifications: driver columns and background columns are not defined identically."
        )
    methods += [
        f"- Null model against the data (main analysis): {null_model_overlap_text(pairs)}. These numbers "
        "describe how the null model sits on these data. "
        + (
            "The calibration of the test on these data and a model-free permutation test are in the section "
            "'Validation of the pair test' below. "
            if validation else
            "No validation tables were found for this run (no permutation test or null data sets). "
        )
        + "Read exclusivity calls together with the analysis without hypermutated tumours and with the odds ratios.",
        "- Two one-sided tests per pair, both prespecified for every pair, corrected as two separate families:",
    ]
    for family, text, count in families:
        pi0 = info[f"pi0_{family}"]
        methods.append(
            f"    family {family}: {text}; {len(pairs)} pairs = {len(pairs)} tests; {info['correction']}"
            + (f"; pi0 = {pi0:.3f}" if np.isfinite(pi0) else "")
            + f"; q < {fdr:g}: {count} pairs; q < 0.05: {int((pairs[f'q_{family}'] < 0.05).sum())}; "
            f"nominal P < 0.05: {int((pairs[f'p_{family}'] < 0.05).sum())}."
        )
    methods += [
        "  For comparison, plain Benjamini-Hochberg (not the discrete procedure of the package): within "
        f"each family (columns q_ME_plain_BH / q_CO_plain_BH), q < {fdr:g} for "
        f"{int((pairs['q_ME_plain_BH'] < fdr).sum())} exclusive and "
        f"{int((pairs['q_CO_plain_BH'] < fdr).sum())} co-occurring pairs; as one family holding both "
        f"directions ({2 * len(pairs)} tests; columns q_ME_both_directions_BH / q_CO_both_directions_BH), "
        f"{int((pairs['q_ME_both_directions_BH'] < fdr).sum())} exclusive and "
        f"{int((pairs['q_CO_both_directions_BH'] < fdr).sum())} co-occurring pairs.",
        "- Stars and the forest plot use q only; nominal P is shown as a number and never labelled significant.",
        f"- Odds ratios (forest plot; not the test): per cohort, {INTERACTION_OR_COHORT}; open symbol when the "
        f"table has a zero cell; not estimable when a gene is altered in no or in every tumour of the cohort. "
        f"Pooled, {INTERACTION_OR_POOLED}; when that cannot be estimated, the Haldane-Anscombe odds ratio of "
        "the pooled table (open symbol; column pooled_OR_estimator). The intervals are those of the odds "
        "ratios; P and q come from the pair test.",
        f"- Missing calls: a tumour enters the table of a pair only when both genes are evaluable in it "
        f"(n_evaluable; {int((pairs['n_evaluable'] < n_patients).sum())} pairs with fewer than {n_patients}). "
        "The test needs a complete matrix: a gene that is not evaluable counts as not altered there "
        "(tumours concerned per pair: column tumours_not_evaluable_unaltered_in_test of the interactions table).",
        "- Columns of panel_d_pairs.tsv: direction_observed = sign of observed minus expected tumours altered "
        "in both genes; direction_tested_smaller_P = the one-sided test with the smaller P (colour and stars "
        "of the matrix). The two can differ for pairs close to the null.",
        "- X-linked genes: " + (
            f"{' and '.join(x_genes)}; the one-hit status tested here does not depend on sex."
            if x_genes else "none among the scored genes."
        ),
        "- Recovery of known driver relationships is consistency with earlier studies, not independent "
        "validation; the associations are cross-sectional and do not show cooperation or incompatibility.",
        "",
        "Pairs named in the revision plan (main analysis of this run):",
    ] + named_pair_report(pairs, fdr)
    if len(supplied):
        methods += ["", "Sensitivity analyses (pairs with q < %g; table panel_d_pairs.tsv, columns *_<analysis>):" % fdr]
        for analysis in supplied["analysis"].unique():
            sub = supplied.loc[supplied["analysis"].eq(analysis)]
            genes_in = len(set(sub["gene_a"]) | set(sub["gene_b"]))
            description = (
                str(sub["analysis_description"].iat[0])
                if "analysis_description" in sub
                else INTERACTION_ANALYSES.get(analysis, analysis)
            )
            tumours = f"{int(sub['n_tumours'].iat[0])} tumours, " if "n_tumours" in sub else ""
            methods.append(
                f"  {analysis} ({description}): {tumours}{genes_in} genes, {len(sub)} pairs; "
                f"exclusive {int((sub['q_ME'] < fdr).sum())}, co-occurring {int((sub['q_CO'] < fdr).sum())}"
            )
            if analysis != "main":
                methods.append(f"    null model against the data: {null_model_overlap_text(sub)}")
        for block, row in chosen:
            direction = pair_direction(row)
            parts = []
            for analysis in [a for a in supplied["analysis"].unique() if a != "main"]:
                value = pairs_out.loc[row.name, f"q_{direction}_{analysis}"]
                parts.append(f"{analysis} q = {format_p_plain(float(value))}" if np.isfinite(value) else f"{analysis} not tested")
            methods.append(
                f"  {row['gene_a']}-{row['gene_b']} ({'exclusive' if direction == 'ME' else 'co-occurring'}): "
                f"main q = {format_p_plain(float(row[f'q_{direction}']))}; " + "; ".join(parts)
            )
    else:
        methods += [
            "",
            "Sensitivity analyses (no cohort strata, without hypermutators, functional calls): written by the "
            "`interactions` step; not available in this preview run.",
        ]
    methods += validation_methods_lines(pairs, validation, fdr)
    methods.append("")
    Path(f"{output_prefix}.methods.txt").write_text("\n".join(methods), encoding="utf-8")
    written.append(f"{Path(str(output_prefix)).name}.methods.txt")

    print(
        f"Main figure: {n_patients} tumours, {len(genes)} genes; panel d {len(tested)} genes, {len(pairs)} pairs, "
        f"q < {fdr:g}: {n_me} exclusive, {n_co} co-occurring ({info['test']})"
    )
    if info["engine"] != "discover":
        print(
            "WARNING: panel d is a preview (null model fitted by this script, Benjamini-Hochberg q). For the "
            "final figure run `oncoplot_one_hit.py interactions` in the discover environment and pass its "
            "table with --interaction-pairs."
        )
    return written


def parse_args() -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for cohort in COHORT_FILE_LABEL.values():
        parser.add_argument(f"--status-{cohort}", type=Path, required=True)
        parser.add_argument(f"--profile-{cohort}", type=Path, required=True)
    parser.add_argument(
        "--oncoplot-module",
        type=Path,
        default=script_dir / "oncoplot_TSG_oncogene_seperated_ver.py",
    )
    parser.add_argument("--output-prefix", type=Path, default=Path("OSCC_Figure2_one_hit"))
    parser.add_argument(
        "--minimum-count",
        type=int,
        default=1,
        help="Show genes altered (one hit) in at least this many patients.",
    )
    parser.add_argument(
        "--bottom-top-n",
        type=int,
        default=13,
        help="No longer used (kept so that old commands still run); see --panel-b-min-percent.",
    )
    parser.add_argument(
        "--panel-b-min-percent",
        type=float,
        default=5.0,
        help="Panel b shows genes altered (one hit) in at least this percentage of all patients.",
    )
    parser.add_argument(
        "--loh-style",
        choices=["background", "strip", "none"],
        default="none",
        help="How LOH is drawn in panel a (default: not drawn).",
    )
    parser.add_argument(
        "--panel-b-loh",
        action="store_true",
        help="Draw the LOH diamonds in panel b (default: not drawn; LOH stays in the tables).",
    )
    parser.add_argument(
        "--sample-order",
        choices=["tp53", "oncoprint"],
        default="tp53",
        help="Patient order within each cohort in panel a.",
    )
    parser.add_argument(
        "--main-style", choices=sorted(MAIN_STYLES), default="previous",
        help="Colours of the main figure: 'previous' = colours and per-tumour track cells of the earlier "
        "Figure 2 (default); 'pi' = black / white / grey binary tracks and an alteration palette kept away "
        "from the cohort colours, as worded in the revision plan.",
    )
    parser.add_argument("--dpi", type=int, default=900)
    parser.add_argument(
        "--panel-b-groups",
        choices=PANEL_B_GROUPING_NAMES,
        default="betel",
        help=(
            "Groups in the main figure's panel b: betel = TW chewer / TW "
            "non-chewer / TCGA / Mutographs (default); cohort = TW / TCGA / "
            "Mutographs."
        ),
    )
    parser.add_argument(
        "--extra-panel-b",
        action="store_true",
        help=(
            "Also write the other grouping as a standalone panel b "
            "(<prefix>.panel_b_<grouping>.* and its test table)."
        ),
    )
    parser.add_argument(
        "--hypermutator-tmb",
        type=float,
        default=DEFAULT_HYPERMUTATOR_TMB,
        help="Sensitivity analysis excludes tumours with TMB above this (mut/Mb).",
    )
    parser.add_argument(
        "--ancestry-min-patients",
        type=int,
        default=DEFAULT_ANCESTRY_MIN_PATIENTS,
        help=(
            "Ancestry figure: ancestry groups with fewer patients are shown in "
            "panel a but left out of panel b and its tests."
        ),
    )
    parser.add_argument(
        "--ancestry-alteration",
        choices=["one_hit", "biallelic"],
        default="one_hit",
        help="Alteration definition shown in the ancestry figure.",
    )
    # Main Figure 2 (panels a-d).
    parser.add_argument(
        "--interaction-pairs",
        type=Path,
        default=None,
        help=(
            "Panel d: <out-prefix>.interaction_pairs.tsv written by "
            "`oncoplot_one_hit.py interactions` (DISCOVER package). Without it "
            "panel d is a preview computed in this run."
        ),
    )
    parser.add_argument(
        "--interaction-background",
        type=Path,
        default=None,
        help=(
            "Preview only (no --interaction-pairs): tumours x all genes matrix "
            "for the null model (background_allgenes.tsv)."
        ),
    )
    parser.add_argument(
        "--interaction-fdr",
        type=float,
        default=0.1,
        help="Panel d forest plot: pairs with q below this value.",
    )
    parser.add_argument(
        "--interaction-max-pairs",
        type=int,
        default=9,
        help="Panel d forest plot: at most this many pairs (smallest q first).",
    )
    parser.add_argument(
        "--interaction-extra-pairs",
        default="",
        help=(
            "Panel d forest plot: pairs drawn whatever their q, as GENE:GENE,"
            "GENE:GENE; a pair above the threshold is labelled not significant."
        ),
    )
    parser.add_argument(
        "--hpv-table",
        type=Path,
        default=None,
        help="Panel a: TSV with the columns sample and HPV (positive / negative / indeterminate).",
    )
    parser.add_argument(
        "--main-figure-only",
        action="store_true",
        help="Write the main figure, its tables and the per-sample / frequency tables only.",
    )
    return parser.parse_args()


def main() -> None:
    if len(sys.argv) > 1 and sys.argv[1] == "interactions":
        # Pair tests of panel d (no figure, no oncoplot module).
        interactions_main(sys.argv[2:])
        return
    if matplotlib is None:
        sys.exit("matplotlib is not installed in this Python: it is needed for the figures "
                 "(only the `interactions` command runs without it)")
    args = parse_args()
    global LOH_MATRIX_STYLE, SAMPLE_ORDER, PANEL_B_SHOW_LOH
    global PANEL_B_GENES, PANEL_B_RULE, PANEL_B_MIN_PERCENT, PANEL_B_MIN_COUNT
    global N_PATIENTS_ALL, N_SCORED_GENES
    LOH_MATRIX_STYLE = args.loh_style
    PANEL_B_SHOW_LOH = bool(args.panel_b_loh)
    SAMPLE_ORDER = args.sample_order
    onco = load_oncoplot_module(args.oncoplot_module)
    bind_oncoplot_names(onco)
    local_fonts = register_local_fonts(Path(__file__).resolve().parent / "fonts")
    if local_fonts:
        print("Fonts registered from fonts/: " + ", ".join(local_fonts))
    mpl.rcParams.update(FIGURE_FONT_RC)
    font_used = "matplotlib default"
    for name in FIGURE_FONT_RC["font.sans-serif"]:
        try:
            font_used = f"{name} ({Path(font_manager.findfont(name, fallback_to_default=False)).name})"
            break
        except ValueError:
            continue
    print(
        f"Figure font: {font_used}"
        + (
            ""
            if font_used.startswith("Arial")
            else "  <-- WARNING: Arial not found on this machine; fallback font used "
            "(put Arial.ttf, Arial Bold.ttf, Arial Italic.ttf, Arial Bold Italic.ttf in the folder fonts/ next to this script)"
        )
    )

    status_paths = {c: getattr(args, f"status_{COHORT_FILE_LABEL[c]}") for c in COHORT_ORDER}
    profile_paths = {c: getattr(args, f"profile_{COHORT_FILE_LABEL[c]}") for c in COHORT_ORDER}
    df, roles, genes, audit = assemble_one_hit_data(
        onco, status_paths, profile_paths, args.minimum_count
    )
    df = add_evaluability_columns(df, roles, audit)

    # Panel b gene set: fixed here from the one-hit counts in all patients,
    # before any figure is drawn, and used unchanged by every figure.
    PANEL_B_MIN_PERCENT = float(args.panel_b_min_percent)
    N_PATIENTS_ALL = len(df)
    N_SCORED_GENES = len(roles)
    PANEL_B_MIN_COUNT = math.ceil(PANEL_B_MIN_PERCENT / 100 * N_PATIENTS_ALL - 1e-9)
    PANEL_B_GENES = {
        gene
        for gene in genes
        if int(df[f"__{gene}_summary"].notna().sum()) >= PANEL_B_MIN_COUNT
    }
    PANEL_B_RULE = (
        f"one-hit altered in >= {PANEL_B_MIN_PERCENT:g}% of all {N_PATIENTS_ALL} patients "
        f"(>= {PANEL_B_MIN_COUNT}); {len(PANEL_B_GENES)} genes eligible"
    )
    print(
        f"Panel b genes: {PANEL_B_RULE}: "
        + ", ".join(gene for gene in genes if gene in PANEL_B_GENES)
    )

    prefix = args.output_prefix
    prefix.parent.mkdir(parents=True, exist_ok=True)

    # Main Figure 2: panels a-d (oncoprint, frequencies, drivers per tumour,
    # co-occurrence / mutual exclusivity).
    extra_pairs = []
    for item in [p for p in args.interaction_extra_pairs.split(",") if p.strip()]:
        parts = [p.strip() for p in item.split(":")]
        if len(parts) != 2 or not all(parts):
            raise ValueError(f"--interaction-extra-pairs: '{item}' is not GENE:GENE")
        extra_pairs.append((parts[0], parts[1]))
    main_written = make_main_figure(
        df=df,
        roles=roles,
        genes=genes,
        output_prefix=Path(f"{prefix}.main"),
        dpi=args.dpi,
        pairs_path=args.interaction_pairs,
        background_path=args.interaction_background,
        fdr=args.interaction_fdr,
        max_pairs=args.interaction_max_pairs,
        extra_pairs=extra_pairs,
        hpv_path=args.hpv_table,
        style=args.main_style,
    )
    for name in main_written:
        print(f"Wrote: {prefix.parent / name}")
    if args.main_figure_only:
        frequency_table(df, roles, genes).to_csv(f"{prefix}.frequencies.tsv", sep="\t", index=False)
        per_sample_table(df, roles, genes).to_csv(f"{prefix}.per_sample.tsv", sep="\t", index=False)
        for suffix in ("frequencies.tsv", "per_sample.tsv"):
            print(f"Wrote: {prefix}.{suffix}")
        print("--main-figure-only: the other figures and audit tables were not written.")
        return

    # Figure 1: one-hit only, three cohorts (no biallelic annotations).
    make_one_hit_figure(
        df=df,
        roles=roles,
        genes=genes,
        output_prefix=Path(f"{prefix}.one_hit_only"),
        bottom_top_n=args.bottom_top_n,
        dpi=args.dpi,
        panel_b_groups=args.panel_b_groups,
        show_biallelic=False,
        show_loh=PANEL_B_SHOW_LOH,
    )

    # Figure 2: biallelic two-hit only, three cohorts.
    biallelic_df, biallelic_genes = order_samples_and_genes(
        biallelic_view(df, roles), roles, args.minimum_count
    )
    set_alteration_mode("biallelic")
    make_one_hit_figure(
        df=biallelic_df,
        roles=roles,
        genes=biallelic_genes,
        output_prefix=Path(f"{prefix}.biallelic_only"),
        bottom_top_n=args.bottom_top_n,
        dpi=args.dpi,
        panel_b_groups=args.panel_b_groups,
        show_biallelic=False,
        alteration="biallelic",
        show_loh=False,
    )
    set_alteration_mode("one_hit")

    # Figure 3: patients grouped by ancestry; TW never-chewers only.
    ancestry_source = ancestry_view(df)
    if args.ancestry_alteration == "biallelic":
        ancestry_source = biallelic_view(ancestry_source, roles)
    ancestry_blocks = [
        a for a in ANCESTRY_FIGURE_ORDER if ancestry_source["Ancestry"].eq(a).any()
    ]
    ancestry_df, ancestry_genes = order_samples_and_genes(
        ancestry_source, roles, args.minimum_count, "Ancestry", ancestry_blocks
    )
    ancestry_sizes = {a: int(ancestry_df["Ancestry"].eq(a).sum()) for a in ancestry_blocks}
    ancestry_groups = [
        a for a in ancestry_blocks if ancestry_sizes[a] >= args.ancestry_min_patients
    ]
    set_alteration_mode(args.ancestry_alteration)
    make_one_hit_figure(
        df=ancestry_df,
        roles=roles,
        genes=ancestry_genes,
        output_prefix=Path(f"{prefix}.ancestry"),
        bottom_top_n=args.bottom_top_n,
        dpi=args.dpi,
        panel_b_groups="ancestry",
        show_biallelic=False,
        alteration=args.ancestry_alteration,
        block_layout="ancestry",
        ancestry_groups=ancestry_groups,
        show_loh=PANEL_B_SHOW_LOH and args.ancestry_alteration != "biallelic",
    )
    set_alteration_mode("one_hit")
    print(
        "Ancestry figure: "
        + ", ".join(f"{a} n={ancestry_sizes[a]}" for a in ancestry_blocks)
        + f" | TW never-chewers included: {int(ancestry_df['cohort'].eq('TW').sum())}"
        + f" | panel b groups (n >= {args.ancestry_min_patients}): "
        + ", ".join(ancestry_groups)
    )

    if args.extra_panel_b:
        other = [name for name in PANEL_B_GROUPING_NAMES if name != args.panel_b_groups][0]
        make_standalone_panel_b_figure(
            df=df,
            roles=roles,
            genes=genes,
            output_prefix=prefix,
            bottom_top_n=args.bottom_top_n,
            dpi=args.dpi,
            grouping_name=other,
        )

    frequency_table(df, roles, genes).to_csv(f"{prefix}.frequencies.tsv", sep="\t", index=False)
    per_sample_table(df, roles, genes).to_csv(f"{prefix}.per_sample.tsv", sep="\t", index=False)

    # Role decisions that differ from the IntOGen label (checked and recorded).
    extra_written: List[str] = []
    role_table = role_decision_table(df, roles)
    if len(role_table):
        role_table.to_csv(f"{prefix}.role_decisions.tsv", sep="\t", index=False)
        extra_written.append("role_decisions.tsv")
        for r in role_table.itertuples():
            print(
                f"Role decision: {r.gene} scored as {r.role_used} (IntOGen label "
                f"{r.IntOGen_role}); altered {r.altered_one_hit}, of which "
                f"{r.with_truncating_deletion_or_SV} with a truncating mutation, "
                f"deletion or coding SV and {r.missense_or_inframe_only} "
                "missense/in-frame only"
            )

    # Composite calls: transitions, summary by
    # definition, conflicting evidence and SV audit.
    if COMPOSITE_FORMAT:
        tables = composite_tables([gene for gene in genes if roles[gene] == "TSG"])
        for name, table in tables.items():
            table.to_csv(f"{prefix}.{name}.tsv", sep="\t", index=False)
            extra_written.append(f"{name}.tsv")
        readme = composite_readme_text(tables)
        Path(f"{prefix}.composite_calls_README.txt").write_text(readme, encoding="utf-8")
        extra_written.append("composite_calls_README.txt")
        readme_lines = readme.split("\n")
        first = next(
            index for index, line in enumerate(readme_lines) if line.startswith(("FAT1", "All "))
        )
        print("Composite calls (tumours inactivated, by loss definition):")
        print(
            "\n".join(
                "  " + line
                for line in readme_lines[first:readme_lines.index("Limitations")]
                if line.strip()
            )
        )
    else:
        print(
            "Composite calls: the status tables were written before the composite-call "
            "revision (no {gene}_definitions column); earlier rule used, composite-call "
            "tables not written. Rerun oscc_driver_status.py."
        )

    # Chromosome X audit: per-patient calls, before/after
    # counts by sex and cohort, and the driver frequencies in male patients.
    if X_LINKED_GENES:
        x_per_patient, x_before_after = chrx_tables()
        x_per_patient.to_csv(f"{prefix}.chrX_per_patient.tsv", sep="\t", index=False)
        x_before_after.to_csv(f"{prefix}.chrX_before_after.tsv", sep="\t", index=False)
        extra_written += ["chrX_per_patient.tsv", "chrX_before_after.tsv", "chrX_README.txt"]
        print("Chromosome X rule applied by: " + "; ".join(sorted(X_RULE_SOURCES)))
        male_df = df.loc[df["Sex"].eq("Male")].reset_index(drop=True)
        male_table = frequency_table(male_df, roles, genes)
        male_table.insert(0, "patients", "Male patients only")
        male_table.to_csv(f"{prefix}.male_only.frequencies.tsv", sep="\t", index=False)
        extra_written.append("male_only.frequencies.tsv")
        try:
            make_standalone_panel_b_figure(
                df=male_df,
                roles=roles,
                genes=genes,
                output_prefix=prefix,
                bottom_top_n=args.bottom_top_n,
                dpi=args.dpi,
                grouping_name=args.panel_b_groups,
                subset_tag="male_only",
                subset_label="Male patients only",
            )
            male_panel_drawn = True
        except ValueError as error:
            # Only a panel b group without male patients is tolerated.
            if not str(error).startswith("Cannot draw panel b"):
                raise
            male_panel_drawn = False
            print(f"WARNING: male-only panel b not drawn: {error}")
        Path(f"{prefix}.chrX_README.txt").write_text(
            chrx_readme_text(
                df, x_before_after, audit["x_linked_oncogenes"], male_panel_drawn
            ),
            encoding="utf-8",
        )
        total = x_before_after.loc[
            x_before_after["cohort"].eq("All") & x_before_after["sex"].eq("All")
        ]
        print(
            "Chromosome X genes (" + ", ".join(sorted(X_LINKED_GENES)) + "), sex from the "
            f"metadata: {df['Sex'].value_counts().to_dict()}"
        )
        for r in total.itertuples():
            print(
                f"  {r.gene}: LOH {r.LOH_before} -> {r.LOH_after} (of "
                f"{r.LOH_evaluable_after} evaluable female patients); 'biallelic' "
                f"{r.biallelic_before} -> two-hit {r.two_hit_after} + single X copy "
                f"hit in males {r.hemizygous_male_after}"
                + (
                    f" + sex not recorded {r.sex_not_recorded_after}"
                    if r.sex_not_recorded_after
                    else ""
                )
                + "; uncertain calls "
                f"{r.uncertain_calls}"
            )
        if audit["x_linked_oncogenes"]:
            print(
                "WARNING: X-linked oncogene(s) "
                + ", ".join(audit["x_linked_oncogenes"])
                + ": the amplification threshold (2 x ploidy + 1) assumes two "
                "germline copies and is not sex-specific; calls in male patients "
                "need review."
            )

    # Sensitivity analysis: the main panel b tests without hypermutators.
    grouping = panel_b_grouping(args.panel_b_groups)
    panel_df, _, _ = prepare_panel_b_data(df, grouping)
    keep = panel_df["TMB"].astype(float) <= args.hypermutator_tmb
    excluded = panel_df.loc[~keep, ["cohort", "sample_original", "TMB"]]
    sensitivity = panel_b_tests(panel_df.loc[keep].reset_index(drop=True), genes, grouping)
    sensitivity.insert(0, "panel_b_grouping", grouping["name"])
    sensitivity.insert(1, "excluded_tumours_TMB_gt", args.hypermutator_tmb)
    sensitivity.insert(2, "n_excluded", len(excluded))
    sensitivity.to_csv(f"{prefix}.sensitivity_no_hypermutators.tsv", sep="\t", index=False)

    print(f"Patients: {len(df)} | genes shown: {len(genes)}")
    if audit["status_without_metadata"]:
        print(
            "Patients with a status row but no row in the metadata table "
            "(left out of every figure and table): "
            + ", ".join(audit["status_without_metadata"])
        )
    print(
        "Hypermutators excluded in sensitivity analysis: "
        + (", ".join(f"{r.cohort}:{r.sample_original} ({r.TMB:.1f})" for r in excluded.itertuples()) or "none")
    )
    if audit["cn_missing"]:
        print(
            "No ASCAT segment over the CDS (CN events treated as absent; LOH "
            f"missing): {len(audit['cn_missing'])} patient-genes, e.g. "
            + ", ".join(audit["cn_missing"][:5])
        )
    print(
        "Non-silent coding MAF variants without a preferred-transcript "
        f"protein-altering consequence (not counted): {audit['not_preferred']}"
    )
    if audit["incomplete"]:
        print(
            "Patient-genes with missing inputs (the missing layer counts as no "
            "hit): " + ", ".join(f"{k}={v}" for k, v in sorted(audit["incomplete"].items()))
        )
    if audit["germline_only_biallelic"]:
        print(
            "Biallelic without a somatic hit (germline + LOH): "
            + ", ".join(audit["germline_only_biallelic"])
        )
    for suffix in [
        "frequencies.tsv",
        "per_sample.tsv",
        "sensitivity_no_hypermutators.tsv",
    ] + extra_written:
        print(f"Wrote: {prefix}.{suffix}")


if __name__ == "__main__":
    main()
