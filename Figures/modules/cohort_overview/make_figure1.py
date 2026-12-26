"""
Figure 1 - OSCC cohort overview
===============================
Reads three per-cohort master sheets (tab-delimited .txt exports), the
per-patient ADMIXTURE table and the TCGA / Mutographs clinical tables with
smoking and alcohol amounts, and produces a 5-panel Figure 1:

    a) Recruitment map. Geography and cohort are encoded separately: every
       recruitment country gets the same neutral fill, and each
       (cohort, country) pair gets one marker in the cohort colour (area
       proportional to n) labelled with the country and count. A country
       that contributed to two cohorts (Brazil: TCGA and Mutographs) carries
       two markers. European countries are shown in a zoomed inset. Under
       the map, one row per cohort gives the recruitment regions and, for
       tumour coverage and tumour purity, a strip of the individual tumours
       with the median and IQR marked and written as numbers.
    b) Primary tumour site: an anatomical illustration of the open mouth
       (Servier Medical Art vector file, cached next to the script) with one
       callout per harmonised site category (SITE_MAP: five
       categories). Each callout
       holds one bar per cohort (length = % of that cohort) with the exact
       tumour count. 'Unknown / unspecified' is shown as its own category
       (the sub-sites it absorbs are listed below).
    c) Genetic ancestry: per-patient ADMIXTURE (K = 4) proportion bars,
       one block per cohort (block width proportional to n), patients
       ordered the same way in every block (by assigned ancestry, then by
       decreasing proportion of that component).
    d) Clinical and exposure characteristics: one small facet per variable
       (sex, age, smoking, alcohol, betel quid chewing, tumour stage), each
       holding three vertical 100 %-stacked columns, one per cohort, in the
       same cohort order as panel c. Every segment is labelled (inside the
       segment, or beside it when it is too small). Missing values are
       white, hatched segments and are included in the denominator, so every
       column sums to 100 % of the cohort. Median age [IQR] is printed under
       the age facet, below its legend, aligned with the three columns. Betel quid chewing was recorded only in TW: the TCGA
       and Mutographs columns read 'Not recorded' (unknown, not 'never').
    e) Quantitative exposure. Left, TW only: quid-years against pack-years
       with the Spearman correlation and number of complete pairs, and the
       Figure 6 dose-group cut-offs and group sizes. Right: distributions of
       quid-years (TW only), pack-years and drinks per week, the three
       cohorts overlaid in their colours as a percentage of the cohort.
       Zero and missing are separate bars / bands (categories, set apart
       from the scale by an axis break); positive values are on a log scale.

Primary site
------------
    TW         : 'primary_site' (decoded from the first 'path_as' code).
    TCGA       : 'PRIMARY_SITE_PATIENT'.
    Mutographs : 'primary_site' (ICD-10 three-character category names) plus
                 the full ICD-10 code of the tumour ('icd10' in the cohort's
                 tumour-specific table).
Sites are harmonised to the five categories (SITE_MAP). In Mutographs
the category C06 ('Other and unspecified parts of mouth') is resolved with the
4th digit of the code (MUTO_ICD10_SITE): C06.0, cheek mucosa, goes with buccal
mucosa and C06.2, retromolar area, with other oral cavity. C06.1, C06.8, C06.9
and C06 without a 4th digit stay in 'Unknown / unspecified', as does TCGA's
generic 'Oral Cavity'.

Tumour stage
------------
    TW         : 'cstage1' (clinical stage of the index lesion).
                 888 and 999 encode missing stage -> NA.
    TCGA       : 'CLINICAL_STAGE' ('Stage IVA', ...).
                 Blank -> NA.
    Mutographs : 'stage' ('I'..'IV', 'Missing' -> NA).
Sub-stages (IVA/IVB/IVC, 4A/4B) are collapsed to the main AJCC stage
(I-IV) so the three cohorts are comparable.

Ancestry (panel c)
------------------
    admixture_K4_proportions.csv: one row per patient (343) with the four
    ADMIXTURE K = 4 components (EAS, EUR, AFR, AMR). Patient IDs are
    spelled as in the master sheets.

Quantitative exposure (panel e)
-------------------------------
    TW, from the TW master sheet:
        quid-years   R_CHEW_AVE_INTENSITY_MOD x R_CHEW_DURATION_MOD
        pack-years   R_CIG_AVE_INTENSITY_MOD  x R_CIG_DURATION_MOD / 20
        drinks/week  ALCDPW_MOD
    TCGA, from data_clinical_patient.subset104.txt (cBioPortal):
        pack-years   SMOKING_PACK_YEARS
        drinks/week  DAILY_ALCOHOL x ALCOHOL_CONSUMPTION_FREQUENCY
                     (drinks per day x days per week)
    Mutographs, from the MutWP1 hypothesis-specific tables:
        pack-years   cigpackyears
        drinks/week  alcqty (grams of ethanol per week) / ETHANOL_G_PER_DRINK
    Betel quid was recorded in TW only. Never-users are 0; an ever-user (or
    a patient of unknown status) with no recorded amount stays missing. For
    TCGA and Mutographs the ever / never status is the one of panel d.
    Dose groups (TW): never-chewers plus tertiles of quid-years among chewers.

Mouth illustration (panel b)
----------------------------
    'oral-cavity.svg' by Servier Medical Art (https://smart.servier.com),
    distributed through Bioicons (https://bioicons.com) under CC BY 3.0.
    The licence requires attribution: credit Servier Medical Art in the
    figure legend or acknowledgements and state that the image was adapted
    (labels and arrows removed, recoloured). The file is parsed by svg_path_to_mpl()
    below, so no extra Python package is needed and it stays vector in the PDF.

Run:
    python make_figure1.py
Inputs (read from the folder of this script; see DATA_DIR):
    profile_TW_OSCC.txt, profile_TCGA_OSCC.txt, profile_Mutograph_OSCC.txt,
    admixture_K4_proportions.csv, world_countries.geojson, servier_oral_cavity.svg,
    data_clinical_patient.subset104.txt,
    MutWP1_HNC_hypothesis_specific_tobacco_Manuscript_v2_2.csv,
    MutWP1_HNC_hypothesis_specific_alcohol_Manuscript_v2_2.csv,
    MutWP1_HNC_tumour_specific_Manuscript_v2_2.csv
Outputs (written next to this script):
    figure1_cohort_overview.png / .pdf   - the figure
    figure1_cohort_summary.tsv            - the numbers behind panels a-e
    figure1_cohort_legend.txt             - concise figure legend (numbers filled in from the data)

Expected columns per master sheet:
    Patient, Age, Sex, Smoker, Drinker, Chewer, Ancestry, Tumor_Coverage, Purity
    (+ the stage and site columns above)
    TW file        : no 'country' column (single-site, Taiwan); the exposure
                     columns listed above
    TCGA file      : no country column (recovered from Patient barcode TSS code)
    Mutographs file: 'country'
"""

import colorsys
import json
import os
import re
import textwrap
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.transforms as mtransforms
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.patches import ConnectionPatch
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath
from scipy import stats

# ============================== USER CONFIG ==============================
SCRIPT_DIR = Path(__file__).resolve().parent
# Inputs are read from the folder of this script when the master sheets are
# there (self-contained figure folder); otherwise from the project folder on the cluster.
TSCC_DIR   = Path('/path/to/OSCC_project/Figure1')
DATA_DIR   = SCRIPT_DIR.parents[1] / 'inputs' / 'cohort_overview'      # Figures/inputs/cohort_overview
PROFILE_DIR = SCRIPT_DIR.parents[1] / 'inputs' / 'profiles'            # Figures/inputs/profiles

TW_PATH        = PROFILE_DIR / 'profile_TW_OSCC.txt'
TCGA_PATH      = PROFILE_DIR / 'profile_TCGA_OSCC.txt'
MUTOGRAPH_PATH = PROFILE_DIR / 'profile_Mutograph_OSCC.txt'
# Per-patient ADMIXTURE K = 4 proportions (panel c): Patient, cohort, EAS, EUR, AFR, AMR.
ADMIXTURE_PATH = DATA_DIR / 'admixture_K4_proportions.csv'
# Smoking and alcohol amounts of TCGA and Mutographs for the panel e
# distributions (copies of the cohorts' clinical tables; the TW amounts are in
# the TW profile).
#   TCGA:       cBioPortal HNSC patient table restricted to the 104 patients
#               (SMOKING_PACK_YEARS, DAILY_ALCOHOL, ALCOHOL_CONSUMPTION_FREQUENCY)
#   Mutographs: hypothesis-specific tobacco (cigpackyears) and alcohol (alcqty,
#               grams of ethanol per week) tables, donor_id = Patient + 'a'
TCGA_CLINICAL_PATH = DATA_DIR / 'data_clinical_patient.subset104.txt'
MUTO_TOBACCO_PATH  = DATA_DIR / 'MutWP1_HNC_hypothesis_specific_tobacco_Manuscript_v2_2.csv'
MUTO_ALCOHOL_PATH  = DATA_DIR / 'MutWP1_HNC_hypothesis_specific_alcohol_Manuscript_v2_2.csv'
ETHANOL_G_PER_DRINK = 14.0      # Mutographs grams of ethanol -> drinks (one US standard drink)
# Mutographs tumour-specific table: 'icd10' holds the full ICD-10 code of the
# tumour (the profile only has the three-character category title).
MUTO_TUMOUR_PATH = DATA_DIR / 'MutWP1_HNC_tumour_specific_Manuscript_v2_2.csv'

# Natural Earth 110m admin-0 country boundaries (real coastlines).
# Fetched once from the Natural Earth Vector GitHub mirror; cached locally so the
# script has no network dependency after the first run.
WORLD_GEOJSON_PATH = DATA_DIR / 'world_countries.geojson'
WORLD_GEOJSON_URL = 'https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_110m_admin_0_countries.geojson'

# Open-mouth anatomical illustration for panel b (vector SVG). Fetched once from
# the Bioicons GitHub repository and cached locally, exactly like the map above.
# Servier Medical Art, CC BY 3.0 - attribution required (see module docstring).
MOUTH_SVG_PATH = DATA_DIR / 'servier_oral_cavity.svg'
MOUTH_SVG_URL = 'https://raw.githubusercontent.com/duerrsimon/bioicons/main/static/icons/cc-by-3.0/Human_physiology/Servier/oral-cavity.svg'

OUTPUT_DIR   = SCRIPT_DIR / 'out'
OUTPUT_DIR.mkdir(exist_ok=True)
OUTPUT_PATH  = OUTPUT_DIR / 'figure1_cohort_overview.png'
SUMMARY_PATH = OUTPUT_DIR / 'figure1_cohort_summary.tsv'
LEGEND_PATH  = OUTPUT_DIR / 'figure1_cohort_legend.txt'
FIGURE_LABEL = 'Figure 1'
FIGURE_TITLE = ('Three whole-genome-sequenced OSCC cohorts: recruitment, primary site, '
                'genetic ancestry and exposures.')
PNG_DPI = 300          # preview only, the PDF is what the figure uses

COHORT_NAMES = ['TW', 'TCGA', 'Mutographs']   # display names used everywhere in the plot
# Cohort palette - used for the panel-a map markers / labels / cohort rows and
# the bars / labels of panels b-e so cohort identity is consistent across the figure.
COHORT_COLORS = {'TW': '#378ADD', 'TCGA': '#1D9E75', 'Mutographs': '#BA7517'}
ANCESTRY_COLORS = {'EAS': '#AED6F1', 'EUR': '#9B59B6', 'AFR': '#E74C3C', 'AMR': '#F4D03F'}
ANCESTRY_ORDER = ['EAS', 'EUR', 'AFR', 'AMR']   # stacking order (bottom -> top) and sort order in panel c
ANCESTRY_LABELS = {'EAS': 'East Asian (EAS)', 'EUR': 'European (EUR)',
                   'AFR': 'African (AFR)', 'AMR': 'Admixed American (AMR)'}

# ---- Panel d palette -----------------------------------------------------
# One small palette per variable. Nominal variables use two hues that stay
# separable under red-green color-vision deficiency (blue / amber); ordinal
# variables (age, stage) use a single-hue light-to-dark ramp; the three
# ever/never exposures share one light grey for 'Never' and a distinct dark
# fill for 'Ever'. Missing data is white with grey hatching so it can never be
# confused with a real category. All adjacent pairs were checked for
# protan/deutan/tritan separation.
SEX_COLORS   = {'female': '#E8A838', 'male': '#4E79A7'}
AGE_BINS     = [0, 45, 65, 150]
AGE_LABELS   = ['<45', '45–64', '≥65']          # '<45', '45–64', '≥65'
AGE_COLORS   = {'<45': '#CFE8E3', '45–64': '#62B1A6', '≥65': '#1B6F67'}
NEVER_COLOR  = '#DCDCDC'
SMOKE_COLORS = {0: NEVER_COLOR, 1: '#7A4A2A'}
DRINK_COLORS = {0: NEVER_COLOR, 1: '#5C4A9C'}
CHEW_COLORS  = {0: NEVER_COLOR, 1: '#B5443F'}
STAGE_LABELS = ['I', 'II', 'III', 'IV']
STAGE_COLORS = {'I': '#E0E8F0', 'II': '#9DB7D1', 'III': '#4F7FAA', 'IV': '#17395E'}
NA_KEY   = 'NA'
NA_FACE  = '#FFFFFF'
NA_EDGE  = '#9A9A9A'
NA_HATCH = '///'

# Stage source column per cohort and the raw tokens that mean "missing".
STAGE_COLS = {
    'TW': 'cstage1',
    'TCGA': 'CLINICAL_STAGE',
    'Mutographs': 'stage',
}
STAGE_MISSING_TOKENS = {'888', '999', 'BBB', 'MISSING', 'NA', 'NAN', '', "'--", '--',
                        'NOT REPORTED', 'UNKNOWN', 'NONE'}

# Panel-d variable specification (column order left -> right).
PANEL_D_VARIABLES = [
    dict(key='sex',          title='Sex',          order=['female', 'male'],
         labels={'female': 'Female', 'male': 'Male'}, colors=SEX_COLORS),
    dict(key='age_group',    title='Age (years)',  order=AGE_LABELS,
         labels={k: k for k in AGE_LABELS},          colors=AGE_COLORS),
    dict(key='ever_smoker',  title='Smoking',      order=[0, 1],
         labels={0: 'Never', 1: 'Ever'},             colors=SMOKE_COLORS),
    dict(key='ever_drinker', title='Alcohol',      order=[0, 1],
         labels={0: 'Never', 1: 'Ever'},             colors=DRINK_COLORS),
    # Betel quid chewing was recorded only in TW. In the other two cohorts it is
    # unknown (not 'never'), so their columns and the legend say 'Not recorded'.
    dict(key='ever_chewer',  title='Betel quid',   order=[0, 1],
         labels={0: 'Never', 1: 'Ever'},             colors=CHEW_COLORS,
         na_label='Not recorded'),
    dict(key='stage',        title='Tumour stage', order=STAGE_LABELS,
         labels={k: k for k in STAGE_LABELS},        colors=STAGE_COLORS),
]

# ---- Panel b: primary tumor site -----------------------------------------
# Site source column per cohort.
SITE_COLS = {
    'TW': 'primary_site',
    'TCGA': 'PRIMARY_SITE_PATIENT',
    'Mutographs': 'primary_site',
}
# The five site categories.
SITE_BGA     = 'Buccal mucosa / gingiva / alveolar ridge'
SITE_OTHER   = 'Other oral cavity'
SITE_UNKNOWN = 'Unknown / unspecified'
# Harmonised site <- raw labels (lower-cased) across the three cohorts.
# Dict order is the row order in the summary table. A raw label that is not
# listed raises, so nothing can drop out of panel b silently.
SITE_MAP = {
    'Oral tongue':    ['tongue', 'oral tongue', 'other and unspecified parts of tongue'],
    'Floor of mouth': ['floor of mouth'],
    SITE_BGA:         ['buccal', 'buccal mucosa', 'gum', 'alveolar ridge'],
    SITE_OTHER:       ['lip', 'hard palate', 'palate', 'retromolar'],
    SITE_UNKNOWN:     ['oral cavity', 'other and unspecified parts of mouth', 'multifocal'],
}
SITE_ICD_O3 = {
    'Oral tongue': 'C02', 'Floor of mouth': 'C04', SITE_BGA: 'C03, C06.0',
    SITE_OTHER: 'C00, C05, C06.2', SITE_UNKNOWN: 'C06.1, C06.8, C06.9, or not specified',
}
# Mutographs: ICD-10 category of each recorded category title, and the
# 4-character codes that name a sub-site the title does not. Those codes decide
# the harmonised site; every other tumour keeps the mapping of its title.
MUTO_TITLE_ICD10 = {
    'lip': 'C00', 'other and unspecified parts of tongue': 'C02', 'gum': 'C03',
    'floor of mouth': 'C04', 'palate': 'C05', 'other and unspecified parts of mouth': 'C06',
}
MUTO_ICD10_SITE = {
    'C06.0': SITE_BGA,       # cheek mucosa
    'C06.2': SITE_OTHER,     # retromolar area
}
# (cohort, site) pairs the cohort's coding cannot resolve at all: drawn as a
# hatched 'NA' box, never as 0. None with the five categories (every
# cohort records at least one sub-site of each). Tumours with no usable sub-site
# (TCGA's generic 'oral cavity'; Mutographs C06.1, C06.8, C06.9 and C06 without a
# 4th digit; one multifocal TW tumour) are counted under 'Unknown / unspecified'.
SITE_NOT_RESOLVED = set()
# Callout columns either side of the mouth, top -> bottom.
SITE_CALLOUTS_LEFT  = [SITE_BGA, SITE_UNKNOWN]
SITE_CALLOUTS_RIGHT = [SITE_OTHER, 'Oral tongue', 'Floor of mouth']
# Callout title as drawn (long names wrapped) and an optional second line that
# says what the category contains.
SITE_TITLE = {SITE_BGA: 'Buccal mucosa / gingiva /\nalveolar ridge'}
SITE_SUBTITLE = {SITE_OTHER: 'lip, palate,\nretromolar trigone',
                 SITE_UNKNOWN: 'sub-site not recorded'}
# Anatomical points (MOUTH_ANCHORS_SVG keys) each callout's leader lines go to.
# 'Unknown / unspecified' has no location and no leader line.
SITE_LEADERS = {
    'Oral tongue': ['Oral tongue'], 'Floor of mouth': ['Floor of mouth'],
    SITE_BGA: ['Buccal mucosa', 'Gingiva'],
    SITE_OTHER: ['Lip', 'Palate', 'Retromolar trigone'],
}
# The source SVG carries its own grey label arrows (fill #b2b2b2): skipped.
MOUTH_SVG_SKIP_FILLS = {'#b2b2b2'}
# Colour treatment of the illustration ("natural oral"). The source artwork is
# magenta-pink with black outlines; here every pink/red is pulled towards a
# mucosal red-pink, slightly deepened, the teeth get a faint ivory tint and the
# black outlines become thin warm-grey lines.
# Original artwork = HUE_PULL 0, SATURATION 1, TONE_GAMMA 1, LIGHTEN 0,
#                    NEUTRAL_TINT_AMOUNT 0, OUTLINE_COLOR None, OUTLINE_SCALE 1.
MOUTH_HUE_TARGET          = 4.0        # degrees on the colour wheel (0 = red)
MOUTH_HUE_PULL            = 0.60       # 0-1: fraction of the way each hue moves to the target
MOUTH_SATURATION          = 0.85       # multiply HLS saturation
MOUTH_TONE_GAMMA          = 1.12       # > 1 deepens tones, < 1 lightens them
MOUTH_LIGHTEN             = 0.0        # 0-1: final blend towards white (paler overall)
MOUTH_NEUTRAL_TINT        = '#F3E9D8'  # ivory tint for whites / greys (teeth, highlights)
MOUTH_NEUTRAL_TINT_AMOUNT = 0.30       # 0-1: strength of that tint
MOUTH_OUTLINE_COLOR       = '#5A4640'  # replaces black / near-black strokes (None = keep)
MOUTH_OUTLINE_SCALE       = 0.8        # multiply all stroke widths
# Leader-line anchor of each site on the illustration, in the SVG's own
# coordinates (viewBox 0 0 628.989 484.8, y pointing down; the mouth is
# symmetric about x = 291). Floor of mouth and gingiva are largely hidden in a
# front view: their anchors mark the tongue / lower-incisor junction and the
# alveolar ridge beside the upper molars. Anchors sit on the side of the mouth
# their callout is on (buccal mucosa and gingiva left; lip, palate and
# retromolar trigone right).
MOUTH_ANCHORS_SVG = {
    'Buccal mucosa': (150, 245), 'Gingiva': (182, 212),
    'Lip': (350, 25), 'Palate': (322, 112), 'Retromolar trigone': (410, 266),
    'Oral tongue': (330, 335), 'Floor of mouth': (318, 391),
}

# TCGA has no explicit 'country' column, but the Patient barcode encodes a
# Tissue Source Site (TSS) code (e.g. TCGA-CV-1234 -> TSS 'CV'), which GDC's
# public TSS code table maps to a contributing institution and country.
# https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tissue-source-site-codes
# Only the TSS codes observed in this project's TCGA-HNSC/OSCC subset are listed;
# extend this dict if a re-pull of TCGA data introduces new TSS codes.
TCGA_TSS_TO_COUNTRY = {
    'CN': 'USA', 'CV': 'USA', 'BA': 'USA', 'UF': 'Brazil', 'BB': 'USA',
    'CR': 'USA', 'P3': 'USA', 'QK': 'USA', 'CQ': 'Canada', 'CX': 'USA',
    'D6': 'Poland', 'T2': 'USA', 'DQ': 'USA', 'F7': 'USA', 'HD': 'USA',
    'IQ': 'USA', 'MT': 'USA', 'KU': 'USA', 'MZ': 'USA', 'T3': 'USA',
}

# ---- Panel a: recruitment map ---------------------------------------------
# Geography and cohort are encoded separately. Every recruitment country gets
# the same neutral fill; each (cohort, country) pair gets one marker in the
# cohort colour, with area proportional to n, labelled '<country> <n>'.
RECRUIT_FILL = '#C7CED5'          # recruitment countries (rest of the world: #E7EBEE)
MAP_LABEL_SIZE = 11.5
INSET_LABEL_SIZE = 10.8
# (cohort, Natural-Earth 'NAME') -> marker (lon, lat), label offset (dlon, dlat)
# from the marker, and the label's horizontal / vertical alignment.
# Brazil contributed to two cohorts, so it has two entries (two markers).
MAP_MARKERS = {
    ('TW', 'Taiwan'):                     dict(xy=(121, 23.7),  off=(6.5, -2.0), ha='left',   va='center'),
    ('TCGA', 'United States of America'): dict(xy=(-98, 39),    off=(0, 5.0),    ha='center', va='bottom'),
    ('TCGA', 'Canada'):                   dict(xy=(-106, 57),   off=(0, 3.0),    ha='center', va='bottom'),
    ('TCGA', 'Brazil'):                   dict(xy=(-43.5, -16), off=(3.5, 0),    ha='left',   va='center'),
    ('TCGA', 'Poland'):                   dict(xy=(19, 52),     off=(1.3, 0.3),  ha='left',   va='center'),
    ('Mutographs', 'Brazil'):             dict(xy=(-52, -9),    off=(-5.5, 0.5), ha='right',  va='center'),
    ('Mutographs', 'Argentina'):          dict(xy=(-64, -34),   off=(-4.5, 0),   ha='right',  va='center'),
    ('Mutographs', 'Colombia'):           dict(xy=(-74, 4),     off=(-3.0, -1.0), ha='right', va='center'),
    ('Mutographs', 'Italy'):              dict(xy=(12.5, 42),   off=(-1.5, -2.9), ha='center', va='center'),
    ('Mutographs', 'Greece'):             dict(xy=(23, 39),     off=(0.8, -2.5), ha='center', va='center'),
    ('Mutographs', 'Romania'):            dict(xy=(25, 46),     off=(1.0, -2.0), ha='center', va='center'),   # under its marker: inside the inset
    ('Mutographs', 'Czechia'):            dict(xy=(15.5, 49.8), off=(-1.1, 0.3), ha='right',  va='center'),
    ('Mutographs', 'Slovakia'):           dict(xy=(19.5, 48.7), off=(1.0, 0.6),  ha='left',   va='center'),
}
# Countries drawn in the zoomed European inset instead of on the main map.
EUROPE_COUNTRIES = {'Italy', 'Greece', 'Romania', 'Czechia', 'Slovakia', 'Poland'}
EUROPE_BOX = dict(x0=2, x1=38, y0=35, y1=55)     # lon / lat range of the inset
COUNTRY_DISPLAY = {'United States of America': 'United States'}
# Recruitment region of each country (cohort rows under the map).
COUNTRY_REGION = {
    'Taiwan': 'Taiwan', 'United States of America': 'North America', 'Canada': 'North America',
    'Brazil': 'South America', 'Argentina': 'South America', 'Colombia': 'South America',
    'Italy': 'Europe', 'Greece': 'Europe', 'Romania': 'Europe', 'Czechia': 'Europe',
    'Slovakia': 'Europe', 'Poland': 'Europe',
}

# ---- Panel e: quantitative exposure ---------------------------------------
# (column in the exposure table, facet title, axis label, ever/never column)
EXPOSURES = [
    ('quid_years',  'Betel quid', 'Cumulative betel quid (quid-years)', 'chew_ever'),
    ('pack_years',  'Tobacco',    'Cumulative tobacco (pack-years)',    'smoke_ever'),
    ('drinks_week', 'Alcohol',    'Alcohol (drinks per week)',          'drink_ever'),
]
DOSE_GROUPS = ['never', 'low', 'mid', 'high']    # Figure 6 betel quid dose groups
EXPOSURE_BINS_PER_DECADE = 3
EXPOSURE_JITTER_SEED = 20261202
HIST_FILL_ALPHA = 0.18          # panel e distributions: transparent fill under each cohort's outline

# Panel a, under the map: (column, title, decimals, x-limits, ticks) of the two
# per-tumour strips
COHORT_METRICS = [
    ('tumor_coverage', 'Tumour coverage (\u00d7)', 1, (0, 150), [0, 50, 100, 150]),
    ('purity',         'Tumour purity',            2, (0, 1.03), [0, 0.5, 1]),
]
COHORT_STRIP_SEED = 20261203

# Raw country strings (as they appear in the master sheets) that mean "no
# value" - normalized to NaN rather than treated as a real country.
_MISSING_COUNTRY_TOKENS = {"'--", '--', '', 'not reported', 'na', 'nan', 'unknown'}
# Raw country strings -> canonical Natural-Earth 'NAME' used for map fills.
# 'Czech Republic' is how the Mutographs sheet spells Czechia; without this
# alias those patients would be missing from the European inset.
_COUNTRY_NAME_ALIASES = {
    'united states': 'United States of America', 'usa': 'United States of America',
    'czech republic': 'Czechia',
}


def normalize_country(value):
    """Clean a raw country string: missing-value tokens -> NaN, common
    aliases (e.g. 'United States') -> the canonical Natural-Earth name."""
    if pd.isna(value):
        return np.nan
    v = str(value).strip()
    if v.lower() in _MISSING_COUNTRY_TOKENS:
        return np.nan
    return _COUNTRY_NAME_ALIASES.get(v.lower(), v)
# ===========================================================================

# Nature / Cell / Science ask for a sans-serif face (Helvetica or Arial),
# editable vector text in the PDF (TrueType, fonttype 42) and no bold except
# panel letters. Font fallbacks keep the script running on machines without
# Arial.
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'Helvetica Neue', 'Liberation Sans', 'DejaVu Sans'],
    'font.size': 10,
    'axes.linewidth': 0.8,
    'hatch.linewidth': 0.6,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'svg.fonttype': 'none',
})

TEXT_DARK = '#222222'
TEXT_MUTED = '#555555'
PANEL_LETTER_SIZE = 18


def read_master(path):
    """Robustly read a tab- or comma-delimited master sheet."""
    try:
        df = pd.read_csv(path, sep='\t')
        if df.shape[1] == 1:                 # wrong separator guessed
            df = pd.read_csv(path, sep=',')
    except Exception:
        df = pd.read_csv(path, sep=None, engine='python')
    return df


_STAGE_RE = re.compile(r'^(IV|III|II|I|[1-4])')
_ARABIC_TO_ROMAN = {'1': 'I', '2': 'II', '3': 'III', '4': 'IV'}


def harmonize_stage(value):
    """Map a raw stage string from any cohort onto 'I'..'IV' or NaN.

    Handles '4A', '4B', '1', 'Stage IVA', 'Stage II', 'IV', ... and treats the
    cohort-specific missing codes (TW 888/999, Mutographs 'Missing', blanks)
    as NaN. Sub-stage letters are dropped (IVA/IVB/IVC -> IV).
    """
    if pd.isna(value):
        return np.nan
    v = str(value).strip().upper()
    if v.endswith('.0'):                     # numeric column read as float
        v = v[:-2]
    if v in STAGE_MISSING_TOKENS:
        return np.nan
    v = v.replace('STAGE', '').strip()
    m = _STAGE_RE.match(v)
    if not m:
        return np.nan
    tok = m.group(1)
    return _ARABIC_TO_ROMAN.get(tok, tok)


_SITE_LOOKUP = {raw: site for site, raws in SITE_MAP.items() for raw in raws}


def harmonize_site(value):
    """Map a raw primary-site label from any cohort onto a SITE_MAP key.
    Blank -> 'Unknown / unspecified'. An unknown label raises, so a new raw
    value can never silently drop out of panel b."""
    if pd.isna(value) or not str(value).strip():
        return SITE_UNKNOWN
    v = str(value).strip().lower()
    if v not in _SITE_LOOKUP:
        raise ValueError(f"Unmapped primary-site label {value!r}: add it to SITE_MAP")
    return _SITE_LOOKUP[v]


def apply_mutographs_icd10(muto):
    """Mutographs: add the full ICD-10 code of each tumour ('site_code') and let
    the codes in MUTO_ICD10_SITE decide the harmonised site. The code must lie
    in the ICD-10 category the profile records, or the run stops."""
    t = pd.read_csv(MUTO_TUMOUR_PATH, dtype=str)
    t.index = t['donor_id'].str.replace(r'[a-z]$', '', regex=True)     # donor_id = Patient + 'a'
    absent = sorted(set(muto['patient']) - set(t.index))
    if t.index.duplicated().any() or absent:
        raise ValueError(f'{MUTO_TUMOUR_PATH.name}: duplicated donors or patients not found, e.g. {absent[:5]}')
    # up to three codes per patient, '-' separated; the first is the tumour sequenced
    code = t.loc[muto['patient'], 'icd10'].str.split('-').str[0].str.rstrip('.')
    code.index = muto.index
    category = muto['site_raw'].astype(str).str.strip().str.lower().map(MUTO_TITLE_ICD10)
    bad = muto.loc[code.str[:3] != category, 'patient'].tolist()
    if bad:
        raise ValueError(f'Mutographs ICD-10 code outside the recorded site category for {bad[:10]}')
    muto = muto.copy()
    muto['site_code'] = code
    muto['site'] = code.map(MUTO_ICD10_SITE).fillna(muto['site'])
    return muto


def standardize(df, cohort_label, sex_map, smoke_map, drink_map, chew_map=None,
                 country_col=None, stage_col=None, site_col=None):
    """Map a raw master sheet onto a common schema with COHORT_NAMES labels."""
    out = pd.DataFrame()
    out['cohort'] = [cohort_label] * len(df)
    out['patient'] = df['Patient'].astype(str).values
    out['ancestry'] = df.get('Ancestry')
    for key, col in (('tumor_coverage', 'Tumor_Coverage'), ('purity', 'Purity')):
        if col in df.columns:
            out[key] = pd.to_numeric(df[col], errors='coerce')
        else:
            print(f"WARNING [{cohort_label}]: column '{col}' not found - not evaluable in panel a")
            out[key] = np.nan
    out['age'] = pd.to_numeric(df.get('Age'), errors='coerce')
    out['sex'] = df.get('Sex').map(sex_map) if 'Sex' in df.columns else np.nan
    out['ever_smoker'] = df.get('Smoker').map(smoke_map) if 'Smoker' in df.columns else np.nan
    out['ever_drinker'] = df.get('Drinker').map(drink_map) if 'Drinker' in df.columns else np.nan
    if chew_map is not None and 'Chewer' in df.columns:
        out['ever_chewer'] = df['Chewer'].map(chew_map)
    else:
        out['ever_chewer'] = np.nan
    out['country'] = df[country_col] if country_col and country_col in df.columns else np.nan
    if stage_col and stage_col in df.columns:
        out['stage_raw'] = df[stage_col].astype(object)
        out['stage'] = df[stage_col].map(harmonize_stage)
    else:
        if stage_col:
            print(f"WARNING [{cohort_label}]: stage column '{stage_col}' not found - stage set to NA")
        out['stage_raw'] = np.nan
        out['stage'] = np.nan
    if site_col and site_col in df.columns:
        out['site_raw'] = df[site_col].astype(object)
        out['site'] = df[site_col].map(harmonize_site)
    else:
        if site_col:
            print(f"WARNING [{cohort_label}]: site column '{site_col}' not found - site set to '{SITE_UNKNOWN}'")
        out['site_raw'] = np.nan
        out['site'] = SITE_UNKNOWN
    # drop rows with no ancestry call (QC-excluded samples)
    out = out.dropna(subset=['ancestry']).reset_index(drop=True)
    return out


def ensure_world_geojson():
    import os, urllib.request
    if not os.path.exists(WORLD_GEOJSON_PATH):
        urllib.request.urlretrieve(WORLD_GEOJSON_URL, WORLD_GEOJSON_PATH)
    with open(WORLD_GEOJSON_PATH) as f:
        return json.load(f)


def iter_rings(geometry):
    """Yield exterior-ring coordinate lists for a Polygon or MultiPolygon."""
    gtype = geometry['type']
    coords = geometry['coordinates']
    if gtype == 'Polygon':
        yield coords[0]
    elif gtype == 'MultiPolygon':
        for poly in coords:
            yield poly[0]


# Fallback ISO_A3 codes for the country names used in fill_overrides, in case
# a cached geojson has different NAME strings (e.g. from a different Natural
# Earth release) - matching by ISO code as well makes country highlighting
# robust to that, instead of silently falling back to gray.
_ISO_A3_FALLBACK = {'Taiwan': 'TWN', 'United States of America': 'USA', 'Czechia': 'CZE'}


def draw_basemap(ax, geojson, fill_overrides=None, default_facecolor='#E7EBEE',
                  edgecolor='#FFFFFF', lw=0.5):
    """Draw all countries in a neutral gray, except any in fill_overrides
    (dict of Natural-Earth 'NAME' -> hex color), which get that fill color.
    Panel a uses it to give every recruitment country the same neutral fill
    (RECRUIT_FILL); cohort identity is carried by the markers, not the fill."""
    fill_overrides = fill_overrides or {}
    iso_overrides = {_ISO_A3_FALLBACK[name]: color for name, color in fill_overrides.items()
                      if name in _ISO_A3_FALLBACK}
    for feat in geojson['features']:
        props = feat['properties']
        name = props.get('NAME')
        color = fill_overrides.get(name)
        if color is None:
            color = iso_overrides.get(props.get('ISO_A3'), default_facecolor)
        for ring in iter_rings(feat['geometry']):
            xs = [p[0] for p in ring]
            ys = [p[1] for p in ring]
            ax.fill(xs, ys, facecolor=color, edgecolor=edgecolor, linewidth=lw, zorder=1)


def marker_area(n):
    """Map-marker area (points^2) for n patients: proportional to n, plus a
    small floor so a single patient is still visible."""
    return 18.0 + 2.0 * n


def add_country_marker(ax, cohort, country, n, fontsize):
    """Panel a: one marker for one (cohort, country) pair, in the cohort
    colour, with a '<country> <n>' label in the same colour. Position and
    label placement come from MAP_MARKERS."""
    m = MAP_MARKERS[(cohort, country)]
    lon, lat = m['xy']
    color = COHORT_COLORS[cohort]
    ax.scatter([lon], [lat], s=marker_area(n), color=color, edgecolor='white', linewidth=0.8, zorder=5)
    ax.annotate(f'{COUNTRY_DISPLAY.get(country, country)} {n}', (lon, lat),
                xytext=(lon + m['off'][0], lat + m['off'][1]), ha=m['ha'], va=m['va'],
                fontsize=fontsize, color=color, fontweight='bold', zorder=6)


def fmt_round(x, decimals):
    """Format x to `decimals` places, rounding halves up (49.5 -> '50',
    72.5 -> '73'), so that quartiles ending in .5 are all rounded the same way."""
    scale = 10 ** decimals
    return f'{np.floor(x * scale + 0.5 + 1e-9) / scale:.{decimals}f}'


def median_iqr(values, decimals):
    """'median [Q1-Q3]' of the non-missing values and the evaluable n."""
    v = pd.to_numeric(values, errors='coerce').dropna()
    if v.empty:
        return NA_KEY, 0
    q1, med, q3 = (fmt_round(q, decimals) for q in v.quantile([0.25, 0.5, 0.75]))
    return f'{med} [{q1}\u2013{q3}]', int(len(v))


def recruitment_summary(countries):
    """'Region n; Region n; not reported n' for one cohort's country column."""
    region = countries.map(COUNTRY_REGION)
    unknown = sorted(set(countries.dropna()[region[countries.notna()].isna()]))
    if unknown:
        raise ValueError(f'Countries missing from COUNTRY_REGION: {unknown}')
    parts = [f'{r} {int(n)}' for r, n in region.value_counts().items()]
    if countries.isna().any():
        parts.append(f'not reported {int(countries.isna().sum())}')
    return '; '.join(parts)


def cohort_summary_rows(df):
    """Panel a, under the map: per cohort, the recruitment text and the
    'median [IQR]' text of each COHORT_METRICS column."""
    rows = {}
    for c in COHORT_NAMES:
        sub = df[df['cohort'] == c]
        rows[c] = {'recruitment': recruitment_summary(sub['country'])}
        for key, _, dec, _, _ in COHORT_METRICS:
            rows[c][key] = median_iqr(sub[key], dec)[0]
    return rows


def draw_cohort_summary(fig, df, x0, x1, y_top, fontsize=10.8):
    """Panel a, under the map: one row per cohort with its name and n (marker
    as on the map), its recruitment regions, and tumour coverage and tumour
    purity each drawn as a strip of the individual tumours (points; vertical
    position within a row is arbitrary) with the median (circle) and IQR
    (bar), followed by the same numbers as text. x0, x1, y_top in figure
    fraction. Returns the bottom y."""
    ix, iy = 1.0 / fig.get_figwidth(), 1.0 / fig.get_figheight()
    ROW, LINE = 0.40 * iy, 0.195 * iy                 # row pitch; line pitch of wrapped text
    NAME_W, REC_W, WRAP = 2.05 * ix, 2.50 * ix, 34    # name column; recruitment column and its wrap
    GAP, TXT_GAP = 0.20 * ix, 0.08 * ix               # before a strip; between a strip and its numbers
    VAL_W = {'tumor_coverage': 1.20 * ix, 'purity': 1.20 * ix}
    strip_w = ((x1 - x0) - NAME_W - REC_W - sum(GAP + TXT_GAP + VAL_W[k] for k, *_ in COHORT_METRICS)) \
        / len(COHORT_METRICS)
    rec_x = x0 + NAME_W
    strip_x, x = {}, rec_x + REC_W
    for key, *_ in COHORT_METRICS:
        strip_x[key] = x + GAP
        x = strip_x[key] + strip_w + TXT_GAP + VAL_W[key]

    # header and rule
    fig.text(rec_x, y_top, 'Recruitment region', ha='left', va='center', fontsize=fontsize, color=TEXT_MUTED)
    for key, title, *_ in COHORT_METRICS:
        fig.text(strip_x[key], y_top, f'{title},\nmedian [IQR]', ha='left', va='center',
                 fontsize=fontsize, color=TEXT_MUTED, linespacing=1.1)
    y_rule = y_top - 0.25 * iy
    fig.add_artist(Line2D([x0, x1], [y_rule, y_rule], transform=fig.transFigure, color='#B5B5B5', linewidth=0.6))
    rows_top = y_rule - 0.05 * iy
    rows_bot = rows_top - len(COHORT_NAMES) * ROW
    row_y = {c: rows_top - (i + 0.5) * ROW for i, c in enumerate(COHORT_NAMES)}

    # name and recruitment columns
    text = cohort_summary_rows(df)
    for c in COHORT_NAMES:
        fig.add_artist(Line2D([x0 + 0.004], [row_y[c]], transform=fig.transFigure, marker='o',
                              markersize=7.5, markerfacecolor=COHORT_COLORS[c],
                              markeredgecolor='white', markeredgewidth=0.8, linestyle=''))
        fig.text(x0 + 0.012, row_y[c], f"{c} (n = {int((df['cohort'] == c).sum())})", ha='left',
                 va='center', fontsize=fontsize + 1, fontweight='bold', color=COHORT_COLORS[c])
        lines = textwrap.wrap(text[c]['recruitment'], WRAP, break_long_words=False) or ['']
        for k, line in enumerate(lines):
            fig.text(rec_x, row_y[c] + ((len(lines) - 1) / 2.0 - k) * LINE, line, ha='left',
                     va='center', fontsize=fontsize, color=TEXT_DARK)

    # coverage and purity strips: row i is centred on y = i + 0.5
    rng = np.random.default_rng(COHORT_STRIP_SEED)
    for key, _, _, xlim, ticks in COHORT_METRICS:
        ax = fig.add_axes([strip_x[key], rows_bot, strip_w, rows_top - rows_bot])
        ax.patch.set_alpha(0.0)
        for i, c in enumerate(COHORT_NAMES):
            v = pd.to_numeric(df.loc[df['cohort'] == c, key], errors='coerce').dropna()
            fig.text(strip_x[key] + strip_w + TXT_GAP, row_y[c], text[c][key], ha='left', va='center',
                     fontsize=fontsize, color=TEXT_DARK)
            if v.empty:
                continue
            if not v.between(*xlim).all():           # points are not clipped: never draw one off the strip
                raise ValueError(f'{c} {key}: values outside the strip limits {xlim} '
                                 f'({v.min():g}-{v.max():g}); widen COHORT_METRICS')
            ax.scatter(v, i + 0.5 + rng.uniform(-0.27, 0.27, len(v)), s=5, color=COHORT_COLORS[c],
                       alpha=0.38, linewidths=0, zorder=2, clip_on=False)
            q1, med, q3 = v.quantile([0.25, 0.5, 0.75])
            ax.plot([q1, q3], [i + 0.5, i + 0.5], color=TEXT_DARK, lw=2.2, solid_capstyle='butt', zorder=3)
            ax.plot([med], [i + 0.5], marker='o', markersize=5, markerfacecolor='white',
                    markeredgecolor=TEXT_DARK, markeredgewidth=1.0, linestyle='', zorder=4)
        ax.set_xlim(*xlim); ax.set_ylim(len(COHORT_NAMES), 0)
        ax.set_xticks(ticks); ax.set_xticklabels([f'{t:g}' for t in ticks]); ax.set_yticks([])
        ax.grid(axis='x', color='#E4E4E4', linewidth=0.6, zorder=0); ax.set_axisbelow(True)
        ax.tick_params(axis='x', labelsize=10.7, length=2.5, width=0.7, colors='#444444', pad=2)
        for side in ('top', 'right', 'left'):
            ax.spines[side].set_visible(False)
        ax.spines['bottom'].set_color('#8C8C8C'); ax.spines['bottom'].set_linewidth(0.8)
    return rows_bot - 0.24 * iy


def load_all():
    tw_raw = read_master(TW_PATH)
    tcga_raw = read_master(TCGA_PATH)
    muto_raw = read_master(MUTOGRAPH_PATH)

    tw = standardize(
        tw_raw, 'TW',
        sex_map={'M': 'male', 'F': 'female'},
        smoke_map={'smoker': 1, 'never_smoker': 0},
        drink_map={'drinker': 1, 'never_drinker': 0},
        chew_map={'chewer': 1, 'never_chewer': 0},
        stage_col=STAGE_COLS['TW'],
        site_col=SITE_COLS['TW'],
    )
    tw['country'] = 'Taiwan'                    # single-country cohort; the sheet has no country column
    # TCGA: prefer the real 'demographic.country_of_residence_at_enrollment'
    # column when present - it's ground truth. Where it's missing ('--',
    # blank, etc.), fall back to the Tissue Source Site code embedded in the
    # Patient barcode (TCGA-<TSS>-XXXX) as a best-effort guess. Done before
    # standardize() so row filtering (dropna on ancestry) can't misalign it.
    tss_code = tcga_raw['Patient'].str.split('-').str[1]
    tss_guess = tss_code.map(TCGA_TSS_TO_COUNTRY).map(normalize_country)
    unmapped_tss = sorted(set(tss_code.dropna()) - set(TCGA_TSS_TO_COUNTRY))
    if unmapped_tss:
        print(f"WARNING [TCGA]: TSS codes missing from TCGA_TSS_TO_COUNTRY {unmapped_tss} "
              f"({int(tss_code.isin(unmapped_tss).sum())} patients) - counted as 'Not reported' "
              f"in panel a unless a country column supplies them")
    if 'demographic.country_of_residence_at_enrollment' in tcga_raw.columns:
        reported = tcga_raw['demographic.country_of_residence_at_enrollment'].map(normalize_country)
        tcga_raw['country'] = reported.fillna(tss_guess)
    else:
        tcga_raw['country'] = tss_guess
    tcga = standardize(
        tcga_raw, 'TCGA',
        sex_map={'male': 'male', 'female': 'female'},
        smoke_map={'Current': 1, 'Former': 1, 'Never': 0, 'Not Reported': np.nan},
        drink_map={'Yes': 1, 'No': 0, 'Not Reported': np.nan},
        country_col='country',
        stage_col=STAGE_COLS['TCGA'],
        site_col=SITE_COLS['TCGA'],
    )
    muto_raw['country'] = muto_raw.get('country', pd.Series(dtype=object)).map(normalize_country)
    muto = standardize(
        muto_raw, 'Mutographs',
        sex_map={'Male': 'male', 'Female': 'female'},
        smoke_map={'Current smoker': 1, 'Ex-smoker': 1, 'Never': 0},
        drink_map={'Current drinker': 1, 'Ex-drinker': 1, 'Never': 0},
        country_col='country',
        stage_col=STAGE_COLS['Mutographs'],
        site_col=SITE_COLS['Mutographs'],
    )
    muto = apply_mutographs_icd10(muto)
    df = pd.concat([tw, tcga, muto], ignore_index=True)
    df['age_group'] = pd.cut(df['age'], bins=AGE_BINS, labels=AGE_LABELS, right=False)
    return attach_admixture(df)


def attach_admixture(df):
    """Add the per-patient ADMIXTURE K = 4 proportions (columns prop_EAS, ...)
    used by panel c. Every patient must have them; a hard call (largest
    component) that differs from the master sheet's 'Ancestry' is reported."""
    adm = pd.read_csv(ADMIXTURE_PATH)
    adm = adm.rename(columns={'Patient': 'patient', **{a: f'prop_{a}' for a in ANCESTRY_ORDER}})
    cols = [f'prop_{a}' for a in ANCESTRY_ORDER]
    df = df.merge(adm[['patient', 'cohort'] + cols], on=['patient', 'cohort'], how='left',
                  validate='one_to_one')
    missing = df.loc[df[cols].isna().any(axis=1), 'patient'].tolist()
    if missing:
        raise ValueError(f'{len(missing)} patients have no ADMIXTURE proportions in '
                         f'{ADMIXTURE_PATH.name}: {missing[:10]}')
    total = df[cols].sum(axis=1)
    if ((total - 1.0).abs() > 0.01).any():
        raise ValueError('ADMIXTURE proportions do not sum to 1 for '
                         f"{df.loc[(total - 1.0).abs() > 0.01, 'patient'].tolist()[:10]}")
    hard_call = df[cols].idxmax(axis=1).str.replace('prop_', '', regex=False)
    differs = df[hard_call != df['ancestry']]
    if len(differs):
        print(f"WARNING: largest ADMIXTURE component differs from 'Ancestry' for "
              f"{len(differs)} patients: {differs['patient'].tolist()[:10]}")
    return df


def load_tw_exposure():
    """TW cumulative exposures for panel e:
    never-users are 0, an ever-user with no recorded
    amount stays missing. Returns (table, [low/mid cut, mid/high cut]); the
    dose groups are never-chewers plus tertiles of quid-years among chewers."""
    tw = read_master(TW_PATH)
    tw = tw[tw['Ancestry'].notna()].reset_index(drop=True)      # same patients as standardize()
    num = lambda col: pd.to_numeric(tw[col], errors='coerce')   # noqa: E731
    ex = pd.DataFrame({'patient': tw['Patient'].astype(str)})
    ex['chew_ever'] = num('R_CHEWEVER_MOD')
    ex['smoke_ever'] = num('R_EVERSMOK_MOD')
    ex['drink_ever'] = num('R_EVERDRINK_MOD')
    ex['quid_years'] = num('R_CHEW_AVE_INTENSITY_MOD') * num('R_CHEW_DURATION_MOD')
    ex['pack_years'] = num('R_CIG_AVE_INTENSITY_MOD') * num('R_CIG_DURATION_MOD') / 20.0
    ex['drinks_week'] = num('ALCDPW_MOD')
    for col, _, _, ever in EXPOSURES:
        ex.loc[ex[ever] == 0, col] = 0.0
    cuts = ex.loc[ex['chew_ever'] == 1, 'quid_years'].quantile([1 / 3, 2 / 3]).tolist()
    dose = pd.Series(np.where(ex['chew_ever'] == 0, 'never',
                              np.where(ex['quid_years'] <= cuts[0], 'low',
                                       np.where(ex['quid_years'] <= cuts[1], 'mid', 'high'))),
                     index=ex.index, dtype=object)
    dose[ex['chew_ever'].isna() | (ex['chew_ever'].eq(1) & ex['quid_years'].isna())] = np.nan
    ex['dose_group'] = dose
    return ex, cuts


_AMOUNT_MISSING = {'', 'nan', '[not available]', 'not available', 'missing', 'not applicable',
                   '[not applicable]', '[unknown]', 'unknown'}


def _amount(series):
    """Numeric amounts of a clinical-table column. Every entry that is not a
    number must be a known missing token; anything else stops the script
    instead of silently becoming missing."""
    txt = series.astype(str).str.strip()
    num = pd.to_numeric(txt, errors='coerce')
    odd = sorted(set(txt[num.isna()].str.lower()) - _AMOUNT_MISSING)
    if odd:
        raise ValueError(f'Unrecognised amount values in {series.name}: {odd}')
    return num.to_numpy(dtype=float)


def load_cohort_exposure(df, ex):
    """Betel quid, tobacco and alcohol amounts of every patient, for the
    panel e distributions: cohort, patient, chew_ever, smoke_ever, drink_ever,
    quid_years, pack_years, drinks_week.
      TW          exactly `ex` (load_tw_exposure).
      TCGA        pack-years as recorded; drinks per week = drinks per day x
                  days per week. Betel quid not recorded.
      Mutographs  pack-years as recorded; drinks per week = grams of ethanol
                  per week / ETHANOL_G_PER_DRINK. Betel quid not recorded.
    For TCGA and Mutographs the ever / never status is the one shown in panel
    d; never-users are 0, and an ever-user (or a patient of unknown status)
    with no recorded amount stays missing."""
    cols = ['cohort', 'patient', 'chew_ever', 'smoke_ever', 'drink_ever', 'quid_years', 'pack_years', 'drinks_week']
    status = df[['cohort', 'patient', 'ever_smoker', 'ever_drinker']].rename(
        columns={'ever_smoker': 'smoke_ever', 'ever_drinker': 'drink_ever'})
    if set(ex['patient']) != set(df.loc[df['cohort'] == 'TW', 'patient']):
        raise ValueError('TW exposure table and TW cohort table do not hold the same patients')

    def lookup(table, ids, name):
        if table.index.duplicated().any():
            raise ValueError(f'{name}: duplicated patient identifiers')
        absent = sorted(set(ids) - set(table.index))
        if absent:
            raise ValueError(f'{name}: {len(absent)} patients not found, e.g. {absent[:5]}')
        return table.loc[list(ids)]

    tcga = status[status['cohort'] == 'TCGA'].copy()
    cl = lookup(pd.read_csv(TCGA_CLINICAL_PATH, sep='\t', dtype=str).set_index('PATIENT_ID'),
                tcga['patient'], TCGA_CLINICAL_PATH.name)
    tcga['pack_years'] = _amount(cl['SMOKING_PACK_YEARS'])
    tcga['drinks_week'] = _amount(cl['DAILY_ALCOHOL']) * _amount(cl['ALCOHOL_CONSUMPTION_FREQUENCY'])

    def muto_table(path):
        d = pd.read_csv(path, dtype=str)
        return d.set_index(d['donor_id'].str.replace(r'[a-z]$', '', regex=True))

    muto = status[status['cohort'] == 'Mutographs'].copy()
    tob = lookup(muto_table(MUTO_TOBACCO_PATH), muto['patient'], MUTO_TOBACCO_PATH.name)
    alc = lookup(muto_table(MUTO_ALCOHOL_PATH), muto['patient'], MUTO_ALCOHOL_PATH.name)
    muto['pack_years'] = _amount(tob['cigpackyears'])
    muto['drinks_week'] = _amount(alc['alcqty']) / ETHANOL_G_PER_DRINK

    for part in (tcga, muto):
        part['chew_ever'], part['quid_years'] = np.nan, np.nan
        for col, _, _, ever in EXPOSURES[1:]:
            clash = int(((part[ever] == 0) & (part[col] > 0)).sum())
            if clash:
                print(f"WARNING [{part['cohort'].iloc[0]}]: {clash} never-users with a positive {col} (kept as recorded)")
            part.loc[(part[ever] == 0) & part[col].isna(), col] = 0.0
    out = pd.concat([ex.assign(cohort='TW')[cols], tcga[cols], muto[cols]], ignore_index=True)
    for col, _, _, ever in EXPOSURES:                # the legend splits zeros into never- and ever-users
        unknown = int(((out[col] == 0) & out[ever].isna()).sum())
        if unknown:
            print(f'WARNING: {unknown} patients with {col} = 0 and unknown ever / never status '
                  f'(counted with the ever-users in the legend)')

    print('\nPanel e amounts (patients: amount > 0 / 0 / missing):')
    for c in COHORT_NAMES:
        sub = out[out['cohort'] == c]
        print(f'  {c:<11}' + '   '.join(
            f"{col} {int((sub[col] > 0).sum())} / {int((sub[col] == 0).sum())} / {int(sub[col].isna().sum())}"
            for col, _, _, _ in EXPOSURES))
    return out


def spearman(ex, a, b):
    """Spearman correlation of two exposure columns over complete pairs."""
    d = ex[[a, b]].dropna()
    rho, pval = stats.spearmanr(d[a], d[b])
    return dict(rho=float(rho), p=float(pval), n=int(len(d)))


def report_stage_mapping(df):
    """Print raw -> harmonized stage crosstabs so any unexpected raw value
    (which would silently become NA) is visible in the console."""
    print('\nTumor stage harmonization (raw value -> stage used in the figure):')
    for c in COHORT_NAMES:
        sub = df[df['cohort'] == c]
        raw = sub['stage_raw'].astype(object).where(sub['stage_raw'].notna(), '<blank>')
        harm = sub['stage'].astype(object).where(sub['stage'].notna(), NA_KEY)
        tab = pd.crosstab(raw, harm)
        print(f'\n  [{c}] column = {STAGE_COLS.get(c)}')
        print('  ' + tab.to_string().replace('\n', '\n  '))
        unexpected = sorted({str(v) for v, h in zip(raw, harm)
                             if h == NA_KEY and str(v).strip().upper() not in STAGE_MISSING_TOKENS
                             and str(v) != '<blank>'})
        if unexpected:
            print(f'  WARNING: unrecognized stage values treated as NA: {unexpected}')


def site_counts(df):
    """Harmonized site x cohort table of tumor counts (panel b)."""
    tab = pd.DataFrame({c: df.loc[df['cohort'] == c, 'site'].value_counts() for c in COHORT_NAMES})
    return tab.reindex(list(SITE_MAP)).fillna(0).astype(int)


def report_site_mapping(df):
    """Print raw -> harmonized site crosstabs and the final panel-b table."""
    print('\nPrimary site harmonization (raw value -> site used in the figure):')
    for c in COHORT_NAMES:
        sub = df[df['cohort'] == c]
        raw = sub['site_raw'].astype(object).where(sub['site_raw'].notna(), '<blank>')
        if sub['site_code'].notna().any():                 # Mutographs: category title and ICD-10 code
            raw = raw.astype(str) + '  [' + sub['site_code'].fillna('no code') + ']'
        print(f'\n  [{c}] column = {SITE_COLS.get(c)}')
        for (r, site), n in sub.groupby([raw, 'site']).size().sort_values(ascending=False).items():
            print(f'    {n:4d}  {r!s:<50} -> {site}')
    counts = site_counts(df)
    for c in COHORT_NAMES:
        n_c = int((df['cohort'] == c).sum())
        if int(counts[c].sum()) != n_c:
            raise ValueError(f'[{c}] panel-b site counts sum to {int(counts[c].sum())}, expected {n_c}')
    tab = counts.astype(object)
    for c, site in SITE_NOT_RESOLVED:
        if tab.loc[site, c] != 0:
            print(f"  WARNING: {c} has {tab.loc[site, c]} '{site}' tumors but is listed in SITE_NOT_RESOLVED")
        tab.loc[site, c] = NA_KEY
    tab.loc['Total'] = [int((df['cohort'] == c).sum()) for c in COHORT_NAMES]
    print('\n  Panel b counts:')
    print('  ' + tab.to_string().replace('\n', '\n  '))
    # Compared with audit/site_summary.csv, when it sits next to the script.
    audit_path = SCRIPT_DIR / 'audit' / 'site_summary.csv'
    if audit_path.exists():
        audit = pd.read_csv(audit_path).set_index('Harmonised site')
        audit.index = audit.index.str.replace('/', ' / ', regex=False)
        diff = [(site, c, int(counts.loc[site, c]), int(audit.loc[site, c]))
                for site in SITE_MAP for c in COHORT_NAMES
                if site not in audit.index or int(counts.loc[site, c]) != int(audit.loc[site, c])]
        if diff:
            print(f'  WARNING: panel b differs from audit/site_summary.csv (site, cohort, figure, audit): {diff}')
        else:
            print('  Panel b counts match audit/site_summary.csv.')


def composition(series, order):
    """Fraction of patients in each category (+ NA), denominator = all patients."""
    n = len(series)
    if n == 0:
        return {NA_KEY: 1.0}
    fr = {k: float((series == k).sum()) / n for k in order}
    fr[NA_KEY] = float(series.isna().sum()) / n
    return fr


def write_summary_table(df, path, ex=None, cuts=None, amounts=None):
    """Long-format table of the numbers shown in panels a-e."""
    rows = []
    for c in COHORT_NAMES:
        sub = df[df['cohort'] == c]
        n_c = len(sub)
        for country, k in sub['country'].value_counts().items():
            rows.append((c, n_c, 'Recruitment country', COUNTRY_DISPLAY.get(country, country),
                         int(k), 100.0 * k / n_c))
        if sub['country'].isna().any():
            k = int(sub['country'].isna().sum())
            rows.append((c, n_c, 'Recruitment country', 'Not reported', k, 100.0 * k / n_c))
        for label, key, dec in (('Tumour coverage (x)', 'tumor_coverage', 1), ('Tumour purity', 'purity', 2)):
            txt, n_eval = median_iqr(sub[key], dec)
            rows.append((c, n_c, label, 'median [IQR]', txt.replace('\u2013', '-'), np.nan))
            rows.append((c, n_c, label, 'n evaluable', n_eval, 100.0 * n_eval / n_c))
        for site in SITE_MAP:
            label = f'{site} ({SITE_ICD_O3[site]})'
            if (c, site) in SITE_NOT_RESOLVED:
                rows.append((c, n_c, 'Primary site', label, NA_KEY, np.nan))
            else:
                k = int((sub['site'] == site).sum())
                rows.append((c, n_c, 'Primary site', label, k, 100.0 * k / n_c))
        for a in ANCESTRY_ORDER:
            k = int((sub['ancestry'] == a).sum())
            rows.append((c, n_c, 'Ancestry (assigned = largest ADMIXTURE component)', a, k, 100.0 * k / n_c))
        for a in ANCESTRY_ORDER:
            rows.append((c, n_c, 'Ancestry proportion (ADMIXTURE K = 4)', f'{a} mean',
                         f"{sub[f'prop_{a}'].mean():.3f}", np.nan))
        for spec in PANEL_D_VARIABLES:
            s = sub[spec['key']]
            for k in spec['order']:
                cnt = int((s == k).sum())
                rows.append((c, n_c, spec['title'], spec['labels'][k], cnt, 100.0 * cnt / n_c))
            cnt = int(s.isna().sum())
            rows.append((c, n_c, spec['title'], spec.get('na_label', NA_KEY), cnt, 100.0 * cnt / n_c))
        rows.append((c, n_c, 'Age (years)', 'median [IQR]',
                     median_iqr(sub['age'], 0)[0].replace('\u2013', '-'), np.nan))
    if ex is not None:                                # panel e (TW only)
        n_tw = len(ex)
        for col, title, _, ever in EXPOSURES:
            v = ex[col]
            var = f'{title} ({col})'
            for cat, k in (('recorded', v.notna().sum()), ('zero', (v == 0).sum()),
                           ('ever-user, amount missing', v.isna().sum())):
                rows.append(('TW', n_tw, var, cat, int(k), 100.0 * k / n_tw))
            txt, _ = median_iqr(v[v > 0], 1)
            rows.append(('TW', n_tw, var, 'median [IQR] among users', txt.replace('\u2013', '-'), np.nan))
        for i, (a, ta, _, _) in enumerate(EXPOSURES):
            for b, tb, _, _ in EXPOSURES[i + 1:]:
                r = spearman(ex, a, b)
                rows.append(('TW', n_tw, 'Spearman correlation', f'{ta} vs {tb}',
                             f"rho = {r['rho']:+.3f}, P = {r['p']:.3g}, n = {r['n']} pairs", np.nan))
        rows.append(('TW', n_tw, 'Betel quid dose group (Figure 6)', 'cut-offs (quid-years)',
                     f'{cuts[0]:.0f}, {cuts[1]:.0f}', np.nan))
        for g in DOSE_GROUPS:
            k = int((ex['dose_group'] == g).sum())
            rows.append(('TW', n_tw, 'Betel quid dose group (Figure 6)', g, k, 100.0 * k / n_tw))
    if amounts is not None:                           # panel e distributions, other cohorts
        for c in COHORT_NAMES:
            sub = amounts[amounts['cohort'] == c]
            for col, title, _, ever in EXPOSURES:
                v = sub[col]
                if c == 'TW' or not v.notna().any():
                    continue
                var = f'{title} ({col})'
                for cat, k in (('recorded', v.notna().sum()), ('zero', (v == 0).sum()),
                               ('zero, ever-user', ((v == 0) & (sub[ever] != 0)).sum()),
                               ('amount missing', v.isna().sum())):
                    rows.append((c, len(sub), var, cat, int(k), 100.0 * k / len(sub)))
                txt, _ = median_iqr(v[v > 0], 1)
                rows.append((c, len(sub), var, 'median [IQR] among users', txt.replace('\u2013', '-'), np.nan))
        rows.append(('Mutographs', int((amounts['cohort'] == 'Mutographs').sum()), 'Alcohol (drinks_week)',
                     'grams of ethanol per drink (conversion)', f'{ETHANOL_G_PER_DRINK:g}', np.nan))
    out = pd.DataFrame(rows, columns=['cohort', 'n_cohort', 'variable', 'category', 'n', 'percent'])
    out['percent'] = out['percent'].map(lambda v: '' if pd.isna(v) else f'{v:.1f}')
    out.to_csv(path, sep='\t', index=False)
    print(f'Saved to {path}')


def write_legend(df, ex, cuts, path, amounts):
    """Concise figure legend (plain text), written with every run so that its
    numbers always match the figure."""
    n = {c: int((df['cohort'] == c).sum()) for c in COHORT_NAMES}
    cohorts = ', '.join(f'{c} (n = {n[c]})' for c in COHORT_NAMES[:-1]) + f' and {COHORT_NAMES[-1]} (n = {n[COHORT_NAMES[-1]]})'
    # a: shared countries, South American recruits, unreported country, evaluable n
    per_country = df.dropna(subset=['country']).groupby('country')['cohort'].unique()
    shared = [f"{COUNTRY_DISPLAY.get(k, k)} contributed patients to both {' and '.join(sorted(v, key=COHORT_NAMES.index))}"
              for k, v in per_country.items() if len(v) > 1]
    region = df['country'].map(COUNTRY_REGION)
    facts = shared[:]
    for c in COHORT_NAMES:
        k = int(((df['cohort'] == c) & (region == 'South America')).sum())
        if 0 < k < n[c] and k > n[c] / 2:
            facts.append(f'{k} of {n[c]} {c} patients were recruited in South America')
    for c in COHORT_NAMES:
        k = int(((df['cohort'] == c) & df['country'].isna()).sum())
        if k:
            facts.append(f"country was not reported for {k} {c} patient{'s' if k > 1 else ''}")
    facts = '; '.join(facts)
    facts = (facts[0].upper() + facts[1:] + '. ') if facts else ''
    evaluable = int((df['tumor_coverage'].notna() & df['purity'].notna()).sum())
    eval_txt = ('both were evaluable in all tumours' if evaluable == len(df)
                else 'the number of evaluable tumours is given')
    unknown_txt = '; '.join(f"{c}, {int(((df['cohort'] == c) & (df['site'] == SITE_UNKNOWN)).sum())}" for c in COHORT_NAMES)
    # c: number of ADMIXTURE runs per cohort, when the proportions file records it
    runs_txt = ''
    adm = pd.read_csv(ADMIXTURE_PATH)
    if 'admixture_run' in adm.columns:
        multi = [f'{c} in {k} runs' for c, k in adm.groupby('cohort')['admixture_run'].nunique().items() if k > 1]
        runs_txt = f" ({'; '.join(multi)})" if multi else ''
    # e: correlation, missing amounts, dose groups
    r = spearman(ex, 'quid_years', 'pack_years')
    p_txt = 'P < 0.001' if r['p'] < 0.001 else f"P = {r['p']:.3f}"
    g = {k: int((ex['dose_group'] == k).sum()) for k in DOSE_GROUPS}
    # distributions: cohorts shown per exposure, and what the bars at 0 hold
    shown = {col: [c for c in COHORT_NAMES if amounts.loc[amounts['cohort'] == c, col].notna().any()]
             for col, _, _, _ in EXPOSURES}
    only = [f"{title.lower()} ({' and '.join(shown[col])} only)" if len(shown[col]) < len(COHORT_NAMES)
            else title.lower() for col, title, _, _ in EXPOSURES]
    mixed = []
    for col, title, _, ever in EXPOSURES:
        sub = amounts[amounts['cohort'].isin(shown[col])]
        if exposure_zero_label(sub, col, ever) == '0':
            parts = [f"{c}, {int(((sub['cohort'] == c) & (sub[col] == 0) & (sub[ever] == 0)).sum())} and "
                     f"{int(((sub['cohort'] == c) & (sub[col] == 0) & (sub[ever] != 0)).sum())}"
                     for c in shown[col]]
            mixed.append(f" For {title.lower()}, the bars at 0 hold never-users and ever-users recorded with "
                         f"an amount of 0 ({'; '.join(parts)}).")
    mixed_txt = ''.join(mixed)
    text = f"""{FIGURE_LABEL} | {FIGURE_TITLE}

a, Recruitment of the {cohorts} cohorts ({len(df)} patients). Shaded, countries of recruitment; circles, one per cohort and country (colour, cohort; area, number of patients; labels, country and number of patients). {facts}Inset, Europe. Below the map, recruitment region, tumour sequencing coverage and tumour purity of each cohort (points, tumours; circle and bar, median and IQR, also given as numbers); {eval_txt}.
b, Primary tumour site in five harmonised categories. Bars, percentage of the cohort; numbers, tumours. Mutographs sites follow the ICD-10 code of the tumour: cheek mucosa (C06.0) is counted with buccal mucosa and the retromolar area (C06.2) with other oral cavity. Unknown / unspecified, tumours recorded only as oral cavity or mouth, as vestibule of mouth or as multifocal ({unknown_txt}). Illustration adapted from Servier Medical Art (CC BY 3.0).
c, Genetic ancestry proportions (ADMIXTURE, K = 4, with 1000 Genomes reference individuals), one bar per patient. Ancestry was estimated separately for each cohort{runs_txt}. Within each cohort, patients are ordered by their largest component and then by its proportion.
d, Clinical and exposure characteristics as a percentage of all patients in each cohort (columns left to right, {', '.join(COHORT_NAMES)}). Hatched, not available. Betel quid chewing was recorded only in TW and is unknown for TCGA and Mutographs. Median age [IQR] in years is given under the age columns. Tumour stage, I-IV with sub-stages collapsed.
e, Tobacco, alcohol and betel quid exposure. Left, betel quid (quid-years: quids per day \u00d7 years of chewing) against tobacco (pack-years) in TW (n = {r['n']}); Spearman \u03c1 = {r['rho']:.2f}, {p_txt}. Dashed lines, cut-offs of the betel quid dose groups of Fig. 6 ({cuts[0]:.0f} and {cuts[1]:.0f} quid-years): never-chewers (n = {g['never']}) and low, mid and high tertiles of chewers (n = {g['low']}, {g['mid']}, {g['high']}). Right, distributions of {only[0]}, {only[1]} and {only[2]} by cohort, as a percentage of all patients in the cohort; numbers above bars, patients. Positive values are on a logarithmic scale; never-users are placed separately from it (never; shaded bands in the scatter plot, where the position of a point within a band is arbitrary), as are patients with no recorded amount (NA, hatched).{mixed_txt} Alcohol is drinks per week: in TCGA, drinks per day \u00d7 days per week; in Mutographs, grams of ethanol per week at {ETHANOL_G_PER_DRINK:g} g per drink.
"""
    Path(path).write_text(text, encoding='utf-8')
    print(f'Saved to {path}')


def text_color_for_bg(hex_color):
    """White text on dark fills, dark text on light fills (simple luminance check)."""
    r, g, b = mcolors.to_rgb(hex_color)
    luminance = 0.299 * r + 0.587 * g + 0.114 * b
    return 'white' if luminance < 0.6 else TEXT_DARK


def fit_text_box(ax, fig, x, y, candidates, x_left, x_right, y_bottom, y_top, pad_pt=1.0, **kw):
    """Draw the first of `candidates` that fits inside the data-space box
    [x_left, x_right] x [y_bottom, y_top] with `pad_pt` points of clearance.
    Returns the Text or None: labels that would overflow a segment are never
    drawn. The axes limits must already be set (the test uses ax.transData)."""
    renderer = fig.canvas.get_renderer()
    p = ax.transData.transform([(x_left, y_bottom), (x_right, y_top)])
    avail_w = (p[1, 0] - p[0, 0]) - 2 * pad_pt / 72.0 * fig.dpi
    avail_h = (p[1, 1] - p[0, 1]) - 2 * pad_pt / 72.0 * fig.dpi
    for s in candidates:
        t = ax.text(x, y, s, ha='center', va='center', **kw)
        bb = t.get_window_extent(renderer=renderer)
        if bb.width <= avail_w and bb.height <= avail_h:
            return t
        t.remove()
    return None


def draw_vstacked_bar(ax, fig, x, fracs, spec, width=0.76, label_size=11.7):
    """One vertical 100 %-stacked column at x. Category segments bottom-up in
    spec['order'], NA on top (white + hatch). Every segment is labelled with
    its percentage: inside the segment when the label fits, otherwise just
    right of the column, level with the segment (labels of neighbouring small
    segments are moved apart and joined to their segment by a hairline)."""
    bottom = 0.0
    outside = []                                    # (segment mid y, text, colour)
    for k in list(spec['order']) + [NA_KEY]:
        f = fracs.get(k, 0.0)
        if f <= 0:
            continue
        h = 100.0 * f
        pct = '<1' if h < 0.5 else f'{h:.0f}'          # the axis names the unit
        box = (x - width / 2, x + width / 2, bottom, bottom + h)
        if k == NA_KEY:
            # Same visible size as a coloured segment: those have a 1.2 pt white
            # outline (visible fill 0.6 pt smaller on every side), whereas the
            # 0.6 pt outline of this box would add 0.3 pt. So inset it 0.9 pt.
            (xa, ya), (xb, yb) = ax.transData.inverted().transform(
                [(0.0, 0.0), (fig.dpi / 72.0, fig.dpi / 72.0)])
            dx, dy = 0.9 * (xb - xa), min(0.9 * (yb - ya), 0.25 * h)
            ax.bar(x, h - 2 * dy, bottom=bottom + dy, width=width - 2 * dx, facecolor=NA_FACE,
                   edgecolor=NA_EDGE, hatch=NA_HATCH, linewidth=0.6, zorder=2)
            na_label = spec.get('na_label', NA_KEY)
            kw = dict(fontsize=label_size, color=TEXT_MUTED, zorder=4,
                      bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.9))
            if f >= 0.999:                           # whole column missing: say why, not '100%'
                drawn = (fit_text_box(ax, fig, x, bottom + h / 2, [na_label], *box, **kw)
                         or fit_text_box(ax, fig, x, bottom + h / 2, [na_label], *box, rotation=90, **kw))
            else:
                drawn = fit_text_box(ax, fig, x, bottom + h / 2, [pct], *box, **kw)
            if drawn is None:
                outside.append((bottom + h / 2, pct, TEXT_MUTED))
        else:
            color = spec['colors'][k]
            ax.bar(x, h, bottom=bottom, width=width, color=color, edgecolor='white',
                   linewidth=1.2, zorder=2)
            if fit_text_box(ax, fig, x, bottom + h / 2, [pct], *box, fontsize=label_size,
                            color=text_color_for_bg(color), zorder=3) is None:
                outside.append((bottom + h / 2, pct, TEXT_DARK))
        bottom += h
    if not outside or os.environ.get('OSCC_NO_PANEL_LETTERS') == '1':
        return
    # Outside labels: keep them at least one line apart and inside 0-100.
    small = label_size
    y0, y1 = ax.transData.transform([(0, 0), (0, 100)])[:, 1]
    sep = 1.15 * small / 72.0 * fig.dpi * 100.0 / (y1 - y0)       # one line, in y data units
    ys = [m for m, _, _ in outside]
    for i in range(1, len(ys)):
        ys[i] = max(ys[i], ys[i - 1] + sep)
    ys[-1] = min(ys[-1], 100.0 - sep / 3)
    for i in range(len(ys) - 2, -1, -1):
        ys[i] = min(ys[i], ys[i + 1] - sep)
    edge = x + width / 2
    for (mid, text, color), y in zip(outside, ys):
        if abs(y - mid) > 0.25 * sep:
            ax.plot([edge, edge + 0.05], [mid, y], color='#8C8C8C', lw=0.5, zorder=3,
                    solid_capstyle='round')
        ax.text(edge + 0.06, y, text, ha='left', va='center', fontsize=small, color=color, zorder=4)


def draw_ancestry_bars(fig, df, x0, width, y0, height, gap):
    """Panel c: per-patient ADMIXTURE proportion bars, one block (axes) per
    cohort. Block width is proportional to the cohort's n, so every patient
    is one bar of the same width in all three blocks. Patients are ordered
    the same way in every block: by assigned ancestry (ANCESTRY_ORDER), then
    by decreasing proportion of that component. Components are stacked in
    ANCESTRY_ORDER. x0, width, y0, height, gap in figure fraction.
    Returns {cohort: (x centre, half width)} for the labels under the blocks."""
    n = {c: int((df['cohort'] == c).sum()) for c in COHORT_NAMES}
    per_patient = (width - gap * (len(COHORT_NAMES) - 1)) / sum(n.values())
    rank = {a: i for i, a in enumerate(ANCESTRY_ORDER)}
    centres, x = {}, x0
    for i, c in enumerate(COHORT_NAMES):
        sub = df[df['cohort'] == c].copy()
        sub['_rank'] = sub['ancestry'].map(rank)
        sub['_own'] = [row[f'prop_{row["ancestry"]}'] for _, row in sub.iterrows()]
        sub = sub.sort_values(['_rank', '_own'], ascending=[True, False], kind='mergesort')
        w = n[c] * per_patient
        ax = fig.add_axes([x, y0, w, height])
        edges = np.arange(n[c] + 1)
        bottom = np.zeros(n[c])
        for a in ANCESTRY_ORDER:                    # one filled step polygon per component
            top = bottom + sub[f'prop_{a}'].to_numpy()
            ax.fill_between(edges, np.append(bottom, bottom[-1]), np.append(top, top[-1]), step='post',
                            facecolor=ANCESTRY_COLORS[a], edgecolor=ANCESTRY_COLORS[a], linewidth=0.15)
            bottom = top
        ax.set_xlim(0, n[c]); ax.set_ylim(0, 1)
        ax.set_xticks([])
        for side in ('top', 'right', 'bottom'):
            ax.spines[side].set_visible(False)
        if i == 0:
            ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
            ax.set_yticklabels(['0', '0.25', '0.5', '0.75', '1'])
            ax.tick_params(axis='y', labelsize=11.7, length=2.5, width=0.7, colors='#444444', pad=2)
            ax.spines['left'].set_color('#8C8C8C'); ax.spines['left'].set_linewidth(0.8)
            ax.set_ylabel('Ancestry proportion', fontsize=11.8, color=TEXT_DARK, labelpad=4)
        else:
            ax.set_yticks([])
            ax.spines['left'].set_visible(False)
        centres[c] = (x + w / 2, w / 2)
        x += w + gap
    return centres


# ---- Panel e helpers --------------------------------------------------------
# Exposure axes are log10 for positive values, with two separate positions to
# the left of / below the scale: one for zero and one for missing. Zero is
# therefore shown on the plot, and never confused with missing or lost on a
# log axis. These two positions are categories, not numbers: they carry no
# tick mark, the axis line is broken between them and the log scale, and the
# zero position is labelled 'never' whenever every zero is a never-user.

def exposure_scale(values):
    """Axis description for one exposure: log10 range of the positive values
    rounded outwards to the bin grid, bin edges, and the 'zero' / 'NA' positions."""
    pos = values[values > 0]
    k = EXPOSURE_BINS_PER_DECADE
    lo = np.floor(np.log10(pos.min()) * k + 1e-6) / k
    hi = np.ceil(np.log10(pos.max()) * k - 1e-6) / k
    # rounded: an edge at a whole decade must be exactly that decade (not 1.0000000000000002),
    # so that a value on an edge (1, 10, 100) always falls in the bin above it
    return dict(lo=lo, hi=hi, zero=lo - 0.55, na=lo - 1.15,
                edges=np.round(lo + np.arange(int(round((hi - lo) * k)) + 1) / k, 9))


def exposure_positions(values, scale, rng=None, jitter=0.0):
    """Axis position of each value: log10 for positive values, scale['zero']
    for 0 (optionally jittered inside the zero band), NaN for missing."""
    v = values.to_numpy(dtype=float)
    out = np.full(len(v), np.nan)
    out[v > 0] = np.log10(v[v > 0])
    zero = v == 0
    out[zero] = scale['zero'] + (rng.uniform(-jitter, jitter, int(zero.sum())) if rng is not None else 0.0)
    return out


def exposure_zero_label(ex, col, ever):
    """Label of the zero position of one exposure: 'never' if every patient
    with amount 0 is a never-user, otherwise '0' (alcohol in TW and TCGA:
    some ever-drinkers are recorded as 0 drinks per week)."""
    zeros = ex.loc[ex[col] == 0, ever]
    return 'never' if len(zeros) and bool((zeros == 0).all()) else '0'


def exposure_ticks(scale, with_na=False, zero_label='0'):
    """Tick positions and labels: [NA,] zero, then the decades. Also returns
    how many leading ticks are category positions (NA / zero)."""
    decades = np.arange(np.ceil(scale['lo'] - 1e-9), np.floor(scale['hi'] + 1e-9) + 1)
    ticks = ([scale['na']] if with_na else []) + [scale['zero']] + list(decades)
    labels = ([NA_KEY] if with_na else []) + [zero_label] + [f'{10.0 ** d:g}' for d in decades]
    return ticks, labels, (2 if with_na else 1)


def set_exposure_ticks(axis, scale, with_na=False, zero_label='0'):
    """Apply exposure_ticks to one axis and hide the tick marks of the
    category positions, so that they do not read as points on the scale."""
    ticks, labels, n_cat = exposure_ticks(scale, with_na, zero_label)
    axis.set_ticks(ticks); axis.set_ticklabels(labels)
    for t in axis.get_major_ticks()[:n_cat]:
        t.tick1line.set_visible(False)


def draw_axis_break(ax, pos, axis='x', gap=1.7, size=5.5, color='#8C8C8C'):
    """Axis-break mark at data position `pos` on the bottom ('x') or left ('y')
    spine: two slashes `gap` points either side of `pos`, with the spine
    blanked out between them."""
    if axis == 'x':
        base, xy = ax.get_xaxis_transform(), ([pos], [0.0])
        shift = lambda d: (d / 72.0, 0.0)                       # noqa: E731
        slash, blank = [(-0.45, -1.0), (0.45, 1.0)], [(-1.0, 0.0), (1.0, 0.0)]
    else:
        base, xy = ax.get_yaxis_transform(), ([0.0], [pos])
        shift = lambda d: (0.0, d / 72.0)                       # noqa: E731
        slash, blank = [(-1.0, -0.45), (1.0, 0.45)], [(0.0, -1.0), (0.0, 1.0)]
    ax.plot(*xy, marker=blank, markersize=2 * gap, mew=2.2, mec='white', ls='none',
            transform=base, clip_on=False, zorder=6)
    for d in (-gap, gap):
        tr = base + mtransforms.ScaledTranslation(*shift(d), ax.figure.dpi_scale_trans)
        ax.plot(*xy, marker=slash, markersize=size, mew=0.8, mec=color, ls='none',
                transform=tr, clip_on=False, zorder=7)


def draw_exposure_scatter(ax, ex, cuts, sx, sy, color, zero_labels=('0', '0')):
    """Panel e, left: quid-years (x) against pack-years (y) for the patients
    with both values. Shaded bands hold the zeros (jittered inside the band,
    so the position within a band carries no information); dashed lines are
    the Figure 6 dose-group cut-offs, with the group names and sizes written
    along the top. `zero_labels`: label of the zero band on the x and y axis."""
    rng = np.random.default_rng(EXPOSURE_JITTER_SEED)
    d = ex[['quid_years', 'pack_years']].dropna()
    px = exposure_positions(d['quid_years'], sx, rng, jitter=0.17)
    py = exposure_positions(d['pack_years'], sy, rng, jitter=0.17)
    head = 0.88                                     # room above the data for the group labels
    xlim = (sx['zero'] - 0.40, sx['hi'] + 0.10)
    ylim = (sy['zero'] - 0.40, sy['hi'] + head)
    band = '#F0F0F0'
    ax.axvspan(xlim[0], sx['lo'] - 0.25, color=band, lw=0, zorder=0)
    ax.axhspan(ylim[0], sy['lo'] - 0.25, color=band, lw=0, zorder=0)
    log_cuts = [np.log10(c) for c in cuts]
    for c in log_cuts:
        ax.plot([c, c], [ylim[0], ylim[1] - head + 0.10], color='#7A7A7A', lw=0.8, ls=(0, (3, 3)), zorder=1)   # ends under the group names
    ax.scatter(px, py, s=24, facecolor=color, edgecolor='white', linewidth=0.4, alpha=0.9, zorder=3)
    centres = [sx['zero'], (sx['lo'] + log_cuts[0]) / 2, (log_cuts[0] + log_cuts[1]) / 2,
               (log_cuts[1] + sx['hi']) / 2]
    for g, cx in zip(DOSE_GROUPS, centres):
        ax.text(cx, ylim[1] - 0.06, f"{g}\nn = {int((ex['dose_group'] == g).sum())}", ha='center',
                va='top', fontsize=11.7, color=TEXT_MUTED, linespacing=1.05, zorder=4)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim)
    ax.tick_params(labelsize=11.7, length=2.5, width=0.7, colors='#444444', pad=2)
    for which, axis, sc, lab in (('x', ax.xaxis, sx, zero_labels[0]), ('y', ax.yaxis, sy, zero_labels[1])):
        set_exposure_ticks(axis, sc, zero_label=lab)
        draw_axis_break(ax, sc['lo'] - 0.125, which)       # between the zero band and the log scale
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color('#8C8C8C'); ax.spines[side].set_linewidth(0.8)
    return len(d)


def draw_exposure_hist(ax, values, scale, cuts=None, zero_label='0'):
    """Panel e, right: distribution of one exposure in each cohort of `values`
    ({cohort: amounts}), overlaid in the cohort colours as a percentage of all
    patients of the cohort. Positive values in equal log10 bins (outline over
    a transparent fill); zero (labelled `zero_label`) and missing (hatched) as
    bars to the left, side by side for the cohorts, each with its number of
    patients printed (a count of 0 is printed too) and separated from the log
    scale by an axis break. `cuts` (quid-years only): the Figure 6 dose-group
    cut-offs, drawn as dashed lines labelled with their value. Returns the
    tallest bar (%)."""
    cohorts = list(values)
    k = len(cohorts)
    edges = scale['edges']
    if k == 1:
        u, bw, slot = 1.0, 0.42, dict(scale, zero=scale['lo'] - 0.60, na=scale['lo'] - 1.40)
    else:
        # zero / NA positions hold k bars: keep them the same physical size in
        # every panel by scaling with the length of the log axis
        u = max(1.0, (scale['hi'] - scale['lo']) / 2.7)
        bw = 0.31 * u
        slot = dict(scale, zero=scale['lo'] - 0.80 * u, na=scale['lo'] - 2.00 * u)
    offsets = (np.arange(k) - (k - 1) / 2.0) * (bw + 0.03 * u)
    tallest = 0.0
    for i, c in enumerate(cohorts):
        v, color = values[c], COHORT_COLORS[c]
        fill = mcolors.to_rgba(color, HIST_FILL_ALPHA)
        pos = v[v > 0]
        # clip: a value within rounding error of the outer bin edges stays in the end bin
        logs = np.clip(np.log10(pos), edges[0], edges[-1])
        counts, _ = np.histogram(logs, bins=edges)
        if int(counts.sum()) != len(pos):
            raise ValueError(f'{c}: {len(pos) - int(counts.sum())} positive values fell outside the histogram bins')
        pct = 100.0 * counts / len(v)
        ax.stairs(pct, edges, fill=True, facecolor=fill, edgecolor='none', linewidth=0, zorder=2)
        # outline only where the cohort has patients, so that empty bins do not
        # draw a coloured line along the axis
        ax.stairs(np.where(counts > 0, pct, np.nan), edges, color=color, linewidth=1.5, zorder=3 + 0.1 * i)
        n_zero, n_na = int((v == 0).sum()), int(v.isna().sum())
        for pos_x, cnt, style in (
                (slot['zero'], n_zero, dict(facecolor=fill, edgecolor=color, linewidth=1.3)),
                (slot['na'], n_na, dict(facecolor=NA_FACE, edgecolor=color, hatch=NA_HATCH, linewidth=0.9))):
            h = 100.0 * cnt / len(v)
            if cnt:
                ax.bar(pos_x + offsets[i], h, width=bw, zorder=2, **style)
            ax.annotate(f'{cnt}', (pos_x + offsets[i], h), xytext=(0, 2), textcoords='offset points',
                        ha='center', va='bottom', fontsize=11.7,
                        color=TEXT_DARK if k == 1 else color)
            tallest = max(tallest, h)
        tallest = max(tallest, float(pct.max()) if len(pct) else 0.0)
    # dose-group cut-offs: dashed line with its value just above the axes
    # (first value to the left of its line, the others to the right, so two
    # neighbouring labels do not collide)
    for i, c in enumerate(cuts or []):
        ax.axvline(np.log10(c), color='#7A7A7A', lw=0.8, ls=(0, (3, 3)), zorder=4)
        ax.annotate(f'{c:.0f}', (np.log10(c), 1.0), xycoords=('data', 'axes fraction'),
                    xytext=(-1.5 if i == 0 else 1.5, 2), textcoords='offset points',
                    ha='right' if i == 0 else 'left', va='bottom', fontsize=11.7, color=TEXT_MUTED)
    ax.set_xlim(slot['na'] - (k * bw + (k - 1) * 0.03 * u) / 2.0 - 0.19 * u, scale['hi'] + 0.10)
    ax.tick_params(labelsize=11.7, length=2.5, width=0.7, colors='#444444', pad=2)
    set_exposure_ticks(ax.xaxis, slot, with_na=True, zero_label=zero_label)
    ax.figure.canvas.draw()                 # overlapping tick labels are hidden
    kept_from = None
    for tick_label in reversed(ax.get_xticklabels()):
        box = tick_label.get_window_extent()
        if not tick_label.get_text():
            continue
        if kept_from is not None and box.x1 > kept_from - 0.25 * tick_label.get_fontsize():
            tick_label.set_visible(False)
        else:
            kept_from = box.x0
    draw_axis_break(ax, scale['lo'] - 0.17 * u, 'x')        # between the zero bars and the log scale
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color('#8C8C8C'); ax.spines[side].set_linewidth(0.8)
    return tallest


_SVG_CMD_RE = re.compile(r'[\s,]*([MmLlHhVvCcSsQqTtAaZz])')
_SVG_NUM_RE = re.compile(r'[\s,]*([-+]?(?:\d*\.\d+|\d+\.?)(?:[eE][-+]?\d+)?)')
_SVG_FLAG_RE = re.compile(r'[\s,]*([01])')        # arc flags may be packed without separators
_SVG_ARGS = {'M': 2, 'L': 2, 'H': 1, 'V': 1, 'C': 6, 'S': 4, 'Q': 4, 'T': 2, 'A': 7, 'Z': 0}


def _svg_arc_points(p0, rx, ry, phi_deg, large, sweep, p1, n=16):
    """Points along an SVG elliptical arc p0 -> p1 (endpoint parameterization,
    SVG 1.1 appendix F.6), excluding p0. Degenerate arcs become a straight line."""
    (x0, y0), (x1, y1) = p0, p1
    rx, ry = abs(rx), abs(ry)
    if rx == 0 or ry == 0 or (x0 == x1 and y0 == y1):
        return [p1]
    phi = np.deg2rad(phi_deg)
    c, s = np.cos(phi), np.sin(phi)
    dx, dy = (x0 - x1) / 2.0, (y0 - y1) / 2.0
    xp, yp = c * dx + s * dy, -s * dx + c * dy
    lam = (xp / rx) ** 2 + (yp / ry) ** 2
    if lam > 1:                                   # radii too small: scale up
        rx, ry = rx * np.sqrt(lam), ry * np.sqrt(lam)
    num = (rx * ry) ** 2 - (rx * yp) ** 2 - (ry * xp) ** 2
    den = (rx * yp) ** 2 + (ry * xp) ** 2
    k = np.sqrt(max(num / den, 0.0)) * (-1 if bool(large) == bool(sweep) else 1)
    cxp, cyp = k * rx * yp / ry, -k * ry * xp / rx
    cx, cy = c * cxp - s * cyp + (x0 + x1) / 2.0, s * cxp + c * cyp + (y0 + y1) / 2.0
    t0 = np.arctan2((yp - cyp) / ry, (xp - cxp) / rx)
    t1 = np.arctan2((-yp - cyp) / ry, (-xp - cxp) / rx)
    dt = (t1 - t0) % (2 * np.pi)
    if not sweep:
        dt -= 2 * np.pi
    ts = t0 + dt * np.arange(1, n + 1) / n
    pts = [(cx + rx * np.cos(t) * c - ry * np.sin(t) * s, cy + rx * np.cos(t) * s + ry * np.sin(t) * c)
           for t in ts]
    pts[-1] = p1
    return pts


def svg_path_to_mpl(d):
    """Convert an SVG path 'd' string to a matplotlib Path (SVG coordinates,
    y pointing down). Supports M L H V C S Q T A Z, absolute and relative,
    including implicit command repetition and minified number packing."""
    verts, codes = [], []
    cur = start = (0.0, 0.0)
    prev_cmd, prev_ctrl = None, None
    pos, cmd = 0, None
    while True:
        m = _SVG_CMD_RE.match(d, pos)
        if m:
            cmd, pos = m.group(1), m.end()
        elif not d[pos:].strip(' ,\t\r\n'):
            break                                  # end of path data
        elif cmd is None or cmd in 'Zz':
            raise ValueError(f'Malformed SVG path data at offset {pos}')
        elif cmd in 'Mm':                          # extra coordinate pairs after M are L
            cmd = 'L' if cmd == 'M' else 'l'
        up = cmd.upper()
        a = []
        for j in range(_SVG_ARGS[up]):
            m = (_SVG_FLAG_RE if up == 'A' and j in (3, 4) else _SVG_NUM_RE).match(d, pos)
            if not m:
                raise ValueError(f'Malformed SVG path data at offset {pos}')
            a.append(float(m.group(1)))
            pos = m.end()
        rel = cmd.islower()
        ox, oy = cur if rel else (0.0, 0.0)
        ctrl = None
        if up == 'Z':
            verts.append(start); codes.append(MplPath.CLOSEPOLY)
            cur = start
        elif up == 'M':
            cur = start = (a[0] + ox, a[1] + oy)
            verts.append(cur); codes.append(MplPath.MOVETO)
        elif up in 'LHV':
            if up == 'L':
                cur = (a[0] + ox, a[1] + oy)
            elif up == 'H':
                cur = (a[0] + ox, cur[1])
            else:
                cur = (cur[0], a[0] + oy)
            verts.append(cur); codes.append(MplPath.LINETO)
        elif up in 'CS':
            if up == 'C':
                c1 = (a[0] + ox, a[1] + oy)
                rest = a[2:]
            else:                                  # smooth: reflect previous 2nd control point
                c1 = (2 * cur[0] - prev_ctrl[0], 2 * cur[1] - prev_ctrl[1]) \
                    if prev_cmd in ('C', 'S') else cur
                rest = a
            c2 = (rest[0] + ox, rest[1] + oy)
            end = (rest[2] + ox, rest[3] + oy)
            verts += [c1, c2, end]; codes += [MplPath.CURVE4] * 3
            ctrl, cur = c2, end
        elif up in 'QT':
            if up == 'Q':
                c1 = (a[0] + ox, a[1] + oy)
                rest = a[2:]
            else:
                c1 = (2 * cur[0] - prev_ctrl[0], 2 * cur[1] - prev_ctrl[1]) \
                    if prev_cmd in ('Q', 'T') else cur
                rest = a
            end = (rest[0] + ox, rest[1] + oy)
            verts += [c1, end]; codes += [MplPath.CURVE3] * 2
            ctrl, cur = c1, end
        elif up == 'A':
            end = (a[5] + ox, a[6] + oy)
            for p in _svg_arc_points(cur, a[0], a[1], a[2], a[3], a[4], end):
                verts.append(p); codes.append(MplPath.LINETO)
            cur = end
        prev_cmd, prev_ctrl = up, ctrl
    if not verts:
        return MplPath(np.empty((0, 2)))
    return MplPath(np.array(verts, float), codes)


def ensure_mouth_svg():
    """Return the path of the cached mouth SVG, downloading it on first use."""
    import os, urllib.request
    if not os.path.exists(MOUTH_SVG_PATH):
        tmp = str(MOUTH_SVG_PATH) + '.part'            # never leave a half-written cache file
        urllib.request.urlretrieve(MOUTH_SVG_URL, tmp)
        os.replace(tmp, MOUTH_SVG_PATH)
    return MOUTH_SVG_PATH


def _svg_color(value, default):
    """SVG paint -> matplotlib colour ('none' stays 'none'; '#abc' -> '#aabbcc')."""
    v = (value if value is not None else default).strip().lower()
    if re.fullmatch(r'#[0-9a-f]{3}', v):
        v = '#' + ''.join(ch * 2 for ch in v[1:])
    return v


_SVG_CAP = {'butt': 'butt', 'round': 'round', 'square': 'projecting'}


def load_mouth_layers(svg_path):
    """Parse the mouth SVG into a paint-ordered list of dicts (path, fill,
    stroke, stroke width in SVG units, cap, join). Text labels are ignored
    and the label arrows (MOUTH_SVG_SKIP_FILLS) are dropped. The file uses
    only flat <path> elements - no groups, transforms or gradients - which
    is all this reader supports; anything else raises."""
    root = ET.parse(svg_path).getroot()
    ns = '{http://www.w3.org/2000/svg}'
    unsupported = sorted({el.tag.replace(ns, '') for el in root.iter()}
                         - {'svg', 'path', 'text', 'tspan', 'title', 'desc', 'metadata'})
    if unsupported:
        raise ValueError(f'{svg_path}: unsupported SVG elements {unsupported}')
    layers = []
    for el in root.iter(ns + 'path'):
        if el.get('transform') or el.get('style'):
            raise ValueError(f'{svg_path}: path transforms / inline styles are not supported')
        fill = _svg_color(el.get('fill'), '#000000')          # SVG default fill is black
        if fill in MOUTH_SVG_SKIP_FILLS:
            continue
        path = svg_path_to_mpl(el.get('d', ''))
        if len(path.vertices) == 0:
            continue
        layers.append(dict(
            path=path,
            fill=fill,
            stroke=_svg_color(el.get('stroke'), 'none'),
            stroke_width=float(el.get('stroke-width', 1.0)),
            cap=_SVG_CAP[el.get('stroke-linecap', 'butt')],
            join=el.get('stroke-linejoin', 'miter'),
        ))
    if not layers:
        raise ValueError(f'{svg_path}: no drawable paths found')
    return layers


def _restyle_mouth_color(color, is_stroke=False):
    """Apply the MOUTH_* colour treatment to one SVG paint value."""
    if color == 'none':
        return color
    r, g, b = mcolors.to_rgb(color)
    if is_stroke and MOUTH_OUTLINE_COLOR and max(r, g, b) < 0.45:      # black / dark-grey outline
        return MOUTH_OUTLINE_COLOR
    h, l, s_ = colorsys.rgb_to_hls(r, g, b)
    if s_ < 0.22 or 0.25 < h < 0.75:
        # Neutral (white / grey) or bluish tooth shading: keep, apart from the ivory tint.
        rgb = np.array([r, g, b])
        if MOUTH_NEUTRAL_TINT_AMOUNT:
            tint = np.array(mcolors.to_rgb(MOUTH_NEUTRAL_TINT))
            rgb = rgb * (1.0 - MOUTH_NEUTRAL_TINT_AMOUNT) + tint * MOUTH_NEUTRAL_TINT_AMOUNT
        return mcolors.to_hex(np.clip(rgb, 0.0, 1.0))
    # Pink / red tissue: pull the hue towards the target, then saturation, tone, lightening.
    d = ((h * 360.0 - MOUTH_HUE_TARGET + 180.0) % 360.0) - 180.0      # signed degrees from target
    h = ((MOUTH_HUE_TARGET + d * (1.0 - MOUTH_HUE_PULL)) % 360.0) / 360.0
    rgb = np.array(colorsys.hls_to_rgb(h, l ** MOUTH_TONE_GAMMA, min(s_ * MOUTH_SATURATION, 1.0)))
    return mcolors.to_hex(np.clip(rgb * (1.0 - MOUTH_LIGHTEN) + MOUTH_LIGHTEN, 0.0, 1.0))


def draw_mouth(ax, layers, cx, cy, height, pt_per_unit, zorder=2):
    """Draw the mouth illustration centred on (cx, cy), `height` axis units
    tall (aspect preserved, SVG y axis flipped). `pt_per_unit` = points per
    axis unit, used to scale the SVG stroke widths. Returns {site: (x, y)}
    leader-line anchors in axis coordinates."""
    lo = np.min([L['path'].vertices.min(axis=0) for L in layers], axis=0)
    hi = np.max([L['path'].vertices.max(axis=0) for L in layers], axis=0)
    mid = (lo + hi) / 2.0
    k = height / (hi[1] - lo[1])                               # axis units per SVG unit

    def to_axes(xy):
        return (np.asarray(xy, float) - mid) * (k, -k) + (cx, cy)

    for i, L in enumerate(layers):
        ax.add_patch(PathPatch(
            MplPath(to_axes(L['path'].vertices), L['path'].codes),
            facecolor=_restyle_mouth_color(L['fill']),
            edgecolor=_restyle_mouth_color(L['stroke'], is_stroke=True),
            linewidth=L['stroke_width'] * MOUTH_OUTLINE_SCALE * k * pt_per_unit,
            capstyle=L['cap'], joinstyle=L['join'], zorder=zorder + 1e-4 * i))
    return {site: tuple(to_axes(xy)) for site, xy in MOUTH_ANCHORS_SVG.items()}


def draw_site_panel(fig, df, x0, x1, y_top):
    """Panel b: mouth illustration + one callout per harmonised primary site.

    The panel is laid out on an 89 x 74 unit canvas (x0..x1 wide in figure
    fraction, hanging from y_top, aspect locked) so every position below is
    in those units. Each callout = site name (+ an optional line saying what
    the category contains), one bar per cohort (bar length = % of the cohort,
    number = tumour count) and thin leader lines from the site name to the
    site(s) on the mouth. The cohort colour key sits centred below.
    Returns the axes."""
    W, H = 89.0, 74.0
    fig_w, fig_h = fig.get_size_inches()
    h = (x1 - x0) * fig_w * (H / W) / fig_h
    ax = fig.add_axes([x0, y_top - h, x1 - x0, h])
    ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect('equal'); ax.axis('off')

    tab = site_counts(df)
    totals = {c: int((df['cohort'] == c).sum()) for c in COHORT_NAMES}
    BAR_H, BAR_STEP, UNITS_PER_PCT = 1.45, 2.15, 14.0 / 50.0  # 14 units = 50 % of a cohort
    LEFT_X, RIGHT_X = 0.3, 69.0
    TITLE_FS, SUB_FS, NUM_FS, KEY_FS = 11.0, 10.7, 10.7, 10.8
    LEADER_COLOR, LEADER_LW, LEADER_GAP = '#4D4D4D', 0.5, 1.0
    renderer = fig.canvas.get_renderer()
    to_data = ax.transData.inverted()

    pt_per_unit = (x1 - x0) * fig_w * 72.0 / W                 # points per layout unit
    anchors = draw_mouth(ax, load_mouth_layers(ensure_mouth_svg()), cx=W / 2 + 1.0, cy=40.0,
                         height=60.0, pt_per_unit=pt_per_unit)
    missing = sorted({a for names in SITE_LEADERS.values() for a in names} - set(anchors))
    if missing:
        raise ValueError(f'No MOUTH_ANCHORS_SVG entry for {missing}')

    def callout(site, x, yc, side):
        # Site name in regular weight (bold is kept for panel letters / titles);
        # an optional muted line under it says what the category contains.
        y_text = yc + 3.0
        sub = SITE_SUBTITLE.get(site)
        if sub:
            ax.text(x, y_text, sub, fontsize=SUB_FS, color=TEXT_MUTED, ha='left', va='bottom',
                    linespacing=1.1)
            y_text += (sub.count('\n') + 1) * 1.2 * SUB_FS / pt_per_unit + 0.3
        title = ax.text(x, y_text, SITE_TITLE.get(site, site), fontsize=TITLE_FS, color=TEXT_DARK,
                        ha='left', va='bottom', linespacing=1.1)
        for i, c in enumerate(COHORT_NAMES):
            y = yc + 1.4 - i * BAR_STEP
            if (c, site) in SITE_NOT_RESOLVED:
                ax.add_patch(Rectangle((x, y - BAR_H / 2), 2.2, BAR_H, facecolor='none',
                                       edgecolor=COHORT_COLORS[c], linewidth=0.4, hatch='//////'))
                ax.text(x + 2.9, y, NA_KEY, fontsize=NUM_FS, color='#8A8A8A', va='center_baseline')
                continue
            n = int(tab.loc[site, c])
            w = 0.0
            if n > 0:                                 # a zero count gets its number but no bar
                w = max(100.0 * n / totals[c] * UNITS_PER_PCT, 0.15)
                ax.add_patch(Rectangle((x, y - BAR_H / 2), w, BAR_H, facecolor=COHORT_COLORS[c],
                                       edgecolor='none'))
            ax.text(x + w + 0.7, y, f'{n}', fontsize=NUM_FS, color=TEXT_DARK, va='center_baseline')
        # Straight hairlines from the site name to its anchor(s): they leave the
        # right end of the name (left column) or the left end (right column).
        # A category without an anatomical location has no leader line.
        (tx0, ty0), (tx1, ty1) = to_data.transform(title.get_window_extent(renderer=renderer))
        lx = tx0 - LEADER_GAP if side == 'R' else tx1 + LEADER_GAP
        for name in SITE_LEADERS.get(site, []):
            ax_, ay_ = anchors[name]
            ax.plot([lx, ax_], [(ty0 + ty1) / 2, ay_], color=LEADER_COLOR, lw=LEADER_LW,
                    solid_capstyle='round', zorder=6)
            ax.plot(ax_, ay_, 'o', ms=2.8, mfc=LEADER_COLOR, mec='white', mew=0.5, zorder=7)

    LEFT_Y, RIGHT_Y = [60.0, 18.0], [60.0, 35.0, 14.0]           # callout centres
    if (sorted(SITE_CALLOUTS_LEFT + SITE_CALLOUTS_RIGHT) != sorted(SITE_MAP)
            or len(SITE_CALLOUTS_LEFT) > len(LEFT_Y) or len(SITE_CALLOUTS_RIGHT) > len(RIGHT_Y)):
        raise ValueError('SITE_CALLOUTS_LEFT/RIGHT must list every SITE_MAP site exactly once '
                         f'(at most {len(LEFT_Y)} left, {len(RIGHT_Y)} right)')
    for site, yc in zip(SITE_CALLOUTS_LEFT, LEFT_Y):
        callout(site, LEFT_X, yc, 'L')
    for site, yc in zip(SITE_CALLOUTS_RIGHT, RIGHT_Y):
        callout(site, RIGHT_X, yc, 'R')

    # cohort colour key, centred below the mouth (same styling as the panel c / d legends)
    handles = [mpatches.Patch(facecolor=COHORT_COLORS[c], edgecolor='none',
                              label=f'{c} (n = {totals[c]})') for c in COHORT_NAMES]
    ax.legend(handles=handles, loc='lower center', bbox_to_anchor=(W / 2, 2.0),
              bbox_transform=ax.transData, ncol=len(handles), frameon=False, fontsize=KEY_FS,
              handlelength=1.15, handleheight=1.15, handletextpad=0.45, columnspacing=1.6,
              borderaxespad=0.0, borderpad=0.0)
    return ax


def panel_letter(fig, x, y, letter, va='center'):
    if os.environ.get("OSCC_NO_PANEL_LETTERS") == "1":
        return
    fig.text(x, y, letter, fontsize=PANEL_LETTER_SIZE, color='black',
             ha='left', va=va)


def main():
    df = load_all()
    ex, cuts = load_tw_exposure()
    amounts = load_cohort_exposure(df, ex)
    report_stage_mapping(df)
    report_site_mapping(df)
    write_summary_table(df, SUMMARY_PATH, ex, cuts, amounts)
    write_legend(df, ex, cuts, LEGEND_PATH, amounts)

    FIG_W, FIG_H = 17.0, 14.6
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    ix, iy = 1.0 / FIG_W, 1.0 / FIG_H             # inch -> figure fraction
    PANEL_LETTER_X = 0.012                          # shared x of the 'a', 'c' and 'e' letters
    X0, X1 = 0.05, 0.98                             # left / right edge of the panel area
    n_of = {c: int((df['cohort'] == c).sum()) for c in COHORT_NAMES}
    # The figure is three rows, laid out top -> bottom in inches:
    #   row 0: map (a) with the cohort summary under it | primary-site panel (b)
    #   row 1: ancestry bars (c) | cohort-characteristics facets (d)
    #   row 2: quantitative exposure (e): TW scatter | distributions by cohort

    # ==================== Panel a: recruitment map ====================
    # The map takes 3/5 of the row width; its height follows from
    # the equal-aspect lon / lat window.
    MAP_XLIM, MAP_YLIM = (-165, 165), (-58, 82)
    map_w = 3.0 * (X1 - X0) / 5.8
    map_h = map_w * FIG_W * (MAP_YLIM[1] - MAP_YLIM[0]) / (MAP_XLIM[1] - MAP_XLIM[0]) / FIG_H
    map_top = 1.0 - 0.42 * iy
    geojson = ensure_world_geojson()
    axA = fig.add_axes([X0, map_top - map_h, map_w, map_h])

    # one (cohort, country) -> n table drives fills, markers and labels
    placed = df.dropna(subset=['country']).groupby(['cohort', 'country']).size()
    unplaced = sorted(k for k in placed.index if k not in MAP_MARKERS)
    if unplaced:
        print(f'WARNING: (cohort, country) pairs without a MAP_MARKERS entry (not drawn): {unplaced}')
    recruit_fill = {country: RECRUIT_FILL for _, country in placed.index}

    draw_basemap(axA, geojson, fill_overrides=recruit_fill)
    axA.set_xlim(*MAP_XLIM); axA.set_ylim(*MAP_YLIM)
    axA.set_aspect('equal')
    axA.set_xticks([]); axA.set_yticks([])
    for s in axA.spines.values():
        s.set_visible(False)
    for (cohort, country), n in placed.items():
        if (cohort, country) in MAP_MARKERS and country not in EUROPE_COUNTRIES:
            add_country_marker(axA, cohort, country, int(n), MAP_LABEL_SIZE)

    # ---- European zoom inset (Mutographs countries and TCGA's Poland) ----
    ebox = EUROPE_BOX
    INSET_COLOR = '#6B6B6B'                          # neutral: the inset is geography, not a cohort
    axA.add_patch(Rectangle((ebox['x0'], ebox['y0']), ebox['x1'] - ebox['x0'], ebox['y1'] - ebox['y0'],
                             fill=False, edgecolor=INSET_COLOR, lw=1.1, zorder=7))
    INSET_IN_PER_DEG = 0.06
    in_w = (ebox['x1'] - ebox['x0']) * INSET_IN_PER_DEG * ix
    in_h = (ebox['y1'] - ebox['y0']) * INSET_IN_PER_DEG * iy
    INSET_X1 = 0.605                                 # right edge (overhangs the map)
    axA_in = fig.add_axes([INSET_X1 - in_w, map_top - 0.02 * iy - in_h, in_w, in_h])
    draw_basemap(axA_in, geojson, fill_overrides=recruit_fill)
    for (cohort, country), n in placed.items():
        if (cohort, country) in MAP_MARKERS and country in EUROPE_COUNTRIES:
            add_country_marker(axA_in, cohort, country, int(n), INSET_LABEL_SIZE)
    axA_in.set_xlim(ebox['x0'], ebox['x1']); axA_in.set_ylim(ebox['y0'], ebox['y1'])
    axA_in.set_aspect('equal')
    axA_in.set_xticks([]); axA_in.set_yticks([])
    for spine in axA_in.spines.values():
        spine.set_edgecolor(INSET_COLOR); spine.set_linewidth(1.1)
    axA_in.set_title('Europe', fontsize=12.5, fontweight='bold', color=TEXT_DARK, pad=5)

    con1 = ConnectionPatch(xyA=(ebox['x1'], ebox['y1']), coordsA=axA.transData,
                            xyB=(0, 1), coordsB=axA_in.transAxes, color='#999', lw=0.7)
    con2 = ConnectionPatch(xyA=(ebox['x1'], ebox['y0']), coordsA=axA.transData,
                            xyB=(0, 0), coordsB=axA_in.transAxes, color='#999', lw=0.7)
    fig.add_artist(con1); fig.add_artist(con2)

    # ---- cohort summary under the map: recruitment, coverage and purity strips ----
    # (a little wider than the map: it runs on under the European inset)
    table_bottom = draw_cohort_summary(fig, df, X0, INSET_X1, map_top - map_h - 0.24 * iy)
    panel_letter(fig, PANEL_LETTER_X, map_top + 0.02 * iy, 'a', va='top')

    # ==================== Panel b: primary tumour site ====================
    # Top-right of row 0, starting just right of the European inset.
    # 'b' is level with 'a'.
    B_LETTER_X = INSET_X1 + 0.043
    axB = draw_site_panel(fig, df, x0=B_LETTER_X + 0.26 * ix, x1=X1, y_top=map_top - 0.02 * iy)
    panel_letter(fig, B_LETTER_X, map_top + 0.02 * iy, 'b', va='top')
    row0_bottom = min(table_bottom, axB.get_position().y0 - 0.05 * iy)

    # ======== Panels c + d: cohort-characteristics strip (middle row) ========
    # Left -> right: [c: per-patient ancestry bars, one block per cohort]
    #                [d: one facet per variable, three stacked columns each]
    # Top -> bottom: facet title | bars / columns | cohort colour bar |
    #                cohort name + n (c) | category legend | median age (age facet only).
    Y1 = row0_bottom - 0.30 * iy

    c_w         = 4.26 * ix                      # width of the three ancestry blocks together
    c_gap       = 0.09 * ix                      # gap between two cohort blocks
    b_x0        = X0 + 0.05 * ix
    gap_cd      = 1.05 * ix                      # 'd' letter + y-axis label and ticks
    bars_x0     = b_x0 + c_w + gap_cd
    n_cols      = len(PANEL_D_VARIABLES)
    pitch       = (X1 - bars_x0) / n_cols
    col_w       = 0.86 * pitch                   # 18 % of the pitch is gap between facets

    title_y    = Y1 - 0.18 * iy                  # facet titles (and the c / d letters)
    ax_top     = Y1 - 0.46 * iy
    ax_bot     = ax_top - 2.00 * iy              # columns are 1.75 in tall
    cbar_y     = ax_bot - 0.075 * iy             # cohort colour bar centre
    legend_top = ax_bot - 0.24 * iy              # panel-d category legends hang from here
    # Panel c: cohort name and 'n = ...' on two rows under each block, with the
    # ancestry legend pushed down to clear them.
    name_y         = ax_bot - 0.28 * iy
    n_y            = ax_bot - 0.49 * iy
    anc_legend_top = ax_bot - 0.72 * iy
    row1_bottom    = ax_bot - 1.32 * iy
    # Columns at x = 0, 1, 2, each 0.60 units wide. The 0.40-unit gutter to the
    # right of a column holds the labels of segments too small to be labelled
    # inside; neighbouring variables are separated by the wider facet gap.
    bar_w = 0.56
    XLIM = (-bar_w / 2 - 0.06, len(COHORT_NAMES) - 1 + bar_w / 2 + 0.42)

    legend_kw = dict(frameon=False, fontsize=11.7, handlelength=1.0, handleheight=1.0,
                     handletextpad=0.4, columnspacing=0.7, labelspacing=0.3,
                     borderaxespad=0.0, loc='upper center')

    def row_major(handles, ncol):
        """Reorder handles so that matplotlib's column-first legend fill
        reads left-to-right, top-to-bottom (mirrors Legend._init_legend_box)."""
        n = len(handles)
        nrows, rem = divmod(n, ncol)
        sizes = [nrows + 1] * rem + [nrows] * (ncol - rem)
        return [handles[r * ncol + j] for j, size in enumerate(sizes) for r in range(size)]

    def fit_legend(handles, cx, top, max_w, ncol):
        """Figure legend hanging from (cx, top), wrapped to at most `max_w`
        (figure fraction) wide by dropping columns, so each facet's legend
        stays under its own facet instead of running into its neighbour's."""
        renderer = fig.canvas.get_renderer()
        ncol = min(ncol, len(handles))
        while True:
            leg = fig.legend(handles=row_major(handles, ncol), bbox_to_anchor=(cx, top),
                             bbox_transform=fig.transFigure, ncol=ncol, **legend_kw)
            w = leg.get_window_extent(renderer=renderer).width / (fig.dpi * FIG_W)
            if w <= max_w or ncol == 1:
                return leg
            leg.remove()
            ncol -= 1

    def cohort_bar(xc, half_w, c):
        """Thick line in the cohort colour, in figure coords: the x-axis of
        every panel-c block and panel-d column."""
        fig.add_artist(Line2D([xc - half_w, xc + half_w], [cbar_y, cbar_y],
                              transform=fig.transFigure, color=COHORT_COLORS[c],
                              linewidth=3.5, solid_capstyle='butt', zorder=5))

    # ---- panel c: per-patient ADMIXTURE proportions, one block per cohort ----
    centres = draw_ancestry_bars(fig, df, b_x0, c_w, ax_bot, ax_top - ax_bot, c_gap)
    for c, (cx, half_w) in centres.items():
        cohort_bar(cx, half_w, c)
        for y_, label in ((name_y, c), (n_y, f'n = {n_of[c]}')):
            fig.text(cx, y_, label, ha='center', va='center', fontsize=11.7,
                     fontweight='bold', color=COHORT_COLORS[c])
    b_cx = b_x0 + c_w / 2
    fig.text(b_cx, title_y, 'Genetic ancestry (ADMIXTURE, K = 4)', ha='center', va='center', fontsize=13,
             fontweight='bold', color=TEXT_DARK)
    anc_handles = [mpatches.Patch(facecolor=ANCESTRY_COLORS[a], edgecolor='none', label=ANCESTRY_LABELS[a])
                   for a in ANCESTRY_ORDER]
    fit_legend(anc_handles, b_cx, anc_legend_top, c_w, len(ANCESTRY_ORDER))
    panel_letter(fig, PANEL_LETTER_X, title_y, 'c')

    # ---- panel d: vertical 100 %-stacked columns, one facet per variable ----
    to_fig = fig.transFigure.inverted()
    for j, spec in enumerate(PANEL_D_VARIABLES):
        x0 = bars_x0 + j * pitch + (pitch - col_w) / 2
        ax = fig.add_axes([x0, ax_bot, col_w, ax_top - ax_bot])
        # limits first: the label-fit test measures segments through transData
        ax.set_xlim(*XLIM)
        ax.set_ylim(0, 100)
        has_na = False
        col_cx = {}
        for i, c in enumerate(COHORT_NAMES):
            s_ = df.loc[df['cohort'] == c, spec['key']]
            fracs = composition(s_, spec['order'])
            has_na = has_na or fracs.get(NA_KEY, 0) > 0
            draw_vstacked_bar(ax, fig, i, fracs, spec, width=bar_w)
            px = ax.transData.transform([(i - bar_w / 2, 0), (i + bar_w / 2, 0)])
            xl, xr = to_fig.transform(px)[:, 0]
            col_cx[c] = (xl + xr) / 2
            cohort_bar(col_cx[c], (xr - xl) / 2, c)
        # the cohort colour bars ARE the x-axis: no bottom spine, no ticks
        ax.set_xticks([])
        for side in ('top', 'right', 'bottom'):
            ax.spines[side].set_visible(False)
        if j == 0:
            ax.set_yticks([0, 25, 50, 75, 100])
            ax.tick_params(axis='y', labelsize=11.7, length=2.5, width=0.7, colors='#444444', pad=2)
            ax.spines['left'].set_color('#8C8C8C'); ax.spines['left'].set_linewidth(0.8)
            ax.set_ylabel('Proportion of patients (%)', fontsize=11.8, color=TEXT_DARK, labelpad=4)
        else:
            ax.set_yticks([])
            ax.spines['left'].set_visible(False)
        # age facet: exact median [IQR] under each cohort's column, below the
        # legend (the legend area is free there, so no facet needs extra room)
        if spec['key'] == 'age_group' and os.environ.get('OSCC_NO_PANEL_LETTERS') != '1':
            stat_y = (ax_bot - 0.94 * iy, ax_bot - 1.15 * iy)          # median row, IQR row
            for c in COHORT_NAMES:
                med, iqr = median_iqr(df.loc[df['cohort'] == c, 'age'], 0)[0].split(' ')
                for y_, txt in zip(stat_y, (med, iqr.strip('[]'))):
                    fig.text(col_cx[c], y_, txt, ha='center', va='center', fontsize=11.7,
                             color=COHORT_COLORS[c])
            label_x = to_fig.transform(ax.transData.transform([(-bar_w / 2, 0)]))[0, 0] - 0.20 * ix
            for y_, txt in zip(stat_y, ('median age', 'IQR')):
                fig.text(label_x, y_, txt, ha='right', va='center', fontsize=11.7, color=TEXT_MUTED)
        # title + legend
        cx = x0 + col_w / 2
        fig.text(cx, title_y, spec['title'], ha='center', va='center', fontsize=13,
                 fontweight='bold', color=TEXT_DARK)
        handles = [mpatches.Patch(facecolor=spec['colors'][k], edgecolor='none',
                                  label=spec['labels'][k]) for k in spec['order']]
        if has_na:
            handles.append(mpatches.Patch(facecolor=NA_FACE, edgecolor=NA_EDGE, hatch=NA_HATCH,
                                          linewidth=0.6, label=spec.get('na_label', NA_KEY)))
        fit_legend(handles, cx, legend_top, col_w, min(3, len(handles)))
    panel_letter(fig, bars_x0 - 0.72 * ix, title_y, 'd')

    # ================= Panel e: quantitative exposure (bottom row) =================
    # Left -> right: [TW: quid-years vs pack-years] [quid-years] [pack-years] [drinks / week]
    # The scatter is TW only. The three distributions overlay every cohort with
    # recorded amounts, in the cohort colours; missing is hatched.
    E1 = row1_bottom - 0.30 * iy
    e_title_y = E1 - 0.18 * iy
    e_sub_y   = e_title_y - 0.27 * iy
    e_top     = e_title_y - 0.56 * iy
    e_bot     = e_top - 2.45 * iy
    sc_w      = 4.80 * ix                        # scatter width
    gap_sc    = 1.00 * ix                        # scatter -> first distribution (its y-axis)
    gap_h     = 0.30 * ix                        # between distributions
    h_x0      = b_x0 + sc_w + gap_sc
    h_w       = (X1 - h_x0 - 2 * gap_h) / len(EXPOSURES)
    tw_color  = COHORT_COLORS['TW']
    scales    = {col: exposure_scale(ex[col]) for col, _, _, _ in EXPOSURES}
    zero_lab  = {col: exposure_zero_label(ex, col, ever) for col, _, _, ever in EXPOSURES}
    # distributions: the cohorts with this exposure recorded, on a scale and with
    # a zero label that cover all of them
    h_values  = {col: {c: amounts.loc[amounts['cohort'] == c, col] for c in COHORT_NAMES
                       if amounts.loc[amounts['cohort'] == c, col].notna().any()}
                 for col, _, _, _ in EXPOSURES}
    h_scales  = {col: exposure_scale(pd.concat(list(h_values[col].values()))) for col in h_values}
    h_zero    = {col: exposure_zero_label(amounts[amounts['cohort'].isin(list(h_values[col]))], col, ever)
                 for col, _, _, ever in EXPOSURES}

    axS = fig.add_axes([b_x0, e_bot, sc_w, e_top - e_bot])
    n_pairs = draw_exposure_scatter(axS, ex, cuts, scales['quid_years'], scales['pack_years'], tw_color,
                                    zero_labels=(zero_lab['quid_years'], zero_lab['pack_years']))
    axS.set_xlabel(EXPOSURES[0][2], fontsize=11.8, color=TEXT_DARK, labelpad=4)
    axS.set_ylabel(EXPOSURES[1][2], fontsize=11.8, color=TEXT_DARK, labelpad=4)
    r = spearman(ex, 'quid_years', 'pack_years')
    p_txt = 'P < 0.001' if r['p'] < 0.001 else f"P = {r['p']:.3f}"
    s_cx = b_x0 + sc_w / 2
    fig.text(s_cx, e_title_y, f"Quantitative exposure in TW (n = {n_of['TW']})", ha='center',
             va='center', fontsize=13, fontweight='bold', color=TEXT_DARK)
    not_shown = n_of['TW'] - n_pairs
    fig.text(s_cx, e_sub_y,
             f"Spearman \u03c1 = {r['rho']:.2f}, {p_txt}; n = {r['n']} patients with both values"
             + (f' ({not_shown} not shown)' if not_shown else ''),
             ha='center', va='center', fontsize=11.7, color=TEXT_MUTED)

    axes_h, tallest = [], 0.0
    for j, (col, title, xlabel, _) in enumerate(EXPOSURES):
        hx = h_x0 + j * (h_w + gap_h)
        axH = fig.add_axes([hx, e_bot, h_w, e_top - e_bot])
        tallest = max(tallest, draw_exposure_hist(axH, h_values[col], h_scales[col],
                                                  cuts if col == 'quid_years' else None,
                                                  zero_label=h_zero[col]))
        axH.set_xlabel(xlabel, fontsize=11.8, color=TEXT_DARK, labelpad=4)
        if j == 0:
            axH.set_ylabel('Patients (% of cohort)', fontsize=11.8, color=TEXT_DARK, labelpad=4)
        else:
            axH.tick_params(labelleft=False)
        fig.text(hx + h_w / 2, e_title_y, title, ha='center', va='center', fontsize=13,
                 fontweight='bold', color=TEXT_DARK)
        shown = list(h_values[col])
        if len(shown) > 1:                          # cohort key on the subtitle row
            fig.legend(handles=[mpatches.Patch(facecolor=mcolors.to_rgba(COHORT_COLORS[c], HIST_FILL_ALPHA),
                                               edgecolor=COHORT_COLORS[c], linewidth=1.3, label=c)
                                for c in shown],
                       loc='center', bbox_to_anchor=(hx + h_w / 2, e_sub_y), bbox_transform=fig.transFigure,
                       ncol=len(shown), frameon=False, fontsize=11.7, handlelength=1.0, handleheight=0.8,
                       handletextpad=0.45, columnspacing=1.3, borderaxespad=0.0)
        else:                                       # recorded in one cohort only: say so in the panel
            axH.text(0.02, 0.97, f'{shown[0]} only', transform=axH.transAxes, ha='left', va='top',
                     fontsize=11.7, color=TEXT_MUTED)
        axes_h.append(axH)
    for axH in axes_h:                              # one shared percentage axis for the three
        axH.set_ylim(0, tallest * 1.14)
    panel_letter(fig, PANEL_LETTER_X, e_title_y, 'e')

    pdf_path = Path(OUTPUT_PATH).with_suffix('.pdf')
    plt.savefig(OUTPUT_PATH, dpi=PNG_DPI, bbox_inches='tight', facecolor='white')
    plt.savefig(pdf_path, bbox_inches='tight', facecolor='white')
    print(f'Saved to {OUTPUT_PATH}')
    print(f'Saved to {pdf_path}')


if __name__ == '__main__':
    main()
