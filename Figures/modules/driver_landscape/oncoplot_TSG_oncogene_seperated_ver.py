#!/usr/bin/env python3
"""Create a Nature-size OSCC strict-driver oncoplot.

The main matrix uses one solid strict-mechanism category per gene-sample cell.
Explicit status strings containing more than one strict mechanism are displayed
as a single high-contrast purple Multiple mechanisms category. No GISTIC
background is overlaid in the main matrix.

Panel b uses three direct, two-sided pairwise Firth logistic-regression tests
per gene (TW versus TCGA, TCGA versus Mutographs, and TW versus Mutographs), each
adjusted for age, sex, tumour purity, and binary ever/never smoking status. The
three P-values are Holm-corrected within that gene only; there is no correction
across genes and no omnibus test. Genes significant in any pair are displayed
even when they fall outside --bottom-top-n. The complete test table is written
beside the figure as <output-prefix>.panel_b_pairwise_firth_holm.tsv.

A separate Panel-b-style ancestry comparison (EUR, EAS, AFR, AMR, and SAS,
limited to groups observed in the data) is written as
<output-prefix>.panel_b_ancestry_pairwise_firth_holm.png/.pdf. It uses the same
covariates and Holm-corrects all observed ancestry-pair P-values within each
gene. Other/Unknown ancestry is excluded from this comparison.

Significant pairwise comparisons are drawn as plain horizontal lines with the
significance stars centered above them; multiple comparisons are vertically
separated so their labels do not overlap.

python oncoplot_TSG_oncogene_seperated_ver.py \
  --status-tw ./driver_status/TW_TSG_oncogene_status.csv \
  --status-tcga ./driver_status/TCGA_TSG_oncogene_status.csv \
  --status-Mutographs ./driver_status/Mutograph_TSG_oncogene_status.csv \
  --profile-tw profile_TW_OSCC.txt \
  --profile-tcga profile_TCGA_OSCC.txt \
  --profile-Mutographs profile_Mutograph_OSCC.txt \
  --output-prefix OSCC_Figure2 \
  --minimum-strict-count 1 \
  --bottom-top-n 13 \
  --dpi 900
"""
from __future__ import annotations

import argparse
import itertools
import math
import re
from pathlib import Path
from typing import Dict, Iterable, Mapping, Optional, Sequence, Tuple

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle


# =============================================================================
# Constants
# =============================================================================

COHORT_ORDER = ["TW", "TCGA", "Mutographs"]

COHORT_COLORS = {
    "TW": "#2B7CD7",
    "TCGA": "#1B946A",
    "Mutographs": "#AC6009",
}


MECHANISM_ORDER = [
    "Loss + Mutation",
    "Homozygous deletion",
    "Loss + CDS-disrupting SV",
    "Germline + Somatic Mutation",
    "Germline + Loss",
    "Germline + CDS-disrupting SV",
    "Activating hotspot mutation",
    "High-level amplification",
    "Multiple mechanisms",
]

MECHANISM_COLORS = {
    "Loss + Mutation": "#009E73",
    "Homozygous deletion": "#56B4E9",
    "Loss + CDS-disrupting SV": "#D55E00",
    "Germline + Somatic Mutation": "#E69F00",
    "Germline + Loss": "#8C564B",
    "Germline + CDS-disrupting SV": "#17BECF",
    "Activating hotspot mutation": "#0072B2",
    "High-level amplification": "#CC79A7",

    # Used ONLY when the strict status explicitly contains >1 mechanism.
    "Multiple mechanisms": "#7B3294",
}

MECHANISM_DISPLAY_LABELS = {
    "Activating hotspot mutation": "Hotspot mutation",
    "High-level amplification": "Amplification",
}

PAIRWISE_COHORT_COMPARISONS = [
    ("TW", "TCGA"),
    ("TCGA", "Mutographs"),
    ("TW", "Mutographs"),
]

ANCESTRY_ORDER = [
    "EUR",
    "EAS",
    "AFR",
    "AMR",
    "SAS",
]

EXPOSURE_STATUS_ORDER = [
    "Never",
    "Ever",
]

PANEL_B_COVARIATE_LABEL = (
    "Corrected for sex, age, tumor purity, and smoking status"
)

PAIRWISE_HOLM_ALPHA = 0.05

SIGNIFICANCE_LINE_BASE_OFFSET = 2.2
SIGNIFICANCE_LEVEL_SPACING = 6.0
SIGNIFICANCE_TEXT_OFFSET = 0.65
SIGNIFICANCE_TOP_PADDING = 1.8


WGD_COLORS = {
    "No": "#F1F1F1",
    "Yes": "#7A0177",
    "Unknown": "#BDBDBD",
}


ANCESTRY_COLORS = {
    "EAS": "#4C78A8",
    "EUR": "#8E44AD",
    "AFR": "#59A14F",
    "AMR": "#F28E2B",
    "SAS": "#E15759",
    "Other/Unknown": "#BDBDBD",
}


SEX_COLORS = {
    "Male": "#3B67A7",
    "Female": "#A55BB5",
    "Unknown": "#BDBDBD",
}


AGE_ORDER = [
    "≤39",
    "40–49",
    "50–59",
    "60–69",
    "70–79",
    "80+",
]


AGE_COLORS = {
    "≤39": "#EFF3FF",
    "40–49": "#C6DBEF",
    "50–59": "#9ECAE1",
    "60–69": "#6BAED6",
    "70–79": "#3182BD",
    "80+": "#08519C",
}


SMOKING_COLORS = {
    "Never": "#009E73",
    "Ever": "#D55E00",
}


ALCOHOL_COLORS = dict(SMOKING_COLORS)


BETEL_COLORS = {
    "Never": "#009E73",
    "Ever": "#D55E00",
    "Unknown": "#BDBDBD",
}


ECDNA_COLORS = {
    "0": "#F7F7F7",
    "1": "#BFD7EA",
    "2-3": "#F4A582",
    "4+": "#B2182B",
    "Unknown": "#BDBDBD",
}


# =============================================================================
# Utility functions
# =============================================================================

def normalize_sample_id(value: object) -> str:
    """Normalize sample IDs between status and profile tables."""

    text = str(value).strip()

    text = re.sub(
        r"\.(?:gz|bgz|bcf|vcf|txt|tsv|csv)$",
        "",
        text,
        flags=re.I,
    )

    changed = True

    while changed:
        previous = text

        text = re.sub(
            r"(?:[-_.](?:tumou?r|normal))$",
            "",
            text,
            flags=re.I,
        )

        text = re.sub(
            r"(?:[-_.](?:A|OC))$",
            "",
            text,
            flags=re.I,
        )

        text = re.sub(
            r"(?:[-_.]somatic)$",
            "",
            text,
            flags=re.I,
        )

        changed = text != previous

    return text.upper()


def require_columns(
    df: pd.DataFrame,
    columns: Iterable[str],
    label: str,
) -> None:

    missing = [
        column
        for column in columns
        if column not in df.columns
    ]

    if missing:
        raise ValueError(
            f"{label} is missing required columns: {missing}"
        )


def ensure_unique(
    df: pd.DataFrame,
    column: str,
    label: str,
) -> None:

    duplicated = (
        df.loc[
            df[column].duplicated(keep=False),
            column,
        ]
        .unique()
        .tolist()
    )

    if duplicated:
        raise ValueError(
            f"{label} has duplicated normalized IDs: "
            f"{duplicated[:10]}"
        )


def clean(value: object) -> str:
    return "" if pd.isna(value) else str(value).strip()


# =============================================================================
# Metadata harmonization
# =============================================================================

def harmonize_wgd(value: object) -> str:

    text = clean(value).lower()

    if text in {"1", "1.0", "yes", "true"}:
        return "Yes"

    if text in {"0", "0.0", "no", "false"}:
        return "No"

    return "Unknown"


def harmonize_status_wgd(value: object) -> str:
    """WGD track value from the status table of oscc_driver_status.py, where WGD is
    the number of whole-genome doublings computed from the ASCAT segments
    (0, 1 or 2; "." = not computed). One or two doublings = "Yes"."""

    text = clean(value).lower()

    if text in {"1", "1.0", "2", "2.0", "yes", "true"}:
        return "Yes"

    if text in {"0", "0.0", "no", "false"}:
        return "No"

    return "Unknown"


def harmonize_sex(value: object) -> str:

    text = clean(value).lower()

    if text in {"m", "male"}:
        return "Male"

    if text in {"f", "female"}:
        return "Female"

    return "Unknown"


def harmonize_ancestry(value: object) -> str:

    text = clean(value).upper()

    if text in {
        "EAS",
        "EUR",
        "AFR",
        "AMR",
        "SAS",
    }:
        return text

    return "Other/Unknown"


def bin_age(value: object) -> str:

    age = float(value)

    if age < 40:
        return "≤39"

    if age < 50:
        return "40–49"

    if age < 60:
        return "50–59"

    if age < 70:
        return "60–69"

    if age < 80:
        return "70–79"

    return "80+"


def harmonize_smoking(value: object) -> object:

    text = (
        clean(value)
        .lower()
        .replace("_", " ")
    )

    if text in {
        "never",
        "never smoker",
        "never smoked",
        "never-smoker",
    }:
        return "Never"

    if text in {
        "former",
        "former smoker",
        "ex-smoker",
        "ex smoker",
        "current",
        "current smoker",
        "smoker",
        "yes",
        "ever",
    }:
        return "Ever"

    return np.nan


def harmonize_alcohol(value: object) -> object:

    text = (
        clean(value)
        .lower()
        .replace("_", " ")
    )

    if text in {
        "never",
        "never drinker",
        "no",
    }:
        return "Never"

    if text in {
        "former",
        "former drinker",
        "ex-drinker",
        "ex drinker",
        "current",
        "current drinker",
        "drinker",
        "yes",
        "ever",
    }:
        return "Ever"

    return np.nan


def harmonize_betel(value: object) -> str:

    text = (
        clean(value)
        .lower()
        .replace("_", " ")
    )

    if text in {
        "never",
        "never chewer",
        "no",
    }:
        return "Never"

    if text in {
        "chewer",
        "yes",
        "current",
        "former",
        "ever",
    }:
        return "Ever"

    return "Unknown"


def bin_ecdna(value: object) -> str:

    numeric = pd.to_numeric(
        pd.Series([value]),
        errors="coerce",
    ).iloc[0]

    if pd.isna(numeric):
        return "Unknown"

    if numeric <= 0:
        return "0"

    if numeric == 1:
        return "1"

    if numeric <= 3:
        return "2-3"

    return "4+"


# =============================================================================
# Input loading
# =============================================================================

def load_status(
    path: Path,
    cohort: str,
) -> pd.DataFrame:

    df = pd.read_csv(
        path,
        low_memory=False,
    )

    require_columns(
        df,
        ["sample", "cohort"],
        str(path),
    )

    observed = set(
        df["cohort"]
        .dropna()
        .astype(str)
        .str.strip()
        .replace({"Mutograph": "Mutographs"})
    )

    if observed and observed != {cohort}:
        raise ValueError(
            f"{path} contains cohort values "
            f"{sorted(observed)}; expected {cohort}"
        )

    df = df.copy()

    df["cohort"] = cohort

    df["sample_original"] = (
        df["sample"]
        .astype(str)
    )

    df["sample_key"] = (
        df["sample"]
        .map(normalize_sample_id)
    )

    # WGD is the value computed by oscc_driver_status.py from the ASCAT segments.
    # It is never read from the profile table (load_profile does not return it),
    # so this column is the one that reaches the merged table.
    if "WGD" in df.columns:
        df["WGD"] = df["WGD"].map(harmonize_status_wgd)
    else:
        df["WGD"] = "Unknown"

    if (df["sample_key"] == "").any():
        raise ValueError(
            f"{path} contains blank normalized sample IDs"
        )

    ensure_unique(
        df,
        "sample_key",
        f"status table {path}",
    )

    return df


def load_profile(
    path: Path,
    cohort: str,
) -> pd.DataFrame:

    df = pd.read_csv(
        path,
        sep="\t",
        low_memory=False,
    )

    required = [
        "Patient",
        "TMB (per Mb)",
        "ecDNA counts",
        "Ancestry",
        "Sex",
        "Age",
        "Purity",
        "Tumor_Coverage",
        "Smoker",
        "Drinker",
        "Chewer",
    ]

    require_columns(
        df,
        required,
        str(path),
    )

    out = pd.DataFrame(
        {
            "sample_key":
                df["Patient"].map(
                    normalize_sample_id
                ),

            "profile_patient":
                df["Patient"].astype(str),

            "cohort":
                cohort,

            "TMB":
                pd.to_numeric(
                    df["TMB (per Mb)"],
                    errors="coerce",
                ),

            "ecDNA_count":
                pd.to_numeric(
                    df["ecDNA counts"],
                    errors="coerce",
                ),

            "Ancestry":
                df["Ancestry"].map(
                    harmonize_ancestry
                ),

            "Sex":
                df["Sex"].map(
                    harmonize_sex
                ),

            "Age":
                pd.to_numeric(
                    df["Age"],
                    errors="coerce",
                ),

            "Tumor_purity":
                pd.to_numeric(
                    df["Purity"],
                    errors="coerce",
                ),

            # tumour sequencing coverage (x)
            "Tumor_coverage":
                pd.to_numeric(
                    df["Tumor_Coverage"],
                    errors="coerce",
                ),

            "Smoking":
                df["Smoker"].map(
                    harmonize_smoking
                ),

            "Alcohol":
                df["Drinker"].map(
                    harmonize_alcohol
                ),

            "Betel":
                df["Chewer"].map(
                    harmonize_betel
                ),
        }
    )

    if out[
        ["TMB", "ecDNA_count", "Age", "Tumor_purity"]
    ].isna().any().any():

        raise ValueError(
            f"{path} contains missing or nonnumeric "
            "TMB/ecDNA/Age/Purity values"
        )

    if (
        out[
            ["TMB", "ecDNA_count", "Age", "Tumor_purity"]
        ] < 0
    ).any().any():

        raise ValueError(
            f"{path} contains negative "
            "TMB/ecDNA/Age/Purity values"
        )

    if (
        out["Tumor_purity"]
        .gt(1)
        .any()
    ):

        raise ValueError(
            f"{path} contains Purity values above 1"
        )

    out["ecDNA_bin"] = (
        out["ecDNA_count"]
        .map(bin_ecdna)
    )

    out["Age_bin"] = (
        out["Age"]
        .map(bin_age)
    )

    ensure_unique(
        out,
        "sample_key",
        f"profile table {path}",
    )

    return out


# =============================================================================
# Strict driver parsing
# =============================================================================

def infer_roles(
    status_tables: Sequence[pd.DataFrame],
) -> Dict[str, str]:

    role_maps = []

    for df in status_tables:

        roles: Dict[str, str] = {}

        for column in df.columns:

            if column.endswith("_inactivated"):

                gene = column[
                    :-len("_inactivated")
                ]

                if (
                    gene in roles
                    and roles[gene] != "TSG"
                ):
                    raise ValueError(
                        f"Conflicting role columns for {gene}"
                    )

                roles[gene] = "TSG"

            elif column.endswith("_activated"):

                gene = column[
                    :-len("_activated")
                ]

                if (
                    gene in roles
                    and roles[gene] != "Oncogene"
                ):
                    raise ValueError(
                        f"Conflicting role columns for {gene}"
                    )

                roles[gene] = "Oncogene"

        role_maps.append(roles)

    if not role_maps:
        raise ValueError(
            "No gene role columns detected"
        )

    if any(
        roles != role_maps[0]
        for roles in role_maps[1:]
    ):
        raise ValueError(
            "Gene-role definitions differ across cohorts"
        )

    return role_maps[0]


def parse_mechanisms(
    status: object,
    role: str,
) -> Tuple[str, ...]:

    text = clean(status)

    if not text:
        return tuple()

    mechanisms = []

    # -------------------------------------------------------------------------
    # Tumour suppressor genes
    # -------------------------------------------------------------------------

    if (
        role == "TSG"
        and text.startswith("INACTIVATED_")
    ):

        payload = text[
            len("INACTIVATED_"):
        ]

        token_map = {
            "LOSS_MUTATION":
                "Loss + Mutation",

            "LOSS_LOSS":
                "Homozygous deletion",

            "LOSS_CDS_DISRUPTING_SV":
                "Loss + CDS-disrupting SV",

            # Backward-compatible parsing for previously generated tables.
            "LOSS_BREAK":
                "Loss + CDS-disrupting SV",

            "GERMLINE_SOMATIC":
                "Germline + Somatic Mutation",
            "GERMLINE_SOMATIC_MUTATION": 
                "Germline + Somatic Mutation",

            "GERMLINE_LOSS":
                "Germline + Loss",

            "GERMLINE_CDS_DISRUPTING_SV":
                "Germline + CDS-disrupting SV",
        }

        for token in payload.split("+"):

            if token not in token_map:
                raise ValueError(
                    f"Unrecognized strict TSG "
                    f"status token: {text}"
                )

            mechanisms.append(
                token_map[token]
            )

    # -------------------------------------------------------------------------
    # Oncogenes
    # -------------------------------------------------------------------------

    if (
        role == "Oncogene"
        and text.startswith("ACTIVATED_")
    ):

        payload = text[
            len("ACTIVATED_"):
        ]

        token_map = {
            "ACTIVATING_MUTATION":
                "Activating hotspot mutation",

            "FOCAL_AMPLIFICATION":
                "High-level amplification",

            "FOCAL_HIGH_LEVEL_AMPLIFICATION":
                "High-level amplification",

            "HIGH_LEVEL_AMPLIFICATION":
                "High-level amplification",
        }

        for token in payload.split("+"):

            if token not in token_map:
                raise ValueError(
                    f"Unrecognized strict oncogene "
                    f"status token: {text}"
                )

            mechanisms.append(
                token_map[token]
            )

    return tuple(
        dict.fromkeys(mechanisms)
    )


def summary_category(
    mechanisms: Sequence[str],
) -> Optional[str]:

    if not mechanisms:
        return None

    if len(mechanisms) == 1:
        return mechanisms[0]

    return "Multiple mechanisms"


# =============================================================================
# Merge and prepare data
# =============================================================================

def assemble_data(
    status_paths: Mapping[str, Path],
    profile_paths: Mapping[str, Path],
    minimum_strict_count: int,
) -> Tuple[
    pd.DataFrame,
    Dict[str, str],
    list[str],
]:

    status_tables = [
        load_status(
            status_paths[cohort],
            cohort,
        )
        for cohort in COHORT_ORDER
    ]

    profile_tables = [
        load_profile(
            profile_paths[cohort],
            cohort,
        )
        for cohort in COHORT_ORDER
    ]

    roles = infer_roles(
        status_tables
    )

    merged = []

    for (
        cohort,
        status_df,
        profile_df,
    ) in zip(
        COHORT_ORDER,
        status_tables,
        profile_tables,
    ):

        status_ids = set(
            status_df["sample_key"]
        )

        profile_ids = set(
            profile_df["sample_key"]
        )

        if status_ids != profile_ids:

            raise ValueError(
                f"{cohort} status/profile mismatch. "
                f"Missing profile IDs: "
                f"{sorted(status_ids - profile_ids)[:10]}; "
                f"extra profile IDs: "
                f"{sorted(profile_ids - status_ids)[:10]}"
            )

        profile_payload = profile_df.drop(
            columns="cohort"
        )

        # Profile metadata is authoritative for the oncoplot, so any status-side
        # column with the same name as a profile field is removed before the
        # merge. WGD is the exception: load_profile does not return it, so the
        # WGD of the merged table is the one computed in the status table
        # (see load_status).
        profile_columns = set(profile_payload.columns) - {"sample_key"}
        overlapping_metadata = sorted(
            profile_columns.intersection(status_df.columns)
        )
        status_for_merge = status_df.drop(
            columns=overlapping_metadata,
            errors="ignore",
        )

        cohort_df = status_for_merge.merge(
            profile_payload,
            on="sample_key",
            how="left",
            validate="one_to_one",
        )

        merged.append(
            cohort_df
        )

    df = pd.concat(
        merged,
        ignore_index=True,
    )

    # -------------------------------------------------------------------------
    # Parse strict driver mechanisms
    # -------------------------------------------------------------------------

    derived = {}

    for gene, role in roles.items():

        status_col = (
            f"{gene}_status"
        )

        flag_col = (
            f"{gene}_inactivated"
            if role == "TSG"
            else f"{gene}_activated"
        )

        require_columns(
            df,
            [
                status_col,
                flag_col,
            ],
            "combined status table",
        )

        mechanisms = (
            df[status_col]
            .map(
                lambda value, r=role:
                parse_mechanisms(
                    value,
                    r,
                )
            )
        )

        derived[
            f"__{gene}_mechanisms"
        ] = mechanisms

        derived[
            f"__{gene}_summary"
        ] = mechanisms.map(
            summary_category
        )

        derived[
            f"__{gene}_strict"
        ] = mechanisms.map(bool)

        flags = pd.to_numeric(
            df[flag_col],
            errors="raise",
        ).astype(int)

        if not flags.isin(
            [0, 1]
        ).all():

            raise ValueError(
                f"{flag_col} contains values "
                "other than 0/1"
            )

        if not np.array_equal(
            derived[
                f"__{gene}_strict"
            ].to_numpy(),
            (flags == 1).to_numpy(),
        ):

            raise ValueError(
                f"Parsed strict status does not "
                f"match {flag_col}"
            )

    df = pd.concat(
        [
            df,
            pd.DataFrame(
                derived,
                index=df.index,
            ),
        ],
        axis=1,
    )

    # -------------------------------------------------------------------------
    # Select displayed genes
    # -------------------------------------------------------------------------

    pooled_counts = {
        gene:
            int(
                df[
                    f"__{gene}_strict"
                ].sum()
            )
        for gene in roles
    }

    tsgs = sorted(
        [
            gene
            for gene, role in roles.items()
            if (
                role == "TSG"
                and pooled_counts[gene]
                >= minimum_strict_count
            )
        ],
        key=lambda gene: (
            -pooled_counts[gene],
            gene,
        ),
    )

    oncogenes = sorted(
        [
            gene
            for gene, role in roles.items()
            if (
                role == "Oncogene"
                and pooled_counts[gene]
                >= minimum_strict_count
            )
        ],
        key=lambda gene: (
            -pooled_counts[gene],
            gene,
        ),
    )

    genes = (
        tsgs
        + oncogenes
    )

    if not genes:
        raise ValueError(
            "No genes passed "
            "--minimum-strict-count"
        )

    # -------------------------------------------------------------------------
    # Sample ordering
    # -------------------------------------------------------------------------

    all_strict_columns = [
        f"__{gene}_strict"
        for gene in roles
    ]

    df[
        "strict_driver_count_all"
    ] = (
        df[
            all_strict_columns
        ]
        .sum(axis=1)
    )

    if "__TP53_strict" in df.columns:

        df["TP53_strict"] = (
            df["__TP53_strict"]
            .astype(int)
        )

    else:

        df["TP53_strict"] = 0

    df["cohort_rank"] = (
        df["cohort"]
        .map(
            {
                cohort: index
                for index, cohort
                in enumerate(
                    COHORT_ORDER
                )
            }
        )
    )

    df = (
        df.sort_values(
            [
                "cohort_rank",
                "TP53_strict",
                "strict_driver_count_all",
                "TMB",
                "sample_key",
            ],
            ascending=[
                True,
                False,
                False,
                False,
                True,
            ],
        )
        .reset_index(drop=True)
    )

    return (
        df,
        roles,
        genes,
    )


# =============================================================================
# Plot helpers
# =============================================================================

def cohort_ranges(
    df: pd.DataFrame,
):

    ranges = []
    boundaries = []

    start = 0

    for cohort in COHORT_ORDER:

        count = int(
            (
                df["cohort"]
                == cohort
            ).sum()
        )

        end = (
            start
            + count
        )

        ranges.append(
            (
                cohort,
                start,
                end,
            )
        )

        if end < len(df):
            boundaries.append(
                end
            )

        start = end

    return (
        ranges,
        boundaries,
    )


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


def _firth_state(
    x: np.ndarray,
    y: np.ndarray,
    beta: np.ndarray,
):
    """Return the mean-bias-reduced logistic-regression working state."""
    eta = np.clip(
        x @ beta,
        -40.0,
        40.0,
    )

    probability = np.where(
        eta >= 0,
        1.0 / (1.0 + np.exp(-eta)),
        np.exp(eta) / (1.0 + np.exp(eta)),
    )
    probability = np.clip(
        probability,
        1e-10,
        1.0 - 1e-10,
    )
    weight = probability * (1.0 - probability)
    information = x.T @ (weight[:, None] * x)

    sign, log_determinant = np.linalg.slogdet(
        information
    )
    if sign <= 0 or not np.isfinite(log_determinant):
        raise np.linalg.LinAlgError(
            "Firth information matrix is singular"
        )

    inverse_information = np.linalg.inv(
        information
    )
    leverage = weight * np.einsum(
        "ij,jk,ik->i",
        x,
        inverse_information,
        x,
    )
    adjusted_score = x.T @ (
        y
        - probability
        + leverage * (0.5 - probability)
    )
    log_likelihood = float(
        np.sum(
            y * eta
            - np.logaddexp(0.0, eta)
        )
    )
    penalized_log_likelihood = (
        log_likelihood
        + 0.5 * float(log_determinant)
    )

    return (
        information,
        adjusted_score,
        penalized_log_likelihood,
    )


def fit_firth_logistic(
    x: np.ndarray,
    y: np.ndarray,
    fixed_zero_index: Optional[int] = None,
    maximum_iterations: int = 250,
    tolerance: float = 1e-8,
) -> Tuple[np.ndarray, float, bool, int]:
    """Fit Firth logistic regression with an optional coefficient fixed at 0.

    The constrained fit retains the full model's Jeffreys-prior penalty. This
    permits an invariant one-degree-of-freedom penalized likelihood-ratio test
    for the cohort coefficient, including under complete separation.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    if x.ndim != 2 or y.ndim != 1 or len(y) != x.shape[0]:
        raise ValueError(
            "Invalid Firth logistic-regression dimensions"
        )
    if np.linalg.matrix_rank(x) != x.shape[1]:
        raise np.linalg.LinAlgError(
            "Firth design matrix is not full rank"
        )

    beta = np.zeros(
        x.shape[1],
        dtype=float,
    )
    free_indices = [
        index
        for index in range(x.shape[1])
        if index != fixed_zero_index
    ]

    converged = False
    iteration = 0

    for iteration in range(
        1,
        maximum_iterations + 1,
    ):
        (
            information,
            adjusted_score,
            old_penalized_log_likelihood,
        ) = _firth_state(
            x,
            y,
            beta,
        )

        score_free = adjusted_score[
            free_indices
        ]
        if np.max(np.abs(score_free)) < tolerance:
            converged = True
            break

        information_free = information[
            np.ix_(
                free_indices,
                free_indices,
            )
        ]
        step_free = np.linalg.solve(
            information_free,
            score_free,
        )

        largest_step = float(
            np.max(np.abs(step_free))
        )
        if largest_step > 5.0:
            step_free *= 5.0 / largest_step

        accepted = False
        step_scale = 1.0
        accepted_delta = np.inf

        for _ in range(35):
            candidate = beta.copy()
            candidate[free_indices] += (
                step_scale * step_free
            )
            if fixed_zero_index is not None:
                candidate[fixed_zero_index] = 0.0

            try:
                candidate_penalized_log_likelihood = (
                    _firth_state(
                        x,
                        y,
                        candidate,
                    )[2]
                )
            except np.linalg.LinAlgError:
                candidate_penalized_log_likelihood = -np.inf

            if (
                np.isfinite(
                    candidate_penalized_log_likelihood
                )
                and candidate_penalized_log_likelihood
                >= old_penalized_log_likelihood - 1e-12
            ):
                accepted_delta = float(
                    np.max(
                        np.abs(
                            candidate[free_indices]
                            - beta[free_indices]
                        )
                    )
                )
                beta = candidate
                accepted = True
                break

            step_scale *= 0.5

        if not accepted:
            break

        if accepted_delta < tolerance:
            converged = True
            break

    penalized_log_likelihood = _firth_state(
        x,
        y,
        beta,
    )[2]

    return (
        beta,
        float(penalized_log_likelihood),
        converged,
        iteration,
    )


def holm_adjust(
    p_values: Sequence[float],
) -> np.ndarray:
    """Holm-adjust P-values while preserving their original order."""
    values = np.asarray(
        p_values,
        dtype=float,
    )
    adjusted = np.full(
        values.shape,
        np.nan,
        dtype=float,
    )
    valid_indices = np.flatnonzero(
        np.isfinite(values)
    )
    if len(valid_indices) == 0:
        return adjusted

    order = valid_indices[
        np.argsort(values[valid_indices])
    ]
    number = len(order)
    ordered_adjusted = values[order] * np.arange(
        number,
        0,
        -1,
    )
    ordered_adjusted = np.maximum.accumulate(
        ordered_adjusted
    )
    ordered_adjusted = np.minimum(
        1.0,
        ordered_adjusted,
    )
    adjusted[order] = ordered_adjusted
    return adjusted


def significance_stars(
    adjusted_p_value: float,
) -> str:
    """Return conventional significance stars for an adjusted P-value."""
    if not np.isfinite(adjusted_p_value):
        return ""
    if adjusted_p_value < 0.001:
        return "***"
    if adjusted_p_value < 0.01:
        return "**"
    if adjusted_p_value < 0.05:
        return "*"
    return ""


def build_pairwise_design_matrix(
    pair: pd.DataFrame,
    group_column: str,
    group_a: str,
) -> np.ndarray:
    """Build an identifiable adjusted design matrix for one group pair."""
    columns = [
        np.ones(
            len(pair),
            dtype=float,
        ),
        (
            pair[group_column]
            .eq(group_a)
            .astype(float)
            .to_numpy()
        ),
    ]

    def append_if_identifiable(
        values: np.ndarray,
    ) -> None:
        candidate = np.asarray(
            values,
            dtype=float,
        )
        proposed = np.column_stack(
            columns + [candidate]
        )
        if (
            np.linalg.matrix_rank(proposed)
            == proposed.shape[1]
        ):
            columns.append(candidate)

    for column in [
        "Age",
        "Tumor_purity",
    ]:
        values = pair[
            column
        ].to_numpy(dtype=float)
        standard_deviation = float(
            np.std(values)
        )
        if standard_deviation > 0:
            append_if_identifiable(
                (
                    values
                    - float(np.mean(values))
                )
                / standard_deviation
            )

    append_if_identifiable(
        (
            pair["Sex"]
            .eq("Female")
            .astype(float)
            .to_numpy()
        )
    )

    for column in [
        "Smoking",
    ]:
        observed_levels = [
            level
            for level in EXPOSURE_STATUS_ORDER
            if pair[column].eq(level).any()
        ]
        for level in observed_levels[1:]:
            append_if_identifiable(
                (
                    pair[column]
                    .eq(level)
                    .astype(float)
                    .to_numpy()
                )
            )

    return np.column_stack(
        columns
    )


def pairwise_firth_driver_tests_by_group(
    df: pd.DataFrame,
    genes: Sequence[str],
    group_column: str,
    group_label: str,
    comparisons: Sequence[Tuple[str, str]],
) -> pd.DataFrame:
    """Pairwise adjusted Firth tests for an arbitrary grouping variable."""
    required = [
        group_column,
        "Age",
        "Sex",
        "Tumor_purity",
        "Smoking",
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
            x = build_pairwise_design_matrix(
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
                    ) = fit_firth_logistic(
                        x,
                        y,
                    )
                    (
                        _,
                        restricted_log_likelihood,
                        restricted_converged,
                        restricted_iterations,
                    ) = fit_firth_logistic(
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
    """Cohort-pair Firth tests adjusted for all requested covariates."""
    return pairwise_firth_driver_tests_by_group(
        df=df,
        genes=genes,
        group_column="cohort",
        group_label="cohort",
        comparisons=PAIRWISE_COHORT_COMPARISONS,
    )


def pairwise_firth_ancestry_tests(
    df: pd.DataFrame,
    genes: Sequence[str],
    ancestry_groups: Sequence[str],
) -> Tuple[pd.DataFrame, Sequence[Tuple[str, str]]]:
    """Ancestry-pair Firth tests adjusted for all requested covariates."""
    comparisons = list(
        itertools.combinations(
            ancestry_groups,
            2,
        )
    )
    return (
        pairwise_firth_driver_tests_by_group(
            df=df,
            genes=genes,
            group_column="Ancestry",
            group_label="ancestry",
            comparisons=comparisons,
        ),
        comparisons,
    )


def strip_axis(
    ax: plt.Axes,
) -> None:

    ax.set_xticks([])
    ax.set_yticks([])

    for spine in ax.spines.values():
        spine.set_visible(False)


def draw_track(
    ax: plt.Axes,
    values: Sequence[str],
    palette: Mapping[str, str],
) -> None:

    strip_axis(ax)

    ax.set_xlim(
        -0.5,
        len(values) - 0.5,
    )

    ax.set_ylim(
        0,
        1,
    )

    for (
        index,
        value,
    ) in enumerate(values):

        ax.add_patch(
            Rectangle(
                (
                    index - 0.5,
                    0,
                ),
                1,
                1,
                facecolor=palette.get(
                    value,
                    "#BDBDBD",
                ),
                edgecolor="white",
                linewidth=0.12,
            )
        )


def make_ancestry_panel_b_figure(
    df: pd.DataFrame,
    genes: Sequence[str],
    pairwise_results: pd.DataFrame,
    comparisons: Sequence[Tuple[str, str]],
    ancestry_groups: Sequence[str],
    output_prefix: Path,
    bottom_top_n: int,
    dpi: int,
) -> Tuple[Path, Path]:
    """Write a standalone Panel-b-style ancestry comparison."""
    totals = {
        gene: int(
            df[
                f"__{gene}_summary"
            ].notna().sum()
        )
        for gene in genes
    }
    significant_genes = set(
        pairwise_results.loc[
            pairwise_results[
                "significant_holm_0.05"
            ].eq(1),
            "gene",
        ]
    )
    ranked_genes = sorted(
        genes,
        key=lambda gene: (
            -totals[gene],
            genes.index(gene),
        ),
    )
    requested_genes = set(
        ranked_genes[:bottom_top_n]
    )
    selected_genes = [
        gene
        for gene in ranked_genes
        if (
            gene in requested_genes
            or gene in significant_genes
        )
    ]

    percentages = {
        (gene, ancestry):
            100.0
            * int(
                df.loc[
                    df["Ancestry"].eq(ancestry),
                    f"__{gene}_summary",
                ].notna().sum()
            )
            / int(
                df["Ancestry"].eq(ancestry).sum()
            )
        for gene in selected_genes
        for ancestry in ancestry_groups
    }
    significant_comparisons = {
        gene:
            pairwise_results.loc[
                pairwise_results["gene"].eq(gene)
                & pairwise_results[
                    "significant_holm_0.05"
                ].eq(1)
            ].set_index(
                ["ancestry_a", "ancestry_b"]
            )
        for gene in selected_genes
    }
    maximum_content = max(
        max(
            percentages[(gene, ancestry)]
            for ancestry in ancestry_groups
        )
        + (
            SIGNIFICANCE_LINE_BASE_OFFSET
            + SIGNIFICANCE_TOP_PADDING
            + SIGNIFICANCE_LEVEL_SPACING
            * (
                len(significant_comparisons[gene])
                - 1
            )
            if len(significant_comparisons[gene])
            else 0.0
        )
        for gene in selected_genes
    )
    axis_maximum = max(
        50.0,
        float(
            np.ceil(
                maximum_content / 10.0
            ) * 10.0
        ),
    )

    fig = plt.figure(
        figsize=(
            183 / 25.4,
            66 / 25.4,
        ),
        facecolor="white",
    )
    grid = GridSpec(
        2,
        1,
        figure=fig,
        height_ratios=[
            1.0,
            0.25,
        ],
        left=0.075,
        right=0.990,
        top=0.925,
        bottom=0.055,
        hspace=0.0,
    )
    ax = fig.add_subplot(
        grid[0]
    )
    ax_labels = fig.add_subplot(
        grid[1],
        sharex=ax,
    )

    centers = np.arange(
        len(selected_genes),
        dtype=float,
    )
    bar_width = min(
        0.205,
        0.72 / len(ancestry_groups),
    )
    offset_step = bar_width * 1.12
    offsets = {
        ancestry:
            (
                index
                - (len(ancestry_groups) - 1) / 2.0
            )
            * offset_step
        for index, ancestry in enumerate(
            ancestry_groups
        )
    }

    ax.set_xlim(
        -0.55,
        len(selected_genes) - 0.45,
    )
    ax.set_ylim(
        0,
        axis_maximum,
    )
    ax.set_xticks([])
    ax.set_yticks(
        np.arange(
            0.0,
            axis_maximum + 0.1,
            10.0,
        )
    )
    ax.tick_params(
        axis="y",
        labelsize=5.0,
        pad=1.5,
    )
    ax.set_ylabel(
        "% of ancestry group",
        fontsize=5.2,
        labelpad=2,
    )
    ax.grid(False)
    for spine in [
        "top",
        "right",
        "bottom",
    ]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_linewidth(0.5)

    ax.text(
        0.995,
        0.985,
        PANEL_B_COVARIATE_LABEL,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=4.3,
        color="0.30",
    )

    ax_labels.set_xlim(
        ax.get_xlim()
    )
    ax_labels.set_ylim(
        0,
        1,
    )
    strip_axis(
        ax_labels
    )

    for gene_index, gene in enumerate(
        selected_genes
    ):
        center = centers[gene_index]
        ax.text(
            center,
            1.035,
            gene,
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="bottom",
            fontsize=5.1,
            fontstyle="italic",
            fontweight="normal",
            clip_on=False,
        )

        for ancestry in ancestry_groups:
            subset = df.loc[
                df["Ancestry"].eq(ancestry)
            ]
            value_counts = subset[
                f"__{gene}_summary"
            ].value_counts(dropna=True)
            x_position = (
                center
                + offsets[ancestry]
            )
            bottom = 0.0
            for mechanism in MECHANISM_ORDER:
                percentage = (
                    100.0
                    * int(
                        value_counts.get(
                            mechanism,
                            0,
                        )
                    )
                    / len(subset)
                )
                if percentage > 0:
                    ax.bar(
                        x_position,
                        percentage,
                        bottom=bottom,
                        width=bar_width,
                        color=MECHANISM_COLORS[
                            mechanism
                        ],
                        edgecolor="white",
                        linewidth=0.25,
                    )
                bottom += percentage

            ax_labels.text(
                x_position,
                0.98,
                ancestry,
                ha="center",
                va="top",
                rotation=90,
                fontsize=5.0,
                color="black",
            )

        bar_height = max(
            percentages[(gene, ancestry)]
            for ancestry in ancestry_groups
        )
        significance_level = 0
        for ancestry_a, ancestry_b in comparisons:
            if (
                ancestry_a,
                ancestry_b,
            ) not in significant_comparisons[gene].index:
                continue
            x_a = center + offsets[ancestry_a]
            x_b = center + offsets[ancestry_b]
            line_y = (
                bar_height
                + SIGNIFICANCE_LINE_BASE_OFFSET
                + significance_level
                * SIGNIFICANCE_LEVEL_SPACING
            )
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
                line_y + SIGNIFICANCE_TEXT_OFFSET,
                significant_comparisons[gene].loc[
                    (ancestry_a, ancestry_b),
                    "figure_mark",
                ],
                ha="center",
                va="bottom",
                fontsize=5.1,
                fontweight="normal",
                color="black",
                clip_on=False,
            )
            significance_level += 1

    fig.text(
        0.010,
        0.955,
        "b",
        ha="left",
        va="top",
        fontsize=7.2,
        fontweight="normal",
    )

    png_path = Path(
        f"{output_prefix}.panel_b_ancestry_pairwise_firth_holm.png"
    )
    pdf_path = Path(
        f"{output_prefix}.panel_b_ancestry_pairwise_firth_holm.pdf"
    )
    fig.savefig(
        png_path,
        dpi=dpi,
        facecolor="white",
    )
    fig.savefig(
        pdf_path,
        facecolor="white",
    )
    plt.close(
        fig
    )

    for path in [
        png_path,
        pdf_path,
    ]:
        if (
            not path.is_file()
            or path.stat().st_size == 0
        ):
            raise IOError(
                f"Output not written correctly: {path}"
            )

    return (
        png_path,
        pdf_path,
    )


# =============================================================================
# Main figure
# =============================================================================

def make_figure(
    df: pd.DataFrame,
    roles: Mapping[str, str],
    genes: Sequence[str],
    output_prefix: Path,
    bottom_top_n: int,
    dpi: int,
) -> None:

    mpl.rcParams.update(
        {
            "font.family":
                "DejaVu Sans",

            "font.size":
                5.5,

            "pdf.fonttype":
                42,

            "ps.fonttype":
                42,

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

    pairwise_results = pairwise_firth_driver_tests(
        df,
        genes,
    )

    ancestry_groups = [
        ancestry
        for ancestry in ANCESTRY_ORDER
        if df["Ancestry"].eq(ancestry).any()
    ]
    if len(ancestry_groups) < 2:
        raise ValueError(
            "At least two recognized ancestry groups are required "
            "for the ancestry Panel b output"
        )
    (
        ancestry_pairwise_results,
        ancestry_comparisons,
    ) = pairwise_firth_ancestry_tests(
        df,
        genes,
        ancestry_groups,
    )

    significant_genes = set(
        pairwise_results.loc[
            pairwise_results[
                "significant_holm_0.05"
            ].eq(1),
            "gene",
        ]
    )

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
            0.78,   # cohort-label / legend breathing room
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
                    COHORT_COLORS[
                        cohort
                    ]
                ),
                edgecolor="white",
                linewidth=0.35,
            )
        )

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

    track_label(
        ax_cohort,
        "Cohort",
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
            COHORT_COLORS[
                cohort
            ]
            for cohort
            in df["cohort"]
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
    # PANEL B
    # =========================================================================

    ranked_bottom = sorted(
        genes,
        key=lambda gene: (
            -int(
                totals[
                    gene
                ]
            ),
            genes.index(
                gene
            ),
        ),
    )

    requested_bottom_genes = set(
        ranked_bottom[
            :bottom_top_n
        ]
    )

    selected_bottom = [
        gene
        for gene in ranked_bottom
        if (
            gene in requested_bottom_genes
            or gene in significant_genes
        )
    ]

    # -------------------------------------------------------------------------
    # Dynamic Panel b percentage axis
    # -------------------------------------------------------------------------

    bottom_percentages = {
        (gene, cohort):
            100.0
            * int(
                df.loc[
                    df["cohort"]
                    == cohort,
                    f"__{gene}_summary",
                ]
                .notna()
                .sum()
            )
            / int(
                (
                    df["cohort"]
                    == cohort
                ).sum()
            )
        for gene in selected_bottom
        for cohort in COHORT_ORDER
    }

    significant_comparisons = {
        gene:
            pairwise_results.loc[
                pairwise_results["gene"].eq(gene)
                & pairwise_results[
                    "significant_holm_0.05"
                ].eq(1)
            ]
            .set_index(
                ["cohort_a", "cohort_b"]
            )
        for gene in selected_bottom
    }

    maximum_panel_b_content = max(
        max(
            bottom_percentages[
                (gene, cohort)
            ]
            for cohort in COHORT_ORDER
        )
        + (
            SIGNIFICANCE_LINE_BASE_OFFSET
            + SIGNIFICANCE_TOP_PADDING
            + SIGNIFICANCE_LEVEL_SPACING
            * (
                len(
                    significant_comparisons[
                        gene
                    ]
                )
                - 1
            )
            if len(
                significant_comparisons[
                    gene
                ]
            )
            else 0.0
        )
        for gene in selected_bottom
    )

    bottom_axis_max = max(
        50.0,
        float(
            np.ceil(
                maximum_panel_b_content
                / 10.0
            )
            * 10.0
        ),
    )

    centers = np.arange(
        len(
            selected_bottom
        ),
        dtype=float,
    )

    offsets = {
        "TW": -0.26,
        "TCGA": 0.0,
        "Mutographs": 0.26,
    }

    bar_width = 0.205

    ax_bottom.set_xlim(
        -0.55,
        len(
            selected_bottom
        )
        - 0.45,
    )

    # Keep the 0-50% range when possible; expand by 10% ticks only
    # when the observed cohort frequency would otherwise be clipped.
    ax_bottom.set_ylim(
        0,
        bottom_axis_max,
    )

    ax_bottom.set_xticks([])

    ax_bottom.set_yticks(
        np.arange(
            0.0,
            bottom_axis_max
            + 0.1,
            10.0,
        )
    )

    ax_bottom.tick_params(
        axis="y",
        labelsize=5.0,
        pad=1.5,
    )

    ax_bottom.set_ylabel(
        "% of cohort",
        fontsize=5.2,
        labelpad=2,
    )

    ax_bottom.text(
        0.995,
        0.985,
        PANEL_B_COVARIATE_LABEL,
        transform=ax_bottom.transAxes,
        ha="right",
        va="top",
        fontsize=4.3,
        color="0.30",
    )

    ax_bottom.grid(False)

    for spine in (
        "top",
        "right",
        "bottom",
    ):

        ax_bottom.spines[
            spine
        ].set_visible(False)

    ax_bottom.spines[
        "left"
    ].set_linewidth(0.5)

    # -------------------------------------------------------------------------
    # Cohort labels underneath panel b
    # -------------------------------------------------------------------------

    ax_bottom_labels.set_xlim(
        ax_bottom.get_xlim()
    )

    ax_bottom_labels.set_ylim(
        0,
        1,
    )

    strip_axis(
        ax_bottom_labels
    )

    for (
        gene_index,
        gene,
    ) in enumerate(
        selected_bottom
    ):

        center = centers[
            gene_index
        ]

        ax_bottom.text(
            center,
            1.04,
            gene,
            transform=(
                ax_bottom
                .get_xaxis_transform()
            ),
            ha="center",
            va="bottom",
            fontsize=5.1,
            fontstyle="italic",
            fontweight="normal",
            clip_on=False,
        )

        for cohort in COHORT_ORDER:

            sub = df[
                df["cohort"]
                == cohort
            ]

            value_counts = (
                sub[
                    f"__{gene}_summary"
                ]
                .value_counts(
                    dropna=True
                )
            )

            x_position = (
                center
                + offsets[
                    cohort
                ]
            )

            bottom = 0.0

            for mechanism in MECHANISM_ORDER:

                percentage = (
                    100.0
                    * int(
                        value_counts.get(
                            mechanism,
                            0,
                        )
                    )
                    / len(sub)
                )

                if percentage > 0:

                    ax_bottom.bar(
                        x_position,
                        percentage,
                        bottom=bottom,
                        width=bar_width,
                        color=(
                            MECHANISM_COLORS[
                                mechanism
                            ]
                        ),
                        edgecolor="white",
                        linewidth=0.25,
                    )

                bottom += percentage

            ax_bottom_labels.text(
                x_position,
                0.98,
                cohort,
                ha="center",
                va="top",
                rotation=90,
                fontsize=5.0,
                color="black",
            )

        bar_height = max(
            bottom_percentages[
                (gene, cohort)
            ]
            for cohort in COHORT_ORDER
        )
        significance_level = 0

        for cohort_a, cohort_b in PAIRWISE_COHORT_COMPARISONS:
            if (
                cohort_a,
                cohort_b,
            ) not in significant_comparisons[gene].index:
                continue

            x_a = center + offsets[cohort_a]
            x_b = center + offsets[cohort_b]
            comparison_line_y = (
                bar_height
                + SIGNIFICANCE_LINE_BASE_OFFSET
                + significance_level
                * SIGNIFICANCE_LEVEL_SPACING
            )

            ax_bottom.plot(
                [x_a, x_b],
                [comparison_line_y, comparison_line_y],
                color="black",
                linewidth=0.55,
                solid_capstyle="butt",
                clip_on=False,
            )
            ax_bottom.text(
                (x_a + x_b) / 2.0,
                comparison_line_y
                + SIGNIFICANCE_TEXT_OFFSET,
                significant_comparisons[gene].loc[
                    (cohort_a, cohort_b),
                    "figure_mark",
                ],
                ha="center",
                va="bottom",
                fontsize=5.1,
                fontweight="normal",
                color="black",
                clip_on=False,
            )
            significance_level += 1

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
        "Mechanism",
        strict_items,

        x=left_legend_x,
        y=0.97,

        group_width=left_legend_width,

        columns=2,
        column_width=0.185,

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

        statuses = df.loc[
            df[
                f"__{gene}_summary"
            ]
            == "Multiple mechanisms",
            [
                "sample_original",
                f"{gene}_status",
            ],
        ]

        for (
            _,
            row,
        ) in statuses.iterrows():

            if "+" not in clean(
                row[
                    f"{gene}_status"
                ]
            ):

                raise AssertionError(
                    f"{gene} was classified as "
                    "Multiple mechanisms without "
                    "an explicit '+' status"
                )

            multi_rows.append(
                (
                    f"{row['sample_original']}"
                    f"\t{gene}"
                    f"\t{row[f'{gene}_status']}"
                )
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

    pairwise_results.to_csv(
        paths["pairwise_firth"],
        sep="\t",
        index=False,
    )

    plt.close(
        fig
    )

    (
        paths["ancestry_png"],
        paths["ancestry_pdf"],
    ) = make_ancestry_panel_b_figure(
        df=df,
        genes=genes,
        pairwise_results=ancestry_pairwise_results,
        comparisons=ancestry_comparisons,
        ancestry_groups=ancestry_groups,
        output_prefix=output_prefix,
        bottom_top_n=bottom_top_n,
        dpi=dpi,
    )

    for key in [
        "png",
        "pdf",
        "svg",
        "pairwise_firth",
        "ancestry_png",
        "ancestry_pdf",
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

    paths[
        "validation"
    ].write_text(
        "\n".join(
            [
                "OSCC Figure 2 validation report",

                "Authored size: 183 x 168 mm",

                f"Samples: {len(df)}",

                (
                    "Displayed genes: "
                    f"{len(genes)}"
                ),

                f"TSGs: {tsg_count}",

                (
                    "Oncogenes: "
                    f"{len(genes) - tsg_count}"
                ),

                (
                    "One solid strict summary category "
                    "per matrix cell: PASS"
                ),

                (
                    "Explicit multi-mechanism statuses "
                    "use purple: PASS"
                ),

                (
                    "Status/profile joins: PASS"
                ),

                (
                    "Age metadata track: PASS"
                ),

                (
                    "Tumor purity covariate: PASS"
                ),

                (
                    "Binary ever/never smoking covariate: PASS; "
                    "alcohol is metadata only"
                ),

                (
                    "Strict status parsing versus "
                    "binary flags: PASS"
                ),

                (
                    "Pooled mechanism totals: PASS"
                ),

                (
                    "Matrix/right-bar row alignment: PASS"
                ),

                (
                    "Pooled patient-count axis "
                    "starts at zero: PASS"
                ),

                (
                    "Panel b y-axis contains all bars "
                    "and significance brackets: PASS"
                ),

                (
                    "Panel b pairwise method: three direct Firth logistic "
                    "regressions per gene; no omnibus test; "
                    "covariates=age+sex+tumor_purity+ever_smoking; "
                    "test=penalized LRT; "
                    "multiplicity=Holm across the three cohort pairs within "
                    "each gene only; no correction across genes"
                ),

                (
                    "Ancestry Panel b groups: "
                    + ",".join(ancestry_groups)
                ),

                (
                    "Ancestry Panel b pairwise method: direct Firth logistic "
                    "regressions for all recognized ancestry pairs; "
                    "covariates=age+sex+tumor_purity+ever_smoking; "
                    "test=penalized LRT; multiplicity=Holm across ancestry "
                    "pairs within each gene only; no correction across genes"
                ),

                (
                    "Panel b genes shown: "
                    f"{len(selected_bottom)} "
                    f"(requested top {bottom_top_n} plus all significant genes)"
                ),

                (
                    "Panel b significant genes: "
                    + (
                        ",".join(
                            gene
                            for gene in ranked_bottom
                            if gene in significant_genes
                        )
                        if significant_genes
                        else "None"
                    )
                ),

                (
                    "Pairwise Firth model convergence: "
                    f"{int(pairwise_results['model_converged'].sum())}/"
                    f"{len(pairwise_results)}"
                ),

                (
                    "Legend headings are centered "
                    "over full-width category rules: PASS"
                ),

                (
                    "Output checks: PASS"
                ),

                "",

                "Significant adjusted pairwise comparisons:",

                *(
                    [
                        (
                            f"{row.gene}\t{row.cohort_a}_vs_{row.cohort_b}"
                            f"\thigher={row.higher_adjusted_frequency}"
                            f"\tOR_for_{row.cohort_a}={row.cohort_a_odds_ratio:.6g}"
                            f"\tp={row.p_value_penalized_lrt:.6g}"
                            f"\tp_holm={row.p_value_holm_within_gene:.6g}"
                            f"\t{row.figure_mark}"
                        )
                        for row in pairwise_results.loc[
                            pairwise_results[
                                "significant_holm_0.05"
                            ].eq(1)
                        ].itertuples()
                    ]
                    or ["None"]
                ),

                "",

                "Explicit multi-mechanism calls:",

                *(
                    multi_rows
                    if multi_rows
                    else ["None"]
                ),
            ]
        )
        + "\n"
    )

    for path in paths.values():

        print(
            f"Wrote: {path}"
        )


# =============================================================================
# Command-line arguments
# =============================================================================

def parse_args() -> argparse.Namespace:

    parser = argparse.ArgumentParser(
        description=__doc__,
    )

    parser.add_argument(
        "--status-tw",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--status-tcga",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--status-Mutographs",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--profile-tw",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--profile-tcga",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--profile-Mutographs",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--output-prefix",
        type=Path,
        default=Path(
            "OSCC_Figure2_final"
        ),
    )

    parser.add_argument(
        "--minimum-strict-count",
        type=int,
        default=3,
    )

    parser.add_argument(
        "--bottom-top-n",
        type=int,
        default=10,
    )

    parser.add_argument(
        "--dpi",
        type=int,
        default=400,
    )

    return parser.parse_args()


# =============================================================================
# Main
# =============================================================================

def main() -> None:

    args = parse_args()

    if (
        args.minimum_strict_count
        < 1
    ):
        raise ValueError(
            "--minimum-strict-count "
            "must be >= 1"
        )

    if (
        args.bottom_top_n
        < 1
    ):
        raise ValueError(
            "--bottom-top-n "
            "must be >= 1"
        )

    status_paths = {
        "TW":
            args.status_tw,

        "TCGA":
            args.status_tcga,

        "Mutographs":
            args.status_Mutographs,
    }

    profile_paths = {
        "TW":
            args.profile_tw,

        "TCGA":
            args.profile_tcga,

        "Mutographs":
            args.profile_Mutographs,
    }

    (
        df,
        roles,
        genes,
    ) = assemble_data(
        status_paths=status_paths,
        profile_paths=profile_paths,
        minimum_strict_count=(
            args.minimum_strict_count
        ),
    )

    make_figure(
        df=df,
        roles=roles,
        genes=genes,
        output_prefix=(
            args.output_prefix
        ),
        bottom_top_n=(
            args.bottom_top_n
        ),
        dpi=args.dpi,
    )


if __name__ == "__main__":
    main()
