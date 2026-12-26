#!/usr/bin/env python3
"""Inputs that are derived inside Figures/ from the original files (nothing outside Figures/ is written).

    python build_derived_inputs.py

1  Profile tables with one mutation burden definition
   The column "TMB (per Mb)" of the original profile tables holds the raw mutation count (rows of the
   final VCF, not divided by anything). Here the column is recomputed for all 343 tumours as
       TMB = (SBS + indels) / 3,300 Mb
   the definition of Figure 1 (SBS and indel totals of the signature matrices). The four hypermutated
   tumours are not in the matrices: their SBS + indel count is the number of PASS rows of their MAF, as
   collected for dN/dS (dNdS_PIK3CA_domains/out/dnds_mutations.tsv.gz); for the other 339 tumours that
   count equals the matrix total exactly, which is checked below.
       inputs/profiles_source/   the three profile tables, byte-identical copies of the originals
       inputs/profiles/          the same tables with only the column "TMB (per Mb)" replaced
       inputs/derived/tmb_per_tumour.tsv   counts, both TMB values and the denominator the profile used
   Only the bytes of that field are replaced; every other byte of the tables is unchanged (checked below).

2  Doublet matrix and doublet signature activities with the tumours that have no doublet substitution
   SigProfilerMatrixGenerator leaves a tumour without any doublet substitution out of the DBS78 matrix,
   so it is also missing from the DBS activities. Such a tumour has 0 doublets and 0 mutations of every
   DBS signature; it is added with zeros so that it is counted as 0 and not as missing.
       inputs/derived/DBS78_matrix_with_zero_tumours.all
       inputs/derived/DBS78_activities_with_zero_tumours.txt

3  Analysis sets
   Figure1/audit/sample_reconciliation.csv lists which tumours are in the SBS, CN and SV signature
   analyses and in the driver analysis. Here the three signature columns are read again from the
   matrices the figures use.
       inputs/derived/sample_reconciliation.csv   same layout as the original

INPUT (originals, relative to the project folder Cancer_NIH_TCGA_Mutograph/)
    profile_TW_OSCC.txt, profile_TCGA_OSCC.txt, profile_Mutograph_OSCC.txt
    Figure4/SBS/SBS96_merged_OSCC_raw.all, Figure4/ID/ID83_concatenated_OSCC.all, Figure4/DBS/DBS78_concatenated_OSCC.all
    dNdS_PIK3CA_domains/out/dnds_mutations.tsv.gz
    Figure1/audit/sample_reconciliation.csv
    CN_signature/SPMG_output/OSCC.CNV48.matrix.tsv, SV_signature/SPMG_output/OSCC/OSCC.SV32.matrix.tsv
    Mutational_signature/output_extractor_OSCC_DBS78/DBS78/Suggested_Solution/COSMIC_DBS78_Decomposed_Solution/Activities/COSMIC_DBS78_Activities.txt
HNC3844 is never used.
"""
import re
import shutil
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
IN = HERE / "inputs"
SOURCE, PROFILES, DERIVED = IN / "profiles_source", IN / "profiles", IN / "derived"
PROFILE_FILES = {"TW": "profile_TW_OSCC.txt", "TCGA": "profile_TCGA_OSCC.txt", "Mutographs": "profile_Mutograph_OSCC.txt"}
TMB_COLUMN = "TMB (per Mb)"
GENOME_MB = 3300.0
HYPERMUTATORS = ("TCGA-F7-A624", "TCGA-D6-6516", "PD52703", "PD54138")      # not in the signature matrices
SBS_MATRIX = PROJECT / "Figure4/SBS/SBS96_merged_OSCC_raw.all"
ID_MATRIX = PROJECT / "Figure4/ID/ID83_concatenated_OSCC.all"
DBS_MATRIX = PROJECT / "Figure4/DBS/DBS78_concatenated_OSCC.all"
DBS_ACTIVITIES = PROJECT / ("Mutational_signature/output_extractor_OSCC_DBS78/DBS78/Suggested_Solution/"
                            "COSMIC_DBS78_Decomposed_Solution/Activities/COSMIC_DBS78_Activities.txt")
MAF_MUTATIONS = PROJECT / "dNdS_PIK3CA_domains/out/dnds_mutations.tsv.gz"
COUNTS_CACHE = DERIVED / "maf_mutation_counts.tsv"
RECONCILIATION = PROJECT / "Figure1/audit/sample_reconciliation.csv"
CN_MATRIX = PROJECT / "CN_signature/SPMG_output/OSCC.CNV48.matrix.tsv"
SV_MATRIX = PROJECT / "SV_signature/SPMG_output/OSCC/OSCC.SV32.matrix.tsv"
SV_NAME = {"HNC4041_2": "HNC4041", "HNC4046_2": "HNC4046"}     # two TW tumours carry a suffix in the SV matrix (as in the signature module)


def stop(message: str) -> None:
    sys.exit(f"STOPPED: {message}")


def norm(value) -> str:
    s = re.sub(r"_final$", "", str(value).strip())
    s = re.sub(r"_(tumou?r|normal)(_recal)?$", "", s, flags=re.I)
    return re.sub(r"_A$", "", s)


def matrix_totals(path: Path) -> pd.Series:
    m = pd.read_csv(path, sep="\t", index_col=0)
    names = [norm(c) for c in m.columns]
    if len(set(names)) != len(names) or "HNC3844" in names:
        stop(f"{path.name}: duplicated tumours or HNC3844")
    totals = m.sum()
    totals.index = names
    return totals


def maf_counts() -> pd.Series:
    """PASS SNV and indel rows per tumour in the MAFs (the table collected for dN/dS); kept in a small file."""
    if COUNTS_CACHE.exists() and COUNTS_CACHE.stat().st_mtime > MAF_MUTATIONS.stat().st_mtime:
        return pd.read_csv(COUNTS_CACHE, sep="\t", index_col=0)["maf_rows"]
    ids = pd.read_csv(MAF_MUTATIONS, sep="\t", usecols=["sampleID"], dtype=str)["sampleID"].map(norm)
    counts = ids.value_counts().sort_index().rename("maf_rows")
    counts.index.name = "patient"
    counts.to_frame().to_csv(COUNTS_CACHE, sep="\t")
    return counts


def field_spans(text: str) -> list[list[tuple[int, int]]]:
    """Start and end offset of every field of every record of a tab-separated text in which a field may be
    quoted (a quoted field can hold tabs and line breaks; "" is a quote). Nothing is interpreted or rewritten."""
    records, fields, start, quoted, i, n = [], [], 0, False, 0, len(text)
    while i < n:
        ch = text[i]
        if quoted:
            if ch == '"':
                if i + 1 < n and text[i + 1] == '"':
                    i += 1
                else:
                    quoted = False
        elif ch == '"' and i == start:
            quoted = True
        elif ch == "\t":
            fields.append((start, i))
            start = i + 1
        elif ch in "\r\n":
            fields.append((start, i))
            records.append(fields)
            fields = []
            if ch == "\r" and i + 1 < n and text[i + 1] == "\n":
                i += 1
            start = i + 1
        i += 1
    if start < n or fields:
        fields.append((start, n))
        records.append(fields)
    return records


def profiles(tmb: pd.Series) -> pd.DataFrame:
    """Copies of the profile tables in which only the bytes of the TMB field of each row are replaced."""
    PROFILES.mkdir(parents=True, exist_ok=True)
    report = []
    for cohort, name in PROFILE_FILES.items():
        if (SOURCE / name).read_bytes() != (PROJECT / name).read_bytes():
            shutil.copy2(PROJECT / name, SOURCE / name)                 # the original changed: take it again
        text = (SOURCE / name).read_bytes().decode("utf-8")
        records = field_spans(text)
        header = [text[a:b] for a, b in records[0]]
        if header.count(TMB_COLUMN) != 1 or header[0] != "Patient":
            stop(f"{name}: expected one column '{TMB_COLUMN}' and the first column 'Patient'")
        j = header.index(TMB_COLUMN)
        out, last = [], 0
        for fields in records[1:]:
            if len(fields) != len(header):
                stop(f"{name}: a row with {len(fields)} fields, expected {len(header)}")
            patient = norm(text[fields[0][0]:fields[0][1]])
            if patient == "HNC3844":
                stop("HNC3844 is in a profile table")
            if patient not in tmb.index:
                stop(f"{name}: no mutation count for {patient}")
            a, b = fields[j]
            report.append(dict(patient=patient, cohort=cohort, TMB_profile_column=pd.to_numeric(text[a:b], errors="coerce")))
            out += [text[last:a], f"{tmb[patient]:.6f}".rstrip("0").rstrip(".")]
            last = b
        out.append(text[last:])
        new = "".join(out)
        (PROFILES / name).write_bytes(new.encode("utf-8"))
        # nothing but the TMB field differs: the same fields in the same places, read back from the new file
        again = field_spans(new)
        if len(again) != len(records):
            stop(f"{name}: the number of rows changed")
        for old_fields, new_fields in zip(records, again):
            old_values = [text[a:b] for k, (a, b) in enumerate(old_fields) if k != j]
            if old_values != [new[a:b] for k, (a, b) in enumerate(new_fields) if k != j]:
                stop(f"{name}: a cell outside '{TMB_COLUMN}' changed")
    return pd.DataFrame(report).set_index("patient")


def doublets(sbs_tumours: list[str]) -> list[str]:
    m = pd.read_csv(DBS_MATRIX, sep="\t", index_col=0)
    present = {norm(c) for c in m.columns}
    absent = [t for t in sbs_tumours if t not in present]
    if len(absent) > 5:
        stop(f"{len(absent)} tumours of the SBS matrix are not in the DBS matrix: expected a few tumours without doublets")
    for t in absent:
        m[t] = 0
    m.to_csv(DERIVED / "DBS78_matrix_with_zero_tumours.all", sep="\t")
    a = pd.read_csv(DBS_ACTIVITIES, sep="\t", index_col=0)
    a = a[a.index.notna() & (a.index.astype(str).str.strip() != "")]
    if {norm(i) for i in a.index} != present:
        stop("the DBS activity table and the DBS matrix list different tumours")
    for t in absent:
        a.loc[t] = 0
    a.to_csv(DERIVED / "DBS78_activities_with_zero_tumours.txt", sep="\t")
    return absent


def analysis_sets(sbs_tumours: list[str]) -> pd.DataFrame:
    """The table of analysis sets with the three signature columns read from the matrices."""
    t = pd.read_csv(RECONCILIATION, dtype=str)
    sets = ["SBS signatures", "CN signatures", "SV signatures", "Drivers (Fig 2)"]
    if list(t.columns) != ["patient", "cohort"] + sets + ["n_missing_from"] or len(t) != 343 or t["patient"].duplicated().any():
        stop(f"{RECONCILIATION.name}: layout is not the expected one (343 patients, four analysis sets)")
    ids = t["patient"].map(norm)
    if "HNC3844" in set(ids):
        stop("HNC3844 is in the analysis-set table")
    members = {"SBS signatures": set(sbs_tumours)}
    for name, path in (("CN signatures", CN_MATRIX), ("SV signatures", SV_MATRIX)):
        header = pd.read_csv(path, sep="\t", nrows=0)
        members[name] = {SV_NAME.get(str(c).strip(), norm(c)) for c in header.columns[1:]}
    before = {name: int((t[name].str.lower() == "yes").sum()) for name in sets}
    for name, inside in members.items():
        if not inside <= set(ids):
            stop(f"{name}: the matrix lists tumours that are not in the cohort: {sorted(inside - set(ids))[:5]}")
        t[name] = ["yes" if i in inside else "NO" for i in ids]
    if (t["Drivers (Fig 2)"].str.lower() != "yes").any():
        stop("a tumour is outside the driver analysis in the audit table")
    t["n_missing_from"] = (t[sets] != "yes").sum(axis=1).astype(str)
    t.to_csv(DERIVED / "sample_reconciliation.csv", index=False)
    after = {name: int((t[name] == "yes").sum()) for name in sets}
    print("analysis sets (tumours inside, audit file of 7 December -> current matrices): "
          + "; ".join(f"{name} {before[name]} -> {after[name]}" for name in sets))
    return t


def main() -> int:
    DERIVED.mkdir(parents=True, exist_ok=True)
    SOURCE.mkdir(parents=True, exist_ok=True)
    for name in PROFILE_FILES.values():
        if not (SOURCE / name).exists():
            shutil.copy2(PROJECT / name, SOURCE / name)
    sbs, indel, maf = matrix_totals(SBS_MATRIX), matrix_totals(ID_MATRIX), maf_counts()
    if set(sbs.index) != set(indel.index):
        stop("the SBS and ID matrices list different tumours")
    count = (sbs + indel).astype(float)
    if not (maf.reindex(count.index) == count).all():
        stop("SBS + indel totals of the matrices differ from the MAF row counts")
    if any(h in count.index for h in HYPERMUTATORS) or any(h not in maf.index for h in HYPERMUTATORS):
        stop("the hypermutated tumours are expected in the MAF table and not in the matrices")
    count = pd.concat([count, maf.reindex(list(HYPERMUTATORS)).astype(float)])
    tmb = count / GENOME_MB
    table = profiles(tmb)
    if len(table) != 343 or set(table.index) != set(tmb.index):
        stop(f"{len(table)} tumours in the profile tables, {len(tmb)} with a mutation count: expected the same 343")
    table["SBS"], table["indels"] = sbs.reindex(table.index), indel.reindex(table.index)
    table["SBS_plus_indels"] = count.reindex(table.index)
    table["count_source"] = ["MAF PASS rows (not in the matrices)" if p in HYPERMUTATORS else "SBS96 + ID83 matrix totals" for p in table.index]
    table["TMB_3300Mb"] = tmb.reindex(table.index)
    table["denominator_of_profile_column_Mb"] = table["SBS_plus_indels"] / table["TMB_profile_column"]
    table.to_csv(DERIVED / "tmb_per_tumour.tsv", sep="\t")
    absent = doublets(list(sbs.index))
    analysis_sets(list(sbs.index))
    print(f"profile tables written to {PROFILES.relative_to(HERE)}/ with TMB = (SBS + indels) / {GENOME_MB:g} Mb for {len(table)} tumours")
    raw = table["TMB_profile_column"] == table["SBS_plus_indels"]
    if raw.all():
        print("  the column of the original tables holds the raw mutation count: equal to SBS + indels in all "
              f"{len(table)} tumours (here it is divided by {GENOME_MB:g} Mb)")
    elif raw.any():
        stop(f"the column '{TMB_COLUMN}' of the original tables holds the raw count in {int(raw.sum())} tumours and another value in "
             f"{int((~raw).sum())}: {list(table.index[~raw][:5])}")
    for cohort in ([] if raw.all() else PROFILE_FILES):
        d = table.loc[table.cohort == cohort, "denominator_of_profile_column_Mb"]
        print(f"  {cohort}: denominator of the original column, median {d.median():.0f} Mb "
              f"(about 2,300 Mb in {int(d.between(2250, 2350).sum())} tumours, about 2,800 Mb in {int(d.between(2750, 2850).sum())}, other in "
              f"{int((~d.between(2250, 2350) & ~d.between(2750, 2850)).sum())})")
    print(f"tumours without a doublet substitution, added with zeros: {', '.join(absent) if absent else 'none'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
