#!/usr/bin/env python3
"""
test_12Mb_homdel.py

Scan ASCAT segment files across multiple OSCC cohorts and flag any segment
where total copy number == 0 (homozygous deletion) AND segment length exceeds
a given size threshold (default 12 Mb).

Handles two common ASCAT-derived column layouts automatically:
  Format A (raw ASCAT output):  sample, chr, startpos, endpos, nMajor, nMinor
                                 -> total CN = nMajor + nMinor
  Format B (pre-summed CN):     sample, chromosome/chr, start, end, segVal/total_cn/CN
                                 -> total CN = that column directly

Auto-detects delimiter (tab or comma) and column-name variants. Files that
don't match either layout are skipped with a warning rather than crashing
the whole run.

USAGE:
    python test_12Mb_homdel.py

    Edit COHORT_DIRS below to point at the three cohort directories, then run.
    Output: a summary CSV listing every qualifying segment, plus a per-patient
    flag file, both written next to this script (or to OUTDIR if set).
"""

import os
import re
import glob
import sys
import pandas as pd

# ---------------------------------------------------------------------------
# CONFIGURATION -- edit these paths
# ---------------------------------------------------------------------------

COHORT_DIRS = {
    "Mutograph_OSCC": "/path/to/OSCC_project/CN_signature/Mutograph_OSCC/ASCAT_segments",
    "TCGA_OSCC":       "/path/to/OSCC_project/CN_signature/TCGA_OSCC/ASCAT_segments",
    "TW_OSCC":         "/path/to/OSCC_project/CN_signature/TW_OSCC",
}

LENGTH_THRESHOLD_BP = 12_000_000   # "over 12Mb" -- strictly greater than this
# LENGTH_THRESHOLD_BP = 12 * 1_000_000  # equivalent, spelled out

OUTDIR = "."   # where to write the two output CSVs; "." = current directory

# File patterns to search for within each cohort directory (recursive).
# Add more patterns here if the filenames don't match any of these.
FILE_PATTERNS = ["*.txt"]

# ---------------------------------------------------------------------------
# Column name variants we know how to recognize
# ---------------------------------------------------------------------------

SAMPLE_COL_CANDIDATES = ["sample", "Sample", "SampleID", "sample_id", "Sample_ID", "SAMPLE"]
CHR_COL_CANDIDATES    = ["chr", "chrom", "chromosome", "Chr", "Chromosome", "CHR"]
START_COL_CANDIDATES  = ["startpos", "start", "Start", "start_position", "StartPos", "START"]
END_COL_CANDIDATES    = ["endpos", "end", "End", "end_position", "EndPos", "END"]
NMAJOR_COL_CANDIDATES = ["nMajor", "nmajor", "n_major", "Nmajor", "major_cn", "Major"]
NMINOR_COL_CANDIDATES = ["nMinor", "nminor", "n_minor", "Nminor", "minor_cn", "Minor"]
TOTALCN_COL_CANDIDATES = [
    "segVal", "SegVal", "total_cn", "total_copy_number", "CN", "cn",
    "copy_number", "CopyNumber", "TotalCN", "Total_CN",
]


def _find_col(columns, candidates):
    """Return the first candidate name present in columns, or None."""
    col_set = set(columns)
    for c in candidates:
        if c in col_set:
            return c
    return None


def load_and_standardize(filepath, verbose=False):
    """
    Load a segment file and return a standardized DataFrame with columns:
    sample, chr, start, end, total_cn
    Returns None (with a printed warning) if the file can't be interpreted.
    """
    # Peek at the raw header line ourselves first, rather than relying solely
    # on pandas' delimiter sniffing -- this lets us detect the common R
    # write.table row-name issue (header has one fewer field than data rows).
    opener = None
    try:
        if filepath.endswith(".gz"):
            import gzip
            opener = gzip.open(filepath, "rt")
        else:
            opener = open(filepath, "rt")
        header_line = opener.readline()
        first_data_line = opener.readline()
    except Exception as e:
        print(f"  [SKIP] Could not open {filepath}: {e}")
        return None
    finally:
        if opener is not None:
            opener.close()

    # crude delimiter guess from the header line: prefer tab, else comma, else whitespace
    if "\t" in header_line:
        sep_guess = "\t"
    elif "," in header_line:
        sep_guess = ","
    else:
        sep_guess = r"\s+"

    n_header_fields = len(re.split(sep_guess, header_line.strip()))
    n_data_fields = len(re.split(sep_guess, first_data_line.strip())) if first_data_line else n_header_fields

    if n_data_fields == n_header_fields + 1:
        print(f"  [WARNING] {filepath}: header has {n_header_fields} fields but first data "
              f"row has {n_data_fields}. This looks like an R write.table row-name column "
              f"with no header entry. Re-reading with index_col=0 to compensate.")
        index_col = 0
    else:
        index_col = None

    try:
        df = pd.read_csv(filepath, sep=sep_guess, engine="python", dtype=str,
                          index_col=index_col)
    except Exception as e:
        print(f"  [SKIP] Could not read {filepath} with detected separator "
              f"({sep_guess!r}): {e}")
        return None

    if df.empty or df.shape[1] < 2:
        print(f"  [SKIP] {filepath}: file empty or unparseable")
        return None

    # Strip stray quote characters from column names and string cells
    # (common artifact of R write.table with default quote=TRUE)
    df.columns = [c.strip().strip('"').strip("'") for c in df.columns]
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].str.strip().str.strip('"').str.strip("'")

    if verbose:
        print(f"  [PREVIEW] {filepath}")
        print(f"    detected separator: {sep_guess!r}, index_col: {index_col}")
        print(f"    columns: {list(df.columns)}")
        print(df.head(5).to_string())

    cols = list(df.columns)

    sample_col = _find_col(cols, SAMPLE_COL_CANDIDATES)
    chr_col    = _find_col(cols, CHR_COL_CANDIDATES)
    start_col  = _find_col(cols, START_COL_CANDIDATES)
    end_col    = _find_col(cols, END_COL_CANDIDATES)

    if chr_col is None or start_col is None or end_col is None:
        print(f"  [SKIP] {filepath}: could not identify chr/start/end columns "
              f"(found columns: {cols})")
        return None

    # Determine total copy number: either pre-summed, or nMajor+nMinor
    total_col = _find_col(cols, TOTALCN_COL_CANDIDATES)
    nmajor_col = _find_col(cols, NMAJOR_COL_CANDIDATES)
    nminor_col = _find_col(cols, NMINOR_COL_CANDIDATES)

    out = pd.DataFrame()
    out["chr"] = df[chr_col].astype(str)
    out["start"] = pd.to_numeric(df[start_col], errors="coerce")
    out["end"] = pd.to_numeric(df[end_col], errors="coerce")

    if total_col is not None:
        out["total_cn"] = pd.to_numeric(df[total_col], errors="coerce")
    elif nmajor_col is not None and nminor_col is not None:
        nmaj = pd.to_numeric(df[nmajor_col], errors="coerce")
        nmin = pd.to_numeric(df[nminor_col], errors="coerce")
        out["total_cn"] = nmaj + nmin
    else:
        print(f"  [SKIP] {filepath}: could not find total CN column or "
              f"nMajor/nMinor pair (found columns: {cols})")
        return None

    # Sample column: if present in file, use it; otherwise fall back to filename
    if sample_col is not None:
        out["sample"] = df[sample_col].astype(str)
    else:
        stem = os.path.basename(filepath)
        stem = re.sub(r"\.(segments?)?\.?(txt|tsv|csv)(\.gz)?$", "", stem, flags=re.IGNORECASE)
        out["sample"] = stem
        print(f"  [INFO] {filepath}: no sample column found, using filename-derived "
              f"sample ID '{stem}' for all rows")

    out = out.dropna(subset=["start", "end", "total_cn"])
    return out[["sample", "chr", "start", "end", "total_cn"]]


def find_segment_files(directory):
    """Recursively find candidate segment files under directory."""
    files = []
    for pattern in FILE_PATTERNS:
        files.extend(glob.glob(os.path.join(directory, "**", pattern), recursive=True))
    return sorted(set(files))


def main():
    all_hits = []
    files_scanned = 0
    files_skipped = 0

    for cohort, directory in COHORT_DIRS.items():
        print(f"\n=== Cohort: {cohort} ===")
        if not os.path.isdir(directory):
            print(f"  [WARNING] Directory not found: {directory} -- skipping cohort")
            continue

        files = find_segment_files(directory)
        print(f"  Found {len(files)} candidate file(s)")

        for f in files:
            df = load_and_standardize(f)
            files_scanned += 1
            if df is None:
                files_skipped += 1
                continue

            df["length_bp"] = df["end"] - df["start"] + 1
            hits = df[(df["total_cn"] == 0) & (df["length_bp"] > LENGTH_THRESHOLD_BP)].copy()

            if not hits.empty:
                hits["cohort"] = cohort
                hits["source_file"] = f
                hits["length_mb"] = hits["length_bp"] / 1_000_000
                all_hits.append(hits)

    print(f"\nFiles scanned: {files_scanned}, skipped: {files_skipped}")

    if not all_hits:
        print("\nNo segments found with total_cn == 0 and length > "
              f"{LENGTH_THRESHOLD_BP / 1e6:.0f} Mb across all cohorts.")
        return

    result = pd.concat(all_hits, ignore_index=True)
    result = result[["cohort", "sample", "chr", "start", "end", "length_bp",
                      "length_mb", "total_cn", "source_file"]]
    result = result.sort_values(["cohort", "sample", "chr", "start"])

    segments_out = os.path.join(OUTDIR, "large_homdel_segments.csv")
    result.to_csv(segments_out, index=False)

    per_patient = (
        result.groupby(["cohort", "sample"])
        .agg(n_qualifying_segments=("chr", "count"),
             max_segment_mb=("length_mb", "max"),
             chromosomes_affected=("chr", lambda x: ",".join(sorted(set(x)))))
        .reset_index()
        .sort_values(["cohort", "sample"])
    )
    patients_out = os.path.join(OUTDIR, "patients_with_large_homdel.csv")
    per_patient.to_csv(patients_out, index=False)

    print(f"\nFound {len(result)} qualifying segment(s) across "
          f"{per_patient.shape[0]} unique patient(s).")
    print(f"  Segment-level detail: {segments_out}")
    print(f"  Per-patient summary:  {patients_out}")
    print("\nPer-patient summary:")
    print(per_patient.to_string(index=False))


def preview_one_file(filepath):
    """
    Diagnostic mode: load ONE real file and show exactly how it was parsed,
    without running the full batch. Use this first on a real file before
    trusting the full run.
    """
    print(f"Raw first 3 lines of {filepath}:")
    opener = None
    try:
        if filepath.endswith(".gz"):
            import gzip
            opener = gzip.open(filepath, "rt")
        else:
            opener = open(filepath, "rt")
        for i in range(3):
            line = opener.readline()
            if not line:
                break
            print(f"  {i}: {line.rstrip()}")
    finally:
        if opener is not None:
            opener.close()

    print()
    df = load_and_standardize(filepath, verbose=True)
    if df is None:
        print("\n[RESULT] File could not be standardized -- see warnings above.")
        return
    df["length_bp"] = df["end"] - df["start"] + 1
    print("\nStandardized + length-computed preview:")
    print(df.head(10).to_string())
    print(f"\nRows with total_cn == 0: {(df['total_cn'] == 0).sum()} / {len(df)}")
    print(f"Rows with length_bp > {LENGTH_THRESHOLD_BP}: "
          f"{(df['length_bp'] > LENGTH_THRESHOLD_BP).sum()} / {len(df)}")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--preview":
        preview_one_file(sys.argv[2])
    else:
        main()
