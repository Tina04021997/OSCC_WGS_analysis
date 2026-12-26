#!/usr/bin/env python3
"""
Combine per-sample ASCAT '*.segments.txt' files into one multi-sample
file per cohort, then run SigProfilerMatrixGenerator's CNV matrix
generator (file_type="ASCAT") on each cohort.

Expected ASCAT segment file columns:
    sample  chr  startpos  endpos  nMajor  nMinor

The internal 'sample' column in the segment files may carry extra
suffixes not present in the sample list (e.g. "HNC9011_OC",
"PD52670_A_tumor"). Any suffix in CLEAN_SUFFIXES is stripped from the
'sample' column for every cohort before samples are combined.
"""

import os
import re

import pandas as pd
from SigProfilerMatrixGenerator.scripts import CNVMatrixGenerator as scna

BASE = "/path/to/OSCC_project"

# Suffixes seen in the internal 'sample' column that are NOT part of the
# real sample ID and should be removed from every cohort.
CLEAN_SUFFIXES = ["_OC", "_tumor"]

COHORTS = {
    "TW": {
        "sample_list": f"{BASE}/TW.txt",
        "segments_dir": f"{BASE}/CN_signature/TW_OSCC/ASCAT_segments",
    },
    "TCGA": {
        "sample_list": f"{BASE}/TCGA.txt",
        "segments_dir": f"{BASE}/CN_signature/TCGA_OSCC/ASCAT_segments",
    },
    "Mutograph": {
        "sample_list": f"{BASE}/Mutograph.txt",
        "segments_dir": f"{BASE}/CN_signature/Mutograph_OSCC/ASCAT_segments",
    },
}

OUTPUT_ROOT = f"{BASE}/CN_signature/SPMG_output"

EXPECTED_COLS = ["sample", "chr", "startpos", "endpos", "nMajor", "nMinor"]


def read_sample_list(path):
    with open(path) as fh:
        return [line.strip() for line in fh if line.strip()]


def find_segment_file(sample, segments_dir):
    """Locate the segments file for a given sample name.

    Matches:
      - an exact "{sample}.segments.txt"
      - "{sample}_<anything>.segments.txt" (e.g. suffixes like _OC, _tumor)

    Requires an underscore (or nothing) immediately after the sample
    name so "HNC3186" does not accidentally match "HNC31860_tumor...".
    """
    exact = os.path.join(segments_dir, f"{sample}.segments.txt")
    if os.path.exists(exact):
        return exact

    pattern = re.compile(rf"^{re.escape(sample)}(_.*)?\.segments\.txt$")
    candidates = sorted(f for f in os.listdir(segments_dir) if pattern.match(f))

    if len(candidates) == 1:
        return os.path.join(segments_dir, candidates[0])
    if len(candidates) > 1:
        raise ValueError(f"Multiple segment files match sample '{sample}': {candidates}")
    raise FileNotFoundError(f"No segment file found for sample '{sample}' in {segments_dir}")


def clean_sample_names(series, suffixes):
    for suf in suffixes:
        series = series.str.replace(suf, "", regex=False)
    return series


def build_cohort_file(cohort_name, config, out_dir):
    samples = read_sample_list(config["sample_list"])
    segments_dir = config["segments_dir"]

    frames = []
    missing = []
    mismatches = []

    for sample in samples:
        try:
            path = find_segment_file(sample, segments_dir)
        except FileNotFoundError:
            missing.append(sample)
            continue

        df = pd.read_csv(path, sep="\t")
        df.columns = [c.strip() for c in df.columns]
        if list(df.columns) != EXPECTED_COLS:
            raise ValueError(f"Unexpected columns in {path}: {list(df.columns)}")

        df["sample"] = clean_sample_names(df["sample"].astype(str), CLEAN_SUFFIXES)

        cleaned_names = set(df["sample"].unique())
        if cleaned_names != {sample}:
            mismatches.append((sample, path, cleaned_names))

        frames.append(df)

    if missing:
        print(f"[{cohort_name}] WARNING: {len(missing)} sample(s) had no matching segment file:")
        for m in missing:
            print(f"    {m}")

    if mismatches:
        print(f"[{cohort_name}] WARNING: {len(mismatches)} sample(s) had a cleaned 'sample' "
              f"column that didn't match the sample-list entry after stripping "
              f"{CLEAN_SUFFIXES}:")
        for sample, path, cleaned_names in mismatches:
            print(f"    list entry '{sample}' -> found {cleaned_names} in {path}")

    if not frames:
        raise RuntimeError(f"[{cohort_name}] No segment files were loaded - check paths/sample list.")

    combined = pd.concat(frames, ignore_index=True)

    os.makedirs(out_dir, exist_ok=True)
    combined_path = os.path.join(out_dir, f"{cohort_name}.ASCAT.tsv")
    combined.to_csv(combined_path, sep="\t", index=False)
    print(
        f"[{cohort_name}] wrote combined file: {combined_path} "
        f"({combined['sample'].nunique()} samples, {len(combined)} segments)"
    )

    return combined_path


def run_spmg(cohort_name, combined_path, out_dir):
    scna.generateCNVMatrix(
        file_type="ASCAT",
        input_file=combined_path,
        project=cohort_name,
        output_path=out_dir,
    )
    print(f"[{cohort_name}] SigProfilerMatrixGenerator finished -> {out_dir}")


def main():
    for cohort_name, config in COHORTS.items():
        out_dir = os.path.join(OUTPUT_ROOT, cohort_name)
        combined_path = build_cohort_file(cohort_name, config, out_dir)
        run_spmg(cohort_name, combined_path, out_dir)


if __name__ == "__main__":
    main()
