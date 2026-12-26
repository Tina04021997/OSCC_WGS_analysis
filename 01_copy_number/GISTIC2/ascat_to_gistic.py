#!/usr/bin/env python3
"""
Convert ASCAT allele-specific copy number segment files into a single
multi-sample segmentation file formatted for GISTIC2.

ASCAT input columns (per sample):
    sample  chr  startpos  endpos  nMajor  nMinor

GISTIC2 seg file columns (required, 6 columns, tab-delimited):
    Sample  Chromosome  Start Position  End Position  Num Markers  Seg.CN

Seg.CN must be log2(copy_number) - 1  ==  log2(copy_number / 2)
(GISTIC expects a log2 ratio centered on 0 for a diploid/CN=2 segment.)

Usage:
    python3 ascat_to_gistic.py sample1_segments.txt sample2_segments.txt ... \
        -o all_samples.gistic_seg.txt

    # or point it at a directory containing one *_segments.txt file per sample:
    python3 ascat_to_gistic.py --dir /path/to/ascat_segments -o all_samples.gistic_seg.txt

    # with real marker counts from ASCAT's LogR files (recommended if available):
    python3 ascat_to_gistic.py --dir /path/to/ascat_segments \
        --logr-dir /path/to/logr_files --logr-suffix _tumourLogR.txt \
        -o all_samples.gistic_seg.txt

Num Markers:
    "Num Markers" is only used by GISTIC to decide whether a segment is too
    small to trust on its own (join_segment_size / -js, default = 4) and
    gets merged into its neighbor -- it does not feed the G-score/q-value
    calculation itself (GISTIC re-grids everything onto its own pseudo- or
    real -mk marker positions regardless of this column).

    If --logr-dir is given, this script counts the REAL number of ASCAT
    marker positions falling inside each segment, per sample, using that
    sample's LogR file (expected columns: Chromosome, Position -- e.g. the
    standard ASCAT `<sample>_tumourLogR.txt` format). This is exact, not an
    estimate.

    If no --logr-dir is given, or no matching LogR file is found for a
    given sample, this falls back to estimating markers as
    (segment length in bp / MARKER_DENSITY_BP). This is a rough proxy --
    fine for the merge decision on all but the tiniest segments, but not a
    real count.
"""
import argparse
import glob
import os
import sys
import numpy as np
import pandas as pd

MARKER_DENSITY_BP = 1000   # fallback only: assume ~1 marker per kb if no LogR file is found
MIN_MARKERS = 3             # floor so no segment is estimated at 0-1 markers
FLOOR_LOG2R = -3.0           # value assigned to homozygous deletions (CN=0) before GISTIC's cap


def load_marker_positions(logr_path):
    """Return {chromosome_str: sorted numpy array of positions} from an ASCAT LogR file."""
    df = pd.read_csv(logr_path, sep="\t", usecols=["Chromosome", "Position"],
                      dtype={"Chromosome": str})
    positions_by_chr = {}
    for chrom, g in df.groupby("Chromosome"):
        positions_by_chr[chrom] = np.sort(g["Position"].to_numpy())
    return positions_by_chr


def count_real_markers(positions_by_chr, chrom, start, end):
    """Exact count of marker positions within [start, end] on the given chromosome."""
    arr = positions_by_chr.get(str(chrom))
    if arr is None or len(arr) == 0:
        return 0
    lo = np.searchsorted(arr, start, side="left")
    hi = np.searchsorted(arr, end, side="right")
    return int(hi - lo)


def convert_one(path, logr_dirs=None, logr_suffix="_tumourLogR.txt"):
    df = pd.read_csv(path, sep="\t")
    required = {"sample", "chr", "startpos", "endpos", "nMajor", "nMinor"}
    missing_cols = required - set(df.columns)
    if missing_cols:
        sys.exit(f"{path}: missing expected ASCAT columns {missing_cols}")

    cn = df["nMajor"] + df["nMinor"]

    # Rows where ASCAT couldn't confidently call nMajor/nMinor (NA) must be
    # dropped, not silently treated as CN=0 -- they are missing data, not
    # homozygous deletions.
    missing_calls = cn.isna()
    if missing_calls.any():
        print(f"WARNING: {path}: dropping {int(missing_calls.sum())} segment(s) with "
              f"missing nMajor/nMinor (ASCAT NA calls)", file=sys.stderr)
        df = df.loc[~missing_calls].reset_index(drop=True)
        cn = cn.loc[~missing_calls].reset_index(drop=True)

    seg_length = df["endpos"] - df["startpos"] + 1

    with np.errstate(divide="ignore"):
        log2r = np.log2(cn / 2.0)
    # Only CN == 0 produces -inf here (all NaNs were already dropped above)
    log2r = log2r.replace([np.inf, -np.inf], FLOOR_LOG2R)

    # Default: density-estimated markers (fallback)
    num_markers = (seg_length // MARKER_DENSITY_BP).clip(lower=MIN_MARKERS).astype(int)

    # If LogR directories were given, try to replace the estimate with real
    # counts for each sample present in this file. Directories are searched
    # in order; the first match wins.
    real_count = 0
    fallback_count = 0
    if logr_dirs:
        for sample in df["sample"].unique():
            sample_rows = df["sample"] == sample
            logr_path = None
            for d in logr_dirs:
                candidate = os.path.join(d, f"{sample}{logr_suffix}")
                if os.path.exists(candidate):
                    logr_path = candidate
                    break
            if logr_path is None:
                searched = ", ".join(logr_dirs)
                print(f"WARNING: no LogR file found for sample '{sample}' "
                      f"(looked in: {searched}) -- using density estimate for this sample",
                      file=sys.stderr)
                fallback_count += 1
                continue
            real_count += 1
            positions_by_chr = load_marker_positions(logr_path)
            real_counts = [
                count_real_markers(positions_by_chr, chrom, start, end)
                for chrom, start, end in zip(
                    df.loc[sample_rows, "chr"],
                    df.loc[sample_rows, "startpos"],
                    df.loc[sample_rows, "endpos"],
                )
            ]
            real_counts = np.clip(real_counts, MIN_MARKERS, None)
            num_markers.loc[sample_rows] = real_counts

    out = pd.DataFrame({
        "Sample": df["sample"],
        "Chromosome": df["chr"],
        "Start Position": df["startpos"],
        "End Position": df["endpos"],
        "Num Markers": num_markers,
        "Seg.CN": log2r.round(4),
    })
    return out, real_count, fallback_count


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="*", help="ASCAT *_segments.txt files, one per sample")
    ap.add_argument("--dir", help="Directory containing per-sample ASCAT segment files (*.txt)")
    ap.add_argument("--logr-dir", nargs="+", help="One or more directories containing ASCAT LogR files (Chromosome, Position columns) for real marker counts; searched in order, first match wins")
    ap.add_argument("--logr-suffix", default="_tumourLogR.txt", help="Filename suffix appended to sample name to find its LogR file (default: _tumourLogR.txt)")
    ap.add_argument("-o", "--out", default="all_samples.gistic_seg.txt", help="Output GISTIC seg file")
    args = ap.parse_args()

    files = list(args.files)
    if args.dir:
        files += sorted(glob.glob(os.path.join(args.dir, "*.txt")))
    if not files:
        sys.exit("No input files given. Pass file paths or --dir.")

    results = [convert_one(f, logr_dirs=args.logr_dir, logr_suffix=args.logr_suffix) for f in files]
    frames = [r[0] for r in results]
    total_real = sum(r[1] for r in results)
    total_fallback = sum(r[2] for r in results)

    combined = pd.concat(frames, ignore_index=True)
    combined.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {len(combined)} segments across {combined['Sample'].nunique()} sample(s) -> {args.out}")
    if args.logr_dir:
        print(f"Marker counts: {total_real} sample(s) used real LogR-derived counts, "
              f"{total_fallback} sample(s) fell back to the density estimate")


if __name__ == "__main__":
    main()