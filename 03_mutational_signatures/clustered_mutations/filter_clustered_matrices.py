#!/usr/bin/env python3
"""Filter SigProfiler mutation matrices by a minimum number of mutations per sample.

By default it filters the two clustered-mutation matrices in the current folder:

    Kateagis.SBS96.all   keep samples with >= 20 mutations
    Omikli.SBS96.all     keep samples with >= 50 mutations

and writes, next to each input,

    <name>.min<threshold>.all            the filtered matrix (same format)
    <name>.min<threshold>.samples.tsv    every sample, its mutation count and
                                         whether it was kept

Usage
-----
    python filter_clustered_matrices.py

    # other files or thresholds: any number of FILE:THRESHOLD pairs
    python filter_clustered_matrices.py Kateagis.SBS288.all:20 Omikli.SBS288.all:50

Works for any SigProfiler matrix (SBS96, SBS288, ...): a tab-separated table
with the mutation types in the first column and one column per sample.
"""

import sys
from pathlib import Path

import pandas as pd

DEFAULT_JOBS = [
    ("Kateagis.SBS96.all", 20),
    ("Omikli.SBS96.all", 50),
]


def cohort_of(sample: str) -> str:
    """Cohort from the sample name, for the summary only."""
    if sample.startswith("HNC"):
        return "TW"
    if sample.startswith("TCGA"):
        return "TCGA"
    if sample.startswith("PD"):
        return "Mutographs"
    return "other"


def filter_matrix(path: Path, threshold: int) -> None:
    if not path.is_file():
        raise FileNotFoundError(f"Matrix not found: {path}")
    matrix = pd.read_csv(path, sep="\t", index_col=0)
    if matrix.empty:
        raise ValueError(f"{path} has no samples")

    totals = matrix.sum(axis=0)
    keep = totals >= threshold
    if not keep.any():
        raise ValueError(f"{path}: no sample has >= {threshold} mutations")
    filtered = matrix.loc[:, keep]

    # <name>.SBS96.all -> <name>.SBS96.min20.all
    stem = path.name[:-4] if path.name.endswith(".all") else path.name
    out_matrix = path.with_name(f"{stem}.min{threshold}.all")
    out_samples = path.with_name(f"{stem}.min{threshold}.samples.tsv")

    filtered.to_csv(out_matrix, sep="\t")
    pd.DataFrame(
        {
            "sample": totals.index,
            "cohort": [cohort_of(sample) for sample in totals.index],
            "mutations": totals.to_numpy().astype(int),
            "kept": keep.to_numpy().astype(int),
        }
    ).to_csv(out_samples, sep="\t", index=False)

    cohorts = pd.Series([cohort_of(sample) for sample in totals.index], index=totals.index)
    print(f"{path.name}  (threshold: >= {threshold} mutations per sample)")
    print(
        f"  samples kept:   {int(keep.sum())} of {len(keep)} "
        f"({100 * keep.mean():.1f}%)"
    )
    print(
        f"  mutations kept: {int(filtered.to_numpy().sum())} of {int(totals.sum())} "
        f"({100 * filtered.to_numpy().sum() / totals.sum():.1f}%)"
    )
    for cohort in sorted(cohorts.unique()):
        in_cohort = cohorts.eq(cohort)
        print(f"    {cohort}: {int((keep & in_cohort).sum())} of {int(in_cohort.sum())}")
    print(f"  wrote {out_matrix}")
    print(f"  wrote {out_samples}")


def parse_jobs(arguments: list) -> list:
    if not arguments:
        return [(Path(name), threshold) for name, threshold in DEFAULT_JOBS]
    jobs = []
    for argument in arguments:
        name, separator, threshold = argument.rpartition(":")
        if not separator or not threshold.isdigit():
            raise SystemExit(
                f"Cannot read {argument!r}: use FILE:THRESHOLD, e.g. Omikli.SBS96.all:50"
            )
        jobs.append((Path(name), int(threshold)))
    return jobs


def main() -> None:
    for path, threshold in parse_jobs(sys.argv[1:]):
        filter_matrix(path, threshold)


if __name__ == "__main__":
    main()
