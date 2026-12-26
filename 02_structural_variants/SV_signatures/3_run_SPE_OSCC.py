#!/usr/bin/env python3
"""
Run SigProfilerExtractor's de novo signature extraction on the
per-cohort SV32 matrices produced by SVMatrixGenerator (PASS-filtered).

Same pattern as the CNV48 SPE run:
  - input_type must be "matrix" (already-built matrix, not raw VCFs).
  - context_type must be explicitly "SV32" - otherwise SPE defaults to
    the SBS context ("96,DINUC,ID") and will fail/misinterpret a
    32-row SV matrix.
"""

import glob
import os

from SigProfilerExtractor import sigpro as sig

BASE = "/path/to/OSCC_project"

# Directory (not exact filename) each cohort's SV32 matrix was written to
# by 2_run_SPMG.py. The exact filename is discovered below rather
# than hardcoded - SPMG's naming convention (dots vs underscores, e.g.
# "TW.SV32.matrix.tsv" vs "TW_SV32_matrix.tsv") varied between runs.
COHORT_SPMG_OUTPUT_DIRS = {
    "OSCC": f"{BASE}/SV_signature/SPMG_output/OSCC",
}

OUTPUT_ROOT = f"{BASE}/SV_signature/SPE_output"


def find_sv32_matrix(cohort_name, spmg_output_dir):
    """Locate the SV32 matrix file within a cohort's SPMG output
    directory, tolerating either dot- or underscore-separated naming
    (searches recursively in case SPMG nests output under a
    project-named subfolder)."""
    patterns = [
        os.path.join(spmg_output_dir, "**", "*SV32*matrix*.tsv"),
    ]
    candidates = sorted(set(
        f for pattern in patterns for f in glob.glob(pattern, recursive=True)
    ))
    if len(candidates) == 1:
        return candidates[0]
    if len(candidates) == 0:
        raise FileNotFoundError(
            f"[{cohort_name}] No SV32 matrix file found under {spmg_output_dir} "
            f"(searched for *SV32*matrix*.tsv). Run run_spmg_sv_cohorts.py first, "
            f"or check the path."
        )
    raise ValueError(
        f"[{cohort_name}] Multiple candidate SV32 matrix files found under "
        f"{spmg_output_dir}, please disambiguate: {candidates}"
    )

# Adjust these as needed for the dataset size / compute budget.
MIN_SIGNATURES = 1
MAX_SIGNATURES = 10
NMF_REPLICATES = 100


def run_cohort(cohort_name, matrix_path, output_dir):
    sig.sigProfilerExtractor(
        input_type="matrix",
        output=output_dir,
        input_data=matrix_path,
        context_type="SV32",
        minimum_signatures=MIN_SIGNATURES,
        maximum_signatures=MAX_SIGNATURES,
        nmf_replicates=NMF_REPLICATES,
    )
    print(f"[{cohort_name}] SigProfilerExtractor finished -> {output_dir}")


def main():
    for cohort_name, spmg_output_dir in COHORT_SPMG_OUTPUT_DIRS.items():
        matrix_path = find_sv32_matrix(cohort_name, spmg_output_dir)
        print(f"[{cohort_name}] using matrix: {matrix_path}")
        output_dir = os.path.join(OUTPUT_ROOT, cohort_name)
        run_cohort(cohort_name, matrix_path, output_dir)


if __name__ == "__main__":
    main()
