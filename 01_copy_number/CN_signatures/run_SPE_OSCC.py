#!/usr/bin/env python3
"""
Run SigProfilerExtractor's de novo signature extraction on the
per-cohort CNV48 matrices produced earlier by SigProfilerMatrixGenerator.

Each cohort is run independently, mirroring how each cohort's CNV
matrix was generated independently.

Key points:
  - input_type must be "matrix" (not "seg:ASCAT") because the CNV48
    matrix is already built - we are not re-deriving it from segments.
  - context_type must be explicitly set to "CNV48". If omitted, SPE
    defaults to the SBS context ("96,DINUC,ID"), which does not match
    a 48-row copy number matrix and will fail/produce nonsense.
"""

import os

from SigProfilerExtractor import sigpro as sig

BASE = "/path/to/OSCC_project"

# Path to each cohort's CNV48 matrix (48 channels x N samples)
COHORT_MATRICES = {
    "OSCC": f"{BASE}/CN_signature/SPMG_output/OSCC.CNV48.matrix.tsv",
}

OUTPUT_ROOT = f"{BASE}/CN_signature/SPE_output"

# Adjust these as needed for the dataset size / compute budget.
MIN_SIGNATURES = 1
MAX_SIGNATURES = 20
NMF_REPLICATES = 100


def run_cohort(cohort_name, matrix_path, output_dir):
    if not os.path.exists(matrix_path):
        raise FileNotFoundError(f"[{cohort_name}] matrix not found: {matrix_path}")

    sig.sigProfilerExtractor(
        input_type="matrix",
        output=output_dir,
        input_data=matrix_path,
        context_type="CNV48",
        minimum_signatures=MIN_SIGNATURES,
        maximum_signatures=MAX_SIGNATURES,
        nmf_replicates=NMF_REPLICATES,
    )
    print(f"[{cohort_name}] SigProfilerExtractor finished -> {output_dir}")


def main():
    for cohort_name, matrix_path in COHORT_MATRICES.items():
        output_dir = os.path.join(OUTPUT_ROOT, cohort_name)
        run_cohort(cohort_name, matrix_path, output_dir)


if __name__ == "__main__":
    main()
