#!/usr/bin/env python3
"""
STAGE 2 - run this under: conda activate sptools

Runs SigProfilerMatrixGenerator's SVMatrixGenerator on the per-cohort
VCF staging directories produced by 1_stage_sv_vcfs.py (Stage 1, run
under evc_main). This script does NOT call bcftools - it only imports
SigProfilerMatrixGenerator, so it must run in the sptools environment.

Run 1_stage_sv_vcfs.py first (under evc_main), THEN this script (under
sptools).

NOTE: the path/list config below is duplicated in 1_stage_sv_vcfs.py.
If a sample list or staging/output root changes, update both files.
"""

import numpy as np

# SigProfilerMatrixGenerator 1.3.6 calls np.in1d, which NumPy >=2.0 removed
# (renamed to np.isin). SPMG itself requires numpy>=2.0, so downgrading numpy
# is not an option - alias it back instead.
if not hasattr(np, "in1d"):
    np.in1d = np.isin

import os

from SigProfilerMatrixGenerator.scripts import SVMatrixGenerator as sv

BASE = "/path/to/OSCC_project"

SAMPLE_LISTS = {
    "TW": f"{BASE}/SV_signature/TW.txt",
    "TCGA": f"{BASE}/TCGA.txt",
    "Mutograph": f"{BASE}/Mutograph.txt",
}

STAGING_ROOT = f"{BASE}/SV_signature/SPMG_input"
OUTPUT_ROOT = f"{BASE}/SV_signature/SPMG_output"


def run_spmg_sv(cohort_name, staging_dir, out_dir):
    if not os.path.isdir(staging_dir) or not os.listdir(staging_dir):
        raise RuntimeError(
            f"[{cohort_name}] staging dir '{staging_dir}' is missing or empty - "
            f"run stage_sv_vcfs.py (under conda activate evc_main) first."
        )
    os.makedirs(out_dir, exist_ok=True)
    sv.generateSVMatrix(staging_dir, cohort_name, out_dir)
    print(f"[{cohort_name}] SVMatrixGenerator finished -> {out_dir}")


def main():
    for cohort_name in SAMPLE_LISTS:
        staging_dir = os.path.join(STAGING_ROOT, cohort_name)
        out_dir = os.path.join(OUTPUT_ROOT, cohort_name)
        run_spmg_sv(cohort_name, staging_dir, out_dir)


if __name__ == "__main__":
    main()