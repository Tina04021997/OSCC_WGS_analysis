#!/usr/bin/env python3
"""
STAGE 1 - run this under: conda activate evc_main

Converts each sample's Delly somatic BCF (*.somatic.bcf, PASS-filtered
here via `bcftools view -f PASS`) into a plain-text VCF, staged into a
clean per-cohort directory as "{sample}.vcf".

This only needs bcftools - it does NOT import SigProfilerMatrixGenerator,
so it can run entirely inside the evc_main environment. Stage 2
(2_run_SPMG.py) consumes the staged directories this script
produces and must be run separately under the sptools environment.

NOTE: the path/list config below is duplicated in 2_run_SPMG.py.
If a sample list or output root changes, update both files.
"""

import os
import re
import shutil
import subprocess

BASE = "/path/to/OSCC_project"

SAMPLE_LISTS = {
    "TW": f"{BASE}/SV_signature/TW.txt",
    "TCGA": f"{BASE}/TCGA.txt",
    "Mutograph": f"{BASE}/Mutograph.txt",
}

DELLY_DIRS = {
    "TW": "/path/to/TW_cohort/Final/Delly/bcf/OSCC",
    "TCGA": "/path/to/TCGA_cohort/Delly",
    "Mutograph": "/path/to/Mutographs_cohort/analysis/RESULTS/POST/Delly/bcf",
}

STAGING_ROOT = f"{BASE}/SV_signature/SPMG_input"

BCFTOOLS = shutil.which("bcftools")


def read_sample_list(path):
    with open(path) as fh:
        return [line.strip() for line in fh if line.strip()]


def find_bcf_file(sample, bcf_dir):
    """Locate the somatic BCF for a sample.

    Primary match: exact "{sample}.somatic.bcf" (Delly's own naming).
    Fallback: "{sample}<boundary><anything>.somatic.bcf", requiring an
    underscore or dot boundary right after the sample name so
    "HNC3186" cannot match "HNC31860...".
    """
    exact = os.path.join(bcf_dir, f"{sample}.somatic.bcf")
    if os.path.exists(exact):
        return exact

    pattern = re.compile(rf"^{re.escape(sample)}[._].*\.somatic\.bcf$")
    candidates = sorted(f for f in os.listdir(bcf_dir) if pattern.match(f))

    if len(candidates) == 1:
        return os.path.join(bcf_dir, candidates[0])
    if len(candidates) > 1:
        raise ValueError(f"Multiple somatic BCFs match sample '{sample}': {candidates}")
    raise FileNotFoundError(f"No *.somatic.bcf found for sample '{sample}' in {bcf_dir}")


def convert_bcf_to_vcf(bcf_path, vcf_path):
    with open(vcf_path, "w") as out_fh:
        result = subprocess.run(
            [BCFTOOLS, "view", "-f", "PASS", bcf_path],
            stdout=out_fh,
            stderr=subprocess.PIPE,
            text=True,
        )
    if result.returncode != 0:
        if os.path.exists(vcf_path):
            os.remove(vcf_path)
        raise RuntimeError(f"bcftools view failed on {bcf_path}:\n{result.stderr}")


def stage_cohort_vcfs(cohort_name, sample_list_path, bcf_dir, staging_dir):
    samples = read_sample_list(sample_list_path)
    os.makedirs(staging_dir, exist_ok=True)

    missing = []
    staged = 0
    for sample in samples:
        try:
            bcf_path = find_bcf_file(sample, bcf_dir)
        except FileNotFoundError:
            missing.append(sample)
            continue

        vcf_path = os.path.join(staging_dir, f"{sample}.vcf")
        convert_bcf_to_vcf(bcf_path, vcf_path)
        staged += 1

    if missing:
        print(f"[{cohort_name}] WARNING: {len(missing)} sample(s) had no matching *.somatic.bcf:")
        for m in missing:
            print(f"    {m}")

    print(f"[{cohort_name}] staged {staged}/{len(samples)} sample VCFs -> {staging_dir}")

    if staged == 0:
        raise RuntimeError(f"[{cohort_name}] No VCFs staged - check DELLY_DIRS path and filenames.")


def main():
    if BCFTOOLS is None:
        raise RuntimeError(
            "bcftools not found on PATH. Run this script under `conda activate evc_main`."
        )

    for cohort_name in SAMPLE_LISTS:
        staging_dir = os.path.join(STAGING_ROOT, cohort_name)
        stage_cohort_vcfs(
            cohort_name,
            SAMPLE_LISTS[cohort_name],
            DELLY_DIRS[cohort_name],
            staging_dir,
        )


if __name__ == "__main__":
    main()
