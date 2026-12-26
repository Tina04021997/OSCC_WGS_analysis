#!/usr/bin/env python3
"""Covariates of every adjusted model of the figures, one row per tumour.

    python build_covariates.py

Reads the three profile tables and the driver status tables of inputs/ through the driver
landscape module (modules/driver_landscape/oncoplot_one_hit.py, assemble_one_hit_data), so the
covariates are coded exactly as in the driver figure:
    Age, Sex, Tumor_purity, Tumor_coverage, Smoking (Never / Ever), Alcohol (Never / Ever),
    Primary_site (Others / Buccal / Tongue), Tumor_stage (Early / Late), TMB (per Mb).
Tumor_purity is the profile column Purity (refitted for 11 tumours);
Tumor_coverage is the profile column Tumor_Coverage (x).
Writes inputs/derived/covariates.tsv. HNC3844 is never used.
"""
import importlib.util
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
IN = HERE / "inputs"
MODULE = HERE / "modules" / "driver_landscape"
OUT = IN / "derived" / "covariates.tsv"
COLUMNS = ["Age", "Sex", "Tumor_purity", "Tumor_coverage", "Smoking", "Alcohol", "Primary_site", "Tumor_stage", "TMB"]
STATUS = {"TW": "TW", "TCGA": "TCGA", "Mutographs": "Mutograph"}
REFIT = {"HNC3801": 0.18, "HNC4012": 0.18, "HNC8428": 0.18, "HNC8570": 0.19, "TCGA-CN-5358": 0.16,
         "TCGA-CQ-5325": 0.20, "TCGA-CQ-A4CH": 0.13, "TCGA-CR-6492": 0.15, "TCGA-CV-A468": 0.17,
         "PD53764": 0.40, "PD53767": 0.18}          # purity of the 11 refitted tumours: checked below


def base_id(value) -> str:
    s = re.sub(r"_final$", "", str(value).strip())
    s = re.sub(r"_(tumou?r|normal)(_recal)?$", "", s, flags=re.I)
    return re.sub(r"_A$", "", s)


def main() -> int:
    spec = importlib.util.spec_from_file_location("oncoplot_one_hit", MODULE / "oncoplot_one_hit.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["oncoplot_one_hit"] = module
    spec.loader.exec_module(module)
    onco = module.load_oncoplot_module(MODULE / "oncoplot_TSG_oncogene_seperated_ver.py")
    module.bind_oncoplot_names(onco)
    status = {c: IN / "driver_status" / f"{STATUS[c]}_TSG_oncogene_status.csv" for c in STATUS}
    profile = {c: IN / "profiles" / f"profile_{STATUS[c]}_OSCC.txt" for c in STATUS}
    df = module.assemble_one_hit_data(onco, status, profile, 1)[0]
    table = df[["sample", "cohort"] + COLUMNS].copy()
    table.insert(0, "patient", table["sample"].map(base_id))
    table = table[table["patient"] != "HNC3844"]
    if table["patient"].duplicated().any() or len(table) != 343:
        sys.exit(f"ERROR: {len(table)} rows, duplicated: {list(table.loc[table['patient'].duplicated(), 'patient'])}")
    by_patient = table.set_index("patient")
    wrong = {p: float(by_patient.loc[p, "Tumor_purity"]) for p, v in REFIT.items()
             if abs(float(by_patient.loc[p, "Tumor_purity"]) - v) > 1e-9}
    if wrong or (table["Tumor_purity"] >= 0.99).any():
        sys.exit(f"ERROR: the profiles in inputs/ do not carry the refit purity: {wrong}")
    if table["Tumor_coverage"].isna().any() or (table["Tumor_coverage"] <= 0).any():
        sys.exit("ERROR: tumour coverage missing or not positive for some tumours")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT, sep="\t", index=False)
    print(f"written: {OUT} ({len(table)} tumours)")
    for column in COLUMNS:
        missing = list(table.loc[table[column].isna(), "patient"])
        if missing:
            print(f"WARNING: {column} missing for {len(missing)}: {', '.join(missing)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
