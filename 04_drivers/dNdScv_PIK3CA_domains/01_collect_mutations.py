#!/usr/bin/env python3
"""Step 1 (cluster): collect the somatic mutations of the 343 tumours from the per-tumour MAF files.

For the PIK3CA topography and domain enrichment and for dN/dS by cohort.

INPUT
  --maf-dir   folder with one sub-folder per cohort and one MAF per tumour (vcf2maf, GRCh38), default
              /path/to/OSCC_project/MAF
              NIH/HNC3186.maf   Mutograph/PD52651_A.maf   TCGA/TCGA-BA-4075_A.maf
  inputs/figure2_covariates.tsv   the 343 tumours of the study
  inputs/profile_TW_OSCC.txt      betel chewing status, R_CHEWEVER_MOD

OUTPUT (out/)
  dnds_mutations.tsv.gz    sampleID, chr, pos, ref, mut, cohort: every PASS SNV and indel, for dNdScv
  PIK3CA_mutations.tsv     every MAF row of PIK3CA with its annotation
  tumour_groups.tsv        patient, cohort, chewer (TW only), MAF file, number of mutations
  collect_log.txt          files used, files skipped and tumours without a MAF

Only tumours of the covariate table are used; any other MAF (for example HNC3844) is skipped and listed.
Python 3 with pandas; no other package.
"""
import argparse
import gzip
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
IN, OUT = HERE / "inputs", HERE / "out"
DEFAULT_MAF = "/path/to/OSCC_project/MAF"
FOLDER = {"TW": "NIH", "TCGA": "TCGA", "Mutographs": "Mutograph"}
RENAME = {"HNC4041_2": "HNC4041", "HNC4046_2": "HNC4046"}
NEVER_USED = {"HNC3844"}
NEED = ["Hugo_Symbol", "Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2", "Variant_Classification", "Variant_Type"]
EXTRA = ["End_Position", "HGVSc", "HGVSp_Short", "Transcript_ID", "Exon_Number", "Protein_position", "Consequence", "t_depth", "t_alt_count",
         "FILTER", "NCBI_Build", "Tumor_Sample_Barcode"]


def stop(msg):
    sys.exit(f"ERROR: {msg}")


def norm(s):
    s = str(s).strip()
    s = s[:-2] if s.endswith("_A") else s
    return RENAME.get(s, s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--maf-dir", default=DEFAULT_MAF)
    ap.add_argument("--allow-missing", action="store_true", help="go on when a current tumour has no MAF (testing only)")
    a = ap.parse_args()
    maf_dir = Path(a.maf_dir)
    cov = pd.read_csv(IN / "figure2_covariates.tsv", sep="\t", dtype=str)
    cov["key"] = cov["patient"].map(norm)
    if cov["key"].duplicated().any() or NEVER_USED & set(cov["key"]) or len(cov) != 343:
        stop("covariate table: duplicated patients, HNC3844 present, or not 343 tumours")
    tw = pd.read_csv(IN / "profile_TW_OSCC.txt", sep="\t", dtype=str, low_memory=False)
    chew = dict(zip(tw["Patient"].map(norm), tw["R_CHEWEVER_MOD"].astype(str).str.strip()))
    OUT.mkdir(exist_ok=True)
    log, rows, pik, filters = [], [], [], {}
    n_written = 0
    with gzip.open(OUT / "dnds_mutations.tsv.gz", "wt") as fh:
        fh.write("sampleID\tchr\tpos\tref\tmut\tcohort\n")
        for cohort, folder in FOLDER.items():
            want = set(cov.loc[cov["cohort"] == cohort, "key"])
            files = {}
            for f in sorted((maf_dir / folder).glob("*.maf")) + sorted((maf_dir / folder).glob("*.maf.gz")):
                stem = f.name[:-7] if f.name.endswith(".maf.gz") else f.name[:-4]
                files.setdefault(norm(stem), []).append(f)
            if not files:
                stop(f"no MAF file in {maf_dir / folder}")
            for key in sorted(set(files) - want):
                log.append(f"skipped (not a current {cohort} tumour): {', '.join(x.name for x in files[key])}")
            double = {k: v for k, v in files.items() if k in want and len(v) > 1}
            if double:
                stop("more than one MAF for the same patient, keep one: " + "; ".join(f"{k}: {[x.name for x in v]}" for k, v in double.items()))
            missing = sorted(want - set(files))
            if missing:
                log.append(f"NO MAF for {len(missing)} current {cohort} tumours: {', '.join(missing)}")
                if not a.allow_missing:
                    stop(f"{len(missing)} current {cohort} tumours have no MAF in {maf_dir / folder}: {', '.join(missing[:20])}"
                         f"{' ...' if len(missing) > 20 else ''}")
            for key in sorted(want & set(files)):
                f = files[key][0]
                head = pd.read_csv(f, sep="\t", comment="#", nrows=0).columns
                lack = [c for c in NEED if c not in head]
                if lack:
                    stop(f"{f}: column(s) missing: {lack}")
                m = pd.read_csv(f, sep="\t", comment="#", dtype=str, usecols=[c for c in NEED + EXTRA if c in head], low_memory=False)
                n_all = len(m)
                if "NCBI_Build" in m and n_all and not m["NCBI_Build"].dropna().isin(["GRCh38", "hg38"]).all():
                    stop(f"{f}: NCBI_Build is not GRCh38: {m['NCBI_Build'].dropna().unique()[:3]}")
                if "FILTER" in m:
                    for k, v in m["FILTER"].fillna("PASS").value_counts().items():
                        filters[(cohort, k)] = filters.get((cohort, k), 0) + int(v)
                    m = m[m["FILTER"].fillna("PASS").isin(["PASS", "."])]
                m = m[m["Variant_Type"].isin(["SNP", "DNP", "TNP", "ONP", "DEL", "INS"])]
                m = m.dropna(subset=["Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2"])
                m = m.drop_duplicates(subset=["Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2"])
                d = pd.DataFrame({"sampleID": key, "chr": m["Chromosome"], "pos": m["Start_Position"], "ref": m["Reference_Allele"],
                                  "mut": m["Tumor_Seq_Allele2"], "cohort": cohort})
                d.to_csv(fh, sep="\t", index=False, header=False)
                n_written += len(d)
                p = m[m["Hugo_Symbol"] == "PIK3CA"].copy()
                p.insert(0, "cohort", cohort)
                p.insert(0, "patient", key)
                pik.append(p)
                rows.append(dict(patient=key, cohort=cohort, chewer=chew.get(key, "") if cohort == "TW" else "", maf=f.name,
                                 rows_in_maf=n_all, mutations_used=len(d), snv=int((m["Variant_Type"] == "SNP").sum()),
                                 indel=int(m["Variant_Type"].isin(["DEL", "INS"]).sum())))
    g = pd.DataFrame(rows)
    if (g.loc[g["cohort"] == "TW", "chewer"].isin(["0", "1"]) == False).any():      # noqa: E712
        stop("a TW tumour without a chewing status in the profile")
    g.to_csv(OUT / "tumour_groups.tsv", sep="\t", index=False)
    pd.concat(pik).to_csv(OUT / "PIK3CA_mutations.tsv", sep="\t", index=False)
    summary = [f"MAF folder: {maf_dir}", f"tumours with a MAF: {g.groupby('cohort').size().to_dict()} (expected TW 112, TCGA 104, Mutographs 127)",
               f"mutations written: {n_written}", f"median mutations per tumour: {g.groupby('cohort')['mutations_used'].median().to_dict()}",
               "FILTER values in the MAFs (only PASS and '.' are used): "
               + ("; ".join(f"{c} {k}: {v}" for (c, k), v in sorted(filters.items())) if filters else "no FILTER column, every row used")]
    (OUT / "collect_log.txt").write_text("\n".join(summary + log) + "\n")
    print("\n".join(summary + log))


if __name__ == "__main__":
    main()
