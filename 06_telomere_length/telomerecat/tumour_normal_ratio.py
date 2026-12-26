"""Join telomerecat lengths to the samplesheet and pair tumour with matched normal.

    python tumour_normal_ratio.py <telomerecat.csv> <samplesheet.tsv> <out.tsv>

One row per patient: length_tumour, length_normal (bp), ratio = tumour / normal and its
log2. A ratio is left empty when either length is 0 or missing (telomerecat reports 0 bp
when it finds too little telomeric signal).
"""
import sys

import numpy as np
import pandas as pd

csv_path, sheet_path, out_path = sys.argv[1:4]

tel = pd.read_csv(csv_path)
# telomerecat's Sample column is the TELBAM name with "_telbam" removed: PD52651a.bam
tel["sample_id"] = tel["Sample"].str.replace(r"\.bam$", "", regex=True)
sheet = pd.read_csv(sheet_path, sep="\t", usecols=["sample_id", "patient", "tissue"])

merged = sheet.merge(tel, on="sample_id", how="left")
missing = merged.loc[merged["Length"].isna(), "sample_id"].tolist()
if missing:
    print(f"WARNING: {len(missing)} samples have no telomerecat result: {', '.join(missing)}")

cols = ["sample_id", "Length", "F1", "F2a", "Read_length"]
wide = merged.pivot(index="patient", columns="tissue", values=cols)
wide.columns = [f"{c.lower()}_{t}" for c, t in wide.columns]
wide = wide.reset_index()

t, n = wide["length_tumour"].astype(float), wide["length_normal"].astype(float)
ok = (t > 0) & (n > 0)
ratio = (t / n).where(ok)
wide["ratio_tumour_normal"] = ratio
wide["log2_ratio"] = np.log2(ratio)
wide.to_csv(out_path, sep="\t", index=False, float_format="%.4g")

zero = merged.loc[merged["Length"] == 0, "sample_id"].tolist()
print(f"{len(wide)} patients, {int(ok.sum())} with a ratio; {len(zero)} samples at 0 bp"
      + (f": {', '.join(zero)}" if zero else ""))
print(f"median length tumour {t[t > 0].median():.0f} bp, normal {n[n > 0].median():.0f} bp, "
      f"median ratio {np.nanmedian(wide['ratio_tumour_normal']):.3f}")
print(f"written {out_path}")
