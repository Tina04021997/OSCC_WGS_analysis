#!/usr/bin/env python3
"""Alternative telomere maintenance mechanisms in TERT promoter wild-type tumours.

Two steps:

    python3 alt_telomere_mechanisms.py maf     # cluster: reads the per-patient MAF files, keeps only the
                                               # rows of TERT, ATRX and DAXX -> inputs/maf_gene_rows.tsv
                                               # and inputs/maf_tumours_seen.tsv (two small tables)
    python3 alt_telomere_mechanisms.py call    # workstation or cluster: per-tumour calls and summary -> out/

What is called for every tumour (TERT wild type and, for comparison, TERT mutant): the four
mechanisms below, nothing else.

  TERT amplification       Figure 2 rule: total copy number > 2 x ploidy + 1 over the whole coding
                           sequence (ASCAT segments, ploidy from the profile)
  TERT on ecDNA            AmpliconSuite feature of class ecDNA that holds TERT
  TERT rearrangement       Delly breakpoint inside TERT or up to UPSTREAM_BP upstream of its start
                           (distance to the transcription start is reported for every breakpoint)
  ATRX / DAXX alteration   truncating mutation (nonsense, frameshift, splice site, start lost);
                           zero copies over coding sequence; SV that breaks the gene (one breakpoint
                           inside the gene and one outside, or both inside around at least one
                           coding exon). A tandem duplication with one breakpoint inside leaves a
                           complete copy of the gene and is not counted. For ATRX in males, zero
                           copies on the single X are counted only with a Delly deletion over the
                           coding sequence and when less than half of X is at zero copies (the
                           Figure 2 rule for X). Definition after Sieverling et al. 2020.

Not called: other TERT promoter mutations (c.-57A>C, C228A) and non-truncating ATRX / DAXX
mutations.

HNC3844 is never used. Needs pandas, numpy and scipy for `call`; nothing extra for `maf`.
"""
from __future__ import annotations

import argparse
import csv
import glob
import gzip
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]          # project root
IN = PROJECT / "Figure3_revision" / "TERT_alternative_mechanisms" / "inputs"    # gene coordinates, tables of the cluster maf step
_GENOME = PROJECT / "Figures/modules/genome_architecture/inputs"
OUT = HERE / "out"

# ====================================================================================
# INPUT: every file this script reads. Defaults = copies in inputs/ next to the script.
# ====================================================================================
INPUT = {
    "tert_calls":          PROJECT / "Figures/inputs/tert/TERT_calls_per_tumour.tsv",   # Figure3_revision/TERT_promoter/out/
    "sv":                  _GENOME / "sv_records.tsv.gz",                    # Figure3_revision/inputs/ (Delly PASS somatic)
    "ascat":               _GENOME / "ascat_segments.tsv.gz",                # Figure3_revision/inputs/
    "amplicon_features":   _GENOME / "amplicon_features.tsv",                # Figure3_revision/inputs/ (AmpliconSuite)
    "amplicon_genes":      _GENOME / "amplicon_genes.tsv",                   # Figure3_revision/inputs/
    "profile_TW":          PROJECT / "Figures/inputs/profiles/profile_TW_OSCC.txt",                  # ploidy and sex
    "profile_TCGA":        PROJECT / "Figures/inputs/profiles/profile_TCGA_OSCC.txt",
    "profile_Mutographs":  PROJECT / "Figures/inputs/profiles/profile_Mutograph_OSCC.txt",
    "gene_exons":          IN / "gene_exons.tsv",                       # GRCh38 gene and coding exon coordinates (Ensembl)
    "convert":             IN / "convert.txt",                          # TW: patient ID <-> sequencing sample name (maf step)
    "maf_gene_rows":       IN / "maf_gene_rows.tsv",                    # written by the `maf` step
    "maf_tumours_seen":    IN / "maf_tumours_seen.tsv",                 # written by the `maf` step
    # optional: telomerecat tables (tumour / normal telomere length); used when they are there
    "telomere_TW":         PROJECT / "Figures/inputs/telomerecat/TW_OSCC_telomerecat_t75_tumour_normal.tsv",
    "telomere_TCGA":       PROJECT / "Figures/inputs/telomerecat/TCGA_OSCC_telomerecat_t75_tumour_normal.tsv",
    "telomere_Mutographs": PROJECT / "Figures/inputs/telomerecat/Mutograph_OSCC_telomerecat_t75_tumour_normal.tsv",
}
OPTIONAL = {"telomere_TW", "telomere_TCGA", "telomere_Mutographs"}

# Per-patient MAF files for the `maf` step (glob patterns; .maf or .maf.gz). Edit if they moved.
TSCC_ROOT = Path("/path/to/OSCC_project")
MAF_GLOBS = {
    "TW":         [str(TSCC_ROOT / "MAF/NIH/*.maf*")],
    "TCGA":       [str(TSCC_ROOT / "MAF/TCGA/*.maf*")],
    "Mutographs": [str(TSCC_ROOT / "MAF/Mutograph/*.maf*")],
}

# ====================================================================================
# SETTINGS
# ====================================================================================
COHORTS = ["TW", "TCGA", "Mutographs"]
EXCLUDED = {"HNC3844"}                    # not OSCC
NO_CONVERT = {"HNC4041", "HNC4046"}       # these two use their own <ID>_A files, never the convert.txt name
GENES = ["TERT", "ATRX", "DAXX"]
UPSTREAM_BP = 100_000                     # TERT rearrangement window upstream of the gene start
X_ZERO_MAX_FRACTION = 0.5                 # males: no X zero-copy call when this share of X is at zero copies
MIN_CDS_COVERED = 0.5                     # amplification: share of the coding bases ASCAT segments must cover
TRUNCATING_CLASSES = {"NONSENSE_MUTATION", "FRAME_SHIFT_DEL", "FRAME_SHIFT_INS", "SPLICE_SITE", "TRANSLATION_START_SITE"}
STATUS_LABEL = {"mutant": "TERT mutant", "wild_type": "TERT wild type"}


def say(text=""):
    print(text, flush=True)


def base_id(value) -> str:
    """HNC8307_A, PD52651_A_final, PD54171_tumor, a file name -> patient ID as in the profiles."""
    s = os.path.basename(str(value).strip())
    s = re.sub(r"\.(maf|vcf|txt|tsv)(\.gz)?$", "", s, flags=re.I)
    s = re.sub(r"_final$", "", s)
    s = re.sub(r"_(tumou?r|normal)(_recal)?$", "", s, flags=re.I)
    return re.sub(r"_A$", "", s)


def chrom_name(value) -> str:
    return re.sub(r"^chr", "", str(value).strip(), flags=re.I)


def read_genes(path):
    """gene -> {chrom, start, end, strand, cds: [(start, end, exon)]}"""
    genes = {}
    with open(path) as handle:
        rows = csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t")
        for r in rows:
            g = genes.setdefault(r["gene"], {"cds": []})
            if r["feature"] == "gene":
                g.update(chrom=chrom_name(r["chrom"]), start=int(r["start"]), end=int(r["end"]), strand=int(r["strand"]))
            elif r["feature"] == "CDS":
                g["cds"].append((int(r["start"]), int(r["end"]), r["exon"]))
    for name in GENES:
        if name not in genes or "start" not in genes[name] or not genes[name]["cds"]:
            sys.exit(f"ERROR: {path}: no gene / CDS rows for {name}")
    return genes


def check_inputs(keys):
    say("Inputs:")
    absent = []
    for key in keys:
        found = Path(INPUT[key]).is_file()
        note = "" if found else ("   (optional, not found)" if key in OPTIONAL else "   <-- NOT FOUND")
        say(f"  {key:<20} {INPUT[key]}{note}")
        if not found and key not in OPTIONAL:
            absent.append(key)
    return absent


def cohort_patients():
    """(cohort, patient) of the current cohorts, from the TERT call table."""
    rows = []
    with open(INPUT["tert_calls"]) as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            patient = base_id(r["tumour"])
            if patient not in EXCLUDED:
                rows.append((r["cohort"], patient))
    return rows


# ------------------------------------------------------------------------------------
# step maf (cluster)
# ------------------------------------------------------------------------------------
def step_maf(args):
    absent = check_inputs(["tert_calls", "gene_exons", "convert"])
    if absent:
        return 1
    genes = read_genes(INPUT["gene_exons"])
    region = {g: (genes[g]["chrom"], genes[g]["start"] - (UPSTREAM_BP if genes[g]["strand"] > 0 and g == "TERT" else 0),
                  genes[g]["end"] + (UPSTREAM_BP if genes[g]["strand"] < 0 and g == "TERT" else 0)) for g in GENES}
    globs = {c: list(MAF_GLOBS[c]) for c in COHORTS}
    for item in args.maf or []:
        cohort, _, pattern = item.partition("=")
        if cohort not in globs or not pattern:
            sys.exit(f"ERROR: --maf wants COHORT=pattern with COHORT in {COHORTS}, got {item!r}")
        globs[cohort] = [pattern]
    expected = defaultdict(set)
    for cohort, patient in cohort_patients():
        expected[cohort].add(patient)
    sample_to_patient = {}                        # TW sequencing sample name (NCI_12) -> patient ID
    with open(INPUT["convert"]) as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["patient"] not in NO_CONVERT and r["patient"] not in EXCLUDED:
                sample_to_patient[base_id(r["sample"])] = base_id(r["patient"])

    def resolve(cohort, barcode, path):
        """Patient of a MAF row: the name in the file, then the file name, then (TW) convert.txt for both.
        Returns (patient, how)."""
        names = [base_id(barcode), base_id(path)]
        for name in names:
            if name in expected[cohort]:
                return name, "own ID"
        if cohort == "TW":
            for name in names:
                if sample_to_patient.get(name) in expected[cohort]:
                    return sample_to_patient[name], "convert.txt"
        return names[0], ""

    kept, seen, problems = [], [], 0
    for cohort in COHORTS:
        files = sorted({f for pattern in globs[cohort] for f in glob.glob(pattern)})
        say(f"\n{cohort}: {len(files)} MAF file(s) from {', '.join(globs[cohort])}")
        if not files:
            say(f"WARNING: {cohort}: no MAF file found")
            problems += 1
        rows_per_tumour, resolved = Counter(), {}
        for path in files:
            opener = gzip.open if path.endswith(".gz") else open
            with opener(path, "rt", errors="replace") as handle:
                header = None
                for line in handle:
                    if line.startswith("#"):
                        continue
                    f = line.rstrip("\n").split("\t")
                    if header is None:
                        header = {name: i for i, name in enumerate(f)}
                        needed = ["Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Reference_Allele",
                                  "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "Variant_Classification", "Variant_Type"]
                        lacking = [n for n in needed if n not in header]
                        if lacking:
                            sys.exit(f"ERROR: {path}: MAF columns missing: {lacking}")
                        continue
                    if len(f) <= header["Tumor_Sample_Barcode"]:
                        continue
                    barcode = f[header["Tumor_Sample_Barcode"]]
                    key = (barcode, path)
                    if key not in resolved:
                        resolved[key] = resolve(cohort, barcode, path)
                    patient, how = resolved[key]
                    rows_per_tumour[(patient, barcode, os.path.basename(path), how)] += 1
                    symbol = f[header["Hugo_Symbol"]]
                    chrom = chrom_name(f[header["Chromosome"]])
                    try:
                        pos = int(f[header["Start_Position"]])
                    except ValueError:
                        continue
                    inside = [g for g in GENES if chrom == region[g][0] and region[g][1] <= pos <= region[g][2]]
                    if symbol not in GENES and not inside:
                        continue
                    get = lambda name: f[header[name]] if name in header and header[name] < len(f) else ""
                    kept.append({
                        "cohort": cohort, "patient": patient, "tumour_in_maf": barcode,
                        "gene": symbol if symbol in GENES else inside[0], "hugo_symbol": symbol,
                        "chrom": chrom, "start": pos, "end": get("End_Position"),
                        "ref": get("Reference_Allele"), "alt": get("Tumor_Seq_Allele2"),
                        "variant_classification": get("Variant_Classification"), "variant_type": get("Variant_Type"),
                        "HGVSc": get("HGVSc"), "HGVSp_Short": get("HGVSp_Short"), "transcript": get("Transcript_ID"),
                        "consequence": get("Consequence"), "t_depth": get("t_depth"), "t_alt_count": get("t_alt_count"),
                        "maf_file": os.path.basename(path),
                    })
        found = set()
        sources = defaultdict(set)
        for (patient, barcode, name, how), n in sorted(rows_per_tumour.items()):
            in_cohort = patient in expected[cohort]
            if in_cohort:
                found.add(patient)
                sources[patient].add((name, how))
            seen.append({"cohort": cohort, "patient": patient if in_cohort else "", "tumour_in_maf": barcode,
                         "maf_file": name, "matched_by": how, "maf_rows": n})
        converted = sorted(p for p, v in sources.items() if any(h == "convert.txt" for _, h in v))
        if converted:
            say(f"   matched through convert.txt: {len(converted)} ({', '.join(converted[:6])}{' ...' if len(converted) > 6 else ''})")
        twice = {p: sorted(n for n, _ in v) for p, v in sources.items() if len({n for n, _ in v}) > 1}
        if twice:
            problems += 1
            say(f"WARNING: {cohort}: {len(twice)} tumour(s) have rows in more than one MAF file (all rows are kept, "
                "duplicates are possible): " + "; ".join(f"{p}: {', '.join(v)}" for p, v in list(twice.items())[:5]))
        lost = sorted(expected[cohort] - found)
        say(f"   tumours of the current cohort with a MAF: {len(found)} of {len(expected[cohort])}")
        if lost:
            problems += 1
            say(f"WARNING: {cohort}: no MAF rows for {len(lost)} tumour(s): {', '.join(lost[:12])}{' ...' if len(lost) > 12 else ''}")
        other = sorted({s['tumour_in_maf'] for s in seen if s["cohort"] == cohort and not s["patient"]})
        if other:
            say(f"   not in the current cohort, ignored: {len(other)} ({', '.join(other[:6])}{' ...' if len(other) > 6 else ''})")
    kept = [r for r in kept if r["patient"] in expected[r["cohort"]]]
    IN.mkdir(exist_ok=True)
    for key, rows, columns in (
        ("maf_gene_rows", kept, ["cohort", "patient", "tumour_in_maf", "gene", "hugo_symbol", "chrom", "start", "end", "ref",
                                 "alt", "variant_classification", "variant_type", "HGVSc", "HGVSp_Short", "transcript",
                                 "consequence", "t_depth", "t_alt_count", "maf_file"]),
        ("maf_tumours_seen", seen, ["cohort", "patient", "tumour_in_maf", "maf_file", "matched_by", "maf_rows"]),
    ):
        with open(INPUT[key], "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        say(f"Written: {INPUT[key]}  ({len(rows)} rows)")
    say("\nDone." + (f" {problems} warning(s) above: check them before the call step." if problems else ""))
    return 0


# ------------------------------------------------------------------------------------
# step call
# ------------------------------------------------------------------------------------
def overlap(a_start, a_end, b_start, b_end):
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def step_call(args):
    import numpy as np
    import pandas as pd
    from scipy.stats import fisher_exact

    needed = [k for k in INPUT if k not in ("maf_gene_rows", "maf_tumours_seen")]
    if check_inputs(needed):
        say("ERROR: input table(s) not found.")
        return 1
    notes = []

    def warn(text):
        notes.append("WARNING: " + text)
        say("WARNING: " + text)

    genes = read_genes(INPUT["gene_exons"])
    tert = genes["TERT"]
    if tert["strand"] < 0:                       # upstream = higher coordinates
        tss, win_start, win_end = tert["end"], tert["start"], tert["end"] + UPSTREAM_BP
    else:
        tss, win_start, win_end = tert["start"], tert["start"] - UPSTREAM_BP, tert["end"]

    # ---------------------------------------------------------------- tumours, TERT status, ploidy, sex
    calls = pd.read_csv(INPUT["tert_calls"], sep="\t", dtype=str)
    calls["patient"] = calls["tumour"].map(base_id)
    calls = calls[~calls["patient"].isin(EXCLUDED)]
    if calls["patient"].duplicated().any():
        sys.exit("ERROR: a tumour occurs twice in the TERT call table")
    ok = calls["C228T_or_C250T_status"].isin(STATUS_LABEL) & (calls["C228T_or_C250T_power_ok"] == "True")
    calls["TERT_status"] = calls["C228T_or_C250T_status"].map(STATUS_LABEL).where(ok, "not callable")
    table = calls.set_index("patient")[["cohort", "TERT_status", "C228T_status", "C250T_status"]].copy()
    profile = []
    for cohort in COHORTS:
        p = pd.read_csv(INPUT["profile_" + cohort], sep="\t", dtype=str)
        p["patient"] = p["Patient"].map(base_id)
        profile.append(p[["patient", "Ploidy", "Sex"]])
    profile = pd.concat(profile).drop_duplicates("patient").set_index("patient")
    table["ploidy"] = pd.to_numeric(table.index.map(profile["Ploidy"]), errors="coerce")
    sex = table.index.map(profile["Sex"]).astype(str).str.strip().str.upper().str[:1]
    table["sex"] = np.where(sex.isin(["M", "F"]), sex, "unknown")
    for column, what in (("ploidy", "ploidy"),):
        lacking = table.index[table[column].isna()].tolist()
        if lacking:
            warn(f"no {what} in the profiles for {len(lacking)} tumour(s): {', '.join(lacking[:8])}")
    if (table["sex"] == "unknown").any():
        warn(f"sex unknown for {(table['sex'] == 'unknown').sum()} tumour(s); the male X rule is not applied to them")
    patients = set(table.index)
    events = []                                   # one row per event found

    def add(patient, gene, kind, detail):
        events.append({"cohort": table.at[patient, "cohort"], "patient": patient,
                       "TERT_status": table.at[patient, "TERT_status"], "gene": gene, "event": kind,
                       "detail": detail})

    # ---------------------------------------------------------------- copy number
    seg = pd.read_csv(INPUT["ascat"], sep="\t", dtype={"chr": str, "patient": str})
    seg["patient"] = seg["patient"].map(base_id)
    seg["chr"] = seg["chr"].map(chrom_name)
    seg["total"] = seg["nmajor"] + seg["nminor"]
    seg = seg[seg["patient"].isin(patients)]
    no_segments = sorted(patients - set(seg["patient"]))
    if no_segments:
        warn(f"no ASCAT segments for {len(no_segments)} tumour(s): {', '.join(no_segments[:8])}")
    x_zero_fraction = {}
    for patient, s in seg[seg["chr"] == "X"].groupby("patient"):
        length = (s["endpos"] - s["startpos"] + 1)
        x_zero_fraction[patient] = float(length[s["total"] == 0].sum() / length.sum()) if length.sum() else np.nan
    by_gene_segments = {}
    for g in GENES:
        info = genes[g]
        s = seg[(seg["chr"] == info["chrom"]) & (seg["endpos"] >= info["start"]) & (seg["startpos"] <= info["end"])]
        by_gene_segments[g] = {patient: sub for patient, sub in s.groupby("patient")}
    cds_bases = {g: sum(e - s + 1 for s, e, _ in genes[g]["cds"]) for g in GENES}

    def cds_copy_number(patient, gene):
        """coding bases covered, and coding bases per total copy number, from the ASCAT segments."""
        per_cn = Counter()
        sub = by_gene_segments[gene].get(patient)
        if sub is not None:
            for s_start, s_end, total in zip(sub["startpos"], sub["endpos"], sub["total"]):
                bases = sum(overlap(s_start, s_end, c_start, c_end) for c_start, c_end, _ in genes[gene]["cds"])
                if bases:
                    per_cn[int(total)] += bases
        return sum(per_cn.values()), per_cn

    for column in ("TERT_total_CN", "TERT_CDS_covered", "TERT_amplified"):
        table[column] = np.nan
    table["TERT_amplified"] = False
    for patient in table.index:
        covered, per_cn = cds_copy_number(patient, "TERT")
        table.at[patient, "TERT_CDS_covered"] = round(covered / cds_bases["TERT"], 3)
        if not covered:
            continue
        low, high = min(per_cn), max(per_cn)
        table.at[patient, "TERT_total_CN"] = low
        ploidy = table.at[patient, "ploidy"]
        if np.isfinite(ploidy) and low > 2 * ploidy + 1 and covered / cds_bases["TERT"] >= MIN_CDS_COVERED:
            table.at[patient, "TERT_amplified"] = True
            add(patient, "TERT", "amplification",
                f"total CN {low}{'-' + str(high) if high != low else ''} > 2 x ploidy + 1 = {2 * ploidy + 1:.2f}; "
                f"coding bases covered {covered / cds_bases['TERT']:.0%}")

    # ---------------------------------------------------------------- TERT on ecDNA (AmpliconSuite)
    table["TERT_on_ecDNA"] = False
    amp_genes = pd.read_csv(INPUT["amplicon_genes"], sep="\t", dtype=str)
    amp_genes["patient"] = amp_genes["patient"].map(base_id)
    for _, r in amp_genes[(amp_genes["gene"] == "TERT") & amp_genes["patient"].isin(patients)].iterrows():
        if re.sub(r"_\d+$", "", str(r["feature"])) != "ecDNA":
            continue
        table.at[r["patient"], "TERT_on_ecDNA"] = True
        add(r["patient"], "TERT", "on ecDNA",
            f"{r['amplicon']} {r['feature']}, gene CN {float(r['gene_cn']):.1f}" if str(r["gene_cn"]) not in ("", "nan") else f"{r['amplicon']} {r['feature']}")
    amp_features = pd.read_csv(INPUT["amplicon_features"], sep="\t", dtype=str)
    amp_features["patient"] = amp_features["patient"].map(base_id)
    ecdna = amp_features[amp_features["patient"].isin(patients) & (amp_features["classification"] == "ecDNA")]
    for _, r in ecdna.iterrows():                 # interval check, independent of the gene list
        for chrom, a, b in re.findall(r"chr([0-9XY]+):(\d+)-(\d+)", str(r["location"])):
            if chrom == tert["chrom"] and overlap(int(a), int(b), tert["start"], tert["end"]):
                if not table.at[r["patient"], "TERT_on_ecDNA"]:
                    table.at[r["patient"], "TERT_on_ecDNA"] = True
                    add(r["patient"], "TERT", "on ecDNA", f"{r['feature_id']} interval chr{chrom}:{a}-{b} (not in the gene list)")
                break

    # ---------------------------------------------------------------- structural variants
    sv = pd.read_csv(INPUT["sv"], sep="\t", dtype={"chrom": str, "chrom2": str, "patient": str})
    sv["patient"] = sv["patient"].map(base_id)
    sv = sv[sv["patient"].isin(patients)].copy()
    sv["chrom"], sv["chrom2"] = sv["chrom"].map(chrom_name), sv["chrom2"].map(chrom_name)
    no_sv = sorted(patients - set(sv["patient"]))
    if no_sv:
        notes.append(f"{len(no_sv)} tumour(s) have no Delly record at all in the SV table: {', '.join(no_sv[:8])}")

    def sv_text(r):
        second = f"{r['chrom2']}:{int(r['pos2'])}" if pd.notna(r["pos2"]) else "?"
        return f"{r['svtype']} {r['sv_id']} {r['chrom']}:{int(r['pos'])} - {second} ({r['connection']}; PE {r['PE']}, SR {r['SR']})"

    table["TERT_SV"] = ""
    in1 = (sv["chrom"] == tert["chrom"]) & sv["pos"].between(win_start, win_end)
    in2 = (sv["chrom2"] == tert["chrom"]) & sv["pos2"].between(win_start, win_end)
    for _, r in sv[in1 | in2].iterrows():
        where = []
        for chrom, pos in ((r["chrom"], r["pos"]), (r["chrom2"], r["pos2"])):
            if chrom == tert["chrom"] and pd.notna(pos) and win_start <= pos <= win_end:
                distance = int((pos - tss) * (-tert["strand"]))          # > 0 upstream of the transcription start
                where.append(f"{distance:,} bp upstream" if distance > 0 else "gene body")
        text = sv_text(r) + " [" + ", ".join(where) + "]"
        previous = table.at[r["patient"], "TERT_SV"]
        table.at[r["patient"], "TERT_SV"] = " | ".join(x for x in (previous, text) if x)
        add(r["patient"], "TERT", "rearrangement", text)
    table["TERT_rearranged"] = table["TERT_SV"] != ""

    for g in ("ATRX", "DAXX"):
        info = genes[g]
        table[g + "_alteration"] = ""

        def put(patient, column, text):
            previous = table.at[patient, column]
            table.at[patient, column] = " | ".join(x for x in (previous, text) if x)

        b1 = (sv["chrom"] == info["chrom"]) & sv["pos"].between(info["start"], info["end"])
        b2 = (sv["chrom2"] == info["chrom"]) & sv["pos2"].between(info["start"], info["end"])
        for (_, r), first, second in zip(sv[b1 | b2].iterrows(), b1[b1 | b2], b2[b1 | b2]):
            if first and second and r["chrom"] == r["chrom2"]:
                lo, hi = sorted((int(r["pos"]), int(r["pos2"])))
                exons = [e for s, e_, e in [(s, e_, e) for s, e_, e in info["cds"]] if overlap(lo, hi, s, e_)]
                if exons:                # (both ends inside with no coding exon between them: not counted)
                    text = sv_text(r) + f" [inside the gene, over coding exon(s) {','.join(map(str, sorted(map(int, exons))))}]"
                    put(r["patient"], g + "_alteration", text)
                    add(r["patient"], g, "SV breaking the gene", text)
            elif r["svtype"] != "DUP":
                # (a tandem duplication with one end inside the gene copies part of it next to itself:
                # one complete copy of the gene stays, so it is not counted)
                text = sv_text(r) + " [one breakpoint inside the gene]"
                put(r["patient"], g + "_alteration", text)
                add(r["patient"], g, "SV breaking the gene", text)
        # zero copies over coding sequence
        deletions = sv[(sv["svtype"] == "DEL") & (sv["chrom"] == info["chrom"]) & (sv["chrom2"] == info["chrom"])]
        for patient in table.index:
            covered, per_cn = cds_copy_number(patient, g)
            zero = per_cn.get(0, 0)
            if not zero:
                continue
            text = f"zero copies over {zero} of {cds_bases[g]} coding bases (ASCAT)"
            if info["chrom"] == "X" and table.at[patient, "sex"] != "F":
                d = deletions[deletions["patient"] == patient]
                supported = any(overlap(int(a), int(b), s, e) for a, b in zip(d["pos"], d["pos2"]) for s, e, _ in info["cds"])
                fraction = x_zero_fraction.get(patient, np.nan)
                if not supported or not (fraction < X_ZERO_MAX_FRACTION):
                    continue             # not confirmed: not counted
                text += " [male, Delly deletion over the coding sequence]"
            put(patient, g + "_alteration", text)
            add(patient, g, "homozygous deletion", text)

    # ---------------------------------------------------------------- mutations (MAF rows from the cluster step)
    maf_done = Path(INPUT["maf_gene_rows"]).is_file() and Path(INPUT["maf_tumours_seen"]).is_file()
    table["MAF_checked"] = False
    if not maf_done:
        warn("inputs/maf_gene_rows.tsv not found: ATRX / DAXX mutations are NOT in this run (run the `maf` step on TSCC "
             "and copy the two maf_* tables into inputs/). SV, copy-number and amplicon calls are complete.")
    else:
        seen = pd.read_csv(INPUT["maf_tumours_seen"], sep="\t", dtype=str, keep_default_na=False)
        table["MAF_checked"] = table.index.isin(set(seen["patient"]))
        lacking = table.index[~table["MAF_checked"]].tolist()
        if lacking:
            warn(f"{len(lacking)} tumour(s) had no MAF in the `maf` step (mutations not checked): {', '.join(lacking[:10])}")
        maf = pd.read_csv(INPUT["maf_gene_rows"], sep="\t", dtype=str, keep_default_na=False)
        for _, r in maf[maf["patient"].isin(patients)].iterrows():
            klass = r["variant_classification"].upper()
            change = r["HGVSp_Short"] or r["HGVSc"] or f"{r['ref']}>{r['alt']}"
            text = f"{r['variant_classification']} {change} (chr{r['chrom']}:{r['start']} {r['ref']}>{r['alt']})"
            if r["hugo_symbol"] in ("ATRX", "DAXX") and klass in TRUNCATING_CLASSES:
                g = r["hugo_symbol"]
                previous = table.at[r["patient"], g + "_alteration"]
                table.at[r["patient"], g + "_alteration"] = " | ".join(x for x in (previous, text) if x)
                add(r["patient"], g, "truncating mutation", text)

    # ---------------------------------------------------------------- telomere length (optional)
    telomere = []
    for cohort in COHORTS:
        path = Path(INPUT["telomere_" + cohort])
        if path.is_file():
            t = pd.read_csv(path, sep="\t")
            t["patient"] = t["patient"].map(base_id)
            telomere.append(t[["patient", "length_tumour", "length_normal"]].drop_duplicates("patient"))
    if telomere:
        t = pd.concat(telomere).set_index("patient")
        table["telomere_tumour_bp"] = table.index.map(t["length_tumour"])
        table["telomere_normal_bp"] = table.index.map(t["length_normal"])
        ratio = np.log2(table["telomere_tumour_bp"].where(table["telomere_tumour_bp"] > 0)
                        / table["telomere_normal_bp"].where(table["telomere_normal_bp"] > 0))
        table["telomere_log2_tumour_normal"] = ratio.round(3)
        table["telomere_ratio_percentile_in_cohort"] = (ratio.groupby(table["cohort"]).rank(pct=True) * 100).round(0)
    else:
        notes.append("No telomerecat table in inputs/: telomere columns left out.")

    # ---------------------------------------------------------------- labels
    table["ATRX_DAXX_altered"] = (table["ATRX_alteration"] != "") | (table["DAXX_alteration"] != "")
    table["alternative_mechanism_identified"] = (table["TERT_amplified"] | table["TERT_on_ecDNA"]
                                                 | table["TERT_rearranged"] | table["ATRX_DAXX_altered"])

    def label(r):
        if r["TERT_status"] == "TERT mutant":
            return "TERT promoter hotspot (C228T / C250T)"
        parts = [name for name, flag in (("TERT amplification", r["TERT_amplified"]),
                                         ("TERT on ecDNA", r["TERT_on_ecDNA"]),
                                         ("TERT rearrangement", r["TERT_rearranged"]),
                                         ("ATRX / DAXX alteration", r["ATRX_DAXX_altered"])) if flag]
        prefix = "" if r["TERT_status"] == "TERT wild type" else "hotspot status not callable; "
        return prefix + (" + ".join(parts) if parts else "none identified")
    table["mechanism"] = table.apply(label, axis=1)

    # ---------------------------------------------------------------- output
    OUT.mkdir(exist_ok=True)
    order = ["cohort", "TERT_status", "mechanism", "alternative_mechanism_identified",
             "TERT_amplified", "TERT_total_CN", "ploidy", "TERT_CDS_covered", "TERT_on_ecDNA", "TERT_rearranged", "TERT_SV",
             "ATRX_DAXX_altered", "ATRX_alteration", "DAXX_alteration", "sex", "MAF_checked", "C228T_status", "C250T_status"]
    order += [c for c in table.columns if c.startswith("telomere_")]
    table = table.sort_values(["cohort", "TERT_status"], key=lambda s: s.map({c: i for i, c in enumerate(COHORTS)}) if s.name == "cohort" else s)
    table[order].to_csv(OUT / "alt_mechanisms_per_tumour.tsv", sep="\t", index_label="patient", na_rep="NA")
    events = pd.DataFrame(events, columns=["cohort", "patient", "TERT_status", "gene", "event", "detail"])
    events.to_csv(OUT / "alt_mechanisms_events.tsv", sep="\t", index=False)

    # ---- the definitions used, with the number of tumours each one called (one table)
    def tumours(mask):
        hit = events[mask].drop_duplicates("patient")
        return int((hit["TERT_status"] == "TERT wild type").sum()), int((hit["TERT_status"] == "TERT mutant").sum())
    ev = lambda gene, kind: events["gene"].isin(gene if isinstance(gene, list) else [gene]) & (events["event"] == kind)
    ad = ["ATRX", "DAXX"]
    definitions = [
        ("TERT", "Rearrangement", f"Delly breakpoint inside TERT or up to {UPSTREAM_BP:,} bp upstream of the transcription start (chr{tert['chrom']}:{win_start:,}-{win_end:,})",
         "Delly PASS somatic SVs (Figure 3 table)", ev("TERT", "rearrangement")),
        ("TERT", "Amplification", f"total copy number > 2 x ploidy + 1 over all covered coding bases (lowest segment), at least {MIN_CDS_COVERED:.0%} of the coding bases covered (Figure 2 rule)",
         "ASCAT segments; ploidy from the profile", ev("TERT", "amplification")),
        ("TERT", "On ecDNA", "AmpliconSuite feature of class ecDNA that holds TERT (gene list, or interval overlapping the gene)",
         "AmpliconSuite (AmpliconClassifier)", ev("TERT", "on ecDNA")),
        ("ATRX / DAXX", "Truncating mutation", "MAF class: nonsense, frameshift deletion or insertion, splice site, translation start site",
         "per-patient MAF", ev(ad, "truncating mutation")),
        ("ATRX / DAXX", "SV breaking the gene", "Delly: one breakpoint inside the gene and the other outside (deletion, inversion, translocation; not a tandem duplication), or both inside with at least one coding exon between them",
         "Delly PASS somatic SVs (Figure 3 table)", ev(ad, "SV breaking the gene")),
        ("ATRX / DAXX", "Homozygous deletion", f"total copy number 0 over coding bases; ATRX in males: also a Delly deletion over the coding sequence and less than {X_ZERO_MAX_FRACTION:.0%} of X at zero copies (Figure 2 rule for X)",
         "ASCAT segments; Delly; sex from the profile", ev(ad, "homozygous deletion")),
        ("ATRX / DAXX", "Any of the three above", "truncating mutation, SV breaking the gene or homozygous deletion", "",
         events["gene"].isin(ad)),
        ("Any", "Any mechanism", "TERT rearrangement, TERT amplification, TERT on ecDNA or ATRX / DAXX alteration", "",
         events["patient"] == events["patient"]),
    ]
    n_wt, n_mut = int((table["TERT_status"] == "TERT wild type").sum()), int((table["TERT_status"] == "TERT mutant").sum())
    pd.DataFrame([{"gene": gene, "alteration": name, "rule": rule, "data": data,
                   f"TERT_wild_type_tumours_of_{n_wt}": tumours(mask)[0], f"TERT_mutant_tumours_of_{n_mut}": tumours(mask)[1]}
                  for gene, name, rule, data, mask in definitions]
                 ).to_csv(OUT / "alt_mechanisms_definitions.tsv", sep="\t", index=False)

    features = [("TERT rearrangement (gene or <= %d kb upstream)" % (UPSTREAM_BP // 1000), "TERT_rearranged"),
                ("TERT amplification", "TERT_amplified"), ("TERT on ecDNA", "TERT_on_ecDNA"),
                ("ATRX / DAXX alteration", "ATRX_DAXX_altered"),
                ("any alternative mechanism identified", "alternative_mechanism_identified")]
    if not maf_done:                              # say so in every ATRX / DAXX line of the summary
        features = [(name + (" [SV and copy number only: mutations not included yet]" if "ATRX" in name or "any alternative" in name else ""), column)
                    for name, column in features]
    rows = []
    groups = ["TERT wild type", "TERT mutant"]
    for name, column in features:
        for cohort in COHORTS + ["All"]:
            sub = table if cohort == "All" else table[table["cohort"] == cohort]
            k = {g: int(sub.loc[sub["TERT_status"] == g, column].sum()) for g in groups}
            n = {g: int((sub["TERT_status"] == g).sum()) for g in groups}
            odds, p = (np.nan, np.nan)
            if all(n.values()):
                odds, p = fisher_exact([[k[groups[0]], n[groups[0]] - k[groups[0]]], [k[groups[1]], n[groups[1]] - k[groups[1]]]])
            rows.append({"feature": name, "cohort": cohort,
                         "wild_type_with/n": f"{k[groups[0]]}/{n[groups[0]]}", "mutant_with/n": f"{k[groups[1]]}/{n[groups[1]]}",
                         "wild_type_%": round(100 * k[groups[0]] / n[groups[0]], 1) if n[groups[0]] else np.nan,
                         "mutant_%": round(100 * k[groups[1]] / n[groups[1]], 1) if n[groups[1]] else np.nan,
                         "odds_ratio_wild_type_vs_mutant": odds, "fisher_p": p})
    summary = pd.DataFrame(rows)
    summary.to_csv(OUT / "alt_mechanisms_summary.tsv", sep="\t", index=False, na_rep="NA", float_format="%.4g")

    lines = ["Alternative telomere maintenance mechanisms by TERT promoter status",
             f"tumours: {len(table)} ({', '.join(f'{c} {int((table.cohort == c).sum())}' for c in COHORTS)}); "
             + ", ".join(f"{g} {int((table.TERT_status == g).sum())}" for g in groups + ["not callable"]),
             "mutations (MAF): " + ("checked in %d of %d tumours" % (int(table["MAF_checked"].sum()), len(table)) if maf_done
                                    else "NOT INCLUDED (maf step not run yet)"), ""]
    for name, column in features:
        lines.append(name)
        for _, r in summary[summary["feature"] == name].iterrows():
            p = "" if pd.isna(r["fisher_p"]) else f"   Fisher P = {r['fisher_p']:.3g}"
            lines.append(f"   {r['cohort']:<11} wild type {r['wild_type_with/n']:>7} ({r['wild_type_%']:>4}%)   "
                         f"mutant {r['mutant_with/n']:>7} ({r['mutant_%']:>4}%){p}")
    wt = table[table["TERT_status"] == "TERT wild type"]
    lines += ["", "TERT wild-type tumours by mechanism"]
    lines += [f"   {n:>4}  {m}" for m, n in wt["mechanism"].value_counts().items()]
    tier1 = table[table["ATRX_DAXX_altered"]]
    lines += ["", f"Tumours with an ATRX / DAXX alteration: {len(tier1)}"]
    for patient, r in tier1.iterrows():
        tel = ""
        if "telomere_log2_tumour_normal" in table.columns and pd.notna(r["telomere_log2_tumour_normal"]):
            tel = (f"; telomere log2 T/N {r['telomere_log2_tumour_normal']:+.2f} "
                   f"(percentile {r['telomere_ratio_percentile_in_cohort']:.0f} of its cohort)")
        lines.append(f"   {r['cohort']} {patient} [{r['TERT_status']}, {r['sex']}] "
                     + " || ".join(f"{g}: {r[g + '_alteration']}" for g in ("ATRX", "DAXX") if r[g + "_alteration"]) + tel)
    if notes:
        lines += ["", "NOTES"] + ["   " + n for n in notes]
    (OUT / "alt_mechanisms_summary.txt").write_text("\n".join(lines) + "\n")
    say("\n" + "\n".join(lines))
    say(f"\nWritten to {OUT}: alt_mechanisms_per_tumour.tsv, alt_mechanisms_events.tsv, "
        "alt_mechanisms_summary.tsv, alt_mechanisms_summary.txt, alt_mechanisms_definitions.tsv")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="step", required=True)
    p = sub.add_parser("maf", help="TSCC: collect the TERT / ATRX / DAXX rows of the per-patient MAF files")
    p.add_argument("--maf", action="append", metavar="COHORT=PATTERN",
                   help="MAF glob for one cohort instead of MAF_GLOBS, e.g. TW='/path/NIH/*.maf'")
    sub.add_parser("call", help="per-tumour calls and summary")
    args = parser.parse_args()
    return step_maf(args) if args.step == "maf" else step_call(args)


if __name__ == "__main__":
    sys.exit(main())
