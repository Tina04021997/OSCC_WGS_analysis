#!/usr/bin/env python3
"""Final per-patient germline table for each cohort: genetic ancestry, ALDH2 rs671, APOBEC3 rs1014971
and the APOBEC3A/3B deletion (read-depth copy-number call).

Reads, for each cohort (nothing is recalculated, nothing existing is modified):
  <COHORT>/<COHORT>.txt                                              patient list (column 1)
  <COHORT>/joint_vcf/<COHORT>_rs671_genotypes.txt                    optional; bcftools query, see RS671_REF below
  <COHORT>/joint_vcf_APOBEC/<COHORT>_rs1014971_genotypes.tsv         from B4_rs1014971.sh
  <COHORT>/joint_vcf_APOBEC/<COHORT>_APOBEC3AB_deletion_status.tsv   from B3_rs12628403.sh
  profile_TW_OSCC.txt, profile_TCGA_OSCC.txt, profile_Mutograph_OSCC.txt   (in the workdir; columns
                                                                     "Patient" and "Ancestry")

Writes:
  <COHORT>/<COHORT>_germline_rs671_rs1014971_A3ABdel.tsv             one row per patient
  germline_rs671_rs1014971_A3ABdel_all_cohorts.tsv                   all cohorts stacked

Usage (standard library only, any Python 3.6+):
  python B5_summary.py                         # NIH_OSCC TCGA_OSCC Mutograph_OSCC
  python B5_summary.py NIH_OSCC                # one cohort
  python B5_summary.py --workdir /other/path NIH_OSCC
  python B5_summary.py --profile-dir /folder/with/profiles      # if the profiles are not in the workdir
"""
import argparse
import csv
import os
import sys
from collections import Counter

WORKDIR = ("/path/to/projects/"
           "OSCC_NIH_TCGA_Mutograph/germline_analysis")
COHORTS = ["NIH_OSCC", "TCGA_OSCC", "Mutograph_OSCC"]
PROFILES = {"NIH_OSCC": "profile_TW_OSCC.txt",
            "TCGA_OSCC": "profile_TCGA_OSCC.txt",
            "Mutograph_OSCC": "profile_Mutograph_OSCC.txt"}

RS671_REF, RS671_ALT = "G", "A"          # genotype file: bcftools query -r chr12:111803962-111803962 -i 'REF="G" && ALT="A"'
                                         #   -f '[%SAMPLE\t%GT\t%DP\t%GQ\t%FT\n]' <joint VCF of the cohort>
DEL_HOM_CUT, DEL_HET_CUT = 0.25, 0.75    # depth-ratio cut-offs

COLUMNS = ["cohort", "sample", "Ancestry",
           "rs671_GT", "rs671_alleles", "rs671_filter", "rs671_carrier",
           "rs1014971_GT", "rs1014971_alleles", "rs1014971_carrier",
           "rs12628403_GT", "A3AB_depth_ratio", "A3AB_intact_copies", "A3AB_deletion",
           "n_positive"]


def key(name):
    """Sample name used for matching between tables (tolerates a _normal suffix)."""
    name = name.strip().replace("\r", "")
    return name[:-len("_normal")] if name.endswith("_normal") else name


def patient_id(name):
    """Patient ID used to match the profile files: drop a trailing _normal and/or _A."""
    name = key(name)
    return name[:-2] if name.endswith("_A") else name


def read_ancestry(path, warn):
    """Returns dict patient -> ancestry, or None if the profile is missing or has no such columns."""
    if not os.path.isfile(path):
        warn("profile not found, Ancestry will be NA: " + path)
        return None
    anc = {}
    # the csv module is needed: the TW profile has quoted fields containing line breaks
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames or "Patient" not in reader.fieldnames or "Ancestry" not in reader.fieldnames:
            warn("no 'Patient' and 'Ancestry' columns, Ancestry will be NA: " + path)
            return None
        for row in reader:
            pid = patient_id(row["Patient"] or "")
            if pid:
                anc[pid] = (row["Ancestry"] or "").strip() or "NA"
    return anc


def norm_gt(gt):
    """0|1 -> 0/1, 1/0 -> 0/1; anything with a missing allele -> ./."""
    alleles = gt.replace("|", "/").split("/")
    if len(alleles) != 2 or any(a in (".", "") for a in alleles):
        return "./."
    return "/".join(sorted(alleles, key=lambda a: int(a) if a.isdigit() else 99))


def gt_to_bases(gt, ref, alt):
    """0/1 with REF=C, ALT=T -> C/T. Returns NA if it cannot be translated."""
    if gt == "./.":
        return "NA"
    bases = [ref] + alt.split(",")
    try:
        return "/".join(bases[int(a)] for a in gt.split("/"))
    except (ValueError, IndexError):
        return "NA"


def carrier(gt):
    """yes = at least one ALT allele, no = 0/0, NA = no genotype."""
    if gt == "./.":
        return "NA"
    return "yes" if any(a != "0" for a in gt.split("/")) else "no"


def read_patients(path):
    patients = []
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if parts:
                patients.append(key(parts[0]))
    return patients


def read_rs671(path, warn):
    """Returns (dict sample -> (GT, filter), status) with status in missing / empty / ok."""
    if not os.path.isfile(path):
        warn("rs671 file not found, the rs671 columns are NA for this cohort: " + path)
        return {}, "missing"
    table = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 2 or not f[0].strip():
                continue
            ft = f[4].strip() if len(f) > 4 and f[4].strip() else "."
            table[key(f[0])] = (norm_gt(f[1].strip()), ft)
    if not table:
        warn("rs671 file is empty: no G>A record in the joint VCF, so no patient carries the A allele "
             "(or the record was removed by filtering). Patients are reported as 0/0(no_record).")
        return {}, "empty"
    return table, "ok"


def read_header_table(path, label, warn):
    """Tab-separated table with a header; returns dict sample -> row dict."""
    if not os.path.isfile(path):
        warn("%s file not found: %s" % (label, path))
        return None
    table = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f and f[0].strip():
                table[key(f[0])] = dict(zip(header, f))
    return table


def summarise(cohort, workdir, profile_dir):
    warnings = []
    warn = warnings.append
    cdir = os.path.join(workdir, cohort)
    apo = os.path.join(cdir, "joint_vcf_APOBEC")

    list_path = os.path.join(cdir, cohort + ".txt")
    if not os.path.isfile(list_path):
        print("ERROR: patient list not found, skipping %s: %s" % (cohort, list_path))
        return []
    patients = read_patients(list_path)

    rs671, rs671_status = read_rs671(os.path.join(cdir, "joint_vcf", cohort + "_rs671_genotypes.txt"), warn)
    snp = read_header_table(os.path.join(apo, cohort + "_rs1014971_genotypes.tsv"), "rs1014971 (B4)", warn)
    dele = read_header_table(os.path.join(apo, cohort + "_APOBEC3AB_deletion_status.tsv"), "deletion (B3)", warn)

    ancestry = None
    if cohort in PROFILES:
        ancestry = read_ancestry(os.path.join(profile_dir, PROFILES[cohort]), warn)
    else:
        warn("no profile file is defined for cohort %s, Ancestry will be NA" % cohort)

    rows = []
    for s in patients:
        r = dict.fromkeys(COLUMNS, "NA")
        r["cohort"], r["sample"] = cohort, s
        if ancestry is not None:
            r["Ancestry"] = ancestry.get(patient_id(s), "NA")

        # --- ALDH2 rs671 -------------------------------------------------------------
        if rs671_status == "empty":
            r["rs671_GT"], r["rs671_alleles"], r["rs671_carrier"] = "0/0(no_record)", RS671_REF + "/" + RS671_REF, "no"
        elif rs671_status == "ok" and s in rs671:
            gt, ft = rs671[s]
            r["rs671_GT"], r["rs671_filter"] = gt, ft
            r["rs671_alleles"] = gt_to_bases(gt, RS671_REF, RS671_ALT)
            r["rs671_carrier"] = carrier(gt)

        # --- APOBEC3 rs1014971 -------------------------------------------------------
        if snp is not None and s in snp:
            row = snp[s]
            raw = row.get("rs1014971_GT", "NA")
            if raw.startswith("0/0(no_record)"):
                r["rs1014971_GT"], r["rs1014971_carrier"] = raw, "no"
            elif raw != "NA":
                gt = norm_gt(raw)
                r["rs1014971_GT"] = gt
                r["rs1014971_alleles"] = gt_to_bases(gt, row.get("REF", "NA"), row.get("ALT", "NA"))
                r["rs1014971_carrier"] = carrier(gt)

        # --- APOBEC3A/3B deletion, read-depth call -----------------------------------
        if dele is not None and s in dele:
            row = dele[s]
            r["rs12628403_GT"] = row.get("rs12628403_GT", "NA").replace("|", "/")
            ratio = row.get("depth_ratio", "NA")
            try:
                x = float(ratio)
                copies = 0 if x < DEL_HOM_CUT else (1 if x < DEL_HET_CUT else 2)
                r["A3AB_depth_ratio"], r["A3AB_intact_copies"] = ratio, str(copies)
                r["A3AB_deletion"] = "yes" if copies < 2 else "no"
            except ValueError:
                pass

        flags = [r["rs671_carrier"], r["rs1014971_carrier"], r["A3AB_deletion"]]
        r["n_positive"] = "NA" if "NA" in flags else str(flags.count("yes"))
        rows.append(r)

    # patients present in an input table but absent from the list (name mismatch?)
    listed = set(patients)
    for label, table in (("rs671", rs671), ("rs1014971", snp or {}), ("deletion", dele or {})):
        extra = sorted(set(table) - listed)
        if extra:
            warn("%d sample(s) in the %s table are not in %s.txt: %s" % (len(extra), label, cohort, ", ".join(extra[:5])))

    if ancestry is not None:
        no_anc = [r["sample"] for r in rows if r["Ancestry"] == "NA"]
        if no_anc:
            warn("%d patient(s) not found in %s: %s" % (len(no_anc), PROFILES[cohort], ", ".join(no_anc[:5])))

    out = os.path.join(cdir, cohort + "_germline_rs671_rs1014971_A3ABdel.tsv")
    write_table(out, rows)

    print("================ %s  (%d patients)" % (cohort, len(rows)))
    for w in warnings:
        print("WARNING: " + w)
    for col, label in (("Ancestry", "ancestry"), ("rs671_alleles", "rs671"), ("rs1014971_alleles", "rs1014971"),
                       ("A3AB_intact_copies", "A3A/3B intact copies")):
        counts = Counter(r[col] for r in rows)
        print("  %-22s %s" % (label + ":", "   ".join("%s=%d" % kv for kv in sorted(counts.items()))))
    for col in ("rs671_carrier", "rs1014971_carrier", "A3AB_deletion"):
        counts = Counter(r[col] for r in rows)
        n = counts["yes"] + counts["no"]
        pct = " (%.1f%%)" % (100.0 * counts["yes"] / n) if n else ""
        print("  %-22s yes=%d%s   no=%d   NA=%d" % (col + ":", counts["yes"], pct, counts["no"], counts["NA"]))
    flagged = [r["sample"] for r in rows if r["rs671_filter"] not in ("NA", ".", "PASS")]
    if flagged:
        print("  rs671 genotypes with a filter flag (check before using): " + ", ".join(flagged))
    print("  written: " + out)
    return rows


def write_table(path, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(r[c] for c in COLUMNS) + "\n")


def rate(rows, col):
    counts = Counter(r[col] for r in rows)
    n = counts["yes"] + counts["no"]
    return "%d/%d (%.0f%%)" % (counts["yes"], n, 100.0 * counts["yes"] / n) if n else "NA"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cohorts", nargs="*", default=COHORTS, help="default: " + " ".join(COHORTS))
    ap.add_argument("--workdir", default=WORKDIR)
    ap.add_argument("--profile-dir", default=None, help="folder with the profile_*.txt files (default: the workdir)")
    args = ap.parse_args()
    if not os.path.isdir(args.workdir):
        sys.exit("ERROR: workdir not found: " + args.workdir)

    all_rows = []
    for cohort in args.cohorts:
        all_rows.extend(summarise(cohort, args.workdir, args.profile_dir or args.workdir))
    if len(args.cohorts) > 1 and all_rows:
        out = os.path.join(args.workdir, "germline_rs671_rs1014971_A3ABdel_all_cohorts.tsv")
        write_table(out, all_rows)
        print("================ all cohorts: %d patients written to %s" % (len(all_rows), out))
        print("  %-9s %4s  %-16s %-18s %s" % ("ancestry", "n", "rs671 carrier", "rs1014971 T carrier", "A3A/3B deletion"))
        for anc in sorted(set(r["Ancestry"] for r in all_rows)):
            sub = [r for r in all_rows if r["Ancestry"] == anc]
            print("  %-9s %4d  %-16s %-18s %s" % (anc, len(sub), rate(sub, "rs671_carrier"),
                                                  rate(sub, "rs1014971_carrier"), rate(sub, "A3AB_deletion")))


if __name__ == "__main__":
    main()
