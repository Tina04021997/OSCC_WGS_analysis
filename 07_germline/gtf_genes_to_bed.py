#!/usr/bin/env python3
"""
Extract gene-body coordinates for a specified gene list from a GENCODE/Ensembl
GTF file and write a padded BED file (~500 bp of flank, as in the gene-panel
BED).

Usage:
    python3 gtf_genes_to_bed.py --gtf gencode.v36.annotation.gtf.gz \
        --genes gene_list_APOBEC.txt --pad 500 -o targets_hg38_APOBEC.bed
"""
import argparse
import gzip
import re
import sys


def open_maybe_gzip(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def parse_gene_name(attr_field):
    m = re.search(r'gene_name "([^"]+)"', attr_field)
    return m.group(1) if m else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gtf", required=True, help="GENCODE/Ensembl GTF file (.gtf or .gtf.gz)")
    ap.add_argument("--genes", required=True, help="File with one gene symbol per line")
    ap.add_argument("--pad", type=int, default=500, help="Flanking bp added on each side (default 500)")
    ap.add_argument("-o", "--out", required=True, help="Output BED file")
    args = ap.parse_args()

    wanted = set(l.strip() for l in open(args.genes) if l.strip())
    found = {}

    with open_maybe_gzip(args.gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            chrom, _, _, start, end, _, strand, _, attrs = fields
            gene_name = parse_gene_name(attrs)
            if gene_name in wanted:
                start = int(start) - 1  # GTF is 1-based inclusive; BED is 0-based half-open
                end = int(end)
                if gene_name in found:
                    prev_chrom, prev_start, prev_end = found[gene_name]
                    if prev_chrom != chrom:
                        print(f"WARNING: {gene_name} found on multiple chromosomes "
                              f"({prev_chrom}, {chrom}) -- keeping the first ({prev_chrom}), "
                              f"check manually", file=sys.stderr)
                        continue
                    else:
                        start = min(start, prev_start)
                        end = max(end, prev_end)
                        found[gene_name] = (chrom, start, end)
                        continue
                found[gene_name] = (chrom, start, end)

    missing = wanted - set(found.keys())
    if missing:
        print(f"WARNING: {len(missing)} gene(s) not found in GTF (check symbol spelling/aliases): "
              f"{sorted(missing)}", file=sys.stderr)

    rows = []
    for gene, (chrom, start, end) in found.items():
        padded_start = max(0, start - args.pad)
        padded_end = end + args.pad
        rows.append((chrom, padded_start, padded_end, gene))
    rows.sort(key=lambda r: (r[0], r[1]))

    with open(args.out, "w") as out:
        for chrom, start, end, gene in rows:
            out.write(f"{chrom}\t{start}\t{end}\t{gene}\n")

    print(f"Wrote {len(found)}/{len(wanted)} genes to {args.out}")


if __name__ == "__main__":
    main()
