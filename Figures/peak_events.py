"""ASCAT event of a tumour at a GISTIC2 peak: the one per-tumour definition of a peak call in Figures/.

A tumour has the event at a peak when an ASCAT segment that touches the wide peak is below (deletion peak) or
above (amplification peak) the copy-number baseline of the tumour (2, 4 or 8 copies: 2 x 2^WGD). This is the
rule of the loci of the genome architecture page (locus_event in modules/genome_architecture/make_figure3.py),
applied to any peak. GISTIC2 gives the regions (wide peaks, q values); its per-tumour amplitude classes are not
used, because they are set against two copies in every tumour and so miss losses in genome-doubled tumours.

Classes (column event): none | focal | sub-arm | arm-level | deep (deletion: 0 copies; amplification: more than
2 x ploidy + 1 copies) | not covered. extent_of_event keeps the extent of a deep event.

    calls(peaks, tumours, segments_by_patient, genome)   used inside the genome architecture scripts
    from_files(peaks)                                    for the other scripts: reads the genome module's files
    binary(table)                                        patient x peak: 1 event, 0 none, NaN not covered
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
GENOME = HERE / "modules" / "genome_architecture"
AUTOSOMES = [str(i) for i in range(1, 23)]
COLUMNS = ["patient", "peak", "direction", "band", "chr", "wide_start", "wide_end", "event", "extent_of_event",
           "total_CN_at_peak", "event_run_bp", "arm_share_in_state"]


def calls(peaks, tumours, segments_by_patient, genome):
    """peaks: columns peak, direction (amp/del), band, chr, wide_start, wide_end. tumours: indexed by patient, with
    CN_evaluable, neutral_total_CN and ploidy. segments_by_patient: patient -> ASCAT segments (chr, startpos, endpos,
    nmajor, nminor). genome: the genome architecture script (locus_event, ARMS, CHR_LEN). One row per tumour and peak."""
    rows = []
    for patient, tumour in tumours.iterrows():
        if str(tumour["CN_evaluable"]).lower() != "true":
            continue
        seg = segments_by_patient.get(patient)
        if seg is None:
            continue
        seg = seg[seg["chr"].astype(str).isin(AUTOSOMES)].sort_values(["chr", "startpos"])     # as analyse_copy_number
        by_chrom = {str(c): s for c, s in seg.groupby("chr")}
        for p in peaks.itertuples(index=False):
            chrom, start, end = str(p.chr), int(p.wide_start), int(p.wide_end)
            result = ("not covered", "", np.nan, np.nan, np.nan, np.nan)
            if chrom in AUTOSOMES:
                middle = (start + end) / 2
                arm = next(((a0, a1) for _, c, a0, a1 in genome.ARMS if c == int(chrom) and a0 <= middle <= a1),
                           (0, genome.CHR_LEN[int(chrom)]))
                result = genome.locus_event(by_chrom.get(chrom), start, end, p.direction, float(tumour["neutral_total_CN"]),
                                            float(tumour["ploidy"]), arm)
            rows.append(dict(zip(COLUMNS, (patient, p.peak, p.direction, getattr(p, "band", ""), chrom, start, end,
                                           result[0], result[1], result[2], result[3], result[4]))))
    return pd.DataFrame(rows, columns=COLUMNS)


def from_files(peaks):
    """The same calls from the files of the genome architecture module (run that module first)."""
    import figlib as L
    genome = L.load_module("genome_architecture", "make_figure3.py")
    tumours = pd.read_csv(GENOME / "out" / "Figure3_per_tumour.tsv", sep="\t", dtype={"patient": str}).set_index("patient")
    ascat = pd.read_csv(GENOME / "inputs" / "ascat_segments.tsv.gz", sep="\t", dtype={"chr": str, "patient": str})
    for column in ("startpos", "endpos", "nmajor", "nminor"):
        ascat[column] = pd.to_numeric(ascat[column], errors="coerce")
    ascat = ascat.dropna(subset=["startpos", "endpos", "nmajor", "nminor"])
    return calls(peaks, tumours, {p: t for p, t in ascat.groupby("patient")}, genome)


def binary(table):
    """patient x peak: 1.0 event, 0.0 none, NaN not covered."""
    value = table["event"].map(lambda e: np.nan if e == "not covered" else float(e != "none"))
    return table.assign(value=value).pivot(index="patient", columns="peak", values="value")
