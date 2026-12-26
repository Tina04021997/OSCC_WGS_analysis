#!/usr/bin/env python3
"""
Report per-sample, per-gene TSG biallelic inactivation and oncogene activation
for the TW, TCGA, and Mutograph OSCC cohorts.

Primary definitions implemented
-------------------------------
TSG_INACTIVATED = 1 only for one of the following events. Each call names ONE
primary mechanism, the first that holds in this order (see "Composite calls"):
    1) Homozygous deletion, whole gene (HOMDEL_WHOLE_CDS): every preferred-
       transcript CDS base is at zero copies (ASCAT nMajor == 0 and
       nMinor == 0; bases between two segments: see "Composite calls").
       Standalone call: no second event is combined with it.
    2) Homozygous deletion, partial (HOMDEL_PARTIAL_CDS): some preferred-
       transcript CDS bases at zero copies, not shown for all of them.
    3) Loss + Mutation (LOSS_MUTATION): a qualifying preferred-transcript
       somatic TSG mutation whose own position lies in an ASCAT segment with
       nMinor == 0 and nMajor > 0 (LOH at the mutation locus).
    4) Loss + CDS-disrupting SV (LOSS_CDS_DISRUPTING_SV): a qualifying DELLY
       event with a predicted coding consequence plus an independent preferred-
       transcript CDS overlap with ASCAT nMinor == 0; for a deletion, the
       nMinor == 0 CDS must lie outside the deleted interval (whole-gene
       deletions and whole-gene inversions are not coding-disrupting; see
       "Inversions and deletions")
    5) Germline + Somatic Mutation: qualifying rare germline PTV plus a distinct
       qualifying somatic TSG mutation; phase is not required
    6) Germline + Loss: qualifying rare germline PTV whose own position has
       nMinor == 0 and nMajor > 0; phase is not required
    7) Germline + CDS-disrupting SV: qualifying rare germline PTV plus a strict
       CDS-disrupting DELLY event; phase is not required

The following are reported but do NOT make TSG_INACTIVATED=1:
    - somatic mutation alone
    - exon-disrupting SV alone
    - LOH alone
    - germline PTV alone
    - two unphased somatic mutations

ONCOGENE_ACTIVATED = 1 for any one qualifying activating event:
    1) exact Cancer Hotspots v2 missense variant, or a Cancer Hotspots v2
       residue match for an in-frame indel. Cancer Hotspots transcript matching
       is preferred; a RefSeq-MAF/Ensembl-hotspot namespace bridge is permitted
       only when the same MAF protein change passes the existing hotspot rule
    2) exact curated activating mutation supplied in --known-variants-tsv
    3) high-level amplification: in the patient, 100% of the preferred-
       transcript CDS is covered by ASCAT segments with
       nMajor + nMinor > 2 * patient_ploidy + 1.

Raw DELLY gene-pair rearrangements are candidates only. They are never treated
as confirmed oncogenic fusions because DELLY coordinates alone do not establish
sense orientation, compatible exon phase, an in-frame product, domain retention,
or RNA expression support.

Important required extra input
------------------------------
A GRCh38 Ensembl/GENCODE GTF is required to define coding exons and gene spans.
Use the GTF corresponding as closely as possible to the VEP/Ensembl release used
for annotation. Exact driver transcript IDs from drivers.tsv are required for strict exon-based
TSG calls. If the preferred transcript is absent or has no CDS records in the GTF,
the gene model is marked unresolved and strict homozygous-deletion or
Loss + CDS-disrupting SV calls are
disabled for that gene. The full gene span is retained only for non-strict QC and
candidate rearrangement annotation.
The germline input is pinned to the exact production VEP+LOFTEE VCF for each cohort;
no directory auto-discovery or fallback VCF selection is used. It is the complete file
<COHORT>/vep_complete/ (gene panel plus ANKRD11, HUWE1, MYH9, TGFBR2 and USP9X, which the
first panel did not hold; written by germline_analysis/C*.sh). The run stops if a tumour
suppressor of TSG_GENES has no record at all in a cohort's germline VCF: such a gene would
otherwise be read as "no germline variant" in every patient.

Qualifying somatic TSG mutations are transcript-restricted:
    - stop-gained or frameshift consequence on the preferred driver transcript
    - canonical splice-donor/acceptor consequence at a preferred-transcript
      exon junction (the intentional non-CDS exception)
    - curated exact TSG-driver missense/in-frame mutation whose qualifying
      consequence is on the preferred transcript
    - IntOGen 2D/3D cluster missense/in-frame mutation whose qualifying
      consequence is on the preferred transcript; 3D residue numbering must
      be resolved on that transcript
    - TP53 only: missense/in-frame mutation whose qualifying consequence is on
      the preferred transcript and whose residue lies within 100-288, the
      DNA-binding domain (Pfam PF00870) reported as significantly enriched in
      the DOMAIN column of drivers.tsv (TSG_DOMAIN_MISSENSE_RANGES)

The preferred Ensembl transcript may be matched directly or through its CCDS
alias recorded in the supplied GTF. A MAF consequence from an unrelated
transcript is not accepted merely because the variant lies somewhere in the
gene. A frameshift indel can additionally be proven geometrically when its
allele-length change is not divisible by three and it overlaps preferred CDS.

All protein-altering somatic mutations (TSGs; additive output, no effect on calls)
--------------------------------------------------------------------------------
Independently of the qualifying-mutation rules above, every somatic MAF variant
in a TSG is also checked for a protein-altering consequence on the preferred
transcript (same sample/FILTER/Mutation_Status filters and ENST/CCDS-alias
matching). Written to {gene}_protein_altering as
    <CATEGORY>:<MAF class>:<protein>:tx=...@chrom:pos:ref>alt;source=<EFFECT>_<match>
with CATEGORY TRUNCATING (stop_gained, frameshift_variant, splice_acceptor/
donor_variant at a canonical +/-1-2 junction base, start_lost), MISSENSE
(missense_variant) or INFRAME (inframe_insertion/deletion,
protein_altering_variant, stop_lost). Coding consequences require preferred-CDS
overlap (except stop_lost). Every qualifying mutation is also listed here.
Non-silent coding MAF variants without such a preferred-transcript consequence
are listed in {gene}_protein_altering_not_preferred for audit.

Composite calls
---------------
One primary mechanism. {gene}_status is INACTIVATED_<primary mechanism>; the
primary mechanism is the first that holds in the order 1-7 above
(TSG_MECHANISM_PRECEDENCE). {gene}_evidence lists every mechanism that holds
(primary first), then the notes. A status never joins two mechanisms.

Loss definitions. The primary rule ("locus") is the one above. The call under
each sensitivity definition is written to {gene}_definitions as
"locus=1;anyCDS=1;CDS50=1;CDS100=0;locus_whole_homdel_only=1;locus_no_boundary_SV=1":
    locus                    primary rule
    anyCDS                   Loss = nMinor == 0 over any CDS base; homozygous
                             deletion = any CDS base at zero copies (the loss
                             hit of the original rule, with one primary
                             mechanism and the chromosome X rule)
    CDS50 / CDS100           Loss = nMinor == 0 over >= 50% / 100% of the CDS;
                             homozygous deletion = >= 50% / 100% of the CDS
    locus_whole_homdel_only  primary rule without the partial-homozygous-
                             deletion mechanism (a tumour with a partial
                             deletion is still called if another mechanism
                             holds, e.g. LOH + the deleting SV)
    locus_no_boundary_SV     primary rule without the SVs flagged
                             SV_LOH_BOUNDARY_AT_BREAKPOINT
{gene}_status_original_rule / {gene}_inactivated_original_rule keep the call of
the original rule (any CDS overlap, several mechanisms per status, no
chromosome X rule), computed by classify_tsg_original_rule.

Copy number at a variant: the ASCAT segment that contains the position.
Neighbouring ASCAT segments do not touch: each copy-number change point lies in
the stretch between two segments. A position there takes the state both
neighbours share (LOH between two LOH segments, also if their nMajor differs:
nMajor is then not resolved); if the states differ, or a neighbour is missing,
it is UNRESOLVED (never counted as LOH).

Coding bases between ASCAT segments (CDS extent; cds_extent, CdsExtent). Each
CDS base is counted as having a property (nMinor == 0; zero copies), not
having it, or unresolved: a base between two segments takes the value both
neighbours share, otherwise it is unresolved. For zero copies only
(RESOLVE_GAP_BASES_WITH_DELETION_SV), and only where a zero-copy segment
overlaps the CDS: bases between a zero-copy segment and a neighbour with copies
left are settled by a precise DELLY deletion that reaches the zero-copy
segment: inside the deletion = zero copies (if the neighbour has nMinor == 0,
i.e. the other allele is already absent), outside a deletion that ends between
the two segments = copies left. This refines the extent of a deletion ASCAT
shows; a deletion SV never creates a zero-copy call. Whole = every CDS base has the
property; a fraction threshold (CDS50) counts the bases shown to have it over
all CDS bases. {gene}_CN reports the counts (see the last paragraph).

Read counts and the retained allele. Tumour read counts come from the per-
tumour consensus variant tables (COHORTS[...]["vaf"], <sample>_VAF.vcf):
    PILEUP_RD_AD_TD                    TUMOR column, FORMAT RD:AD:TD (SNVs)
    MUTECT2_AS_SB_TABLE_NLOD_ESTIMATE  rows without pileup counts (indels) that
        carry the Mutect2 fields: alt = alt reads of AS_SB_TABLE (the normal is
        assumed to have none), tumour depth = AS_SB_TABLE total minus the
        normal depth, estimated as NLOD / log10(2). An estimate.
Variants with neither have no read counts. For each tumour the estimate is
compared with the pileup counts on the SNVs that have both
(<cohort>_read_count_estimate_validation.tsv); it is not rescaled.
Multiplicity = VAF * (purity * total_CN + normal_copies * (1 - purity)) / purity,
purity from the profile table (Purity), copy number at the variant.
{gene}_mutation_evidence holds, per qualifying mutation, position, locus copy
number and state, read counts, source, purity, multiplicity and a class
(classify_retained_allele): where one parental allele is left, is the variant
on every retained copy?

Confidence. {gene}_confidence = "<tier>:<reason>" for an inactivated call ("."
otherwise). It never changes the call.
    OBSERVED    zero copies (homozygous deletion; male X copy loss)
    CONFIRMED   the read counts place a mutation on every retained copy
                (..._ESTIMATED_COUNTS if only from the Mutect2 estimate)
    INFERRED    two events, the allele is not verified from reads: no read
                counts, estimate not confirming, low depth, reads do not
                discriminate, no purity, locus copy number unresolved, no
                mutation at a single-allele locus
                (RETAINED_ALLELE_NOT_EVALUABLE), SV (allele not evaluated from
                its read support), unphased germline combination
    UNCERTAIN   evidence against one inactivated allele set, or possibly one
                event: mutation not on every retained copy, subclonal mutation,
                LOH boundary at the SV breakpoint

Notes in {gene}_evidence (conflicts and audit; they do not change the call):
    MUTATION_OUTSIDE_LOH_SEGMENT      LOH (a copy is left) over part of the
                                      CDS; a qualifying mutation outside it
                                      and none inside it
    MUTATION_IN_ZERO_COPY_SEGMENT     a protein-altering mutation where ASCAT
                                      reports zero copies
    MUTATION_LOCUS_CN_UNRESOLVED      no copy-number state at a mutation
    HOMDEL_PARTIAL_NO_DELETION_SV     partial homozygous deletion, no DELLY
                                      deletion in the gene
    HOMDEL_EXTENT_UNRESOLVED          zero copies on part of the CDS; the rest
        lies between two ASCAT segments and no precise deletion settles it:
        whole or partial cannot be told. Counted with the partial deletions.
    STRICT_SV_WITH_WHOLE_GENE_HOMDEL  strict SV reported in a gene with no copy
    SV_LOH_BOUNDARY_AT_BREAKPOINT     every strict SV that pairs with the LOH
        has nMinor == 0 on one side of a breakend and not on the other (states
        LOH_BOUNDARY_WINDOW_BP either side), and that run of nMinor == 0
        reaches a CDS base of the gene: the loss over the gene and the SV may
        be one event. The call is kept and labelled UNCERTAIN. A change of
        state at a breakend whose loss does not reach the gene is not flagged.
Strict SV labels carry ;LOH_boundary_at_breakend=YES|NO|. ("." = no breakend
with an ASCAT segment on both sides), ;flank_CN= (nMajor,nMinor left>right of
each breakend; all changes of state, also those not flagged) and, for deletions,
;interval_in_CDS_span_min_total_CN= (lowest total copy number inside the
deleted part of the coding span). The DELLY read support of each SV is
reported in its label (support=GT,DV,RV,DR,RR); it is not used for the call or
for the confidence label.

Limitations: phase is not established for any composite call; purity and copy
number are the ASCAT estimates; read counts of indels are estimates and exist
only for indels called by Mutect2; the allele of a germline variant under LOH
(Germline + Loss) is not assessed from tumour reads.

Chromosome X (tumour suppressors)
---------------------------------
A gene is X-linked if its whole preferred-transcript CDS lies on chromosome X
outside the pseudoautosomal regions (GRCh38 PAR1 X:10,001-2,781,479, PAR2
X:155,701,383-156,030,895); a gene overlapping a PAR is handled as autosomal.
Sex is the sex recorded in the cohort profile table (Sex column: M/F), written
to the output as profile_sex. It is not inferred from the sequencing data.

Male patient (one constitutional X copy):
    - nMinor == 0 over the gene is the constitutional state, NOT acquired LOH.
      {gene}_CN reports ASCAT=X_MALE_SINGLE_COPY (total copy number < 1.5 over
      the CDS), ASCAT=X_MALE_COPY_GAIN (>= 1.5 somewhere over the CDS) or
      ASCAT=HOMDEL (zero copies: the single copy is lost; only when the
      zero-copy state is accepted, see below). LOH_ONLY is never
      reported. "+X_MALE_MINOR_NONZERO" is appended to the label if nMinor > 0
      on any segment over the CDS (unexpected for one X copy).
    - TSG_INACTIVATED = 1 for any one somatic event on the single copy:
          HEMIZYGOUS_X_COPY_LOSS          zero copies over the CDS; over part
                                          of it: counted, flagged
                                          X_MALE_COPY_LOSS_PARTIAL_CDS, and
                                          subject to the homozygous-deletion
                                          fraction of each loss definition
          HEMIZYGOUS_X_MUTATION           qualifying somatic TSG mutation that
                                          is not also a qualifying germline
                                          variant of the patient
          HEMIZYGOUS_X_CDS_DISRUPTING_SV  strict CDS-disrupting DELLY event
      These are single-copy (hemizygous) inactivations, not two-hit events;
      the autosomal mechanisms (LOSS_MUTATION, ...) are not used. The status
      names one primary mechanism (in the order above); zero copies over the
      whole CDS is a standalone call.
    - A germline PTV alone is reported (GERMLINE_ONLY) and does not inactivate.
    - Zero copies on the single X is one copy-number step with no allele
      information, so the ASCAT state alone is not taken as a deletion
      (review_x_male_zero_copy). {gene}_CN reports X_male_zero_copy=
          ACCEPTED_DELETION_SV            a DELLY deletion (PASS, recorded for
                                          the gene) overlaps a zero-copy coding
                                          base: called as above
          NOT_ACCEPTED_NO_DELETION_SV     no such deletion: not called
          NOT_ACCEPTED_CHROMOSOME_SCALE   zero copies over at least
                                          X_MALE_ZERO_COPY_CHROMOSOME_SCALE_FRACTION
                                          of chromosome X outside the PARs (a
                                          failed fit, not a deletion): not called
      Where the state is not accepted the gene is evaluated at the
      constitutional single copy (nMajor 1, nMinor 0) for every rule of this
      script, the ASCAT zero-copy bases are kept in
      X_male_ASCAT_zero_copy_CDS_bp, and the evidence carries
      X_MALE_ZERO_COPY_NOT_CALLED_NO_DELETION_SV or
      X_MALE_ZERO_COPY_NOT_CALLED_CHROMOSOME_SCALE. The tumour stays in the
      denominators. An accepted call carries X_MALE_COPY_LOSS_DELETION_SV_SUPPORT.
Female patient: the autosomal two-hit rules above apply unchanged.
Sex not recorded (blank Sex, or no profile row): the autosomal rules are
applied and the call is flagged; {gene}_data_complete is not changed.

Flags written to {gene}_evidence (they do not change the call):
    X_MALE_MULTICOPY_MULTIPLICITY_NOT_EVALUATED   male, inactivated by a
        mutation or SV, >= 1.5 X copies at the gene, and the read counts do
        not show whether every copy carries the alteration. With read counts:
        X_MALE_MULTICOPY_ALL_COPIES_MUTANT or
        X_MALE_MULTICOPY_WILDTYPE_COPIES_REMAIN
    X_MALE_COPY_NUMBER_NOT_EVALUABLE              male, inactivated by a
        mutation or SV, no ASCAT segment over the CDS
    X_MALE_GERMLINE_ON_SINGLE_COPY_NO_SOMATIC_EVENT
    X_MALE_MUTATION_SAME_AS_GERMLINE_NOT_COUNTED  male, every qualifying MAF
        mutation is also a qualifying germline variant of the patient
    X_FEMALE_SINGLE_HIT_ACTIVE_ALLELE_UNKNOWN     female, not inactivated, with
        a qualifying mutation or a strict SV (the events this script scores):
        X-inactivation status is unknown.
    X_MALE_MINOR_NONZERO_CHECK_SEX                male, nMinor > 0 over the
        gene (two different X alleles): recorded sex or ASCAT need checking
    X_SEX_NOT_RECORDED
For every X-linked tumour suppressor the call made by the autosomal rules alone
is kept in {gene}_status_autosomal_rule and {gene}_inactivated_autosomal_rule
(audit; the composite-call rules without the X rule).
Oncogenes: the amplification threshold (2 * ploidy + 1) assumes two germline
copies; it is not adapted to chromosome X. A warning is written if an oncogene
of the panel is X-linked (none is).

Ploidy and whole-genome doubling (WGD)
-------------------------------------
Ploidy is the Ploidy column of the cohort profile table. WGD is NOT read from
the profile table: it is computed here for every patient from that ploidy and
from the patient's ASCAT segments (function compute_wgd):
    pLOH = autosomal bases (chr1-22) in segments with nMinor = 0
           / autosomal bases covered by ASCAT segments
    WGD = 2  if ploidy > -2.5 * pLOH + 5      (tested first)
    WGD = 1  if ploidy > -1.5 * pLOH + 3
    WGD = 0  otherwise
WGD is "." when there are no ASCAT segments or they cover less than 90% of the
autosomes. The value is written to the WGD column and into the {gene}_CN text
(WGD=...); no driver call depends on it. A WGD column in the profile table, if
present, is only compared with the computed value in the log.

Inversions and deletions
------------------------
An inversion whose interval spans the preferred CDS is a strict
CDS_REORDERING_SV only if it does not enclose the entire coding span; an
inversion with both breakends outside the coding span (gene inverted intact)
is reported as the non-strict WHOLE_CDS_INVERSION_INTACT.
A deletion that encloses the entire coding span is a copy loss, already
captured by ASCAT (LOH / homozygous deletion); it is reported as the
non-strict WHOLE_CDS_DELETION.
Loss + CDS-disrupting SV requires the two hits to be independent: a strict
deletion (svtype DEL) pairs with LOH only if some preferred-CDS base OUTSIDE
the deleted interval has nMinor = 0 (otherwise the LOH may be the deletion
itself). Other strict SVs pair with any CDS LOH. Each strict TSG SV label
records this as ;pairs_with_LOH=YES or ;pairs_with_LOH=NO. An SV that pairs but
has the LOH starting or ending at its breakend is flagged (see "Composite
calls").

Dependencies
------------
    pandas
    pysam

Example environment:
    mamba create -n oscc_driver_status -c conda-forge -c bioconda \
        python=3.11 pandas pysam

Example run:
    python oscc_driver_status.py \
        --gtf /path/to/OSCC_project/germline_analysis/gencode.v36.annotation.gtf.gz \
        --hotspot-residue-tsv ./v2_multi_type_residue.txt \
        --hotspot-variant-tsv ./v2_multi_type_variant_file.txt \
        --sample-convert-tsv ./convert.txt

Optional exact-variant file (--known-variants-tsv)
--------------------------------------------------
Tab-separated columns:
    gene    effect    protein_change    chrom    pos    ref    alt

"effect" must be "activating" or "tsg_driver". Either protein_change or the
complete genomic key may be supplied. Examples:
    PIK3CA  activating  p.H1047R  3  179234297  A  G
    TP53    tsg_driver  p.R175H   17 7675088     C  T

Optional fusion-pair file (--known-fusions-tsv)
-----------------------------------------------
Tab-separated columns:
    gene1    gene2    strict    in_frame

Rows with strict=1 and in_frame=1 are reported as curated fusion-pair
rearrangement candidates. They do not activate an oncogene because a pair-only
list cannot prove that the specific DELLY event has the required orientation,
exon phase, reading frame, retained functional domain, and expression. Merge
transcript-aware event-level fusion calls separately.

Germline variants that otherwise pass PTV, LOFTEE, and genotype QC but lack a
gnomAD AF are excluded from strict two-hit calls and reported separately as
RARITY_UNKNOWN. Missing AF is treated as unknown, not as AF=0.

{gene}_CN reports, for the preferred-transcript CDS:
    minor_zero_CDS_fraction   fraction of the CDS bases inside ASCAT segments
                              with nMinor = 0 (bases between segments count as
                              not lost; kept for the original rule)
    minor_zero_CDS_bp         CDS bases with nMinor = 0: yes,no,unresolved
    homdel_CDS_bp             CDS bases at zero copies: yes,no,unresolved
    homdel_CDS_bp_set_by_deletion_SV   bases between segments settled by a
                              precise DELLY deletion (in either direction)
    homdel_CDS_intervals      CDS intervals with a zero-copy segment / all
    minor_zero_CDS_class, homdel_CDS_class   NONE / PARTIAL / WHOLE from the
                              base counts (WHOLE = yes for every CDS base)
LOH_ONLY in a non-inactivated status means nMinor = 0 over any CDS base.
The oncogene amplification rule (100% of the CDS in gained segments) still
counts bases between segments as not gained.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import logging
import math
import re
import sys
import warnings
from datetime import datetime
from collections import defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

import pandas as pd
import pysam


# =============================================================================
# PROJECT CONFIGURATION
# =============================================================================

BASE = Path(
    "/path/to/projects/"
    "OSCC_NIH_TCGA_Mutograph"
)

DRIVERS_FILE = BASE / "drivers.tsv"
DEFAULT_OUTPUT_DIR = BASE / "Figure2/driver_status"

COHORTS = {
    "TW": {
        "sample_list": BASE / "TW.txt",
        "ascat": BASE / "CN_signature/TW_OSCC/ASCAT_segments",
        "maf": BASE / "MAF/NIH",
        "delly": Path(
            "/path/to/projects/"
            "NIH_AHEAD/Final/Delly/bcf/OSCC"
        ),
        "germline_vcf": BASE / "germline_analysis/NIH_OSCC/vep_complete/NIH_OSCC_germline_genes.VEP.LOFTEE.vcf.gz",
        "profile": BASE / "Figure2/profile_TW_OSCC.txt",
        "vaf": BASE / "VAF/TW",
    },
    "TCGA": {
        "sample_list": BASE / "TCGA.txt",
        "ascat": BASE / "CN_signature/TCGA_OSCC/ASCAT_segments",
        "maf": BASE / "MAF/TCGA",
        "delly": Path(
            "/path/to/TCGA_cohort/Delly"
        ),
        "germline_vcf": BASE / "germline_analysis/TCGA_OSCC/vep_complete/TCGA_OSCC_germline_genes.VEP.LOFTEE.vcf.gz",
        "profile": BASE / "Figure2/profile_TCGA_OSCC.txt",
        "vaf": BASE / "VAF/TCGA",
    },
    "Mutograph": {
        "sample_list": BASE / "Mutograph.txt",
        "ascat": BASE / "CN_signature/Mutograph_OSCC/ASCAT_segments",
        "maf": BASE / "MAF/Mutograph",
        "delly": Path(
            "/path/to/projects/"
            "Mutograph/analysis/RESULTS/POST/Delly/bcf"
        ),
        "germline_vcf": BASE / "germline_analysis/Mutograph_OSCC/vep_complete/Mutograph_OSCC_germline_genes.VEP.LOFTEE.vcf.gz",
        "profile": BASE / "Figure2/profile_Mutograph_OSCC.txt",
        "vaf": BASE / "VAF/Mutographs",
    },
}

# Explicit DELLY filename exceptions. These samples are listed as *_A in the
# project sample list, but their DELLY files use a *_2 identifier.
DELLY_FILENAME_OVERRIDES: Dict[str, Dict[str, str]] = {
    "TW": {
        "HNC4041_A": "HNC4041_2.somatic.bcf",
        "HNC4046_A": "HNC4046_2.somatic.bcf",
    },
}

# OSCC-specific role assignment.
# All 31 drivers called by IntOGen in the WGS_OSCC cohort (drivers.tsv) are in
# the panel. Roles follow the IntOGen ROLE column (LoF -> TSG_GENES,
# Act -> ONCOGENE_GENES) except for manual assignments to TSG_GENES:
#   NSD1, HUWE1, MYH9   IntOGen "Act"; treated as tumour suppressors (high
#                       excess of truncating mutations, no 2D/3D clusters and,
#                       for HUWE1 and MYH9, no Cancer Hotspots residues)
#   NOTCH1, PTPRB       IntOGen "ambiguous"
# To change a role, move the gene to the other list.
TSG_GENES: List[str] = [
    "AJUBA", "CASP8", "CDKN2A", "ELAVL1", "EP300", "EPHA2",
    "FAT1", "FAT4", "FBXW7", "KMT2B", "KMT2C", "KMT2D",
    "NOTCH1", "NSD1", "PARD3", "PTPN14", "PTPRB", "RASA1", "TP53",
    "ANKRD11", "HUWE1", "MYH9", "TGFBR2", "USP9X",
]
# Preferred transcript differs from the IntOGen TRANSCRIPT column:
#   FAT4  IntOGen used ENST00000674496 (FAT4-204, 3,240 aa, non-canonical);
#         MAFs are annotated on the MANE Select transcript
#         ENST00000394329 = NM_001291303.3 (4,983 aa)
PREFERRED_TRANSCRIPT_OVERRIDE = {"FAT4": "ENST00000394329"}
# Names the MAFs use for that transcript; gencode v36 has no CCDS tag for it.
PREFERRED_TRANSCRIPT_ALIASES = {"FAT4": {"NM_001291303", "CCDS93620"}}
ONCOGENE_GENES: List[str] = ["HRAS", "MAPK1", "NFE2L2", "PIK3CA", "RAC1"]
HLA_GENES: List[str] = ["HLA-A", "HLA-B"]
PANEL_GENES: List[str] = TSG_GENES + ONCOGENE_GENES + HLA_GENES

# Strictness settings.
# ASCAT nMajor/nMinor are integer allele counts in the supplied files. Keep the
# strict biallelic definition effectively exact; do not treat a subclonal 0.2
# copy estimate as complete allele loss.
CN_ZERO_TOLERANCE = 1e-6
GERMLINE_MAX_AF = 0.005
GERMLINE_MIN_GQ = 20
GERMLINE_MIN_DP = 10
GERMLINE_MIN_HET_AB = 0.25
GERMLINE_MAX_HET_AB = 0.75
REQUIRE_PRECISE_SV_FOR_STRICT = True
REQUIRE_LOFTEE_HC_IF_PRESENT = True
REPORT_MISSING_GNOMAD_AF_AS_RARITY_UNKNOWN = True
ALLOW_UNPHASED_SOMATIC_MUTATION_MUTATION_AS_STRICT = False

# Whole-genome doubling (see "Ploidy and whole-genome doubling" in the header):
# computed from the profile ploidy and the ASCAT segments, never read from the
# profile table.
WGD_AUTOSOMES: Tuple[str, ...] = tuple(str(number) for number in range(1, 23))
WGD_AUTOSOMAL_REFERENCE_BP = 2_875_001_522
WGD_MINIMUM_AUTOSOMAL_COVERAGE = 0.90

# Chromosome X (see "Chromosome X" in the header). GRCh38 pseudoautosomal
# regions, 1-based inclusive.
X_PAR_GRCH38: List[Tuple[int, int]] = [(10_001, 2_781_479), (155_701_383, 156_030_895)]
# Total copy number at or above which a male tumour carries more than the one
# constitutional X copy (same cut-off as DELETION_LOH / COPY_NEUTRAL_LOH).
X_MALE_GAIN_MIN_TOTAL_CN = 1.5
# Zero copies on the single X of a male patient: the call needs a DELLY
# deletion over a zero-copy coding base; zero copies over this fraction or
# more of chromosome X outside the PARs is a failed fit, not a deletion.
X_MALE_ZERO_COPY_REQUIRES_DELETION_SV = True
X_MALE_ZERO_COPY_CHROMOSOME_SCALE_FRACTION = 0.5
X_MALE_ZERO_COPY_NOTES = {
    "ACCEPTED_DELETION_SV": "X_MALE_COPY_LOSS_DELETION_SV_SUPPORT",
    "NOT_ACCEPTED_NO_DELETION_SV": "X_MALE_ZERO_COPY_NOT_CALLED_NO_DELETION_SV",
    "NOT_ACCEPTED_CHROMOSOME_SCALE": "X_MALE_ZERO_COPY_NOT_CALLED_CHROMOSOME_SCALE",
}
# Two-hit mechanisms and phase notes of the autosomal rules; replaced for an
# X-linked gene in a male patient.
AUTOSOMAL_TSG_MECHANISMS = {
    "HOMDEL_WHOLE_CDS", "HOMDEL_PARTIAL_CDS",
    "LOSS_LOSS", "LOSS_MUTATION", "LOSS_CDS_DISRUPTING_SV",
    "GERMLINE_SOMATIC_MUTATION", "GERMLINE_LOSS", "GERMLINE_CDS_DISRUPTING_SV",
    "SOMATIC_MUTATION_MUTATION",
}
# Notes of the autosomal rules that have no meaning on a single copy.
AUTOSOMAL_TWO_HIT_PHASE_NOTES = {
    "POSSIBLE_SOMATIC_MUTATION_MUTATION_UNPHASED",
    "MUTATION_OUTSIDE_LOH_SEGMENT",
    "SV_LOH_BOUNDARY_AT_BREAKPOINT",
}

# Composite calls (see "Composite calls" in the header).
# Order of precedence: the first mechanism that holds is the primary mechanism
# written to {gene}_status; all mechanisms that hold stay in {gene}_evidence.
TSG_MECHANISM_PRECEDENCE: List[str] = [
    "HOMDEL_WHOLE_CDS",
    "HOMDEL_PARTIAL_CDS",
    "LOSS_MUTATION",
    "LOSS_CDS_DISRUPTING_SV",
    "GERMLINE_SOMATIC_MUTATION",
    "GERMLINE_LOSS",
    "GERMLINE_CDS_DISRUPTING_SV",
    "SOMATIC_MUTATION_MUTATION",
]
# A copy-number state is compared this far on either side of an SV breakend to
# decide whether the LOH starts or ends at the breakend.
LOH_BOUNDARY_WINDOW_BP = 20_000
# Coding bases between a zero-copy ASCAT segment and a neighbour with copies
# left: use a precise DELLY deletion that reaches the zero-copy segment to
# decide which of them are deleted (False: they stay unresolved). Applied only
# where a zero-copy segment overlaps the CDS (extent of a deletion ASCAT shows).
RESOLVE_GAP_BASES_WITH_DELETION_SV = True
# Retained-mutant-allele evidence from read counts.
RETAINED_ALLELE_ALPHA = 0.05        # one-sided binomial test
RETAINED_ALLELE_MIN_DEPTH = 10      # tumour reads at the variant
# Largest expected allele fraction used in the test: a recorded purity of 1.0
# would otherwise require every read to carry the variant.
RETAINED_ALLELE_MAX_EXPECTED_VAF = 0.95
READ_SOURCE_PILEUP = "PILEUP_RD_AD_TD"
READ_SOURCE_MUTECT2 = "MUTECT2_AS_SB_TABLE_NLOD_ESTIMATE"

# Gene-specific protein ranges in which a missense/in-frame mutation on the
# preferred transcript qualifies as a TSG driver mutation, in addition to the
# curated and IntOGen 2D/3D cluster routes. TP53 100-288 is the DNA-binding
# domain (Pfam PF00870), the smregions-enriched domain in drivers.tsv.
# Residue numbering is taken on the preferred transcript (first residue of the
# protein change, as for the 3D-cluster rule).
TSG_DOMAIN_MISSENSE_RANGES: Dict[str, Tuple[int, int]] = {
    "TP53": (100, 288),
}

TSG_PTV_MAF_CLASSES = {
    "NONSENSE_MUTATION",
    "FRAME_SHIFT_DEL",
    "FRAME_SHIFT_INS",
}
TSG_SPLICE_MAF_CLASSES = {"SPLICE_SITE"}
MISSENSE_CLASSES = {"MISSENSE_MUTATION"}
INFRAME_CLASSES = {"IN_FRAME_DEL", "IN_FRAME_INS"}

# Protein-altering consequences on the preferred transcript (additive
# {gene}_protein_altering output). Highest-priority consequence first.
PROTEIN_ALTERING_PRIORITY = [
    "stop_gained",
    "frameshift_variant",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "start_lost",
    "stop_lost",
    "inframe_deletion",
    "inframe_insertion",
    "protein_altering_variant",
    "missense_variant",
]
PROTEIN_ALTERING_CATEGORY = {
    "stop_gained": "TRUNCATING",
    "frameshift_variant": "TRUNCATING",
    "splice_acceptor_variant": "TRUNCATING",
    "splice_donor_variant": "TRUNCATING",
    "start_lost": "TRUNCATING",
    "stop_lost": "INFRAME",
    "inframe_deletion": "INFRAME",
    "inframe_insertion": "INFRAME",
    "protein_altering_variant": "INFRAME",
    "missense_variant": "MISSENSE",
}
NON_SILENT_CODING_MAF_CLASSES = {
    "MISSENSE_MUTATION",
    "NONSENSE_MUTATION",
    "FRAME_SHIFT_DEL",
    "FRAME_SHIFT_INS",
    "IN_FRAME_DEL",
    "IN_FRAME_INS",
    "SPLICE_SITE",
    "NONSTOP_MUTATION",
    "TRANSLATION_START_SITE",
}

GERMLINE_PTV_CONSEQUENCES = {
    "stop_gained",
    "frameshift_variant",
    "splice_acceptor_variant",
    "splice_donor_variant",
}


# =============================================================================
# DATA CLASSES
# =============================================================================

@dataclass(frozen=True)
class Interval:
    chrom: str
    start: int  # 1-based inclusive
    end: int    # 1-based inclusive

    def contains(self, pos: int) -> bool:
        return self.start <= pos <= self.end

    def overlap_bp(self, other_start: int, other_end: int) -> int:
        return max(0, min(self.end, other_end) - max(self.start, other_start) + 1)


@dataclass
class GeneModel:
    gene: str
    transcript: Optional[str]
    chrom: str
    cds: List[Interval]
    exons: List[Interval]
    span: Interval
    strand: str
    cds_phase: Dict[Tuple[str, int, int], int]
    resolved: bool
    status: str
    # Equivalent coding annotation identifiers discovered on the exact
    # preferred-transcript GTF records (CCDS aliases).
    annotation_transcripts: Set[str] = field(default_factory=set)

    def cds_text(self) -> str:
        if not self.cds:
            return "."
        return ",".join(f"{x.chrom}:{x.start}-{x.end}" for x in self.cds)

    def exons_text(self) -> str:
        if not self.exons:
            return "."
        return ",".join(f"{x.chrom}:{x.start}-{x.end}" for x in self.exons)


@dataclass
class DriverInfo:
    gene: str
    transcript: Optional[str]
    role: str
    clusters_2d: List[Tuple[int, int]] = field(default_factory=list)
    clusters_3d: Set[int] = field(default_factory=set)


@dataclass
class ReadCounts:
    """Tumour reads at a variant. alt/depth are counts from the pileup, or an
    estimate (not integers) from the Mutect2 summary fields; see source."""
    alt: float
    depth: float
    source: str


@dataclass
class LocusEvidence:
    """Copy number and read evidence at one variant (header: "Composite calls")."""
    key: str                      # chrom:pos:ref>alt, as in the hit label
    major: Optional[float]
    minor: Optional[float]
    state: str                    # LOH / NO_LOH / ZERO_COPY / UNRESOLVED / X_MALE_SINGLE_ALLELE
    reads: Optional[ReadCounts] = None
    purity: Optional[float] = None
    multiplicity: Optional[float] = None
    retained: str = "NOT_EVALUATED"

    def label(self) -> str:
        def number(value: Optional[float], fmt: str) -> str:
            return "." if value is None else format(value, fmt)
        # "2,0"; "." for a number that is not resolved (".,0": between two LOH
        # segments with different nMajor); "." alone if neither is.
        cn = (
            "."
            if self.major is None and self.minor is None
            else f"{number(self.major, '.3g')},{number(self.minor, '.3g')}"
        )
        pieces = [self.key, f"locus_CN={cn}", f"locus_state={self.state}"]
        if self.reads is None:
            pieces += ["t_alt=.", "t_depth=.", "VAF=.", "read_source=."]
        else:
            vaf = self.reads.alt / self.reads.depth if self.reads.depth > 0 else None
            pieces += [
                f"t_alt={self.reads.alt:.6g}",
                f"t_depth={self.reads.depth:.6g}",
                f"VAF={number(vaf, '.4f')}",
                f"read_source={self.reads.source}",
            ]
        pieces += [
            f"purity={number(self.purity, '.4g')}",
            f"multiplicity={number(self.multiplicity, '.3f')}",
            f"retained={self.retained}",
        ]
        return ";".join(pieces)


@dataclass
class MutationHit:
    gene: str
    chrom: str
    pos: int
    ref: str
    alt: str
    classification: str
    protein: str
    kind: str
    detail: str
    transcript: str = ""
    # Set by annotate_locus_evidence (process_cohort); not part of label().
    evidence: Optional[LocusEvidence] = None

    def label(self) -> str:
        protein = self.protein if self.protein else "."
        transcript = self.transcript if self.transcript else "."
        return (
            f"{self.kind}:{self.classification}:{protein}:tx={transcript}"
            f"@{self.chrom}:{self.pos}:{self.ref}>{self.alt};source={self.detail}"
        )

    def evidence_label(self) -> str:
        if self.evidence is None:
            return f"{self.chrom}:{self.pos}:{self.ref}>{self.alt};NOT_ANNOTATED"
        return self.evidence.label()


@dataclass
class GermlineHit:
    gene: str
    chrom: str
    pos: int
    ref: str
    alt: str
    consequence: str
    protein: str
    af: Optional[float]
    gq: Optional[float]
    dp: Optional[int]
    ab: Optional[float]
    loftee: str = ""
    rarity_status: str = "STRICT_RARE"
    # Set by annotate_locus_evidence (process_cohort); not part of label().
    evidence: Optional[LocusEvidence] = None

    def evidence_label(self) -> str:
        if self.evidence is None:
            return f"{self.chrom}:{self.pos}:{self.ref}>{self.alt};NOT_ANNOTATED"
        return self.evidence.label()

    def label(self) -> str:
        af_text = "." if self.af is None else f"{self.af:.6g}"
        protein = self.protein if self.protein else "."
        return (
            f"PTV:{self.consequence}:{protein}@{self.chrom}:{self.pos}:{self.ref}>{self.alt}"
            f";AF={af_text};RARITY={self.rarity_status}"
            f";GQ={self.gq if self.gq is not None else '.'}"
            f";DP={self.dp if self.dp is not None else '.'}"
            f";AB={self.ab if self.ab is not None else '.'}"
            f";LoF={self.loftee if self.loftee else '.'}"
        )


@dataclass
class Segment:
    chrom: str
    start: int
    end: int
    major: float
    minor: float

    @property
    def total(self) -> float:
        return self.major + self.minor


@dataclass
class SVHit:
    gene: str
    chrom: str
    pos: int
    chrom2: str
    pos2: int
    svtype: str
    precise: bool
    strict: bool
    partner: str = ""
    kind: str = "CDS_DISRUPTING_SV"
    tumor_sample: str = ""
    tumor_support: str = ""
    ct: str = ""
    orientation: str = "UNRESOLVED"
    frame: str = "UNRESOLVED"
    consequence: str = ""
    # Set by classify_tsg for strict TSG SVs: may this SV pair with LOH as an
    # independent second hit? None = not applicable (label unchanged).
    pairs_with_loh: Optional[bool] = None
    # Set by classify_tsg for strict TSG SVs (audit; header: "Composite calls").
    # loh_boundary: does the LOH state change at a breakend? None = not
    # evaluable. flank_cn: nMajor,nMinor left>right of each breakend.
    # interval_min_total_cn: lowest total copy number inside the part of a
    # deletion that lies in the coding span.
    loh_boundary: Optional[bool] = None
    flank_cn: str = ""
    interval_min_total_cn: Optional[float] = None

    def label(self) -> str:
        precision = "PRECISE" if self.precise else "IMPRECISE"
        partner = f";partner={self.partner}" if self.partner else ""
        sample = f";tumor={self.tumor_sample}" if self.tumor_sample else ""
        support = f";support={self.tumor_support}" if self.tumor_support else ""
        ct = f";CT={self.ct}" if self.ct else ";CT=."
        consequence = f";consequence={self.consequence}" if self.consequence else ""
        return (
            f"{self.kind}:{self.svtype}:{self.chrom}:{self.pos}"
            f"->{self.chrom2}:{self.pos2};{precision}{partner}{ct}"
            f";orientation={self.orientation};frame={self.frame}"
            f"{consequence}{sample}{support}"
            + (
                ""
                if self.pairs_with_loh is None
                else f";pairs_with_LOH={'YES' if self.pairs_with_loh else 'NO'}"
            )
            + (
                ""
                if self.pairs_with_loh is None
                else ";LOH_boundary_at_breakend="
                + ("." if self.loh_boundary is None else "YES" if self.loh_boundary else "NO")
            )
            + (f";flank_CN={self.flank_cn}" if self.flank_cn else "")
            + (
                ""
                if self.interval_min_total_cn is None
                else f";interval_in_CDS_span_min_total_CN={self.interval_min_total_cn:.3g}"
            )
        )


@dataclass(frozen=True)
class SampleCNContext:
    ploidy: float
    wgd: str
    # Sex recorded in the profile table: "Male", "Female" or "Unknown".
    sex: str = "Unknown"
    # Tumour purity recorded in the profile table, as a fraction (None = not
    # recorded). Used only for the retained-mutant-allele evidence.
    purity: Optional[float] = None


@dataclass
class HotspotData:
    exact_substitutions: Set[Tuple[str, str, int, str]] = field(default_factory=set)
    hotspot_residues: Set[Tuple[str, str, int]] = field(default_factory=set)
    inframe_indel_residues: Set[Tuple[str, int]] = field(default_factory=set)
    transcripts: Dict[str, Set[str]] = field(default_factory=lambda: defaultdict(set))
    residue_path: str = ""
    variant_path: str = ""


# =============================================================================
# GENERAL UTILITIES
# =============================================================================

LOGGER = logging.getLogger("oscc_driver_status")
_WARNING_RECORDS: List[Dict[str, str]] = []
_RUN_LOG_PATH: Optional[Path] = None
_WARNING_TSV_PATH: Optional[Path] = None


class _WarningCollector(logging.Handler):
    """Collect every WARNING/ERROR record for a structured warning TSV."""

    def emit(self, record: logging.LogRecord) -> None:
        if record.levelno < logging.WARNING:
            return
        _WARNING_RECORDS.append(
            {
                "timestamp": datetime.fromtimestamp(record.created).astimezone().isoformat(timespec="seconds"),
                "level": record.levelname,
                "logger": record.name,
                "message": record.getMessage(),
            }
        )


def setup_logging(output_dir: Path, cohort_label: str) -> Tuple[Path, Path]:
    """Write a full run log and a warning-only TSV under output_dir/logs."""
    global _RUN_LOG_PATH, _WARNING_TSV_PATH
    log_dir = output_dir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    run_stamp = datetime.now().astimezone().strftime("%Y%m%d_%H%M%S_%z")
    safe_label = re.sub(r"[^A-Za-z0-9_.-]+", "_", cohort_label)
    _RUN_LOG_PATH = log_dir / f"oscc_driver_status_{safe_label}_{run_stamp}.log"
    _WARNING_TSV_PATH = log_dir / f"oscc_driver_status_{safe_label}_{run_stamp}.warnings.tsv"

    root = logging.getLogger()
    root.handlers.clear()
    root.setLevel(logging.INFO)

    formatter = logging.Formatter(
        fmt="%(asctime)s | %(levelname)s | %(name)s | %(message)s",
        datefmt="%Y-%m-%dT%H:%M:%S%z",
    )
    file_handler = logging.FileHandler(_RUN_LOG_PATH, mode="w", encoding="utf-8")
    file_handler.setLevel(logging.INFO)
    file_handler.setFormatter(formatter)
    console_handler = logging.StreamHandler(sys.stderr)
    console_handler.setLevel(logging.INFO)
    console_handler.setFormatter(formatter)
    collector = _WarningCollector()
    collector.setLevel(logging.WARNING)

    root.addHandler(file_handler)
    root.addHandler(console_handler)
    root.addHandler(collector)
    logging.captureWarnings(True)
    warnings.simplefilter("default")

    # Keep third-party debug chatter out while preserving their warnings.
    logging.getLogger("pysam").setLevel(logging.WARNING)
    logging.getLogger("pandas").setLevel(logging.WARNING)
    LOGGER.info("Full run log: %s", _RUN_LOG_PATH)
    LOGGER.info("Warning summary: %s", _WARNING_TSV_PATH)
    return _RUN_LOG_PATH, _WARNING_TSV_PATH


def write_warning_tsv() -> Optional[Path]:
    if _WARNING_TSV_PATH is None:
        return None
    fieldnames = ["timestamp", "level", "logger", "message"]
    with _WARNING_TSV_PATH.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(_WARNING_RECORDS)
    return _WARNING_TSV_PATH


def warn(message: str) -> None:
    LOGGER.warning(message)


def info(message: str) -> None:
    LOGGER.info(message)


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open("rt")


def strip_version(identifier: object) -> str:
    text = "" if identifier is None else str(identifier).strip()
    return text.split(".", 1)[0]


def norm_chrom(value: object) -> str:
    text = str(value).strip()
    if text.lower().startswith("chr"):
        text = text[3:]
    text = text.upper()
    if text == "M":
        text = "MT"
    return text


def normalized_token(value: object) -> str:
    return re.sub(r"[^A-Z0-9]", "", str(value).upper())


_FILE_SUFFIXES = (
    ".gz", ".bgz", ".bcf", ".vcf", ".maf", ".txt", ".tsv", ".csv",
    ".segments", ".segment", ".seg", ".somatic",
)


def sample_name_core(value: object) -> str:
    """Return a filename/header/sample identifier without common file suffixes."""
    text = Path(str(value).strip()).name.upper()
    changed = True
    while changed:
        changed = False
        for suffix in _FILE_SUFFIXES:
            if text.lower().endswith(suffix):
                text = text[: -len(suffix)]
                changed = True
                break
    return text.rstrip("._-")


def sample_role(value: object) -> Optional[str]:
    core = sample_name_core(value)
    if re.search(r"(?:^|[-_.])TUMOU?R$", core, flags=re.I):
        return "tumor"
    if re.search(r"(?:^|[-_.])NORMAL$", core, flags=re.I):
        return "normal"
    return None


def sample_aliases(sample: str) -> Set[str]:
    core = sample_name_core(sample)
    aliases = {core, normalized_token(core)}

    # Add an alias with a terminal tumour/normal label removed. This makes
    # PD52651_A, PD52651_A_tumor and PD52651_A.somatic.bcf comparable.
    no_role = re.sub(r"(?:[-_.](?:TUMOU?R|NORMAL))$", "", core, flags=re.I)
    aliases.update({no_role, normalized_token(no_role)})

    # TCGA files frequently differ in whether they use a participant or aliquot
    # barcode. Keep the participant-level alias, but do not silently choose
    # between multiple aliquots when there is a tie.
    tcga_match = re.match(r"^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})", core)
    if tcga_match:
        patient = tcga_match.group(1)
        aliases.update({patient, normalized_token(patient)})
    return {alias for alias in aliases if alias}


def match_name(
    query: str,
    candidates: Sequence[str],
    *,
    prefer_role: Optional[str] = None,
    allow_ambiguous: bool = False,
) -> Optional[str]:
    """Match a project sample ID to a filename/header/sample name.

    Exact aliases are strongly preferred. For a multi-sample DELLY BCF,
    ``prefer_role='tumor'`` prevents selection of a matched-normal column.
    For the joint germline VCF, ``prefer_role='normal'`` is preferred.
    """
    query_core = sample_name_core(query)
    query_aliases = sample_aliases(query)
    scored: List[Tuple[int, int, str]] = []
    for candidate in dict.fromkeys(candidates):
        candidate_core = sample_name_core(candidate)
        candidate_aliases = sample_aliases(candidate)
        score = 0
        if candidate_core == query_core:
            score = 300
        elif normalized_token(candidate_core) == normalized_token(query_core):
            score = 290
        elif (
            re.match(
                rf"^{re.escape(query_core)}(?:[-_.]|$)",
                candidate_core,
                flags=re.I,
            )
            or re.match(
                rf"^{re.escape(candidate_core)}(?:[-_.]|$)",
                query_core,
                flags=re.I,
            )
        ):
            # Boundary-aware prefix matching handles short converted IDs such
            # as NCI_7 -> NCI_7_A_tumor. Requiring a delimiter boundary avoids
            # incorrectly matching NCI_7 to NCI_70.
            score = 270
        elif query_aliases & candidate_aliases:
            score = 250
        else:
            for qa in query_aliases:
                for ca in candidate_aliases:
                    if len(qa) >= 6 and len(ca) >= 6 and (ca.startswith(qa) or qa.startswith(ca)):
                        score = max(score, 100)
                    elif len(qa) >= 8 and len(ca) >= 8 and (qa in ca or ca in qa):
                        score = max(score, 50)
        if not score:
            continue
        role = sample_role(candidate)
        if prefer_role is not None:
            if role == prefer_role:
                score += 30
            elif role is not None and role != prefer_role:
                score -= 30
        length_difference = abs(len(candidate_core) - len(query_core))
        scored.append((score, -length_difference, candidate))

    if not scored:
        return None
    scored.sort(reverse=True)
    best = scored[0]
    tied = [item for item in scored if item[:2] == best[:2]]
    if len(tied) > 1:
        message = f"Ambiguous sample/name match for {query}: {[x[2] for x in tied]}"
        if not allow_ambiguous:
            warn(message + "; treating as unmatched")
            return None
        warn(message + f"; using {best[2]}")
    return best[2]


def read_sample_list(path: Path) -> List[str]:
    samples: List[str] = []
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = re.split(r"\s+", line)
            first = fields[0].strip().replace("\r", "")
            if first.lower() in {"sample", "sample_id", "sampleid", "patient", "patient_id"}:
                continue
            samples.append(first)
    if not samples:
        raise ValueError(f"No samples found in {path}")
    return samples


def load_sample_conversion(path: Optional[Path]) -> Dict[str, str]:
    """Load a two-column patient-to-sample name conversion table.

    Expected columns are ``patient`` and ``sample``. For example:
        HNC3888    NCI_22

    The returned dictionary is keyed by the project/patient identifier and maps
    to the alternate identifier used in DELLY headers. Keys are matched
    case-insensitively through ``sample_name_core``.
    """
    if path is None:
        return {}
    if not path.is_file():
        raise FileNotFoundError(f"Sample conversion table not found: {path}")

    df = read_table_auto(path)
    patient_col = find_column(
        df,
        ["patient", "patient_id", "project_sample", "hnc_sample"],
    )
    sample_col = find_column(
        df,
        ["sample", "sample_id", "converted_sample", "nci_sample"],
    )

    result: Dict[str, str] = {}
    reverse_seen: Dict[str, str] = {}

    for _, row in df.iterrows():
        patient = str(row[patient_col]).strip()
        alternate = str(row[sample_col]).strip()
        if patient.lower() in {"", ".", "nan", "none"}:
            continue
        if alternate.lower() in {"", ".", "nan", "none"}:
            continue

        patient_key = sample_name_core(patient)
        alternate_core = sample_name_core(alternate)

        if patient_key in result and result[patient_key] != alternate_core:
            raise ValueError(
                f"Conflicting sample conversion for {patient}: "
                f"{result[patient_key]} versus {alternate_core}"
            )
        if alternate_core in reverse_seen and reverse_seen[alternate_core] != patient_key:
            raise ValueError(
                f"Alternate sample ID {alternate_core} maps to multiple patients: "
                f"{reverse_seen[alternate_core]} and {patient_key}"
            )

        result[patient_key] = alternate_core
        reverse_seen[alternate_core] = patient_key

    if not result:
        raise ValueError(f"No sample mappings were loaded from {path}")

    info(f"Loaded {len(result)} patient-to-sample conversions from {path}")
    return result


def find_column(df: pd.DataFrame, aliases: Sequence[str], required: bool = True) -> Optional[str]:
    normalized = {re.sub(r"[^a-z0-9]", "", str(col).lower()): col for col in df.columns}
    for alias in aliases:
        key = re.sub(r"[^a-z0-9]", "", alias.lower())
        if key in normalized:
            return normalized[key]
    if required:
        raise KeyError(f"Could not find any of columns {aliases}; observed: {list(df.columns)}")
    return None


def parse_float(value: object) -> Optional[float]:
    if value is None:
        return None
    text = str(value).strip()
    if text in {"", ".", "NA", "NaN", "nan", "None"}:
        return None
    try:
        result = float(text)
        if math.isnan(result):
            return None
        return result
    except (TypeError, ValueError):
        return None


def parse_int(value: object) -> Optional[int]:
    number = parse_float(value)
    return None if number is None else int(round(number))


def merge_intervals(intervals: Iterable[Interval]) -> List[Interval]:
    intervals = sorted(intervals, key=lambda x: (x.chrom, x.start, x.end))
    merged: List[Interval] = []
    for interval in intervals:
        if not merged or merged[-1].chrom != interval.chrom or interval.start > merged[-1].end + 1:
            merged.append(interval)
        else:
            previous = merged[-1]
            merged[-1] = Interval(previous.chrom, previous.start, max(previous.end, interval.end))
    return merged


# =============================================================================
# INTOGEN AND GTF
# =============================================================================

def read_table_auto(path: Path) -> pd.DataFrame:
    try:
        return pd.read_csv(path, sep="\t", dtype=str, comment="#", low_memory=False)
    except Exception:
        return pd.read_csv(path, sep=None, engine="python", dtype=str, comment="#")


def parse_2d_clusters(value: object) -> List[Tuple[int, int]]:
    if value is None or str(value).strip() in {"", ".", "nan", "None"}:
        return []
    return [(int(a), int(b)) for a, b in re.findall(r"(\d+)\s*:\s*(\d+)", str(value))]


def parse_3d_clusters(value: object, gene: str) -> Set[int]:
    if value is None:
        return set()
    text = str(value).strip()
    if text in {"", ".", "nan", "None"}:
        return set()
    if re.search(r"\d(?:\.\d+)?[eE][+-]?\d+", text):
        warn(f"Ignoring scientific-notation/corrupted 3D_CLUSTERS for {gene}: {text}")
        return set()
    residues = {int(token) for token in re.findall(r"\d+", text)}
    return {residue for residue in residues if 1 <= residue <= 10000}


def load_driver_info(path: Path) -> Dict[str, DriverInfo]:
    df = read_table_auto(path)
    symbol_col = find_column(df, ["SYMBOL", "gene", "Hugo_Symbol"])
    transcript_col = find_column(df, ["TRANSCRIPT", "transcript_id"], required=False)
    role_col = find_column(df, ["ROLE"], required=False)
    cluster2_col = find_column(df, ["2D_CLUSTERS"], required=False)
    cluster3_col = find_column(df, ["3D_CLUSTERS"], required=False)

    result: Dict[str, DriverInfo] = {}
    for _, row in df.iterrows():
        gene = str(row[symbol_col]).strip().upper()
        if gene not in PANEL_GENES:
            continue
        if gene in TSG_GENES:
            role = "TSG"
        elif gene in ONCOGENE_GENES:
            role = "ONCOGENE"
        else:
            role = "HLA_SPECIAL"
        transcript = PREFERRED_TRANSCRIPT_OVERRIDE.get(gene) or (strip_version(row[transcript_col]) if transcript_col else None)
        result[gene] = DriverInfo(
            gene=gene,
            transcript=transcript or None,
            role=role,
            clusters_2d=parse_2d_clusters(row[cluster2_col]) if cluster2_col else [],
            clusters_3d=parse_3d_clusters(row[cluster3_col], gene) if cluster3_col else set(),
        )

    missing = [gene for gene in PANEL_GENES if gene not in result]
    if missing:
        raise ValueError(f"Expected genes missing from {path}: {missing}")
    return result


def parse_gtf_attributes(text: str) -> Dict[str, str]:
    attributes: Dict[str, str] = {}
    for match in re.finditer(r'(\S+)\s+"([^"]*)"', text):
        attributes[match.group(1)] = match.group(2)
    return attributes


def load_gene_models(
    gtf_path: Path,
    drivers: Mapping[str, DriverInfo],
) -> Tuple[Dict[str, GeneModel], "GeneSpanIndex"]:
    """Load strict preferred-transcript CDS models plus full gene spans.

    Strict exon-based calls use only CDS intervals belonging to the exact
    transcript listed in drivers.tsv (version suffix ignored). No union-of-all-
    transcripts or all-exon fallback is used for strict calls. If that preferred
    transcript cannot be resolved, the model is retained with cds=[] and
    resolved=False; the full gene span remains available only for non-strict QC
    and candidate rearrangement annotation.
    """
    preferred_cds: Dict[str, List[Interval]] = defaultdict(list)
    preferred_exons: Dict[str, List[Interval]] = defaultdict(list)
    preferred_cds_phase: Dict[str, Dict[Tuple[str, int, int], int]] = defaultdict(dict)
    preferred_strand: Dict[str, str] = {}
    preferred_annotation_transcripts: Dict[str, Set[str]] = defaultdict(set)
    all_cds: Dict[str, List[Interval]] = defaultdict(list)
    all_exons: Dict[str, List[Interval]] = defaultdict(list)
    gene_spans: Dict[str, Interval] = {}
    gene_strands: Dict[str, str] = {}
    all_gene_exons: Dict[str, List[Interval]] = defaultdict(list)

    with open_text(gtf_path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            chrom, _, feature, start, end, _, strand, phase, attrs_text = fields
            attrs = parse_gtf_attributes(attrs_text)
            gene = attrs.get("gene_name") or attrs.get("gene_id")
            if not gene:
                continue
            gene = gene.upper()
            chrom_n = norm_chrom(chrom)
            start_i, end_i = int(start), int(end)

            if feature == "gene":
                gene_spans[gene] = Interval(chrom_n, start_i, end_i)
                gene_strands[gene] = strand

            # Exon membership and strand are retained for every GTF gene so a
            # DELLY partner outside the driver panel can still be classified as
            # exonic/intronic and evaluated for CT orientation. These models do
            # not participate in strict panel CN or mutation calls.
            if feature == "exon":
                all_gene_exons[gene].append(Interval(chrom_n, start_i, end_i))
                gene_strands.setdefault(gene, strand)

            if gene not in PANEL_GENES or feature not in {"CDS", "exon"}:
                continue

            interval = Interval(chrom_n, start_i, end_i)
            if feature == "CDS":
                all_cds[gene].append(interval)
                observed_tx = strip_version(attrs.get("transcript_id", ""))
                preferred_tx = strip_version(drivers[gene].transcript)
                if preferred_tx and observed_tx == preferred_tx:
                    preferred_cds[gene].append(interval)
                    preferred_strand[gene] = strand
                    ccds_id = strip_version(attrs.get("ccdsid", ""))
                    if ccds_id:
                        preferred_annotation_transcripts[gene].add(ccds_id)
                    preferred_cds_phase[gene][(chrom_n, start_i, end_i)] = (
                        int(phase) if phase in {"0", "1", "2"} else 0
                    )
            else:
                all_exons[gene].append(interval)
                observed_tx = strip_version(attrs.get("transcript_id", ""))
                preferred_tx = strip_version(drivers[gene].transcript)
                if preferred_tx and observed_tx == preferred_tx:
                    preferred_exons[gene].append(interval)
                    preferred_strand[gene] = strand

    models: Dict[str, GeneModel] = {}
    for gene in PANEL_GENES:
        preferred_tx = strip_version(drivers[gene].transcript) or None
        strict_cds = merge_intervals(preferred_cds.get(gene, []))
        strict_exons = merge_intervals(preferred_exons.get(gene, []))

        if strict_cds:
            chroms = {x.chrom for x in strict_cds}
            if len(chroms) != 1:
                raise ValueError(
                    f"Preferred transcript {preferred_tx} for {gene} has CDS on multiple chromosomes: {chroms}"
                )
            chrom = next(iter(chroms))
            span = gene_spans.get(gene) or Interval(
                chrom, min(x.start for x in strict_cds), max(x.end for x in strict_cds)
            )
            model = GeneModel(
                gene=gene,
                transcript=preferred_tx,
                chrom=chrom,
                cds=strict_cds,
                exons=strict_exons,
                span=span,
                strand=preferred_strand.get(gene, "."),
                cds_phase=dict(preferred_cds_phase.get(gene, {})),
                resolved=True,
                status="PREFERRED_TRANSCRIPT_CDS_RESOLVED",
                annotation_transcripts=set(preferred_annotation_transcripts.get(gene, set())),
            )
            info(
                f"Gene model resolved: {gene} transcript={preferred_tx} "
                f"CDS_blocks={len(strict_cds)} span={span.chrom}:{span.start}-{span.end}"
            )
        else:
            # Derive only a non-strict location for QC/candidate annotation.
            fallback_intervals = merge_intervals(all_cds.get(gene, []) or all_exons.get(gene, []))
            span = gene_spans.get(gene)
            if span is None and fallback_intervals:
                chroms = {x.chrom for x in fallback_intervals}
                if len(chroms) != 1:
                    raise ValueError(f"Cannot derive one chromosome for unresolved gene {gene}: {chroms}")
                chrom = next(iter(chroms))
                span = Interval(
                    chrom,
                    min(x.start for x in fallback_intervals),
                    max(x.end for x in fallback_intervals),
                )
            if span is None:
                raise ValueError(
                    f"No gene span or exon/CDS location found for {gene} in {gtf_path}"
                )

            status = (
                "PREFERRED_TRANSCRIPT_NOT_SPECIFIED"
                if not preferred_tx
                else "PREFERRED_TRANSCRIPT_NOT_FOUND_OR_NO_CDS"
            )
            model = GeneModel(
                gene=gene,
                transcript=preferred_tx,
                chrom=span.chrom,
                cds=[],
                exons=[],
                span=span,
                strand=preferred_strand.get(gene, "."),
                cds_phase={},
                resolved=False,
                status=status,
                annotation_transcripts=set(),
            )
            warn(
                f"GENE_MODEL_UNRESOLVED gene={gene} transcript={preferred_tx or '.'} "
                f"status={status}; strict CDS-based homozygous-deletion and SV calls are disabled; "
                f"gene_span={span.chrom}:{span.start}-{span.end}"
            )

        models[gene] = model
        # Ensure the point-to-gene index also contains spans derived from CDS/exons
        # when the GTF lacks an explicit gene feature.
        gene_spans[gene] = model.span

    resolved = sum(model.resolved for model in models.values())
    unresolved = sorted(gene for gene, model in models.items() if not model.resolved)
    info(f"Gene models resolved: {resolved}/{len(models)}")
    if unresolved:
        warn(f"Unresolved preferred-transcript gene models: {','.join(unresolved)}")

    merged_all_gene_exons = {
        gene: merge_intervals(intervals)
        for gene, intervals in all_gene_exons.items()
        if gene in gene_spans
    }
    return models, GeneSpanIndex(gene_spans, gene_strands, merged_all_gene_exons)


class GeneSpanIndex:
    """Simple 1-Mb bin index for point-to-gene-span queries."""

    def __init__(
        self,
        spans: Mapping[str, Interval],
        strands: Optional[Mapping[str, str]] = None,
        exons: Optional[Mapping[str, Sequence[Interval]]] = None,
        bin_size: int = 1_000_000,
    ):
        self.bin_size = bin_size
        self.strands = dict(strands or {})
        self.exons = {gene: list(items) for gene, items in (exons or {}).items()}
        self.index: Dict[Tuple[str, int], List[Tuple[str, Interval]]] = defaultdict(list)
        for gene, interval in spans.items():
            for bin_id in range(interval.start // bin_size, interval.end // bin_size + 1):
                self.index[(interval.chrom, bin_id)].append((gene, interval))

    def genes_at(self, chrom: str, pos: int) -> List[str]:
        result = []
        for gene, interval in self.index.get((norm_chrom(chrom), pos // self.bin_size), []):
            if interval.contains(pos):
                result.append(gene)
        return sorted(set(result))

    def strand_for(self, gene: str) -> str:
        return self.strands.get(gene, ".")

    def region_for(self, gene: str, chrom: str, pos: int) -> str:
        intervals = self.exons.get(gene, [])
        if any(interval.chrom == norm_chrom(chrom) and interval.contains(pos) for interval in intervals):
            return "EXON"
        if gene in self.strands:
            return "INTRON_OR_GENIC_NONCODING"
        return "UNRESOLVED"


# =============================================================================
# OPTIONAL CURATED VARIANTS/FUSIONS
# =============================================================================

def normalize_protein_change(value: object) -> str:
    return re.sub(r"\s+", "", str(value or "")).upper()


AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "TER": "*", "STOP": "*",
}


def parse_protein_substitution(value: object) -> Optional[Tuple[str, int, str]]:
    """Parse one-letter or three-letter HGVSp substitutions."""
    text = normalize_protein_change(value)
    text = re.sub(r"^P\.", "", text)
    one = re.fullmatch(r"([A-Z*])(\d+)([A-Z*])", text)
    if one:
        return one.group(1), int(one.group(2)), one.group(3)
    three = re.fullmatch(r"([A-Z]{3})(\d+)([A-Z]{3}|TER|STOP)", text)
    if three and three.group(1) in AA3_TO_1 and three.group(3) in AA3_TO_1:
        return AA3_TO_1[three.group(1)], int(three.group(2)), AA3_TO_1[three.group(3)]
    return None


def parse_residue_range(value: object) -> Optional[Tuple[int, int]]:
    match = re.fullmatch(r"\s*(\d+)(?:-(\d+))?\s*", str(value or ""))
    if not match:
        return None
    start = int(match.group(1))
    end = int(match.group(2) or start)
    return (min(start, end), max(start, end))


def load_cancer_hotspots(
    residue_path: Path,
    variant_path: Path,
) -> HotspotData:
    """Load the published Cancer Hotspots v2 residue and exact-variant tables."""
    residues = read_table_auto(residue_path)
    variants = read_table_auto(variant_path)
    result = HotspotData(
        residue_path=str(residue_path),
        variant_path=str(variant_path),
    )

    residue_gene = find_column(residues, ["Hugo_Symbol", "gene", "SYMBOL"])
    residue_ref = find_column(residues, ["Reference_Amino_Acid", "ref_aa"])
    residue_pos = find_column(residues, ["Amino_Acid_Position", "position"])
    residue_indel = find_column(residues, ["Indel_Size", "indel_size"], required=False)
    residue_tx = find_column(residues, ["Transcript_Id", "Transcript_ID"], required=False)

    for _, row in residues.iterrows():
        gene = clean_optional_text(row.get(residue_gene, "")).upper()
        if gene not in ONCOGENE_GENES:
            continue
        if residue_tx:
            tx = strip_version(row.get(residue_tx, ""))
            if tx:
                result.transcripts[gene].add(tx)
        residue_range = parse_residue_range(row.get(residue_pos))
        ref = clean_optional_text(row.get(residue_ref, "")).upper().split(":", 1)[0]
        if residue_range is None:
            continue
        start, end = residue_range
        if start == end and ref:
            result.hotspot_residues.add((gene, ref, start))
        if residue_indel and clean_optional_text(row.get(residue_indel, "")):
            result.inframe_indel_residues.update((gene, pos) for pos in range(start, end + 1))

    variant_gene = find_column(variants, ["Hugo_Symbol", "gene", "SYMBOL"])
    variant_ref = find_column(variants, ["Reference_Amino_Acid", "ref_aa"])
    variant_alt = find_column(variants, ["Variant_Amino_Acid", "alt_aa"])
    variant_pos = find_column(variants, ["Amino_Acid_Position", "position"])
    for _, row in variants.iterrows():
        gene = clean_optional_text(row.get(variant_gene, "")).upper()
        if gene not in ONCOGENE_GENES:
            continue
        pos = parse_int(row.get(variant_pos))
        ref = clean_optional_text(row.get(variant_ref, "")).upper()
        alt = clean_optional_text(row.get(variant_alt, "")).upper()
        if pos is not None and ref and alt:
            result.exact_substitutions.add((gene, ref, pos, alt))

    missing = sorted(
        gene for gene in ONCOGENE_GENES
        if not any(key[0] == gene for key in result.hotspot_residues)
    )
    if missing:
        warn(f"Cancer Hotspots v2 contains no hotspot residues for oncogenes: {missing}")
    info(
        "Cancer Hotspots v2 loaded: "
        f"{len(result.hotspot_residues)} oncogene residues; "
        f"{len(result.exact_substitutions)} exact oncogene substitutions; "
        f"{len(result.inframe_indel_residues)} oncogene indel residues"
    )
    return result


def cancer_hotspot_hit(
    hotspots: HotspotData,
    gene: str,
    protein_change: str,
    classification: str,
) -> Tuple[bool, str]:
    """Require an exact v2 amino-acid substitution; allow residue matching for in-frame indels."""
    parsed = parse_protein_substitution(protein_change)
    class_upper = str(classification).upper()
    if parsed is not None:
        ref, pos, alt = parsed
        if (gene, ref, pos, alt) in hotspots.exact_substitutions:
            return True, "CANCER_HOTSPOTS_V2_EXACT_VARIANT"
    if class_upper in INFRAME_CLASSES:
        residue = protein_residue(protein_change)
        if residue is not None and (gene, residue) in hotspots.inframe_indel_residues:
            return True, "CANCER_HOTSPOTS_V2_INFRAME_INDEL_RESIDUE"
    return False, ""


def load_known_variants(path: Optional[Path]) -> Dict[str, Set[Tuple]]:
    result = {
        "activating_protein": set(),
        "activating_genomic": set(),
        "tsg_driver_protein": set(),
        "tsg_driver_genomic": set(),
    }
    if path is None:
        return result
    df = read_table_auto(path)
    gene_col = find_column(df, ["gene", "SYMBOL"])
    effect_col = find_column(df, ["effect", "role"])
    protein_col = find_column(df, ["protein_change", "HGVSp", "HGVSp_Short"], required=False)
    chrom_col = find_column(df, ["chrom", "chromosome"], required=False)
    pos_col = find_column(df, ["pos", "position", "start"], required=False)
    ref_col = find_column(df, ["ref", "reference"], required=False)
    alt_col = find_column(df, ["alt", "alternate"], required=False)

    for _, row in df.iterrows():
        gene = str(row[gene_col]).strip().upper()
        effect = str(row[effect_col]).strip().lower()
        prefix = "activating" if effect == "activating" else "tsg_driver" if effect == "tsg_driver" else None
        if prefix is None:
            warn(f"Ignoring unknown curated variant effect: {effect}")
            continue
        if protein_col and str(row[protein_col]).strip() not in {"", ".", "nan"}:
            result[f"{prefix}_protein"].add((gene, normalize_protein_change(row[protein_col])))
        if all(col is not None for col in [chrom_col, pos_col, ref_col, alt_col]):
            pos = parse_int(row[pos_col])
            if pos is not None and str(row[ref_col]).strip() and str(row[alt_col]).strip():
                result[f"{prefix}_genomic"].add(
                    (gene, norm_chrom(row[chrom_col]), pos, str(row[ref_col]).upper(), str(row[alt_col]).upper())
                )
    return result


def load_known_fusions(path: Optional[Path]) -> Set[frozenset]:
    if path is None:
        return set()
    df = read_table_auto(path)
    gene1_col = find_column(df, ["gene1", "gene_a"])
    gene2_col = find_column(df, ["gene2", "gene_b"])
    strict_col = find_column(df, ["strict"], required=False)
    frame_col = find_column(df, ["in_frame", "inframe"], required=False)
    result: Set[frozenset] = set()
    for _, row in df.iterrows():
        strict = str(row[strict_col]).strip().lower() if strict_col else "1"
        in_frame = str(row[frame_col]).strip().lower() if frame_col else "1"
        if strict not in {"1", "true", "yes", "y"} or in_frame not in {"1", "true", "yes", "y"}:
            continue
        result.add(frozenset([str(row[gene1_col]).upper(), str(row[gene2_col]).upper()]))
    return result


# =============================================================================
# FILE DISCOVERY
# =============================================================================

def scan_files(root: Path, suffixes: Sequence[str]) -> List[Path]:
    if not root.exists():
        return []
    suffixes_lower = tuple(s.lower() for s in suffixes)
    return [p for p in root.rglob("*") if p.is_file() and str(p).lower().endswith(suffixes_lower)]


def find_sample_file(
    sample: str,
    files: Sequence[Path],
    preferred_keywords: Sequence[str] = (),
) -> Optional[Path]:
    candidate_pool = list(files)
    if preferred_keywords:
        preferred = [
            path for path in candidate_pool
            if all(keyword.lower() in path.name.lower() for keyword in preferred_keywords)
        ]
        if preferred:
            candidate_pool = preferred

    candidate_names = [p.name for p in candidate_pool]
    matched_name = match_name(sample, candidate_names)
    if matched_name is None:
        return None
    candidates = [p for p in candidate_pool if p.name == matched_name]
    if len(candidates) == 1:
        return candidates[0]
    candidates.sort(key=lambda p: (len(str(p)), str(p)))
    warn(f"Multiple paths for {sample}/{matched_name}; using {candidates[0]}")
    return candidates[0]


def find_delly_file(
    cohort_name: str,
    sample: str,
    files: Sequence[Path],
) -> Optional[Path]:
    """Find the DELLY file, honoring exact cohort/sample filename exceptions."""
    override_name = DELLY_FILENAME_OVERRIDES.get(cohort_name, {}).get(sample)
    if override_name:
        exact = [path for path in files if path.name == override_name]
        if len(exact) == 1:
            info(
                f"DELLY filename override: {sample} -> "
                f"{exact[0].name}"
            )
            return exact[0]
        if not exact:
            warn(
                f"Configured DELLY filename override was not found for {sample}: "
                f"{override_name}"
            )
            return None
        exact.sort(key=lambda path: (len(str(path)), str(path)))
        warn(
            f"Multiple DELLY paths have override filename {override_name}; "
            f"using {exact[0]}"
        )
        return exact[0]

    return find_sample_file(
        sample,
        files,
        preferred_keywords=("somatic",),
    )


def discover_joint_vep_vcf(directory: Path) -> Path:
    candidates = scan_files(directory, [".vcf.gz", ".bcf"])
    if not candidates:
        raise FileNotFoundError(f"No VEP-annotated VCF/BCF found under {directory}")
    candidates.sort(
        key=lambda p: (
            "vep" in p.name.lower(),
            "loftee" in p.name.lower(),
            "pass" in p.name.lower(),
            p.stat().st_size,
        ),
        reverse=True,
    )
    if len(candidates) > 1:
        warn(f"Multiple germline VCFs under {directory}; using {candidates[0].name}")
    return candidates[0]


# =============================================================================
# TEXT NORMALIZATION
# =============================================================================

def clean_optional_text(value: object) -> str:
    """Return a normalized string while treating pandas NA values as blank."""
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    text_value = str(value).strip()
    if text_value.lower() in {"", ".", "na", "n/a", "nan", "none", "null"}:
        return ""
    return text_value


# =============================================================================
# ASCAT
# =============================================================================

def load_ascat_segments(path: Path, expected_sample: Optional[str] = None) -> Dict[str, List[Segment]]:
    try:
        df = pd.read_csv(path, sep="\t", dtype=str, comment="#", low_memory=False)
        if len(df.columns) == 1:
            raise ValueError("single column")
    except Exception:
        df = pd.read_csv(path, sep=None, engine="python", dtype=str, comment="#")

    chrom_col = find_column(df, ["chr", "chrom", "chromosome"])
    start_col = find_column(df, ["startpos", "start", "loc.start", "chromStart"])
    end_col = find_column(df, ["endpos", "end", "loc.end", "chromEnd"])
    major_col = find_column(df, ["nMajor", "major_cn", "major", "Major_CN"])
    minor_col = find_column(df, ["nMinor", "minor_cn", "minor", "Minor_CN"])
    sample_col = find_column(
        df,
        ["sample", "sample_id", "sampleid", "tumor_sample", "tumour_sample"],
        required=False,
    )

    if expected_sample is not None and sample_col is not None:
        observed_samples = [str(x) for x in df[sample_col].dropna().unique()]
        matched = match_name(expected_sample, observed_samples, prefer_role="tumor")
        if matched is None:
            raise ValueError(
                f"ASCAT sample column does not contain {expected_sample}; "
                f"observed examples: {observed_samples[:10]}"
            )
        df = df[df[sample_col].astype(str) == matched].copy()
        if df.empty:
            raise ValueError(f"No ASCAT rows remained for matched sample {matched}")

    result: Dict[str, List[Segment]] = defaultdict(list)
    for _, row in df.iterrows():
        start, end = parse_int(row[start_col]), parse_int(row[end_col])
        major, minor = parse_float(row[major_col]), parse_float(row[minor_col])
        if start is None or end is None or major is None or minor is None:
            continue
        chrom = norm_chrom(row[chrom_col])
        result[chrom].append(Segment(chrom, start, end, major, minor))
    for chrom in result:
        result[chrom].sort(key=lambda x: (x.start, x.end))
        previous: Optional[Segment] = None
        for segment in result[chrom]:
            if previous is not None and segment.start <= previous.end:
                warn(
                    f"Overlapping ASCAT segments in {path.name} on chr{chrom}: "
                    f"{previous.start}-{previous.end} and {segment.start}-{segment.end}"
                )
            previous = segment
    return result


def harmonize_sex(value: object) -> str:
    """Recorded sex as "Male", "Female" or "Unknown" (M/F/male/female)."""
    text = clean_optional_text(value).lower()
    if text in {"m", "male"}:
        return "Male"
    if text in {"f", "female"}:
        return "Female"
    return "Unknown"


def parse_purity(value: object) -> Optional[float]:
    """Purity as a fraction in (0, 1]; accepts 0.62, 62.0 and "62.0%"."""
    text = clean_optional_text(value)
    if not text:
        return None
    percent = text.endswith("%")
    number = parse_float(text.rstrip("%"))
    if number is None or not math.isfinite(number):
        return None
    if percent or number > 1.0:
        number /= 100.0
    return number if 0.0 < number <= 1.0 else None


def compute_wgd(
    segments: Mapping[str, List[Segment]],
    ploidy: float,
) -> Tuple[Optional[int], Optional[float], float]:
    """Whole-genome doubling of one patient: (WGD, pLOH, autosomal coverage).

    ploidy: the Ploidy column of the profile table.
    pLOH:   share of the autosomal bases covered by ASCAT segments that lie in
            segments with nMinor = 0.
    WGD is 2 if ploidy > -2.5 * pLOH + 5 (tested first), 1 if
    ploidy > -1.5 * pLOH + 3, otherwise 0. It is None (not computed) when the
    segments cover less than WGD_MINIMUM_AUTOSOMAL_COVERAGE of the autosomes.
    """
    covered = 0
    minor_zero = 0
    for chrom in WGD_AUTOSOMES:
        for segment in segments.get(chrom, []):
            length = segment.end - segment.start + 1
            if length <= 0:
                continue
            covered += length
            if segment.minor == 0:
                minor_zero += length
    coverage = covered / WGD_AUTOSOMAL_REFERENCE_BP
    if covered <= 0 or coverage < WGD_MINIMUM_AUTOSOMAL_COVERAGE:
        return None, None, coverage
    p_loh = minor_zero / covered
    if ploidy > -2.5 * p_loh + 5:
        wgd = 2
    elif ploidy > -1.5 * p_loh + 3:
        wgd = 1
    else:
        wgd = 0
    return wgd, p_loh, coverage


def load_sample_cn_contexts(
    path: Path,
    samples: Sequence[str],
    profile_wgd: Optional[Dict[str, str]] = None,
) -> Dict[str, SampleCNContext]:
    """Load per-patient ploidy, recorded sex and purity from the profile table.

    WGD is not taken from the profile table: the context is returned with
    wgd="." and process_cohort fills it with compute_wgd once the ASCAT segments
    of the patient are loaded. If profile_wgd is given, the WGD column of the
    profile (when there is one) is copied into it, for the log comparison only.
    """
    df = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    patient_col = find_column(df, ["Patient", "patient", "sample", "sample_id"])
    ploidy_col = find_column(df, ["Ploidy", "ploidy"])
    wgd_col = find_column(df, ["WGD", "wgd"], required=False)
    sex_col = find_column(df, ["Sex", "sex", "Gender", "gender"], required=False)
    purity_col = find_column(df, ["Purity", "purity"], required=False)
    if purity_col is None:
        warn(
            f"No Purity column in {path.name}: the retained-mutant-allele "
            "evidence cannot be evaluated"
        )
    if sex_col is None:
        warn(
            f"No Sex column in {path.name}: sex is Unknown for every patient and "
            "X-linked genes are called with the autosomal rules"
        )
    observed = [str(x) for x in df[patient_col].dropna().unique()]
    contexts: Dict[str, SampleCNContext] = {}
    for sample in samples:
        matched = match_name(sample, observed, prefer_role="tumor")
        if matched is None:
            warn(f"Profile row not found for {sample} in {path.name}")
            continue
        rows = df[df[patient_col].astype(str) == matched]
        if len(rows) != 1:
            raise ValueError(f"Profile {path} has {len(rows)} rows matching {sample} ({matched})")
        ploidy = parse_float(rows.iloc[0][ploidy_col])
        if ploidy is None or not math.isfinite(ploidy) or ploidy <= 0:
            raise ValueError(f"Invalid ploidy for {sample} in {path}: {rows.iloc[0][ploidy_col]}")
        if profile_wgd is not None and wgd_col:
            # comparison in the log only; never used as the WGD of the patient
            profile_wgd[sample] = clean_optional_text(rows.iloc[0][wgd_col]) or "."
        sex = harmonize_sex(rows.iloc[0][sex_col]) if sex_col else "Unknown"
        purity = parse_purity(rows.iloc[0][purity_col]) if purity_col else None
        contexts[sample] = SampleCNContext(
            ploidy=ploidy, wgd=".", sex=sex, purity=purity
        )
    return contexts


def segment_at(segments: Mapping[str, List[Segment]], chrom: str, pos: int) -> Optional[Segment]:
    candidates = segments.get(norm_chrom(chrom), [])
    # ASCAT segment lists are modest; linear scan is reliable and fast enough for the panel.
    matching = [seg for seg in candidates if seg.start <= pos <= seg.end]
    if not matching:
        return None
    return min(matching, key=lambda seg: seg.end - seg.start)


def segments_overlapping_intervals(
    segments: Mapping[str, List[Segment]],
    intervals: Sequence[Interval],
) -> List[Segment]:
    found: List[Segment] = []
    seen: Set[Tuple] = set()
    for interval in intervals:
        for seg in segments.get(interval.chrom, []):
            if seg.end < interval.start:
                continue
            if seg.start > interval.end:
                break
            key = (seg.chrom, seg.start, seg.end, seg.major, seg.minor)
            if key not in seen:
                seen.add(key)
                found.append(seg)
    return found


def coding_segments(segments: Mapping[str, List[Segment]], model: GeneModel) -> List[Segment]:
    if not model.resolved:
        return []
    return segments_overlapping_intervals(segments, model.cds)


def gene_span_segments(segments: Mapping[str, List[Segment]], model: GeneModel) -> List[Segment]:
    """Non-strict ASCAT summary over the full GTF gene span."""
    return segments_overlapping_intervals(segments, [model.span])


def is_zero(value: float) -> bool:
    """Treat only finite, effectively zero allele counts as zero."""
    if value is None or not math.isfinite(value):
        return False
    if value < -CN_ZERO_TOLERANCE:
        raise ValueError(f"Invalid negative allele-specific copy number: {value}")
    return abs(value) <= CN_ZERO_TOLERANCE


def cds_coverage_fraction(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
    predicate,
) -> Optional[float]:
    """Fraction of the union of preferred-transcript CDS bases satisfying predicate."""
    if not model.resolved or not model.cds:
        return None
    total_bp = sum(interval.end - interval.start + 1 for interval in model.cds)
    if total_bp <= 0:
        return None

    covered_intervals: List[Interval] = []
    for cds in model.cds:
        for seg in segments.get(cds.chrom, []):
            if seg.end < cds.start:
                continue
            if seg.start > cds.end:
                break
            if not predicate(seg):
                continue
            start = max(cds.start, seg.start)
            end = min(cds.end, seg.end)
            if start <= end:
                covered_intervals.append(Interval(cds.chrom, start, end))

    covered_bp = sum(
        interval.end - interval.start + 1
        for interval in merge_intervals(covered_intervals)
    )
    return covered_bp / total_bp


def minor_zero_cds_fraction(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
) -> Optional[float]:
    return cds_coverage_fraction(segments, model, lambda seg: is_zero(seg.minor))


def gene_has_any_minor_zero(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
) -> bool:
    fraction = minor_zero_cds_fraction(segments, model)
    return fraction is not None and fraction > 0


def minor_zero_cds_outside_interval(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
    chrom: str,
    start: int,
    end: int,
) -> bool:
    """True if a preferred-CDS base outside [start, end] has nMinor = 0."""
    if not model.resolved:
        return False
    lo, hi = sorted((int(start), int(end)))
    for cds in model.cds:
        if norm_chrom(cds.chrom) == norm_chrom(chrom):
            pieces = [(cds.start, min(cds.end, lo - 1)), (max(cds.start, hi + 1), cds.end)]
        else:
            pieces = [(cds.start, cds.end)]
        for piece_start, piece_end in pieces:
            if piece_start > piece_end:
                continue
            for seg in segments.get(cds.chrom, []):
                if is_zero(seg.minor) and max(piece_start, seg.start) <= min(piece_end, seg.end):
                    return True
    return False


def sv_pairs_with_loss(
    hit: SVHit,
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
) -> bool:
    """Can this strict SV and a CDS LOH be two independent hits?

    A deletion removes material from one allele, so the LOH it creates is the
    deletion itself; it pairs only with LOH outside the deleted interval.
    Other SV types do not remove copy number and pair with any CDS LOH.
    """
    if hit.svtype.upper() != "DEL":
        return gene_has_any_minor_zero(segments, model)
    return minor_zero_cds_outside_interval(segments, model, hit.chrom, hit.pos, hit.pos2)


def gene_has_homdel(segments: Mapping[str, List[Segment]], model: GeneModel) -> bool:
    # Any zero-copy overlap with the preferred-transcript CDS is a biallelic
    # coding deletion; the affected fraction is retained separately for audit.
    if not model.resolved:
        return False
    for cds in model.cds:
        for seg in segments.get(cds.chrom, []):
            if not (is_zero(seg.major) and is_zero(seg.minor)):
                continue
            if cds.overlap_bp(seg.start, seg.end) > 0:
                return True
    return False


@dataclass(frozen=True)
class CdsExtent:
    """Preferred-transcript CDS bases by one copy-number property (header:
    "Composite calls", coding bases between ASCAT segments).

    yes / no     bases that have / do not have the property
    unresolved   bases between two ASCAT segments that disagree on the
                 property, or with no segment on one side
    """
    yes: int = 0
    no: int = 0
    unresolved: int = 0

    @property
    def total(self) -> int:
        return self.yes + self.no + self.unresolved

    @property
    def any(self) -> bool:
        return self.yes > 0

    @property
    def whole(self) -> bool:
        """Every CDS base has the property."""
        return self.yes > 0 and self.yes == self.total

    @property
    def extent_unresolved(self) -> bool:
        """Some bases have the property, none is shown not to have it, and the
        rest is unresolved: whole or partial cannot be told."""
        return self.yes > 0 and self.no == 0 and self.unresolved > 0

    def at_least(self, minimum: float) -> bool:
        """yes > 0 and yes >= minimum * all CDS bases (minimum 1.0 = whole)."""
        if self.yes <= 0:
            return False
        if minimum >= 1.0:
            return self.whole
        return self.yes >= minimum * self.total

    @property
    def cds_class(self) -> str:
        """NONE, WHOLE, or PARTIAL (not shown for every CDS base)."""
        if self.yes <= 0:
            return "NONE"
        return "WHOLE" if self.whole else "PARTIAL"

    def text(self) -> str:
        return f"{self.yes},{self.no},{self.unresolved}"


def segment_is_zero_copy(seg: Segment) -> bool:
    return is_zero(seg.major) and is_zero(seg.minor)


def segment_is_minor_zero(seg: Segment) -> bool:
    return is_zero(seg.minor)


def precise_deletion_intervals(breaks: Sequence[SVHit]) -> List[Tuple[str, int, int]]:
    """(chrom, first deleted base, last deleted base) of the precise DELLY
    deletions recorded for a gene (VCF POS is the base before the deletion)."""
    found: List[Tuple[str, int, int]] = []
    for hit in breaks:
        if (
            hit.svtype.upper() == "DEL"
            and hit.precise
            and norm_chrom(hit.chrom) == norm_chrom(hit.chrom2)
        ):
            lo, hi = sorted((int(hit.pos), int(hit.pos2)))
            if lo < hi:
                found.append((norm_chrom(hit.chrom), lo + 1, hi))
    return found


def zero_copy_between_segments(
    chrom: str,
    pos: int,
    left: Segment,
    right: Segment,
    deletions: Sequence[Tuple[str, int, int]],
) -> Optional[bool]:
    """Zero copies at a position between a zero-copy segment and a segment
    with copies left, decided from a precise DELLY deletion that reaches the
    zero-copy segment (the deletion that ends between the two segments):
        True   the position is inside such a deletion and the other parental
               allele is already absent next to it (nMinor == 0)
        False  such a deletion ends between the two segments and the position
               is outside it
        None   no such deletion: unresolved
    """
    zero_is_right = segment_is_zero_copy(right)
    zero_seg, other = (right, left) if zero_is_right else (left, right)
    reaching = [
        (lo, hi)
        for del_chrom, lo, hi in deletions
        if del_chrom == norm_chrom(chrom) and lo <= zero_seg.end and hi >= zero_seg.start
    ]
    if is_zero(other.minor) and any(lo <= pos <= hi for lo, hi in reaching):
        return True
    for lo, hi in reaching:
        if lo <= pos <= hi:
            continue
        end_between = (
            left.end < lo <= right.start if zero_is_right else left.end <= hi < right.start
        )
        if end_between:
            return False
    return None


def cds_extent(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
    predicate,
    deletions: Sequence[Tuple[str, int, int]] = (),
) -> CdsExtent:
    """Count the preferred-transcript CDS bases by a segment property.

    A base inside an ASCAT segment takes that segment's value. A base between
    two segments takes the value both neighbours share; if they differ it is
    unresolved, unless deletions are given (zero-copy property only; see
    zero_copy_between_segments). A base with no segment on one side is
    unresolved.
    """
    if not model.resolved or not model.cds:
        return CdsExtent()
    counts = {True: 0, False: 0, None: 0}
    for cds in merge_intervals(model.cds):
        chrom = norm_chrom(cds.chrom)
        before: Optional[Segment] = None
        after: Optional[Segment] = None
        inside: List[Segment] = []
        for seg in segments.get(chrom, []):
            if seg.end < cds.start:
                if before is None or seg.end > before.end:
                    before = seg
            elif seg.start > cds.end:
                if after is None or seg.start < after.start:
                    after = seg
            else:
                inside.append(seg)
        local = {chrom: ([before] if before else []) + inside + ([after] if after else [])}
        cuts = {cds.start, cds.end + 1}
        for seg in inside:
            cuts.update((seg.start, seg.end + 1))
        for del_chrom, lo, hi in deletions:
            if del_chrom == chrom:
                cuts.update((lo, hi + 1))
        points = sorted(point for point in cuts if cds.start <= point <= cds.end + 1)
        for start, stop in zip(points, points[1:]):
            seg = segment_at(local, chrom, start)
            if seg is not None:
                value: Optional[bool] = bool(predicate(seg))
            else:
                left = flanking_segment(local, chrom, start, -1)
                right = flanking_segment(local, chrom, start, +1)
                if left is None or right is None:
                    value = None
                elif bool(predicate(left)) == bool(predicate(right)):
                    value = bool(predicate(left))
                elif deletions:
                    value = zero_copy_between_segments(chrom, start, left, right, deletions)
                else:
                    value = None
            counts[value] += stop - start
    return CdsExtent(counts[True], counts[False], counts[None])


def minor_zero_cds_extent(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
) -> CdsExtent:
    """CDS bases with nMinor = 0 (LOH or zero copies)."""
    return cds_extent(segments, model, segment_is_minor_zero)


def homdel_cds_extent(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
    breaks: Sequence[SVHit] = (),
) -> CdsExtent:
    """CDS bases at zero copies. breaks: the SVs recorded for the gene; its
    precise deletions settle bases between a zero-copy segment and its
    neighbour (RESOLVE_GAP_BASES_WITH_DELETION_SV). They only refine the
    extent of a deletion that ASCAT itself places on a CDS base: without a
    zero-copy segment over the CDS no base is set to zero copies."""
    deletions: List[Tuple[str, int, int]] = []
    if RESOLVE_GAP_BASES_WITH_DELETION_SV and gene_has_homdel(segments, model):
        deletions = precise_deletion_intervals(breaks)
    return cds_extent(segments, model, segment_is_zero_copy, deletions)


def homdel_cds_intervals_hit(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
) -> Tuple[int, int]:
    """(CDS intervals with a zero-copy base, CDS intervals) of the preferred transcript."""
    if not model.resolved:
        return 0, 0
    hit = 0
    for cds in model.cds:
        if any(
            is_zero(seg.major) and is_zero(seg.minor) and cds.overlap_bp(seg.start, seg.end) > 0
            for seg in segments.get(cds.chrom, [])
        ):
            hit += 1
    return hit, len(model.cds)


def flanking_segment(
    segments: Mapping[str, List[Segment]],
    chrom: str,
    pos: int,
    side: int,
) -> Optional[Segment]:
    """Segment containing pos or, if pos lies between two segments, the
    nearest one on the given side (-1: ends before pos; +1: starts after)."""
    candidates = segments.get(norm_chrom(chrom), [])
    containing = [seg for seg in candidates if seg.start <= pos <= seg.end]
    if containing:
        return min(containing, key=lambda seg: seg.end - seg.start)
    if side < 0:
        before = [seg for seg in candidates if seg.end < pos]
        return max(before, key=lambda seg: seg.end) if before else None
    after = [seg for seg in candidates if seg.start > pos]
    return min(after, key=lambda seg: seg.start) if after else None


def locus_cn_state(
    segments: Mapping[str, List[Segment]],
    chrom: str,
    pos: int,
) -> Tuple[Optional[float], Optional[float], str]:
    """(nMajor, nMinor, state) at one position.

    state: LOH (nMinor = 0, nMajor > 0), ZERO_COPY (both 0), NO_LOH, or
    UNRESOLVED. A position between two ASCAT segments (the usual place of a
    copy-number change point) takes the state both neighbours share, e.g. LOH
    between two LOH segments; nMajor / nMinor are returned only where the two
    agree (None otherwise). Different states, or no segment on one side:
    UNRESOLVED.
    """
    def state_of(seg: Segment) -> str:
        if not (math.isfinite(seg.major) and math.isfinite(seg.minor)):
            return "UNRESOLVED"
        if is_zero(seg.minor):
            return "ZERO_COPY" if is_zero(seg.major) else "LOH"
        return "NO_LOH"

    seg = segment_at(segments, chrom, pos)
    if seg is not None:
        state = state_of(seg)
        if state == "UNRESOLVED":
            return None, None, state
        return seg.major, seg.minor, state
    left = flanking_segment(segments, chrom, pos, -1)
    right = flanking_segment(segments, chrom, pos, +1)
    if left is None or right is None:
        return None, None, "UNRESOLVED"
    state = state_of(left)
    if state == "UNRESOLVED" or state != state_of(right):
        return None, None, "UNRESOLVED"
    major = left.major if left.major == right.major else None
    minor = left.minor if left.minor == right.minor else None
    return major, minor, state


def sv_breakends(hit: SVHit) -> List[Tuple[str, int]]:
    return [(hit.chrom, int(hit.pos)), (hit.chrom2, int(hit.pos2))]


def sv_flank_states(
    hit: SVHit,
    segments: Mapping[str, List[Segment]],
) -> List[Tuple[Optional[Segment], Optional[Segment]]]:
    """Segments LOH_BOUNDARY_WINDOW_BP to the left and right of each breakend."""
    return [
        (
            flanking_segment(segments, chrom, pos - LOH_BOUNDARY_WINDOW_BP, -1),
            flanking_segment(segments, chrom, pos + LOH_BOUNDARY_WINDOW_BP, +1),
        )
        for chrom, pos in sv_breakends(hit)
    ]


def minor_zero_run(
    segments: Mapping[str, List[Segment]],
    seg: Segment,
) -> Tuple[int, int]:
    """(start, end) of the run of neighbouring segments with nMinor = 0 that
    contains seg (the extent of one allelic loss; gaps between segments are
    part of the run)."""
    ordered = sorted(segments.get(norm_chrom(seg.chrom), []), key=lambda item: item.start)
    index = next((i for i, item in enumerate(ordered) if item is seg), None)
    if index is None:
        return seg.start, seg.end
    first = last = index
    while first > 0 and is_zero(ordered[first - 1].minor):
        first -= 1
    while last < len(ordered) - 1 and is_zero(ordered[last + 1].minor):
        last += 1
    return ordered[first].start, ordered[last].end


def sv_loh_boundary_at_breakend(
    hit: SVHit,
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
) -> Optional[bool]:
    """True if the allelic loss over the gene starts or ends at a breakend of
    the SV (possibly one event): nMinor = 0 on one side of the breakend and
    not on the other, and the nMinor = 0 run on that side reaches a CDS base
    of the gene. A change of state at a breakend whose loss does not reach the
    gene is not flagged. None if no breakend has a segment on both sides."""
    evaluable = False
    for left, right in sv_flank_states(hit, segments):
        if left is None or right is None:
            continue
        evaluable = True
        if is_zero(left.minor) == is_zero(right.minor):
            continue
        loh_side = left if is_zero(left.minor) else right
        run_start, run_end = minor_zero_run(segments, loh_side)
        if any(
            norm_chrom(cds.chrom) == norm_chrom(loh_side.chrom)
            and cds.start <= run_end
            and cds.end >= run_start
            for cds in model.cds
        ):
            return True
    return False if evaluable else None


def sv_flank_text(hit: SVHit, segments: Mapping[str, List[Segment]]) -> str:
    def one(seg: Optional[Segment]) -> str:
        return "." if seg is None else f"{seg.major:.3g},{seg.minor:.3g}"
    return "/".join(f"{one(left)}>{one(right)}" for left, right in sv_flank_states(hit, segments))


def deletion_min_total_cn_in_coding_span(
    hit: SVHit,
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
) -> Optional[float]:
    """Lowest total copy number of the ASCAT segments inside the part of an
    intrachromosomal deletion that lies within the coding span."""
    if (
        hit.svtype.upper() != "DEL"
        or norm_chrom(hit.chrom) != norm_chrom(hit.chrom2)
        or not model.resolved
        or not model.cds
    ):
        return None
    lo, hi = sorted((int(hit.pos), int(hit.pos2)))
    lo = max(lo, min(interval.start for interval in model.cds))
    hi = min(hi, max(interval.end for interval in model.cds))
    if lo > hi:
        return None
    totals = [
        seg.total
        for seg in segments.get(norm_chrom(hit.chrom), [])
        if seg.start <= hi and seg.end >= lo
    ]
    return min(totals) if totals else None


def full_cds_gain_fraction(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
    ploidy: float,
) -> Optional[float]:
    threshold = 2.0 * ploidy + 1.0
    return cds_coverage_fraction(segments, model, lambda seg: seg.total > threshold)


def patient_has_full_cds_gain(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
    ploidy: float,
) -> bool:
    fraction = full_cds_gain_fraction(segments, model, ploidy)
    return fraction is not None and math.isclose(fraction, 1.0, rel_tol=0.0, abs_tol=1e-12)


def weighted_median_total_cn(segments: Mapping[str, List[Segment]]) -> Optional[float]:
    values: List[Tuple[float, int]] = []
    for chrom_segments in segments.values():
        for seg in chrom_segments:
            values.append((seg.total, max(1, seg.end - seg.start + 1)))
    if not values:
        return None
    values.sort(key=lambda x: x[0])
    total_weight = sum(weight for _, weight in values)
    cumulative = 0
    for value, weight in values:
        cumulative += weight
        if cumulative >= total_weight / 2:
            return value
    return values[-1][0]


def is_x_linked_model(model: GeneModel) -> bool:
    """True if the whole preferred-transcript CDS is on chromosome X outside
    the pseudoautosomal regions (X_PAR_GRCH38)."""
    if not model.resolved or not model.cds:
        return False
    if any(norm_chrom(interval.chrom) != "X" for interval in model.cds):
        return False
    return not any(
        interval.start <= par_end and interval.end >= par_start
        for interval in model.cds
        for par_start, par_end in X_PAR_GRCH38
    )


def x_zero_copy_fraction(segments: Mapping[str, List[Segment]]) -> Optional[float]:
    """Fraction of the segmented part of chromosome X outside the
    pseudoautosomal regions that is at zero copies (None: no X segment)."""
    covered = zero = 0
    for chrom, chrom_segments in segments.items():
        if norm_chrom(chrom) != "X":
            continue
        for seg in chrom_segments:
            length = seg.end - seg.start + 1
            for par_start, par_end in X_PAR_GRCH38:
                length -= max(0, min(seg.end, par_end) - max(seg.start, par_start) + 1)
            if length <= 0:
                continue
            covered += length
            if segment_is_zero_copy(seg):
                zero += length
    return zero / covered if covered else None


def review_x_male_zero_copy(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
    breaks: Sequence[SVHit],
    sex: str,
) -> Tuple[Mapping[str, List[Segment]], str, str]:
    """Zero copies over an X-linked gene in a male patient (header:
    "Chromosome X"): is the ASCAT state accepted as a deletion?

    Returns (segments to evaluate the gene with, decision, text for {gene}_CN).
    decision is "" when the rule does not apply (not male, gene not X-linked,
    or no zero-copy coding base). Where the state is not accepted, the
    zero-copy segments over the coding sequence are returned at the
    constitutional single copy (nMajor 1, nMinor 0); the input is not changed.
    """
    if sex != "Male" or not is_x_linked_model(model):
        return segments, "", ""
    raw_extent = cds_extent(segments, model, segment_is_zero_copy)
    zero_pieces: List[Tuple[str, int, int]] = []       # zero-copy coding bases
    for cds in model.cds:
        for seg in segments.get(cds.chrom, []):
            if segment_is_zero_copy(seg) and cds.overlap_bp(seg.start, seg.end) > 0:
                zero_pieces.append(
                    (norm_chrom(cds.chrom), max(cds.start, seg.start), min(cds.end, seg.end))
                )
    if not zero_pieces:
        return segments, "", ""
    fraction = x_zero_copy_fraction(segments)
    deletions = [
        (norm_chrom(hit.chrom), min(int(hit.pos), int(hit.pos2)) + 1, max(int(hit.pos), int(hit.pos2)))
        for hit in breaks
        if hit.svtype.upper() == "DEL" and norm_chrom(hit.chrom) == norm_chrom(hit.chrom2)
    ]
    supported = any(
        d_chrom == chrom and d_start <= end and d_end >= start
        for chrom, start, end in zero_pieces
        for d_chrom, d_start, d_end in deletions
    )
    if fraction is not None and fraction >= X_MALE_ZERO_COPY_CHROMOSOME_SCALE_FRACTION:
        decision = "NOT_ACCEPTED_CHROMOSOME_SCALE"
    elif supported or not X_MALE_ZERO_COPY_REQUIRES_DELETION_SV:
        decision = "ACCEPTED_DELETION_SV" if supported else "ACCEPTED_NOT_REVIEWED"
    else:
        decision = "NOT_ACCEPTED_NO_DELETION_SV"
    text = (
        f"X_male_zero_copy={decision}"
        f";X_male_ASCAT_zero_copy_CDS_bp={raw_extent.text()}"
        f";X_zero_copy_fraction_outside_PAR={'.' if fraction is None else format(fraction, '.4f')}"
    )
    if decision.startswith("ACCEPTED"):
        return segments, decision, text
    cds_chroms = {cds.chrom for cds in model.cds}
    reviewed: Dict[str, List[Segment]] = {}
    for chrom, chrom_segments in segments.items():
        if chrom not in cds_chroms:
            reviewed[chrom] = chrom_segments
            continue
        reviewed[chrom] = [
            Segment(seg.chrom, seg.start, seg.end, 1.0, 0.0)
            if segment_is_zero_copy(seg)
            and any(cds.chrom == chrom and cds.overlap_bp(seg.start, seg.end) > 0 for cds in model.cds)
            else seg
            for seg in chrom_segments
        ]
    return reviewed, decision, text


def summarize_cn(
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
    cn_context: Optional[SampleCNContext] = None,
    breaks: Sequence[SVHit] = (),
) -> str:
    # Preferred-transcript CDS is used when resolved. For unresolved models,
    # summarize the full gene span only as non-strict QC; this cannot create
    # homozygous-deletion, Loss + CDS-disrupting SV, or gene-level LOH_ONLY calls.
    states = coding_segments(segments, model) if model.resolved else gene_span_segments(segments, model)
    locus_source = "PREFERRED_TRANSCRIPT_CDS" if model.resolved else "GENE_SPAN_NONSTRICT"
    loh_fraction = minor_zero_cds_fraction(segments, model)
    loh_extent = minor_zero_cds_extent(segments, model)
    hd_extent = homdel_cds_extent(segments, model, breaks)
    pieces: List[str] = [
        f"GENE_MODEL={model.status}",
        f"LOCUS_SOURCE={locus_source}",
    ]
    x_linked = is_x_linked_model(model)
    sex = cn_context.sex if cn_context is not None else "Unknown"
    if states:
        min_major = min(seg.major for seg in states)
        min_minor = min(seg.minor for seg in states)
        min_total = min(seg.total for seg in states)
        max_total = max(seg.total for seg in states)
        if model.resolved and (gene_has_homdel(segments, model) or hd_extent.any):
            pieces.append("ASCAT=HOMDEL")
        elif x_linked and sex == "Male":
            # One constitutional X copy: nMinor == 0 is not acquired LOH.
            x_state = (
                "X_MALE_COPY_GAIN"
                if max_total >= X_MALE_GAIN_MIN_TOTAL_CN
                else "X_MALE_SINGLE_COPY"
            )
            if any(not is_zero(seg.minor) for seg in states):
                x_state += "+X_MALE_MINOR_NONZERO"
            pieces.append("ASCAT=" + x_state)
        elif model.resolved and loh_fraction is not None and loh_fraction > 0:
            loh_types = []
            for seg in states:
                if not is_zero(seg.minor):
                    continue
                if seg.total < 1.5:
                    loh_types.append("DELETION_LOH")
                elif seg.total < 2.5:
                    loh_types.append("COPY_NEUTRAL_LOH")
                else:
                    loh_types.append("AMPLIFIED_LOH")
            pieces.append("ASCAT=" + "+".join(sorted(set(loh_types))))
        elif not model.resolved and any(is_zero(seg.minor) for seg in states):
            pieces.append("ASCAT_NONSTRICT=MINOR_ZERO_AT_GENE_SPAN")
        else:
            pieces.append("ASCAT=NO_GENE_LEVEL_LOH" if model.resolved else "ASCAT_NONSTRICT=NO_LOH")
        pieces.append(f"major_min={min_major:.3g}")
        pieces.append(f"minor_min={min_minor:.3g}")
        pieces.append(f"total_min={min_total:.3g}")
        pieces.append(f"total_max={max_total:.3g}")
        if loh_fraction is not None:
            pieces.append(f"minor_zero_CDS_fraction={loh_fraction:.4f}")
        if model.resolved and model.cds:
            hd_hit, hd_total = homdel_cds_intervals_hit(segments, model)
            hd_segments_only = cds_extent(segments, model, segment_is_zero_copy)
            pieces.append(f"homdel_CDS_intervals={hd_hit}/{hd_total}")
            # CDS bases yes,no,unresolved (CdsExtent) and the classes used by
            # the composite calls. minor_zero_CDS_fraction above counts only
            # bases inside segments (the original rule).
            pieces.append("minor_zero_CDS_bp=" + loh_extent.text())
            pieces.append("homdel_CDS_bp=" + hd_extent.text())
            pieces.append(
                f"homdel_CDS_bp_set_by_deletion_SV={hd_segments_only.unresolved - hd_extent.unresolved}"
            )
            pieces.append("minor_zero_CDS_class=" + loh_extent.cds_class)
            pieces.append("homdel_CDS_class=" + hd_extent.cds_class)
        if cn_context is not None:
            gain_threshold = 2.0 * cn_context.ploidy + 1.0
            gain_fraction = full_cds_gain_fraction(segments, model, cn_context.ploidy)
            pieces.append(f"ploidy={cn_context.ploidy:.6g}")
            pieces.append(f"WGD={cn_context.wgd}")
            pieces.append(f"patient_gain_threshold_strict_gt={gain_threshold:.6g}")
            pieces.append(
                "full_CDS_gain_fraction=."
                if gain_fraction is None
                else f"full_CDS_gain_fraction={gain_fraction:.4f}"
            )
            pieces.append(
                f"patient_full_CDS_gain={int(patient_has_full_cds_gain(segments, model, cn_context.ploidy))}"
            )
        median_total = weighted_median_total_cn(segments)
        if median_total is not None and median_total > 0:
            relative_cn = 2.0 * min_total / median_total - 2.0
            pieces.append(f"relativeCN_min={relative_cn:.3g}")
            pieces.append(f"sample_median_totalCN={median_total:.3g}")
    else:
        pieces.append("ASCAT=MISSING_LOCUS")
    if x_linked:
        pieces.append("X_linked=1")
        pieces.append(f"sex={sex}")
    return ";".join(pieces)


# =============================================================================
# READ COUNTS AND RETAINED-MUTANT-ALLELE EVIDENCE
# =============================================================================

_AS_SB_TABLE_RE = re.compile(r"(?:^|[;|])AS_SB_TABLE=(\d+),(\d+)\|(\d+),(\d+)(?=;|$)")
_NLOD_RE = re.compile(r"(?:^|[;|])NLOD=(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)(?=[;|]|$)")


def mutect2_tumor_counts(info: str) -> Optional[Tuple[float, float, float]]:
    """(tumour alt reads, tumour depth, normal depth) estimated from the
    Mutect2 INFO fields of a biallelic site.

    AS_SB_TABLE holds the reference and alternate read counts of tumour and
    normal together. NLOD is the log10 odds that the normal does not carry the
    variant; with no alternate read in the normal every normal read adds
    log10(2), so the normal depth is NLOD / log10(2). The alternate reads are
    taken to be tumour reads (the variant is a PASS somatic call).
    """
    table = _AS_SB_TABLE_RE.search(info)
    nlod = _NLOD_RE.search(info)
    if table is None or nlod is None:
        return None
    ref_total = int(table.group(1)) + int(table.group(2))
    alt_total = int(table.group(3)) + int(table.group(4))
    nlod_value = float(nlod.group(1))
    if nlod_value <= 0:
        return None
    normal_depth = nlod_value / math.log10(2.0)
    tumor_ref = ref_total - normal_depth
    if tumor_ref < 0 or tumor_ref + alt_total <= 0:
        return None
    return float(alt_total), tumor_ref + alt_total, normal_depth


def maf_style_variant_key(chrom: str, pos: int, ref: str, alt: str) -> Tuple[str, int, str, str]:
    """VCF alleles -> the (chrom, Start_Position, ref, alt) written by vcf2maf:
    the shared leading bases are removed; an insertion starts at the base
    before it, a deletion at its first deleted base; an empty allele is "-"."""
    ref, alt = ref.upper(), alt.upper()
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if not ref:
        return norm_chrom(chrom), pos - 1, "-", alt
    if not alt:
        return norm_chrom(chrom), pos, ref, "-"
    return norm_chrom(chrom), pos, ref, alt


def _quantile(sorted_values: Sequence[float], q: float) -> float:
    if not sorted_values:
        return float("nan")
    index = q * (len(sorted_values) - 1)
    lo, hi = int(math.floor(index)), int(math.ceil(index))
    return sorted_values[lo] + (sorted_values[hi] - sorted_values[lo]) * (index - lo)


def load_read_counts(
    path: Path,
    regions: Mapping[str, List[Tuple[int, int]]],
) -> Tuple[Dict[Tuple[str, int, str, str], ReadCounts], Dict[str, object]]:
    """Tumour read counts of the variants inside the panel-gene regions.

    Input: the per-patient table <sample>_VAF.vcf (tab-separated; columns
    #CHR LOC SAMPLE REF ALT CALLERS FILTER DOT INFO FORMAT TUMOR NORMAL VAF).
    SNVs carry pileup counts in TUMOR (FORMAT RD:AD:TD). Rows without them
    (indels: TUMOR = INDEL) get the estimate of mutect2_tumor_counts if the
    Mutect2 fields are present, otherwise no entry.

    Also returns, over ALL SNV rows of the file that carry both, the agreement
    of that estimate with the pileup counts (validation of the estimate).
    """
    counts: Dict[Tuple[str, int, str, str], ReadCounts] = {}
    vaf_diffs: List[float] = []
    normal_ratios: List[float] = []
    tally = {"rows": 0, "panel_rows": 0, "panel_pileup": 0, "panel_estimate": 0, "panel_none": 0}
    columns = {"chrom": 0, "pos": 1, "ref": 3, "alt": 4, "info": 8, "format": 9, "tumor": 10, "normal": 11}
    header_names = {
        "#CHR": "chrom", "CHR": "chrom", "#CHROM": "chrom", "LOC": "pos", "POS": "pos",
        "REF": "ref", "ALT": "alt", "INFO": "info", "FORMAT": "format",
        "TUMOR": "tumor", "NORMAL": "normal",
    }
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                found = {header_names[name]: i for i, name in enumerate(parts) if name in header_names}
                missing = {"chrom", "pos", "ref", "alt", "format", "tumor"} - set(found)
                if missing:
                    raise ValueError(f"{path.name}: header lacks column(s) for {sorted(missing)}")
                columns.update(found)
                continue
            if len(parts) <= max(columns["tumor"], columns["format"]):
                continue
            tally["rows"] += 1
            ref = parts[columns["ref"]].upper()
            alt = parts[columns["alt"]].upper()
            if "," in alt or not ref or not alt:
                continue
            pos = parse_int(parts[columns["pos"]])
            if pos is None:
                continue
            chrom = norm_chrom(parts[columns["chrom"]])
            keys = parts[columns["format"]].split(":")
            values = parts[columns["tumor"]].split(":")
            pileup: Optional[ReadCounts] = None
            if len(keys) == len(values) and "AD" in keys and "TD" in keys:
                alt_reads = parse_float(values[keys.index("AD")])
                depth = parse_float(values[keys.index("TD")])
                if alt_reads is not None and depth is not None and depth > 0:
                    pileup = ReadCounts(alt_reads, depth, READ_SOURCE_PILEUP)
            info_text = parts[columns["info"]] if len(parts) > columns["info"] else ""
            estimate = mutect2_tumor_counts(info_text) if "AS_SB_TABLE=" in info_text else None
            is_snv = len(ref) == 1 and len(alt) == 1
            if is_snv and pileup is not None and estimate is not None:
                vaf_diffs.append(estimate[0] / estimate[1] - pileup.alt / pileup.depth)
                normal_values = (
                    parts[columns["normal"]].split(":") if len(parts) > columns["normal"] else []
                )
                if len(keys) == len(normal_values) and "TD" in keys:
                    normal_depth = parse_float(normal_values[keys.index("TD")])
                    if normal_depth:
                        normal_ratios.append(estimate[2] / normal_depth)
            if not any(start - 60 <= pos <= end + 60 for start, end in regions.get(chrom, [])):
                continue
            tally["panel_rows"] += 1
            if pileup is not None:
                evidence = pileup
                tally["panel_pileup"] += 1
            elif estimate is not None:
                evidence = ReadCounts(estimate[0], estimate[1], READ_SOURCE_MUTECT2)
                tally["panel_estimate"] += 1
            else:
                tally["panel_none"] += 1
                continue
            counts[maf_style_variant_key(chrom, pos, ref, alt)] = evidence
    vaf_diffs.sort()
    normal_ratios.sort()
    validation = {
        "variant_rows": tally["rows"],
        "panel_gene_rows": tally["panel_rows"],
        "panel_gene_rows_pileup_counts": tally["panel_pileup"],
        "panel_gene_rows_mutect2_estimate": tally["panel_estimate"],
        "panel_gene_rows_no_counts": tally["panel_none"],
        "SNVs_with_pileup_and_estimate": len(vaf_diffs),
        "estimate_minus_pileup_VAF_median": _quantile(vaf_diffs, 0.5),
        "estimate_minus_pileup_VAF_p05": _quantile(vaf_diffs, 0.05),
        "estimate_minus_pileup_VAF_p95": _quantile(vaf_diffs, 0.95),
        "estimate_minus_pileup_VAF_median_abs": _quantile(sorted(abs(x) for x in vaf_diffs), 0.5),
        "estimated_over_pileup_normal_depth_median": _quantile(normal_ratios, 0.5),
    }
    return counts, validation


def find_read_count_file(sample: str, files: Sequence[Path]) -> Optional[Path]:
    """<sample>_VAF.vcf (exact name) or, failing that, the usual name matching."""
    exact = [
        path for path in files
        if path.name in {f"{sample}_VAF.vcf", f"{sample}_VAF.vcf.gz"}
    ]
    if len(exact) == 1:
        return exact[0]
    return find_sample_file(sample, files)


def lookup_read_counts(
    read_counts: Mapping[Tuple[str, int, str, str], ReadCounts],
    hit: MutationHit,
) -> Optional[ReadCounts]:
    ref, alt = str(hit.ref).upper(), str(hit.alt).upper()
    found = read_counts.get((norm_chrom(hit.chrom), int(hit.pos), ref, alt))
    if found is None and len(ref) == len(alt) > 1 and "-" not in ref + alt:
        # Multi-nucleotide variant written as single-base rows: first base.
        first = read_counts.get((norm_chrom(hit.chrom), int(hit.pos), ref[0], alt[0]))
        if first is not None:
            found = ReadCounts(first.alt, first.depth, first.source + "_FIRST_BASE_OF_MNV")
    return found


def binomial_cdf(successes: int, trials: int, probability: float) -> float:
    """P(X <= successes) for X ~ Binomial(trials, probability)."""
    if trials <= 0:
        return 1.0
    if successes < 0:
        return 0.0
    if successes >= trials:
        return 1.0
    if probability <= 0.0:
        return 1.0
    if probability >= 1.0:
        return 0.0
    log_p, log_q = math.log(probability), math.log1p(-probability)
    total = 0.0
    for k in range(0, successes + 1):
        total += math.exp(
            math.lgamma(trials + 1) - math.lgamma(k + 1) - math.lgamma(trials - k + 1)
            + k * log_p + (trials - k) * log_q
        )
    return min(1.0, total)


def classify_retained_allele(
    state: str,
    major: Optional[float],
    minor: Optional[float],
    reads: Optional[ReadCounts],
    purity: Optional[float],
    normal_copies: int,
) -> Tuple[Optional[float], str]:
    """(mutation multiplicity, retained-allele class) of one somatic variant.

    multiplicity = VAF * (purity * total_CN + normal_copies * (1 - purity)) / purity
    (copies per tumour cell carrying the variant; total_CN = nMajor + nMinor at
    the variant).

    The class is evaluated where one parental allele is left (state LOH, or
    the single X of a male patient): are the reads compatible with the variant
    on every retained copy (nMajor copies)?
        CONFIRMED_ALL_RETAINED_COPIES     alt reads not significantly below
            the count expected for nMajor mutant copies (one-sided binomial,
            P >= RETAINED_ALLELE_ALPHA) and multiplicity >= nMajor - 0.5
        READS_DO_NOT_DISCRIMINATE         compatible with nMajor copies but
            multiplicity < nMajor - 0.5 (depth too low to tell)
        NOT_ALL_RETAINED_COPIES           significantly below nMajor copies,
            compatible with one copy: wild-type copies of the retained allele
            remain (e.g. the mutation followed the copy gain)
        SUBCLONAL                         significantly below one copy
    Counts estimated from the Mutect2 summary fields are used one-sidedly: they
    can confirm, otherwise the class is NOT_CONFIRMED_ESTIMATED_COUNTS.
    Not evaluable: NOT_IN_LOH, NO_READ_COUNTS, LOW_DEPTH, NO_PURITY,
    LOCUS_CN_UNRESOLVED.
    """
    if reads is None:
        return None, "NO_READ_COUNTS"
    single_allele = state in {"LOH", "X_MALE_SINGLE_ALLELE"}
    if state == "UNRESOLVED" or (single_allele and (major is None or minor is None)):
        return None, "LOCUS_CN_UNRESOLVED"
    multiplicity: Optional[float] = None
    denominator = 0.0
    if major is not None and minor is not None and purity is not None and purity > 0:
        denominator = purity * (major + minor) + normal_copies * (1.0 - purity)
        if reads.depth > 0 and denominator > 0:
            multiplicity = (reads.alt / reads.depth) * denominator / purity
    if not single_allele or major is None or major <= 0:
        return multiplicity, "NOT_IN_LOH"
    if purity is None:
        return None, "NO_PURITY"
    if multiplicity is None:
        return None, "LOW_DEPTH"
    if reads.depth < RETAINED_ALLELE_MIN_DEPTH:
        return multiplicity, "LOW_DEPTH"
    alt_reads, depth = int(round(reads.alt)), int(round(reads.depth))
    expected_all = min(purity * major / denominator, RETAINED_ALLELE_MAX_EXPECTED_VAF)
    expected_one = min(purity * 1.0 / denominator, RETAINED_ALLELE_MAX_EXPECTED_VAF)
    fits_all = binomial_cdf(alt_reads, depth, expected_all) >= RETAINED_ALLELE_ALPHA
    if fits_all and multiplicity >= major - 0.5:
        return multiplicity, "CONFIRMED_ALL_RETAINED_COPIES"
    if reads.source.startswith(READ_SOURCE_MUTECT2):
        return multiplicity, "NOT_CONFIRMED_ESTIMATED_COUNTS"
    if fits_all:
        return multiplicity, "READS_DO_NOT_DISCRIMINATE"
    if binomial_cdf(alt_reads, depth, expected_one) < RETAINED_ALLELE_ALPHA:
        return multiplicity, "SUBCLONAL"
    return multiplicity, "NOT_ALL_RETAINED_COPIES"


def annotate_locus_evidence(
    hits: Sequence[object],
    segments: Mapping[str, List[Segment]],
    model: GeneModel,
    cn_context: Optional[SampleCNContext],
    read_counts: Optional[Mapping[Tuple[str, int, str, str], ReadCounts]],
) -> None:
    """Attach copy number and read evidence to MutationHit / GermlineHit
    objects. Germline hits get the copy-number state only."""
    x_male = bool(
        is_x_linked_model(model) and cn_context is not None and cn_context.sex == "Male"
    )
    normal_copies = 1 if x_male else 2
    purity = cn_context.purity if cn_context is not None else None
    for hit in hits:
        major, minor, state = locus_cn_state(segments, hit.chrom, hit.pos)  # type: ignore[attr-defined]
        if x_male and state == "LOH":
            state = "X_MALE_SINGLE_ALLELE"
        key = f"{hit.chrom}:{hit.pos}:{hit.ref}>{hit.alt}"  # type: ignore[attr-defined]
        evidence = LocusEvidence(key=key, major=major, minor=minor, state=state, purity=purity)
        if isinstance(hit, MutationHit):
            evidence.reads = lookup_read_counts(read_counts, hit) if read_counts is not None else None
            evidence.multiplicity, evidence.retained = classify_retained_allele(
                state, major, minor, evidence.reads, purity, normal_copies
            )
        else:
            evidence.retained = "GERMLINE_NOT_EVALUATED"
        hit.evidence = evidence  # type: ignore[attr-defined]


# =============================================================================
# MAF
# =============================================================================

def protein_residue(protein_change: str) -> Optional[int]:
    match = re.search(r"(?:P\.)?[A-Z*]+(\d+)", str(protein_change).upper())
    return int(match.group(1)) if match else None


def is_cluster_hit(driver: DriverInfo, pos: int, protein_on_driver_transcript: str) -> Tuple[bool, str]:
    for start, end in driver.clusters_2d:
        if start <= pos <= end:
            return True, "INTOGEN_2D"
    residue = protein_residue(protein_on_driver_transcript)
    if residue is not None and residue in driver.clusters_3d:
        return True, "INTOGEN_3D"
    return False, ""


def protein_for_driver_transcript(
    row: pd.Series,
    driver: DriverInfo,
    transcript_col: Optional[str],
    protein_col: Optional[str],
    all_effects_col: Optional[str],
) -> str:
    """Return HGVSp only when it can be tied to the IntOGen transcript.

    IntOGen 3D cluster residue numbering is transcript-specific. A vcf2maf MAF
    may use a RefSeq transcript even when IntOGen reports an ENST transcript.
    In that case, using the visible HGVSp residue for a 3D-cluster match is not
    safe. The genomic 2D-cluster rule remains available regardless.
    """
    target = strip_version(driver.transcript)
    if not target:
        return ""

    if transcript_col is not None:
        observed = strip_version(row.get(transcript_col, ""))
        if observed == target:
            return str(row.get(protein_col, "")).strip() if protein_col else ""

    if all_effects_col is not None:
        text = str(row.get(all_effects_col, "") or "")
        for entry in text.split(";"):
            if target not in entry:
                continue
            tokens = [token.strip() for token in entry.split(",")]
            for token in tokens:
                if re.match(r"^p\.", token, flags=re.I):
                    return token
    return ""


def preferred_transcript_effect(
    row: pd.Series,
    driver: DriverInfo,
    model: Optional[GeneModel],
    transcript_col: Optional[str],
    protein_col: Optional[str],
    consequence_col: Optional[str],
    all_effects_col: Optional[str],
) -> Tuple[Set[str], str, str]:
    """Return consequences/HGVSp tied to the exact preferred transcript.

    vcf2maf files in this project commonly select an NM_ transcript while the
    driver table specifies ENST.  The supplied GTF provides the safe bridge:
    a CCDS identifier attached to the exact preferred ENST.  We accept an
    ``all_effects`` entry only when its transcript token is either that ENST or
    one of those exact CCDS aliases; an arbitrary RefSeq consequence is not
    silently transferred to the preferred transcript.
    """
    preferred = strip_version(driver.transcript)
    if not preferred or model is None or not model.resolved:
        return set(), "", ""

    aliases = {strip_version(x) for x in model.annotation_transcripts if x} | PREFERRED_TRANSCRIPT_ALIASES.get(driver.gene, set())
    targets = {preferred} | aliases

    def effect_tokens(value: object) -> Set[str]:
        text = str(value or "").strip()
        if text.upper() in {"", ".", "NAN", "NONE"}:
            return set()
        return {x.strip() for x in text.split("&") if x.strip()}

    def source_for(identifier: str) -> str:
        return "PREFERRED_ENST" if identifier == preferred else "PREFERRED_CCDS_ALIAS"

    if transcript_col is not None:
        observed = strip_version(row.get(transcript_col, ""))
        if observed in targets:
            protein = str(row.get(protein_col, "") or "").strip() if protein_col else ""
            return (
                effect_tokens(row.get(consequence_col, "")) if consequence_col else set(),
                "" if protein.upper() == "NAN" else protein,
                source_for(observed),
            )

    if all_effects_col is not None:
        text = str(row.get(all_effects_col, "") or "")
        for entry in text.split(";"):
            tokens = [token.strip() for token in entry.split(",")]
            if len(tokens) < 4:
                continue
            observed = strip_version(tokens[3])
            if observed not in targets:
                continue
            protein = tokens[2] if len(tokens) > 2 else ""
            return effect_tokens(tokens[1]), protein, source_for(observed)

    return set(), "", ""


def preferred_canonical_splice_consequences(
    model: Optional[GeneModel],
    chrom: str,
    start: int,
    end: int,
) -> Set[str]:
    """Infer donor/acceptor identity for the two intronic bases at each junction."""
    if model is None or not model.resolved or norm_chrom(chrom) != model.chrom:
        return set()
    lo, hi = sorted((int(start), int(end)))
    exons = sorted(model.exons, key=lambda x: x.start)
    hits: Set[str] = set()
    for left, right in zip(exons, exons[1:]):
        # Adjacent/overlapping exon records do not define an intron.
        if right.start <= left.end + 1:
            continue
        # Do not promote a splice change confined to untranslated-only exons
        # into a truncating TSG hit. At least one exon flanking this junction
        # must contain preferred-transcript CDS.
        flanks_coding_exon = any(
            cds.overlap_bp(left.start, left.end) > 0
            or cds.overlap_bp(right.start, right.end) > 0
            for cds in model.cds
        )
        if not flanks_coding_exon:
            continue
        left_window = (left.end + 1, min(left.end + 2, right.start - 1))
        right_window = (max(right.start - 2, left.end + 1), right.start - 1)
        left_kind = "splice_donor_variant" if model.strand != "-" else "splice_acceptor_variant"
        right_kind = "splice_acceptor_variant" if model.strand != "-" else "splice_donor_variant"
        if left_window[0] <= left_window[1] and max(lo, left_window[0]) <= min(hi, left_window[1]):
            hits.add(left_kind)
        if right_window[0] <= right_window[1] and max(lo, right_window[0]) <= min(hi, right_window[1]):
            hits.add(right_kind)
    return hits


def is_geometrically_proven_preferred_frameshift(
    model: Optional[GeneModel],
    chrom: str,
    start: int,
    end: int,
    ref: str,
    alt: str,
) -> bool:
    """Prove a CDS-overlapping frameshift from allele lengths, without isoform transfer."""
    if model is None or interval_cds_overlap_bp(model, chrom, start, end) == 0:
        return False

    def allele_length(value: str) -> int:
        text = str(value or "").upper()
        if text in {"", ".", "-", "NAN", "NONE"}:
            return 0
        return len(re.sub(r"[^ACGTN]", "", text))

    delta = abs(allele_length(ref) - allele_length(alt))
    return delta > 0 and delta % 3 != 0


def known_genomic_variant_hit(
    known: Mapping[str, Set[Tuple]],
    effect: str,
    gene: str,
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
) -> bool:
    return (
        gene,
        norm_chrom(chrom),
        pos,
        ref.upper(),
        alt.upper(),
    ) in known[f"{effect}_genomic"]


def known_protein_variant_hit(
    known: Mapping[str, Set[Tuple]],
    effect: str,
    gene: str,
    protein: str,
) -> bool:
    return (gene, normalize_protein_change(protein)) in known[f"{effect}_protein"]


def protein_for_hotspot_transcript(
    row: pd.Series,
    gene: str,
    hotspots: HotspotData,
    transcript_col: Optional[str],
    protein_col: Optional[str],
    all_effects_col: Optional[str],
) -> Tuple[str, str]:
    """Resolve HGVSp for Cancer Hotspots v2 without conflating transcript isoforms.

    An explicit Cancer Hotspots Ensembl transcript match remains the preferred
    path.  When the MAF reports a protein-coding RefSeq transcript (NM_*) and
    Cancer Hotspots reports only Ensembl transcripts (ENST*), allow the visible
    MAF protein change through as a namespace bridge.  This bridge does not make
    the alteration a hotspot by itself: ``cancer_hotspot_hit`` still requires
    the exact gene/reference-AA/residue/alternate-AA tuple for missense variants,
    or the existing in-frame-indel residue rule.
    """
    targets = {strip_version(tx) for tx in hotspots.transcripts.get(gene, set()) if tx}
    if not targets:
        return "", ""
    observed = ""
    if transcript_col is not None:
        observed = strip_version(row.get(transcript_col, ""))
        if observed in targets:
            protein = str(row.get(protein_col, "")).strip() if protein_col else ""
            return protein, "CANCER_HOTSPOTS_TRANSCRIPT_MATCH"
    if all_effects_col is not None:
        text = str(row.get(all_effects_col, "") or "")
        for entry in text.split(";"):
            if not any(target in entry for target in targets):
                continue
            for token in (piece.strip() for piece in entry.split(",")):
                if re.match(r"^p\.", token, flags=re.I):
                    return token, "CANCER_HOTSPOTS_TRANSCRIPT_MATCH"

    protein = str(row.get(protein_col, "")).strip() if protein_col else ""
    refseq_maf = observed.upper().startswith("NM_")
    ensembl_hotspots = all(tx.upper().startswith("ENST") for tx in targets)
    protein_is_usable = (
        parse_protein_substitution(protein) is not None
        or protein_residue(protein) is not None
    )
    if refseq_maf and ensembl_hotspots and protein_is_usable:
        return protein, "CANCER_HOTSPOTS_REFSEQ_ENSEMBL_BRIDGE"
    return "", ""


def known_variant_hit(
    known: Mapping[str, Set[Tuple]],
    effect: str,
    gene: str,
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    protein: str,
) -> bool:
    genomic = (gene, norm_chrom(chrom), pos, ref.upper(), alt.upper())
    protein_key = (gene, normalize_protein_change(protein))
    return genomic in known[f"{effect}_genomic"] or protein_key in known[f"{effect}_protein"]


def protein_altering_effect(
    kind: Optional[str],
    detail: str,
    preferred_effects: Set[str],
    preferred_cds_overlap: bool,
    geometric_splice: Set[str],
) -> Tuple[Optional[str], bool]:
    """Highest-priority protein-altering consequence on the preferred transcript.

    Returns (effect, from_preferred_annotation). Splice consequences count only
    at a canonical +/-1-2 junction base; coding consequences require preferred
    CDS overlap (stop_lost excepted, as the stop codon is outside GTF CDS).
    Qualifying calls proven geometrically without a preferred-transcript
    consequence fall back to the consequence implied by their detail.
    """
    splice = {"splice_acceptor_variant", "splice_donor_variant"}
    eligible = set()
    for effect in preferred_effects & set(PROTEIN_ALTERING_PRIORITY):
        if effect in splice:
            if effect in geometric_splice:
                eligible.add(effect)
        elif effect == "stop_lost" or preferred_cds_overlap:
            eligible.add(effect)
    for effect in PROTEIN_ALTERING_PRIORITY:
        if effect in eligible:
            return effect, True
    if kind:
        for prefix, effect in (
            ("FRAMESHIFT", "frameshift_variant"),
            ("SPLICE_ACCEPTOR", "splice_acceptor_variant"),
            ("SPLICE_DONOR", "splice_donor_variant"),
            ("STOP_GAINED", "stop_gained"),
        ):
            if detail.startswith(prefix):
                return effect, False
    return None, False


def load_maf_hits(
    path: Path,
    drivers: Mapping[str, DriverInfo],
    models: Mapping[str, GeneModel],
    known: Mapping[str, Set[Tuple]],
    hotspots: HotspotData,
    expected_sample: Optional[str] = None,
    protein_altering: Optional[Dict[str, List[MutationHit]]] = None,
) -> Tuple[Dict[str, List[MutationHit]], Dict[str, List[str]]]:
    """Qualifying mutations and HLA observations from one MAF.

    If ``protein_altering`` is given, it is filled (per TSG) with every
    protein-altering somatic mutation on the preferred transcript (kind
    TRUNCATING / MISSENSE / INFRAME) and with non-silent coding variants lacking
    such a consequence (kind NOT_ON_PREFERRED_TRANSCRIPT). Qualifying calls are
    unaffected.
    """
    df = pd.read_csv(path, sep="\t", comment="#", compression="infer", dtype=str, low_memory=False)
    gene_col = find_column(df, ["Hugo_Symbol", "SYMBOL", "gene"])
    class_col = find_column(df, ["Variant_Classification", "Consequence"])
    chrom_col = find_column(df, ["Chromosome", "CHROM", "chr"])
    pos_col = find_column(df, ["Start_Position", "POS", "position"])
    end_col = find_column(df, ["End_Position", "END", "end"], required=False)
    ref_col = find_column(df, ["Reference_Allele", "REF"], required=False)
    alt_col = find_column(df, ["Tumor_Seq_Allele2", "ALT", "Tumor_Allele"], required=False)
    protein_col = find_column(df, ["HGVSp_Short", "HGVSp", "Protein_Change"], required=False)
    consequence_col = find_column(df, ["Consequence", "VEP_Consequence"], required=False)
    filter_col = find_column(df, ["FILTER", "Filter"], required=False)
    transcript_col = find_column(df, ["Transcript_ID", "Feature", "transcript_id"], required=False)
    all_effects_col = find_column(df, ["all_effects", "All_Effects"], required=False)
    tumor_sample_col = find_column(
        df,
        ["Tumor_Sample_Barcode", "Tumour_Sample_Barcode", "sample", "sample_id"],
        required=False,
    )
    mutation_status_col = find_column(df, ["Mutation_Status", "mutation_status"], required=False)

    if expected_sample is not None and tumor_sample_col is not None:
        observed_samples = [str(x) for x in df[tumor_sample_col].dropna().unique()]
        matched = match_name(expected_sample, observed_samples, prefer_role="tumor")
        if matched is None:
            raise ValueError(
                f"MAF tumour barcode does not match {expected_sample}; "
                f"observed: {observed_samples[:10]}"
            )
        df = df[df[tumor_sample_col].astype(str) == matched].copy()

    qualifying: Dict[str, List[MutationHit]] = defaultdict(list)
    hla_observed: Dict[str, List[str]] = defaultdict(list)

    for _, row in df.iterrows():
        if mutation_status_col is not None:
            mutation_status = str(row[mutation_status_col]).strip().upper()
            if mutation_status not in {"", ".", "NAN", "NONE", "SOMATIC"}:
                continue
        gene = str(row[gene_col]).strip().upper()
        if gene not in PANEL_GENES:
            continue
        if filter_col:
            filter_value = str(row[filter_col]).strip().upper()
            if filter_value not in {"", ".", "PASS", "NAN", "NONE"}:
                continue
        pos = parse_int(row[pos_col])
        if pos is None:
            continue
        end = parse_int(row[end_col]) if end_col else pos
        if end is None:
            end = pos
        chrom = norm_chrom(row[chrom_col])
        classification = str(row[class_col]).strip()
        class_upper = classification.upper()
        ref = str(row[ref_col]).upper() if ref_col else "."
        alt = str(row[alt_col]).upper() if alt_col else "."
        protein = str(row[protein_col]).strip() if protein_col else ""
        maf_transcript = str(row[transcript_col]).strip() if transcript_col else ""
        consequence = str(row[consequence_col]).strip() if consequence_col else ""
        hotspot_protein, hotspot_transcript_source = protein_for_hotspot_transcript(
            row,
            gene,
            hotspots,
            transcript_col,
            protein_col,
            all_effects_col,
        )

        if gene in HLA_GENES:
            if class_upper not in {"SILENT", "INTRON", "3'UTR", "5'UTR", "IGR"}:
                hla_observed[gene].append(f"{classification}:{protein or '.'}@{chrom}:{pos}")
            continue

        if gene in TSG_GENES:
            kind = None
            detail = ""
            model = models.get(gene)
            preferred_effects, preferred_protein, preferred_source = preferred_transcript_effect(
                row,
                drivers[gene],
                model,
                transcript_col,
                protein_col,
                consequence_col,
                all_effects_col,
            )
            preferred_cds_overlap = (
                model is not None
                and interval_cds_overlap_bp(model, chrom, pos, end) > 0
            )

            preferred_ptv = preferred_effects & {"stop_gained", "frameshift_variant"}
            preferred_splice = preferred_effects & {
                "splice_acceptor_variant",
                "splice_donor_variant",
            }
            geometric_splice = preferred_canonical_splice_consequences(
                model, chrom, pos, end
            )
            preferred_driver_coding = preferred_effects & {
                "missense_variant",
                "inframe_insertion",
                "inframe_deletion",
                "protein_altering_variant",
            }

            if preferred_ptv and preferred_cds_overlap:
                kind = "PTV"
                effect = sorted(preferred_ptv)[0]
                detail = f"{effect.upper()}_{preferred_source}"
            elif (
                class_upper in {"FRAME_SHIFT_DEL", "FRAME_SHIFT_INS"}
                and is_geometrically_proven_preferred_frameshift(
                    model, chrom, pos, end, ref, alt
                )
            ):
                # A non-three-base indel shifts every coding frame it cuts, so
                # this remains provable even when vcf2maf selected only NM_.
                kind = "PTV"
                detail = "FRAMESHIFT_PREFERRED_CDS_ALLELE_LENGTH_PROOF"
            elif preferred_splice & geometric_splice:
                kind = "PTV"
                effect = sorted(preferred_splice & geometric_splice)[0]
                detail = f"{effect.upper()}_{preferred_source}"
            elif class_upper in TSG_SPLICE_MAF_CLASSES:
                row_splice = {
                    x for x in consequence.split("&")
                    if x in {"splice_acceptor_variant", "splice_donor_variant"}
                }
                matched_splice = row_splice & geometric_splice
                if matched_splice:
                    kind = "PTV"
                    effect = sorted(matched_splice)[0]
                    detail = f"{effect.upper()}_PREFERRED_JUNCTION_GEOMETRIC_PROOF"
            elif preferred_driver_coding and preferred_cds_overlap:
                genomic_known = known_genomic_variant_hit(
                    known, "tsg_driver", gene, chrom, pos, ref, alt
                )
                protein_known = bool(preferred_protein) and known_protein_variant_hit(
                    known, "tsg_driver", gene, preferred_protein
                )
                cluster_2d = any(
                    start <= pos <= cluster_end
                    for start, cluster_end in drivers[gene].clusters_2d
                )
                residue = protein_residue(preferred_protein)
                cluster_3d = (
                    residue is not None
                    and residue in drivers[gene].clusters_3d
                )
                domain_range = TSG_DOMAIN_MISSENSE_RANGES.get(gene)
                in_domain = (
                    domain_range is not None
                    and residue is not None
                    and domain_range[0] <= residue <= domain_range[1]
                )
                if genomic_known:
                    kind, detail = "DRIVER_MUTATION", f"CURATED_EXACT_GENOMIC_{preferred_source}"
                elif protein_known:
                    kind, detail = "DRIVER_MUTATION", f"CURATED_EXACT_PROTEIN_{preferred_source}"
                elif cluster_2d:
                    kind, detail = "DRIVER_MUTATION", f"INTOGEN_2D_{preferred_source}"
                elif cluster_3d:
                    kind, detail = "DRIVER_MUTATION", f"INTOGEN_3D_{preferred_source}"
                elif in_domain:
                    kind, detail = (
                        "DRIVER_MUTATION",
                        f"DOMAIN_{domain_range[0]}_{domain_range[1]}_{preferred_source}",
                    )
            if kind:
                reported_tsg_protein = preferred_protein or protein
                if str(reported_tsg_protein).strip().upper() in {"", ".", "NAN", "NONE"}:
                    reported_tsg_protein = ""
                qualifying[gene].append(
                    MutationHit(
                        gene,
                        chrom,
                        pos,
                        ref,
                        alt,
                        classification,
                        reported_tsg_protein,
                        kind,
                        detail,
                        transcript=(model.transcript if model is not None else ""),
                    )
                )

            if protein_altering is not None:
                pa_effect, pa_from_annotation = protein_altering_effect(
                    kind,
                    detail,
                    preferred_effects,
                    preferred_cds_overlap,
                    geometric_splice,
                )
                if kind and pa_effect is None:
                    raise AssertionError(
                        f"{gene} qualifying mutation {chrom}:{pos}:{ref}>{alt} "
                        f"({detail}) has no protein-altering consequence"
                    )
                pa_protein = preferred_protein or protein
                if str(pa_protein).strip().upper() in {"", ".", "NAN", "NONE"}:
                    pa_protein = ""
                if pa_effect is not None:
                    pa_source = preferred_source if pa_from_annotation else "GEOMETRIC_PROOF"
                    protein_altering[gene].append(
                        MutationHit(
                            gene,
                            chrom,
                            pos,
                            ref,
                            alt,
                            classification,
                            pa_protein,
                            PROTEIN_ALTERING_CATEGORY[pa_effect],
                            f"{pa_effect.upper()}_{pa_source}",
                            transcript=(model.transcript if model is not None else ""),
                        )
                    )
                elif class_upper in NON_SILENT_CODING_MAF_CLASSES:
                    protein_altering[gene].append(
                        MutationHit(
                            gene,
                            chrom,
                            pos,
                            ref,
                            alt,
                            classification,
                            pa_protein,
                            "NOT_ON_PREFERRED_TRANSCRIPT",
                            f"MAF_TRANSCRIPT_{maf_transcript or 'NA'}",
                            transcript=(model.transcript if model is not None else ""),
                        )
                    )

        elif gene in ONCOGENE_GENES:
            if class_upper not in MISSENSE_CLASSES | INFRAME_CLASSES:
                continue
            known_hit = known_variant_hit(known, "activating", gene, chrom, pos, ref, alt, protein)
            hotspot_hit, hotspot_source = cancer_hotspot_hit(
                hotspots,
                gene,
                hotspot_protein,
                class_upper,
            )
            if (
                hotspot_hit
                and hotspot_transcript_source == "CANCER_HOTSPOTS_REFSEQ_ENSEMBL_BRIDGE"
            ):
                hotspot_source += "_REFSEQ_ENSEMBL_BRIDGE"
            if known_hit or hotspot_hit:
                kind = "ACTIVATING_MUTATION" if class_upper in MISSENSE_CLASSES else "ACTIVATING_INFRAME_INDEL"
                detail = "CURATED_EXACT" if known_hit else hotspot_source
                reported_protein = hotspot_protein if hotspot_hit else protein
                qualifying[gene].append(
                    MutationHit(
                        gene, chrom, pos, ref, alt, classification, reported_protein, kind, detail,
                        transcript=maf_transcript,
                    )
                )

    return qualifying, hla_observed


# =============================================================================
# DELLY
# =============================================================================

def record_is_pass(record: pysam.VariantRecord) -> bool:
    filters = list(record.filter.keys())
    return not filters or filters == ["PASS"]


def format_filter_is_pass(call: object) -> bool:
    """Accept absent FORMAT/FT or an explicit PASS value."""
    try:
        value = call.get("FT")
    except Exception:
        return True
    if value is None:
        return True
    if isinstance(value, (tuple, list)):
        tokens = [str(x).upper() for x in value if x not in {None, "", "."}]
    else:
        tokens = [x for x in re.split(r"[;,]", str(value).upper()) if x not in {"", "."}]
    return not tokens or all(token == "PASS" for token in tokens)


def tumor_call_has_alt(call: object) -> Tuple[bool, str]:
    """Require the selected DELLY tumour sample—not a PON normal—to carry ALT."""
    try:
        gt = call.get("GT")
    except Exception:
        gt = None
    if gt is not None and any(allele is not None for allele in gt):
        has_alt = any(allele is not None and allele > 0 for allele in gt)
        gt_text = "/".join("." if allele is None else str(allele) for allele in gt)
        support_parts = [f"GT={gt_text}"]
        for key in ("DV", "RV", "DR", "RR"):
            try:
                value = call.get(key)
            except Exception:
                value = None
            if value is not None:
                support_parts.append(f"{key}={value}")
        return has_alt, ",".join(support_parts)

    # Fallback for unusual DELLY outputs with missing GT. Require direct variant
    # support in the tumour sample rather than assuming every site in the BCF
    # belongs to the tumour merely because the file is named for that sample.
    variant_support = 0.0
    support_parts = ["GT=missing"]
    for key in ("DV", "RV"):
        try:
            value = parse_float(call.get(key))
        except Exception:
            value = None
        if value is not None:
            variant_support += value
            support_parts.append(f"{key}={value:g}")
    return variant_support > 0, ",".join(support_parts)


def parse_bnd_partner(record: pysam.VariantRecord) -> Tuple[str, int]:
    """Second breakend of a DELLY record.

    Translocations (SVTYPE=BND): the partner is CHR2:POS2. END of a BND record
    is POS + 1 on the first chromosome and is not the partner position.
    Other SV types (DEL, DUP, INV, INS): the second breakend is END on the
    same chromosome.
    """
    chrom2 = record.info.get("CHR2")
    svtype = str(record.info.get("SVTYPE", "")).upper()
    alt_text = ",".join(str(x) for x in record.alts or [])
    if svtype == "BND":
        try:
            pos2 = record.info.get("POS2")
        except (KeyError, ValueError):
            pos2 = None
        if isinstance(pos2, (tuple, list)):
            pos2 = pos2[0] if pos2 else None
        if chrom2 is not None and pos2 is not None:
            return norm_chrom(chrom2), int(pos2)
        match = re.search(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]", alt_text)
        if match:
            return norm_chrom(match.group(1)), int(match.group(2))
        raise ValueError(
            f"BND record {record.chrom}:{record.pos} {record.id}: partner position not found (no POS2, no breakend ALT)"
        )
    # In pysam, END is represented by record.stop and may be a reserved INFO
    # attribute, so do not access record.info["END"] directly.
    end = int(record.stop) if record.stop is not None else None
    if end is not None:
        return norm_chrom(chrom2 or record.chrom), end
    match = re.search(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]", alt_text)
    if match:
        return norm_chrom(match.group(1)), int(match.group(2))
    return norm_chrom(chrom2 or record.chrom), int(record.pos)


def panel_genes_with_cds_point(models: Mapping[str, GeneModel], chrom: str, pos: int) -> List[str]:
    """Return genes whose resolved preferred-transcript CDS contains the point."""
    chrom = norm_chrom(chrom)
    found = []
    for gene, model in models.items():
        if not model.resolved or model.chrom != chrom:
            continue
        if any(interval.contains(pos) for interval in model.cds):
            found.append(gene)
    return found


def point_region(model: GeneModel, chrom: str, pos: int) -> str:
    chrom = norm_chrom(chrom)
    if not model.resolved or model.chrom != chrom or not model.span.contains(pos):
        return "OUTSIDE"
    if any(interval.contains(pos) for interval in model.cds):
        return "CDS"
    if any(interval.contains(pos) for interval in model.exons):
        return "EXON_NONCODING"
    coding_start = min(interval.start for interval in model.cds)
    coding_end = max(interval.end for interval in model.cds)
    if coding_start <= pos <= coding_end:
        return "INTRON_WITHIN_CODING_SPAN"
    return "GENIC_NONCODING"


def interval_cds_overlap_bp(model: GeneModel, chrom: str, start: int, end: int) -> int:
    chrom = norm_chrom(chrom)
    if not model.resolved or model.chrom != chrom:
        return 0
    lo, hi = sorted((int(start), int(end)))
    intervals = [
        Interval(chrom, max(lo, cds.start), min(hi, cds.end))
        for cds in model.cds
        if max(lo, cds.start) <= min(hi, cds.end)
    ]
    return sum(x.end - x.start + 1 for x in merge_intervals(intervals))


def cds_frame_at_point(model: GeneModel, pos: int) -> Optional[int]:
    """Approximate coding frame immediately before a CDS breakpoint."""
    if not model.resolved or point_region(model, model.chrom, pos) != "CDS":
        return None
    ordered = sorted(model.cds, key=lambda x: x.start, reverse=model.strand == "-")
    offset = 0
    for cds in ordered:
        if cds.contains(pos):
            offset += (pos - cds.start) if model.strand != "-" else (cds.end - pos)
            return offset % 3
        offset += cds.end - cds.start + 1
    return None


def fusion_orientation_compatible(ct: str, strand1: str, strand2: str) -> bool:
    """DELLY/Sansa strand/CT compatibility for a fusion candidate."""
    ct = str(ct or "").lower()
    if strand1 not in {"+", "-"} or strand2 not in {"+", "-"}:
        return False
    if strand1 == strand2:
        return ct in {"3to5", "5to3"}
    return ct in {"3to3", "5to5"}


def frame_compatibility(model1: GeneModel, pos1: int, model2: GeneModel, pos2: int) -> str:
    frame1 = cds_frame_at_point(model1, pos1)
    frame2 = cds_frame_at_point(model2, pos2)
    if frame1 is None or frame2 is None:
        return "UNRESOLVED"
    return "IN_FRAME" if frame1 == frame2 else "OUT_OF_FRAME"


def classify_panel_sv_consequence(
    gene: str,
    model: GeneModel,
    event_chrom: str,
    event_pos: int,
    mate_chrom: str,
    mate_pos: int,
    svtype: str,
    ct: str,
    partner: str,
    partner_model: Optional[GeneModel],
    partner_strand: str = ".",
    partner_region: str = "UNRESOLVED",
) -> Tuple[str, bool, str, str]:
    """Return kind, strict-disruption flag, orientation label, and frame label."""
    region = point_region(model, event_chrom, event_pos)
    interval_overlap = 0
    if norm_chrom(event_chrom) == norm_chrom(mate_chrom) and svtype.upper() in {"DEL", "INV", "DUP"}:
        interval_overlap = interval_cds_overlap_bp(model, event_chrom, event_pos, mate_pos)

    effective_partner_strand = (
        partner_model.strand if partner_model is not None else partner_strand
    )
    orientation_ok = fusion_orientation_compatible(
        ct,
        model.strand,
        effective_partner_strand,
    )
    frame = (
        frame_compatibility(model, event_pos, partner_model, mate_pos)
        if orientation_ok and partner_model is not None
        else "UNRESOLVED"
    )
    orientation = "COMPATIBLE" if orientation_ok else "INCOMPATIBLE_OR_UNRESOLVED"

    if orientation_ok and frame == "IN_FRAME":
        # Retain as a fusion candidate. For a TSG a direct CDS break is still
        # disruptive to the native allele, so strict reflects that consequence.
        strict = region == "CDS"
        return "PREDICTED_IN_FRAME_FUSION_CANDIDATE", strict, orientation, frame

    if orientation_ok and region in {"CDS", "EXON_NONCODING"} and partner_region in {
        "CDS", "EXON_NONCODING", "EXON"
    }:
        # Both breakpoints are exonic and CT is compatible, but the partner's
        # exact transcript phase is unavailable. Retain a fusion candidate;
        # a CDS break still disables the native TSG allele.
        return (
            "PREDICTED_EXONIC_FUSION_CANDIDATE_FRAME_UNRESOLVED",
            region == "CDS",
            orientation,
            "UNRESOLVED",
        )

    if region == "CDS":
        return "CDS_DISRUPTING_SV", True, orientation, frame

    if svtype.upper() == "DEL" and interval_overlap > 0:
        coding_start = min(interval.start for interval in model.cds)
        coding_end = max(interval.end for interval in model.cds)
        deletion_lo, deletion_hi = sorted((int(event_pos), int(mate_pos)))
        if deletion_lo < coding_start and deletion_hi > coding_end:
            # The whole coding span is deleted from one allele: a copy loss,
            # captured by ASCAT as LOH or homozygous deletion, not a separate
            # coding disruption of a retained allele.
            return "WHOLE_CDS_DELETION", False, orientation, frame
        return "CDS_DELETING_SV", True, orientation, frame

    if svtype.upper() == "INV" and interval_overlap > 0:
        coding_start = min(interval.start for interval in model.cds)
        coding_end = max(interval.end for interval in model.cds)
        inversion_lo, inversion_hi = sorted((int(event_pos), int(mate_pos)))
        if inversion_lo < coding_start and inversion_hi > coding_end:
            # Both breakends lie outside the coding span: the whole gene is
            # inverted intact, which does not disrupt the coding sequence.
            return "WHOLE_CDS_INVERSION_INTACT", False, orientation, frame
        return "CDS_REORDERING_SV", True, orientation, frame

    if svtype.upper() == "DUP" and interval_overlap > 0:
        # An interval-only duplication cannot be proven disabling from DNA
        # breakpoints and an approximate frame calculation alone. Keep it as a
        # candidate even when the predicted junction is out of frame. A DUP
        # whose breakend directly cuts CDS has already returned as strict above.
        return "CDS_DUPLICATION_SV_CANDIDATE", False, orientation, frame

    if region in {"INTRON_WITHIN_CODING_SPAN", "EXON_NONCODING", "GENIC_NONCODING"}:
        return "GENIC_SV_CONSEQUENCE_UNRESOLVED", False, orientation, frame
    return "INTERGENIC_OR_OUTSIDE_PREFERRED_TRANSCRIPT", False, orientation, frame


def resolve_delly_tumor_sample(
    expected_sample: str,
    header_samples: Sequence[str],
    sample_conversion: Mapping[str, str],
    file_sample_alias: Optional[str] = None,
) -> Tuple[Optional[str], str]:
    """Resolve the tumour column in a DELLY BCF/VCF header.

    DELLY filenames in the TW/NIH cohort use HNC identifiers, while the actual
    tumour sample column can use an NCI identifier such as ``NCI_22_A_tumor``.
    ``sample_conversion`` bridges those namespaces (e.g. HNC3888 -> NCI_22).

    The converted identifier is attempted first when available, followed by the
    original project identifier. ``match_name(..., prefer_role="tumor")`` then
    handles suffixes such as ``_A_tumor``.
    """
    original_core = sample_name_core(expected_sample)
    converted = sample_conversion.get(original_core)

    queries: List[Tuple[str, str]] = []
    if converted:
        queries.append(("CONVERTED", converted))
    if file_sample_alias:
        queries.append(("FILE_STEM", file_sample_alias))
    queries.append(("ORIGINAL", expected_sample))

    for source, query in queries:
        matched = match_name(
            query,
            list(header_samples),
            prefer_role="tumor",
        )
        if matched is not None:
            detail = (
                f"{source}:{expected_sample}"
                + (f"->{converted}" if converted else "")
                + f"->{matched}"
            )
            return matched, detail

    detail = (
        f"original={expected_sample};"
        f"converted={converted if converted else '.'};"
        f"file_stem={file_sample_alias if file_sample_alias else '.'};"
        f"header_examples={list(header_samples)[:10]}"
    )
    return None, detail


def load_delly_hits(
    path: Path,
    expected_sample: str,
    models: Mapping[str, GeneModel],
    all_gene_index: GeneSpanIndex,
    known_fusions: Set[frozenset],
    sample_conversion: Mapping[str, str],
) -> Tuple[Dict[str, List[SVHit]], Dict[str, List[SVHit]]]:
    tsg_breaks: Dict[str, List[SVHit]] = defaultdict(list)
    oncogene_events: Dict[str, List[SVHit]] = defaultdict(list)

    with pysam.VariantFile(str(path)) as vcf:
        tumor_sample, resolution_detail = resolve_delly_tumor_sample(
            expected_sample,
            list(vcf.header.samples),
            sample_conversion,
            file_sample_alias=sample_name_core(path.name),
        )
        if tumor_sample is None:
            raise ValueError(
                f"Could not identify the tumour sample for {expected_sample} in DELLY header; "
                f"{resolution_detail}"
            )
        info(
            f"DELLY tumour sample resolved: file={path.name}; "
            f"{resolution_detail}"
        )
        for record in vcf:
            if not record_is_pass(record):
                continue
            tumor_call = record.samples[tumor_sample]
            if not format_filter_is_pass(tumor_call):
                continue
            tumor_has_alt, tumor_support = tumor_call_has_alt(tumor_call)
            if not tumor_has_alt:
                continue
            chrom1, pos1 = norm_chrom(record.chrom), int(record.pos)
            chrom2, pos2 = parse_bnd_partner(record)
            svtype = str(record.info.get("SVTYPE", "BND"))
            precise = bool(record.info.get("PRECISE", False)) and not bool(record.info.get("IMPRECISE", False))
            strict_precision = precise or not REQUIRE_PRECISE_SV_FOR_STRICT
            ct_value = record.info.get("CT", "")
            if isinstance(ct_value, (tuple, list)):
                ct_value = ct_value[0] if ct_value else ""
            ct = clean_optional_text(ct_value)
            genes1 = all_gene_index.genes_at(chrom1, pos1)
            genes2 = all_gene_index.genes_at(chrom2, pos2)

            # Include direct breakends and, for interval SVs, events whose two
            # breakends flank/delete/reorder preferred-transcript CDS even when
            # neither coordinate itself lies inside the gene.
            affected_panel: Set[str] = {
                gene for gene in set(genes1) | set(genes2) if gene in PANEL_GENES
            }
            if chrom1 == chrom2 and svtype.upper() in {"DEL", "INV", "DUP"}:
                for gene, model in models.items():
                    if interval_cds_overlap_bp(model, chrom1, pos1, pos2) > 0:
                        affected_panel.add(gene)

            for gene in sorted(affected_panel):
                model = models[gene]
                if gene in genes1:
                    event_chrom, event_pos = chrom1, pos1
                    mate_chrom, mate_pos = chrom2, pos2
                    partners = genes2 or ["INTERGENIC"]
                elif gene in genes2:
                    event_chrom, event_pos = chrom2, pos2
                    mate_chrom, mate_pos = chrom1, pos1
                    partners = genes1 or ["INTERGENIC"]
                else:
                    # Interval consequence with both breakends outside the gene.
                    event_chrom, event_pos = chrom1, pos1
                    mate_chrom, mate_pos = chrom2, pos2
                    partners = genes2 or ["INTERGENIC"]

                candidate_partners = [p for p in partners if p != gene] or list(partners)
                partner_infos = []
                for candidate in candidate_partners:
                    candidate_model = models.get(candidate)
                    candidate_strand = (
                        candidate_model.strand
                        if candidate_model is not None
                        else all_gene_index.strand_for(candidate)
                    )
                    candidate_region = (
                        point_region(candidate_model, mate_chrom, mate_pos)
                        if candidate_model is not None
                        else all_gene_index.region_for(candidate, mate_chrom, mate_pos)
                    )
                    priority = (
                        0 if candidate_region in {"CDS", "EXON_NONCODING", "EXON"}
                        else 1 if candidate_region == "INTRON_OR_GENIC_NONCODING"
                        else 2
                    )
                    partner_infos.append(
                        (
                            priority,
                            candidate,
                            candidate_model,
                            candidate_strand,
                            candidate_region,
                        )
                    )
                _, partner, partner_model, partner_strand, partner_region = min(
                    partner_infos,
                    key=lambda item: (item[0], item[1]),
                )

                if model.resolved:
                    kind, consequence_strict, orientation, frame = classify_panel_sv_consequence(
                        gene,
                        model,
                        event_chrom,
                        event_pos,
                        mate_chrom,
                        mate_pos,
                        svtype,
                        ct,
                        partner,
                        partner_model,
                        partner_strand,
                        partner_region,
                    )
                    interval_overlap = (
                        interval_cds_overlap_bp(model, event_chrom, event_pos, mate_pos)
                        if norm_chrom(event_chrom) == norm_chrom(mate_chrom)
                        else 0
                    )
                    consequence = (
                        f"breakend_region={point_region(model, event_chrom, event_pos)};"
                        f"mate_region_in_driver={point_region(model, mate_chrom, mate_pos)};"
                        f"partner_region={partner_region};partner_strand={partner_strand};"
                        f"interval_CDS_overlap_bp={interval_overlap}"
                    )
                    strict = bool(strict_precision and consequence_strict)
                else:
                    kind = "GENE_SPAN_SV_MODEL_UNRESOLVED"
                    orientation = "UNRESOLVED"
                    frame = "UNRESOLVED"
                    consequence = "preferred_transcript_CDS_model_unresolved"
                    strict = False

                hit = SVHit(
                    gene=gene,
                    chrom=event_chrom,
                    pos=event_pos,
                    chrom2=mate_chrom,
                    pos2=mate_pos,
                    svtype=svtype,
                    precise=precise,
                    strict=strict if gene in TSG_GENES else False,
                    partner=partner,
                    kind=kind,
                    tumor_sample=tumor_sample,
                    tumor_support=tumor_support,
                    ct=ct,
                    orientation=orientation,
                    frame=frame,
                    consequence=consequence,
                )

                if gene in TSG_GENES:
                    tsg_breaks[gene].append(hit)
                elif gene in ONCOGENE_GENES:
                    curated_pair = frozenset([gene, partner]) in known_fusions
                    if curated_pair and orientation == "COMPATIBLE" and frame == "IN_FRAME":
                        hit.kind = "CURATED_PREDICTED_IN_FRAME_FUSION_CANDIDATE"
                    elif orientation == "COMPATIBLE" and frame == "IN_FRAME":
                        hit.kind = "PREDICTED_IN_FRAME_FUSION_CANDIDATE"
                    elif orientation == "COMPATIBLE" and partner_region in {
                        "CDS", "EXON_NONCODING", "EXON"
                    }:
                        hit.kind = "PREDICTED_EXONIC_FUSION_CANDIDATE_FRAME_UNRESOLVED"
                    else:
                        hit.kind = "REARRANGEMENT_CANDIDATE_NOT_CONFIRMED_FUSION"
                    # A DNA-only DELLY event is deliberately never an activating
                    # oncogene call, even when orientation and frame are compatible.
                    hit.strict = False
                    oncogene_events[gene].append(hit)
    return tsg_breaks, oncogene_events


# =============================================================================
# GERMLINE VEP VCF
# =============================================================================

def parse_csq_header(vcf: pysam.VariantFile) -> Tuple[List[str], Dict[str, int]]:
    if "CSQ" not in vcf.header.info:
        raise ValueError("VEP CSQ field not present in germline VCF header")
    description = vcf.header.info["CSQ"].description
    match = re.search(r"Format:\s*([^\"]+)", description)
    if not match:
        raise ValueError(f"Could not parse CSQ format from: {description}")
    fields = match.group(1).strip().split("|")
    return fields, {name: index for index, name in enumerate(fields)}


def csq_value(parts: Sequence[str], index: Mapping[str, int], names: Sequence[str]) -> str:
    for name in names:
        if name in index and index[name] < len(parts):
            value = parts[index[name]]
            if value not in {"", "."}:
                return value
    return ""


def parse_af_values(text: str) -> List[float]:
    values = []
    for token in re.split(r"[,&]", str(text)):
        value = parse_float(token)
        if value is not None:
            values.append(value)
    return values


def select_gnomad_af(parts: Sequence[str], index: Mapping[str, int]) -> Optional[float]:
    priorities = [
        "gnomAD_AF_popmax", "gnomADg_AF", "gnomADe_AF", "gnomAD_custom_AF",
        "gnomAD_AF", "MAX_AF",
    ]
    values: List[float] = []
    for field_name in priorities:
        if field_name in index and index[field_name] < len(parts):
            values.extend(parse_af_values(parts[index[field_name]]))
    if not values:
        for field_name, field_index in index.items():
            upper = field_name.upper()
            if "GNOMAD" in upper and upper.endswith("AF") and field_index < len(parts):
                values.extend(parse_af_values(parts[field_index]))
    return max(values) if values else None


def load_germline_hits(
    path: Path,
    samples: Sequence[str],
    drivers: Mapping[str, DriverInfo],
) -> Tuple[
    Dict[str, Dict[str, List[GermlineHit]]],
    Dict[str, Dict[str, List[GermlineHit]]],
    Dict[str, bool],
]:
    result: Dict[str, Dict[str, List[GermlineHit]]] = {
        sample: defaultdict(list) for sample in samples
    }
    rarity_unknown: Dict[str, Dict[str, List[GermlineHit]]] = {
        sample: defaultdict(list) for sample in samples
    }
    sample_present: Dict[str, bool] = {sample: False for sample in samples}

    with pysam.VariantFile(str(path)) as vcf:
        csq_fields, csq_index = parse_csq_header(vcf)
        vcf_samples = list(vcf.header.samples)
        sample_map: Dict[str, Optional[str]] = {}
        for sample in samples:
            matched = match_name(sample, vcf_samples, prefer_role="normal")
            sample_map[sample] = matched
            sample_present[sample] = matched is not None
            if matched is None:
                warn(f"Germline VCF sample not found for {sample} in {path.name}")

        allele_num_available = "ALLELE_NUM" in csq_index
        loftee_available = "LoF" in csq_index
        warned_multiallelic_without_allele_num = False

        for record in vcf:
            if not record_is_pass(record):
                continue
            if "CSQ" not in record.info:
                continue
            if not allele_num_available and len(record.alts or []) > 1:
                if not warned_multiallelic_without_allele_num:
                    warn(
                        f"Skipping multiallelic germline records in {path.name} because "
                        "CSQ lacks ALLELE_NUM; re-run VEP with --allele_number"
                    )
                    warned_multiallelic_without_allele_num = True
                continue
            annotations = []
            raw_csq = record.info["CSQ"]
            if isinstance(raw_csq, str):
                raw_csq = [raw_csq]
            for raw in raw_csq:
                parts = str(raw).split("|")
                gene = csq_value(parts, csq_index, ["SYMBOL"])
                if gene.upper() not in TSG_GENES:
                    continue
                allele_num = parse_int(csq_value(parts, csq_index, ["ALLELE_NUM"])) if allele_num_available else None
                annotations.append((gene.upper(), allele_num, parts))
            if not annotations:
                continue

            for sample in samples:
                vcf_sample = sample_map[sample]
                if vcf_sample is None:
                    continue
                call = record.samples[vcf_sample]
                if not format_filter_is_pass(call):
                    continue
                gt = call.get("GT")
                if not gt:
                    continue
                alt_indices = sorted({allele for allele in gt if allele is not None and allele > 0})
                if not alt_indices:
                    continue
                gq = parse_float(call.get("GQ"))
                dp = parse_int(call.get("DP"))
                if gq is None or gq < GERMLINE_MIN_GQ or dp is None or dp < GERMLINE_MIN_DP:
                    continue
                ad = call.get("AD")

                for alt_index in alt_indices:
                    if alt_index > len(record.alts or []):
                        continue
                    alt = str(record.alts[alt_index - 1])
                    ab: Optional[float] = None
                    if ad is not None and len(ad) > alt_index:
                        denominator = sum(x for x in ad if x is not None)
                        if denominator > 0:
                            ab = float(ad[alt_index]) / denominator
                    is_het = len(set(allele for allele in gt if allele is not None)) > 1
                    if is_het and ab is not None and not (GERMLINE_MIN_HET_AB <= ab <= GERMLINE_MAX_HET_AB):
                        continue

                    allele_annotations = [
                        item for item in annotations
                        if item[1] is None or item[1] == alt_index
                    ]
                    by_gene: Dict[str, List[List[str]]] = defaultdict(list)
                    for gene, _, parts in allele_annotations:
                        by_gene[gene].append(parts)

                    for gene, gene_annotations in by_gene.items():
                        # Keep the germline consequence aligned with the transcript
                        # used by IntOGen/GTF when possible. Then prefer MANE and PICK.
                        transcript_matched = [
                            p for p in gene_annotations
                            if strip_version(csq_value(p, csq_index, ["Feature"])) == drivers[gene].transcript
                        ]
                        picked = [p for p in gene_annotations if csq_value(p, csq_index, ["PICK"]) == "1"]
                        mane = [p for p in gene_annotations if csq_value(p, csq_index, ["MANE_SELECT", "MANE"]) != ""]
                        chosen = transcript_matched or mane or picked or gene_annotations

                        for parts in chosen:
                            consequence_text = csq_value(parts, csq_index, ["Consequence"])
                            consequences = set(consequence_text.split("&"))
                            qualifying = sorted(consequences & GERMLINE_PTV_CONSEQUENCES)
                            if not qualifying:
                                continue
                            loftee = csq_value(parts, csq_index, ["LoF"]) if loftee_available else ""
                            if REQUIRE_LOFTEE_HC_IF_PRESENT and loftee_available and loftee != "HC":
                                continue
                            af = select_gnomad_af(parts, csq_index)
                            if af is not None and af >= GERMLINE_MAX_AF:
                                continue
                            rarity_status = "RARITY_UNKNOWN" if af is None else "STRICT_RARE"
                            protein = csq_value(parts, csq_index, ["HGVSp", "Amino_acids"])
                            hit = GermlineHit(
                                gene=gene,
                                chrom=norm_chrom(record.chrom),
                                pos=int(record.pos),
                                ref=str(record.ref),
                                alt=alt,
                                consequence=qualifying[0],
                                protein=protein,
                                af=af,
                                gq=gq,
                                dp=dp,
                                ab=ab,
                                loftee=loftee,
                                rarity_status=rarity_status,
                            )
                            if af is None:
                                if REPORT_MISSING_GNOMAD_AF_AS_RARITY_UNKNOWN:
                                    rarity_unknown[sample][gene].append(hit)
                            else:
                                result[sample][gene].append(hit)
                            break

    return result, rarity_unknown, sample_present


def germline_gene_coverage(path: Path, genes: Sequence[str]) -> Dict[str, int]:
    """PASS records of the germline VCF annotated to each gene (SYMBOL in CSQ),
    whatever their consequence. A gene with no record was not called at all:
    its region is absent from the VCF (not in the target regions, or lost in
    an incomplete file)."""
    wanted = {gene.upper() for gene in genes}
    counts: Dict[str, int] = {gene: 0 for gene in sorted(wanted)}
    with pysam.VariantFile(str(path)) as vcf:
        _csq_fields, csq_index = parse_csq_header(vcf)
        for record in vcf:
            if not record_is_pass(record) or "CSQ" not in record.info:
                continue
            raw_csq = record.info["CSQ"]
            if isinstance(raw_csq, str):
                raw_csq = [raw_csq]
            seen = {
                csq_value(str(raw).split("|"), csq_index, ["SYMBOL"]).upper() for raw in raw_csq
            } & wanted
            for gene in seen:
                counts[gene] += 1
    return counts


def require_germline_gene_coverage(path: Path, genes: Sequence[str], cohort_name: str) -> Dict[str, int]:
    """Stop when a tumour suppressor has no record in the germline VCF."""
    counts = germline_gene_coverage(path, genes)
    info(
        f"Germline records per tumour suppressor ({cohort_name}): "
        + ", ".join(f"{gene}={count}" for gene, count in counts.items())
    )
    absent = [gene for gene, count in counts.items() if count == 0]
    if absent:
        raise ValueError(
            f"{cohort_name}: the germline VCF {path} has no record for {', '.join(absent)}. "
            "These genes were not called (target regions of the germline pipeline, or an "
            "incomplete file); every patient would be read as having no germline variant in "
            "them. Complete the germline calls (germline_analysis/C_submit_all.sh or "
            "C_run_interactive.sh) before running this script."
        )
    return counts


# =============================================================================
# FINAL CLASSIFICATION
# =============================================================================

def join_labels(items: Sequence[object], method: str = "label") -> str:
    labels = []
    for item in items:
        value = getattr(item, method)()
        if value not in labels:
            labels.append(value)
    return "|".join(labels) if labels else "."


def variants_are_identical(germline: GermlineHit, somatic: MutationHit) -> bool:
    if norm_chrom(germline.chrom) != norm_chrom(somatic.chrom):
        return False
    if (
        germline.pos == somatic.pos
        and germline.ref.upper() == somatic.ref.upper()
        and germline.alt.upper() == somatic.alt.upper()
    ):
        return True
    # VCF and MAF indel coordinates/alleles can differ by one anchoring base.
    # Treat the records as the same hit when the protein change is identical
    # and the genomic positions are adjacent, rather than falsely creating a
    # germline/somatic two-hit call from one underlying variant.
    germline_protein = normalize_protein_change(germline.protein)
    somatic_protein = normalize_protein_change(somatic.protein)
    return bool(
        germline_protein
        and germline_protein == somatic_protein
        and abs(germline.pos - somatic.pos) <= 1
    )


def classify_tsg_original_rule(
    gene: str,
    model: GeneModel,
    mutations: Sequence[MutationHit],
    breaks: Sequence[SVHit],
    germline: Sequence[GermlineHit],
    germline_rarity_unknown: Sequence[GermlineHit],
    segments: Mapping[str, List[Segment]],
) -> Tuple[str, int, List[str]]:
    """The original two-hit rules (header: "Composite calls"): any CDS base
    with nMinor = 0 is the loss hit, any CDS base at zero copies is a
    homozygous deletion (LOSS_LOSS), and all mechanisms that hold are joined
    in the status. Written to {gene}_status_original_rule for comparison
    with the final call."""
    mechanisms: List[str] = []
    notes: List[str] = []

    if not model.resolved:
        notes.append("GENE_MODEL_UNRESOLVED_EXON_CALLS_DISABLED")

    homdel = gene_has_homdel(segments, model)
    if homdel:
        mechanisms.append("LOSS_LOSS")

    # Study rule: any preferred-transcript CDS overlap with nMinor=0 supplies
    # the gene-level loss hit; it need not cover the somatic mutation locus.
    has_loss = gene_has_any_minor_zero(segments, model)
    if mutations and has_loss:
        mechanisms.append("LOSS_MUTATION")

    # A strict SV has a predicted CDS/transcript-disrupting consequence. It pairs
    # with a gene-level loss only if the two are independent events: a
    # deletion needs LOH outside the deleted interval (sv_pairs_with_loss).
    # The result is recorded on each strict SV for its output label.
    strict_breaks = [hit for hit in breaks if hit.strict]
    if any(sv_pairs_with_loss(hit, segments, model) for hit in strict_breaks):
        mechanisms.append("LOSS_CDS_DISRUPTING_SV")

    distinct_germline_somatic = [
        (germline_hit, somatic_hit)
        for germline_hit in germline
        for somatic_hit in mutations
        if not variants_are_identical(germline_hit, somatic_hit)
    ]
    if distinct_germline_somatic:
        mechanisms.append("GERMLINE_SOMATIC_MUTATION")
    elif germline and mutations:
        notes.append("GERMLINE_SOMATIC_SAME_VARIANT_NOT_TWO_HIT")

    # Only AF-confirmed rare germline hits enter strict mechanisms. Missing-AF
    # candidates are reported separately as RARITY_UNKNOWN.
    if germline_rarity_unknown:
        notes.append("RARITY_UNKNOWN")

    # Study policy: phase is not required for germline two-hit combinations.
    # Loss uses the same gene-level definition as Loss + Mutation: any
    # preferred-transcript CDS overlap with nMinor=0, not necessarily the
    # germline-variant coordinate.
    if germline and has_loss:
        mechanisms.append("GERMLINE_LOSS")

    if germline and strict_breaks:
        mechanisms.append("GERMLINE_CDS_DISRUPTING_SV")

    if len(mutations) >= 2:
        if ALLOW_UNPHASED_SOMATIC_MUTATION_MUTATION_AS_STRICT:
            mechanisms.append("SOMATIC_MUTATION_MUTATION")
        else:
            notes.append("POSSIBLE_SOMATIC_MUTATION_MUTATION_UNPHASED")

    strict = bool(mechanisms)
    if strict:
        status = "INACTIVATED_" + "+".join(mechanisms)
    else:
        observed: List[str] = []
        if mutations:
            observed.append("MUTATION_ONLY")
        if strict_breaks:
            observed.append("CDS_DISRUPTING_SV_ONLY")
        if any(hit.kind == "GENE_SPAN_SV_MODEL_UNRESOLVED" for hit in breaks):
            observed.append("GENE_SPAN_SV_MODEL_UNRESOLVED")
        elif breaks and not strict_breaks:
            observed.append("SV_CONSEQUENCE_CANDIDATE_NONSTRICT")
        if germline:
            observed.append("GERMLINE_ONLY")
        if model.resolved:
            loh_fraction = minor_zero_cds_fraction(segments, model)
            if loh_fraction is not None and loh_fraction > 0:
                observed.append("LOH_ONLY")
        else:
            locus_states = gene_span_segments(segments, model)
            if any(is_zero(seg.minor) for seg in locus_states):
                observed.append("LOH_AT_GENE_SPAN_NONSTRICT")

        status = "+".join(observed + notes) if observed or notes else "NONE"

    return status, int(strict), mechanisms + notes



@dataclass(frozen=True)
class LossDefinition:
    """One definition of the loss hit (header: "Composite calls").

    mutation_rule    LOCUS: Loss + Mutation (and Germline + Loss) need
                     nMinor = 0 at the variant position.
                     CDS_FRACTION: they need nMinor = 0 over at least
                     min_loh_fraction of the CDS (0 = any CDS base).
    min_loh_fraction also applied to Loss + CDS-disrupting SV when
                     mutation_rule is CDS_FRACTION.
    min_homdel_fraction  smallest zero-copy CDS fraction counted as a
                     homozygous deletion (0 = any CDS base, 1 = whole CDS).
    drop_boundary_sv a strict SV whose breakend is the LOH boundary does not
                     pair with the LOH.
    """
    name: str
    mutation_rule: str
    min_loh_fraction: float = 0.0
    min_homdel_fraction: float = 0.0
    drop_boundary_sv: bool = False


# The first definition is the primary rule ({gene}_status, {gene}_inactivated).
# The others are sensitivity definitions, reported in {gene}_definitions.
TSG_DEFINITIONS: List[LossDefinition] = [
    LossDefinition("locus", "LOCUS"),
    LossDefinition("anyCDS", "CDS_FRACTION", 0.0, 0.0),
    LossDefinition("CDS50", "CDS_FRACTION", 0.5, 0.5),
    LossDefinition("CDS100", "CDS_FRACTION", 1.0, 1.0),
    LossDefinition("locus_whole_homdel_only", "LOCUS", 0.0, 1.0),
    LossDefinition("locus_no_boundary_SV", "LOCUS", 0.0, 0.0, True),
]
PRIMARY_DEFINITION = TSG_DEFINITIONS[0]


def variant_locus_is_loh(hit: object, segments: Mapping[str, List[Segment]]) -> bool:
    """nMinor = 0 with at least one copy left at the variant position."""
    return locus_cn_state(segments, hit.chrom, hit.pos)[2] == "LOH"  # type: ignore[attr-defined]


def tsg_mechanisms(
    model: GeneModel,
    mutations: Sequence[MutationHit],
    breaks: Sequence[SVHit],
    germline: Sequence[GermlineHit],
    segments: Mapping[str, List[Segment]],
    definition: LossDefinition = PRIMARY_DEFINITION,
    annotate_svs: bool = False,
) -> List[str]:
    """Two-hit mechanisms that hold under one definition, in order of
    precedence (TSG_MECHANISM_PRECEDENCE). annotate_svs writes the pairing
    and copy-number audit fields of the strict SVs (primary rule only)."""
    found: Set[str] = set()

    hd_extent = homdel_cds_extent(segments, model, breaks)
    loh_extent = minor_zero_cds_extent(segments, model)
    if hd_extent.whole:
        found.add("HOMDEL_WHOLE_CDS")
    elif definition.min_homdel_fraction < 1.0 and hd_extent.at_least(
        definition.min_homdel_fraction
    ):
        found.add("HOMDEL_PARTIAL_CDS")

    by_locus = definition.mutation_rule == "LOCUS"
    loss_by_fraction = loh_extent.at_least(definition.min_loh_fraction)
    if model.resolved:
        if by_locus:
            if any(variant_locus_is_loh(hit, segments) for hit in mutations):
                found.add("LOSS_MUTATION")
        elif mutations and loss_by_fraction:
            found.add("LOSS_MUTATION")

    # A strict SV pairs with a gene-level loss only if the two are independent
    # events: a deletion needs LOH outside the deleted interval.
    strict_breaks = [hit for hit in breaks if hit.strict]
    pairing: List[SVHit] = []
    for hit in strict_breaks:
        pairs = sv_pairs_with_loss(hit, segments, model)
        boundary = sv_loh_boundary_at_breakend(hit, segments, model)
        if annotate_svs:
            hit.pairs_with_loh = pairs
            hit.loh_boundary = boundary
            hit.flank_cn = sv_flank_text(hit, segments)
            hit.interval_min_total_cn = deletion_min_total_cn_in_coding_span(hit, segments, model)
        if pairs and not (definition.drop_boundary_sv and boundary):
            pairing.append(hit)
    if pairing and (by_locus or loss_by_fraction):
        found.add("LOSS_CDS_DISRUPTING_SV")

    if any(
        not variants_are_identical(germline_hit, somatic_hit)
        for germline_hit in germline
        for somatic_hit in mutations
    ):
        found.add("GERMLINE_SOMATIC_MUTATION")

    # Phase is not required for the germline combinations (labelled inferred).
    if model.resolved and germline:
        if by_locus:
            if any(variant_locus_is_loh(hit, segments) for hit in germline):
                found.add("GERMLINE_LOSS")
        elif loss_by_fraction:
            found.add("GERMLINE_LOSS")

    if germline and strict_breaks:
        found.add("GERMLINE_CDS_DISRUPTING_SV")

    if len(mutations) >= 2 and ALLOW_UNPHASED_SOMATIC_MUTATION_MUTATION_AS_STRICT:
        found.add("SOMATIC_MUTATION_MUTATION")

    if "HOMDEL_WHOLE_CDS" in found:
        # No copy of the coding sequence is left: a standalone call. A mutation
        # or SV reported in the same tumour is conflicting evidence (notes),
        # never a second mechanism.
        return ["HOMDEL_WHOLE_CDS"]
    return [name for name in TSG_MECHANISM_PRECEDENCE if name in found]


def classify_tsg_definition(
    gene: str,
    model: GeneModel,
    mutations: Sequence[MutationHit],
    breaks: Sequence[SVHit],
    germline: Sequence[GermlineHit],
    germline_rarity_unknown: Sequence[GermlineHit],
    segments: Mapping[str, List[Segment]],
    definition: LossDefinition = PRIMARY_DEFINITION,
    annotate_svs: bool = False,
) -> Tuple[str, int, List[str]]:
    """(status, inactivated, evidence) under one loss definition.

    status   INACTIVATED_<primary mechanism> (the first mechanism in the order
             of precedence), or the observed single events and notes.
    evidence every mechanism that holds, then the notes.
    """
    notes: List[str] = []
    if not model.resolved:
        notes.append("GENE_MODEL_UNRESOLVED_EXON_CALLS_DISABLED")

    mechanisms = tsg_mechanisms(
        model, mutations, breaks, germline, segments, definition, annotate_svs
    )
    strict_breaks = [hit for hit in breaks if hit.strict]

    if germline and mutations and all(
        variants_are_identical(germline_hit, somatic_hit)
        for germline_hit in germline
        for somatic_hit in mutations
    ):
        notes.append("GERMLINE_SOMATIC_SAME_VARIANT_NOT_TWO_HIT")
    # Only AF-confirmed rare germline hits enter strict mechanisms. Missing-AF
    # candidates are reported separately as RARITY_UNKNOWN.
    if germline_rarity_unknown:
        notes.append("RARITY_UNKNOWN")
    if len(mutations) >= 2 and not ALLOW_UNPHASED_SOMATIC_MUTATION_MUTATION_AS_STRICT:
        notes.append("POSSIBLE_SOMATIC_MUTATION_MUTATION_UNPHASED")

    loh_extent = minor_zero_cds_extent(segments, model)
    hd_extent = homdel_cds_extent(segments, model, breaks)
    has_cds_loh = loh_extent.any
    locus_states = [locus_cn_state(segments, hit.chrom, hit.pos)[2] for hit in mutations]
    # Conflicts and audit notes; they do not change the call.
    if (
        loh_extent.yes > hd_extent.yes
        and "LOSS_MUTATION" not in mechanisms
        and "NO_LOH" in locus_states
    ):
        # LOH (a copy is left) over part of the CDS; a qualifying mutation
        # lies outside it and none inside it.
        notes.append("MUTATION_OUTSIDE_LOH_SEGMENT")
    if "ZERO_COPY" in locus_states:
        notes.append("MUTATION_IN_ZERO_COPY_SEGMENT")
    if "UNRESOLVED" in locus_states:
        notes.append("MUTATION_LOCUS_CN_UNRESOLVED")
    if "HOMDEL_PARTIAL_CDS" in mechanisms and not any(
        hit.svtype.upper() == "DEL" for hit in breaks
    ):
        notes.append("HOMDEL_PARTIAL_NO_DELETION_SV")
    if "HOMDEL_PARTIAL_CDS" in mechanisms and hd_extent.extent_unresolved:
        # Zero copies on part of the CDS; the rest lies between two ASCAT
        # segments and no deletion breakpoint settles it: whole or partial
        # cannot be told. Counted with the partial deletions.
        notes.append("HOMDEL_EXTENT_UNRESOLVED")
    if mechanisms[:1] == ["HOMDEL_WHOLE_CDS"] and strict_breaks:
        notes.append("STRICT_SV_WITH_WHOLE_GENE_HOMDEL")
    pairing = [hit for hit in strict_breaks if sv_pairs_with_loss(hit, segments, model)]
    if (
        "LOSS_CDS_DISRUPTING_SV" in mechanisms
        or (definition.drop_boundary_sv and pairing and mechanisms[:1] != ["HOMDEL_WHOLE_CDS"])
    ) and all(sv_loh_boundary_at_breakend(hit, segments, model) for hit in pairing):
        # Every SV that pairs with the LOH has the LOH starting or ending at
        # one of its breakends: the loss and the SV may be one event.
        notes.append("SV_LOH_BOUNDARY_AT_BREAKPOINT")

    if mechanisms:
        return "INACTIVATED_" + mechanisms[0], 1, mechanisms + notes

    observed: List[str] = []
    if mutations:
        observed.append("MUTATION_ONLY")
    if strict_breaks:
        observed.append("CDS_DISRUPTING_SV_ONLY")
    if any(hit.kind == "GENE_SPAN_SV_MODEL_UNRESOLVED" for hit in breaks):
        observed.append("GENE_SPAN_SV_MODEL_UNRESOLVED")
    elif breaks and not strict_breaks:
        observed.append("SV_CONSEQUENCE_CANDIDATE_NONSTRICT")
    if germline:
        observed.append("GERMLINE_ONLY")
    if model.resolved:
        if has_cds_loh:
            observed.append("LOH_ONLY")
    else:
        if any(is_zero(seg.minor) for seg in gene_span_segments(segments, model)):
            observed.append("LOH_AT_GENE_SPAN_NONSTRICT")
    status = "+".join(observed + notes) if observed or notes else "NONE"
    return status, 0, notes


def classify_tsg(
    gene: str,
    model: GeneModel,
    mutations: Sequence[MutationHit],
    breaks: Sequence[SVHit],
    germline: Sequence[GermlineHit],
    germline_rarity_unknown: Sequence[GermlineHit],
    segments: Mapping[str, List[Segment]],
) -> Tuple[str, int, List[str]]:
    """Primary rule (header: "Composite calls"); annotates the strict SVs."""
    return classify_tsg_definition(
        gene, model, mutations, breaks, germline, germline_rarity_unknown,
        segments, PRIMARY_DEFINITION, annotate_svs=True,
    )


def tsg_call_confidence(
    status: str,
    mutations: Sequence[MutationHit],
    breaks: Sequence[SVHit],
    evidence: Sequence[str],
) -> str:
    """Confidence of an inactivated call, "<tier>:<reason>" ("." if not
    inactivated). Tiers: OBSERVED (zero copies), CONFIRMED (read counts show
    the mutation on every retained copy), INFERRED (two events, allele not
    verified from reads), UNCERTAIN (evidence against, or possibly one event).
    It does not change the call."""
    if not str(status).startswith("INACTIVATED_"):
        return "."
    primary = str(status)[len("INACTIVATED_"):].split("+")[0]
    if primary in {"HOMDEL_WHOLE_CDS", "HOMDEL_PARTIAL_CDS", "LOSS_LOSS", "HEMIZYGOUS_X_COPY_LOSS"}:
        return "OBSERVED:ZERO_COPIES"
    if primary in {"LOSS_MUTATION", "HEMIZYGOUS_X_MUTATION"}:
        classes = [
            hit.evidence.retained
            for hit in mutations
            if hit.evidence is not None
            and hit.evidence.state in {"LOH", "X_MALE_SINGLE_ALLELE"}
        ]
        confirmed = [
            hit
            for hit in mutations
            if hit.evidence is not None
            and hit.evidence.retained == "CONFIRMED_ALL_RETAINED_COPIES"
        ]
        if confirmed:
            estimated = all(
                hit.evidence.reads is not None  # type: ignore[union-attr]
                and hit.evidence.reads.source.startswith(READ_SOURCE_MUTECT2)  # type: ignore[union-attr]
                for hit in confirmed
            )
            return "CONFIRMED:MUTANT_ON_ALL_RETAINED_COPIES" + (
                "_ESTIMATED_COUNTS" if estimated else ""
            )
        if classes and all(c in {"NOT_ALL_RETAINED_COPIES", "SUBCLONAL"} for c in classes):
            return (
                "UNCERTAIN:MUTANT_NOT_ON_ALL_RETAINED_COPIES"
                if "NOT_ALL_RETAINED_COPIES" in classes
                else "UNCERTAIN:SUBCLONAL_MUTATION"
            )
        for reason in (
            "NO_READ_COUNTS", "NOT_CONFIRMED_ESTIMATED_COUNTS", "LOW_DEPTH",
            "READS_DO_NOT_DISCRIMINATE", "NO_PURITY", "LOCUS_CN_UNRESOLVED",
        ):
            if reason in classes:
                return "INFERRED:" + reason
        # No mutation at a single-allele locus (e.g. male X gene with
        # nMinor > 0, or the locus copy number is unresolved).
        return "INFERRED:RETAINED_ALLELE_NOT_EVALUABLE"
    if primary in {"LOSS_CDS_DISRUPTING_SV", "HEMIZYGOUS_X_CDS_DISRUPTING_SV"}:
        if "SV_LOH_BOUNDARY_AT_BREAKPOINT" in evidence:
            return "UNCERTAIN:LOH_BOUNDARY_AT_SV_BREAKPOINT"
        return "INFERRED:SV_READ_SUPPORT_NOT_EVALUATED"
    if primary.startswith("GERMLINE_"):
        return "INFERRED:UNPHASED_GERMLINE"
    return "INFERRED:NOT_EVALUATED"


def apply_x_linked_tsg_rule(
    model: GeneModel,
    sex: str,
    status: str,
    inactivated: int,
    evidence: Sequence[str],
    mutations: Sequence[MutationHit],
    breaks: Sequence[SVHit],
    germline: Sequence[GermlineHit],
    segments: Mapping[str, List[Segment]],
    definition: LossDefinition = PRIMARY_DEFINITION,
) -> Tuple[str, int, List[str]]:
    """Chromosome X rule for a tumour suppressor (header: "Chromosome X").

    Takes the call of classify_tsg (autosomal rules) and returns the final
    (status, inactivated, evidence). A gene that is not X-linked is returned
    unchanged. Male: single-copy inactivation, no LOH; the status names one
    primary mechanism (copy loss > mutation > SV), the evidence lists all.
    Female and sex not recorded: call unchanged, flags added to the evidence
    only. definition: only its smallest zero-copy CDS fraction is used (male).
    """
    evidence = list(evidence)
    if not is_x_linked_model(model):
        return status, inactivated, evidence

    strict_breaks = [hit for hit in breaks if hit.strict]
    states = coding_segments(segments, model)

    if sex == "Female":
        if not inactivated and (mutations or strict_breaks):
            evidence.append("X_FEMALE_SINGLE_HIT_ACTIVE_ALLELE_UNKNOWN")
        return status, inactivated, evidence
    if sex != "Male":
        evidence.append("X_SEX_NOT_RECORDED")
        return status, inactivated, evidence

    hd_extent = homdel_cds_extent(segments, model, breaks)
    whole_copy_loss = hd_extent.whole
    homdel = whole_copy_loss or (
        definition.min_homdel_fraction < 1.0
        and hd_extent.at_least(definition.min_homdel_fraction)
    )
    # A MAF variant that is also a qualifying germline variant of the patient
    # is not a somatic event (same test as for Germline + Somatic Mutation).
    somatic_mutations = [
        hit
        for hit in mutations
        if not any(variants_are_identical(germline_hit, hit) for germline_hit in germline)
    ]
    # In order of precedence. Zero copies over the whole CDS is a standalone
    # call, as on the autosomes: a mutation or SV reported with it is
    # conflicting evidence (notes of the autosomal evaluation), not a mechanism.
    mechanisms: List[str] = []
    if homdel:
        mechanisms.append("HEMIZYGOUS_X_COPY_LOSS")
    if not whole_copy_loss:
        if somatic_mutations:
            mechanisms.append("HEMIZYGOUS_X_MUTATION")
        if strict_breaks:
            mechanisms.append("HEMIZYGOUS_X_CDS_DISRUPTING_SV")

    notes = [
        item
        for item in evidence
        if item not in AUTOSOMAL_TSG_MECHANISMS and item not in AUTOSOMAL_TWO_HIT_PHASE_NOTES
    ]
    # Notes of the autosomal evaluation that still apply (e.g. RARITY_UNKNOWN);
    # like classify_tsg, they are part of a non-inactivated status.
    kept_notes = list(notes)
    if homdel and not whole_copy_loss:
        notes.append("X_MALE_COPY_LOSS_PARTIAL_CDS")
    if mutations and not somatic_mutations:
        notes.append("X_MALE_MUTATION_SAME_AS_GERMLINE_NOT_COUNTED")
    if mechanisms and not homdel:
        if not states:
            notes.append("X_MALE_COPY_NUMBER_NOT_EVALUABLE")
        elif max(seg.total for seg in states) >= X_MALE_GAIN_MIN_TOTAL_CN:
            # More than one X copy: is the mutation on every copy? Answered
            # from the read counts where available (classify_retained_allele).
            classes = {
                hit.evidence.retained
                for hit in somatic_mutations
                if hit.evidence is not None
            }
            if "CONFIRMED_ALL_RETAINED_COPIES" in classes:
                notes.append("X_MALE_MULTICOPY_ALL_COPIES_MUTANT")
            elif classes and classes <= {"NOT_ALL_RETAINED_COPIES", "SUBCLONAL"}:
                notes.append("X_MALE_MULTICOPY_WILDTYPE_COPIES_REMAIN")
            else:
                notes.append("X_MALE_MULTICOPY_MULTIPLICITY_NOT_EVALUATED")
    if germline and not mechanisms:
        notes.append("X_MALE_GERMLINE_ON_SINGLE_COPY_NO_SOMATIC_EVENT")
    if any(not is_zero(seg.minor) for seg in states):
        notes.append("X_MALE_MINOR_NONZERO_CHECK_SEX")

    if mechanisms:
        return "INACTIVATED_" + mechanisms[0], 1, mechanisms + notes

    observed: List[str] = []
    if breaks and not strict_breaks:
        observed.append("SV_CONSEQUENCE_CANDIDATE_NONSTRICT")
    if germline:
        observed.append("GERMLINE_ONLY")
    status_parts = observed + kept_notes
    return ("+".join(status_parts) if status_parts else "NONE"), 0, notes


def classify_oncogene(
    gene: str,
    model: GeneModel,
    mutations: Sequence[MutationHit],
    sv_events: Sequence[SVHit],
    segments: Mapping[str, List[Segment]],
    cn_context: Optional[SampleCNContext],
) -> Tuple[str, int, List[str]]:
    mechanisms: List[str] = []
    evidence: List[str] = []

    # load_maf_hits has already restricted oncogene events to Cancer Hotspots
    # v2 or an optional exact curated activating whitelist.
    if mutations:
        mechanisms.append("ACTIVATING_MUTATION")

    full_cds_gain = bool(
        model.resolved
        and cn_context is not None
        and patient_has_full_cds_gain(segments, model, cn_context.ploidy)
    )

    # This is a patient-level ASCAT call only. Requiring every CDS base to pass
    # the ploidy-specific threshold prevents a high-copy subregion from causing
    # a whole-gene amplification call.
    if full_cds_gain:
        mechanisms.append("HIGH_LEVEL_AMPLIFICATION")
        threshold = 2.0 * cn_context.ploidy + 1.0  # type: ignore[union-attr]
        evidence.append(f"ASCAT_FULL_CDS_GAIN:strict_total_cn_gt={threshold:.6g}")
        evidence.append(f"PLOIDY={cn_context.ploidy:.6g}")  # type: ignore[union-attr]
        evidence.append(f"WGD={cn_context.wgd}")  # type: ignore[union-attr]

    # Raw DELLY calls are never promoted to confirmed fusions in this script.
    if mechanisms:
        return "ACTIVATED_" + "+".join(mechanisms), 1, mechanisms + evidence

    candidates: List[str] = []
    if cn_context is None:
        candidates.append("PLOIDY_MISSING")
    if not model.resolved:
        candidates.append("GENE_MODEL_UNRESOLVED_FULL_CDS_GAIN_DISABLED")

    if sv_events:
        candidates.append("REARRANGEMENT_CANDIDATE_NOT_CONFIRMED_FUSION")
        if any("CURATED_PREDICTED_IN_FRAME_FUSION" in hit.kind for hit in sv_events):
            candidates.append("CURATED_PREDICTED_IN_FRAME_FUSION_CANDIDATE_NOT_CONFIRMED")

    return "+".join(candidates) if candidates else "NONE", 0, candidates


def write_gene_model_audit(models: Mapping[str, GeneModel], output_dir: Path) -> Path:
    """Write one audit table documenting every strict transcript/CDS decision."""
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / "gene_model_audit.csv"
    rows = []
    for gene in PANEL_GENES:
        model = models[gene]
        rows.append(
            {
                "gene": gene,
                "role": (
                    "TSG" if gene in TSG_GENES
                    else "ONCOGENE" if gene in ONCOGENE_GENES
                    else "HLA_SPECIAL"
                ),
                "preferred_transcript": model.transcript or ".",
                "gene_model_resolved": int(model.resolved),
                "gene_model_status": model.status,
                "chrom": model.chrom,
                "gene_span_start": model.span.start,
                "gene_span_end": model.span.end,
                "strand": model.strand,
                "strict_CDS_block_count": len(model.cds),
                "strict_CDS_intervals": model.cds_text(),
                "preferred_transcript_exon_count": len(model.exons),
                "preferred_transcript_exons": model.exons_text(),
                "strict_exon_calls_enabled": int(model.resolved),
            }
        )
    pd.DataFrame(rows).to_csv(path, index=False)
    info(f"Wrote gene-model audit: {path}")
    return path


# =============================================================================
# COHORT PROCESSING
# =============================================================================

def process_cohort(
    cohort_name: str,
    config: Mapping[str, Path],
    drivers: Mapping[str, DriverInfo],
    models: Mapping[str, GeneModel],
    all_gene_index: GeneSpanIndex,
    known_variants: Mapping[str, Set[Tuple]],
    hotspots: HotspotData,
    known_fusions: Set[frozenset],
    sample_conversion: Mapping[str, str],
    output_dir: Path,
) -> Path:
    info(f"\n=== {cohort_name} ===")
    samples = read_sample_list(config["sample_list"])
    info(f"Samples: {len(samples)}")
    profile_wgd: Dict[str, str] = {}      # WGD column of the profile: log comparison only
    cn_contexts = load_sample_cn_contexts(config["profile"], samples, profile_wgd)
    info(f"Patient ploidy profiles matched: {len(cn_contexts)}/{len(samples)}")
    wgd_tally: Dict[str, int] = defaultdict(int)
    wgd_differs_from_profile: List[str] = []
    x_linked_tsgs = [gene for gene in TSG_GENES if is_x_linked_model(models[gene])]
    x_linked_oncogenes = [gene for gene in ONCOGENE_GENES if is_x_linked_model(models[gene])]
    # A patient without a profile row has no recorded sex ("Unknown").
    sex_counts: Dict[str, int] = defaultdict(int)
    for sample in samples:
        context = cn_contexts.get(sample)
        sex_counts[context.sex if context is not None else "Unknown"] += 1
    info(
        "Chromosome X: X-linked tumour suppressors "
        + (", ".join(x_linked_tsgs) or "none")
        + "; recorded sex (profile table) "
        + ", ".join(f"{sex}={count}" for sex, count in sorted(sex_counts.items()))
    )
    if x_linked_oncogenes:
        warn(
            "X-linked oncogene(s) "
            + ", ".join(x_linked_oncogenes)
            + ": the amplification threshold (2 * ploidy + 1) assumes two germline "
            "copies and is not adapted to chromosome X"
        )
    x_call_counts: Dict[Tuple[str, str], int] = defaultdict(int)
    x_zero_copy_counts: Dict[Tuple[str, str], int] = defaultdict(int)

    # Read-count tables (retained-mutant-allele evidence); optional.
    vaf_dir = config.get("vaf")
    vaf_files = scan_files(vaf_dir, [".vcf", ".vcf.gz", ".tsv", ".txt"]) if (
        vaf_dir is not None and Path(vaf_dir).is_dir()
    ) else []
    if not vaf_files:
        warn(
            f"{cohort_name}: no read-count tables"
            + (f" in {vaf_dir}" if vaf_dir is not None else " configured")
            + "; every Loss + Mutation call is labelled INFERRED:NO_READ_COUNTS"
        )
    panel_regions: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    for gene in TSG_GENES + ONCOGENE_GENES:
        span = models[gene].span
        panel_regions[norm_chrom(span.chrom)].append((span.start, span.end))
    read_count_validation: List[Dict[str, object]] = []
    read_evidence_tally: Dict[Tuple[str, str], int] = defaultdict(int)
    definition_counts: Dict[Tuple[str, str], int] = defaultdict(int)
    changed_calls: List[str] = []

    if sample_conversion:
        mapped_count = sum(
            sample_name_core(sample) in sample_conversion
            for sample in samples
        )
        info(
            f"Sample conversions available for {mapped_count}/{len(samples)} "
            f"{cohort_name} samples"
        )

    germline_vcf = config["germline_vcf"]
    if not germline_vcf.is_file():
        raise FileNotFoundError(
            f"Expected exact VEP+LOFTEE germline VCF not found: {germline_vcf}"
        )
    if not (Path(str(germline_vcf) + ".tbi").is_file() or Path(str(germline_vcf) + ".csi").is_file()):
        raise FileNotFoundError(
            f"Index (.tbi or .csi) not found for exact germline VCF: {germline_vcf}"
        )
    info(f"Germline VCF (exact configured path): {germline_vcf}")
    require_germline_gene_coverage(germline_vcf, TSG_GENES, cohort_name)
    germline_hits, germline_rarity_unknown, germline_present = load_germline_hits(
        germline_vcf,
        samples,
        drivers,
    )

    maf_files = scan_files(config["maf"], [".maf", ".maf.gz"])
    ascat_files = scan_files(config["ascat"], [".txt", ".tsv", ".csv", ".seg", ".segments"])
    delly_files = scan_files(config["delly"], [".bcf", ".bcf.gz", ".vcf", ".vcf.gz"])

    output_rows: List[Dict[str, object]] = []

    for index, sample in enumerate(samples, start=1):
        if index % 25 == 0 or index == 1 or index == len(samples):
            info(f"  [{index}/{len(samples)}] {sample}")

        maf_path = find_sample_file(sample, maf_files)
        ascat_path = find_sample_file(sample, ascat_files)
        delly_path = find_delly_file(cohort_name, sample, delly_files)

        mutations: Dict[str, List[MutationHit]] = defaultdict(list)
        protein_altering_hits: Dict[str, List[MutationHit]] = defaultdict(list)
        hla_mutations: Dict[str, List[str]] = defaultdict(list)
        segments: Dict[str, List[Segment]] = defaultdict(list)
        tsg_breaks: Dict[str, List[SVHit]] = defaultdict(list)
        oncogene_svs: Dict[str, List[SVHit]] = defaultdict(list)

        errors: List[str] = []
        maf_ok = False
        ascat_ok = False
        delly_ok = False
        if maf_path is not None:
            try:
                # Filled during parsing; kept only if the whole MAF parses, like
                # the qualifying mutations (no partial lists from a failed MAF).
                parsed_protein_altering: Dict[str, List[MutationHit]] = defaultdict(list)
                mutations, hla_mutations = load_maf_hits(
                    maf_path,
                    drivers,
                    models,
                    known_variants,
                    hotspots,
                    expected_sample=sample,
                    protein_altering=parsed_protein_altering,
                )
                protein_altering_hits = parsed_protein_altering
                maf_ok = True
            except Exception as exc:
                errors.append(f"MAF_ERROR:{type(exc).__name__}:{exc}")
                warn(f"{sample}: failed to parse MAF {maf_path}: {exc}")
        else:
            errors.append("MAF_MISSING")

        if ascat_path is not None:
            try:
                segments = load_ascat_segments(ascat_path, expected_sample=sample)
                ascat_ok = True
            except Exception as exc:
                errors.append(f"ASCAT_ERROR:{type(exc).__name__}:{exc}")
                warn(f"{sample}: failed to parse ASCAT {ascat_path}: {exc}")
        else:
            errors.append("ASCAT_MISSING")

        if delly_path is not None:
            try:
                tsg_breaks, oncogene_svs = load_delly_hits(
                    delly_path,
                    sample,
                    models,
                    all_gene_index,
                    known_fusions,
                    sample_conversion,
                )
                delly_ok = True
            except Exception as exc:
                errors.append(f"DELLY_ERROR:{type(exc).__name__}:{exc}")
                warn(f"{sample}: failed to parse DELLY {delly_path}: {exc}")
        else:
            errors.append("DELLY_MISSING")

        read_counts: Optional[Dict[Tuple[str, int, str, str], ReadCounts]] = None
        vaf_path = find_read_count_file(sample, vaf_files) if vaf_files else None
        if vaf_path is not None:
            try:
                read_counts, validation = load_read_counts(vaf_path, panel_regions)
                read_count_validation.append({"sample": sample, "file": str(vaf_path), **validation})
            except Exception as exc:
                read_counts = None
                warn(f"{sample}: failed to parse read-count table {vaf_path}: {exc}")
        elif vaf_files:
            warn(f"{sample}: no read-count table found in {vaf_dir}")

        germline_ok = germline_present.get(sample, False)
        cn_context = cn_contexts.get(sample)
        profile_ok = cn_context is not None
        if cn_context is not None:
            # WGD: computed from the profile ploidy and this patient's ASCAT
            # segments (compute_wgd); not read from the profile table.
            wgd_value, wgd_p_loh, wgd_coverage = (
                compute_wgd(segments, cn_context.ploidy) if ascat_ok else (None, None, 0.0)
            )
            if wgd_value is None and ascat_ok:
                warn(
                    f"{sample}: WGD not computed, ASCAT segments cover {wgd_coverage:.1%} of the "
                    f"autosomes (< {WGD_MINIMUM_AUTOSOMAL_COVERAGE:.0%})"
                )
            cn_context = replace(cn_context, wgd="." if wgd_value is None else str(wgd_value))
            wgd_tally[cn_context.wgd] += 1
            recorded = profile_wgd.get(sample, ".")
            if recorded != "." and wgd_value is not None:
                recorded_number = parse_float(recorded)
                if recorded_number is None or int(round(recorded_number)) != wgd_value:
                    wgd_differs_from_profile.append(
                        f"{sample} (computed {wgd_value}, pLOH {wgd_p_loh:.3f}, "
                        f"ploidy {cn_context.ploidy:.3f}; profile column {recorded})"
                    )
        if not germline_ok:
            errors.append("GERMLINE_SAMPLE_MISSING")
        if not profile_ok:
            errors.append("PROFILE_PLOIDY_MISSING")

        row: Dict[str, object] = {
            "sample": sample,
            "cohort": cohort_name,
            "QC_missing_or_error": "|".join(errors) if errors else ".",
            "QC_maf_file": str(maf_path) if maf_path else ".",
            "QC_ascat_file": str(ascat_path) if ascat_path else ".",
            "QC_delly_file": str(delly_path) if delly_path else ".",
            "QC_germline_vcf": str(germline_vcf),
            "QC_profile": str(config["profile"]),
            "QC_hotspot_residue": hotspots.residue_path,
            "QC_hotspot_variant": hotspots.variant_path,
            "Ploidy": cn_context.ploidy if cn_context is not None else ".",
            "WGD": cn_context.wgd if cn_context is not None else ".",
            "profile_sex": cn_context.sex if cn_context is not None else "Unknown",
            "profile_purity": (
                cn_context.purity
                if cn_context is not None and cn_context.purity is not None
                else "."
            ),
            "QC_read_count_file": str(vaf_path) if vaf_path else ".",
        }
        sample_sex = str(row["profile_sex"])

        for gene in TSG_GENES:
            gene_mutations = mutations.get(gene, [])
            gene_breaks = tsg_breaks.get(gene, [])
            gene_germline = germline_hits.get(sample, {}).get(gene, [])
            gene_germline_rarity_unknown = germline_rarity_unknown.get(sample, {}).get(gene, [])
            # Zero copies on the single X of a male patient are reviewed first
            # (header: "Chromosome X"); everything below reads gene_segments.
            all_segments = segments
            segments, x_zero_copy_decision, x_zero_copy_text = review_x_male_zero_copy(
                all_segments, models[gene], gene_breaks, sample_sex
            )
            cn_text = summarize_cn(
                segments,
                models[gene],
                cn_context,
                gene_breaks,
            )
            if x_zero_copy_text:
                cn_text += ";" + x_zero_copy_text
                x_zero_copy_counts[(gene, x_zero_copy_decision)] += 1
            # Copy number and read evidence at each variant (before the X
            # rule, which reads it for multi-copy male calls).
            annotate_locus_evidence(gene_mutations, segments, models[gene], cn_context, read_counts)
            annotate_locus_evidence(gene_germline, segments, models[gene], cn_context, None)
            for hit in gene_mutations:
                indel = "-" in (hit.ref + hit.alt) or len(hit.ref) != len(hit.alt)
                source = (
                    "no read counts" if hit.evidence is None or hit.evidence.reads is None
                    else "Mutect2 estimate" if hit.evidence.reads.source.startswith(READ_SOURCE_MUTECT2)
                    else "pileup counts"
                )
                read_evidence_tally[("indel" if indel else "SNV", source)] += 1
            status, inactivated, evidence = classify_tsg(
                gene,
                models[gene],
                gene_mutations,
                gene_breaks,
                gene_germline,
                gene_germline_rarity_unknown,
                segments,
            )
            # Chromosome X rule; the call of the autosomal rules is kept for audit.
            autosomal_status, autosomal_inactivated = status, inactivated
            status, inactivated, evidence = apply_x_linked_tsg_rule(
                models[gene],
                sample_sex,
                status,
                inactivated,
                evidence,
                gene_mutations,
                gene_breaks,
                gene_germline,
                segments,
            )
            if x_zero_copy_decision in X_MALE_ZERO_COPY_NOTES:
                evidence = list(evidence) + [X_MALE_ZERO_COPY_NOTES[x_zero_copy_decision]]
            confidence = tsg_call_confidence(status, gene_mutations, gene_breaks, evidence)
            # Conflict: a protein-altering mutation (qualifying or not) called
            # where ASCAT reports zero copies. Evidence note only.
            gene_protein_altering = protein_altering_hits.get(gene, [])
            if "MUTATION_IN_ZERO_COPY_SEGMENT" not in evidence and any(
                locus_cn_state(segments, hit.chrom, hit.pos)[2] == "ZERO_COPY"
                for hit in gene_protein_altering
                if hit.kind != "NOT_ON_PREFERRED_TRANSCRIPT"
            ):
                evidence = list(evidence) + ["MUTATION_IN_ZERO_COPY_SEGMENT"]
            # The original rule (without the X rule).
            original_status, original_inactivated, _ = classify_tsg_original_rule(
                gene,
                models[gene],
                gene_mutations,
                gene_breaks,
                gene_germline,
                gene_germline_rarity_unknown,
                segments,
            )
            # The call under every loss definition, with the X rule applied.
            definition_flags: List[str] = []
            for definition in TSG_DEFINITIONS:
                if definition is PRIMARY_DEFINITION:
                    flag = inactivated
                else:
                    d_status, d_flag, d_evidence = classify_tsg_definition(
                        gene, models[gene], gene_mutations, gene_breaks, gene_germline,
                        gene_germline_rarity_unknown, segments, definition,
                    )
                    flag = apply_x_linked_tsg_rule(
                        models[gene], sample_sex, d_status, d_flag, d_evidence,
                        gene_mutations, gene_breaks, gene_germline, segments,
                        definition,
                    )[1]
                definition_flags.append(f"{definition.name}={flag}")
                definition_counts[(gene, definition.name)] += flag
            definition_counts[(gene, "original_rule")] += original_inactivated
            if original_inactivated != inactivated:
                changed_calls.append(
                    f"{sample} {gene}: {original_status} -> {status}"
                )
            missing_sources = [
                name for name, ok in [
                    ("MAF", maf_ok),
                    ("ASCAT", ascat_ok),
                    ("DELLY", delly_ok),
                    ("GERMLINE", germline_ok),
                    ("GENE_MODEL", models[gene].resolved),
                ]
                if not ok
            ]
            data_complete = int(not missing_sources)
            if not inactivated and missing_sources:
                status = "NOT_FULLY_EVALUABLE+" + status
            if not autosomal_inactivated and missing_sources:
                autosomal_status = "NOT_FULLY_EVALUABLE+" + autosomal_status
            if not original_inactivated and missing_sources:
                original_status = "NOT_FULLY_EVALUABLE+" + original_status
            if gene in x_linked_tsgs:
                row[f"{gene}_status_autosomal_rule"] = autosomal_status
                row[f"{gene}_inactivated_autosomal_rule"] = autosomal_inactivated
                x_call_counts[(gene, f"{sample_sex}_autosomal_rule")] += autosomal_inactivated
                x_call_counts[(gene, f"{sample_sex}_final")] += inactivated
                if "X_MALE_MINOR_NONZERO_CHECK_SEX" in evidence:
                    warn(
                        f"{sample}: recorded sex is Male but nMinor > 0 over {gene}; "
                        "check the recorded sex and the ASCAT run"
                    )
            row[f"{gene}_driver_transcript"] = models[gene].transcript or "."
            row[f"{gene}_gene_model_resolved"] = int(models[gene].resolved)
            row[f"{gene}_gene_model_status"] = models[gene].status
            row[f"{gene}_CDS_intervals"] = models[gene].cds_text()
            row[f"{gene}_mutation"] = join_labels(gene_mutations)
            row[f"{gene}_mutation_evidence"] = join_labels(gene_mutations, "evidence_label")
            row[f"{gene}_protein_altering"] = join_labels(
                [hit for hit in gene_protein_altering if hit.kind != "NOT_ON_PREFERRED_TRANSCRIPT"]
            )
            row[f"{gene}_protein_altering_not_preferred"] = join_labels(
                [hit for hit in gene_protein_altering if hit.kind == "NOT_ON_PREFERRED_TRANSCRIPT"]
            )
            row[f"{gene}_CN"] = cn_text
            row[f"{gene}_SV"] = join_labels(gene_breaks)
            row[f"{gene}_germline"] = join_labels(gene_germline)
            row[f"{gene}_germline_evidence"] = join_labels(gene_germline, "evidence_label")
            row[f"{gene}_germline_rarity_unknown"] = join_labels(gene_germline_rarity_unknown)
            row[f"{gene}_status"] = status
            row[f"{gene}_inactivated"] = inactivated
            row[f"{gene}_evidence"] = "|".join(evidence) if evidence else "."
            row[f"{gene}_confidence"] = confidence
            row[f"{gene}_definitions"] = ";".join(definition_flags)
            row[f"{gene}_status_original_rule"] = original_status
            row[f"{gene}_inactivated_original_rule"] = original_inactivated
            row[f"{gene}_data_complete"] = data_complete
            row[f"{gene}_missing_sources"] = "|".join(missing_sources) if missing_sources else "."
            segments = all_segments        # the review applies to this gene only

        for gene in ONCOGENE_GENES:
            gene_mutations = mutations.get(gene, [])
            gene_svs = oncogene_svs.get(gene, [])
            cn_text = summarize_cn(
                segments,
                models[gene],
                cn_context,
            )
            status, activated, evidence = classify_oncogene(
                gene,
                models[gene],
                gene_mutations,
                gene_svs,
                segments,
                cn_context,
            )
            missing_sources = [
                name for name, ok in [
                    ("MAF", maf_ok),
                    ("ASCAT", ascat_ok),
                    ("PROFILE", profile_ok),
                    ("GENE_MODEL", models[gene].resolved),
                ]
                if not ok
            ]
            data_complete = int(not missing_sources)
            if not activated and missing_sources:
                status = "NOT_FULLY_EVALUABLE+" + status
            row[f"{gene}_driver_transcript"] = models[gene].transcript or "."
            row[f"{gene}_gene_model_resolved"] = int(models[gene].resolved)
            row[f"{gene}_gene_model_status"] = models[gene].status
            row[f"{gene}_CDS_intervals"] = models[gene].cds_text()
            row[f"{gene}_mutation"] = join_labels(gene_mutations)
            row[f"{gene}_CN"] = cn_text
            row[f"{gene}_SV"] = join_labels(gene_svs)
            row[f"{gene}_status"] = status
            row[f"{gene}_activated"] = activated
            row[f"{gene}_evidence"] = "|".join(evidence) if evidence else "."
            row[f"{gene}_data_complete"] = data_complete
            row[f"{gene}_missing_sources"] = "|".join(missing_sources) if missing_sources else "."

        for gene in HLA_GENES:
            row[f"{gene}_mutation"] = "|".join(hla_mutations.get(gene, [])) or "."
            row[f"{gene}_status"] = "HLA_SPECIAL_NOT_EVALUATED"

        output_rows.append(row)

    # Explicit column order: sample first, then QC, then TSG, oncogene, HLA.
    columns = [
        "sample", "cohort", "QC_missing_or_error", "QC_maf_file", "QC_ascat_file",
        "QC_delly_file", "QC_germline_vcf", "QC_profile", "QC_hotspot_residue",
        "QC_hotspot_variant", "Ploidy", "WGD", "profile_sex", "profile_purity",
        "QC_read_count_file",
    ]
    for gene in TSG_GENES:
        columns.extend([
            f"{gene}_driver_transcript", f"{gene}_gene_model_resolved",
            f"{gene}_gene_model_status", f"{gene}_CDS_intervals",
            f"{gene}_mutation", f"{gene}_mutation_evidence",
            f"{gene}_protein_altering",
            f"{gene}_protein_altering_not_preferred",
            f"{gene}_CN", f"{gene}_SV", f"{gene}_germline",
            f"{gene}_germline_evidence",
            f"{gene}_germline_rarity_unknown",
            f"{gene}_status", f"{gene}_inactivated", f"{gene}_evidence",
            f"{gene}_confidence", f"{gene}_definitions",
            f"{gene}_status_original_rule", f"{gene}_inactivated_original_rule",
            f"{gene}_data_complete", f"{gene}_missing_sources",
        ])
        if gene in x_linked_tsgs:
            # Calls of the autosomal rules alone (audit of the X rule).
            columns.extend([
                f"{gene}_status_autosomal_rule",
                f"{gene}_inactivated_autosomal_rule",
            ])
    for gene in ONCOGENE_GENES:
        columns.extend([
            f"{gene}_driver_transcript", f"{gene}_gene_model_resolved",
            f"{gene}_gene_model_status", f"{gene}_CDS_intervals",
            f"{gene}_mutation", f"{gene}_CN", f"{gene}_SV", f"{gene}_status",
            f"{gene}_activated", f"{gene}_evidence",
            f"{gene}_data_complete", f"{gene}_missing_sources",
        ])
    for gene in HLA_GENES:
        columns.extend([f"{gene}_mutation", f"{gene}_status"])

    for gene in x_linked_tsgs:
        info(
            f"Chromosome X, {gene}: inactivated by the autosomal rules -> final: "
            + "; ".join(
                f"{sex} {x_call_counts[(gene, f'{sex}_autosomal_rule')]} -> "
                f"{x_call_counts[(gene, f'{sex}_final')]}"
                for sex in sorted(sex_counts)
            )
        )
        info(
            f"Chromosome X, {gene}: zero copies over a coding base in male tumours: "
            + ("none" if not any(key[0] == gene for key in x_zero_copy_counts) else "; ".join(
                f"{decision} {count}"
                for (counted_gene, decision), count in sorted(x_zero_copy_counts.items())
                if counted_gene == gene
            ))
        )

    # Composite calls: effect of the definitions and read-count coverage.
    names = ["original_rule"] + [definition.name for definition in TSG_DEFINITIONS]
    info("Composite calls, inactivated tumours by definition (" + " / ".join(names) + "):")
    for gene in TSG_GENES:
        values = [definition_counts[(gene, name)] for name in names]
        if any(values):
            info(f"  {gene}: " + " / ".join(str(value) for value in values))
    info(
        f"Calls that differ between the original rule and the final call: {len(changed_calls)}"
    )
    for text in changed_calls:
        info("  " + text)
    info(
        "Read counts of the qualifying tumour-suppressor mutations: "
        + (
            "; ".join(
                f"{kind}, {source}: {count}"
                for (kind, source), count in sorted(read_evidence_tally.items())
            )
            or "no qualifying mutation"
        )
    )

    info(
        "WGD computed from the profile ploidy and the pLOH of the ASCAT segments "
        "(2 if ploidy > -2.5 x pLOH + 5, else 1 if ploidy > -1.5 x pLOH + 3, else 0): "
        + (", ".join(f"WGD {key}: {count}" for key, count in sorted(wgd_tally.items())) or "no patient")
        + " ('.' = not computed)"
    )
    if profile_wgd:
        compared = sum(1 for value in profile_wgd.values() if value != ".")
        info(
            f"WGD comparison with the WGD column of the profile table (log only): {compared} "
            f"patients with a value there, {len(wgd_differs_from_profile)} different"
        )
        for line in wgd_differs_from_profile:
            warn("WGD differs from the profile column: " + line)

    output_dir.mkdir(parents=True, exist_ok=True)
    if read_count_validation:
        validation_path = output_dir / f"{cohort_name}_read_count_estimate_validation.tsv"
        pd.DataFrame(read_count_validation).to_csv(validation_path, sep="\t", index=False)
        medians = sorted(
            float(row["estimate_minus_pileup_VAF_median"])
            for row in read_count_validation
            if int(row["SNVs_with_pileup_and_estimate"]) > 0
        )
        info(
            f"Mutect2 read-count estimate against the pileup counts (SNVs): {len(medians)} "
            "tumours; per-tumour median VAF difference, median "
            f"{_quantile(medians, 0.5):+.4f} (range {_quantile(medians, 0.0):+.4f} to "
            f"{_quantile(medians, 1.0):+.4f}). Wrote: {validation_path}"
        )
    output_path = output_dir / f"{cohort_name}_TSG_oncogene_status.csv"
    pd.DataFrame(output_rows).reindex(columns=columns).to_csv(output_path, index=False)
    info(f"Wrote: {output_path}")
    return output_path


# =============================================================================
# MAIN
# =============================================================================

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Report per-sample TSG biallelic inactivation and oncogene activation."
    )
    parser.add_argument(
        "--gtf",
        type=Path,
        required=True,
        help="GRCh38 Ensembl/GENCODE GTF used to define coding exons and gene spans.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help=f"Output directory (default: {DEFAULT_OUTPUT_DIR})",
    )
    parser.add_argument(
        "--known-variants-tsv",
        type=Path,
        default=None,
        help="Optional exact known activating/TSG-driver variant whitelist.",
    )
    parser.add_argument(
        "--hotspot-residue-tsv",
        type=Path,
        required=True,
        help="Cancer Hotspots v2 multi-type residue table.",
    )
    parser.add_argument(
        "--hotspot-variant-tsv",
        type=Path,
        required=True,
        help="Cancer Hotspots v2 multi-type exact variant table.",
    )
    parser.add_argument(
        "--known-fusions-tsv",
        type=Path,
        default=None,
        help=(
            "Optional curated fusion-pair list. Pair matches are reported as "
            "rearrangement candidates only; raw DELLY does not establish a confirmed "
            "sense, in-frame, expressed oncogenic fusion."
        ),
    )
    parser.add_argument(
        "--sample-convert-tsv",
        type=Path,
        default=None,
        help=(
            "Optional two-column patient/sample conversion table used to resolve "
            "DELLY header names (for example HNC3888 -> NCI_22). Expected columns: "
            "patient and sample."
        ),
    )
    parser.add_argument(
        "--cohort",
        choices=["TW", "TCGA", "Mutograph", "all"],
        default="all",
        help="Run one cohort or all three.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    run_log, warning_tsv = setup_logging(args.output_dir, args.cohort)

    try:
        info(f"Command-line arguments: {vars(args)}")
        info(f"CN_ZERO_TOLERANCE={CN_ZERO_TOLERANCE}")
        info(
            "Strict gene-model policy: exact drivers.tsv preferred transcript CDS only; "
            "no all-transcript/all-exon fallback for strict homozygous deletion, "
            "Loss + CDS-disrupting SV, or full-CDS gain calls"
        )

        for required in [
            DRIVERS_FILE,
            args.gtf,
            args.hotspot_residue_tsv,
            args.hotspot_variant_tsv,
        ]:
            if not required.exists():
                raise FileNotFoundError(required)
        if args.known_variants_tsv and not args.known_variants_tsv.exists():
            raise FileNotFoundError(args.known_variants_tsv)
        if args.known_fusions_tsv and not args.known_fusions_tsv.exists():
            raise FileNotFoundError(args.known_fusions_tsv)
        if args.sample_convert_tsv and not args.sample_convert_tsv.exists():
            raise FileNotFoundError(args.sample_convert_tsv)

        drivers = load_driver_info(DRIVERS_FILE)
        models, all_gene_index = load_gene_models(args.gtf, drivers)
        gene_model_audit = write_gene_model_audit(models, args.output_dir)
        known_variants = load_known_variants(args.known_variants_tsv)
        hotspots = load_cancer_hotspots(
            args.hotspot_residue_tsv,
            args.hotspot_variant_tsv,
        )
        known_fusions = load_known_fusions(args.known_fusions_tsv)
        sample_conversion = load_sample_conversion(args.sample_convert_tsv)

        selected = COHORTS.keys() if args.cohort == "all" else [args.cohort]
        outputs = []
        for cohort_name in selected:
            config = COHORTS[cohort_name]
            for key, path in config.items():
                if not path.exists():
                    warn(f"Configured path does not exist for {cohort_name}/{key}: {path}")
            outputs.append(
                process_cohort(
                    cohort_name,
                    config,
                    drivers,
                    models,
                    all_gene_index,
                    known_variants,
                    hotspots,
                    known_fusions,
                    sample_conversion,
                    args.output_dir,
                )
            )

        info("Completed outputs:")
        for path in outputs:
            info(f"  {path}")
        info(f"  {gene_model_audit}")
        info(f"  {run_log}")
        info(f"  {warning_tsv}")

        print("\nCompleted outputs:")
        for path in outputs:
            print(path)
        print(gene_model_audit)
        print(run_log)
        print(warning_tsv)
        return 0

    except Exception:
        LOGGER.exception("Fatal error: driver-status run did not complete")
        raise
    finally:
        try:
            written = write_warning_tsv()
            if written is not None:
                LOGGER.info(
                    "Wrote warning summary: %s (%d warning/error records)",
                    written,
                    len(_WARNING_RECORDS),
                )
        except Exception as log_error:
            # Never hide the primary analysis exception because warning-log
            # serialization itself failed.
            LOGGER.error("Could not write warning summary TSV: %s", log_error)
        logging.shutdown()


if __name__ == "__main__":
    raise SystemExit(main())
