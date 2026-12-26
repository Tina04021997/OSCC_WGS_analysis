# Whole-genome analysis of oral squamous cell carcinoma: analysis code

Code for the analysis of 343 oral squamous cell carcinoma whole genomes from three cohorts (TW, TCGA,
Mutographs; TW is `NIH` in file names). Reference genome: GRCh38.

The scripts are the ones that were run. Folders are replaced by `/path/to/...` and the Slurm account details by
`SLURM_ACCOUNT`, `SLURM_QOS`, `user@example.edu` and `USERNAME`. Where the three cohorts were run with copies of one
script, one cohort is included as the example.

| Folder | Analysis | Tools |
|---|---|---|
| `00_alignment_and_variant_calling` | Alignment; somatic SNVs and indels (Mutect2, MuSE, Strelka2, SAGE; consensus in `filtering.sh`); ASCAT copy number | SomaticBunny Nextflow pipeline (the copy run in Sep 2026) |
| `01_copy_number` | ASCAT refits of selected tumours, recurrent alterations, copy-number signatures | ASCAT 3.2.0, GISTIC2, SigProfilerMatrixGenerator, SigProfilerExtractor |
| `02_structural_variants` | Somatic SVs, SV signatures, chromothripsis, focal amplifications and ecDNA | Delly 1.7.2, ShatterSeek 1.1, AmpliconSuite-pipeline 1.4.0 (AmpliconArchitect 1.5.r3) |
| `03_mutational_signatures` | Mutation matrices, de novo extraction, assignment to COSMIC v3.6, clustered mutations (kataegis, omikli) | SigProfilerMatrixGenerator, SigProfilerExtractor, SigProfilerAssignment, SigProfilerClusters, MSA (revision d83b0c06f3, Nextflow 25.10.4) |
| `04_drivers` | Annotation, driver discovery, driver status per tumour, dN/dS (PIK3CA domain tests: `Figures/modules/pik3ca_domains/03_pik3ca_domains.py`) | vcf2maf, Ensembl VEP, IntOGen, dndscv |
| `05_TERT` | Promoter hotspots (C228T, C250T). TERT amplification and rearrangement, TERT on ecDNA, ATRX and DAXX: `Figures/modules/tert_mechanisms/alt_telomere_mechanisms.py` | Python (pysam) |
| `06_telomere_length` | Telomere length of tumour and normal | telomerecat 4.0.2, bwa-mem2 2.3, samtools 1.24 |
| `07_germline` | Germline variants of the driver genes, APOBEC3A/B deletion and rs1014971; ancestry | GATK 4.6.0.0, VEP 111, LOFTEE, PLINK 1.9, ADMIXTURE 1.4.0 |
| `Figures` | Main Figures 1 to 5 and the statistical tests shown on them (`Figures/README.md`) | Python |
| `envs` | Conda environments (`envs/README.md`) | |

The pipeline was launched in three steps; `...` stands for the same reference options in each
(`--database_path`, `--ref`, `--ref_fai`, `--ref_dict`, `--bed`, `--bed_tbi`):

    nextflow run main.nf --type genome --first_step mapping --genome GRCh38 --publish mkdup,recal_bam ...
    nextflow run main.nf --type genome --first_step recalibration --genome GRCh38 --publish recal_bam ...
    nextflow run main.nf --type genome --first_step variant_calling --genome GRCh38 --tool ascat ...

IntOGen was launched with `nextflow run intogen.nf -resume -profile local --input <input folder> --output <output folder>`
(`PLATFORM` WGS, `CANCER` HNSC) on the table written by `04_drivers/IntOGen_input`.

Notes

- Whole-genome doubling and the fraction of the genome altered are computed from the ASCAT segments in
  `04_drivers/driver_status/oscc_driver_status.py` and `Figures/modules/genome_architecture/make_figure3.py`.
- Four hypermutated tumours are left out of the de novo signature extraction and of SigProfilerClusters:
  PD52703 and PD54138 (Mutographs), TCGA-D6-6516 and TCGA-F7-A624 (TCGA).
- The Delly scripts read `tumor_list.txt` and `normal_list.txt`: two tab-separated columns, `sample` and `bam`.

The scripts for the Extended Data figures and the supplementary tables are not included yet.
