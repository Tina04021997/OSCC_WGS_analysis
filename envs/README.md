# Environments

Exported on the cluster with `conda env export --no-builds` (`base_GISTIC2.yml`: `--from-history`).

| File | Used by |
|---|---|
| `sptools.yml` | SigProfilerMatrixGenerator, SigProfilerExtractor, SigProfilerAssignment, SigProfilerClusters, SigProfilerSimulator |
| `ASCAT.yml` | ASCAT, ShatterSeek, Delly steps (Delly 1.7.2 is called by its own path) |
| `evc_main.yml` | germline, ancestry and SV staging steps (GATK 4.6.0.0 is called from its own folder) |
| `vep_loftee.yml` | VEP and LOFTEE |
| `samtools.yml` | samtools (Delly scripts) |
| `dndscv.yml` | dndscv |
| `env_nf.yml` | Nextflow (MSA was run with Nextflow 25.10.4) |
| `base_GISTIC2.yml` | Python for the GISTIC2 input converter |
| `telomerecat.yml`, `bwa_env.yml` | telomerecat; alignment for telomere length (run with bwa-mem2 2.3 and samtools 1.24) |

Not exported: AmpliconSuite, IntOGen and the environments the pipeline builds itself. The R packages ASCAT,
ShatterSeek and dndscv were installed from GitHub.
