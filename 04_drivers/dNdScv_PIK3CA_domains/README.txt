dN/dS by cohort and PIK3CA domain enrichment

Steps
  01_collect_mutations.py   cluster       per-tumour MAFs -> out/dnds_mutations.tsv.gz, out/PIK3CA_mutations.tsv, out/tumour_groups.tsv
  02_dnds_by_cohort.R       cluster       dNdScv (GRCh38) for TW, TCGA, Mutographs, TW chewers, All -> out/dnds_*.tsv
  PIK3CA domain counts and tests (Figure 2e): Figures/modules/pik3ca_domains/03_pik3ca_domains.py, on the tables of step 1
  run_tscc.sh               Slurm job for steps 1 and 2:  mkdir -p logs && sbatch run_tscc.sh

R environment on the cluster (once)
  conda create -n dndscv -c conda-forge -c bioconda r-base r-remotes r-seqinr r-mass r-poilog r-plyr \
      bioconductor-genomicranges bioconductor-genomeinfodb bioconductor-biostrings bioconductor-iranges \
      bioconductor-rsamtools bioconductor-rtracklayer
  conda activate dndscv
  Rscript -e 'library(GenomeInfoDb)'      # must load; without it step 2 halts with "unable to load required package GenomeInfoDb"
      # in an environment made without it:  conda install -n dndscv -c conda-forge -c bioconda bioconductor-genomeinfodb
  Rscript -e 'remotes::install_github("im3sanger/dndscv", upgrade = "never")'
  Rscript -e 'library(dndscv); print(any(grepl("GRCh38", data(package = "dndscv")$results[, "Item"])))'      # must print TRUE

inputs/
  figure2_covariates.tsv                         the 343 tumours of the study and their covariates
  profile_TW_OSCC.txt                            betel chewing status (R_CHEWEVER_MOD)
  drivers.txt                                    the 29 driver genes
