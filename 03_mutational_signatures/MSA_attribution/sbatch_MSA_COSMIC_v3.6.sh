#!/bin/bash
#SBATCH -J MSA_COSMIC_v3.6
#SBATCH -N 1
#SBATCH -n 32
#SBATCH -t 30:00:00
#SBATCH -p platinum
#SBATCH -q SLURM_QOS
#SBATCH -A SLURM_ACCOUNT
#SBATCH --mem=250G
#SBATCH -o /path/to/OSCC_project/Mutational_signature/SPA_MSA/logs/MSA_COSMIC_v3.6.out
#SBATCH -e /path/to/OSCC_project/Mutational_signature/SPA_MSA/logs/MSA_COSMIC_v3.6.err

bash '/path/to/OSCC_project/MSA_example/run-msa/lib/run_msa_nextflow.sh' '--conda-sh' '/path/to/anaconda3/etc/profile.d/conda.sh' '--env' 'env_nf' '--msa-home' '/path/to/software/MSA' '--penalty-config' '/path/to/OSCC_project/Mutational_signature/SPA_MSA/scripts/msa_penalties_COSMIC_v3.6.config' '--dataset' 'OSCC_SBS_COSMIC' '--output-path' '/path/to/OSCC_project/Mutational_signature/SPA_MSA/results/MSA_OSCC_SBS_COSMIC_COSMIC_v3.6' '--input-mutation-table' '/path/to/OSCC_project/Mutational_signature/SBS96/OSCC_all/SBS96_merged_OSCC_raw.all' '--signatures-file' '/path/to/OSCC_project/Mutational_signature/SPA_MSA/OSCC_decompose_fit_v3.6/Decompose_Solution/Signatures/Decompose_Solution_Signatures.txt' '--mutation-type' 'SBS' '--sbs-context' '96'
