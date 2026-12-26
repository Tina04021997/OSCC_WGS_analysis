#!/bin/bash

module load sdsc  
module load cpu
module load perl
module load htslib
module load bzip2

export PATH=/path/to/collaborator_tools/tools/VEP/ensembl-vep:$PATH
export LD_LIBRARY_PATH=/path/to/collaborator_tools/tools/expat-2.6.2/install/lib:$LD_LIBRARY_PATH
export PERL5LIB=/path/to/home/perl5/lib/perl5/x86_64-linux-thread-multi:/path/to/home/perl5/lib/perl5:/path/to/home/perl5:$PERL5LIB


for file in $(cat ../../../sample.txt); do perl /path/to/user_dir/vcf2maf/vcf2maf.pl --input-vcf ${file}_final.vcf --output-maf ${file}.maf --tumor-id ${file} --normal-id ${file} --vep-path /path/to/user_project_space/ensembl-vep --vep-data /path/to/user_project_space/ensembl-vep --species "homo_sapiens" --ref-fasta /path/to/user_dir/GRCh38.d1.vd1/GRCh38.d1.vd1.fa --ncbi-build GRCh38 --samtools-exec /path/to/anaconda3/envs/samtools/bin/samtools; done
