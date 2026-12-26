#!/usr/bin/env Rscript
# Author: Chris Steele
args = commandArgs(trailingOnly=TRUE)
sample=args[1]
sampsheet=args[2]
baseDir=args[3]
#tumfile=args[1]
#normfile=args[2]
#tumname=args[3]
#normname=args[4]
#sample='PCGA-0036-SMM-01'
samplesheet=read.table(sampsheet,
	sep='\t',head=FALSE,as.is=TRUE)
index = which(samplesheet[,1]==sample)
tumfile=samplesheet[index,3]
normfile=samplesheet[index,2]
ref = '/path/to/shared_data/Reference_Genomes/GRCh38.d1.vd1/GRCh38.d1.vd1.fa'

snpInfoDir='/path/to/collaborator_dir/projects/Ychrom/results/OL/ASCAT/needed_files/'

outDir=paste0(baseDir,'ASCAT/prepareHTS/')
system(paste0('mkdir ',outDir,sample))

acDir=paste0(baseDir,'allelecounts/ac/')
setwd(paste0(acDir,sample))

library(ASCAT)

sex=samplesheet[index,4]

ascat.prepareHTS(tumfile, 
		 normfile, 
		 tumourname=paste0(sample,'_tumor'), 
		 normalname=paste0(sample,'_normal'),
	'alleleCounter', 
	alleles.prefix=paste0(snpInfoDir,'alleles/alleles_'),
	loci.prefix=paste0(snpInfoDir,'loci/loci_'),
	gender=sex,
	genomeVersion='hg38',nthreads=16,
	additional_allelecounter_flags=NA,
	chrom_names=paste0('chr',c(1:22,'X','Y')),
	skip_allele_counting_tumour=TRUE,
	skip_allele_counting_normal=TRUE,
	tumourLogR_file=paste0(outDir,sample,'/',sample,'_tumourLogR.txt'),
	tumourBAF_file=paste0(outDir,sample,'/',sample,'_tumourBAF.txt'),
	normalLogR_file=paste0(outDir,sample,'/',sample,'_normalLogR.txt'),
	normalBAF_file=paste0(outDir,sample,'/',sample,'_normalBAF.txt'),
	keep_chr_string=TRUE
)
