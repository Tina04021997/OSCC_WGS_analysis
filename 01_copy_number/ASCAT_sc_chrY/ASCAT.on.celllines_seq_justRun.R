# Author: Chris Steele
## ##################################################
## ARGUMENTS FROM COMMAND LINE
## ##################################################
args <- commandArgs(TRUE)
SAMPLE <- args[1]
dataset = args[2]
#BAFin <- fileBAF <- args[2]
#LogRin <- fileLOGR <- args[3]
#fileAC <- args[4]
#GENDER <- args[5]
#PENALTY <- as.numeric(args[6])

projDir='/path/to/collaborator_dir/projects/19-OSCC/'
inDir = paste0(projDir,'results/',dataset,'/ASCAT/prepareHTS/')

samplesheet=read.table(paste0(projDir,'samplesheets/',dataset,'_BAMs.txt'),
	sep='\t',head=FALSE,as.is=TRUE)
tocheck=SAMPLE
#if(grepl('_',SAMPLE)) tocheck=strsplit(tocheck,split='_')[[1]][1]
index = which(samplesheet[,1]==tocheck)

# debug
BAFin <- fileBAF <- paste0(inDir,SAMPLE,'/',SAMPLE,'_tumourBAF.txt')
LogRin <- fileLOGR <- paste0(inDir,SAMPLE,'/',SAMPLE,'_tumourLogR.txt')
fileAC <- paste0(projDir,'results/',dataset,'/allelecounts/ac/',SAMPLE,'/')
GENDER <- samplesheet[index,4]
PENALTY <- 70


## /!\ CHANGE THIS /!\ DEFINE WORKDIR
## ##################################################
## Set working directory: this is where output dirs
## and files will be written - 1 dir per sample
WORKINGDIR <- paste0(projDir,"results/",dataset,"/ASCAT.sc/",SAMPLE)
if(!file.exists(WORKINGDIR)) system(paste0('mkdir ',WORKINGDIR))
setwd(WORKINGDIR)
## ##################################################
## /!\ CHANGE THIS /!\ DEFINE WORKDIR
## ##################################################

## LOAD FUNCTIONS
source(paste0(projDir,"R/ASCAT.sc/ASCAT.on.celllines_justFuns.R"))

## ##################################################
## STEP1 LOAD RAW DATA & CHANGE WORKDIR TO SAMPLEDIR
## ##################################################
BAF <- as.data.frame(data.table::fread(BAFin))
rownames(BAF) <- BAF[,1]; BAF <- BAF[,-c(1)]
LogR <- as.data.frame(data.table::fread(LogRin))
rownames(LogR) <- LogR[,1]; LogR <- LogR[,-c(1)]
BAF = BAF[rownames(LogR),]

# get allele counts
acfiles = list.files(fileAC)
acfiles = acfiles[-grep('normal',acfiles)]
ac <- sapply(acfiles,FUN=function(x)
  {
  as.data.frame(data.table::fread(paste0(fileAC,x)))
  },simplify=FALSE)
ac = do.call(rbind,ac)
library(GenomicRanges)
acgr = as(paste0(ac[,1],":",ac[,2],"-",ac[,2]),"GRanges")
bafgr = as(paste0(BAF[,1],":",BAF[,2],"-",BAF[,2]),"GRanges")
overlaps = findOverlaps(acgr,bafgr)
rem = which(duplicated(overlaps@to))
rownames(ac)[overlaps@from[-rem]] = rownames(BAF)[overlaps@to[-rem]]
ac = ac[rownames(BAF),]
counts = ac[,-c(1:2,7)]
counts = t(apply(counts,1,sort))
counts = counts[,3:4]
## ##################################################
OUTDIR <- paste0(SAMPLE,"_",PENALTY)
## ##################################################
system(paste0("mkdir ",OUTDIR))
setwd(OUTDIR)
## ##################################################
## END STEP1 LOAD RAW DATA & CHANGE WORKDIR TO SAMPLEDIR
## ##################################################

GAMMA = 1

## ##################################################
## STEP2 FIRST ASCAT RUN
## ##################################################
print("######### STEP2: FIRST ASCAT RUN ############")
ascat.bc  <-  ascat.loadData(fileLOGR,fileBAF,NULL, NULL, gender=GENDER,
                             chrs=paste0('chr',c(1:22,'X','Y')))
gg <- ascat.predictGermlineGenotypes(ascat.bc, platform = "AffySNP6")
BAF = BAF[rownames(ascat.bc$Tumor_LogR),]
LogR = LogR[rownames(ascat.bc$Tumor_LogR),]
## ##################################################
ascat.bc <- ascat.aspcf(ascat.bc, ascat.gg=gg, penalty = PENALTY, out.prefix = "first")
ascat.plot <- ascat.plotSegmentedData(ascat.bc, img.prefix = "first")
## ##################################################
ascat.output <- ascat.runAscat(ascat.bc, img.prefix = "first",gamma=GAMMA)
## ##################################################
save(ascat.output, file="ASCAT.output.first.Rda")
## ##################################################
save(ascat.bc, file="ASCAT.bc.first.Rda")
## ##################################################
#BAFPCfed <- as.data.frame(data.table::fread(paste0("first",SAMPLE,".BAF.PCFed.txt")))
# HAD TO CHANGE THIS
BAFPCFed <- ascat.bc$Tumor_BAF_segmented[[1]]
## ##################################################
## END STEP2 FIRST ASCAT RUN
## ##################################################


## ##################################################
## STEP2b FIRST ASCAT.sc RUN
## ##################################################
print("######### STEP2b: FIRST ASCATsc RUN ############")
duplicates <- unlist(lapply(unique(LogR[,1]),function(x) duplicated(LogR[LogR[,1]==x,2])))
keep <- !is.na(LogR[,3]) & !duplicates
## ##################################################
track <- getTrackForAll.snp6.v2(logr=LogR[keep,3],
                                 CHRS=paste0('chr',LogR[keep,1]),
                                 STARTS=LogR[keep,2],
                                 ENDS=LogR[keep,2]+1,
                                 allchr=paste0('chr',c(1:22,"X",'Y')),
                                 ascat.output=ascat.output)

## ##################################################
save(track,file="track.first.Rda")
## ##################################################

## ##################################################
solution <- searchGrid(track,
                      purs=ascat.output$aberrantcellfraction+seq(-0.04, 0.1, 0.01),
                      ploidies=ascat.output$psi+seq(-0.3,0.3,0.01),
                      maxTumourPhi=7,
                      gamma=GAMMA)
## ##################################################
save(solution,file="solution.first.Rda")
## ##################################################
profile <- getProfile(fitProfile(track,
                                 purity=solution$purity,
                                 ploidy=solution$ploidy,
                                 gamma=GAMMA),
                      CHRS=paste0('chr',c(1:22,"X",'Y')))
## ##################################################
nprofile <- annotateProfiles(profile, BAF, LogR, gg)
nprofile <- cbind(nprofile,
                  BAFconsider=considerBAF(nprofile[,"BAF"]))
## ##################################################
## END STEP2b FIRST ASCAT.sc RUN
## ##################################################



## ##################################################
## STEP3 RESCUE het SNPS in very imbalanced segments
## ##################################################
print("######### STEP3: RESCUE SNPs ############")
save.image("results-before-rescue.Rdata")
#newgg <- getmoreHetSNPs_where_depleted(gg, nprofile, BAF, BAFPCfed, hetProp=.2)
newgg <- mygetmoreHetSNPs_where_depleted(gg, nprofile, BAF, BAFPCFed,counts, hetProp=.015,pbin=0.7)
#table(newgg=newgg$germlinegenotypes,gg=gg$germlinegenotypes)
pdf(paste0("newgg-depletedSegs.pdf"),width=14)
colours = c("firebrick","navyblue")
colours = apply(col2rgb(colours),MARGIN=2,FUN=function(x) rgb(x[1]/255,x[2]/255,x[3]/255,0.3))
par(mar=c(5,5,1,1))
plot(x=1:nrow(BAF),y=BAF[,3],col=colours[newgg$germlinegenotypes+1],pch=".",
     xlab="SNP",ylab="BAF")
for(i in unique(BAF[,1]))
{
  start = which(BAF[,1]==i)[1]
  stop = rev(which(BAF[,1]==i))[1]
  abline(v=start)
  abline(v=stop)
  text(x=mean(c(start,stop)),y=0.75,labels=i)
}
dev.off()
## ##################################################
## END STEP3 RESCUE het SNPS in very imbalanced segments
## ##################################################



## ##################################################
## STEP4 SECOND ASCAT RUN
## ##################################################
print("######### STEP4: SECOND ASCAT RUN ############")
ascat.bc <- ascat.aspcf(ascat.bc, ascat.gg=newgg, penalty = PENALTY, out.prefix = "second")
ascat.plot <- ascat.plotSegmentedData(ascat.bc, img.prefix = "second")
## ##################################################
ascat.output <- ascat.runAscat(ascat.bc, img.prefix = "second",gamma=GAMMA)
## ##################################################
save(ascat.output, file="ASCAT.output.second.Rda")
## ##################################################
save(ascat.bc, file="ASCAT.bc.second.Rda")
## ##################################################
## ##################################################
## Just added this to write the output from the second ASCAT run to disk
## The run could end here and the remaining code could be skipped
write.table(ascat.output$segments_raw,
            file=paste0(SAMPLE,"_ASCAT_final_output.tsv"),
            sep="\t",col.names=T,row.names=F,quote=F)
## ##################################################
## END STEP4 SECOND ASCAT RUN
## ##################################################



## ##################################################
## STEP4b SECOND ASCAT.sc RUN
## ##################################################
## The following code does not have to be run. It will generate
## ASCAT.sc figures & profiles from the second segmentation run.
## ##################################################
## ##################################################
print("######### STEP4b: SECOND ASCATsc RUN ############")
duplicates <- unlist(lapply(unique(LogR[,1]),function(x) duplicated(LogR[LogR[,1]==x,2])))
keep <- !is.na(LogR[,3]) & !duplicates
## ##################################################
track <- getTrackForAll.snp6.v2(LogR[keep,3],
                                 CHRS=paste0("chr",LogR[keep,1]),
                                 STARTS=LogR[keep,2],
                                 ENDS=LogR[keep,2]+1,
                                 allchr=c(1:22,"X"),
                                 ascat.output=ascat.output)
## ##################################################
save(track,file="track.second.Rda")
## ##################################################

## ##################################################
aPur <- signif(ascat.output$aberrantcellfraction,2)
solution <- searchGrid(track,
                      purs=seq(max(0,aPur-0.04), min(aPur+0.2,1), 0.01),
                      ploidies=ascat.output$psi+seq(-0.3,0.3,0.01),
                      maxTumourPhi=7,
                      gamma=GAMMA)
## ##################################################
save(solution,file="solution.second.Rda")
## ##################################################
png("ASCAT_ASCAT.sc.sunrise.second.png",width=7,height=7, unit="in",res=300)
plotSunrise(solution)
dev.off()
## ##################################################
png("ASCATseg_ASCAT.sc.logr.fit.second.png",width=10,height=4, unit="in",res=300)
plotSolution(track,
             purity=solution$purity,
             ploidy=solution$ploidy,lwdSeg=2,ylim=c(0,15),
             gamma=GAMMA)
dev.off()
## ##################################################
profile <- getProfile(fitProfile(track,
                                 purity=solution$purity,
                                 ploidy=solution$ploidy,
                                 gamma=GAMMA),
                      CHRS=c(1:22,"X"))
## ##################################################
write.table(profile,
            file=paste0("ASCAT_ASCAT.sc.logr.fit.txt"),
            sep="\t",
            col.names=T,row.names=F,quote=F)
## ##################################################
## END STEP4b SECOND ASCAT.sc RUN
## ##################################################


## ##################################################
## END PIPELINE
## ##################################################


## ##################################################
q(save="no")
## ##################################################
