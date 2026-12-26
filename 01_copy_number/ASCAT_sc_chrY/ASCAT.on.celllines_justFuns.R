# Author: Chris Steele

## ######################################
## ##################################################
library(ASCAT.sc)
library(ASCAT)
## ##################################################


## FUNCTION DEFINITIONS
## ##################################################
## Need to overwrite predictGermline with new recipe for AffySNP6
ascat.predictGermlineGenotypes <- function (ASCATobj, platform = "AffySNP6", img.dir = ".", img.prefix = "")
{
    require(ASCAT)
    Homozygous = matrix(nrow = dim(ASCATobj$Tumor_LogR)[1], ncol = dim(ASCATobj$Tumor_LogR)[2])
    colnames(Homozygous) = colnames(ASCATobj$Tumor_LogR)
    rownames(Homozygous) = rownames(ASCATobj$Tumor_LogR)
    if (platform == "Custom10k") {
        maxHomozygous = 0.05
        proportionHetero = 0.59
        proportionHomo = 0.38
        proportionOpen = 0.02
        segmentLength = 20
    }
    else if (platform == "Illumina109k") {
        maxHomozygous = 0.05
        proportionHetero = 0.35
        proportionHomo = 0.6
        proportionOpen = 0.02
        segmentLength = 20
    }
    else if (platform == "IlluminaCytoSNP") {
        maxHomozygous = 0.05
        proportionHetero = 0.28
        proportionHomo = 0.62
        proportionOpen = 0.03
        segmentLength = 100
    }
    else if (platform == "Illumina610k") {
        maxHomozygous = 0.05
        proportionHetero = 0.295
        proportionHomo = 0.67
        proportionOpen = 0.015
        segmentLength = 30
    }
    else if (platform == "Illumina660k") {
        maxHomozygous = 0.05
        proportionHetero = 0.295
        proportionHomo = 0.67
        proportionOpen = 0.015
        segmentLength = 30
    }
    else if (platform == "Illumina700k") {
        maxHomozygous = 0.05
        proportionHetero = 0.295
        proportionHomo = 0.67
        proportionOpen = 0.015
        segmentLength = 30
    }
    else if (platform == "Illumina1M") {
        maxHomozygous = 0.05
        proportionHetero = 0.22
        proportionHomo = 0.74
        proportionOpen = 0.02
        segmentLength = 100
    }
    else if (platform == "Illumina2.5M") {
        maxHomozygous = 0.05
        proportionHetero = 0.21
        proportionHomo = 0.745
        proportionOpen = 0.03
        segmentLength = 100
    }
    else if (platform == "IlluminaOmni5") {
        maxHomozygous = 0.05
        proportionHetero = 0.13
        proportionHomo = 0.855
        proportionOpen = 0.01
        segmentLength = 100
    }
    else if (platform == "Affy10k") {
        maxHomozygous = 0.04
        proportionHetero = 0.355
        proportionHomo = 0.605
        proportionOpen = 0.025
        segmentLength = 20
    }
    else if (platform == "Affy100k") {
        maxHomozygous = 0.05
        proportionHetero = 0.27
        proportionHomo = 0.62
        proportionOpen = 0.09
        segmentLength = 30
    }
    else if (platform == "Affy250k_sty") {
        maxHomozygous = 0.05
        proportionHetero = 0.26
        proportionHomo = 0.66
        proportionOpen = 0.05
        segmentLength = 50
    }
    else if (platform == "Affy250k_nsp") {
        maxHomozygous = 0.05
        proportionHetero = 0.26
        proportionHomo = 0.66
        proportionOpen = 0.05
        segmentLength = 50
    }
    else if (platform == "AffySNP6") { ## CHANGED TO BE MORE STRINGENT
        maxHomozygous = 0.15
        proportionHetero = 0.25
        proportionHomo = 0.67
        proportionOpen = 0.04
        segmentLength = 300
    }
    else if (platform == "AffyOncoScan") {
        maxHomozygous = 0.04
        proportionHetero = 0.355
        proportionHomo = 0.605
        proportionOpen = 0.025
        segmentLength = 30
    }
    else if (platform == "AffyCytoScanHD") {
        maxHomozygous = 0.14
        proportionHetero = 0.32
        proportionHomo = 0.6
        proportionOpen = 0.03
        segmentLength = 300
    }
    else if (platform == "HumanCNV370quad") {
        maxHomozygous = 0.05
        proportionHetero = 0.295
        proportionHomo = 0.67
        proportionOpen = 0.015
        segmentLength = 20
    }
    else if (platform == "HumanCore12") {
        maxHomozygous = 0.05
        proportionHetero = 0.295
        proportionHomo = 0.67
        proportionOpen = 0.015
        segmentLength = 20
    }
    else if (platform == "HumanCoreExome24") {
        maxHomozygous = 0.05
        proportionHetero = 0.175
        proportionHomo = 0.79
        proportionOpen = 0.02
        segmentLength = 100
    }
    else if (platform == "HumanOmniExpress12") {
        maxHomozygous = 0.05
        proportionHetero = 0.295
        proportionHomo = 0.67
        proportionOpen = 0.015
        segmentLength = 100
    }
    else if (platform == "IlluminaOmniExpressExome") {
        maxHomozygous = 0.05
        proportionHetero = 0.35
        proportionHomo = 0.6
        proportionOpen = 0.03
        segmentLength = 100
    }
    else {
        print("Error: platform unknown")
    }
  failedarrays = NULL
    for (i in 1:dim(ASCATobj$Tumor_LogR)[2]) {
        Tumor_BAF_noNA = ASCATobj$Tumor_BAF[!is.na(ASCATobj$Tumor_BAF[,
            i]), i]
        names(Tumor_BAF_noNA) = rownames(ASCATobj$Tumor_BAF)[!is.na(ASCATobj$Tumor_BAF[,
            i])]
        Tumor_LogR_noNA = ASCATobj$Tumor_LogR[names(Tumor_BAF_noNA),
            i]
        names(Tumor_LogR_noNA) = names(Tumor_BAF_noNA)
        chr_noNA = list()
        prev = 0
        for (j in 1:length(ASCATobj$chr)) {
            chrke = ASCATobj$chr[[j]]
            next2 = prev + sum(!is.na(ASCATobj$Tumor_BAF[chrke,
                i]))
            chr_noNA[[j]] = (prev + 1):next2
            prev = next2
        }
        ch_noNA = list()
        prev = 0
        for (j in 1:length(ASCATobj$ch)) {
            chrke = ASCATobj$ch[[j]]
            next2 = prev + sum(!is.na(ASCATobj$Tumor_BAF[chrke,
                i]))
            ch_noNA[[j]] = (prev + 1):next2
            prev = next2
        }
        tbsam = Tumor_BAF_noNA
        bsm = ifelse(tbsam < 0.5, tbsam, 1 - tbsam)
        homoLimit = max(sort(bsm)[round(length(bsm) * proportionHomo)],
            maxHomozygous)
        if (homoLimit > 0.25) {
            failedarrays = c(failedarrays, ASCATobj$samples[i])
        }
        Hom = ifelse(bsm < homoLimit, T, NA)
        Homo = sum(Hom == T, na.rm = T)
        Undecided = sum(is.na(Hom))
        extraHetero = round(min(proportionHetero * length(Tumor_BAF_noNA),
            Undecided - proportionOpen * length(Tumor_BAF_noNA)))
        Hetero = 0
        if (extraHetero > 0) {
            allProbes = 1:length(Tumor_BAF_noNA)
            nonHomoProbes = allProbes[is.na(Hom) | Hom == F]
            lowestDist = NULL
            bsmHNA = bsm
            bsmHNA[!is.na(Hom) & Hom] = NA
            for (chrke in chr_noNA) {
                chrNonHomoProbes = intersect(nonHomoProbes, chrke)
                if (length(chrNonHomoProbes) > 5) {
                  segmentLength2 = min(length(chrNonHomoProbes) -
                    1, segmentLength)
                  chrNonHomoProbesStartWindowLeft = c(rep(NA,
                    segmentLength2), chrNonHomoProbes[1:(length(chrNonHomoProbes) -
                    segmentLength2)])
                  chrNonHomoProbesEndWindowLeft = c(NA, chrNonHomoProbes[1:(length(chrNonHomoProbes) -
                    1)])
                  chrNonHomoProbesStartWindowRight = c(chrNonHomoProbes[2:length(chrNonHomoProbes)],
                    NA)
                  chrNonHomoProbesEndWindowRight = c(chrNonHomoProbes[(segmentLength2 +
                    1):length(chrNonHomoProbes)], rep(NA, segmentLength2))
                  chrNonHomoProbesStartWindowMiddle = c(rep(NA,
                    segmentLength2/2), chrNonHomoProbes[1:(length(chrNonHomoProbes) -
                    segmentLength2/2)])
                  chrNonHomoProbesEndWindowMiddle = c(chrNonHomoProbes[(segmentLength2/2 +
                    1):length(chrNonHomoProbes)], rep(NA, segmentLength2/2))
                  chrLowestDist = NULL
                  for (probeNr in 1:length(chrNonHomoProbes)) {
                    probe = chrNonHomoProbes[probeNr]
                    if (!is.na(chrNonHomoProbesStartWindowLeft[probeNr]) &
                      !is.na(chrNonHomoProbesEndWindowLeft[probeNr])) {
                      medianLeft = median(bsmHNA[chrNonHomoProbesStartWindowLeft[probeNr]:chrNonHomoProbesEndWindowLeft[probeNr]],
                        na.rm = T)
                    }
                    else {
                      medianLeft = NA
                    }
                    if (!is.na(chrNonHomoProbesStartWindowRight[probeNr]) &
                      !is.na(chrNonHomoProbesEndWindowRight[probeNr])) {
                      medianRight = median(bsmHNA[chrNonHomoProbesStartWindowRight[probeNr]:chrNonHomoProbesEndWindowRight[probeNr]],
                        na.rm = T)
                    }
                    else {
                      medianRight = NA
                    }
                    if (!is.na(chrNonHomoProbesStartWindowMiddle[probeNr]) &
                      !is.na(chrNonHomoProbesEndWindowMiddle[probeNr])) {
                      medianMiddle = median(c(bsmHNA[chrNonHomoProbesStartWindowMiddle[probeNr]:chrNonHomoProbesEndWindowLeft[probeNr]],
                        bsmHNA[chrNonHomoProbesStartWindowRight[probeNr]:chrNonHomoProbesEndWindowMiddle[probeNr]]),
                        na.rm = T)
                    }
                    else {
                      medianMiddle = NA
                    }
                    chrLowestDist[probeNr] = min(abs(medianLeft -
                      bsm[probe]), abs(medianRight - bsm[probe]),
                      abs(medianMiddle - bsm[probe]), Inf, na.rm = T)
                  }
                }
                else {
                  chrLowestDist = NULL
                  if (length(chrNonHomoProbes) > 0) {
                    chrLowestDist[1:length(chrNonHomoProbes)] = 1
                  }
                }
                lowestDist = c(lowestDist, chrLowestDist)
            }
            lowestDistUndecided = lowestDist[is.na(Hom[nonHomoProbes])]
            names(lowestDistUndecided) = names(Tumor_LogR_noNA)[nonHomoProbes[is.na(Hom[nonHomoProbes])]]
            sorted = sort(lowestDistUndecided)
            Hom[names(sorted[1:min(length(sorted), extraHetero)])] = F
            Hetero = sum(Hom == F, na.rm = T)
            Homo = sum(Hom == T, na.rm = T)
            Undecided = sum(is.na(Hom))
        }
        png(filename = file.path(img.dir, paste(img.prefix, "tumorSep",
            colnames(ASCATobj$Tumor_LogR)[i], ".png", sep = "")),
            width = 2000, height = 500, res = 200)
        title = paste(paste(colnames(ASCATobj$Tumor_BAF)[i],
            Hetero), Homo)
        ascat.plotGenotypes(ASCATobj, title, Tumor_BAF_noNA,
            Hom, ch_noNA)
        dev.off()
        ## Hom[is.na(Hom)] = T ## COMMENTED OUT
        Homozygous[names(Hom), i] = Hom
    }
    return(list(germlinegenotypes = Homozygous, failedarrays = failedarrays))
}


my.smooth.CNA <- function (x,chrs, ## hack from DNAcopy for smoothing logr
                           smooth.region = 10, outlier.SD.scale = 4, smooth.SD.scale = 2,
                           trim = 0.025)
{
    require(DNAcopy)
    chrom <- chrs
    uchrom <- unique(chrom)
    genomdat <- x
    ina <- which(is.finite(genomdat))
    trimmed.SD <- sqrt(DNAcopy:::trimmed.variance(genomdat[ina], trim))
    outlier.SD <- outlier.SD.scale * trimmed.SD
    smooth.SD <- smooth.SD.scale * trimmed.SD
    k <- smooth.region
    n <- length(genomdat[ina])
    cfrq <- diff(c(which(!duplicated(chrom[ina])), n + 1))
    nchr <- length(cfrq)
    smoothed.data <- .Fortran("smoothLR", as.integer(n),
                              as.double(genomdat[ina]), as.integer(nchr), as.integer(cfrq),
                              sgdat = double(n), as.integer(k), as.double(outlier.SD),
                              as.double(smooth.SD), PACKAGE = "DNAcopy")$sgdat
    x[ina] <- smoothed.data
    x
}


## Function to use ASCAT segments for ASCAT.sc
getTrackForAll.snp6.v2 <- function (logr,
                                    CHRS,
                                    STARTS,
                                    ENDS,
                                    allchr = ALLCHR,
                                    ascat.output)
{
    require(GenomicRanges)
    segraw <- ascat.output$segments_raw
    ## smoothed <- my.smooth.CNA(logr, chrs=CHRS)
    smoothed <- logr
    lT <- lapply(allchr, function(chr) {
        cond <- CHRS == paste0("chr", chr)
        data.frame(start = STARTS[cond], end = ENDS[cond], records = logr[cond],
            fitted = logr[cond], smoothed = smoothed[cond])
    })
    lSe <- lapply(allchr, function(chr) {
        cond <- CHRS == paste0("chr", chr)
        list(starts = STARTS[cond], ends = ENDS[cond])
    })
    getSegs <- function(logr,chr,start,end, segraw)
    {
        if(chr==23) chr <- "X"
        keep1 <- gsub("chr","",segraw[,"chr"])==unique(gsub("chr","",chr))
        gr1 <- GRanges(gsub("chr","",segraw[keep1,"chr"]),
                       IRanges(segraw[keep1,"startpos"],
                               segraw[keep1,"endpos"]))
        gr2 <- GRanges(gsub("chr","",chr),
                       IRanges(start,end))
        ovs <- findOverlaps(gr1,gr2)
        data <- data.frame(chrom=chr,
                           maploc=start,
                           Sample.1=logr)
        output <- data.frame(ID="Sample.1",
                             chrom=chr,
                             loc.start=segraw[keep1,"startpos"],
                             loc.end=segraw[keep1,"endpos"],
                             num.mark=0,
                             seg.mean=NA)
        means <- tapply(1:length(ovs),queryHits(ovs),function(x) mean(logr[subjectHits(ovs)],na.rm=T))
        nmarks <- tapply(1:length(ovs),queryHits(ovs),function(x) length(x))
        output[as.numeric(names(means)),"num.mark"] <- nmarks
        output[as.numeric(names(means)),"seg.mean"] <- means
        list(data=data,
             output=output)
    }
    lSegs <- lapply(1:length(lT), function(x) {
      print(x)
        require(DNAcopy)
        cat(".")
        segments <- getSegs(lT[[x]]$smoothed, chr = gsub('^chr','',unique(CHRS)[x]),
                             lSe[[x]]$starts, lSe[[x]]$ends, segraw)
    })
    names(lSegs) <- gsub('^chr','',unique(CHRS))#paste0(1:length(lT))
    tracks <- list(lCTS = lT, lSegs = lSegs)
    return(tracks)
}

## plotSolution for ASCAT.sc
plotSolution <- function (tracksSingle, purity, ploidy, lwdSeg = 2, ylim = c(0, 8),
                          gamma = 1, ismale = F, isPON = F, colFit = rgb(0.756,0.494, 0.756), ...)
{
    meansSeg <- fitProfile(tracksSingle, purity, ploidy, gamma = gamma,
        ismale = ismale, isPON = isPON)
    tracksSingle <- normaliseByPloidy(tracksSingle)
    breaks <- c(0, cumsum(sapply(tracksSingle$lSegs, function(x) max(x$output$loc.end))/1e+06))
    plot(0, 0, col = rgb(0, 0, 0, 0), xaxt = "n", yaxt = "n",
        xlim = c(0, max(breaks)), xlab = "Genomic Position",
        ylab = "Total copy number", frame = F, ylim = ylim, ...)
    axis(side = 2)
    for (i in 1:length(tracksSingle$lSegs)) {
        segments(tracksSingle$lCTS[[i]]$start/1e+06 + breaks[i],
            transform_bulk2tumour(tracksSingle$lCTS[[i]]$smoothed,
                purity, ploidy, gamma = gamma, ismale = ismale,
                isPON = isPON, isX = i == 23), tracksSingle$lCTS[[i]]$end/1e+06 +
                breaks[i], transform_bulk2tumour(tracksSingle$lCTS[[i]]$smoothed,
                purity, ploidy, gamma = gamma, ismale = ismale,
                isPON = isPON, isX = i == 23), col = rgb(0.7,
                0.7, 0.7, 0.6))
        segments(tracksSingle$lSegs[[i]]$output$loc.start/1e+06 +
            breaks[i], transform_bulk2tumour(sapply(meansSeg[[i]],
            function(x) x$mu), purity, ploidy, gamma = gamma,
            ismale = ismale, isPON = isPON, isX = i == 23), tracksSingle$lSegs[[i]]$output$loc.end/1e+06 +
            breaks[i], transform_bulk2tumour(sapply(meansSeg[[i]],
            function(x) x$mu), purity, ploidy, gamma = gamma,
            ismale = ismale, isPON = isPON, isX = i == 23), lwd = lwdSeg,
            col = rgb(0.4, 0.4, 0.4, 0.4))
        segments(tracksSingle$lSegs[[i]]$output$loc.start/1e+06 +
            breaks[i], round(sapply(meansSeg[[i]], function(x) x$roundmu)),
            tracksSingle$lSegs[[i]]$output$loc.end/1e+06 + breaks[i],
            round(sapply(meansSeg[[i]], function(x) x$roundmu)),
            lwd = 2.5, col = colFit)
    }
    abline(v = breaks, lwd = 1, lty = 2, col = rgb(0.6, 0.6,
        0.6, 0.4))
    abline(h = 1:50, lwd = 1, lty = 2, col = rgb(0.6, 0.6, 0.6,
        0.2))
    text(x = breaks[2:length(breaks)] - 25, y = max(ylim), names(breaks)[2:length(breaks)],
        cex = 0.4)
    mtext(side = 3, paste0("purity=", signif(purity, 2), "; average ploidy=",
        signif(ploidy, 2), "; tumor ploidy=", signif(getTumourPhi(ploidy,
            purity), 2)))
}

## add BAF/LogR and density het SNPs to ASCAT profile
annotateProfiles <- function(profile, BAF, LogR, gg)
{
    library(GenomicRanges)
    grProf <- GRanges(profile[,1],IRanges(as.numeric(profile[,2]),
                                          as.numeric(profile[,3])))
    grBAF <-  GRanges(BAF[,1],IRanges(BAF[,2],BAF[,2]))
    ovs <- findOverlaps(grProf,grBAF)
    sizes <- as.numeric(profile[,"end"])-as.numeric(profile[,"start"])
    profile <- cbind(as.data.frame(profile),
                     sizes=sizes,
                     Nprobes=as.numeric(NA),
                     Nkept=as.numeric(NA),
                     MeanProbes=as.numeric(NA),
                     BAF=as.numeric(NA),
                     LogR=as.numeric(NA))
    BAFs <- tapply(1:length(ovs),queryHits(ovs),function(x)
    {
        keep <- 1:nrow(BAF)%in%subjectHits(ovs)[x]
        keep <- which(keep & gg$germlinegenotypes[,1])
        med <- median(BAF[keep,3],na.rm=T)
        return(med)
    })
    LogRs <- tapply(1:length(ovs),queryHits(ovs),function(x)
    {
        med <- median(LogR[subjectHits(ovs)[x],3],na.rm=T)
        med
    })
    Nprobes <- tapply(1:length(ovs),queryHits(ovs),function(x)
    {
        sum(!is.na(BAF[subjectHits(ovs)[x],3]))
    })
    Nkept <- tapply(1:length(ovs),queryHits(ovs),function(x)
    {
        sum(!is.na(BAF[subjectHits(ovs)[x],3]) & !gg$germlinegenotypes[subjectHits(ovs)[x],1],na.rm=T)
    })
    profile[as.numeric(names(BAFs)),"BAF"] <- BAFs
    profile[as.numeric(names(LogRs)),"LogR"] <- LogRs
    profile[as.numeric(names(Nprobes)),"Nprobes"] <- Nprobes
    profile[as.numeric(names(Nkept)),"Nkept"] <- Nkept
    profile[,"MeanProbes"] <- profile[,"Nprobes"]/sizes
    profile[,"MeanProbesKept"] <- profile[,"Nkept"]/sizes
    profile
}

## useful function for BAF prioritisation
considerBAF <- function(BAF, threshold=.2)
{
    sapply(BAF,function(x) if(is.na(x)) return(NA) else if(abs(x-.5)<threshold) return(x) else return(NA))
}

## main function for rescuing SNPs in the very imbalanced segments
getmoreHetSNPs_where_depleted <- function(gg, nprofile, BAF, BAFPCfed, hetProp=.2)
{
    require(GenomicRanges)
    rownames(BAFPCfed) <- BAFPCfed[,1]
    BAF <- BAF[grepl("SNP",rownames(BAF)),]
    grBAF <- GRanges(BAF[,1],IRanges(BAF[,2],BAF[,2]))
    grProf <- GRanges(nprofile[,1],
                      IRanges(as.numeric(as.character(nprofile[,2])),
                              as.numeric(as.character(nprofile[,3]))))
    ovs <- findOverlaps(grProf,grBAF)
    props <- nprofile$MeanProbesKept/nprofile$MeanProbes
    wwDepleted <- which(props<hetProp)
    okRetrieve <- !is.na(gg$germlinegenotypes[,1])
    for(ww in wwDepleted)
    {
        wwBAFinDepleted <- subjectHits(ovs)[queryHits(ovs)==ww]
        prop <- props[ww]
        medianBAF <- median(BAFPCfed[rownames(BAFPCfed)%in%rownames(BAF)[wwBAFinDepleted],2],na.rm=T)
        try({
            if(!is.null(medianBAF))
                if(!is.na(medianBAF))
                    if(medianBAF>.75)
                    {
                        bbunsorted <- BAF[wwBAFinDepleted,3]
                        bbunsorted <- ifelse(bbunsorted<.5,1-bbunsorted,bbunsorted)
                        orderbb <- order(bbunsorted,decreasing=F)
                        extra <- wwBAFinDepleted[orderbb]
                        inds <- 1:round(length(wwBAFinDepleted)*(hetProp)-prop)
                        keep <- rownames(BAF)[extra]%in%rownames(gg$germlinegenotypes)[okRetrieve]
                        rr <- rownames(BAF)[extra][keep][inds]
                        gg$germlinegenotypes[rownames(gg$germlinegenotypes)%in%rr,1] <- F
                    }
        })
    }
    gg
}


isHet <- function(x, pbin=0.01, probHom=.99)
{
  !any(pbinom(unlist(x),size=sum(x),prob=probHom,log.p=F)>pbin)
}

mygetmoreHetSNPs_where_depleted <- function(gg, nprofile, BAF, BAFPCfed, counts, hetProp=.015,pbin=0.7)
{
  require(GenomicRanges)
  rownames(BAFPCfed) <- BAFPCfed[,1]
  #BAF <- BAF[grepl("SNP",rownames(BAF)),]
  grBAF <- GRanges(BAF[,1],IRanges(BAF[,2],BAF[,2]))
  grProf <- GRanges(nprofile[,1],
                    IRanges(as.numeric(as.character(nprofile[,2])),
                            as.numeric(as.character(nprofile[,3]))))
  ovs <- findOverlaps(grProf,grBAF)
  props <- nprofile$MeanProbesKept/nprofile$MeanProbes
  wwDepleted <- which(props<hetProp)
  #okRetrieve <- !is.na(gg$germlinegenotypes[,1])
  for(ww in wwDepleted)
  {
    wwBAFinDepleted <- subjectHits(ovs)[queryHits(ovs)==ww]
    prop <- props[ww]
    #medianBAF <- median(BAFPCfed[rownames(BAFPCfed)%in%rownames(BAF)[wwBAFinDepleted],2],na.rm=T)
    medianBAF <- median(BAF[wwBAFinDepleted,3],na.rm=T)
    try({
      if(!is.null(medianBAF))
        if(!is.na(medianBAF))
          if(medianBAF>.9)
          {
            todo = rownames(BAF)[wwBAFinDepleted]
            gg$germlinegenotypes[todo,1]=!apply(counts[todo,],MARGIN=1,FUN=isHet,pbin=pbin)
          }
    })
  }
  gg
}
## ##################################################
## END FUNCTION DEFINITIONS
## ##################################################


