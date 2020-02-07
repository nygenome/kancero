#! /nfs/sw/R/R-3.2.1/bin/Rscript

# Run FACETs facets_version at this location runs facetsv0.5.5
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 2 2018-01-21
# Author: Rashesh Sanghvi and Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################

options(error=traceback)
options(show.error.locations = TRUE)
options(scipen = 999)
library(facets)
library(plyr)

# check if .Random.seed exists
seedexists <- exists(".Random.seed")
# save seed
if(seedexists) oldSeed <- .Random.seed
# Alway use the same random seed
set.seed(0xfade)

args <- commandArgs(TRUE)
inputFile <- args[1] # the counts file counts_txt
#ndep <- args[2]
#preproc_cval <- args[3]
#proc_cval <- args[4]
sampname <- args[2]
#vcfname <- args[6] # not used?
outdir <- args[3]
genomebuild <- args[4]
#snpnbhd <- args[8]
# Exome parameters
ndep <- 35
preproc_cval <- 25
proc_cval <- 150
snpnbhd <- 250
facets_version <- paste(packageVersion("facets"), collapse = "")

sample <- sampname
sampname <- paste(outdir,sampname,sep ="/")
suffix <- paste(c("cnv.facets.v", facets_version), collapse = "")
#print(suffix)
rcmat = readSnpMatrix(inputFile)
xx = preProcSample(rcmat, ndepth=as.numeric(ndep), cval=as.numeric(preproc_cval), snp.nbhd=as.numeric(snpnbhd), gbuild=genomebuild)
rm(rcmat)

oo=procSample(xx,cval=as.numeric(proc_cval))
# write outputs
write.table(oo$out,file = paste(sampname,"procSample-out",suffix,"txt",sep ="."), sep="\t", col.names=TRUE, row.names=FALSE)
write.table(oo$jointseg,file = paste(sampname,"procSample-jseg",suffix,"txt",sep ="."), sep="\t", col.names=TRUE, row.names=FALSE)
rm(xx)

fit=emcncf2(oo)
# write purity ploidy file
write(paste("Sample","dipLogR","Purity","Ploidy", sep ="\t"),file = paste(sampname,"purity_ploidy",suffix,"txt",sep ="."), append = FALSE, sep="\t")
write(paste(sample, print(fit$dipLogR), print(fit$purity), print(fit$ploidy), sep ="\t"),file = paste(sampname,"purity_ploidy",suffix,"txt",sep ="."), append = TRUE, sep="\t")


#outputplot
png(filename=paste(sampname,suffix,"png",sep ="."))
plotSample(x=oo,emfit=fit, plot.type="both")
dev.off()

# write main deliverable outputFile
fit$cncf$chrom <- mapvalues(fit$cncf$chrom, from=unique(fit$cncf$chrom), to=oo$chromlevels)
write.table(format(fit$cncf, scientific=FALSE),file = paste(sampname,suffix,"txt",sep ="."), sep="\t", col.names=TRUE, row.names=FALSE, quote=FALSE)


# Reset to previous random seed
if(seedexists) .Random.seed <- oldSeed
