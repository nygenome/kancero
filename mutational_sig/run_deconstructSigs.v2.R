#! /nfs/sw/R/R-3.2.1/bin/R

# Run deconstructSigs
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1 2017-08-24
# Author: Rashesh Sanghvi
##################### /COPYRIGHT ###############################################
################################################################################

args<-commandArgs(trailingOnly=TRUE)
script<-strsplit(commandArgs(trailingOnly = FALSE)[4],"=")[[1]][2]
if (length(args) != 5){
    stop(paste("Usage:",script,"inputFile output_suffix BSgenome CustomFasta plotting"))
}
inputFile <- args[1];
extension <- args[2];
bsgenome <- args[3];
customfasta <- args[4];
plotting <- args[5]


library(deconstructSigs)
library(Biostrings)
#Loading the edited plotting function
source(plotting)
source("http://bioconductor.org/biocLite.R")
library(BSgenome)
print(bsgenome)
print(extension)
print(customfasta)
#Installing the requred bsgenome
if(!require(bsgenome,character.only=TRUE)){
    biocLite(toString(bsgenome))
}
library(bsgenome,character.only = TRUE)

#available.genomes()

#Generating trinucleotide count from the custom FASTA file
if(customfasta!='' && !is.na(customfasta)){
	a=readDNAStringSet(customfasta,format = 'fasta')
	custom.exome <- data.frame(rowSums(t(trinucleotideFrequency(a))))
	names <- row.names(custom.exome)
	for(i in names){
		if(strsplit(i,"")[[1]][2]=='A' || strsplit(i,"")[[1]][2]=='G'){
			tmp <- toString(reverseComplement(DNAString(i)))
			names[names==i] <- tmp
		}
	}
	row.names(custom.exome) <- NULL
	for(i in 1:length(row.names(tri.counts.exome))){
		indices <- which(names == row.names(tri.counts.exome)[i])
		count=0
		for(j in indices){
			count=count+custom.exome[j,]
		}
		tri.counts.exome[row.names(tri.counts.exome)[i],] <- count
	}
	print("Generated custom tri.counts.exome ")
}

inputName <- basename(inputFile);
print(inputFile)
dir <- dirname(inputFile);
input <- read.table(inputFile, colClasses=c("Sample"="character", "chr"="character"),header=TRUE, sep='\t')

if (bsgenome=="BSgenome.Hsapiens.UCSC.hg19"){
	bsg <- BSgenome.Hsapiens.UCSC.hg19
}else if(bsgenome=="BSgenome.Hsapiens.UCSC.hg38"){
	bsg <- BSgenome.Hsapiens.UCSC.hg38
}

##Generating trinucleotide count from the appropriate BSgenome
# note that BSgenome adjusts for any chr/no-chr prefix issues
chr <- c("chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY")
ref_seq <- getSeq(bsg, chr)
custom.genome <- data.frame(rowSums(t(trinucleotideFrequency(ref_seq))))
names <- row.names(custom.genome)
for(i in names){
	if(strsplit(i,"")[[1]][2]=='A' || strsplit(i,"")[[1]][2]=='G'){
		tmp <- toString(reverseComplement(DNAString(i)))
		names[names==i] <- tmp
	}
}
row.names(custom.genome) <- NULL
for(i in 1:length(row.names(tri.counts.genome))){
	indices <- which(names == row.names(tri.counts.genome)[i])
	count=0
	for(j in indices){
		count=count+custom.genome[j,]
	}
	tri.counts.genome[row.names(tri.counts.genome)[i],] <- count
}

sigs.input <- mut.to.sigs.input(mut.ref = input, sample.id = "Sample", chr = "chr", pos = "pos", ref = "ref", alt = "alt", bsg = bsg)

if(customfasta!='' && !is.na(customfasta)){
	norm="exome2genome"
}

print(norm)

sampleNames <- rownames(sigs.input)
for (samp in sampleNames) {
	print(samp)
	sample = whichSignatures(tumor.ref = sigs.input, signatures.ref = signatures.cosmic, sample.id = samp, contexts.needed = TRUE, tri.counts.method = norm) #, signature.cutoff = 0.00
	png(paste(paste(dir,samp,sep ="/"),extension,"png",sep ="."),width = 10*300, height = 10*300, res = 300)
	plotSignatures(sample)
	dev.off()
	# If old files exist then rename them with ".old.txt" suffix
	if (file.exists(paste(paste(dir,samp,sep ="/"),extension,"txt",sep ="."))){
		file.rename(paste(paste(dir,samp,sep ="/"),extension,"txt",sep ="."), paste(paste(dir,samp,sep ="/"),extension,"old.txt",sep ="."))
	}
    # Reconstructed mutational profile
    write.table(sample$product, file = paste(paste(dir,samp,sep ="/"),extension,"reconstructed","txt",sep ="."), append = FALSE, sep="\t", col.names=TRUE)
    # input
	write.table(sigs.input,file = paste(paste(dir,samp,sep ="/"),extension,"input","txt",sep ="."), append = FALSE, sep="\t", col.names=TRUE)
    # SSE between mutational profile and reconstructed mutational profile
	write.table(sample$diff,file = paste(paste(dir,samp,sep ="/"),extension,"diff","txt",sep ="."), append = FALSE, sep="\t", col.names=TRUE)
    # Weights for each signature
	write.table(sample$weights,file = paste(paste(dir,samp,sep ="/"),extension,"txt",sep ="."), append = FALSE, sep="\t", col.names=TRUE)
    # Tumor mutational profile : trinucleotidecounts
	write.table(sample$tumor,file = paste(paste(dir,samp,sep ="/"),extension,"trinucleotidecounts","txt",sep ="."), append = FALSE, sep="\t", col.names=TRUE)
}
