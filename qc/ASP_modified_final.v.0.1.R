# Program Name:  AutoCorrelation Scanning Profile
#   Description: Autocorrelation scanning is used to depict possible patterns in DNA copy number profiles.
#                During each scanning, it could naturally lead to a new signal profile with some peaks and 
#                many unchanged regions for each tested sample, which will contribute to accessing the dependence
#                of measurement erros between neighboring probes.
#     Author(s): Liangcai Zhang and Li Zhang
#    Contact(s): zhangliangcai2008@gmail.com; lzhangli@mdanderson.org 
#Latest revised: 2013-1-20
# version 0.1
# Availability: Source codes written in R programming language are available freely.
# Copyright @ MD Anderson Cancer Center
args <- commandArgs(TRUE)
#####################################################################################
############            combine annotation and geo information           ############
#####################################################################################
combine.parse <- function(infile.anno, infile.geo){ # infile.anno="annotation.csv"
  ## annotation file
  anno = read.table(infile.anno, sep=',', skip=0, header=T)[,c(1,9,10)];  # id, chr, pos
  anno = anno[!anno[,1]=="M"]
  anno = anno[!anno[,1]=="XY"]
  anno = anno[!anno[,1]==NA]
  anno = anno[!anno[,1]=="---"]
  anno = anno[!anno[,1]==""]
  chr = sub("X", "23", anno[,1])
  chr = sub("Y", "24", chr) 
  chr = as.numeric(chr)
  tmp.anno = anno[order(chr, pos),] # get ordered annotation list
  ## read data matrix
  cnv = read.table("input.txt", header=T, sep="\t");
  ## combine cnv matrix and annotations
  combine.cnv = merge(tmp.anno, cnv, by.x=1, by.y=1, sort=F)
  ### output combined file.
  out.f= paste('combin', infile.geo, sep='.')
  write.table(out.f, combine.cnv, sep="\t", row.names=F)
}

#####################################################################################
################                autocor method                     ##################
#####################################################################################
autocor <- function(profile, w=100, s=1, method=c("pearson")) {
  y=rep(0, floor(w/2))
  for(curI in s:(length(profile)-w)) {
    curJ <- curI + 1
    corResult <- cor(profile[curI:(curI+w)], profile[curJ:(curJ+w)], me = method)
    y <- c(y, corResult[1])
  } 
  return (y)
}

#####################################################################################
###############          plot chromosome lines FUNCTION              ################
#####################################################################################
plot.chr <- function(vector.chr, show.tick=TRUE, show.label=FALSE) {
  x=c(as.character(vector.chr[-1]),as.character(vector.chr[length(vector.chr)]))
  chr.lines=(1:length(vector.chr))[x !=vector.chr]
  chr.lines = c(chr.lines, length(vector.chr)) # last line
  for( b in chr.lines) abline(v=b,col='gray',lty=1)
  abline(v=1, col='gray', lty=1) # first line
  Lp = c(1,chr.lines[-length(chr.lines)])
  chr.lines=ceiling((Lp+chr.lines)/2)
  chr.labels = as.character((1:length(chr.lines))[c(1:13,15,17,20)])
  chr.labels=c(chr.labels, 'X','')
  chr.pos = chr.lines[(1:length(chr.lines))[-c(14,16,18,19,21,22)]]
  if(show.label)  title(xlab='Chromosome',font.lab=2)
  if(show.tick)mtext(chr.labels,side=1, at=chr.pos, font=2)
}

#####################################################################################
###################         AutoCorrelation Scanning                 ################
#####################################################################################
# combine.file = input file; binning.win = window size of run binning method
autocor.scan <- function (combine.file, binning.win=1, sample_name){
  cnv <- read.delim(combine.file, header = T, comment.char = ""); # cnv.id, chr, pos, log.r
  for(k in 4:ncol(cnv)){
    chr = cnv[, 2]
    cnv= cnv[is.na(chr)==F & is.na(cnv[,3])==F & is.na(cnv[,k])==F,]
    chr= as.numeric(cnv[,2])
    stopifnot(is.numeric(chr))
    x=log2(cnv[,k])
    #run binning method to reduce noise introduced by local copy number  
    #x1 = apply(matrix(x, ncol=2, byrow=T),1, mean); x = x1
    bin.vector = runmed(x,binning.win);
    #x=bin.vector
    x=bin.vector[seq(1,length(bin.vector),binning.win)]
    chr=chr[seq(1,length(bin.vector),binning.win)]
    win.scanning=100          # scanning window size 
    
    dy = autocor(x,w=win.scanning,s=1) # auto-correlation
    medianDy = median(dy, na.rm = TRUE);
    write(medianDy, file = paste(sample_name,".autocorroutput.",binning.win,".",win.scanning,".txt",sep=''),sep='\t');
    #prefix = sub(".CEL.pimg", "", colnames(cnv)[k])         
    png(paste(c("pearson_"), sample_name,'.',binning.win,'.',win.scanning,'.png', sep='')) 
    mainName = paste(sample_name, ' (binning.win = ', binning.win, ') - median = ', medianDy, sep='')
    par(mfrow=c(2,1))
    plot(x, pch='.', ylim=c(-4,4), main=mainName, col=chr%%2+1, xlab='', ylab='normalized coverage',xaxt='n')
    plot.chr(chr);
    lines(runmed(x,101,endrule="constant"), col='green')
    plot(dy, pch='.', ylim=c(-.3,1),col=chr%%2+1, xlab='Chromosome', ylab='Auto Cor',xaxt='n')
#    write.table(dy, "sample_name.autocorroutput.txt",sep='\t');
    plot.chr(chr);   
    y =sample(runmed(x,101,endrule="constant")-x)
    dy1=autocor(y,w=win.scanning,s=1,method=c("pearson")); 
#    medianDy1 = median(dy1, na.rm = TRUE);
#    write(medianDy1, file = paste(sample_name,".autocorroutputdy1.",binning.win,".txt",sep=''),sep='\t');
    abline(h=quantile(x=dy1,probs=c(0.99), na.rm=T), col='black')
    dev.off()  
  }
}

#####################################################################################
###################         AutoCorrelation Scanning                 ################
###################        Functions for Computer Simulation         ################
#####################################################################################
#ASP correlation simulation
#function to convert segmean values to probes
seg_to_probe=function(z){
  tmp =z[[2]]
  x=rep(tmp[,6], tmp[,5])
}

asp.median = function(x, w=100) { 
  n=length(x)
  stopifnot(n>w)
  asp = rep(n-w,0)
  for(k in 1:(n-w)) asp[k] = cor(x[0:(w-1) +k], x[1:w+k])
  #plot(asp,pch='+', ylim=c(-1,1))
  median(asp)
}

#generate correlated copy number profile
coupling = function(x, beta) {
    x1 = c(x[-1],x[1])
    x2 = c(x[length(x)],x[-length(x)])
    (1-beta)*x +beta *(x1+x2)/2
}

#####################################################################################
################                 Main Code Area                  ####################
#####################################################################################
out_figures <- args[1]
setwd(out_figures)
#### get copy number data matrix ####
input_cnv_txt <- args[2]
sample_name <- args[3]
combine.file <- input_cnv_txt
#### perform asp calculation     ####
autocor.scan(combine.file, binning.win=1, sample_name)



####  Computer simulation ####
#tmp = rnorm(1000)
#asp.median(tmp)

##generate correlated copy number profile
#ASP = NULL
#beta =seq(0,0.5,0.05)
#coupling_length =5
#for( b in beta) {
#  x = coupling(rnorm(10000),beta=b)
#  for (k in 1:coupling_length) {
#    x = coupling(x,beta=b)
#  }
  
#  #plot(x,pch='+')
#  ASP = c(ASP,asp.median(x))
#}

#windows()
#plot(beta, ASP,pch='+', xlab='beta',ylab='ASP.median',ty='l')

##Segmentation
#library(DNAcopy)
#par(mfrow=c(3,2))

#beta=seq(0,0.5,0.05)
#beta =rep(beta,rep(50,11))

#beta
#h=1
#sigma = 1

#CBS.call = function(nmark,seg.mean,sigma=1) {
#   sign(seg.mean) * ifelse(sqrt(nmark)*abs(seg.mean)> 3*abs(sigma), 1,0)
#}

#simulation.result=NULL

#for(b in beta){

##x is a copy number profile with a gain region and a loss region.
#x=rnorm(10000)

##coupling to create autocorrelation
#x = coupling(x,beta=b)
#asp.median(x)

#x=x/sd(x) # rescaling to ensure standard error to be 1. 
#x[2001:4000] =  x[2001:4000] + h
#x[6001:8000] =  x[6001:8000] - h


##plot(x, pch='.',col=2)
##asp.median(x)

##apply CBS segmentation algorithm to x
#CNA.1 = CNA(genomdat=x, 
#chrom=rep(1,length(x)), maploc=1:length(x), 
#data.type="logratio", sampleid='A random sample')
#seg.result=segment(CNA.1)[[2]]

#CBS.call.result = NULL
#for( k in 1:nrow(seg.result)) {
#  CBS.call.result =  c(CBS.call.result, CBS.call(nmark=seg.result[k,5], seg.mean=seg.result[k,6]) )
#}

#true.label = c(rep(0,2000), rep(1,2000), rep(0,2000), rep(-1,2000), rep(0,2000))
#table(true.label)
#CBS.call.label = rep(CBS.call.result,seg.result[,5])
#s_x = rep(seg.result[,6], seg.result[,5])
#result = cbind(true.label,CBS.call.label)
#TP = sum(result[,1] == result[,2] & result[,1] !=0)
#TN = sum(result[,1] == result[,2] & result[,1] ==0)
#FP = sum(result[,1] ==0 & result[,2] !=0)
#FN = sum(result[,1] !=0 & result[,1] ==0)

#stats = c(TP/4000,TN/6000,FP/6000,FN/4000)

#c(h,b, asp.median(x),stats)
#simulation.result=rbind(simulation.result, c(h,b, asp.median(x),nrow(seg.result), stats))

#plot(x, pch='.', main=paste('Median ASP = ',format(asp.median(x),digit=3)))
#lines(s_x,pch='.',col=2,lwd=2)
#}
#colnames(simulation.result) = c('h', 'beta','ASP.median', 'N.seg', 'TP','TN', 'FP','FN')
#asp.m = apply(matrix(simulation.result[,3],ncol=50,byrow=T),1,mean)
#n.seg = apply(matrix(simulation.result[,4],ncol=50,byrow=T),1,mean)
#TP = apply(matrix(simulation.result[,5],ncol=50,byrow=T),1,mean)
#TN = apply(matrix(simulation.result[,6],ncol=50,byrow=T),1,mean)
#FP = apply(matrix(simulation.result[,7],ncol=50,byrow=T),1,mean)
#FN = apply(matrix(simulation.result[,8],ncol=50,byrow=T),1,mean)

#windows()
#par(mfrow=c(2,1))

#plot(asp.m,n.seg,xlab='median(ASP)', ylab='Number of segments',ty='b')
#plot(asp.m, TP,xlab='median(ASP)',ylab='',col=1,ty='l',xlim=c(0,0.7),ylim=c(0,1))
#lines(asp.m, TN , col=2)
#lines(asp.m, FP , col=3)
#lines(asp.m, FN , col=4)
#legend('topleft', c('TP', 'TN', 'FP', 'FN'), text.col=1:4,bty='n')

