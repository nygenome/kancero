#!/data/NYGC/Software/R/R-3.0.2/bin/Rscript

# Plot a "heatmap" of genotypes across all the samples
#
#
# Version 1.2 2016-03-09
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center

library(gplots)    # colorpanel()

args <- commandArgs(trailingOnly=TRUE)

if (length(args) != 2)  {
    stop("Usage: R < plot_genotype_stats.r --slave --args INPUT_TABLE OUTPUT_PDF")
}

input <- args[1]
output <- args[2]

if (!file.exists(input))  {
    stop(paste("Input file", input, "not found."))
}

tab <- read.table(input, header=T, check.names=F, na.strings=" ")


SAMPLE.NAMES <- colnames(tab)
GENOTYPE.NAMES <- rownames(tab)

M = data.matrix(tab)
DIST=2
LEN_X=ncol(M) 
LEN_Y=nrow(M)


TICK.POS.X <- seq(from=1,length.out=LEN_X, by=DIST)
TICK.POS.Y <- seq(from=1,length.out=LEN_Y, by=DIST)

MIN.EL = as.numeric(min(M))
MAX.EL = as.numeric(max(M))

colpanel <- colorpanel(MAX.EL-MIN.EL+1, "#FFF3F3", "red")

H = 0.271*LEN_Y + 3.5
W = 0.271*LEN_X + 3.5

pdf(output, width = W, height = H )
par(oma=c(0, 1, 1, 0), mar=c(1,2,8,4))

plot(x=0, y=0, type="n", xlim=c(0,LEN_X*DIST), ylim=c(0,LEN_Y*DIST), xaxt='n', yaxt='n', xlab='', ylab='')
axis(side=2, at=TICK.POS.Y, labels=rev(GENOTYPE.NAMES), tick=T, las=2, cex.axis=1)
axis(side=3, at=TICK.POS.X, labels=F, tick=T, las=3, cex.axis=0.5)
text(TICK.POS.X, par("usr")[4]+1, adj = c(0,0), labels=SAMPLE.NAMES, cex=0.5, srt=45, xpd=T)

for (i in c(1:length(GENOTYPE.NAMES))) {
    p = (length(GENOTYPE.NAMES) - i + 1)*DIST - (DIST-1)
    temp <- M[GENOTYPE.NAMES[i],] - MIN.EL
    points(x=TICK.POS.X, y=rep(p,LEN_X), pch=15, cex=4, col=colpanel[temp+1])
    text(x=TICK.POS.X, y=rep(p,LEN_X), labels=round(M[GENOTYPE.NAMES[i],],1), cex=0.7)
}
dev.off()
