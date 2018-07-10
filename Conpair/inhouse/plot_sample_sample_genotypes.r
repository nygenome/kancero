#!/data/NYGC/Software/R/R-3.0.2/bin/Rscript

# Plot a "heatmap" of concordance between samples
#
#
# Version 1.0 2014-11-03
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center

library(gplots)    # colorpanel()

args <- commandArgs(trailingOnly=TRUE)

if (length(args) != 2)  {
    stop("Usage: plot_sample_sample_genotypes.r INPUT_TABLE OUTPUT_PDF")
}

input <- args[1]
output <- args[2]

if (!file.exists(input))  {
    stop(paste("Input file", input, "not found."))
}

tab <- read.table(input, header=T, check.names=F, na.strings=" ")
SAMPLE.NAMES <- strsplit(colnames(tab)[1], "/")
ROWS.SAMPLE <- SAMPLE.NAMES[[1]][1]
COLUMNS.SAMPLE <- SAMPLE.NAMES[[1]][2]

colnames(tab)[5] = "NA"
M = data.matrix(tab[,2:5])
DIST=2
LEN_X=4 # TUMOR # 
LEN_Y=4 # NORMAL #

GENOTYPE.LABELS=colnames(M)
rownames(M) = GENOTYPE.LABELS

TICK.POS.X <- seq(from=1,length.out=LEN_Y, by=DIST)
TICK.POS.Y <- seq(from=1,length.out=LEN_X, by=DIST)

MIN.EL = as.numeric(round(min(M)))
MAX.EL = as.numeric(round(max(M)))

colpanel <- colorpanel(MAX.EL-MIN.EL+1, "#FFF3F3", "red")


H = 0.271*LEN_X + 3.5
W = 0.271*LEN_Y + 3.5

pdf(output, width = W, height = H )
par(oma=c(0, 3, 3, 0))

plot(x=0, y=0, type="n", xlim=c(0,LEN_Y*DIST), ylim=c(0,LEN_X*DIST), xaxt='n', yaxt='n', xlab='', ylab='')
mtext(COLUMNS.SAMPLE, side=3, line=2, las=1)
mtext(ROWS.SAMPLE, side=2, line=3)
axis(side=2, at=TICK.POS.Y, labels=rev(GENOTYPE.LABELS), tick=T, las=2, cex.axis=0.7)
axis(side=3, at=TICK.POS.X, labels=F, tick=T, las=3, cex.axis=0.5)
text(TICK.POS.X, par("usr")[2] + 0.9, labels=GENOTYPE.LABELS, cex=0.7, srt=0, xpd=T)

for (i in c(1:length(GENOTYPE.LABELS))) {
    p = (length(GENOTYPE.LABELS) - i + 1)*DIST - (DIST-1)
    temp <- round(M[GENOTYPE.LABELS[i],]) - MIN.EL
    points(x=TICK.POS.X, y=rep(p,LEN_Y), pch=15, cex=4, col=colpanel[temp+1])
    text(x=TICK.POS.X, y=rep(p,LEN_Y), labels=round(M[GENOTYPE.LABELS[i],],1), cex=0.7)
}
dev.off()
