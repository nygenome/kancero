#!/data/NYGC/Software/R/R-3.0.2/bin/Rscript

# Plot a "heatmap" of concordance between samples
#
#
# Version 1.0 2014-11-06
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center

library(gplots)    # colorpanel()

args <- commandArgs(trailingOnly=TRUE)

if (length(args) != 2)  {
    stop("Usage: plot_vcf_concordance.r INPUT_TABLE OUTPUT_PDF")
}

input <- args[1]
output <- args[2]

if (!file.exists(input))  {
    stop(paste("Input file", input, "not found."))
}

tab <- read.table(input, header=T, check.names=F, na.strings=" ")
M <- data.matrix(tab)
DIST=2
LEN_X=nrow(M) # TUMOR # 
LEN_Y=ncol(M) # NORMAL #

TUMOR.LABELS=rownames(M)
NORMAL.LABELS=colnames(M)
TICK.POS.X <- seq(from=1,length.out=LEN_Y, by=DIST)
TICK.POS.Y <- seq(from=1,length.out=LEN_X, by=DIST)

MIN.EL = as.numeric(round(min(M)))
MAX.EL = as.numeric(round(max(M)))

colpanel <- colorpanel(MAX.EL-MIN.EL+1, "#FFF3F3", "red")


H = 0.271*LEN_X + 3.5
W = 0.271*LEN_Y + 3.5

pdf(output, width = W, height = H )
par(oma=c(0, 1, 1, 0), mar=c(0,8,8,1))

plot(x=0, y=0, type="n", xlim=c(0,LEN_Y*DIST), ylim=c(0,LEN_X*DIST), xaxt='n', yaxt='n', xlab='', ylab='')
axis(side=2, at=TICK.POS.Y, labels=rev(TUMOR.LABELS), tick=T, las=2, cex.axis=0.5)
axis(side=3, at=TICK.POS.X, labels=NORMAL.LABELS, tick=T, las=3, cex.axis=0.5)

for (i in c(1:length(TUMOR.LABELS))) {
    p = (length(TUMOR.LABELS) - i + 1)*DIST - (DIST-1)
    temp <- round(M[TUMOR.LABELS[i],]) - MIN.EL
    points(x=TICK.POS.X, y=rep(p,LEN_Y), pch=15, cex=4, col=colpanel[temp+1])
    text(x=TICK.POS.X, y=rep(p,LEN_Y), labels=round(M[TUMOR.LABELS[i],],1), cex=0.7)
}
dev.off()
