#!/nfs/sw/R/R-3.2.1/bin/Rscript
options(error=traceback)
options(show.error.locations = TRUE)
Sys.unsetenv("R_LIBS") # use only designated R libs

args <- commandArgs(trailingOnly=TRUE)

if (length(args) != 3)  {
    stop("Usage: plot_sample_sample_genotype_mismatches.r INPUT_TXT OUTPUT_PDF CHROM_LENGTHS")
}

file <- args[1]
outfile <- args[2]
chrom_lengths <- args[3]

COLORS=c("red", "darkgreen")
################################################################################
## Get chromosome names
################################################################################
get_chroms <- function(chrom_lengths) {
    genome_info <- read.table(chrom_lengths)
    colnames(genome_info) <- c('chrom', 'length')
    genome_info <- genome_info[!grepl('M', genome_info$chrom),]
    genome_info <- genome_info[!grepl('X', genome_info$chrom),]
    genome_info <- genome_info[!grepl('Y', genome_info$chrom),]
    chroms <- unlist(as.character(genome_info$chrom))
    return(chroms)
}

################################################################################
## Get chromosome lengths
################################################################################
get_chrom_lengths <- function(genome, genome_templates) {
    genome_info <- read.table(chrom_lengths)
    colnames(genome_info) <- c('chrom', 'length')
    genome_info <- genome_info[!grepl('M', genome_info$chrom),]
    genome_info <- genome_info[!grepl('X', genome_info$chrom),]
    genome_info <- genome_info[!grepl('Y', genome_info$chrom),]
    chrom_lengths <- unlist(as.numeric(genome_info$length))
    return(chrom_lengths)
}

################################################################################
## Call program to get chromosome lengths
################################################################################
chroms <- get_chroms(chrom_lengths)
chrom_lengths <- get_chrom_lengths(chrom_lengths)
chrom_running_sum <- c(0, cumsum(chrom_lengths))
chrom_running_sum[-1:-(length(chrom_running_sum) - 1)] <- chrom_running_sum[-1:-(length(chrom_running_sum) - 1)]# not clear on this cause Y is 59373566 bp?
names(chrom_running_sum) <- chroms
chrom_count <- length(chroms)

################################################################################
## Plot mismatched markers
################################################################################

label_loc <- chrom_running_sum[1:chrom_count] + chrom_lengths/2

data <- read.table(file, sep="\t", header=T, check.names=F)

data$chrom <- as.character(data$chrom)

for (i in chroms[2:chrom_count])  {
   chrom = (data$chrom==i)
   data[chrom,2] <- data[chrom,2] + chrom_running_sum[i] # add prior bp to positions
   }


sample1_genotypes <- replace(as.vector(data[[3]]), as.vector(data[[3]])=="0/0", 1)
sample1_genotypes <- replace(sample1_genotypes, sample1_genotypes=="1/0", 2)
sample1_genotypes <- replace(sample1_genotypes, sample1_genotypes=="0/1", 2)
sample1_genotypes <- as.numeric(replace(sample1_genotypes, sample1_genotypes=="1/1", 3))


sample2_genotypes <- replace(as.vector(data[[4]]), as.vector(data[[4]])=="0/0", 1)
sample2_genotypes <- replace(sample2_genotypes, sample2_genotypes=="1/0", 2)
sample2_genotypes <- replace(sample2_genotypes, sample2_genotypes=="0/1", 2)
sample2_genotypes <- as.numeric(replace(sample2_genotypes, sample2_genotypes=="1/1", 3))

CLASSES=c(colnames(data)[3], colnames(data)[4])

pdf(outfile, height=4, width=10)
par(xpd=F, mar=par()$mar+c(0,0,2,0))
plot(data$pos, sample1_genotypes,
    col=adjustcolor(COLORS[1], alpha=0.5),
    pch=18,
    xlim=c(0, chrom_running_sum[length(chrom_running_sum)]),
    xlab="chromosome", ylab="",
    ylim=c(1,3),
    xaxt='n',
    yaxt='n',
    xaxs='i',
    cex=0.9,
    cex.axis=0.7,
    bty="l")
points(data$pos, sample2_genotypes, col=adjustcolor(COLORS[2], alpha=0.5), pch=18)


for (i in seq(1:length(chrom_running_sum))){
    abline(v=chrom_running_sum[i], col="grey20", lty=3, lwd=1)
}
axis(side=1, at=label_loc[1:chrom_count], labels=c(1:chrom_count), tick=F, cex.axis=0.7)
axis(side=2, at=c(1,2,3), labels=c("0/0", "0/1", "1/1"), tick=T, cex.axis=1, las=2)
par(xpd=TRUE)
legend(chrom_running_sum[chroms[12]], 3.8 , legend=CLASSES, inset=c(-0.08,0), xpd=NA, cex=0.8, pch=18, col=COLORS, pt.cex=1.5, bty='n')
dev.off()
