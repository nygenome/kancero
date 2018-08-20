#!/nfs/sw/R/R-3.2.1/bin/Rscript
#    Usage: /gpfs/commons/home/jshelton/pipelines/somatic/binest/plot_bin_cov.R [-[-help|h]] [-[-version|v]] [-[-binest_output|b] <character>] [-[-sample|s] <character>] [-[-genome|g] <character>] [-[-genome_templates|t] <character>]
#    -h|--help                Print help and exit
#    -v|--version             Print script version and exit
#    -b|--binest_output       Binest size output file (reads per 16kb bin)
#    -s|--sample              Sample name
#    -g|--genome              Genome name (used to retrieve chromosome names)
#    -t|--genome_templates    Genome template JSON file
# DESCRIPTION: Script to plot binest coverage per chromosome.
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 0.1 (2017-05-27)
version <- 0.1
# Author: Jennifer M Shelton, Minita Shah (mshah@nygenome.org), Kanika Arora (karora@nygenome.org), Nico Robine
##################### /COPYRIGHT ###############################################
################################################################################
################################################################################
warning('Program only runs on Centos7:')
options(error=traceback)
options(show.error.locations = TRUE)
Sys.unsetenv("R_LIBS") # use only designated R libs
require(getopt, quietly = TRUE, warn.conflicts = FALSE) # confirm presence of all modules
require(ggplot2, quietly = TRUE, warn.conflicts = FALSE)
require(rjson, quietly = TRUE, warn.conflicts = FALSE) # may not be needed (fails at slash in filename)
require(RJSONIO, quietly = TRUE, warn.conflicts = FALSE) # works
require(dplyr, quietly = TRUE, warn.conflicts = FALSE)
#######################################################################
# Get commandline arguments
#######################################################################

spec = matrix(c(
    'help', 'h', 0, 'logical', 'Print help and exit',
    'version', 'v', 0, 'logical', 'Print script version and exit',
    't_binest_output','t', 1, 'character', "Tumor binest size output file (reads per 16kb bin excluding consistenly low coverage bins)",
    'n_binest_output','n', 1, 'character', "Normal binest size output file (reads per 16kb bin excluding consistenly low coverage bins)",
    'tumor', 'name_t', 1, 'character', "Tumor sample name",
    'normal', 'name_n', 1, 'character', "Normal sample name",
    'genome', 'g', 1, 'character', "Genome name (used to retrieve chromosome names)",
    'genome_templates', 'temp', 1, 'character', "Genome template JSON file"
), byrow=TRUE, ncol=5);
################################################################################
## Check variables
################################################################################

opt = getopt(spec)
if ( !is.null(opt$help) ) {
    cat(getopt(spec, usage=TRUE));
    q(status=1);
}
if (!exists("opt")){
    q(status=1)
}
if (length(opt$version) != 0){
    print(paste('v.',version))
    q(status=1)
}
if (length(opt$t_binest_output) == 0){
    cat(getopt(spec, usage=TRUE));
    q(status=1);
} else {
    t_binest_output <- opt$t_binest_output
    if (!file.exists(t_binest_output)){
        cat(paste0("WARNING: Required file ", t_binest_output, " does not exist. Exiting\n"))
    }
}
if (length(opt$n_binest_output) == 0){
    cat(getopt(spec, usage=TRUE));
    q(status=1);
} else {
    n_binest_output <- opt$n_binest_output
    if (!file.exists(n_binest_output)){
        cat(paste0("WARNING: Required file ", n_binest_output, " does not exist. Exiting\n"))
    }
}
if (length(opt$genome_templates) == 0){
    cat(getopt(spec, usage=TRUE));
    q(status=1);
} else {
    genome_templates <- opt$genome_templates
    if (!file.exists(genome_templates)){
        cat(paste0("WARNING: Required file ", genome_templates, " does not exist. Exiting\n"))
    }
}
if (length(opt$genome) == 0){
    cat(getopt(spec, usage=TRUE));
    q(status=1);
} else {
    genome <- opt$genome
}
if (length(opt$tumor) == 0){
    cat(getopt(spec, usage=TRUE));
    q(status=1);
} else {
    tumor <- opt$tumor
}
if (length(opt$normal) == 0){
    cat(getopt(spec, usage=TRUE));
    q(status=1);
} else {
    normal <- opt$normal
}


################################################################################
## Get chromosome names
################################################################################
get_chroms <- function(genome, genome_templates) {
    genomes <- fromJSON(genome_templates)
    chrom_size <- genomes[genome][[genome]]$chrom_lengths

    genome_info <- read.table(chrom_size)
    colnames(genome_info) <- c('chrom', 'length')
    genome_info <- genome_info[!grepl('M|Y', genome_info$chrom),]
    chroms <- unlist(as.character(genome_info$chrom))
    return(chroms)
}

################################################################################
## Size plot
################################################################################
print_png_2 <- function(temp_output_file, fun, args){
    # Plots a graph as png for a 2 panel slide
    png(filename=temp_output_file, width=4, height=5, units='in', res=600) # for concordance
    par(mai=c(0.50,0.50,0.25,0.25)) # quarter inch margins
    par(bg=NA)
    par(mgp=c(1, 0.5, 0))
    do.call(fun, args)
    dev.off()
}

################################################################################
## Draft plot
################################################################################
plot_coverage_by_chromosome <- function(t_binest_output, n_binest_output, chroms, tumor, normal){
    # Plots a genome coverage by each chromosome
    number.of.chroms <- length(chroms) # subtract label for genome-wide coverage
    # set colors
    ggplotColours <- function(n=6, h=c(0, 360) +15){
        if ((diff(h)%%360) < 1) h[2] <- h[2] - 360/n
        hcl(h = (seq(h[1], h[2], length = n)), c = 100, l = 65)
    }
    plot.col <- ggplotColours(n=number.of.chroms)
    plot.col <- c(plot.col, "#000000") # add black
    # Tumor
    tab_t <- read.table(t_binest_output, colClasses=c("character", rep("numeric",3), "character"), header=TRUE, sep="\t")
    tab_t <- tab_t[(tab_t$NORMALIZED_SIZE <= 2) & (tab_t$CHROM %in% chroms) & (tab_t$SAMPLE == tumor) , ]
    l <- density(tab_t$NORMALIZED_SIZE, kernel=c('gaussian'), window = width) # get plot width
    tab_all <- tab_t
    tab_all$CHROM <- 'genome'
    tab_t <- rbind(tab_t, tab_all)
    tab_t$CHROM = factor(tab_t$CHROM, levels=c(chroms,'genome')) # order chroms
    # Normal
    tab_n <- read.table(n_binest_output, colClasses=c("character", rep("numeric",3), "character"), header=TRUE, sep="\t")
    tab_n <- tab_n[(tab_n$NORMALIZED_SIZE <= 2) & (tab_n$CHROM %in% chroms) & (tab_n$SAMPLE == normal) , ]
    l <- density(tab_n$NORMALIZED_SIZE, kernel=c('gaussian'), window = width) # get plot width
    tab_all <- tab_n
    tab_all$CHROM <- 'genome'
    tab_n <- rbind(tab_n, tab_all)
    tab_n$CHROM = factor(tab_n$CHROM, levels=c(chroms,'genome')) # order chroms
    p <- ggplot(aes(x=NORMALIZED_SIZE, color=CHROM, fill=CHROM), data=tab_t) +
        geom_density(aes_string(x='NORMALIZED_SIZE', y='..scaled..'), data=tab_t) +
        geom_density(aes_string(x='NORMALIZED_SIZE', y='..scaled..'), data=tab_n, linetype='dotted', colour='black', fill='black', alpha=0.2, size=0.5) +
        facet_grid(CHROM ~ ., scales = "free_y", space = "free_y", margins=F) +
        theme_bw() +
        xlab("Normalized coverage") +
        ylab("") +
        theme(plot.title = element_text(hjust = 0.4)) +
        ggtitle(paste0(tumor, '--', normal, ': normal distribution in dotted line')) +
        theme(panel.spacing = unit(0.09, "lines")) +
        theme(plot.title = element_text(size = 9, face = "bold")) +
        theme(strip.text.y = element_text(size=6, angle=0), axis.text.y = element_text(size=4), legend.position = "none") +
        coord_cartesian(ylim=c(0, 1.3), xlim = c(0, max(l$x))) +
        scale_fill_manual(values=plot.col) +
        scale_colour_manual(values=plot.col)
    print(p)
}

################################################################################
## Run program
################################################################################
main <- function(binest_output, genome, genome_templates, tumor, normal){
    chroms <- get_chroms(genome, genome_templates)
    binest_output_plot <- sub('.txt', '.paired.png', t_binest_output)
    print_png_2(temp_output_file=binest_output_plot,
                fun=plot_coverage_by_chromosome,
                args=as.list(c(t_binest_output, n_binest_output, list(chroms), tumor, normal)))
}

main(binest_output, genome, genome_templates, tumor, normal)
