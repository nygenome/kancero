#!/nfs/sw/R/R-3.2.1/bin/Rscript
#    Usage: create_production_pptx.r [-[-help|h]] [-[-version|v]] [-[-genome|g] <character>] [-[-genome_templates|j] <character>] [-[-sort_qc|q]] [-[-sort_results|r]] [-[-project|p] <character>] [-[-name|x] <character>] [-[-analyst|y] <character>] [-[-tumor_normal_pairs|t] <character>] [-[-amp_log2_cutoff|a] [<double>]] [-[-del_log2_cutoff|d] [<double>]] [-[-goal_covs|u] [<character>]] [-[-titan_ploidy|z] [<character>]] [-[-output_prefix|o] <character>] [-[-pipeline_version|k] [<character>]] [-[-mouse|m] [<logical>]] [-[-cbc|c] [<logical>]] [-[-two_plus|w] [<logical>]]
#    -h|--help                  Print help and exit
#    -v|--version               Print script version and exit
#    -g|--genome                Genome name (used to retrieve chromosome names)
#    -j|--genome_templates      Genome template JSON file
#    -q|--sort_qc               Order samples by y values ("magnitude") or "pairing" order [magnitude].
#    -r|--sort_results          Order samples by y values ("magnitude") or "pairing" order [pairing].
#    -p|--project               Project directory (required)
#    -x|--name                  Project name
#    -y|--analyst               Analyst name
#    -t|--tumor_normal_pairs    Tumor normal pairs file name (required)
#    -a|--amp_log2_cutoff       Log2 cutoff for amplification (default=0.2)
#    -d|--del_log2_cutoff       Log2 cutoff for deletion (default=-0.235)
#    -u|--goal_covs             Comma seperated list of target coverages (default=40,80)
#    -z|--titan_ploidy          Titan initial ploidy (default=2)
#    -o|--output_prefix         Prefix for output file name (required)
    #    -k|--pipeline_version      Pipeline version (default=5B)
    #    -m|--mouse                 Data is from a mouse
#    -c|--cbc                   Plot chrom by coverage plots
#    -w|--two_plus              Plot calls from two or more callers only (currently only applies to mutational catalog plot).
# DESCRIPTION:  Creates power-point slides in production meeting format
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0 (2018-02-20)
# Author: Jennifer M Shelton, Minita Shah (mshah@nygenome.org), Kanika Arora (karora@nygenome.org), Nico Robine
##################### /COPYRIGHT ###############################################
################################################################################
################################################################################
warning('Program only runs on Centos7:')
options(error=traceback)
options(show.error.locations = TRUE)
Sys.unsetenv("R_LIBS") # use only designated R libs
.libPaths('/nfs/sw/R/R-3.2.1/lib64/R/library') # use only designated R libs
require(getopt, quietly = TRUE, warn.conflicts = FALSE) # confirm presence of all modules
require(ReporteRs, quietly = TRUE, warn.conflicts = FALSE)
require(ggplot2, quietly = TRUE, warn.conflicts = FALSE)
require(rJava, quietly = TRUE, warn.conflicts = FALSE)
require(RJSONIO, quietly = TRUE, warn.conflicts = FALSE)
require(corrplot, quietly = TRUE, warn.conflicts = FALSE)
require(reshape, quietly = TRUE, warn.conflicts = FALSE)
#######################################################################
# Human Chrom settings
#######################################################################

################################################################################
## Get chromosome names
################################################################################
get_chroms <- function(genome, genome_templates) {
    genomes <- fromJSON(genome_templates) # rjson
    chrom_size <- genomes[genome][[genome]]$chrom_lengths
    
    genome_info <- read.table(chrom_size)
    colnames(genome_info) <- c('chrom', 'length')
    genome_info <- genome_info[!grepl('M', genome_info$chrom),]
    human_chroms <- unlist(as.character(genome_info$chrom))
    return(human_chroms)
}

################################################################################
## Get chromosome lengths
################################################################################
get_chrom_lengths <- function(genome, genome_templates) {
    genomes <- fromJSON(genome_templates) # from rjson
    chrom_size <- genomes[genome][[genome]]$chrom_lengths
    
    genome_info <- read.table(chrom_size)
    colnames(genome_info) <- c('chrom', 'length')
    genome_info <- genome_info[!grepl('M', genome_info$chrom),]
    chrom_lengths <- unlist(as.numeric(genome_info$length))
    return(chrom_lengths)
}

#######################################################################
# Get commandline arguments
#######################################################################

spec = matrix(c(
	'help', 'h', 0, 'logical', 'Print help and exit',
	'version', 'v', 0, 'logical', 'Print script version and exit',
    'genome', 'g', 1, 'character', "Genome name (used to retrieve chromosome names)",
    'genome_templates', 'j', 1, 'character', "Genome template JSON file",
    'sort_qc', 'q', 0, 'character', 'Order samples by y values ("magnitude") or "pairing" order [magnitude].',
    'sort_results', 'r', 0, 'character', 'Order samples by y values ("magnitude") or "pairing" order [pairing].',
	'project', 'p', 1, 'character', "Project directory (required)",
    'parent', 'par', 1, 'character', "Parent of script (required)",
    'name', 'x', 1, 'character', "Project name",
    'analyst', 'y', 1, 'character', "Analyst name",
    'slide_manifest', 'sm', 1, 'character', "Manifest for sample results files (required)",
    'summary_slide_manifest', 'ssm', 1, 'character', "Manifest for project results files (required)",
	'amp_log2_cutoff', 'a', 2, 'double', "Log2 cutoff for amplification (default=0.2)",
	'del_log2_cutoff', 'd', 2, 'double', "Log2 cutoff for deletion (default=-0.235)",
    'goal_covs', 'u', 2, 'character', "Comma seperated list of target coverages (default=40,80)",
	'output_prefix', 'o', 1, 'character', 'Prefix for output file name (required)',
    'pipeline_version', 'k', 2, 'character', 'Pipeline version (default=5B)',
    'mouse', 'm', 2, 'logical', 'Data is from a mouse',
    'cbc', 'c', 2, 'logical', 'Plot chrom by coverage plots',
    'two_plus', 'w', 2, 'logical', 'Plot calls from two or more callers only (currently only applies to mutational catalog plot).'
), byrow=TRUE, ncol=5);
#### Set defaults ####
opt = getopt(spec)
if (!exists("opt")){
    cat('ERROR: options matrix does not exist')
    q(status=1)
}
if ( !is.null(opt$help) ) {
    cat(getopt(spec, usage=TRUE));
    q(status=1);
}
if (length(opt$mouse) == 0){
    opt$mouse = FALSE
}
if (length(opt$two_plus) == 0){
    opt$two_plus = FALSE
}

if (length(opt$cbc) == 0){
    opt$cbc = FALSE
}
#if (length(opt$titan_ploidy) == 0){
#    opt$titan_ploidy = '2'
#}
if (length(opt$pipeline_version) == 0){
    opt$pipeline_version = '5B'
}
if (length(opt$goal_covs) == 0){
    opt$goal_covs = '40,80'
}
if (length(opt$sort_qc) == 0){
    opt$sort_qc = 'magnitude'
}
if (length(opt$sort_results) == 0){
    opt$sort_results = 'pairing'
}
if( opt$sort_qc != 'magnitude' ) {
    if( opt$sort_qc != 'pairing' ) {
        cat('ERROR: sort_qc option must be pairing or magnitude')
        q(status=1)
    }
}
if( length(opt$genome) != 0 ) {
    genome <- opt$genome
} else {
    cat('ERROR: missing genome flag')
    q(status=1)
}
if( opt$sort_results != 'magnitude' ) {
    if (opt$sort_results != 'pairing' ) {
        cat('ERROR: sort_results flag not magnitude or pairing')
        q(status=1)
    }
}
if (length(opt$genome_templates) == 0){
    cat(getopt(spec, usage=TRUE));
    cat('ERROR: missing genome_templates flag')
    q(status=1);
} else {
    genome_templates <- opt$genome_templates
    if (!file.exists(genome_templates)){
        cat(paste0("ERROR: Required file ", genome_templates, " does not exist. Exiting\n"))
        q(status=1);
    }
}
summary_slide_manifest <- opt$summary_slide_manifest
if (!file.exists(summary_slide_manifest)){
    cat(paste0("ERROR: Required file ", summary_slide_manifest, " does not exist. Exiting\n"))
    q(status=1);
}
slide_manifest <- opt$slide_manifest
if (!file.exists(slide_manifest)){
    cat(paste0("ERROR: Required file ", slide_manifest, " does not exist. Exiting\n"))
    q(status=1);
}
project <- opt$project
parent <- opt$parent

################################################################################
## Call program to get chromosome lengths
################################################################################
human_chroms <- get_chroms(genome, genome_templates)
chrom_lengths <- get_chrom_lengths(opt$genome, opt$genome_templates)
chrom_running_sum <- c(0, cumsum(chrom_lengths))
chrom_running_sum[-1:-(length(chrom_running_sum) - 1)] <- chrom_running_sum[-1:-(length(chrom_running_sum) - 1)] + 59034049 # not clear on this cause Y is 59373566 bp?
names(chrom_running_sum) <- human_chroms
################################################################################
## Set color scheme
################################################################################

default_color <- "aquamarine3" # aquamarine3
default_color_2 <- "coral" # coral
default_color_3 <- "#CDFF00" # yellow
default_color_4 <- "darkslateblue" # dark plum
default_color_5 <- "darkolivegreen3"
default_color_6 <- "magenta"

#default_color <- "#52656B" # grey
#default_color_2 <- "#FF9000" # orange
#default_color_3 <- "#CDFF00" # yellow
#default_color_4 <- "powderblue"
#default_color_5 <- "#6348fe"
#default_color_6 <- "magenta"
report_col <- c(default_color, default_color_2, default_color_3, default_color_4, default_color_5, default_color_6)
report_col_minus <- c(default_color_3, default_color_4, default_color_5, default_color_6)
#### Print help text ####
if( !is.null(opt$help) ) {
    cat(getopt(spec, usage=TRUE))
    cat('NYGC templates must be altered to have a title. Go to view -> master slide -> check title. Then you may need to save the themes. Use this pptx master as input')
    q(status=1)
}
#### Print version ####
if( !is.null(opt$version) ) {
    cat("\n Version 0.1 (2016-05-26)\n Kanika Arora (karora@nygenome.org)\n Minita Shah (mshah@nygenome.org)\n Jennifer M Shelton (jshelton@nygenome.org)\n New York Genome Center\n\n");
    q(status=1)
}
#######################################################################
# Sanity check arguments
#######################################################################

#### Check required arguments ###
for(i in 1:nrow(spec)){
    if (spec[i,3] == 1 & is.null(unlist(opt[spec[i,1]]))){
	cat(paste0("ERROR: Required argument -", spec[i,2], "|--", spec[i,1], " <", spec[i,1],"> not provided. Cannot run.\n\n"))
	cat(getopt(spec, usage=TRUE))
    	q(status=1)
    }
}


#### Get pairs ####

tumor_normal_pairs <- read.csv(slide_manifest, stringsAsFactors=FALSE)
tumors <- as.character(tumor_normal_pairs$tumor)
normals <- as.character(tumor_normal_pairs$normal)
index <- order(c(seq_along(tumors), seq_along(normals)))
tumor_normal_pairs$tumor <- as.character(tumors)
tumor_normal_pairs$normal <- as.character(normals)
#######################################################################
# set global variables for sample order
#######################################################################
sample_order <- unlist(c(tumors, normals))[index]
sample_order_unique <- unique(sample_order)
#print(sample_order_unique)
#print(sample_order)
#######################################################################

tumor_normal_pairs$sample <- paste0(tumor_normal_pairs$tumor, '--', tumor_normal_pairs$normal, sep='')
sample_order_pairs <- as.character(tumor_normal_pairs$sample)
#print(sample_order_pairs)

#### Set defaults ####
if( is.null(opt$amp_log2_cutoff) ){ opt$amp_log2_cutoff = 0.2 }
if( is.null(opt$del_log2_cutoff) ){ opt$del_log2_cutoff = -0.235 }
if( is.null(opt$output_prefix) ){ opt$output_prefix = paste0(project, "/Reports/", project, ".", Sys.Date()) }
#### Input files ####
data <- read.csv(summary_slide_manifest, stringsAsFactors=FALSE)
insert_file <- as.character(data['insert_file'][[1]])
quality_by_cycle_file <- as.character(data['quality_by_cycle_file'][[1]])
picard_coverage_file <- as.character(data['picard_coverage_file'][[1]])
binest_coverage_file <- as.character(data['binest_coverage_file'][[1]])
flagstat_metrics_file <- as.character(data['flagstat_metrics_file'][[1]])
tumor_tumor_con_file <- as.character(data['tumor_tumor_con_file'][[1]])
tumor_normal_con_file <- as.character(data['tumor_normal_con_file'][[1]])
autocorrelation_file <- as.character(data['autocorrelation_file'][[1]])


#insert_file <- paste0(project, '/QC/insert_size_metrics.txt')
#quality_by_cycle_file <- paste0(project, '/QC/quality_by_cycle_metrics.txt')
#picard_coverage_file <- paste0(project, '/QC/picard_coverage_metrics.txt')
#binest_coverage_file <- paste0(project, '/QC/Coverage/All_Samples_Coverage.txt')
#tumor_normal_pairs$binest_tumor_coverage_files <- paste0(project, '/Sample_', tumor_normal_pairs$tumor, '/qc/', tumor_normal_pairs$tumor, '.binest.coverage.txt')
#tumor_normal_pairs$binest_normal_coverage_files <- paste0(project, '/Sample_', tumor_normal_pairs$normal, '/qc/', tumor_normal_pairs$normal, '.binest.coverage.txt')
#flagstat_metrics_file <- paste0(project, '/QC/flagstat_metrics.txt', sep='')
#tumor_tumor_con_file <- paste0(project, '/Conpair/tumor_tumor_concordance_matrix.tab')
#tumor_normal_con_file <- paste0(project, '/Conpair/tumor_normal_concordance_matrix.tab')
#autocorrelation_file <- paste0(project, '/QC/autocorrelation.txt')
#tumor_normal_pairs$contamination_dirs <- paste0(project, '/Sample_', tumor_normal_pairs$tumor, '/qc/')
#tumor_normal_pairs$bic_seq_files <- paste0(project, '/Sample_', tumor_normal_pairs$tumor, '/analysis/structural_variants/', tumor_normal_pairs$sample, '.sv.bicseq.v0.7a.txt')
#tumor_normal_pairs$titan_files <- paste0(project, '/Sample_', tumor_normal_pairs$tumor, '/analysis/structural_variants/TitanCNA_initial_ploidy_', opt$titan_ploidy , '/', tumor_normal_pairs$tumor, '.tumour_counts_hetsnps_filtered_merged.txt')
#tumor_normal_pairs$snv_files <- paste0(project, '/Sample_', tumor_normal_pairs$tumor, '/analysis/', tumor_normal_pairs$sample, '.snv.union.v', opt$pipeline_version, '.annotated.txt')
#tumor_normal_pairs$indel_files <- paste0(project, '/Sample_', tumor_normal_pairs$tumor, '/analysis/', tumor_normal_pairs$sample, '.indel.union.v', opt$pipeline_version, '.annotated.txt')
## SV annotation
#tumor_normal_pairs$sv_union_files <- paste0(project, '/Sample_', tumor_normal_pairs$tumor, '/analysis/structural_variants/annotation/', tumor_normal_pairs$sample, '.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.bedpe')
#tumor_normal_pairs$sv_somatic_files <- paste0(project, '/Sample_', tumor_normal_pairs$tumor, '/analysis/structural_variants/annotation/', tumor_normal_pairs$sample, '.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.bedpe')
#tumor_normal_pairs$sv_high_conf_files <- paste0(project, '/Sample_', tumor_normal_pairs$tumor, '/analysis/structural_variants/annotation/', tumor_normal_pairs$sample, '.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.high.conf.with_crest_only.bedpe')
#tumor_normal_pairs$somatic_signatures_files <- paste0(project, '/Summary/', tumor_normal_pairs$sample, '.snv.union.signatures.txt')

#$proj_dir/Sample_$tumor/analysis/$tumor--$normal.snv.union.v5.annotated.txt
#contamination_files <- NULL
#for (i in 1:nrow(tumor_normal_pairs)){
#    files <- list.files(tumor_normal_pairs$contamination_dirs[i])
#    contamination_file <- files[grep(glob2rx(paste0(tumor_normal_pairs$sample[i], '.contamination.conpair*.txt')), files)]
#    contamination_files <- c(contamination_files, contamination_file)
#}
#tumor_normal_pairs$contamination_files <- paste0(tumor_normal_pairs$contamination_dirs, contamination_files)

#### Output files ####
slide_file = paste0(opt$output_prefix, '_report.pptx')
#### Sanity check input files ####
for( file in c(c(insert_file, quality_by_cycle_file, picard_coverage_file,
                binest_coverage_file, flagstat_metrics_file, tumor_tumor_con_file, tumor_normal_con_file, autocorrelation_file), tumor_normal_pairs$contamination_files, tumor_normal_pairs$titan_files, tumor_normal_pairs$snv_files, tumor_normal_pairs$indel_files, tumor_normal_pairs$sv_union_files, tumor_normal_pairs$sv_somatic_files, tumor_normal_pairs$sv_high_conf_files, tumor_normal_pairs$somatic_signatures_files)){
    if (!file.exists(file)){
    cat(paste0("WARNING: Required file ", file, " does not exist. Skipping any plots which depend on this.\n"))
#	cat(paste0("ERROR: Required file ", file, " does not exist. Cannot run.\n"))
#	q(status=-1)
    }
}




#######################################################################
# Custom plots functions
#######################################################################

plot_insert_sizes <- function(insert_file, sample_types){
    # Plot FASTQ QC metrics
    # Plot base quality by Illumina cycle
    tab <- read.table(file=insert_file, header=TRUE)
    mtab <- melt(tab, id=c('SAMPLE'))
    mtab$variable <- sub('X','',mtab$variable)
    mtab$variable <- as.numeric(mtab$variable)
    colnames(mtab) <- c('Sample','Insert_size', 'Density')
    #  ===================================
    #  convert count histogram to density
    #  ===================================
    mtab <- transform(mtab, sum=ave(Density, Sample, FUN=sum))
    mtab$Density <- mtab$Density / mtab$sum
    sample_types <- as.data.frame(sample_types)
    #  ===================================
    #  Label samples
    #  ===================================
    colnames(sample_types) <- c('Sample', 'type')
    mtab$type <- as.character(sample_types$type[match(mtab$Sample, sample_types$Sample)])
    max_y <- max(mtab$Density)
    p <- ggplot(mtab, aes(Insert_size, Density, color=type, group=Sample)) +
        geom_line(size=0.3) +
        ylim(0, max_y) +
        xlab('Insert size (bp)') +
        scale_colour_manual(values=c(default_color_2, default_color))  +
        theme_bw() + theme(text = element_text(size=6)) +
        theme(plot.title = element_text(size = 9, face = "bold")) +
        ggtitle('Insert size distribution') +
        theme(plot.title = element_text(hjust = 0.5)) +
        theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank())
    print(p)
}

plot_quality_by_cycle <- function(quality_by_cycle_file, sample_types){
    # Plot base quality by Illumina cycle
    tab <- read.table(file=quality_by_cycle_file, header=TRUE)
    mtab <- melt(tab, id=c('SAMPLE'))
    mtab$variable <- sub('X','',mtab$variable)
    mtab$variable <- as.numeric(mtab$variable)
    colnames(mtab) <- c('Sample','Cycle', 'Quality')
    sample_types <- as.data.frame(sample_types)
    colnames(sample_types) <- c('Sample', 'type')
    mtab$type <- as.character(sample_types$type[match(mtab$Sample, sample_types$Sample)])
    max_y <- max(mtab$Quality)
    p <- ggplot(mtab, aes(Cycle, Quality, color=type, group=Sample)) +
        geom_line(size=0.3) +
        ylim(0, max_y) +
        scale_colour_manual(values=c(default_color_2, default_color))  +
        theme_bw() + theme(text = element_text(size=6)) +
        theme(plot.title = element_text(size = 9, face = "bold")) +
        ggtitle('Quality by cycle') +
        theme(plot.title = element_text(hjust = 0.5)) +
        theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank())
    print(p)
}

plot_mean_coverage_picard <- function(picard_coverage_file, sample_types){
    # Plotting Picard coverage metrics. Use for non-WGS projects
    goal_covs <- c(unlist(strsplit(opt$goal_covs, ','), recursive=FALSE))
    par(mai=c(1,0.50,0.25,0.25)) # quarter inch margins
    #    par(bg=NA)
    par(mgp=c(1.5, 0.5, 0))
    sample_types <- as.data.frame(sample_types)
    if (length(unique(sample_types$id)) < 70) {
        border_info <- 'black'
        axisnames_value <- TRUE
    } else {
        border_info <- 'transparent'
        axisnames_value <- FALSE
    }
    raw_input <- read.csv(picard_coverage_file, header=FALSE, sep='\t')
    tab <- as.data.frame(raw_input[2:nrow(raw_input),1:3]) # convert old or new picard tools output to the first few used columns
    colnames(tab) <- as.character(unlist(raw_input[1,1:3]))
    tab$MEAN_COVERAGE <- as.numeric(as.character(tab$MEAN_COVERAGE))
    # tab <- read.table(picard_coverage_file, header=TRUE)
    # order
    if( opt$sort_qc == 'magnitude' ) {
        tab <- tab[order(tab$MEAN_COVERAGE),]
        tab <- tab[tab$SAMPLE %in% sample_order_unique,] # subsample by samples in Tumor/Normal pairs
    } else {
        tab <- tab[match(sample_order_unique,tab$SAMPLE),]
    }
    # sample name font size
    if (nrow(tab) < 100){
        names_cex <- 0.5
    } else {
        names_cex <- 0.25
    }
    # sample color
    sample_types <- sample_types[match(tab$SAMPLE, sample_types$id),]
    color_order <- as.character(sample_types$type)
    color_order <- replace(color_order, color_order == 'tumor', default_color)
    color_order <- replace(color_order, color_order == 'normal', default_color_2)
    # plot
    barplot(tab$MEAN_COVERAGE, names.arg=tab$SAMPLE, las=2,  ylab="Mean coverage", main="Picard coverage", col=color_order, cex.lab=0.5, cex.axis=0.5, cex.main=0.75, cex.sub=0.5, cex.names=names_cex, axisnames=axisnames_value, border=border_info)
    abline(h=goal_covs, col="gray", lty=2)
    legend('bottomright', legend = c('tumor', 'normal'), fill = c(default_color, default_color_2), bg="white", cex=0.5)

}


plot_flagstat_metrics <- function(flagstat_metrics_file){
    # print grouped scatter plot of flagstat problem categories
    stats <- read.table(flagstat_metrics_file, header=TRUE, row.names=1, sep="\t")
    # sample	total	QC failure	duplicates	mapped	paired in sequencing	read1	read2	properly paired	with itself and mate mapped	singletons	with mate mapped to a different chr	with mate mapped to a different chr (mapQ>=5)
    stats$unmapped <- (stats$total - stats$mapped)
    stats$not_paired <- (stats$total - stats$properly.paired)
    metric_list <- c('duplicates', 'unmapped', 'not_paired', 'singletons', 'with.mate.mapped.to.a.different.chr')
    metric_names <- c('duplicates', 'unmapped', 'not_paired', 'singletons', 'mate_diff_chr')
    samples <- row.names(stats)
    palette <- rep(report_col_minus, length.out = length(samples))
    stats <- (stats[,metric_list] / stats$total) * 100
    colnames(stats) <- metric_names
    library(reshape)
    stats <- melt(as.matrix(stats))
    colnames(stats) <- c('sample', 'metric', 'percent')

    for(i in seq(1, nrow(stats))){
        stats$lowerq[i] = quantile(stats[which(stats$metric == stats$metric[i]),3])[2]
        stats$upperq[i] = quantile(stats[which(stats$metric == stats$metric[i]),3])[4]
    }
    stats$iqr = stats$upperq - stats$lowerq #Or use IQR(data)

    stats$upper.limit = (stats$iqr * 1.5) + stats$upperq
    stats$lower.limit = stats$lowerq - (stats$iqr * 1.5)
    outliers <- stats[stats$percent > stats$upper.limit | stats$percent < stats$lower.limit,]
    number_outliers <- nrow(outliers)
    # box plots (with outliers)
    p <- ggplot(stats, aes(y=percent, x=metric)) +
        labs(x="", y="Percent", col="Outliers")

    p <- p + geom_boxplot(outlier.shape=NA)
    p <- p +  geom_point(data=outliers, aes(x=metric, y=percent, color=sample)) +
    theme_bw() + theme(text = element_text(size=6)) +
    theme(plot.title = element_text(size = 9, face = "bold")) +
    ggtitle('Alignment stats') +
    ylim(0, 100) +
    theme(plot.title = element_text(hjust = 0.5)) +
    scale_colour_manual(values=palette) +
    theme(axis.line = element_line(colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.background = element_blank())
    if (number_outliers > 50) {
        p <- p + theme(legend.position = "none")
    }
    # box plots (no outliers)
#        p <- p <- ggplot(stats, aes(y=percent, x=metric)) + geom_boxplot(aes(fill = metric, , stat = "identity")) + scale_colour_manual(values=palette) + theme_bw() + theme(text = element_text(size=6)) + ylab("Percent") + ggtitle('Alignment stats') + theme(plot.title = element_text(size = 9, face = "bold") + theme(legend.position = "none"))
    # scatter plots
#        p <- ggplot(stats, aes(group=sample, colour=sample, y=percent, x=metric)) + geom_point(position=position_dodge(width=0.3)) + scale_colour_manual(values=palette) + theme_bw() + theme(text = element_text(size=6)) + ylab("Percent") + ggtitle('Alignment stats') + theme(plot.title = element_text(size = 9, face = "bold"))
    print(p)
}

plot_contamination_concordance <- function(con_file, title){
    # plot conpair concordance and contamination info in a grid

    tab <- read.table(con_file, header=T, check.names=F, na.strings=" ")
    M <- data.matrix(tab)
    M <- t(M) # turn off type='lower' if you ever transpose!!
    M <- M / 100
    LEN_X=nrow(M) # TUMOR #
    LEN_Y=ncol(M) # NORMAL #
    max_len <- max(LEN_X,LEN_Y)
    if (title == 'Tumor-normal concordance') {
        if (max_len < 10){
            corrplot(M, is.corr = TRUE, tl.col='black', tl.cex=1,  col=colorRampPalette(c(default_color,"white",
                default_color_2))(200), cl.lim=c(0,1), diag=TRUE,
                addCoef.col=TRUE, cl.cex=1, cl.align.text='c')
        } else {
            corrplot(M, is.corr = TRUE, tl.col='black', tl.cex=0.35,  col=colorRampPalette(c(default_color,"white",
                default_color_2))(200), cl.lim=c(0,1), cl.cex=0.35, cl.align.text='c')
        }
    } else {
        if (max_len < 10){
            corrplot(M, is.corr = TRUE, tl.col='black', tl.cex=1,  col=colorRampPalette(c(default_color,"white",
            default_color_2))(200), cl.lim=c(0,1), diag=TRUE,
            addCoef.col=TRUE, cl.cex=1, cl.align.text='c', type='lower')
        } else {
            corrplot(M, is.corr = TRUE, tl.col='black', tl.cex=0.35,  col=colorRampPalette(c(default_color,"white",
            default_color_2))(200), cl.lim=c(0,1), cl.cex=0.35, cl.align.text='c', type='lower')
        }
    }
}

contamination_table <- function(tumor_normal_pairs){
    # create a table of contamination values
    # if contamination is over 1% highlight contamination
    lines  <- data.frame(matrix(nrow = 0, ncol = 4, dimnames = list(NULL, c('Tumor', 'Contamination', 'Normal', 'Contamination'))))
    for (i in 1:nrow(tumor_normal_pairs)){
        files_content <- read.table(tumor_normal_pairs$contamination_files[i], header=FALSE, sep=':')
        n_lines <- c(as.character(files_content[1,2]))
        t_lines <- c(as.character(files_content[2,2]))
        tumor <- c(tumor_normal_pairs$tumor[i])
        normal <- c(tumor_normal_pairs$normal[i])
        new_lines <- data.frame(tumor, t_lines, normal, n_lines)
        lines <- rbind(lines,new_lines)
    }
    colnames(lines) <- c('Tumor', 'Sample contamination', 'Normal', 'Sample contamination')
    header.par.props = parProperties(text.align = "center" )
    MyFTable = FlexTable( data = lines, add.rownames = FALSE,
        header.cell.props = cellProperties( background.color = default_color ),
        header.text.props = textProperties( color = "black",
        font.size = 11, font.weight = "bold" ),
        header.par.props = header.par.props,
        body.text.props = textProperties( font.size = 10 ))
    # set column widths
    MyFTable[] = parRight()
    MyFTable <- setFlexTableWidths( MyFTable, widths = c(2, 1.25, 2, 1.25))
    # zebra stripes - alternate colored backgrounds on table rows
    MyFTable = setZebraStyle( MyFTable, odd = "lightgrey", even = "white" )
    #        add MyFTable into document
    # contaminated normals
    lines$Normal <- as.numeric(sub('%','',lines$Normal)) # convert to number
    contaminated_normals <- which(lines$Normal > 1)
    for (row in contaminated_normals){
        MyFTable <- setFlexTableBackgroundColors(MyFTable, i = row, j = 4,
        colors = '#FFFF00')
    }
    # contaminated tumors
    lines$Tumor <- as.numeric(sub('%','',lines$Tumor)) # convert to number
    contaminated_tumors <- which(lines$Tumor > 1)
    for (row in contaminated_tumors){
        MyFTable <- setFlexTableBackgroundColors(MyFTable, i = row, j = 2,
        colors = '#FFFF00')
    }
    return(MyFTable)
}

plot_autocorrelation <- function(autocorrelation_file, sample_types){
    par(mai=c(1,0.50,0.25,0.25)) # quarter inch margins
#    par(bg=NA)
    par(mgp=c(1.5, 0.5, 0))
    sample_types <- as.data.frame(sample_types)
    if (length(unique(sample_types$id)) < 10) {
        border_info <- 'black'
        axisnames_value <- TRUE
        names_cex <- 0.5
    } else if (length(unique(sample_types$id)) < 70) {
        border_info <- 'black'
        axisnames_value <- TRUE
        names_cex <- 0.25
    } else {
        border_info <- 'transparent'
        axisnames_value <- FALSE
        names_cex <- 0.25
    }
    autocorrelations <- read.table(autocorrelation_file, header=TRUE, sep='\t')
    if( opt$sort_qc == 'magnitude' ) {
        ord <- order(autocorrelations[,2])
        ord <- ord[autocorrelations$Sample[ord] %in% sample_order_unique] # subsample by samples in Tumor/Normal pairs
        # sample color
        sample_types <- sample_types[match(autocorrelations$Sample[ord], sample_types$id),]
        color_order <- as.character(sample_types$type)
        color_order <- replace(color_order, color_order == 'tumor', default_color)
        color_order <- replace(color_order, color_order == 'normal', default_color_2)
        barplot(autocorrelations$Autocorrelation[ord], names.arg=autocorrelations$Sample[ord], las=1,  ylab="Autocorrelation", main="Sample autocorrelation", col=color_order, cex.lab=0.5, cex.axis=0.5, cex.main=0.75, cex.sub=0.5, cex.names=0.5, las=2, axisnames=axisnames_value, border=border_info)
    } else{
        autocorrelations <- autocorrelations[match(sample_order_unique, autocorrelations$Sample),]
        # sample color
        sample_types <- as.data.frame(sample_types)
        sample_types <- sample_types[match(autocorrelations$Sample, sample_types$id),]
        color_order <- as.character(sample_types$type)
        color_order <- replace(color_order, color_order == 'tumor', default_color)
        color_order <- replace(color_order, color_order == 'normal', default_color_2)
        barplot(autocorrelations$Autocorrelation, names.arg=autocorrelations$Sample, las=1,  ylab="Autocorrelation", main="Sample autocorrelation", col=color_order, cex.lab=0.5, cex.axis=0.5, cex.main=0.75, cex.sub=0.5, cex.names=names_cex, las=2, axisnames=axisnames_value, border=border_info)
    }
    abline(h=0.1, col="gray", lty=2)
}

plot_coverage_by_chromosome <- function(binest_output, chroms, sample){
    # Plots a genome coverage by each chromosome
    number.of.chroms <- length(chroms) # subtract label for genome-wide coverage
    # set colors
    ggplotColours <- function(n=6, h=c(0, 360) +15){
    if ((diff(h)%%360) < 1) h[2] <- h[2] - 360/n
    hcl(h = (seq(h[1], h[2], length = n)), c = 100, l = 65)
    }
    plot.col <- ggplotColours(n=number.of.chroms)
    plot.col <- c(plot.col, "#000000") # add black
    tab <- read.table(binest_output, colClasses=c("character", rep("numeric",3), "character"), header=TRUE, sep="\t")
    tab <- tab[(tab$NORMALIZED_SIZE <= 2) & (tab$CHROM %in% chroms) , ]

    l <- density(tab$NORMALIZED_SIZE, kernel=c('gaussian'), window = width) # get plot width
    tab_all <- tab
    tab_all$CHROM <- 'genome'
    tab <- rbind(tab, tab_all)
    tab$CHROM = factor(tab$CHROM, levels=c(chroms,'genome')) # order chroms
    p <- ggplot(aes(x=NORMALIZED_SIZE, color=CHROM, fill=CHROM), data=tab) +
    geom_density(aes_string(x='NORMALIZED_SIZE', y='..scaled..')) +
    facet_grid(CHROM ~ ., scales = "free_y", space = "free_y", margins=F) +
    theme_bw() +
    xlab("Normalized coverage") +
    ylab("") +
    theme(plot.title = element_text(hjust = 0.5)) +
    ggtitle(sample) +
    theme(panel.spacing = unit(0.09, "lines")) +
    theme(plot.title = element_text(size = 9, face = "bold")) +
    theme(strip.text.y = element_text(size=6, angle=0), axis.text.y = element_text(size=4), legend.position = "none") +
    coord_cartesian(ylim=c(0, 1.3), xlim = c(0, max(l$x))) +
    scale_fill_manual(values=plot.col) +
    scale_colour_manual(values=plot.col)
    print(p)
}


plot_coverage_variants <- function(type, file, chrom_lengths, chrom_running_sum, human_chroms, amp_log2_cutoff, del_log2_cutoff){
    # Plots that spans chromosomes based on coverage
    bicseq_col <- c('chrom1', 'start2', 'end3', 'binNum4', 'tumor5', 'tumor_expect6', 'normal7', 'normal_expect8', 'log2.copyRatio9', 'log2.TumorExpectRatio10') # don't need cause have header
    snv_col <- c('CHROM', 'POS', 'ID', 'REF', 'ALT', 'CALLED_BY', 'SNPEFF_GENE_NAME', 'COSMIC_GENE', 'COSMIC_AA_CHANGE', 'COSMIC_CDS', 'COSMIC_CNT', '1000G_AF', 'ExAC_AF', 'SNPEFF_IMPACT', 'SNPEFF_EFFECT', 'SNPEFF_FUNCTIONAL_CLASS', 'SNPEFF_AA_CHANGE', 'SNPEFF_CDS_CHANGE', 'SNPEFF_CODON_CHANGE', 'SNPEFF_EXON_ID', 'SNPEFF_GENE_BIOTYPE', 'SNPEFF_TRANSCRIPT_ID', 'TARGET_SCAN_miR_TARGET', 'MutationAssessor_score', 'MutationAssessor_pred', 'FATHMM_SOMATIC_score', 'FATHMM_SOMATIC_pred', 'CHASM_score', 'CHASM_pred', 'Actionable', 't_alt_count', 't_ref_count', 'n_alt_count', 'n_ref_count') # don't need cause have header
    titan_col <- c('chrom', 'start', 'RefBase', 'RefCount', 'NRefBase', 'NRefCount')
#    snv_col <- c('chrom', 'start', 'NA', 'NA', 'NA', 'NA', 'vaf')
    bpScale="Mb"
    scale=1000000
    label_loc <- chrom_running_sum[1:24] + chrom_lengths/2
    scaled_label_loc <- label_loc/scale
    scaled_chrom_running_sum <- chrom_running_sum/scale
    if (type == 'bic_seq'){
        tab <- read.table(file, header=TRUE)
    }
    if (type == 'snv'){
        tab <- file[[1]] # grab from precomputed dataframe
    }
    if (type == 'titan'){
        tab <- read.table(file, header=FALSE)
        colnames(tab) <- titan_col
    }
    for (chrom in human_chroms){
    # offset the alignments by the position when laid out for all chromosomes
        if (type == 'bic_seq'){
            tab$chrom <- as.character(tab$chrom)
            tab[tab$chrom == chrom,]$start <- tab[tab$chrom == chrom,]$start + chrom_running_sum[chrom]
            tab[tab$chrom == chrom,]$end <- tab[tab$chrom == chrom,]$end + chrom_running_sum[chrom]
        }
        if (type == 'titan'){
            tab$chrom <- as.character(tab$chrom)
            tab[tab$chrom == chrom,]$start <- tab[tab$chrom == chrom,]$start + chrom_running_sum[chrom]
        }
        if (type == 'snv'){
            tab$CHROM <- as.character(tab$CHROM)
            tab[tab$CHROM == chrom,]$POS <- tab[tab$CHROM == chrom,]$POS + chrom_running_sum[chrom]
        }
    }
    # plot titan
    if (type == 'titan'){
        ylim_low = 0
        ylim_high = 1
        plot(tab$start/scale,tab$NRefCount/(tab$NRefCount+tab$RefCount), col=alpha(list(default_color), 0.5), ylim=c(ylim_low,ylim_high), pch=16, bty="l",lwd=2,xaxt='n', xlim=c(0,scaled_chrom_running_sum[length(scaled_chrom_running_sum)]), main="B allele frequencies", cex = 0.2, cex.main = 0.75, ylab="Germline het BAF", xlab="Chromosome", cex.lab=0.5, cex.axis=0.75)
    }
    # plot snv
    if (type == 'snv'){
        ylim_low = 0
        ylim_high = 1
        plot(tab$POS/scale, tab$t_alt_count/(tab$t_ref_count + tab$t_alt_count), ylim=c(ylim_low,ylim_high), col=alpha(list(default_color_2), 0.5), pch=16, bty="l", lwd=2, xaxt='n', xlim=c(0,scaled_chrom_running_sum[length(scaled_chrom_running_sum)]),  ylab="Somatic SNV VAF", xlab="Chromosome", cex.lab=0.5, cex.axis=0.75, cex=0.5, main="Somatic variant allele frequencies called by two or more callers", cex.main = 0.75)
    }
    # plot bicseq
    if (type == 'bic_seq'){
        ylim_low=-4
        ylim_high=4
        plot(NA, NA, xlim=c(0,chrom_running_sum[length(chrom_running_sum)]/scale), ylim=c(ylim_low,ylim_high), main="Copy number variants", cex.main = 0.75, ylab="log2ratio", xlab="Chromosome", bty="l",lwd=2,xaxt='n', cex.lab=0.5, cex.axis=0.75)
        for (i in 1:nrow(tab)){
            if (tab$log2.copyRatio[i] > amp_log2_cutoff || tab$log2.copyRatio[i] < del_log2_cutoff){
            lines(x=c(tab$start[i]/scale,tab$end[i]/scale), y=c(tab$log2.copyRatio[i],tab$log2.copyRatio[i]),pch=15, cex=0.2,type='l',col="red",lwd=2.5)
            }else{
            lines(x=c(tab$start[i]/scale,tab$end[i]/scale), y=c(tab$log2.copyRatio[i],tab$log2.copyRatio[i]),pch=15, cex=0.2,type='l',col="green",lwd=2.5)
            }
        }
        lines(c(0,scaled_chrom_running_sum[24]),c(1,1),col="darkgrey",lty=2)
        lines(c(0,scaled_chrom_running_sum[24]),c(0.2,0.2),col="darkgrey",lty=2)
        lines(c(0,scaled_chrom_running_sum[24]),c(0,0),col="black",lty=2)
        lines(c(0,scaled_chrom_running_sum[24]),c(-0.235,-0.235),col="darkgrey",lty=2)
        lines(c(0,scaled_chrom_running_sum[24]),c(-1,-1),col="darkgrey",lty=2)
    }
    # use scaled: scaled_label_loc  scaled_chrom_running_sum
    for (i in 1:length(human_chroms)){
        lines(x=c(scaled_chrom_running_sum[i],scaled_chrom_running_sum[i]), y=c(ylim_low,ylim_high),pch=15, cex=1.0,type='l',col="grey",lwd=1.5)
    }
    axis(side=1, at=scaled_label_loc, labels=human_chroms, tick=T, cex.axis=0.5)
}

two_plus_callers <- function(files, type, snv_callers=c('mutect', 'strelka', 'lofreq'), indel_callers=c('pindel', 'strelka', 'scalpel')){
    # returns table of only 2+ caller calls
    # for each file
    if (type == 'snv'){
        caller_list = snv_callers
    }
    if (type == 'indel'){
        caller_list = indel_callers
    }
    all <- paste(caller_list, collapse='-')
    two_plus_calls <- NULL
    for (i in 1:length(files)){
        tab <- read.table(files[i], header=TRUE)
        tab$CALLED_BY <- as.character(tab$CALLED_BY)
        tab$CALLED_BY <- gsub('Intersection', all, tab$CALLED_BY) # show all callers
        two_plus_calls[[files[i]]] <- tab[which(grepl('-', tab$CALLED_BY)),]
    }
    return(two_plus_calls)
}


all_callers <- function(files, type, snv_callers=c('mutect', 'strelka', 'lofreq'), indel_callers=c('pindel', 'strelka', 'scalpel')){
    # returns table of only 2+ caller calls
    if (type == 'snv'){
        caller_list = snv_callers
    }
    if (type == 'indel'){
        caller_list = indel_callers
    }
    all <- paste(caller_list, collapse='-')
    all_calls <- NULL
    for (i in 1:length(files)){
        tab <- read.table(files[i], header=TRUE)
        tab$CALLED_BY <- as.character(tab$CALLED_BY)
        tab$CALLED_BY <- gsub('Intersection', all, tab$CALLED_BY) # show all callers
        all_calls[[files[i]]] <- tab
    }
    return(all_calls)
}


plot_2_plus_callers <- function(files, samples, type, plot_type, snv_callers=c('mutect', 'strelka', 'lofreq'), indel_callers=c('pindel', 'strelka', 'scalpel')){
    # Plot barplot of calls by two or more callers
    # NOTE: CURRENTLY DEPENDS ON FILE TO BE IN SAMPLE ORDER. SWITCH TO REORDERING!
    # plots
    library(lattice)
    fnx = function(x){length(unlist(strsplit(as.character(x), "")))}
    longest_pair_name <- max(sapply(samples, fnx))
    keyheight = 1 # 0.5
    title_size = 18 # 9
    text_size = 16 # 6
    if (longest_pair_name < 27) {
        name_size = 8 # 4
    } else {
        name_size = 6 # 3
    }
    if (length(samples) < 70) {
        border_info = 'black'
        name_color = 'black'
    } else {
        border_info = 'transparent'
        name_color = 'transparent'
    }
    snv_col <- c('CHROM', 'POS', 'ID', 'REF', 'ALT', 'CALLED_BY', 'SNPEFF_GENE_NAME', 'COSMIC_GENE', 'COSMIC_AA_CHANGE', 'COSMIC_CDS', 'COSMIC_CNT', '1000G_AF', 'ExAC_AF', 'SNPEFF_IMPACT', 'SNPEFF_EFFECT', 'SNPEFF_FUNCTIONAL_CLASS', 'SNPEFF_AA_CHANGE', 'SNPEFF_CDS_CHANGE', 'SNPEFF_CODON_CHANGE', 'SNPEFF_EXON_ID', 'SNPEFF_GENE_BIOTYPE', 'SNPEFF_TRANSCRIPT_ID', 'TARGET_SCAN_miR_TARGET', 'MutationAssessor_score', 'MutationAssessor_pred', 'FATHMM_SOMATIC_score', 'FATHMM_SOMATIC_pred', 'CHASM_score', 'CHASM_pred', 'Actionable', 't_alt_count', 't_ref_count', 'n_alt_count', 'n_ref_count') # don't need cause have header
    if (type == 'snv'){
        caller_list = snv_callers
    }
    if (type == 'indel'){
        caller_list = indel_callers
    }
    calls <- data.frame(matrix(nrow = 0, ncol = 3, dimnames = list(NULL, c('sample', 'caller', 'Freq'))))
    caller_agree <- data.frame(matrix(nrow = 0, ncol = 3, dimnames = list(NULL, c('sample', 'callers_agreeing', 'Freq'))))
    all <- paste(caller_list, collapse='-')
    for (i in 1:length(files)){
        # Count calls per caller
        tab <- files[i][[1]]
        if (plot_type == 'by_caller'){
            caller <- c(unlist(strsplit(tab$CALLED_BY[], '-'), recursive=FALSE)) # two plus only tab

            counts <- data.frame('caller' = caller_list, 'Freq' = rep(0,length(caller_list))) # initialize counts for all callers
            observed_counts <- as.data.frame(table(caller))
            counts$Freq <- observed_counts[match(counts$caller, observed_counts$caller),2] # update with observed_counts (ordered to match counts)
            counts[is.na(counts)] <- 0 # reset NA to 0
            if (length(counts$Freq) == 0){
                counts$Freq <- rep(0,length(caller_list)) # refill if R removes the empty column

            }
            sample <- rep(samples[i], nrow(counts)) # fill in sample names
            file_calls <- cbind(sample, counts)
            calls <- rbind(calls, file_calls)
#            print(calls)
        }
        if (plot_type == 'by_agree'){
            # Count agreeing calls
            called <- (strsplit(tab$CALLED_BY, '-'))
            file_callers_agreeing <- NULL
            for (j in 1:length(called)){
                file_callers_agreeing[j] <- length(called[[j]])
            }
            file_callers_agreeing_counts <- as.data.frame(table(file_callers_agreeing))
            sample <- rep(samples[i], nrow(file_callers_agreeing_counts)) # fill in sample names
            file_agreeing_calls <- cbind(sample, file_callers_agreeing_counts)
            colnames(file_agreeing_calls) <- c('sample', 'callers_agreeing', 'Freq')
            caller_agree <- rbind(caller_agree, file_agreeing_calls)
        }
    }
    
    if (type == 'snv'){
        if (plot_type == 'by_caller'){
            if( opt$sort_results == 'magnitude' ) {
                order_data <- aggregate(Freq ~ sample, data=calls, max)
                magnitude_order <- reorder(order_data$sample, as.numeric(as.character(order_data$Freq)))
                calls$sample <- factor(calls$sample, levels(magnitude_order))
            } else {
                calls$sample <- factor(calls$sample, levels=sample_order_pairs)
            }
            p <- ggplot(data=calls, aes(x=sample, y=as.numeric(as.character(Freq)), fill=caller)) +
                    geom_bar(stat = "identity", color=border_info, position = position_dodge(width = .8), width = 0.7) +
                    ylim(0, max(as.numeric(as.character(calls$Freq)))) +
                    scale_x_discrete(drop=F) +
                    theme_bw() +
                    ylab('Number of SNVs called') +
                    xlab('') +
                    theme(plot.title = element_text(size = title_size, face='bold')) +
                    ggtitle('Single nucleotide variants by caller') +
                    scale_fill_manual(values=report_col[4:6]) +
                    theme(legend.position = "top") +
                    theme(text = element_text(size=text_size)) +
                    theme(plot.title = element_text(hjust = 0.5)) +
                    theme(axis.line = element_line(colour = "black"),
                        panel.grid.major = element_blank(),
                        panel.grid.minor = element_blank(),
                        panel.border = element_blank(),
                        panel.background = element_blank()) +
                    theme(axis.text.x = element_text(angle = 45, size=name_size, hjust=1, color=name_color)) +
                    guides(fill = guide_legend(keyheight=keyheight, title = "Caller", title.position = "top", title.hjust=0.5))
        }
        if (plot_type == 'by_agree'){
            #  ===================================
            #  Make ggplot table of caller counts
            #  ===================================
            callers_agreeing <- rep(caller_agree$callers_agreeing, times=as.numeric(as.character(caller_agree$Freq)))
            Sample <- rep(caller_agree$sample, times=as.numeric(as.character(caller_agree$Freq)))
            bar_plot_data <- data.frame(Sample, callers_agreeing)
            #  ===================================
            #  ggplot caller counts
            #  ===================================
            if( opt$sort_results == 'magnitude' ) {
                order_data <- aggregate(Freq ~ sample, data=caller_agree, sum)
                magnitude_order <- reorder(order_data$sample, as.numeric(as.character(order_data$Freq)))
                bar_plot_data$Sample <- factor(bar_plot_data$Sample, levels(magnitude_order))
            } else {
                bar_plot_data$Sample <- factor(bar_plot_data$Sample, levels=sample_order_pairs)
            }
            bar_plot_data$callers_agreeing <- factor(bar_plot_data$callers_agreeing, c("1", "2", "3"))
            p <- ggplot(data=bar_plot_data, aes(Sample)) + geom_bar(aes(fill=callers_agreeing), color=border_info) +
                theme_bw() +
                ylab('Number of SNV calls') +
                xlab('') +
                theme(plot.title = element_text(size = title_size, face='bold')) +
                ggtitle('Caller agreement: Single nucleotide variants') +
                scale_fill_manual(values=report_col[1:3]) +
                theme(legend.position = "top") +
                theme(text = element_text(size=text_size)) +
                theme(plot.title = element_text(hjust = 0.5)) +
                theme(axis.line = element_line(colour = "black"),
                    panel.grid.major = element_blank(),
                    panel.grid.minor = element_blank(),
                    panel.border = element_blank(),
                    panel.background = element_blank()) +
                theme(axis.text.x = element_text(angle = 45, size=name_size, hjust=1, color=name_color)) +
                guides(fill = guide_legend(keyheight=keyheight, title = "Number of callers", title.position = "top", title.hjust=0.5, reverse=TRUE))
        }
    }
    if (type == 'indel'){
        if (plot_type == 'by_caller'){
            #  ===================================
            #  Make ggplot table of caller counts
            #  ===================================
            if( opt$sort_results == 'magnitude' ) {
                order_data <- aggregate(Freq ~ sample, data=calls, max)
                magnitude_order <- reorder(order_data$sample, as.numeric(as.character(order_data$Freq)))
                calls$sample <- factor(calls$sample, levels(magnitude_order))
            } else {
                calls$sample <- factor(calls$sample, levels=sample_order_pairs)
            }
            p <- ggplot(data=calls, aes(x=sample, y=as.numeric(as.character(Freq)), fill=caller)) +
                    geom_bar(stat = "identity", color=border_info, position = position_dodge(width = .8), width = 0.7) +
                    ylim(0, max(as.numeric(as.character(calls$Freq)))) +
                    scale_x_discrete(drop=F) +
                    theme_bw() +
                    ylab('Number of INDELs called') +
                    xlab('') +
                    theme(plot.title = element_text(size = title_size, face='bold')) +
                    ggtitle('INDELs by caller') +
                    scale_fill_manual(values=report_col[4:6]) +
                    theme(legend.position = "top") +
                    theme(text = element_text(size=text_size)) +
                    theme(plot.title = element_text(hjust = 0.5)) +
                    theme(axis.line = element_line(colour = "black"),
                        panel.grid.major = element_blank(),
                        panel.grid.minor = element_blank(),
                        panel.border = element_blank(),
                        panel.background = element_blank()) +
                    theme(axis.text.x = element_text(angle = 45, size=name_size, hjust=1, color=name_color)) +
                    guides(fill = guide_legend(keyheight=keyheight, title = "Caller", title.position = "top", title.hjust=0.5))
        }
        if (plot_type == 'by_agree'){
            callers_agreeing <- rep(caller_agree$callers_agreeing, times=as.numeric(as.character(caller_agree$Freq)))
            Sample <- rep(caller_agree$sample, times=as.numeric(as.character(caller_agree$Freq)))
            bar_plot_data <- data.frame(Sample, callers_agreeing)
            if( opt$sort_results == 'magnitude' ) {
                order_data <- aggregate(Freq ~ sample, data=caller_agree, sum)
                magnitude_order <- reorder(order_data$sample, as.numeric(as.character(order_data$Freq)))
                bar_plot_data$Sample <- factor(bar_plot_data$Sample, levels(magnitude_order))
            } else {
                bar_plot_data$Sample <- factor(bar_plot_data$Sample, levels=sample_order_pairs)
            }
            bar_plot_data$callers_agreeing <- factor(bar_plot_data$callers_agreeing, c("1", "2", "3"))
            p <- ggplot(data=bar_plot_data, aes(Sample)) + geom_bar(aes(fill=callers_agreeing), color=border_info) +
                theme_bw() +
                ylab('Number of INDEL calls') +
                xlab('') +
                theme(plot.title = element_text(size = title_size, face='bold')) +
                ggtitle('Caller agreement: INDELs') +
                scale_fill_manual(values=report_col[1:3]) +
                theme(legend.position = "top") +
                theme(text = element_text(size=text_size)) +
                theme(plot.title = element_text(hjust = 0.5)) +
                theme(axis.line = element_line(colour = "black"),
                    panel.grid.major = element_blank(),
                    panel.grid.minor = element_blank(),
                    panel.border = element_blank(),
                    panel.background = element_blank()) +
                theme(axis.text.x = element_text(angle = 45, size=name_size, hjust=1, color=name_color)) +
                guides(fill = guide_legend(keyheight=0.5, title = "Number of callers", title.position = "top", title.hjust=0.5, reverse=TRUE))

        }
    }
    print(p)
}

replacer <- function(string, prefix = "filler_") ifelse(substring(string, 1, nchar(prefix)) == prefix,'  ',string)

plot_vaf_distributions <- function(vaf_percents){
    # plot density of Tumor VAF (in percent)
    # plots a panel of all VAFs
    # NOTE: CURRENTLY DEPENDS ON FILE TO BE IN SAMPLE ORDER. SWITCH TO REORDER!
    library(lattice)
    strip_cex = 0.75
    border_info = 'black'
    # add geom_line( aes(group =ids), size=0.5) for lines
    number = length(levels(vaf_percents$tumor))
    if (number < 10) {
        for (i in seq(1, 10 - number)) {
            levels(vaf_percents$tumor) <- append(levels(vaf_percents$tumor), paste0('filler_', i))
            labels
        }
    }
    p <- ggplot(vaf_percents,aes(x=vaf_percent, y=..density..))
    p <- p + geom_histogram(colour='black', binwidth=2, fill=default_color) +
        geom_density() +
        facet_wrap( ~ tumor, ncol=5, nrow=3, drop=FALSE, labeller=as_labeller(replacer)) +
        theme_bw() +
        xlab("Tumor VAF") +
        ylab("Density") +
        theme(plot.title = element_text(size = 20, face='bold')) +
        ggtitle('Density of Tumor VAF for SNVs called by two or more callers') +
        theme(legend.position = "none") +
        theme(strip.background = element_rect(fill=default_color)) +
        theme(strip.text.x = element_text(size = 15, face='bold')) +
        theme(text = element_text(size=15)) +
        theme(plot.title = element_text(hjust = 0.5))
    print(p)
}


plot_sv_by_conf <- function(SVs){
    # Plot SV calls based on whether they are in the union or T/N calls or
    # are also  somatic calls or are also high confidence somatic calls.
    # NOTE: CURRENTLY DEPENDS ON FILE TO BE IN SAMPLE ORDER. SWITCH TO REORDER!
    SVs$conf <- factor(SVs$conf, c('union', 'somatic', 'high_conf'))
    SVs <- SVs[SVs$conf != 'union',]
    SVs$conf <- factor(SVs$conf, c('somatic', 'high_conf'))
    if (length(unique(SVs$sample)) < 70) {
        border_info = 'black'
        name_color = 'black'
    } else {
        border_info = 'transparent'
        name_color = 'transparent'
    }
    if( opt$sort_results == 'magnitude' ) {
        order_data <- aggregate(count ~ sample, data=SVs, sum)
        magnitude_order <- reorder(order_data$sample, as.numeric(as.character(order_data$count)))
        SVs$sample <- factor(SVs$sample, levels(magnitude_order))
    } else {
        SVs$sample <- factor(SVs$sample, levels=sample_order_pairs)
    }
    fnx = function(x){length(unlist(strsplit(as.character(x), "")))}
    longest_pair_name <- max(sapply(SVs$sample, fnx))
    if (longest_pair_name < 27) {
        name_size = 8
    } else {
        name_size = 6
    }
    ylim_values <- aggregate(as.numeric(as.character(SVs$count)), by=list(Category=SVs$sample), FUN=sum)
    ylim_value <- max(ylim_values$x)
    p <- ggplot(data=SVs, aes(x=sample, y=as.numeric(as.character(count)), fill=conf)) +
        geom_bar(stat = "identity", color=border_info) +
        ylim(0, ylim_value) +
        scale_x_discrete(drop=F) +
        theme_bw() +
        ylab('Number of SV calls') +
        xlab('') +
        theme(plot.title = element_text(size = 18, face='bold')) +
        ggtitle('') +
        scale_fill_manual(values=report_col[1:3]) +
        theme(legend.position = "top") +
        theme(text = element_text(size=16)) +
        theme(plot.title = element_text(hjust = 0.5)) +
        theme(axis.line = element_line(colour = "black"),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_blank(),
            panel.background = element_blank()) +
        theme(axis.text.x = element_text(angle = 45, size=name_size, hjust=1, color=name_color)) +
        guides(fill = guide_legend(keyheight=1, title = "Call confidence", title.position = "top", title.hjust=0.5))
    print(p)

}


plot_mutational_signatures_for_sample <- function(data_file, two_plus, sample) {
    # plot mutational catalog barplots
    # can plot for 2 plus callers if --two_plus flag is used
    font.cex <- 0.5
    data <- read.table(data_file, sep="\t", header=F)
    max_val <- max(data[[3]])
    data$col <- NA
    data[data$V1=='C>A',]$col = "blue"
    data[data$V1=='C>G',]$col = "black"
    data[data$V1=='C>T',]$col = "red"
    data[data$V1=='T>A',]$col = "grey"
    data[data$V1=='T>C',]$col = "green"
    data[data$V1=='T>G',]$col = "pink"

    data2 = rbind(data[data$V1=='C>A',], data[data$V1=='C>G',], data[data$V1=='C>T',], data[data$V1=='T>A',], data[data$V1=='T>C',], data[data$V1=='T>G',])
    max_val = max_val*1.1
    label_height = 0.06 * max_val
    par(lwd = 0.2)
    if (two_plus){
        barplot(data2[,3], las=2, names.arg=data2[,2], col = data2$col, ylim=c(0, max_val), ylab="Percentage of autosomal SNVs", main=paste0(sample, " (2 or more callers)"), cex.lab=0.50, cex.axis=0.50, cex.main=0.75, cex.sub=0.5, cex.names=0.15)
    } else {
        barplot(data2[,3], las=2, names.arg=data2[,2], col = data2$col, ylim=c(0, max_val), ylab="Percentage of autosomal SNVs", main=paste0(sample, " (2 or more callers)"), cex.lab=0.50, cex.axis=0.50, cex.main=0.75, cex.sub=0.5, cex.names=0.15)
    }
    # plot header graphic
    rect(0, max_val - label_height, 19.5, max_val, col="blue")
    rect(19.5, max_val - label_height, 39, max_val, col="black")
    rect(39, max_val - label_height, 58.5, max_val, col="red")
    rect(58.5, max_val - label_height, 78, max_val, col="grey")
    rect(78, max_val - label_height, 97.5, max_val, col="green")
    rect(97.5, max_val - label_height, 117, max_val, col="pink")
    text(10, max_val-label_height/2, "C>A", cex=font.cex, col="white")
    text(29.5, max_val-label_height/2, "C>G", cex=font.cex, col="white")
    text(49, max_val-label_height/2, "C>T", cex=font.cex, col="white")
    text(68.5, max_val-label_height/2, "T>A", cex=font.cex, col="black")
    text(88, max_val-label_height/2, "T>C", cex=font.cex, col="black")
    text(107.5, max_val-label_height/2, "T>G", cex=font.cex, col="black")
}

#######################################################################
# Generic formating functions
#######################################################################

print_png_4 <- function(temp_output_file, fun, args){
    # Plots a graph as png for a 4 panel slide
    png(filename=temp_output_file, width=4, height=3, units='in', res=300)
    par(mai=c(0.50,0.50,0.25,0.25)) # quarter inch margins
    par(bg=NA)
    par(mgp=c(1, 0.5, 0))
    do.call(fun, args)
    dev.off()
}

print_png_4_square <- function(temp_output_file, fun, args){
    # Plots a graph as png for a 4 panel slide
    png(filename=temp_output_file, width=4, height=4, units='in', res=300)
    par(mai=c(0.50,0.50,0.25,0.25)) # quarter inch margins
    par(bg=NA)
    par(mgp=c(3, 0.5, 0))
    do.call(fun, args)
    dev.off()
}

print_png_2 <- function(temp_output_file, fun, args){
    # Plots a graph as png for a 2 panel slide
    png(filename=temp_output_file, width=4, height=5, units='in', res=600) # for concordance
        par(mai=c(0.50,0.50,0.25,0.25)) # quarter inch margins
        par(bg=NA)
        par(mgp=c(1, 0.5, 0))
        do.call(fun, args)
        dev.off()
}

print_png_1 <- function(temp_output_file, fun, args){
    # Plots a graph as png for a 2 panel slide
    png(filename=temp_output_file, width=8, height=5, units='in', res=300)
    par(mai=c(0.50,0.50,0.25,0.25)) # quarter inch margins
    par(bg=NA)
    par(mgp=c(1, 0.5, 0))
    do.call(fun, args)
    dev.off()
}

print_png_1_high_res <- function(temp_output_file, fun, args){
    # Plots a graph as png for a 2 panel slide
    png(filename=temp_output_file, width=16, height=10, units='in', res=600)
    par(mai=c(0.50,0.50,0.25,0.25)) # quarter inch margins
    par(bg=NA)
    par(mgp=c(1, 0.5, 0))
    do.call(fun, args)
    dev.off()
}

print_png_1_high_res_square <- function(temp_output_file, fun, args){
    # Plots a graph as png for a 2 panel slide
    png(filename=temp_output_file, width=16, height=10, units='in', res=600)
    par(mai=c(0.50,0.50,0.25,0.25)) # quarter inch margins
    par(bg=NA)
    par(mgp=c(1, 0.5, 0))
    do.call(fun, args)
    dev.off()
}

print_png_chroms <- function(temp_output_file, fun, args){
    # Plots a graph as png for a 3 panel slide
    # meant for whole chromosome views
    png(filename=temp_output_file, width=8, height=2, units='in', res=300)
    par(mai=c(0.50,0.50,0.25,0.25)) # quarter inch margins
    par(bg=NA)
    par(mgp=c(2, 0.5, 0))
    do.call(fun, args) # run graph specific-plot functions
    dev.off()
}

print_png_9 <- function(temp_output_file, fun, args){
    # Plots a graph as png for a 3 panel slide
    # meant for whole chromosome views
    png(filename=temp_output_file, width=3, height=2, units='in', res=400)
    par(mai=c(0.50,0.50,0.25,0.25)) # quarter inch margins
    par(bg=NA)
    par(mgp=c(1, 0.5, 0))
    do.call(fun, args) # run graph specific-plot functions
    dev.off()
}


print_lower_left <- function(mydoc, plot_file){
    # Print one out of four plots
    mydoc <- addImage(mydoc, plot_file, width=4, height=3,offx=1, offy=4.2, par.properties = parLeft() )
    return(mydoc)
}
print_upper_left <- function(mydoc, plot_file){
    # Print one out of four plots
    mydoc <- addImage(mydoc, plot_file, width=4, height=3,offx=1, offy=1.2, par.properties = parLeft() )
    return(mydoc)
}
print_lower_right <- function(mydoc, plot_file){
    # Print one out of four plots
    mydoc <- addImage(mydoc, plot_file, width=4, height=3,offx=5, offy=4.2, par.properties = parRight() )
    return(mydoc)
}
print_upper_right <- function(mydoc, plot_file){
    # Print one out of four plots
    mydoc <- addImage(mydoc, plot_file, width=4, height=3,offx=5, offy=1.2, par.properties = parRight() )
    return(mydoc)
}
print_left <- function(mydoc, plot_file){
    # Print one out of two plots
    mydoc <- addImage(mydoc, plot_file, width=4, height=5,offx=1, offy=1.2, par.properties = parLeft() )
    return(mydoc)
}
print_right <- function(mydoc, plot_file){
    # Print one out of two plots
    mydoc <- addImage(mydoc, plot_file, width=4, height=5,offx=5, offy=1.2, par.properties = parRight() )
    return(mydoc)
}

print_center <- function(mydoc, plot_file){
    # Print one out of two plots
    mydoc <- addImage(mydoc, plot_file, width=8, height=5,offx=1, offy=1.2, par.properties = parLeft() )
    return(mydoc)
}

print_center_square <- function(mydoc, plot_file){
    # Print one out of two plots
    mydoc <- addImage(mydoc, plot_file, width=5, height=5,offx=3, offy=1.2, par.properties = parLeft() )
    return(mydoc)
}


add_slide_4 <- function(slide_title, slide_file, mydoc, plot_files, paper_info=FALSE){
    # Fill out a slide with four plots
    mydoc <- addSlide( mydoc, slide.layout = as.character(slide.layouts(mydoc)[4]))
    mydoc <- addTitle( mydoc, slide_title)
    # upper_right
    mydoc <- print_upper_right(mydoc, as.character(plot_files[1]))
    #upper_left
    mydoc <- print_upper_left(mydoc, as.character(plot_files[2]))
    #lower right
    mydoc <- print_lower_right(mydoc, as.character(plot_files[3]))
    #lower_left
    mydoc <- print_lower_left(mydoc, as.character(plot_files[4]))
    if (class(paper_info) != "logical"){
        mydoc <- addParagraph( mydoc, value = paper_info,offx=1, offy=7.1 , width=8, height=1, par.properties=parProperties(text.align="center") )
    }
    writeDoc( mydoc, file=slide_file )
}

add_slide_2 <- function(slide_title, slide_file, mydoc, plot_files, paper_info=FALSE){
    # Fill out a slide with two plots
    mydoc <- addSlide( mydoc, slide.layout = as.character(slide.layouts(mydoc)[4]))
    mydoc <- addTitle( mydoc, slide_title)
    # left
    mydoc <- print_left(mydoc, as.character(plot_files[1]))
    # right
    mydoc <- print_right(mydoc, as.character(plot_files[2]))
    if (class(paper_info) != "logical"){
        mydoc <- addParagraph( mydoc, value = paper_info,offx=1, offy=7.1 , width=8, height=1, par.properties=parProperties(text.align="center") )
    }
    writeDoc( mydoc, file=slide_file )
}

add_slide_2_top <- function(slide_title, slide_file, mydoc, plot_files, paper_info=FALSE){
    # Fill out a slide with two plots in the upper part of the slide
    mydoc <- addSlide( mydoc, slide.layout = as.character(slide.layouts(mydoc)[4]))
    mydoc <- addTitle( mydoc, slide_title)
    # upper_right
    mydoc <- print_upper_right(mydoc, as.character(plot_files[1]))
    #upper_left
    mydoc <- print_upper_left(mydoc, as.character(plot_files[2]))
    if (class(paper_info) != "logical"){
        mydoc <- addParagraph( mydoc, value = paper_info,offx=1, offy=7.1 , width=8, height=1, par.properties=parProperties(text.align="center") )
    }
    return(mydoc)
}


add_slide_1 <- function(slide_title, slide_file, mydoc, plot_files, paper_info){
    # Fill out a slide with one plot
    mydoc <- addSlide( mydoc, slide.layout = as.character(slide.layouts(mydoc)[4]))
    mydoc <- addTitle( mydoc, slide_title)
    # center
    mydoc <- print_center(mydoc, as.character(plot_files[1]))
    if (class(paper_info) != "logical"){
        mydoc <- addParagraph( mydoc, value = paper_info,offx=1, offy=7.1 , width=8, height=1, par.properties=parProperties(text.align="center") )
    }
    writeDoc( mydoc, file=slide_file )
}

add_slide_1_square <- function(slide_title, slide_file, mydoc, plot_files, paper_info){
    # Fill out a slide with one plot
    mydoc <- addSlide( mydoc, slide.layout = as.character(slide.layouts(mydoc)[4]))
    mydoc <- addTitle( mydoc, slide_title)
    # center
    mydoc <- print_center_square(mydoc, as.character(plot_files[1]))
    if (class(paper_info) != "logical"){
    mydoc <- addParagraph( mydoc, value = paper_info,offx=1, offy=7.1 , width=8, height=1, par.properties=parProperties(text.align="center") )
    }
    writeDoc( mydoc, file=slide_file )
}


add_slide_table <- function(slide_title, slide_file, mydoc, MyFTable, sample_count, paper_info=FALSE){
    # Fill out a slide with table
    mydoc <- addSlide( mydoc, slide.layout = as.character(slide.layouts(mydoc)[4]))
    mydoc <- addTitle( mydoc, slide_title)
    mydoc <- addFlexTable( mydoc, MyFTable, width=8, height=4,offx=2, offy=2)
    if (class(paper_info) != "logical"){
        mydoc <- addParagraph( mydoc, value = paper_info,offx=1, offy=7.1 , width=8, height=1, par.properties=parProperties(text.align="center") )
    }
    writeDoc( mydoc, file=slide_file )
}

add_slide_chroms <- function(slide_title, slide_file, mydoc, plot_files, paper_info=FALSE){
    # Fill out a slide with one to three plot files (depending
    # on how many files are passed in)
    if (length(plot_files) != 3){
        cat('Error add_slide_chroms designed for three plots')
        q(status=1)
    }
    mydoc <- addSlide( mydoc, slide.layout = as.character(slide.layouts(mydoc)[4]))
    mydoc <- addTitle( mydoc, slide_title)
    # left
    mydoc <- addImage(mydoc, plot_files[[1]], width=8, height=2,offx=1, offy=1.25, par.properties = parLeft() )
    if (!is.na(plot_files[[2]])){
        mydoc <- addImage(mydoc, plot_files[[2]], width=8, height=2,offx=1, offy=3.25, par.properties = parLeft() )
    }
    if (!is.na(plot_files[[3]])){
        mydoc <- addImage(mydoc, plot_files[[3]], width=8, height=2,offx=1, offy=5.25, par.properties = parLeft() )
    }
    if (class(paper_info) != "logical"){
        mydoc <- addParagraph( mydoc, value = paper_info,offx=1, offy=7.1 , width=8, height=1, par.properties=parProperties(text.align="center") )
    }
    writeDoc( mydoc, file=slide_file )
}


add_slide_9 <- function(slide_title, slide_file, mydoc, plot_files, paper_info=FALSE){
    # Fill out a slide with one to 9 plot files (depending
    # on how many files are passed in
    if (length(plot_files) != 9){
        cat('Error add_slide_9 designed for nine plots')
        q(status=1)
    }
    mydoc <- addSlide( mydoc, slide.layout = as.character(slide.layouts(mydoc)[4]))
    mydoc <- addTitle( mydoc, slide_title)
    # left
    mydoc <- addImage(mydoc, plot_files[[1]], width=3, height=2,offx=1, offy=1.25, par.properties = parLeft() )
    if (!is.na(plot_files[[2]])){
        mydoc <- addImage(mydoc, plot_files[[2]], width=3, height=2,offx=1, offy=3.25, par.properties = parLeft() )
    }
    if (!is.na(plot_files[[3]])){
        mydoc <- addImage(mydoc, plot_files[[3]], width=3, height=2,offx=1, offy=5.25, par.properties = parLeft() )
    }
    
    if (!is.na(plot_files[[4]])){
        mydoc <- addImage(mydoc, plot_files[[4]], width=3, height=2,offx=4, offy=1.25, par.properties = parLeft() )
    }
    
    if (!is.na(plot_files[[5]])){
        mydoc <- addImage(mydoc, plot_files[[5]], width=3, height=2,offx=4, offy=3.25, par.properties = parLeft() )
    }
    if (!is.na(plot_files[[6]])){
        mydoc <- addImage(mydoc, plot_files[[6]], width=3, height=2,offx=4, offy=5.25, par.properties = parLeft() )
    }
    
    if (!is.na(plot_files[[7]])){
        mydoc <- addImage(mydoc, plot_files[[7]], width=3, height=2,offx=7, offy=1.25, par.properties = parLeft() )
    }
    
    if (!is.na(plot_files[[8]])){
        mydoc <- addImage(mydoc, plot_files[[8]], width=3, height=2,offx=7, offy=3.25, par.properties = parLeft() )
    }
    if (!is.na(plot_files[[9]])){
        mydoc <- addImage(mydoc, plot_files[[9]], width=3, height=2,offx=7, offy=5.25, par.properties = parLeft() )
    }

    
    if (class(paper_info) != "logical"){
        mydoc <- addParagraph( mydoc, value = paper_info,offx=1, offy=7.1 , width=8, height=1, par.properties=parProperties(text.align="center") )
    }
    writeDoc( mydoc, file=slide_file )
}






#######################################################################
# Run main program
#######################################################################

# Open a power point and add slides and figures to them
#mydoc <- pptx(title = paste0(project," report"),
#        template = '/gpfs/commons/home/jshelton/test/NYGC_ColorPresentationTemplate_BasicConfidential-Updated.pptx')
sample_count <- length(tumor_normal_pairs$sample) # get size of project
mydoc <- pptx(title = paste0(project," report"),
    template = '/gpfs/commons/home/jshelton/pipelines/somatic/plotting/NYGC_ColorPresentationTemplate_BasicConfidential-Updated.pptx')
#[29] "1_No Logo Section Opt. A "
#[52] "1_Basic Branded Title"
mydoc <- addSlide( mydoc, slide.layout = as.character(slide.layouts(mydoc)[52]), bookmark=1)
mydoc <- addTitle( mydoc, paste0('Report: ', opt$name, ' ', opt$analyst))
##  print layout options
#slide.layouts(mydoc)
##  slide dimensions
#dim(mydoc)
######################################################################
# Prep table of sample names and sample types (for color coding)
sample_types <- NULL
tumors <- cbind(tumor_normal_pairs$tumor, rep('tumor', length(tumor_normal_pairs$tumor)))
normals <- cbind(tumor_normal_pairs$normal, rep('normal', length(tumor_normal_pairs$normal)))
sample_types <- rbind(tumors, normals)
colnames(sample_types) <- c('id','type')

#####################################################################
### First slide plots ###

# add citations
#paper_info_bedtools <- pot('Quinlan et al. 2010', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2832824/')
paper_info_gatk <- pot('McKenna et al. 2010', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2928508/')
#paper_info_samtools <- pot('Li et al. 2009', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/19505943')
paper_info_picard_tool <- pot('Picard tool', textProperties( color=default_color ), hyperlink='http://broadinstitute.github.io/picard')


if ((!is.na(insert_file)) & (!is.na(quality_by_cycle_file)) & (!is.na(picard_coverage_file)) & (file.exists(insert_file)) & (file.exists(quality_by_cycle_file)) & (file.exists(picard_coverage_file))){
    insert_size_plot_file <- paste0(opt$output_prefix, '_insert_size_plot.png')
    quality_by_cycle_plot_file <- paste0(opt$output_prefix, '_quality_by_cycle_plot.png', sep='')
    picard_coverage_plot_file <- paste0(opt$output_prefix, '_picard_mean_coverage_plot.png')
    flagstat_metrics_plot_file <- paste0(opt$output_prefix, '_flagstat_metrics_plot.png')
    if (sample_count < 10){
        print_png_4(temp_output_file=insert_size_plot_file,
                    fun=plot_insert_sizes,
                    args=list(insert_file, sample_types))
        print_png_4(temp_output_file=quality_by_cycle_plot_file,
            fun=plot_quality_by_cycle,
            args=list(quality_by_cycle_file, sample_types))
        print_png_4(temp_output_file=picard_coverage_plot_file,
            fun=plot_mean_coverage_picard,
            args=list(picard_coverage_file, sample_types))
        print_png_4(temp_output_file=flagstat_metrics_plot_file,
            fun=plot_flagstat_metrics,
            args=list(flagstat_metrics_file))
        #### Make first slide ###
        paper_info <- pot('McKenna et al. 2010', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2928508/') +
        " " + pot('Picard tool', textProperties( color=default_color ), hyperlink='http://broadinstitute.github.io/picard')

        add_slide_4(slide_title= 'Overall data quality',
            slide_file=slide_file,
            mydoc=mydoc,
            plot_files=as.list(c(picard_coverage_plot_file, insert_size_plot_file,
            flagstat_metrics_plot_file, quality_by_cycle_plot_file)),
            paper_info=paper_info)

    } else {
        print_png_1(temp_output_file=insert_size_plot_file,
                    fun=plot_insert_sizes,
                    args=list(insert_file, sample_types))
        print_png_1(temp_output_file=quality_by_cycle_plot_file,
            fun=plot_quality_by_cycle,
            args=list(quality_by_cycle_file, sample_types))
        print_png_1(temp_output_file=picard_coverage_plot_file,
            fun=plot_mean_coverage_picard,
            args=list(picard_coverage_file, sample_types))
        print_png_1(temp_output_file=flagstat_metrics_plot_file,
            fun=plot_flagstat_metrics,
            args=list(flagstat_metrics_file))
        # order lists
        filenames <- c(picard_coverage_plot_file, insert_size_plot_file,
        flagstat_metrics_plot_file, quality_by_cycle_plot_file)
        papers <- list(paper_info_picard_tool, paper_info_picard_tool, paper_info_gatk, paper_info_picard_tool) # use list not c because this is a list of multi-dem R objects
        for (i in seq(1,4)) {
            #### Make next slide one part ###
            add_slide_1(slide_title= 'Overall data quality',
                slide_file=slide_file,
                mydoc=mydoc,
                plot_files=as.list(c(filenames[i])),
                paper_info=papers[[i]])
        }

    }
}
########################################################################
##### Second slide plots ###
paper_info_conpair <- pot('Bergmann et al. 2016', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/27354699')

if ((!is.na(tumor_tumor_con_file)) & (!is.na(tumor_normal_con_file)) & (file.exists(tumor_tumor_con_file)) & (file.exists(tumor_normal_con_file))){
    # skip concordance and contamination if all normals are default normal
    if (!isTRUE(all.equal(unique(tumor_normal_pairs$normal), 'NA12878'))){
        tumor_tumor_con_plot_file <- paste0(opt$output_prefix, '_tumor_tumor_concordance_contamination_plot.png')

        print_png_1_high_res_square(temp_output_file=tumor_tumor_con_plot_file,
            fun=plot_contamination_concordance,
            args=as.list(c(tumor_tumor_con_file, 'Tumor-tumor concordance')))
        tumor_normal_con_plot_file <- paste0(opt$output_prefix, '_tumor_normal_concordance_contamination_plot.png')
        #### Make next slide one part ###
        add_slide_1(slide_title= 'Concordance: tumor tumor',
            slide_file=slide_file,
            mydoc=mydoc,
            plot_files=as.list(c(tumor_tumor_con_plot_file)),
            paper_info=paper_info_conpair)

        print_png_1_high_res_square(temp_output_file=tumor_normal_con_plot_file,
            fun=plot_contamination_concordance,
            args=as.list(c(tumor_normal_con_file, 'Tumor-normal concordance')))
        #### Make next slide one part ###
        add_slide_1(slide_title= 'Concordance: tumor normal',
            slide_file=slide_file,
            mydoc=mydoc,
            plot_files=as.list(c(tumor_normal_con_plot_file)),
            paper_info=paper_info_conpair)


        #### Make contamination table slides ###
        # if all files in list exist (.contamination.conpair)
        if (all(!is.na(tumor_normal_pairs$contamination_files)) & all(file.exists(tumor_normal_pairs$contamination_files))){
            n <- 20 # split dataframe into chunks of no more than 20 lines for printing
            nr <- nrow(tumor_normal_pairs)
            chunks <- split(tumor_normal_pairs, rep(1:ceiling(nr/n), each=n, length.out=nr))
            for (j in 1:length(chunks)){
                tumor_normal_pairs_chunk <- NULL
                tumor_normal_pairs_chunk <- chunks[[j]]
                MyFTable <- contamination_table(tumor_normal_pairs_chunk)
                add_slide_table(slide_title= 'Contamination',
                    slide_file=slide_file,
                    mydoc=mydoc,
                    MyFTable=MyFTable,
                    sample_count=sample_count,
                    paper_info=paper_info_conpair)
            }
        }
    }
}

########################################################################
#### Forth slide plots ###
if (!is.na(autocorrelation_file) & file.exists(autocorrelation_file)){
    autocorrelation_plot_file <- paste0(opt$output_prefix, '_autocorrelation_plot.png')
    print_png_1(temp_output_file=autocorrelation_plot_file,
        fun=plot_autocorrelation,
        args=list(autocorrelation_file, sample_types))
    #### Make forth slide ###
    add_slide_1(slide_title= 'Autocorrelation',
            slide_file=slide_file,
            mydoc=mydoc,
            plot_files=as.list(c(autocorrelation_plot_file, autocorrelation_plot_file)),
            paper_info=paper_info_picard_tool)
}
######################################################################
##### Coverage by Chromosome pages ###
paper_info_binest <- pot('In-house tool: Binest', textProperties( color=default_color ), hyperlink='https://git.nygenome.org/rmusunuri/binest')
if (opt$cbc == TRUE) {
    tumor_normal_pairs$binest_tumor_coverage_plots <- paste0(opt$output_prefix, '_', tumor_normal_pairs$tumor, '_coverage_by_chromosome_plot.png')
    tumor_normal_pairs$binest_normal_coverage_plots <- paste0(opt$output_prefix, '_', tumor_normal_pairs$normal, '_coverage_by_chromosome_plot.png')
    # create plots and slides
    for (i in (1:nrow(tumor_normal_pairs))){
        if ((!is.na(tumor_normal_pairs$binest_tumor_coverage_files[i])) & (!is.na(tumor_normal_pairs$binest_normal_coverage_files[i])) & (file.exists(tumor_normal_pairs$binest_tumor_coverage_files[i])) & (file.exists(tumor_normal_pairs$binest_normal_coverage_files[i]))){
            #### Plot Tumor ###
            binest_tumor_coverage_plot_file <- tumor_normal_pairs$binest_tumor_coverage_plots[i]
            print_png_2(temp_output_file=binest_tumor_coverage_plot_file,
                fun=plot_coverage_by_chromosome,
                args=as.list(c(tumor_normal_pairs$binest_tumor_coverage_files[i], list(human_chroms), 'Tumor')))
            #### Plot Normal ###
            binest_normal_coverage_plot_file <- tumor_normal_pairs$binest_normal_coverage_plots[i]
            print_png_2(temp_output_file=binest_normal_coverage_plot_file,
                fun=plot_coverage_by_chromosome,
                args=as.list(c(tumor_normal_pairs$binest_normal_coverage_files[i], list(human_chroms), 'Normal')))
            #### Make second slide ###
            add_slide_2(slide_title= paste0('Coverage by chromosome ', tumor_normal_pairs$sample[i]),
                slide_file=slide_file,
                mydoc=mydoc,
                plot_files=as.list(c(binest_tumor_coverage_plot_file, binest_normal_coverage_plot_file)),
                paper_info=paper_info_binest)
        }
    }
}
#######################################################################
# Parse calls
if (all(!is.na(tumor_normal_pairs$snv_files)) & all(!is.na(tumor_normal_pairs$indel_files)) & all(file.exists(tumor_normal_pairs$snv_files)) & all(file.exists(tumor_normal_pairs$indel_files))){
    print('parsing')
    two_plus_calls_indel <- two_plus_callers(tumor_normal_pairs$indel_files, 'indel')
    two_plus_calls_snv <- two_plus_callers(tumor_normal_pairs$snv_files, 'snv')

    all_calls_indel <- all_callers(tumor_normal_pairs$indel_files, 'indel')
    all_calls_snv <- all_callers(tumor_normal_pairs$snv_files, 'snv')
    print('done parsing')
}
######################################################################
##### BicSeq, Titan pages ###
paper_info_mutect <- pot('Cibulskis et al. 2013', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/23396013')
paper_info_lofreq <- pot('Wilm et al. 2012', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/23066108')
paper_info_strelka <- pot('Saunders et al. 2012', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/22581179')

paper_info_bicseq <- pot('Xi et al. 2011', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/22065754')
paper_info_titan <- pot('Ha et al. 2014', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/22065754')

paper_info <- pot('Quinlan et al. 2010', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2832824/') +
" " + pot('Li et al. 2009', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/19505943') +
" " + pot('Picard tool', textProperties( color=default_color ), hyperlink='http://broadinstitute.github.io/picard')


paper_info_var_plots <- paper_info_mutect + " " +
paper_info_lofreq + " " +
paper_info_strelka + " " +
paper_info_bicseq + " " +
paper_info_titan

if (opt$mouse == TRUE){
    cat('Skipping coverage variant plots because sample is a mouse')
}else{
    for (i in 1:nrow(tumor_normal_pairs)){
        if ((!is.na(tumor_normal_pairs$bic_seq_files[i])) & (!is.na(tumor_normal_pairs$titan_files[i])) & (!is.na(tumor_normal_pairs$snv_files[i])) & (file.exists(tumor_normal_pairs$bic_seq_files[i])) & (file.exists(tumor_normal_pairs$titan_files[i])) & (file.exists(tumor_normal_pairs$snv_files[i]))) {
            sample = tumor_normal_pairs$sample[i]
            bic_seq_file = tumor_normal_pairs$bic_seq_files[i]
            titan_file <- tumor_normal_pairs$titan_files[i]
            snv_calls <- all_calls_snv[i]
            bic_seq_plot_file <- paste0(opt$output_prefix, sample, '_bic_seq_plot.png')
            titan_plot_file <- paste0(opt$output_prefix, sample, '_titan_plot.png')
            snv_plot_file <- paste0(opt$output_prefix, sample, '_snv_plot.png')
            print_png_chroms(temp_output_file=bic_seq_plot_file,
                fun=plot_coverage_variants,
                args=as.list(c('bic_seq', bic_seq_file, list(chrom_lengths), list(chrom_running_sum), list(human_chroms), opt$amp_log2_cutoff, opt$del_log2_cutoff)))
            print_png_chroms(temp_output_file=titan_plot_file,
                fun=plot_coverage_variants,
                args=as.list(c('titan', titan_file, list(chrom_lengths), list(chrom_running_sum), list(human_chroms), opt$amp_log2_cutoff, opt$del_log2_cutoff)))
            print_png_chroms(temp_output_file=snv_plot_file,
                fun=plot_coverage_variants,
                args=as.list(c('snv', list(snv_calls), list(chrom_lengths), list(chrom_running_sum), list(human_chroms), opt$amp_log2_cutoff, opt$del_log2_cutoff)))
            add_slide_chroms(slide_title= paste0('Copy number variants for ', sample),
                slide_file=slide_file,
                mydoc=mydoc,
                plot_files=as.list(c(bic_seq_plot_file, titan_plot_file, snv_plot_file)),
                paper_info=paper_info_var_plots)
        }
    }
}
#########################################################################
###### SNV calls by caller pages ###
paper_info_scalpel <- pot('Narzisi et al. 2014', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4180789/')
paper_info_pindel <- pot('Ye et al. 2009', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/19561018')

paper_info_indel_callers <- paper_info_strelka + " " +
paper_info_scalpel  + " " +
paper_info_pindel

paper_info_snv_callers <- paper_info_mutect + " " +
paper_info_lofreq + " " +
paper_info_strelka

paper_info_snv_indel_callers <- paper_info_indel_callers + " " + paper_info_mutect + " " +
paper_info_lofreq # avoid duplicating strelka

if (all(!is.na(tumor_normal_pairs$snv_files)) & all(!is.na(tumor_normal_pairs$indel_files)) & all(file.exists(tumor_normal_pairs$snv_files)) & all(file.exists(tumor_normal_pairs$indel_files))){
    snv_by_caller_plot_file <- paste0(opt$output_prefix, 'snv_by_caller_plot.png')
    print_png_1_high_res(temp_output_file=snv_by_caller_plot_file,
        fun=plot_2_plus_callers,
        args=as.list(c(list(all_calls_snv), list(tumor_normal_pairs$sample), 'snv', 'by_caller')))

    snv_by_agree_plot_file <- paste0(opt$output_prefix, 'snv_by_agree_plot.png')
    print_png_1_high_res(temp_output_file=snv_by_agree_plot_file,
        fun=plot_2_plus_callers,
        args=as.list(c(list(all_calls_snv), list(tumor_normal_pairs$sample), 'snv', 'by_agree')))

    indel_by_caller_plot_file <- paste0(opt$output_prefix, 'indel_by_caller_plot.png')
    print_png_1_high_res(temp_output_file=indel_by_caller_plot_file,
        fun=plot_2_plus_callers,
        args=as.list(c(list(all_calls_indel), list(tumor_normal_pairs$sample), 'indel', 'by_caller')))

    indel_by_agree_plot_file <- paste0(opt$output_prefix, 'indel_by_agree_plot.png')
    print_png_1_high_res(temp_output_file=indel_by_agree_plot_file,
        fun=plot_2_plus_callers,
        args=as.list(c(list(all_calls_indel), list(tumor_normal_pairs$sample), 'indel', 'by_agree')))
    if (sample_count < 10){
        #### Make next slide ###
        add_slide_4(slide_title= 'Callers',
            slide_file=slide_file,
            mydoc=mydoc,
            plot_files=as.list(c(indel_by_agree_plot_file, snv_by_agree_plot_file,
            indel_by_caller_plot_file, snv_by_caller_plot_file)),
            paper_info=paper_info_snv_indel_callers)
    } else {
        #### Make next slide ###
        add_slide_1(slide_title= 'Callers',
            slide_file=slide_file,
            mydoc=mydoc,
            plot_files=as.list(c(indel_by_agree_plot_file)),
            paper_info=paper_info_indel_callers)
        #### Make next slide ###
        add_slide_1(slide_title= 'Callers',
            slide_file=slide_file,
            mydoc=mydoc,
            plot_files=as.list(c(snv_by_agree_plot_file)),
            paper_info=paper_info_snv_callers)
        #### Make next slide ###
        add_slide_1(slide_title= 'Callers',
            slide_file=slide_file,
            mydoc=mydoc,
            plot_files=as.list(c(indel_by_caller_plot_file)),
            paper_info=paper_info_indel_callers)
        #### Make next slide ###
        add_slide_1(slide_title= 'Callers',
            slide_file=slide_file,
            mydoc=mydoc,
            plot_files=as.list(c(snv_by_caller_plot_file)),
            paper_info=paper_info_snv_callers)

    }
}
########################################################################
##### VAF 2+ distribution pages ###
if (all(!is.na(tumor_normal_pairs$snv_files)) & all(file.exists(tumor_normal_pairs$snv_files))){
    n <- 10 # split dataframe into chunks of no more than 10 lines for printing

    if ('participant' %in% colnames(tumor_normal_pairs)) {
        tumor_normal_pairs$participant <- as.character(tumor_normal_pairs$participant)
        participants <- unique(as.character(tumor_normal_pairs$participant))
        k <- 1
        for (participant in participants) {
            
            tumor_normal_pairs_par <- tumor_normal_pairs[tumor_normal_pairs$participant == participant,]
            
            nr <- nrow(tumor_normal_pairs_par)
            chunks <- split(tumor_normal_pairs_par, rep(1:ceiling(nr/n), each=n, length.out=nr))
            for (j in 1:length(chunks)){ # for every chunk...
                vaf_percents <- NULL
                for (i in 1:nrow(chunks[[j]])){
        #            print(chunks[[j]]$tumor[i])
                    tab <- two_plus_calls_snv[[k]]
                    k = k + 1
                    tab$vaf_percent <- 100 * (tab$t_alt_count /(tab$t_alt_count + tab$t_ref_count))
                    tab$tumor <- rep(chunks[[j]]$tumor[i], length(tab$vaf_percent))
                    cols <- data.frame(tab$tumor, tab$vaf_percent)
                    colnames(cols) <- c('tumor', 'vaf_percent')
                    vaf_percents <- rbind(vaf_percents, cols)
                }
                vaf_distribution_plot_file <- paste0(opt$output_prefix, 'vaf_distribution_plot_', j, participant, '.png')
                #vaf_percents <- vaf_percents[1:6,]
                print_png_1_high_res(temp_output_file=vaf_distribution_plot_file,
                            fun=plot_vaf_distributions,
                            args=as.list(c(list(vaf_percents))))
                add_slide_1(slide_title= paste0('Tumor VAF ', participant),
                            slide_file=slide_file,
                            mydoc=mydoc,
                            plot_files=as.list(c(vaf_distribution_plot_file)),
                            paper_info=paper_info_snv_callers)
            }
        }
    } else {
        nr <- nrow(tumor_normal_pairs)
        chunks <- split(tumor_normal_pairs, rep(1:ceiling(nr/n), each=n, length.out=nr))
        k <- 1
        for (j in 1:length(chunks)){ # for every chunk...
            vaf_percents <- NULL
            for (i in 1:nrow(chunks[[j]])){
    #            print(chunks[[j]]$tumor[i])
                tab <- two_plus_calls_snv[[k]]
                k = k + 1
                tab$vaf_percent <- 100 * (tab$t_alt_count /(tab$t_alt_count + tab$t_ref_count))
                tab$tumor <- rep(chunks[[j]]$tumor[i], length(tab$vaf_percent))
                cols <- data.frame(tab$tumor, tab$vaf_percent)
                colnames(cols) <- c('tumor', 'vaf_percent')
                vaf_percents <- rbind(vaf_percents, cols)
            }
            vaf_distribution_plot_file <- paste0(opt$output_prefix, 'vaf_distribution_plot_', j, '.png')
            #vaf_percents <- vaf_percents[1:6,]
            print_png_1_high_res(temp_output_file=vaf_distribution_plot_file,
                        fun=plot_vaf_distributions,
                        args=as.list(c(list(vaf_percents))))
            add_slide_1(slide_title= 'Tumor VAF',
                        slide_file=slide_file,
                        mydoc=mydoc,
                        plot_files=as.list(c(vaf_distribution_plot_file)),
                        paper_info=paper_info_snv_callers)
        }
    }
}
#q(status=1)
######################################################################
#### Mutational Catalog plots ###
paper_info_mutational_sig <- pot('Alexandrov et al. 2013', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/23945592')

paper_info_snv_callers_mutational_sig <- paper_info_mutect + " " +
    paper_info_lofreq + " " +
    paper_info_strelka + " " +
    paper_info_mutational_sig

# create plot names
tumor_normal_pairs$somatic_signatures_plots <- paste0(opt$output_prefix, '_', tumor_normal_pairs$sample, '_somatic_signatures_plot.png')
# create plots
for (i in (1:nrow(tumor_normal_pairs))){
    if ((!is.na(tumor_normal_pairs$somatic_signatures_files[i])) & (file.exists(tumor_normal_pairs$somatic_signatures_files[i]))){
        #### Plot Tumor ###
        somatic_signatures_plot_file <- tumor_normal_pairs$somatic_signatures_plots[i]
        print_png_9(temp_output_file=somatic_signatures_plot_file,
            fun=plot_mutational_signatures_for_sample,
            args=as.list(c(tumor_normal_pairs$somatic_signatures_files[i], opt$two_plus, tumor_normal_pairs$tumor[i])))
    }
}
# create slides (9 plots at a time)
plot_list <- list()
for (plot_file in tumor_normal_pairs$somatic_signatures_plots){
    if (!is.na(plot_file) & file.exists(plot_file)){
        plot_list <- unlist(c(plot_list, plot_file))
    }
}
number_plots <- length(plot_list)
if (number_plots != 0){
    for (i in seq(from=1, to=number_plots, by=9)){
        add_slide_9(slide_title='Mutational Catalog',
                    slide_file=slide_file,
                    mydoc=mydoc,
                    plot_files=as.list(c(plot_list[i],
                        plot_list[i + 1],
                        plot_list[i + 2],
                        plot_list[i + 3],
                        plot_list[i + 4],
                        plot_list[i + 5],
                        plot_list[i + 6],
                        plot_list[i + 7],
                        plot_list[i + 8])),
                    paper_info=paper_info_snv_callers_mutational_sig)
    }
}

######################################################################
#### SV call summary ###

paper_info_crest <- pot('Wang et al. 2011', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3527068/')
paper_info_delly <- pot('Rausch et al. 2012', textProperties( color=default_color ), hyperlink='https://doi.org/10.1093/bioinformatics/bts378/')
paper_info_break_dancer <- pot('Chen et al. 2009', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3661775/')
paper_info_sv_callers <- paper_info_crest + " " +
paper_info_delly  + " " +
paper_info_break_dancer

if ((all(!is.na(tumor_normal_pairs$sv_union_files))) & (all(!is.na(tumor_normal_pairs$sv_somatic_files))) & (all(!is.na(tumor_normal_pairs$sv_high_conf_files))) & (all(file.exists(tumor_normal_pairs$sv_union_files))) & (all(file.exists(tumor_normal_pairs$sv_somatic_files))) & (all(file.exists(tumor_normal_pairs$sv_high_conf_files)))){
    SVs <- NULL
    for (i in 1:nrow(tumor_normal_pairs)){
        union_count <- nrow(read.table(tumor_normal_pairs$sv_union_files[i]))
        somatic_count <- nrow(read.table(tumor_normal_pairs$sv_somatic_files[i]))
        high_conf_count <- nrow(read.table(tumor_normal_pairs$sv_high_conf_files[i]))
        SVs <- rbind(SVs, c(tumor_normal_pairs$sample[i], union_count - somatic_count, 'union'))
        SVs <- rbind(SVs, c(tumor_normal_pairs$sample[i], somatic_count - high_conf_count, 'somatic'))
        SVs <- rbind(SVs, c(tumor_normal_pairs$sample[i], high_conf_count, 'high_conf'))
    }
    SVs <- as.data.frame(SVs,stringsAsFactors = FALSE)
    colnames(SVs) <- c('sample', 'count', 'conf')
    SVs$sample <- as.factor(SVs$sample)
    SVs$count <- as.numeric(SVs$count)
    SVs$conf <- as.factor(SVs$conf)

    sv_by_conf_plot_file <- paste0(opt$output_prefix, 'sv_by_conf_plot.png')
    print_png_1_high_res(temp_output_file=sv_by_conf_plot_file,
        fun=plot_sv_by_conf,
        args=as.list(c(list(SVs))))

    add_slide_1(slide_title= 'SV call summary',
        slide_file=slide_file,
        mydoc=mydoc,
        plot_files=as.list(c(sv_by_conf_plot_file)),
        paper_info=paper_info_sv_callers)
}
######################################################################
#### Onco plot ###
cancer_gene_census_oncoplot_file <- paste0(project, '/Summary/cancer_gene_census.oncoplot.png')
if (!file.exists(cancer_gene_census_oncoplot_file)){
    sample_pairs <- paste(tumor_normal_pairs$sample, collapse=',')
    command <- paste0(parent, '/plotting/oncoplot.py --project ', project, ' --input-suffix union.v', opt$pipeline_version, '.annotated.vcf --output-prefix ', opt$output_prefix , '_cancer_gene_census --sample_pairs ', sample_pairs, ' --gene_list /gpfs/commons/datasets/old-nygc-resources/Cosmic/v71/cancer_gene_census.genes.txt')
    print(command)
    system(command)
    cancer_gene_census_oncoplot_file <- paste0(opt$output_prefix, '_cancer_gene_census.oncoplot.png')
}
if (file.exists(cancer_gene_census_oncoplot_file)){
    add_slide_1(slide_title= 'Cancer Gene Census oncoprint',
        slide_file=slide_file,
        mydoc=mydoc,
        plot_files=as.list(c(cancer_gene_census_oncoplot_file)),
        paper_info=paper_info_snv_indel_callers)
}

######################################################################
#### Circos plots ###
paper_info_circos <- pot('Krzywinski et al. 2009', textProperties( color=default_color ), hyperlink='https://www.ncbi.nlm.nih.gov/pubmed/19541911')

tumor_normal_pairs$circos_files <- paste0(project, '/Sample_', tumor_normal_pairs$tumor, '/summary/', tumor_normal_pairs$sample, '.circos.high-conf.png')

for (i in seq(1, length(tumor_normal_pairs$circos_files))){
    add_slide_1_square(slide_title= paste0('Circos plots: ', tumor_normal_pairs$tumor[i]),
        slide_file=slide_file,
        mydoc=mydoc,
        plot_files=as.list(c(tumor_normal_pairs$circos_files[i])),
        paper_info=paper_info_circos)
}

q(status=1)


