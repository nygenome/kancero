#!/bin/bash
#$ -cwd

#
# Script to check tumor_normal sample concordance within a project 
#
# version 2.0 2016-03-09
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#

QSUB=/opt/uge/bin/lx-amd64/qsub
MARKER_FILE=/data/NYGC/Resources/Concordance/ALL.autosomes.phase3_shapeit2_mvncall_integrated.20130502.SNV.genotype.sselect_v4_MAF_0.4_LD_0.8_MAF_with_alleles.txt
q_project='compbio'

ERROR_MESSAGE="Usage: $0 -P project_dir -O output_dir -C CHROM_LENGTHS [-R REPOSITORY] [-F TN_file] [-M MARKER FILE] [-Q q_project]"

while getopts P:O:R:F:M:Q:C: flag; do
    case $flag in
    P)
    PROJECT_DIR=$OPTARG;
    ;;
    R)
    REPOSITORY=$OPTARG;
    ;;
    O)
    OUTPUT_DIR=$OPTARG;
    ;;
    F)
    TN_FILE=$OPTARG;
    ;;
    M)
    MARKERS=$OPTARG;
    ;;
    Q)
    q_project=$OPTARG;
    ;;
    C)
    chrom_lengths=$OPTARG;
    ;;
    \?)
    echo $ERROR_MESSAGE >&2 ;
    exit -1;
    ;;
    esac
done
shift $(( OPTIND - 1 ));


if [[ -z ${PROJECT_DIR} ]]; then
    echo $ERROR_MESSAGE >&2
    exit 2
fi

if [ ! -d ${PROJECT_DIR} ]; then 
    echo "ERROR: Project dir $PROJECT_DIR cannot be found!" >&2
    exit 3
fi

if [[ -z ${OUTPUT_DIR} ]]; then
    echo $ERROR_MESSAGE >&2
    exit 2
fi

if [ ! -d $OUTDIR ]; then
    mkdir -p $OUTDIR
    chmod -f 770 $OUTDIR
fi

CONPAIR_REPOSITORY=${REPOSITORY}/Conpair

TEMP_DIR=${OUTPUT_DIR}/TEMP

mkdir -p $TEMP_DIR
chmod -f 770 $TEMP_DIR



#if [ -d $OUTDIR/SAMPLE_SAMPLE_concordance ]; then
#    rm $OUTDIR/SAMPLE_SAMPLE_concordance/*
#fi

if [[ -z ${TN_FILE} ]]; then
    TN_FILE=${PROJECT_DIR}/metadata/tumor_normal_pairs.txt
fi

if [[ ! -z $MARKERS ]]; then
    MARKER_FILE=$MARKERS
fi


GENOTYPE_MATRIX=${PROJECT_DIR}/Conpair/genotypes.tab
PROJECT_NAME=$(basename ${PROJECT_DIR} | sed 's/^Project_//')


# merge pileup files and create a genotype matrix
$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_merge_pileups \
-o $TEMP_DIR/merge_pileups.out \
-e $TEMP_DIR/merge_pileups.err \
${CONPAIR_REPOSITORY}/scripts/calculate_merge_project_genotypes.py \
-P ${PROJECT_DIR} \
-F ${TN_FILE} \
-D ${CONPAIR_REPOSITORY} \
-O ${GENOTYPE_MATRIX} \
-M ${MARKER_FILE}

 
# create genotypes stats

$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_genotype_stats \
-hold_jid ${PROJECT_NAME}_merge_pileups \
-o $TEMP_DIR/genotype_stats.out \
-e $TEMP_DIR/genotype_stats.err \
${CONPAIR_REPOSITORY}/inhouse/create_genotype_stats.py \
${GENOTYPE_MATRIX} \
${PROJECT_DIR}/Conpair/genotype_stats.tab

# plot genotype stats

$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_plot_genotype_stats \
-hold_jid ${PROJECT_NAME}_genotype_stats \
-o $TEMP_DIR/plot_genotype_stats.out \
-e $TEMP_DIR/plot_genotype_stats.err \
${CONPAIR_REPOSITORY}/inhouse/plot_genotype_stats.r \
$PROJECT_DIR/Conpair/genotype_stats.tab \
${PROJECT_DIR}/Conpair/genotype_stats.pdf

# plot genotype mismatches

$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_genotype_mismatches \
-hold_jid ${PROJECT_NAME}_merge_pileups \
-o $TEMP_DIR/plot_genotype_mismatches.out \
-e $TEMP_DIR/plot_genotype_mismatches.err \
${CONPAIR_REPOSITORY}/inhouse/parse_metadata_plot_genotype_mismatches.sh \
-P $PROJECT_DIR \
-F ${TN_FILE} \
-O ${PROJECT_DIR}/Conpair/SAMPLE_SAMPLE_CONCORDANCE \
-G ${GENOTYPE_MATRIX} \
-M ${MARKER_FILE} \
-R ${CONPAIR_REPOSITORY}/inhouse \
-C ${chrom_lengths}


# create sample_sample concordance tabs

$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_sample_sample_concord \
-hold_jid ${PROJECT_NAME}_merge_pileups \
-o $TEMP_DIR/sample_sample_concord.out \
-e $TEMP_DIR/sample_sample_concord.err \
${CONPAIR_REPOSITORY}/inhouse/sample_sample_concordance.py \
-P $PROJECT_DIR \
-G ${GENOTYPE_MATRIX} \
-F ${TN_FILE} \
-O ${PROJECT_DIR}/Conpair/SAMPLE_SAMPLE_CONCORDANCE \
-R ${CONPAIR_REPOSITORY}/inhouse


# create a concordance matrix

$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_concord_matrix \
-hold_jid ${PROJECT_NAME}_sample_sample_concord \
-o $TEMP_DIR/concord_matrix.out \
-e $TEMP_DIR/concord_matrix.err \
${CONPAIR_REPOSITORY}/inhouse/concordance_matrix.py \
-P $PROJECT_DIR \
-I ${PROJECT_DIR}/Conpair/SAMPLE_SAMPLE_CONCORDANCE \
-O ${PROJECT_DIR}/Conpair \
-F ${TN_FILE} \
-H


# create a plot in R

$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_concord_plot_tumor_normal \
-hold_jid ${PROJECT_NAME}_concord_matrix \
-o $TEMP_DIR/concord_plot_tumor_normal.out \
-e $TEMP_DIR/concord_plot_tumor_normal.err \
${CONPAIR_REPOSITORY}/inhouse/plot_vcf_concordance.r \
${PROJECT_DIR}/Conpair/tumor_normal_concordance_matrix.tab \
${PROJECT_DIR}/Conpair/tumor_normal_concordance_matrix.pdf

$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_concord_plot_tumor_tumor \
-hold_jid ${PROJECT_NAME}_concord_matrix \
-o $TEMP_DIR/concord_plot_tumor_tumor.out \
-e $TEMP_DIR/concord_plot_tumor_tumor.err \
${CONPAIR_REPOSITORY}/inhouse/plot_vcf_concordance.r \
${PROJECT_DIR}/Conpair/tumor_tumor_concordance_matrix.tab \
${PROJECT_DIR}/Conpair/tumor_tumor_concordance_matrix.pdf

$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_concord_plot_normal_normal \
-hold_jid ${PROJECT_NAME}_concord_matrix \
-o $TEMP_DIR/concord_plot_normal_normal.out \
-e $TEMP_DIR/concord_plot_normal_normal.err \
${CONPAIR_REPOSITORY}/inhouse/plot_vcf_concordance.r \
$PROJECT_DIR/Conpair/normal_normal_concordance_matrix.tab \
$PROJECT_DIR/Conpair/normal_normal_concordance_matrix.pdf


# generate concordance report

$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_concordance_report \
-hold_jid ${PROJECT_NAME}_concord_plot_tumor_normal,${PROJECT_NAME}_concord_plot_tumor_tumor,${PROJECT_NAME}_concord_plot_normal_normal \
-o $TEMP_DIR/concordance_report.out \
-e $TEMP_DIR/concordance_report.err \
${CONPAIR_REPOSITORY}/inhouse/parse_metadata_create_concordance_report.py \
-P $PROJECT_DIR \
-I ${PROJECT_DIR}/Conpair/ \
-F ${TN_FILE} \
-R $REPOSITORY


# set permissions

$QSUB \
-P $q_project \
-l h_vmem=1G \
-N ${PROJECT_NAME}_file_permissions \
-hold_jid ${PROJECT_NAME}_concordance_report \
-o $TEMP_DIR/file_permissions.out \
-e $TEMP_DIR/file_permissions.err \
$REPOSITORY/util/change_files_permissions_to_660.sh \
$PROJECT_DIR/Conpair




