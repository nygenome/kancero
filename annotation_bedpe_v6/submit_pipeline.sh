#!/bin/bash
#$ -l h_rss=16G
#$ -b y

EXOME_FLAG=""

SCRIPT=`realpath $0`
SCRIPTS_DIR=`dirname $SCRIPT`
PROJ_DIR=$1   #/gpfs/commons/groups/compbio/mjohnson/test/SVAnnotation_v6_test/Project_somatic_GRCh38_WGS
SVANNOT_DIR=$2
TN=$3
BUILD=$4 #GRCh38/GRCh37
READ_LEN=$5 #151 or 125 or 250
USER=$6
EXOME_FLAG=$7 #option: -w

source /gpfs/commons/home/$USER/.bashrc
module load vcftools
module load perl/5.26.0

/nfs/sw/perl/perl-5.26.0/bin/perl $SCRIPTS_DIR/annotation_pipeline_somatic.pl -p $PROJ_DIR -o $PROJ_DIR/$SVANNOT_DIR -r $READ_LEN -c $PROJ_DIR/$SVANNOT_DIR/sv_annotation.cfg -n $TN -b $BUILD $EXOME_FLAG
