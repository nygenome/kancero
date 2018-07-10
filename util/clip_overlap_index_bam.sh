#!/bin/bash
#$ -cwd
#$ -l mem=2G

# BamUtil clipOverlap
#
# Version 0.41 2014-11-15
# Vladimir Vacic (vvacic@nygenome.org)
# New York Genome Center


BAMUTIL=/data/NYGC/Software/bamutil/bamUtil_1.0.9/bamUtil/bin/bam
SAMTOOLS=/data/NYGC/Software/samtools/samtools-0.1.19/samtools


if [ $# -ne 2 ]; then
    echo "Usage: $0 BAM_FILE TARGET_DIR" >&2
    exit 1
fi

BAM_FILE=$1
TARGET_DIR=$2

if [ ! -f $BAM_FILE ]; then
    echo ERROR: BAM file $BAM_FILE could not be found.
    exit 1
fi

if [ ! -d $TARGET_DIR ]; then
    mkdir -p $TARGET_DIR
    chmod -f 770 $TARGET_DIR
fi

if [ ! -d ${TARGET_DIR}/logs ]; then
    mkdir -p ${TARGET_DIR}/logs
    chmod -f 770 ${TARGET_DIR}/logs
fi


echo Starting bamUtil clipOverlap `hostname --short` `date` | tee -a ${TARGET_DIR}/logs/clip.log
chmod -f 660 ${TARGET_DIR}/logs/clip.log 


CLIPPED_BAM=$TARGET_DIR/`basename $BAM_FILE`

$BAMUTIL \
clipOverlap \
--in $BAM_FILE \
--out $CLIPPED_BAM \
--storeOrig OC \
--stats \
--params \
2>&1 | tee -a ${TARGET_DIR}/logs/clip.log

chmod -f 660 $CLIPPED_BAM


$SAMTOOLS \
index \
$CLIPPED_BAM \
2>&1 | tee -a ${TARGET_DIR}/logs/clip.log


INDEX_FILE=`echo $CLIPPED_BAM.bai | sed s/bam.bai/bai/`

mv $CLIPPED_BAM.bai $INDEX_FILE
chmod -f 660 $INDEX_FILE


echo Finished bamUtil clipOverlap `hostname --short` `date` | tee -a ${TARGET_DIR}/logs/clip.log

