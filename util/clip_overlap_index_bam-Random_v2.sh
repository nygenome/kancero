#!/bin/bash
#$ -cwd
#$ -l mem=10G

# RandomReadPairClipper clipOverlap
#
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 0.1 2016-11-10
# Author: Rashesh Sanghvi (rsanghvi@nygenome.org)
##################### /COPYRIGHT ###############################################
################################################################################

Script_DIRname=`dirname $0`
SOFTWARE_DIR=/data/NYGC/Software
UTIL_DIR=$2
CLIPJAR=${UTIL_DIR}/RandomReadPairClipper_v2.jar
SAMTOOLS=${SOFTWARE_DIR}/samtools/samtools-0.1.19/samtools
JAVA=${SOFTWARE_DIR}/java/jre1.7.0_25/bin/java
MEMORY_PER_PROCESS=4g

if [ $# -ne 2 ]; then
    echo "Usage: $0 BAM_FILE Util_Repository" >&2
    exit 1
fi

BAM_FILE=$1
TARGET_DIR=$(dirname $BAM_FILE)
OUT_BAM=${BAM_FILE%bam}clipped.bam
STATS_FILE=${BAM_FILE%bam}clipped_stats.txt

if [ ! -f $BAM_FILE ]; then
    echo ERROR: BAM file $BAM_FILE could not be found.
    exit 1
fi

if [ ! -d ${TARGET_DIR}/logs ]; then
    mkdir -p ${TARGET_DIR}/logs
    chmod -f 776 ${TARGET_DIR}/logs
fi

echo Starting Random Clipping `hostname --short` `date` | tee -a ${TARGET_DIR}/logs/clip.log
chmod -f 666 ${TARGET_DIR}/logs/clip.log 



$JAVA \
-Xmx${MEMORY_PER_PROCESS} \
-jar ${CLIPJAR} \
-i ${BAM_FILE} \
-o ${OUT_BAM} \
-t ${STATS_FILE} \
2>&1 | tee -a ${TARGET_DIR}/logs/clip.log

chmod -f 664 $OUT_BAM
chmod -f 664 $STATS_FILE

$SAMTOOLS \
sort \
${OUT_BAM} \
${OUT_BAM}.sorted \
2>&1 | tee -a ${TARGET_DIR}/logs/clip.log

mv $OUT_BAM.sorted.bam $OUT_BAM
chmod -f 664 $OUT_BAM

$SAMTOOLS \
index \
${OUT_BAM} \
2>&1 | tee -a ${TARGET_DIR}/logs/clip.log

chmod -f 664 $OUT_BAM.bai

INDEX_FILE=`echo $OUT_BAM.bai | sed s/bam.bai/bai/`
mv $OUT_BAM.bai $INDEX_FILE
chmod -f 664 $INDEX_FILE


echo Finished Random Clipping `hostname --short` `date` | tee -a ${TARGET_DIR}/logs/clip.log

