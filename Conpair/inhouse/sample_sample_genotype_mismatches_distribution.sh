#!/bin/bash
#$ -cwd

#
# Script to check distribution of genotype mismatches between 2 samples 
#
# version 2.0 2016-03-08
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#


if [ $# -ne 8 ]; then
    echo "Usage: $0 PROJECT_DIR SAMPLE_NAME_1 SAMPLE_NAME_2 OUTPUT_DIR GENOTYPE_TAB MARKER_FILE REPOSITORY CHROM_LENGTHS" >&2
    exit 1
fi


PROJECT_DIR=$1
SAMPLE_NAME_1=$2
SAMPLE_NAME_2=$3
OUTPUT_DIR=$4
GENOTYPE_TAB=$5
MARKER_FILE=$6
REPOSITORY=$7
chrom_lengths=$8



if [ ! -d $PROJECT_DIR ]; then 
    echo "ERROR: Project directory $PROJECT_DIR does not exist!" >&2
    exit 3
fi

if [ ! -f $GENOTYPE_TAB ]; then 
    echo "ERROR: Project genotype table: $GENOTYPE_TAB does not exist!" >&2
    exit 3
fi

if [ ! -f $MARKER_FILE ]; then 
    echo "ERROR: Marker file: $MARKER_FILE does not exist!" >&2
    exit 3
fi


HEADER=( $(head -1 $GENOTYPE_TAB) )

index1=-1
index2=-1

for ((index=0; index<${#HEADER[@]}; index++)); do
    if [ "${HEADER[$index]}" = "$SAMPLE_NAME_1" ]; then
        index1=$((index + 1))
    elif [ "${HEADER[$index]}" = "$SAMPLE_NAME_2" ]; then
        index2=$((index + 1))
    fi
done


if [ $index1 = -1 -o $index2 = -1 ]; then
    echo "The sample names haven't been found in $GENOTYPE_TAB" >&2
    exit 2
fi

TEMP_DIR=${OUTPUT_DIR}/TEMP
if [ ! -d $TEMP_DIR ]; then
    mkdir -p $TEMP_DIR
    chmod 770 $TEMP_DIR
fi

if [ ! -d ${OUTPUT_DIR} ]; then
    mkdir -p ${OUTPUT_DIR}
    chmod -f 770 ${OUTPUT_DIR}
fi

paste <(cut -f1,2 $MARKER_FILE) <(sed '1d' $GENOTYPE_TAB | cut -f$index1) <(sed '1d' $GENOTYPE_TAB | cut -f$index2) | sed -n '/NA/!p' \
 > ${TEMP_DIR}/${SAMPLE_NAME_1}_${SAMPLE_NAME_2}.tmp

echo -e "chrom\tpos\t${SAMPLE_NAME_1}\t${SAMPLE_NAME_2}" > ${OUTPUT_DIR}/${SAMPLE_NAME_1}--${SAMPLE_NAME_2}_mismatches.txt

sed -n '/^.*\t.*\t\(.*\)\t\1$/!p' ${TEMP_DIR}/${SAMPLE_NAME_1}_${SAMPLE_NAME_2}.tmp \
>> ${OUTPUT_DIR}/${SAMPLE_NAME_1}--${SAMPLE_NAME_2}_mismatches.txt

rm ${TEMP_DIR}/${SAMPLE_NAME_1}_${SAMPLE_NAME_2}.tmp
rmdir ${TEMP_DIR}
chmod -f 660 ${OUTPUT_DIR}/${SAMPLE_NAME_1}--${SAMPLE_NAME_2}_mismatches.txt

# plot distribution (with genotypes)

$REPOSITORY/plot_sample_sample_genotype_mismatches.r \
${OUTPUT_DIR}/${SAMPLE_NAME_1}--${SAMPLE_NAME_2}_mismatches.txt \
${OUTPUT_DIR}/${SAMPLE_NAME_1}--${SAMPLE_NAME_2}_mismatches.pdf \
${chrom_lengths}


chmod -f 660 ${OUTPUT_DIR}/${SAMPLE_NAME_1}--${SAMPLE_NAME_2}_mismatches.pdf

