#!/bin/bash

#
# version 2.0 2016-03-08
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#


REPOSITORY=$(pwd)


while getopts P:F:O:R:G:M:C: flag; do
    case $flag in
    P)
    PROJECT_DIR=$OPTARG ;
    ;;
    F)
    TN_FILE=${OPTARG};
    ;;
    O)
    OUTPUT_DIR=${OPTARG};
    ;;
    R)
    REPOSITORY=$OPTARG;
    ;;
    G)
    GENOTYPE_TAB=$OPTARG;
    ;;
    M)
    MARKER_FILE=$OPTARG;
    ;;
    C)
    chrom_lengths=$OPTARG;
    ;;
    \?)
    echo "Usage: $0 -P PROJECT_DIR -G GENOTYPE_TAB -O OUTPUT_DIR -F TN_file -M MARKER_FILE -C CHROM_LENGTHS [-R REPOSITORY]";
    exit -1;
    ;;
    esac
done
shift $(( OPTIND - 1 ));

if [[ -z $PROJECT_DIR ]]; then
    echo "Usage: $0 -P PROJECT_DIR -G GENOTYPE_TAB -O OUTPUT_DIR -F TN_file -M MARKER_FILE -C CHROM_LENGTHS [-R REPOSITORY]"
    exit 2
fi

if [[ -z $OUTPUT_DIR ]]; then
    echo "Usage: $0 -P PROJECT_DIR -G GENOTYPE_TAB -O OUTPUT_DIR -F TN_file -M MARKER_FILE -C CHROM_LENGTHS [-R REPOSITORY]"
    exit 2
fi

if [[ ! -d $PROJECT_DIR ]]; then 
    echo "ERROR: Project directory $PROJECT_DIR does NOT exist!"
    exit 3
fi

echo "FILE: ${TN_FILE}"

if [[ -z ${TN_FILE} ]]; then
    TN_FILE=${PROJECT_DIR}/metadata/tumor_normal_pairs.txt
fi

if [ ! -f ${TN_FILE} ]; then
    echo "ERROR: T/N file ${TN_FILE} not found." >&2
    exit 1
fi

if [ ! -f $GENOTYPE_TAB ]; then 
    echo "ERROR: Project genotype table: $GENOTYPE_TAB does not exist!" >&2
    exit 3
fi

if [ ! -f $MARKER_FILE ]; then 
    echo "ERROR: Marker file: $MARKER_FILE does not exist!" >&2
    exit 3
fi

if [ ! -f $chrom_lengths ]; then
    echo "ERROR: chromosome name and length file: $chrom_lengths does not exist!" >&2
    exit 3
fi



while read line || [ -n "$line" ]; do
    if [ ${line:0:1} != "#" ]; then
        line=( $line )
        TUMOR=${line[0]}
        NORMAL=${line[1]}
        echo $OUTPUT_DIR
        $REPOSITORY/sample_sample_genotype_mismatches_distribution.sh $PROJECT_DIR $TUMOR $NORMAL ${OUTPUT_DIR} $GENOTYPE_TAB $MARKER_FILE $REPOSITORY $chrom_lengths

    fi
done < ${TN_FILE}

