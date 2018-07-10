#!/bin/bash
#$ -cwd

if [ $# -lt 2 ]; then
	echo "Clips specified number of bases from the end of FASTQ sequences in a file"
	echo "Usage: $0 GZIP_FASTQ_FILE GZIP_OUT_FILE [NUM_BASES_TO_CLIP (default=25)]";
	exit;

fi


INFASTQ=$1
OUTFASTQ=$2
NUM_BASES=$3
if [ "$NUM_BASES" == "" ]; then
    NUM_BASES=25
fi
if [[ $NUM_BASES =~ ^[0-9]+$ ]]; then
    zcat $INFASTQ | awk --posix "{ if (NR % 2 == 0) { sub(/.{$NUM_BASES}$/,\"\"); print} else {print}}" | gzip > $OUTFASTQ
else
    echo "$NUM_BASES is an invalid value for NUM_BASES_TO_CLIP"
    exit
fi
