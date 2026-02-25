#!/bin/bash


if [ $# -lt 12 ]; then
	echo "Need more parameters."
	exit;
fi

SCRIPT=$1
STEP=$2
NAME=$3
RUNID=$4
BAM=$5
OUTDIR=$6
outfile=$7
infile=$8
readlen=$9
BATCHNO=${10}
BUILD=${11} #NEW
CONFIG=${12} #NEW

if [ $# -gt 12 ]; then
	log=${13}
fi

if [ $# -gt 12 ]; then
	echo "perl $SCRIPT --step $STEP --sample $NAME --runID $RUNID --bam $BAM -o $OUTDIR -of $outfile -bp $infile -f -readlen $readlen --batch $BATCHNO --build $BUILD --configfile $CONFIG -log $log"
	perl $SCRIPT --step $STEP --sample $NAME --runID $RUNID --bam $BAM -o $OUTDIR -of $outfile -bp $infile -f -readlen $readlen --batch $BATCHNO --build $BUILD --configfile $CONFIG -log $log
else
	echo "perl $SCRIPT --step $STEP --sample $NAME --runID $RUNID --bam $BAM -o $OUTDIR -of $outfile -bp $infile -f -readlen $readlen --batch $BATCHNO --build $BUILD --configfile $CONFIG"
	perl $SCRIPT --step $STEP --sample $NAME --runID $RUNID --bam $BAM -o $OUTDIR -of $outfile -bp $infile -f -readlen $readlen --batch $BATCHNO --build $BUILD --configfile $CONFIG
fi





