#!/bin/bash

if [ $# -lt 10 ]; then
	echo "Usage: ${0} TUMORBAM TUMORNAME NORMALBAM NORMALNAME SVBEDPE TEMPOUTDIR OUTFILEPREF READLEN NUMPERBATCH BUILD CONFIG"
	exit;
fi


splitScript=$1
splitScriptBash=$2
TUMORBAM=$3
TUMORNAME=$4
NORMALBAM=$5
NORMALNAME=$6
SVBEDPE=$7
OUTDIR=$8
outfile=$9
READLEN=${10}
BATCHNO=${11}
BUILD=${12} # NEW
CONFIG=${13} #NEW

# this should be in a dir that already exists, so -p shouldnt be necessary 
mkdir $OUTDIR

# Create log file for final status of final job
echo "Starting" > $OUTDIR/log.txt

# Run step 1 on tumor
# submits jobs to cluster
echo "perl $splitScript --step 1 --sample $TUMORNAME --runID tumor --bam $TUMORBAM -o $OUTDIR -of $outfile.tumor.bedpe -bp $SVBEDPE -f -readlen $READLEN --batch $BATCHNO --build $BUILD --configfile $CONFIG"
perl $splitScript --step 1 --sample $TUMORNAME --runID tumor --bam $TUMORBAM -o $OUTDIR -of $outfile.tumor.bedpe -bp $SVBEDPE -f -readlen $READLEN --batch $BATCHNO --build $BUILD --configfile $CONFIG
# this actually does not create the bedpe output file yet

# Run step 1 on normal
# submits jobs to cluster
echo "perl $splitScript --step 1 --sample $NORMALNAME --runID normal --bam $NORMALBAM -o $OUTDIR -of $outfile.normal.bedpe -bp $SVBEDPE -f -readlen $READLEN --batch $BATCHNO --build $BUILD --configfile $CONFIG"
perl $splitScript --step 1 --sample $NORMALNAME --runID normal --bam $NORMALBAM -o $OUTDIR -of $outfile.normal.bedpe -bp $SVBEDPE -f -readlen $READLEN --batch $BATCHNO --build $BUILD --configfile $CONFIG
# this actually does not create the bedpe output file yet


# now we have all split read results, step2: collect them and annotate bedpe file
# Run step 2 on tumor, holding for all step1-jobs (jobIDs written to file in step1)
HOLDIDS=""
for f in `cat $OUTDIR/tumor.$TUMORNAME.holdIds.txt $OUTDIR/normal.$NORMALNAME.holdIds.txt`;
do 
	HOLDIDS="${f},${HOLDIDS}";
done

# Annotate with tumor results
# changing -hold_jid $HOLDIDS to stable name 
echo qsub -V -P compbio -l h_vmem=16G -hold_jid splazerSbatches  -N $TUMORNAME.tumor $splitScriptBash \
	$splitScript \
	2 \
	$TUMORNAME \
	tumor \
	$TUMORBAM \
	$OUTDIR \
	$outfile.tumor.bedpe \
	$SVBEDPE \
	$READLEN \
	$BATCHNO \
	$BUILD \
	$CONFIG


# remove hold ids if rerunning
#qsub -N $TUMORNAME.tumor $splitScriptBash \
# -hold_jid $HOLDIDS
qsub -V -P compbio -l h_vmem=16G -hold_jid splazerSbatches  -o $OUTDIR/$TUMORNAME.tumor.out.txt -e $OUTDIR/$TUMORNAME.tumor.err.txt -N t.$TUMORNAME.tumor $splitScriptBash \
	$splitScript \
	2 \
	$TUMORNAME \
	tumor \
	$TUMORBAM \
	$OUTDIR \
	$outfile.tumor.bedpe \
	$SVBEDPE \
	$READLEN \
	$BATCHNO \
	$BUILD \
	$CONFIG


# Annotate with normal results

# Run step 2 on normal, holding for step1-jobs + step2tumor-job
# -hold_jid $HOLDIDS,$TUMORNAME.tumor
echo qsub -V -P compbio -l h_vmem=16G  -hold_jid splazerSbatches,$TUMORNAME.tumor $splitScriptBash \
	$splitScript \
	2 \
	$NORMALNAME \
	normal \
	$NORMALBAM \
	$OUTDIR \
	$outfile.tumor.normal.bedpe \
	$outfile.tumor.bedpe \
	$READLEN \
	$BATCHNO \
	$BUILD \
	$CONFIG \
	"Normal_Done"

# remove hold ids except $TUMORNAME.tumor  if rerunning
#qsub  -hold_jid $TUMORNAME.tumor $splitScriptBash \
qsub -V -P compbio -l h_vmem=16G -hold_jid splazerSbatches,t.$TUMORNAME.tumor -o $OUTDIR/$NORMALNAME.normal.out.txt -e $OUTDIR/$NORMALNAME.normal.err.txt -N n.$NORMALNAME.normal $splitScriptBash \
	$splitScript \
	2 \
	$NORMALNAME \
	normal \
	$NORMALBAM \
	$OUTDIR \
	$outfile.tumor.normal.bedpe \
	$outfile.tumor.bedpe \
	$READLEN \
	$BATCHNO \
	$BUILD \
	$CONFIG \
	"Normal_Done"

