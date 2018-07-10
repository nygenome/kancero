#!/bin/bash
#$ -cwd

# Script to check and update (if needed) sample names in RG of bam files
#
# version 2.0 2014-05-28
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#

SAMTOOLS=/data/NYGC/Software/samtools/samtools-0.1.19/samtools
ERROR_MESSAGE="Usage: $0 -b bam_file -n sample_name [-S samtools_version]"

while getopts b:n:S: flag; do
    case $flag in
    b)
    bamfile=$OPTARG;
    ;;
    n)
    sample_name=$OPTARG;
    ;;
    S)
    SAMTOOLS=$OPTARG;
    ;;
    \?)
    echo $ERROR_MESSAGE >&2
    exit -1;
    ;;
    esac
done
shift $(( OPTIND - 1 ));

if [[ -z ${bamfile} ]]; then
    echo $ERROR_MESSAGE >&2
    exit 1
fi

if [[ -z ${sample_name} ]]; then
    echo $ERROR_MESSAGE >&2
    exit 1
fi

if [[ ! -f ${bamfile} ]]; then 
    echo "bam file: ${bamfile} does NOT exist!" >&2
    exit 2
fi



RG_SAMPLE_NAME=$($SAMTOOLS view -H ${bamfile} | grep -m 1 @RG | sed 's/.*\tSM:\([^\t]*\)\t.*/\1/')
if [ ${RG_SAMPLE_NAME} != ${sample_name} ]; then
    echo "Updating the RG sample name for ${bamfile} (was: ${RG_SAMPLE_NAME}, changing to: ${sample_name})"
    
    # Move bam to "incorrect" bam
    incorrect_bam=$(echo ${bamfile} | sed 's/bam$/incorrect.bam/')
    mv ${bamfile} ${incorrect_bam}

    # Move .bam.bai to "incorrect" .bam.bai
    bam_index=$(echo ${bamfile} | sed 's/bam$/bam.bai/')
    incorrect_bai=$(echo ${bam_index} | sed 's/bam.bai$/incorrect.bam.bai/')
    mv ${bam_index} ${incorrect_bai}

    # Move .bai to "incorrect" .bai
    bam_index=$(echo ${bamfile} | sed 's/bam$/bai/')
    incorrect_bai=$(echo ${bam_index} | sed 's/bai$/incorrect.bai/')
    mv ${bam_index} ${incorrect_bai}

    # Recreate "correct" bam
    $SAMTOOLS view -H ${incorrect_bam} | sed "s/^\(@RG.*SM:\)[^\t]*\(.*\)/\1${sample_name}\2/" | $SAMTOOLS reheader - ${incorrect_bam} > ${bamfile}

    # Index "correct" bam
    $SAMTOOLS index ${bamfile}

    # Copy .bam.bai to .bai
    cp ${bamfile}.bai `echo ${bamfile} | sed 's/bam$/bai/'`
else
    echo "No need to update the sample name in the RG for ${bamfile}"
    #ln -sf ${bamfile} ${outbam}
    ##cp ${bamfile} ${outbam}
    #bam_index=$(echo ${bamfile} | sed 's/bam$/bai/')
    #if [ -f ${bam_index} ]; then
    #    ln -sf ${bam_index} ${outbam}.bai
    #    #    cp ${bam_index} ${outbam}.bai
    #elif [ -f ${bamfile}.bai ]; then
    #    ln -sf ${bamfile}.bai ${outbam}.bai
    #else
    #    $SAMTOOLS index ${outbam}
    #fi
fi
