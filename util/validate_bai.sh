#!/bin/bash
# USAGE: validate_bai.sh bai
# DESCRIPTION: returns True if text files exists and is not empty (passes validation). If a BAM
# index file does not exist but a synonymous name exists then a link is made and program returns
# True
bai=$1

name=$(basename $bai)

if [[ -z ${bai} ]]; then
    echo 'No file provided' >&2
    exit 1
elif [[ -s ${bai} ]]; then
    echo 'True'
elif [[ $bai == *.bam.bai ]]; then
    ext='.bam.bai'
    other_ext='.bai'
    prefix=${bai%.bam.bai*}
    other="${prefix}${other_ext}"
    if [[ -s $other ]]; then
        ln -s ${other} ${bai}
        echo 'True'
    else
        echo 'False'
    fi
elif [[ $bai == *.bai ]]; then
    ext='.bai'
    other_ext='.bam.bai'
    prefix=${bai%.bai*}
    other="${prefix}${other_ext}"
    if [[ -s $other ]]; then
        ln -s ${other} ${bai}
        echo 'True'
    else
        echo 'False'
    fi
else
    echo 'False'
fi
