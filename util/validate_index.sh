#!/bin/bash
# USAGE: validate_txt.sh txt
# DESCRIPTION: returns True if text files exists and is not empty (passes validation). If an index file does not exist for an empty VCF the file is passed
txt=$1

# pause because the cluster may report the job done before writting is finished
#sleep 5
name=$(basename $txt)
ext=${name##*.}
prefix=${txt%.*}

if [[ -z ${txt} ]]; then
    echo 'No file provided' >&2
    exit 1
elif [[ -s ${txt} ]]; then
    echo 'True'
elif [[ $ext == 'tbi' ]]; then
    # if a .tbi file and the VCF counts = 0 pass
    vcf=${prefix}
    count=$(bash /gpfs/commons/home/jshelton/stable/kancero/util/count_vcf.sh ${vcf})
    if [[ $count -eq 0 ]]; then
        echo 'True'
    else
        echo 'False'
    fi
else
    echo 'False'
fi
