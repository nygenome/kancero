#!/bin/bash
# USAGE: validate_bam.sh bam
# DESCRIPTION: returns True if BAM passes validation
bam=$1
samtools='/data/NYGC/Software/samtools/samtools-1.3.1/bin/samtools'

# pause because the cluster may report the job done before writting is finished
#sleep 5

if [[ -x ${samtools} ]]; then
    ${samtools} quickcheck ${bam} && echo 'True' \
    || echo 'False'
else
    >&2  echo "ERROR: quickcheck command not found"
    echo "False"
    exit 1
fi

if [ $? != 0 ]; then
    >&2  echo "ERROR: quickcheck software issue"
    echo "False" # not successfully validated software issue
fi