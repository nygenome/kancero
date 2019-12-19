#!/bin/bash
# USAGE: validate_txt.sh txt
# DESCRIPTION: returns True if text files exists and is not empty (passes validation).
txt=$1

# pause because the cluster may report the job done before writting is finished
#sleep 5


if [[ -z ${txt} ]]; then
    echo 'No file provided' >&2
    exit 1
elif [[ ${txt} == "NA" ]] ; then
    echo 'File known to be missing' >&2
    echo 'True'
elif [[ -s ${txt} ]]; then
    echo 'True'
else
    echo 'False'
fi
