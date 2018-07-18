#!/bin/bash
# USAGE: validate_txt0.sh txt
# DESCRIPTION: returns True if text files exists (passes validation). File can be empty.
txt=$1

# pause because the cluster may report the job done before writting is finished
#sleep 5

if [[ -z ${txt} ]]; then
    echo 'No file provided'
    exit 1
elif [[ -e ${txt} ]]; then
    echo 'True'
else
    echo 'False'
fi