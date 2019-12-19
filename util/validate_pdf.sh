#!/bin/bash
# USAGE: validate_pdf.sh pdf
# DESCRIPTION: returns True if pdf file exists and can be opened.
pdf=$1

# pause because the cluster may report the job done before writting is finished
#sleep 5

if [[ -z ${pdf} ]]; then
    echo 'No file provided' >&2
    exit 1
elif [[ -s ${pdf} ]]; then
    if pdfinfo ${pdf} > /dev/null; then
        echo 'True'
    else
        echo 'False'
    fi
else
    echo 'False'
fi
