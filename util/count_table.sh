#!/bin/bash
# USAGE: count_table.sh table.txt [header]
# DESCRIPTION: returns number of rows in a plaint text table (e.g. csv, tsv). skips lines begining with #. Returns an
# error for an empty file

table=$1
skip_header_line=$2

if [[ -z ${table} ]]; then
    >&2  echo 'ERROR: No file argument provided'
    exit 1
elif [[ -s ${table} ]]; then
    line_count=$( grep -v "^#" ${table} | wc -l )
    if [[ ${skip_header_line} == "header" ]]; then
        row_count=$( echo ${line_count} - 1 | bc )
        echo ${row_count}
    else
        echo ${line_count}
    fi
else
    >&2  echo 'ERROR: file does not exist or is empty. Script requires at least a file with a header line.'
    exit 1
fi



