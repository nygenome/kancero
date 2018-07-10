#!/bin/bash
#$ -cwd

# Recursively change permisions to 660 for all files in a given directory
# version 1.0 2014-11-06
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#

if [ $# -lt 1 ]; then
    echo "Usage: $0 DIR" >&2
    exit 1
fi

find $1 -type f -exec chmod -f 660 {} \;

