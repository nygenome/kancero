#!/usr/bin/bash
#	USAGE: bash quick_read_len_fastq.sh FASTQ
#   DESCRIPTION: Grab longest read length from FASTQ file.
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2017) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0
# Author: Jennifer M Shelton, Andre Corvelo
##################### /COPYRIGHT ###############################################
################################################################################
#############################################################
# Set paths
#############################################################
export PATH=${PATH}:/nfs/sw/samtools/samtools-1.3.1/bin/
#############################################################
# Get read length
#############################################################
fastq=$1

gunzip -c ${fastq} |  grep -v "^@" | grep -v "^+" | head -20000 | awk '{print length($1)}' | sort -u -n | tail -1







