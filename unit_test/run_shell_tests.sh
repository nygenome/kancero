#!/bin/bash
#	USAGE: bash kancero/unit_test/run_pytest.sh
#   DESCRIPTION: Functions to test script. For more details see help(tool).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0.4
# Author: Jennifer M Shelton, Nicolas Robine
##################### /COPYRIGHT ###############################################
################################################################################
GREEN='\033[0;32m'
RED='\033[0;31m'
NC='\033[0m' # No Color

unit_test_dir=$( dirname $0 )
cd ${unit_test_dir}
# index tests (missing and empty VCF)
true=$(bash ../util/validate_index.sh data/empty.vcf.gz.tbi)
message="accept missing index if VCF is empty"
if [[ $true == 'True' ]] ; then
    printf "${GREEN}PASS: ${message}${NC}\n"
else
    printf "${RED}FAIL: ${message}${NC}\n"
fi
# index tests (missing and full VCF)
false=$(bash ../util/validate_index.sh data/full.vcf.gz.tbi)
message="fail missing index if VCF has variants"
if [[ $false == 'False' ]] ; then
    printf "${GREEN}PASS: ${message}${NC}\n"
else
    printf "${RED}FAIL: ${message}${NC}\n"
fi
# index tests (file exists)
true=$(bash ../util/validate_index.sh data/germ.vcf.gz.tbi)
message="accept existing index"
if [[ $true == 'True' ]] ; then
    printf "${GREEN}PASS: ${message}${NC}\n"
else
    printf "${RED}FAIL: ${message}${NC}\n"
fi
