#!/bin/bash
# USAGE: count_vcf.sh vcf
# DESCRIPTION: returns number of variants in a vcf file or 0 for an empty file
# of a valid file with no results. Uses EBI validator
# to determine that VCF matches spec.
# https://github.com/EBIvariation/vcf-validator
# update for new pipeline with valid VCF files
vcf=$1
validator='/gpfs/commons/groups/nygcfaculty/kancero/bin/vcf_validator'
if [[ -s ${validator} ]]; then
    if [[ $vcf == *.vcf.gz ]]; then
        output=$(gunzip \
        -c \
        ${vcf} \
        | \
        grep \
        -v 'HLA' \
        | \
        ${validator} \
        --level error )
    elif [[ $vcf == *.vcf ]]; then
        output=$(cat \
        ${vcf} \
        | \
        grep \
        -v 'HLA' \
        | \
        ${validator} \
        --level error )
    else
        >&2  echo "ERROR: VCF file in unexpected format :" ${vcf}
        echo "False"
        exit
    fi
else
    >&2  echo "ERROR: vcf_validator program not found"
    echo "False"
    exit
fi


success=$(grep "According to the VCF specification, the input file is valid" <<< ${output})

if [[ -z ${success} ]] ; then
    >&2  echo "not successfully (and strictly) validated VCF"
else
     >&2  echo "successfully (and strictly) validated VCF"
fi


# WARNING: for v5B and down all VCF files will fail vcf_validator format testing!!!!!!!
# Occurs for empty files where vcf_validator fails the validation step
# note the exit status is bad for corrupted files so turning this off
#if [ $? != 0 ]; then
#    >&2  echo "ERROR: vcf_validator software issue"
# WARNING: for v5B and down all VCF files will fail vcf_validator format testing!!!!!!!
# WARNING: only returns true for the header with no variants (because the format is not standard)!!!!!!!

if [[ -e ${vcf} ]]; then
    if [[ $vcf == *.vcf.gz ]]; then
        count=$(gunzip -c ${vcf} | grep -v "^#" | wc -l) # successfully validated but not empty
    elif [[ $vcf == *.vcf ]]; then
        count=$(grep -v "^#" ${vcf} | wc -l) # successfully validated but not empty
    else
        >&2  echo "ERROR: VCF file in unexpected format :" ${vcf}
        echo "False"
        exit
    fi
else
    count=0
fi
echo "${count}"

