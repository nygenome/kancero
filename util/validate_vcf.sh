#!/bin/bash
# USAGE: validate_vcf.sh vcf
# DESCRIPTION: returns True if VCF passes validation. Uses EBI validator
# to determine that VCF matches spec. Allows underscore in mutect2 files for now.
# Allows slash in Metadata ID for SAMPLE to allow for current Svaba format
# https://github.com/EBIvariation/vcf-validator

vcf=$1
ignore_format=$2
# pause because the cluster may report the job done before writting is finished
#sleep 5

# for now svaba puts paths in the sample name so we have to skip SAMPLE=<ID= lines

validator='/gpfs/commons/groups/nygcfaculty/kancero/bin/vcf_validator'
if [[ -s ${validator} ]]; then
    # ==========================
    #   Gzipped
    # ==========================
    if [[ $vcf == *.vcf.gz ]]; then
        output=$(gunzip \
        -c \
        ${vcf} \
        | \
        grep \
        -v 'HLA' \
        | grep \
        -v 'SAMPLE=<ID=' \
        | grep -v "Reference is not a string of bases" \
        | \
        ${validator} \
        --level error )
    # ==========================
    #   Uncompressed
    # ==========================
    elif [[ $vcf == *.vcf ]]; then
        output=$(cat \
        ${vcf} \
        | \
        grep \
        -v 'HLA' \
        | grep \
        -v 'SAMPLE=<ID=' \
        | grep -v "Reference is not a string of bases" \
        | \
        ${validator} \
        --level error )
    else
        >&2  echo "ERROR: VCF file in unexpected format :" ${vcf}
        echo "False"
        exit
    fi
else
    # ==========================
    #   Broken validator
    # ==========================
    >&2  echo "ERROR: vcf_validator program not found"
    echo "False"
    exit
fi

# WARNING: for v5B and down all VCF files will fail  vcf_validator format testing!!!!!!!
# Occurs for empty files where vcf_validator fails the validation step
# note the exit status is bad for corrupted files so turning this off
#if [ $? != 0 ]; then
#    >&2  echo "ERROR: vcf_validator software issue"
#    echo "False" # not successfully validated software issue
#    exit 1
#fi

# WARNING: for v5B and down all VCF files will fail vcf_validator format testing!!!!!!!
# WARNING: only returns true for the header with no variants (because the format is not standard)!!!!!!!

# ==========================
#   Mutect2
# ==========================
if [[ ${vcf} = *"mutect2"* ]]; then
    success=$(grep "Line" <<< "${output}"| grep -v "Format is not a colon-separated list of alphanumeric strings" | grep -v "Lines" | wc -l)
    if [ "$success" -eq "0" ];then
        success="True"
    else
        success=""
    fi
else
    # ==========================
    #   Standard VCF
    # ==========================
    success=$(grep "According to the VCF specification, the input file is valid" <<< "${output}")
fi
if [[ $ignore_format = "--ignore_format" ]] ; then
    success=$(grep "Line" <<< "${output}"| grep -v "Format is not a colon-separated list of alphanumeric strings" | grep -v "Lines" | wc -l)
    if [ "$success" -eq "0" ];then
        success="True"
    else
        success=""
    fi
fi
# ==========================
#   Return results
# ==========================
if [[ -z ${success} ]] ; then
    echo "False" # not successfully validated
else
    echo "True" # validated
fi

