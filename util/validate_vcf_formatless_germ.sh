#!/bin/bash
# USAGE: validate_vcf.sh vcf
# DESCRIPTION: returns True if VCF passes validation. Uses EBI validator
# to determine that VCF matches spec. Allows underscore in mutect2 files for now.
# Allows slash in Metadata ID for SAMPLE to allow for current Svaba format
# https://github.com/EBIvariation/vcf-validator

vcf=$1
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
        | sed 's/VCFv4.0/VCFv4.1/' \
        | \
        grep \
        -v 'HLA' \
        | grep \
        -v 'SAMPLE=<ID=' \
        | \
        ${validator} \
        --level error )
    # ==========================
    #   Uncompressed
    # ==========================
    elif [[ $vcf == *.vcf ]]; then
        output=$(cat \
        ${vcf} \
        | sed 's/VCFv4.0/VCFv4.1/' \
        | \
        grep \
        -v 'HLA' \
        | grep \
        -v 'SAMPLE=<ID=' \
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
# GATK renames MQ=NaN as MQ=nan (because this is the default from java) this is not the spelling used in on VCF spec although it is not entirely clear this is an error. This is adding in a filtering step to the HC vcf (not by HC)

# ==========================
#   Downstream Mutect2 and Excavator2
# ==========================
success=$(grep "Line" <<< "${output}" \
        | grep -v "Format is not a colon-separated list of alphanumeric strings" \
        | grep -v "Lines" \
        | grep -v "Info field value is not a comma-separated list" \
        | grep -v "Info MQ value is not a number" \
        | grep -v "Error in FILTER metadata" \
        | grep -v "Error in meta-data section" \
        | grep -v "Metadata ID contains a character different from alphanumeric, dot, underscore and dash" \
        | grep -v "Metadata description string is not valid" \
        | grep -v "Info key is not a sequence of alphanumeric and/or punctuation characters" \
        | wc -l)
if [ "$success" -eq "0" ];then
    success="True"
else
    success=""
fi

# ==========================
#   Return results
# ==========================
if [[ -z ${success} ]] ; then
    echo "False" # not successfully validated
else
    echo "True" # validated
fi

