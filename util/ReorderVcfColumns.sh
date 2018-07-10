#!/bin/bash
#$ -cwd

# Script to reorder columns in a somatic vcf file (normal-tumor is the correct order)
#
# version 1.0 2014-03-28
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#

ERROR_MESSAGE="Usage: $0 -v vcf_file -t tumor_sample_name -n normal_sample_name -o output_vcf"
remove_infile=0

while getopts v:t:n:o: flag; do
    case $flag in
    v)
    vcf_file=$OPTARG;
    ;;
    n)
    normal_name=$OPTARG;
    ;;
    t)
    tumor_name=$OPTARG;
    ;;
    o)
    output_vcf=$OPTARG;
    ;;
    \?)
    echo $ERROR_MESSAGE >&2
    exit -1;
    ;;
    esac
done
shift $(( OPTIND - 1 ));

if [[ -z ${vcf_file} ]]; then
    echo $ERROR_MESSAGE >&2
    exit 1
fi

if [[ -z ${normal_name} ]]; then
    echo $ERROR_MESSAGE >&2
    exit 1
fi

if [[ -z ${tumor_name} ]]; then
    echo $ERROR_MESSAGE >&2
    exit 1
fi

if [[ -z ${output_vcf} ]]; then
    echo $ERROR_MESSAGE >&2
    exit 1
fi


if [[ ! -f ${vcf_file} ]]; then 
    echo "Vcf file: ${vcf_file} does NOT exist!" >&2
    exit 2
fi


HEADER_LINE=$(grep "#CHROM" ${vcf_file})
TUM=$(echo $HEADER_LINE | cut -d " " -f11)
NOR=$(echo $HEADER_LINE | cut -d " " -f10)
if [ $TUM != ${tumor_name} -a $NOR == ${tumor_name} ]; then
    echo "... reordering tumor-normal columns in ${vcf_file}"
    awk 'BEGIN {FS=OFS="\t"}; { t=$10; $10=$11; $11=t; print }' ${vcf_file} | sed 's/\s*$//' > ${output_vcf}
else
    cp ${vcf_file} ${output_vcf}
fi



