#!/bin/bash
# USAGE: bash prep_external_bam.sh good_header_bam bad_header_bam sample pu lb project prefix
# DESCRIPTION: run to make pipeline compatible BAMs (a bit of a hack and you should
# first confirm the references share the same contig lengths and prefixes).
# Prefix referes only to the chromosome prefix e.g. "chr" or "".

good_header_bam=$1
bad_header_bam=$2
sample=$3
pu=$4
lb=$5
project=$6
prefix=$7

# terms
out_prefix="${project}/Sample_${sample}/analysis"
good_header="${out_prefix}/${sample}_good_header.sam"
export PATH=/nfs/sw/samtools/samtools-1.4.1/bin:$PATH

# make directories
mkdir "${project}"
mkdir "${project}/Sample_${sample}"
mkdir "${out_prefix}"

# make header
samtools view -H ${good_header_bam} \
grep -v "@RG" \
grep -v "@PG" \
> ${good_header}

# restrict to chromosomes
samtools view -b ${bad_header_bam} ${prefix}1 ${prefix}2 ${prefix}3 ${prefix}4 ${prefix}5 ${prefix}6 ${prefix}7 ${prefix}8 ${prefix}9 ${prefix}10 ${prefix}11 ${prefix}12 ${prefix}13 ${prefix}14 ${prefix}15 ${prefix}16 ${prefix}17 ${prefix}18 ${prefix}19 ${prefix}20 ${prefix}21 ${prefix}22 ${prefix}X ${prefix}Y \
> ${out_prefix}/${sample}_chr.bam
# reheader add correct RG
samtools reheader \
${good_header} \
${out_prefix}/${sample}_chr.bam \
| samtools addreplacerg \
-r "ID:${sample}" -r "LB:${lb}" -r 'PL:ILLUMINA' -r "SM:${sample}" -r "PU:${pu}" \
-o ${out_prefix}/${sample}.final.bam \
-
# index bam
samtools index ${out_prefix}/${sample}.final.bam

echo "DONE"