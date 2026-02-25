#!/bin/bash

inp_bed=$1
tumor=$2
normal=$3
bedtools=$4
ensembl=$5
humanCytoBand=$6
outDir=$7
tempdir=$8
build=$9

tempBed=$tempdir/gene_log2.temp1.bed
tempIntermediate=$tempdir/gene_log2.temp2.bed
gisticLog2=$outDir/qc/$tumor--$normal.cnv.genes.log2

# col 9 will now have focal info in it
cut -f '1-5,9' $inp_bed > $tempBed 

#gene-log2
# new: need to sort without chr prefix based on build
if [ "$build" == "GRCh37" ]
then
    $bedtools intersect -a $ensembl -b $tempBed -wo | awk '{if($10~/yes/) {print $1"\t"$2"\t"$3"\t"$4"\t"$5":"$6"-"$7"\t"$8"\t"$9"\tfocal"} else {print $1"\t"$2"\t"$3"\t"$4"\t"$5":"$6"-"$7"\t"$8"\t"$9"\tlargescale"}}' | sort | uniq > $tempIntermediate
elif [ "$build" == "GRCh38" ]
then
    $bedtools intersect -a $ensembl -b $tempBed -wo | awk '{if($10~/yes/) {print $1"\t"$2"\t"$3"\t"$4"\t"$5":"$6"-"$7"\t"$8"\t"$9"\tfocal"} else {print $1"\t"$2"\t"$3"\t"$4"\t"$5":"$6"-"$7"\t"$8"\t"$9"\tlargescale"}}' | sed 's/^chr//' | sort | uniq | sed 's/^/chr/' > $tempIntermediate
else
    echo "ERROR: make_GISTIC_gene_log2.sh unable to handle/determine genome build"
fi


#gene-log2-band
# shouldn't need any specific sort because not starting with chromosome
$bedtools intersect -a $tempIntermediate -b $humanCytoBand -wo | awk '{print $4"\t"$7"\t"$5"\t"$8"\t"$12}' | sort | uniq > $gisticLog2
