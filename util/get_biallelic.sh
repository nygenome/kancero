#!/usr/bin/bash

# USAGE: /opt/uge/bin/lx-amd64/qsub -P compbio -pe smp 8 -l h_vmem=16G -N calculate_contamination_file -j yes -o ~/ -e ~/ /gpfs/commons/home/jshelton/pipelines/somatic/util/get_biallelic.sh
# DESCRIPTION: Adapted fro https://github.com/broadinstitute/gatk/blob/master/scripts/mutect2_wdl/mutect_resources.wdl
export PATH=/nfs/sw/java/jdk-1.8.0.45/bin:$PATH
#  =====================================================================
#                             GRCh38
#  =====================================================================
#  =======================
#  make AF only version
#  =======================

bgzip -d /gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/GRCh38/gnomad.genomes.r2.0.1.sites.GRCh38.noVEP.vcf.gz

input_vcf='/gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/GRCh38/gnomad.genomes.r2.0.1.sites.GRCh38.noVEP.vcf'
output_vcf='/gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/GRCh38/gnomad.genomes.r2.0.1.sites.GRCh38.noVEP_af.vcf'

python2.7 \
/gpfs/commons/home/jshelton/pipelines/somatic/util/stream_vcf.py \
${input_vcf} \
${output_vcf}


output_name='/gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/GRCh38/gnomad.genomes.r2.0.1.sites.GRCh38.noVEP_af_pass'


/nfs/sw/gatk/gatk-4.0.0/gatk \
IndexFeatureFile \
-F ${output_vcf}

/nfs/sw/gatk/gatk-4.0.0/gatk \
--java-options "-Xmx8g" \
SelectVariants -V \
${output_vcf} \
-O ${output_name}.vcf.gz
#rm header body simplified_info simplified_body simplified.vcf simplified.vcf.idx
#  =======================
#  Done making AF only version
#  =======================

#  =======================
#  Select Biallelic
#  =======================
/nfs/sw/gatk/gatk-4.0.0/gatk \
SelectVariants \
--java-options "-Xmx8g" \
-restrict-alleles-to BIALLELIC \
-select-type SNP \
-select "AF >  0.05" \
-R /gpfs/commons/datasets/old-nygc-resources/Indexes/bwa/human_g1k_v37.fasta \
-V ${output_name}.vcf.gz \
-O /gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/GRCh38/gnomad.genomes.r2.0.1.sites.GRCh38.noVEP_biallelic.vcf \
--lenient



##  =====================================================================
##                             GRCh37
##  =====================================================================
##  =======================
##  make AF only version
##  =======================
#cp /gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/genomes/gnomad.genomes.r2.0.2.sites.coding_only.chr1-22.vcf.bgz \
#/gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/genomes/gnomad.genomes.r2.0.2.sites.coding_only.chr1-22.vcf.gz
#
#bgzip -d /gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/genomes/gnomad.genomes.r2.0.2.sites.coding_only.chr1-22.vcf.gz
#
#input_vcf='/gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/genomes/gnomad.genomes.r2.0.2.sites.coding_only.chr1-22.vcf'
#output_vcf='/gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/genomes/gnomad.genomes.r2.0.2.sites.coding_only.chr1-22_af.vcf'
#
#python2.7 \
#/gpfs/commons/home/jshelton/pipelines/somatic/util/stream_vcf.py \
#${input_vcf} \
#${output_vcf}
#
#
#output_name='/gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/genomes/gnomad.genomes.r2.0.2.sites.coding_only.chr1-22_af_pass'
#
#
#/nfs/sw/gatk/gatk-4.0.0/gatk \
#IndexFeatureFile \
#-F ${output_vcf}
#
#/nfs/sw/gatk/gatk-4.0.0/gatk \
#--java-options "-Xmx8g" \
#SelectVariants -V \
#${output_vcf} \
#-O ${output_name}.vcf.gz
##rm header body simplified_info simplified_body simplified.vcf simplified.vcf.idx
##  =======================
##  Done making AF only version
##  =======================
#
##  =======================
##  Select Biallelic
##  =======================
#/nfs/sw/gatk/gatk-4.0.0/gatk \
#SelectVariants \
#--java-options "-Xmx8g" \
#-restrict-alleles-to BIALLELIC \
#-select-type SNP \
#-select "AF >  0.05" \
#-R /gpfs/commons/datasets/old-nygc-resources/Indexes/bwa/human_g1k_v37.fasta \
#-V ${output_name}.vcf.gz \
#-O /gpfs/commons/datasets/old-nygc-resources/gnomAD/gnomad_data/vcf/genomes/gnomad.genomes.r2.0.2.sites.coding_only.chr1-22_biallelic.vcf \
#--lenient
#
