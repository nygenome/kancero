#!/usr/bin/env python
#	USAGE: python2.7 pipelines/somatic/util/update_Actionable_Mutation_Positions.py
#   DESCRIPTION: Update actionable mutations with cosmic coordinates. For more details see help(create_chrom_bed).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2017) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
import logging as log
import general
import bio_io
##########################################################################
##############                     Unix prep                  ############
##########################################################################
#for id in $( cut -f 3 ~/pipelines/somatic/data/annotation/Actionable_Mutation_Positions.vcf) ; do
#    gunzip -c /gpfs/commons/datasets/old-nygc-resources/Cosmic/v79_b38/Cosmic_Coding_And_NonCoding.vcf.gz \
#    | grep -v "^#" \
#    | grep ${id}
#done > /gpfs/commons/home/jshelton/Annotation/GRCh38/match_lines.txt
#
##########################################################################
##############                     Update                  ############
##########################################################################

def update(GRCh37_vcf_file, GRCh38_vcf_file, GRCh38_cosmic_file):
    '''
        Make BED file for the length of each chromosome
    '''
    log.info('#######################################')
    log.info('# Updating...')
    log.info('#######################################')
    id_to_pos = {}
    with open(GRCh38_cosmic_file) as GRCh38_cosmic:
        for line in GRCh38_cosmic:
            line = line.rstrip()
            CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO = line.split()
            id_to_pos[ID] = [CHROM, POS]

    with open(GRCh38_vcf_file, 'w') as GRCh38_vcf:
        with open(GRCh37_vcf_file) as GRCh37_vcf:
            for line in GRCh37_vcf:
                line = line.rstrip()
                try:
                    CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO = line.split()
                    out = id_to_pos[ID] + [ID, REF, ALT, QUAL, FILTER, INFO]
                    GRCh38_vcf.write('\t'.join(out) + '\n')
                except:
                    GRCh38_vcf.write(line + '\n')

    log.info('#######################################')
    log.info('# Done.')
    log.info('#######################################')


def main():
    '''
        Update for annotations.
    '''
    GRCh37_vcf_file = '/gpfs/commons/home/jshelton/Annotation/GRCh37/Actionable_Mutation_Positions_GRCh37.vcf'
    GRCh38_vcf_file = '/gpfs/commons/home/jshelton/Annotation/GRCh38/Actionable_Mutation_Positions_GRCh38.vcf'
    GRCh38_cosmic_file = '/gpfs/commons/home/jshelton/Annotation/GRCh38/match_lines.txt'
    assert os.path.isfile(GRCh37_vcf_file); 'Failed to open reference GRCh37_vcf file'
    assert os.path.isfile(GRCh38_vcf_file); 'Failed to open reference GRCh38_vcf file'
    assert os.path.isfile(GRCh38_cosmic_file); 'Failed to open reference GRCh38_cosmic file'
    update(GRCh37_vcf_file, GRCh38_vcf_file, GRCh38_cosmic_file)

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()