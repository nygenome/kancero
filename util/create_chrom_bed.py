#!/usr/bin/env python
#	USAGE: import create_chrom_bed
#   USAGE: create_chrom_bed.py <REFERENCE>
#   DESCRIPTION: Make combined reference for alignment and filtering of
#   non-human sequences. For more details see help(create_chrom_bed).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0
# Author: Jennifer M Shelton, Andre Corvelo
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
import logging as log
import general
import bio_io
##########################################################################
##############                  Custom functions              ############
##########################################################################


def make_bed(reference):
    '''
        Make BED file for the length of each chromosome
    '''
    log.info('#######################################')
    log.info('# Merging genome...')
    log.info('#######################################')
    for id,desc,seq in bio_io.fasta_generator_II(reference):
        sys.stdout.write('\t'.join([id, '0', str(len(seq)), id]) + '\n') # bed
#        sys.stdout.write(id + ':' + '1' + '-' + str(len(seq)) + '\n') # genomic_intervals
#        sys.stdout.write(id + '\t' + str(len(seq)) + '\n') # chrom_lengths.txt
    log.info('#######################################')
    log.info('# Done merging genome.')
    log.info('#######################################')


def main():
    '''
        Merge genomes.
    '''
    assert os.path.isfile(sys.argv[1]); 'Failed to open reference FASTA file'
    reference = sys.argv[1]
    make_bed(reference)

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()