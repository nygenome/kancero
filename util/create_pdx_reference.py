#!/usr/bin/env python
#	USAGE: import create_pdx_reference
#   USAGE: create_pdx_reference.py <HUMAN> <NON_HUMAN> <NON_HUMAN_SUFFFIX>
#   DESCRIPTION: Make combined reference for alignment and filtering of
#   non-human sequences. For more details see help(create_pdx_reference).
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


def merge_genome(human, non_human, non_human_suffix):
    '''
        Merge two genomes into one file with a suffix added to the id of 
        one genome. (runs from commandline or can be imported as a python 
        module.
    '''
    log.info('#######################################')
    log.info('# Merging genome...')
    log.info('#######################################')
    for id,desc,seq in bio_io.fasta_generator_II(non_human):
        sys.stdout.write(bio_io.wrap_seq_60(id + non_human_suffix,desc,seq,wrap=60))
    for id,desc,seq in bio_io.fasta_generator_II(human):
        sys.stdout.write(bio_io.wrap_seq_60(id,desc,seq,wrap=60))
    log.info('#######################################')
    log.info('# Done merging genome.')
    log.info('#######################################')


def main():
    '''
        Merge genomes.
    '''
    assert os.path.isfile(sys.argv[1]); 'Failed to open human reference FASTA file'
    assert os.path.isfile(sys.argv[2]); 'Failed to open non-human reference FASTA file'
    assert len(sys.argv[3]) > 0 ; 'need a suffix for non-human sequences (e.g. _mm).'
    human = sys.argv[1]
    non_human = sys.argv[2]
    non_human_suffix = sys.argv[3]
    merge_genome(human, non_human, non_human_suffix)

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()