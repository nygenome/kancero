#!/usr/bin/env python
#	USAGE: interval_list_to_bed.py <interval_list>
#   DESCRIPTION: Make bed file from interval list.
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0
# Author: Jennifer M Shelton, Andre Corvelo
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
import logging as log
##########################################################################
##############                  Custom functions              ############
##########################################################################

def read_interval_list(interval_list_file):
    '''
        Read interval list file.
    '''
    with open(interval_list_file) as interval_list:
        for line in interval_list:
            if not line.startswith('@'):
                chrom, start, end, orientation, name = line.rstrip().split('\t')
                yield chrom, start, end, orientation, name


def make_bed(interval_list_file, main_chrom=False):
    '''
        Make BED file from the interval list
    '''
    log.info('#######################################')
    log.info('# Making bed...')
    log.info('#######################################')
    for chrom, start, end, orientation, name in read_interval_list(interval_list_file):
        start = str(int(start) - 1)
        if main_chrom:
            if chrom == main_chrom:
                sys.stdout.write('\t'.join([chrom, start, end, name]) + '\n')
        else:
            sys.stdout.write('\t'.join([chrom, start, end, name]) + '\n')
    log.info('#######################################')
    log.info('# Done making bed.')
    log.info('#######################################')


def main():
    '''
        Makes BED file from the interval lists.
    '''
    assert os.path.isfile(sys.argv[1]); 'Failed to open reference interval list file'
    interval_list_file = sys.argv[1]
    main_chrom = False
    if len(sys.argv) > 2:
        main_chrom = sys.argv[2]
    make_bed(interval_list_file, main_chrom)

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
