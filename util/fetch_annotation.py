#!/usr/bin/env python
#	USAGE: python make_maf.py VCF MAF LIBRARY GENOME
#   DESCRIPTION: Makes MAF file from VCF file.
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 0.1
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################

# export PATH=/gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/bin:$PATH
#. /gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/etc/profile.d/conda.sh
#conda activate kancero

import sys
import os
import logging as log
import pysam
import pandas as pd
import itertools
#import mygene
##########################################################################
##############                  Custom functions              ############
##########################################################################


def get_csq_columns(bcf_in, source='CSQ'):
    '''
        get column names from the bar
        separated CSQ VEP annotation 
        results. CSQ are Consequence 
        annotations from Ensembl VEP.
    '''
    if source == 'CSQ':
        csq_columns = bcf_in.header.info[source].description.split()[-1].split('|') # grab the definitions
    else:
        csq_columns = bcf_in.header.info[source].description.split('Format:')[-1].split('|') # grab the definitions
        csq_columns = [col.strip() for col in csq_columns]
#        csq_columns = bcf_in.header.info[source].description.split('Format: ')[-1].split('|') # grab the definitions
    return csq_columns


def get_csqs(record, csq_columns, source='CSQ'):
    '''
        Get new INFO field results.
    '''
    alt_count = len(record.alts)
    csq_values = []
    csq_dicts = {}
    for i in range(alt_count):
        try:
            csq_line = record.info[source][i]
        except UnicodeDecodeError: # for names with accents and other unexpected characters (rare)
            line = str(record)
            csq_line = line.split('\t')[7].split(source + '=')[1]
            csq_line = csq_line.split(';')[0]
        csq_line = csq_line.split(',')[i]
        csq_values = csq_line.split('|')
        try:
            csq_dict = dict(itertools.izip(csq_columns, csq_values))
        except AttributeError:
            csq_dict = dict(zip(csq_columns, csq_values))
        csq_dicts[i] = csq_dict
    return csq_dicts


def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
    '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


def check_file(bcf_in, csq_columns, check='FATHMM', source='CSQ'):
    '''
        Check for values
    '''
    found = []
    for record in bcf_in.fetch():
        csq_dicts = get_csqs(record, csq_columns, source=source)
        found.append(csq_dicts[0][check])
#        if not csq_dicts[0][check] == '':
#            print(str(record))
#            print(csq_dicts[0][check])
    return set(found)



def main():
    vcf_file = sys.argv[1]
    assert os.path.isfile(vcf_file), 'Failed to find caller VCF call file :' + vcf_file
    check = sys.argv[2]
    bcf_in = read_vcf(vcf_file)
    source = 'CSQ'
#    source = 'CancerGeneCensus'
    bcf_in = read_vcf(vcf_file)
    csq_columns = get_csq_columns(bcf_in, source=source)
    print(csq_columns)
    result = check_file(bcf_in, csq_columns, check=check, source=source)
#    result = check_file(bcf_in, csq_columns, check='FATHMM_SOMATIC', source=source)
#    result = check_file(bcf_in, csq_columns, check='Tier', source=source)
    print(result)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
