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

class VCF():
    '''
    '''
    def __init__(self, vcf_file):
        self.bcf_in = self.read_vcf(vcf_file)
        self.get_samples()
    
    def read_vcf(self, vcf_file):
        '''
            Read in annotated VCF file.
        '''
        bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
        return bcf_in
    
    def get_samples(self):
        '''Get sample id from a VCF file'''
        self.sample_ids = [sample_id for sample_id in self.bcf_in.header.samples]

    def find_value(self, record, sample_id, key='GQ'):
        ''' Return a value if it exists in the FORMAT field and has a value'''
        format_keys = record.samples[sample_id].keys()
        if key in format_keys:
            value = record.samples[sample_id][key]
            if self.not_empty(value, key=key):
                return value
            else:
                return None
        return None

    def not_empty(self, value, key):
        '''
            Test if a format field is not empty. In pysam this will be
            a tuple with None as the only value.
        '''
        if isinstance(value, tuple):
            if len(value) == 1 and value[0] == None:
                return False
            if len(value) > 1 and all(map(lambda x: x == None, value)) and key == 'GT':
                return False
        if value == None:
            return False
        if value == '.':
            return False
        return True


def check_file(vcf_file, check='GQ'):
    '''
        Check for values
    '''
    found = []
    vcf = VCF(vcf_file)
    values = {sample_id : [] for sample_id in vcf.sample_ids}
    for record in vcf.bcf_in.fetch():
        for sample_id in vcf.sample_ids:
            value = vcf.find_value(record=record, sample_id=sample_id, key=check)
            values[sample_id].append(value)
    data = pd.DataFrame(values)
    return data



def main():
    vcf_file = sys.argv[1]
    assert os.path.isfile(vcf_file), 'Failed to find caller VCF call file :' + vcf_file
    csv_out_file = sys.argv[2]
    check = sys.argv[3]
    data = check_file(vcf_file, check=check)
    data.to_csv(csv_out_file, index=False)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
