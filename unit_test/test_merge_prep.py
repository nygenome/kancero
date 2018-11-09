#!/usr/bin/env python2.7
#	USAGE: pytest.py
#   DESCRIPTION: Functions to test scripts. For more details see help(tool).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0.0
# Author: Jennifer M Shelton, Nicolas Robine
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
import logging as log

# hack for relative import in non-top level directory
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
util_dir = os.path.abspath(parent_dir + '/../postprocess')
sys.path.append(util_dir)
sys.path.append(parent_dir + '/..')
#import Colorer
##########################################################################
##############                  Custom functions              ############
##########################################################################

import merge_prep
import pysam
import itertools


class Input(object):
    '''
        Input for tests
    '''
    def __init__(self):
        self.ensembl_gene_id = 'ENSG00000171094'
        self.ensembl_transcript_id = 'ENST00000389048.7'
        self.HGVSc = 'ENST00000389048.7:c.3592C>T'
        self.HGVSp = 'ENSP00000353393.4:p.Lys1612%3D'
        self.VEP_version = 'GRCh38'
        self.vep_hgvs_expressions = [self.HGVSc, self.HGVSp]
        self.chrom = 'chr2'
        self.civic_chrom = '2'
        self.pos_GRCh37 = 29443625
        self.pos = 29220759 # GRCh38
        self.ref = 'C'
        self.alt = 'T'
        self.vcf_file = parent_dir + '/data/vep.vcf'
        self.bcf_in = pysam.VariantFile(self.vcf_file)

    
    def read_file(self, file, bad_start='#'):
        '''
            Convert file to list of lines.
        '''
        with open(file, 'r') as f:
            lines = [line for line in f if not line.startswith(bad_start)]
        return lines


    def tear_down():
        pass


def test_remove_filters_header():
    '''
        Check thsat filter headers are removed.
    '''
    input = Input()
    bcf_in = pysam.VariantFile('/gpfs/commons/home/jshelton/test/test.vcf', 'w', header=input.bcf_in.header)
    assert 'LowNormalDP' in bcf_in.header.filters.keys(), 'missing test filter to be removed'
    bcf_out = merge_prep.remove_filters_header(bcf_in)
    print(str(bcf_in.header))
    header = str(bcf_in.header)
    assert 'LowNormalDP' not in header, 'missing test filter was not removed'


def test_pass_alleles():
    '''
        check that alleles with special characters are excluded
    '''
    input = Input()
    record = input.bcf_in.next()
    assert merge_prep.pass_alleles(record), 'failed a good allele'
    record.alts = ('ekvfke431$',)
    assert not merge_prep.pass_alleles(record), 'passed a bad allele'

def test_prep_record():
    '''
        Compare finished record.
    '''
    input = Input()
    record = input.bcf_in.next()
    tool = 'fake'
    passing = True
    support = True
    new_record = merge_prep.prep_record(record, tool, passing, support)
    assert new_record.info['supported_by'][0] == 'fake', 'failed to add supported by'
    support = False
    new_record = merge_prep.prep_record(record, tool, passing, support)
    assert ['supported_by'] not in new_record.info.keys(), 'added supported_by when variant was a call'
    assert new_record.info['called_by'][0] == 'fake', 'failed to add supported by'
