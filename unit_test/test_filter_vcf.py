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

import filter_vcf
import pysam


class Input(object):
    '''
        Input for tests
    '''
    def __init__(self):
        self.germ_file =  parent_dir + '/data/germ.vcf.gz'
        self.germ_in = pysam.VariantFile(self.germ_file)
        self.vcf_file =  parent_dir + '/data/merged_col_for_germ.vcf'
        self.bcf_in = pysam.VariantFile(self.vcf_file)
        self.af = 0.01
        self.germ_full = '/gpfs/commons/groups/nygcfaculty/kancero/data/gnomad-and-ALL_GRCh38_sites.20170504.normalized.modified.PASS.vcf.gz'
        self.germ_in_full = pysam.VariantFile(self.germ_full)


    def tear_down():
        del self.germ_in


def test_is_germline_full():
    '''
        Test that germline var is detected.
    '''
    input = Input()
    record = input.bcf_in.next() # is germline
    record.alts = ('A',)
    record.ref = 'G'
    record.contig = 'chr1'
    record.pos = 12774
    assert filter_vcf.is_germline(input.germ_in_full, record, alt=record.alts[0], af=1.0e-10), 'failed to find germline var'


def test_is_germline():
    '''
        Test that germline var is detected.
    '''
    input = Input()
    record = input.bcf_in.next() # is germline
    alt = record.alts[0]
    print(str(record))
    assert filter_vcf.is_germline(input.germ_in, record, alt, af=0.01), 'failed to find germline var'


def test_not_germline():
    '''
        Test that germline var is detected.
        '''
    input = Input()
    record = input.bcf_in.next() # is germline
    record = input.bcf_in.next() # is germline (low AF)
    record = input.bcf_in.next() # is not germline
    alt = record.alts[0]
    print(str(record))
    assert not filter_vcf.is_germline(input.germ_in, record, alt, af=0.01), 'failed skip non-germline var'



def test_af_germline():
    '''
        Test that germline var is detected when AF is set low.
    '''
    input = Input()
    record = input.bcf_in.next() # is germline
    record = input.bcf_in.next() # is germline (low AF)
    alt = record.alts[0]
    print(str(record))
    assert not filter_vcf.is_germline(input.germ_in, record, alt, af=0), 'failed find low AF germline var'

#test_is_germline_full()
#test_is_germline()
#test_not_germline()
#test_af_germline()
