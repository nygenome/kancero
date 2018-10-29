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

import filter_pon
import pandas as pd
import numpy as np
import pysam

#pd.testing.assert_frame_equal(my_df, expected_df)
#pd.testing.assert_series_equal(my_series, expected_series)
#pd.testing.assert_index_equal(my_index, expected_index)


class Input(object):
    '''
        Input for tests
    '''
    def __init__(self):
        self.low_value = 1
        self.high_value = 13
        self.bed_file =  parent_dir + '/data/pon.bed'
        self.functions = {'compare_num' : filter_pon.compare_num,
                          'compare_str' : filter_pon.compare_str}
        self.filter_func = self.functions['compare_num']
        self.key = 'TotalUniqueSamples'
        self.rule = 'gt'
        self.str_key = '#CHROM'
        self.bed_in = pd.read_csv(self.bed_file, sep = '\t')
        self.bed_in['TotalUniqueSamples'] = self.bed_in['TotalUniqueSamples'].astype('int64')
        self.vcf_file = parent_dir + '/data/merged_col.vcf'
        self.bcf_in = pysam.VariantFile(self.vcf_file)


    def read_file(self, file, bad_start='#'):
        '''
            Convert file to list of lines.
        '''
        with open(file, 'r') as f:
            lines = [line for line in f if not line.startswith(bad_start)]
        return lines


    def tear_down():
        del self.bed_in


def test_read_bed():
    '''
        Test that import is correct.
    '''
    input = Input()
    bed_in = filter_pon.read_bed(input.bed_file, chrom=None)
    print(bed_in.head())
    print('Correct :')
    print(input.bed_in.head())
    pd.testing.assert_frame_equal(bed_in, input.bed_in), 'Failed to import bed correctly'


def test_filter_bed_num():
    '''
        Test that num filter is correct when some results are still unfiltered.
    '''
    input = Input()
    bed_in = filter_pon.read_bed(input.bed_file, chrom=None)
    bed_in_filtered = filter_pon.filter_bed(input.bed_in, input.filter_func,
                                            input.key, input.low_value, input.rule)
    correct = pd.read_pickle(parent_dir + '/data/bed_in_filtered.pkl')
    print(bed_in_filtered.head())
    print('Correct :')
    print(correct.head())
    pd.testing.assert_frame_equal(bed_in_filtered, correct), 'Failed to pass two calls after num filter'


def test_filter_bed_num_high():
    '''
        Test that num filter is correct when some results are still unfiltered.
        '''
    input = Input()
    bed_in = filter_pon.read_bed(input.bed_file, chrom=None)
    bed_in_filtered = filter_pon.filter_bed(input.bed_in, input.filter_func,
                                            input.key, input.high_value, input.rule)
    correct = pd.read_pickle(parent_dir + '/data/bed_in_empty_filtered.pkl')
    print(bed_in_filtered.head())
    print('Correct :')
    print(correct.head())
    pd.testing.assert_frame_equal(bed_in_filtered, correct), 'Failed to pass no calls after num filter'


def test_filter_bed_str_eq():
    '''
        Test that str filter is correct when must equal chr1.
    '''
    input = Input()
    filter_func = input.functions['compare_str']
    bed_in = filter_pon.read_bed(input.bed_file, chrom=None)
    bed_in_filtered = filter_pon.filter_bed(input.bed_in, filter_func,
                                            input.str_key, value='chr1',
                                            rule='eq')
    correct = pd.read_pickle(parent_dir + '/data/bed_in_chr1_filtered.pkl')
    print(bed_in_filtered.head())
    print('Correct :')
    print(correct.head())
    pd.testing.assert_frame_equal(bed_in_filtered, correct), 'Failed to filter for chr1'


def test_filter_bed_str_ne():
    '''
        Test that str filter is correct when must not equal chr1.
    '''
    input = Input()
    filter_func = input.functions['compare_str']
    bed_in = filter_pon.read_bed(input.bed_file, chrom=None)
    bed_in_filtered = filter_pon.filter_bed(input.bed_in, filter_func,
                                            input.str_key, value='chr1',
                                            rule='ne')
    correct = pd.read_pickle(parent_dir + '/data/bed_in_nonchr1_filtered.pkl')
    print(bed_in_filtered.head())
    print('Correct :')
    print(correct.head())
    pd.testing.assert_frame_equal(bed_in_filtered, correct), 'Failed to filter for chr1'


def test_compare_num():
    '''
        Test numbers are being properly compared.
    '''
    print('Comparisons should fail if the expression it true')
    assert not filter_pon.compare_num(observed=1, rule='gt', value=0)
    assert not filter_pon.compare_num(observed=1, rule='eq', value=1)
    assert not filter_pon.compare_num(observed=0, rule='lt', value=1)


def test_compare_num():
    '''
        Test numbers are being properly failed.
    '''
    print('Comparisons should pass if the expression it false')
    assert filter_pon.compare_num(observed=0, rule='gt', value=1)
    assert filter_pon.compare_num(observed=0, rule='eq', value=1)
    assert filter_pon.compare_num(observed=1, rule='lt', value=0)


def test_compare_str():
    '''
        Test numbers are being properly compared.
        '''
    print('Comparisons should fail if the expression it true')
    assert not filter_pon.compare_str(observed='hello', rule='eq', value='hello')
    assert not filter_pon.compare_str(observed='hello', rule='ne', value='bye')


def test_compare_str():
    '''
        Test numbers are being properly failed.
        '''
    print('Comparisons should pass if the expression it false')
    assert filter_pon.compare_str(observed='hello', rule='eq', value='bye')
    assert filter_pon.compare_str(observed='hello', rule='ne', value='hello')


def test_compose_default():
    '''
        Test VCF is filtered as expected
    '''
    input = Input()
    lines = input.read_file(parent_dir + '/data/merged_col_pon.vcf')
    bad_pos = set(['chr1{10146'])
    input.bcf_in.header.filters.add(id='PON',
                                    number=None,
                                    type=None,
                                    description='FAKE')
    for i, record in enumerate(filter_pon.compose(input.bcf_in, bad_pos)):
        print(str(record))
        print(lines[i])
        assert str(record) == lines[i], 'VCF lines do not match'


def test_compose_0():
    '''
        Test VCF is filtered as expected
    '''
    input = Input()
    lines = input.read_file(parent_dir + '/data/merged_col_pon_0.vcf')
    bad_pos = set(['chr1{10146', 'chr20{10129'])
    input.bcf_in.header.filters.add(id='PON',
                                    number=None,
                                    type=None,
                                    description='FAKE')
    for i, record in enumerate(filter_pon.compose(input.bcf_in, bad_pos)):
        print(str(record))
        print(lines[i])
        assert str(record) == lines[i], 'VCF lines do not match'
              
              


