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

import merge_columns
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
        self.normal = 'CA-0103N-D-W'
        self.tumor = 'CA-0103T-D-W'
        self.vcf_file = parent_dir + '/data/multi_col.vcf'
        self.bcf_in = pysam.VariantFile(self.vcf_file)
        self.samples = ['strelka2_CA-0103N-D-W', 'strelka2_CA-0103T-D-W', '2:strelka2_CA-0103N-D-W', '2:strelka2_CA-0103T-D-W', 'mutect2_CA-0103N-D-W', 'mutect2_CA-0103T-D-W', 'svaba_CA-0103N-D-W', 'svaba_CA-0103T-D-W', 'lancet_CA-0103N-D-W', 'lancet_CA-0103T-D-W', 'manta_CA-0103N-D-W', 'manta_CA-0103T-D-W', '2:lancet_CA-0103N-D-W', '2:lancet_CA-0103T-D-W']

    
    def read_file(self, file, bad_start='#'):
        '''
            Convert file to list of lines.
        '''
        with open(file, 'r') as f:
            lines = [line for line in f if not line.startswith(bad_start)]
        return lines


    def tear_down():
        pass

def test_naming():
    '''
        Test that naming gets tumor and normal
    '''
    input = Input()
    names = merge_columns.Naming(input.samples, input.tumor, input.normal)
    assert names.normal == 'CA-0103N-D-W', 'failed to get normal name'
    assert names.tumor == 'CA-0103T-D-W', 'failed to get tumor name'


def test_variant():
    '''
        Check that variant is loaded and forms a format field.
    '''
    input = Input()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    assert out.format == 'strelka2_DP:strelka2_DP2:strelka2_TAR:strelka2_TIR:strelka2_TOR:strelka2_DP50:strelka2_FDP50:strelka2_SUBDP50:strelka2_BCN50'


def test_variant_samples():
    '''
        Check that called variant is loaded found.
    '''
    input = Input()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    print(out.final_normal_samples)
    assert ['strelka2_CA-0103N-D-W'] == out.final_normal_samples, 'Failed to report strelka is the only tool that found this variant'
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    print(out.final_normal_samples)
    assert ['mutect2_CA-0103N-D-W'] == out.final_normal_samples, 'Failed to report mutect is the only tool that found this variant'


def test_uniqify_gt():
    '''
        Test that only GT is uniqified
    '''
    input = Input()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    assert 'strelka2_GT' == out.uniqify_gt('GT', 'strelka2_CA-0103T-D-W'), 'fail to add tool'
    assert 'fake' == out.uniqify_gt('fake', 'strelka2_CA-0103T-D-W'), 'added tool'


def test_find_keys():
    input = Input()
    record = input.bcf_in.next()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    print(out.find_keys(record, 'mutect2_CA-0103T-D-W'))
    correct = ['mutect2_GT', 'mutect2_AD', 'mutect2_AF', 'mutect2_F1R2', 'mutect2_F2R1', 'mutect2_MBQ', 'mutect2_MFRL', 'mutect2_MMQ', 'mutect2_MPOS', 'mutect2_SA_MAP_AF', 'mutect2_SA_POST_PROB']
    assert correct == out.find_keys(record, 'mutect2_CA-0103T-D-W'), 'failed to add tool to mutect2 GT'


def test_find_tools():
    '''
        Tested by test_variant_samples()
    '''
    pass


def test_get_uniq_keys():
    '''
        Test that only uniq keys are returned
    '''
    input = Input()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    print(out.get_uniq_keys())
    correct = ['strelka2_DP', 'strelka2_DP2', 'strelka2_TAR', 'strelka2_TIR', 'strelka2_TOR', 'strelka2_DP50', 'strelka2_FDP50', 'strelka2_SUBDP50', 'strelka2_BCN50']
    assert  out.get_uniq_keys() == correct, 'failed to find uniq keys with values'
    record.samples['strelka2_CA-0103T-D-W']['mutect2_MMQ'] = 0
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    print(out.get_uniq_keys())
    correct += ['mutect2_MMQ']
    assert out.get_uniq_keys() == correct, 'failed to find uniq keys with values'


def test_reduce_samples():
    '''
        Test that format is reduced by the non-empty fields
    '''
    input = Input()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    # strelka2
    print(str(record.samples['strelka2_CA-0103T-D-W']))
    print(out.final_tumor_samples)
    print(out.reduce_samples(['strelka2_CA-0103T-D-W']))
    print(out.reduce_samples(['mutect2_CA-0103T-D-W']))
    assert '36:36:34,46:4,4:1,6:34.6899986267:1.28999996185:0.0:0.0299999993294' == out.reduce_samples(['strelka2_CA-0103T-D-W']), 'failed to reduce strelka2 output'
    assert '' == out.reduce_samples(['mutect2_CA-0103T-D-W']), 'failed to reduce strelka2 output'
    # mutect2
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    print(out.final_tumor_samples)
    print(out.reduce_samples(out.final_tumor_samples))
    print(out.reduce_samples(['strelka2_CA-0103T-D-W']))
    print(out.reduce_samples(['mutect2_CA-0103T-D-W']))
    assert '' == out.reduce_samples(['strelka2_CA-0103T-D-W']), 'failed to reduce mutect2 output'
    assert '0/1:22,3:0.135000005364:14,3:8,0:31:397,438:32:55:0.0,0.120999999344,0.119999997318:0.24699999392,0.00472899992019,0.749000012875' == out.reduce_samples(['mutect2_CA-0103T-D-W']), 'failed to reduce mutect2 output'


def test_deuniqify_gt():
    '''
        Check that tool name is removed
    '''
    input = Input()
    record = input.bcf_in.next()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    sample_name = 'mutect2_CA-0103T-D-W'
    print(out.deuniqify_gt('kgevdkved_GT', sample_name))
    # not in header FORMAT keys and ends in GT!
    assert 'GT' == out.deuniqify_gt('kgevdkved_GT', sample_name), 'should be converted to GT'
    # not in header FORMAT keys and ends in GT!
    assert 'GT' == out.deuniqify_gt('mutect2_GT', sample_name), 'should be converted to GT'
    assert 'FAKE' == out.deuniqify_gt('FAKE', sample_name), 'should not change'
    # in header FORMAT keys and doesn't end in GT
    assert 'mutect2_SA_POST_PROB' == out.deuniqify_gt('mutect2_SA_POST_PROB', sample_name) , 'should not change'
    # ends in GT but already in header FORMAT
    record.samples['mutect2_CA-0103T-D-W']['mutect2_PGT'] = '0/1'
    assert 'mutect2_PGT' == out.deuniqify_gt('mutect2_PGT', sample_name) , 'should not change'

def test_not_empty_numbers_false():
    '''
        Confirm can find all empty fields.
    '''
    input = Input()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    sample_name = 'mutect2_CA-0103T-D-W' # empty in the first line
    format_keys = record.samples[sample_name].keys()
    print(format_keys)
    # number
    value = record.samples['mutect2_CA-0103T-D-W']['strelka2_DP']
    print(value, 'strelka2_DP')
    assert not out.not_empty(value, 'strelka2_DP')
    # float
    value = record.samples['mutect2_CA-0103T-D-W']['strelka2_DP50']
    print(value, 'strelka2_DP50')
    assert not out.not_empty(value, 'strelka2_DP50')


def test_not_empty_strings_false():
    '''
        Confirm can find all empty fields.
    '''
    input = Input()
    record = input.bcf_in.next()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    sample_name = 'strelka2_CA-0103T-D-W' # empty in the second line
    format_keys = record.samples[sample_name].keys()
    print(format_keys)
    # string
    value = record.samples['strelka2_CA-0103T-D-W']['GT']
    print(value, 'GT')
    assert not out.not_empty(value, 'GT')


def test_not_empty_strings():
    '''
        Confirm can find all not empty fields.
    '''
    input = Input()
    record = input.bcf_in.next()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    sample_name = 'mutect2_CA-0103T-D-W' # empty in the second line
    format_keys = record.samples[sample_name].keys()
    print(format_keys)
    # string
    value = record.samples['mutect2_CA-0103T-D-W']['GT']
    print(value, 'GT')
    assert out.not_empty(value, 'GT')

def test_not_empty_numbers():
    '''
        Confirm can find all not empty fields.
        '''
    input = Input()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    sample_name = 'strelka2_CA-0103T-D-W' # empty in the first line
    format_keys = record.samples[sample_name].keys()
    print(format_keys)
    # number
    value = record.samples['strelka2_CA-0103T-D-W']['strelka2_DP']
    print(value, 'strelka2_DP')
    assert out.not_empty(value, 'strelka2_DP')
    # float
    value = record.samples['strelka2_CA-0103T-D-W']['strelka2_DP50']
    print(value, 'strelka2_DP50')
    assert out.not_empty(value, 'strelka2_DP50')


def test_replace_empty_num():
    '''
        Confirm replace empty fields with ".".
    '''
    input = Input()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    sample_name = 'mutect2_CA-0103T-D-W' # empty in the first line
    format_keys = record.samples[sample_name].keys()
    print(format_keys)
    # number
    value = record.samples['mutect2_CA-0103T-D-W']['strelka2_DP']
    print(value, 'strelka2_DP', out.replace_empty(value, 'strelka2_DP'))
    assert '.' == out.replace_empty(value, 'strelka2_DP')
    # float
    value = record.samples['mutect2_CA-0103T-D-W']['strelka2_DP50']
    print(value, 'strelka2_DP50', out.replace_empty(value, 'strelka2_DP50'))
    assert '.' ==  out.replace_empty(value, 'strelka2_DP50')


def test_replace_empty_strings():
    '''
        Confirm can find all not empty fields.
        '''
    input = Input()
    record = input.bcf_in.next()
    record = input.bcf_in.next()
    out = merge_columns.Variant(record, input.samples, input.tumor, input.normal)
    sample_name = 'strelka2_CA-0103T-D-W' # empty in the second line
    format_keys = record.samples[sample_name].keys()
    print(format_keys)
    # string
    value = record.samples['strelka2_CA-0103T-D-W']['GT']
    print(value, 'GT', out.replace_empty(value, 'GT'))
    assert './.' == out.replace_empty(value, 'GT')
