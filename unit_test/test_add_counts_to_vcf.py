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

import add_vcf_counts_to_vcf
import pysam
import itertools



class Input(object):
    '''
        Input for tests
    '''
    def __init__(self):
        self.vcf_file = parent_dir + '/data/count.vcf'
        self.long_vcf_file = parent_dir + '/data/vep.vcf'
        self.normal = 'CA-0103N-D-E'
        self.tumor = 'CA-0103T-D-E'
        self.normal_bam = '/gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh38_Exome/Sample_CA-0103N-D-E/compbio/analysis/CA-0103N-D-E.final.bam'
        self.tumor_bam = '/gpfs/commons/groups/compbio/jshelton/preprocess/Project_somatic_GRCh38_Exome/Sample_CA-0103T-D-E/compbio/analysis/CA-0103T-D-E.final.bam'

    
    def read_file(self, file, bad_start='#'):
        '''
            Convert file to list of lines.
        '''
        with open(file, 'r') as f:
            lines = [line for line in f if not line.startswith(bad_start)]
        return lines


    def tear_down():
        pass


def test_add_new_header_field():
    '''
        Test adding meta data lines.
    '''
    KEY = 'FAKE'
    VALUE = 'VALUE'
    add_vcf_counts_to_vcf.add_new_header_field(KEY, VALUE)
    print(add_vcf_counts_to_vcf.header)
    print(add_vcf_counts_to_vcf.header[KEY])
    assert add_vcf_counts_to_vcf.header[KEY] == '##FAKE=VALUE\n'


def test_compute_vaf():
    '''
        Compute VAF from AD alt count and DP.
    '''
    alt_count = 3
    dp = 182
    vaf = add_vcf_counts_to_vcf.compute_vaf(alt_count, dp)
    print(vaf)
    assert vaf == 0.0165, 'failed to calc VAF'


def test_compute_vaf_zero_div():
    '''
        Compute VAF from AD alt count and DP. Avoid ZeroDivisionError
    '''
    alt_count = 0
    dp = 0
    vaf = add_vcf_counts_to_vcf.compute_vaf(alt_count, dp)
    print(vaf)
    assert vaf == 0, 'failed to calc VAF'


def test_compute_vaf_greater():
    '''
        Compute VAF from AD alt count and DP. Convert string
        and error out when
    '''
    alt_count = '176'
    dp = 45
    try:
        vaf = add_vcf_counts_to_vcf.compute_vaf(alt_count, dp)
        assert False, 'failed to give ValueError because alt_count 176 is greater than depth 45'
    except ValueError:
        assert True, 'Successful'

def test_is_complex():
    '''
        Test filters for complex var
    '''
    ref = 'ACCCCTTG'
    alt = 'TAGG'
    assert add_vcf_counts_to_vcf.is_complex(ref, alt), 'failed to filter complex variant'
    ref = 'ATAGG'
    alt = 'A'
    assert not add_vcf_counts_to_vcf.is_complex(ref, alt), 'failed to skip indel with anchor base'
    ref = 'T'
    alt = 'A'
    assert not add_vcf_counts_to_vcf.is_complex(ref, alt), 'failed to skip SNV'


def test_is_too_long():
    '''
        Test filters for long INDELs
    '''
    ref = 'A'
    alt = 'A' * 20
    MAX_INDEL_LEN = 10
    assert add_vcf_counts_to_vcf.is_too_long(ref, alt, MAX_INDEL_LEN), 'failed to filter long INDEL'
    MAX_INDEL_LEN = 21
    assert not add_vcf_counts_to_vcf.is_too_long(ref, alt, MAX_INDEL_LEN), 'failed to skip short enough INDEL'


def test_read_pileup_return_count():
    '''
        Get annotations for VCF line.
    '''
    input = Input()
    bcf_in = pysam.VariantFile(input.vcf_file)
    record = bcf_in.next()
    print(record.pos)
    if not os.path.isfile(input.normal_bam):
        '''
            Skip tests if on a different cluster
        '''
        print('warning can not find bam')
        return True
    NormalSamFile = pysam.AlignmentFile(input.normal_bam, "rb")
    (AD, DP, AF, F1R2, F2R1, FWD, REV, PROPER_PAIRED,NOT_PROPER_PAIRED) =  add_vcf_counts_to_vcf.read_pileup_return_count(NormalSamFile,
                                                                                                                          record.chrom,
                                                                                                                          record.pos,
                                                                                                                          record.ref, ','.join(record.alts),
                                                                                                                          MIN_MQ=10, MIN_BQ=10,
                                                                                                                          testing=True)
    normal_correct = ['73,1', '114', '0.0088', '27,0', '46,1', '46,0', '27,1', '73,1', '0,0'] # without is_del reads
#    normal_correct = ['74,1', '118', '0.0085', '27,0', '47,1', '46,0', '28,1', '74,1', '0,0']
    normal_result = [AD, DP, AF, F1R2, F2R1, FWD, REV,
                     PROPER_PAIRED,NOT_PROPER_PAIRED]
    print(normal_result)
    assert normal_correct == normal_result, 'failed to match normal'
    TumorSamFile = pysam.AlignmentFile(input.tumor_bam, "rb")
    (AD, DP, AF, F1R2, F2R1, FWD, REV, PROPER_PAIRED,NOT_PROPER_PAIRED) =  add_vcf_counts_to_vcf.read_pileup_return_count(TumorSamFile,
                                                                                                                          record.chrom,
                                                                                                                          record.pos,
                                                                                                                          record.ref, ','.join(record.alts),
                                                                                                                          MIN_MQ=10, MIN_BQ=10,
                                                                                                                          testing=True)
    tumor_correct = ['119,12', '227', '0.0529', '37,2', '83,10', '57,4', '64,8', '119,12', '0,0']
#    tumor_correct = ['121,12', '231', '0.0519', '39,2',
#                     '83,10', '59,4', '64,8', '121,12', '0,0']
    tumor_result = [AD, DP, AF, F1R2, F2R1, FWD, REV,
                     PROPER_PAIRED,NOT_PROPER_PAIRED]
    print(tumor_result)
    assert tumor_correct == tumor_result, 'failed to match tumor'


def test_read_pileup_return_count_del():
    '''
        Get annotations for VCF line.
    '''
    input = Input()
    bcf_in = pysam.VariantFile(input.long_vcf_file)
    while True:
        record = bcf_in.next()
        print(record.pos)
        if record.pos == 89185611:
            break
    if not os.path.isfile(input.normal_bam):
        '''
            Skip tests if on a different cluster
        '''
        print('warning can not find bam')
        return True
    NormalSamFile = pysam.AlignmentFile(input.normal_bam, "rb")
    (AD, DP, AF, F1R2, F2R1, FWD, REV, PROPER_PAIRED,NOT_PROPER_PAIRED) =  add_vcf_counts_to_vcf.read_pileup_return_count(NormalSamFile,
                                                                                                                          record.chrom,
                                                                                                                          record.pos,
                                                                                                                          record.ref, ','.join(record.alts),
                                                                                                                          MIN_MQ=10, MIN_BQ=10,
                                                                                                                          testing=True)
    # correct when is_del is skipped
    normal_correct = ['76,1', '79', '0.0127', '11,0', '66,1', '23,0', '54,1', '76,1', '0,0']
#    normal_correct = ['80,1', '83', '0.012', '11,0', '70,1', '23,0', '58,1', '80,1', '0,0']
    normal_result = [AD, DP, AF, F1R2, F2R1, FWD, REV,
                     PROPER_PAIRED,NOT_PROPER_PAIRED]
    print('normal_result', normal_result)
    assert normal_correct == normal_result, 'failed to match normal'
    TumorSamFile = pysam.AlignmentFile(input.tumor_bam, "rb")
    (AD, DP, AF, F1R2, F2R1, FWD, REV, PROPER_PAIRED,NOT_PROPER_PAIRED) =  add_vcf_counts_to_vcf.read_pileup_return_count(TumorSamFile,
                                                                                                                          record.chrom,
                                                                                                                          record.pos,
                                                                                                                          record.ref, ','.join(record.alts),
                                                                                                                          MIN_MQ=10, MIN_BQ=10,
                                                                                                                          testing=True)
    tumor_correct = ['168,7', '181', '0.0387', '26,1', '142,6', '49,2', '119,5', '168,7', '0,0']
#    tumor_correct = ['170,7', '184', '0.038', '26,1', '144,6', '49,2',
#                     '121,5', '170,7', '0,0']
    tumor_result = [AD, DP, AF, F1R2, F2R1, FWD, REV,
                     PROPER_PAIRED,NOT_PROPER_PAIRED]
    print('tumor_result', tumor_result)
    assert tumor_correct == tumor_result, 'failed to match tumor'

