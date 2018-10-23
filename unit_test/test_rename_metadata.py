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

import rename_metadata

class Input(object):
    '''
        Input for tests
    '''
    def __init__(self):
        self.prefix = 'START_'
        self.line = 'chrUn_JTFH01000815v1_decoy	869	.	G	T	.	LowEVS;LowDepth	SOMATIC;QSS=1;TQSS=1;NT=ref;QSS_NT;TQSS_NT=1;SGT=GG->GG;DP=11;MQ=51.40;MQ0=1;ReadPosRankSum=0.00;SNVSB=0.00;SomaticEVS=1.36	GT:DP:FDP:SDP:SUBDP:AU:CU:GU:TU	0/0:1:0:0:0:0,0:0,0:1,4:0,0	0/0:2:0:0:0:0,0:0,0:0,5:2,2\n'


def test_variant_get_info():
    '''
        Test that info dictionary is correct.
    '''
    input = Input()
    from collections import OrderedDict
    reformat = rename_metadata.Variant(input.line, input.prefix)
    correct = OrderedDict([('START_SOMATIC', None),
                           ('START_QSS', '1'),
                           ('START_TQSS', '1'),
                           ('START_NT', 'ref'),
                           ('START_QSS_NT', None),
                           ('START_TQSS_NT', '1'),
                           ('START_SGT', 'GG->GG'),
                           ('START_DP', '11'),
                           ('START_MQ', '51.40'),
                           ('START_MQ0', '1'),
                           ('START_ReadPosRankSum', '0.00'),
                           ('START_SNVSB', '0.00'),
                           ('START_SomaticEVS', '1.36')])
    print(reformat.info_dict)
    assert reformat.info_dict == correct, 'info dictionary does not match expected'


def test_variant_fix_format():
    '''
        Test that format has correct prefixes added.
    '''
    input = Input()
    reformat = rename_metadata.Variant(input.line, input.prefix)
    correct = ['GT', 'START_DP', 'START_FDP', 'START_SDP', 'START_SUBDP', 'START_AU', 'START_CU', 'START_GU', 'START_TU']
    print('format', reformat.format)
    assert reformat.format == correct, 'format names do not match expected'


def test_variant_write():
    '''
        Test that reformatted line is correct.
    '''
    input = Input()
    reformat = rename_metadata.Variant(input.line, input.prefix)
    correct = 'chrUn_JTFH01000815v1_decoy\t869\t.\tG\tT\t.\tLowEVS;LowDepth\tSTART_SOMATIC;START_QSS=1;START_TQSS=1;START_NT=ref;START_QSS_NT;START_TQSS_NT=1;START_SGT=GG->GG;START_DP=11;START_MQ=51.40;START_MQ0=1;START_ReadPosRankSum=0.00;START_SNVSB=0.00;START_SomaticEVS=1.36\tGT:START_DP:START_FDP:START_SDP:START_SUBDP:START_AU:START_CU:START_GU:START_TU\t0/0:1:0:0:0:0,0:0,0:1,4:0,0\t0/0:2:0:0:0:0,0:0,0:0,5:2,2\n'
    print('line', reformat.write())
    assert reformat.write() == correct, 'output vcf line does not match expected'


def test_fixheader_change():
    '''
        Test header changes.
    '''
    input = Input()
    line = '##FORMAT=<ID=F1R2,Number=R,Type=Integer,Description="Count of reads in F1R2 pair orientation supporting each allele">\n'
    new_line = rename_metadata.fix_header(line, input.prefix)
    correct = '##FORMAT=<ID=START_F1R2,Number=R,Type=Integer,Description="Count of reads in F1R2 pair orientation supporting each allele">\n'
    print(new_line)
    assert new_line == correct, 'failed to replace with prefix'


def test_fixheader_skip():
    '''
        Test header only changes for non-GT.
    '''
    input = Input()
    line = '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    new_line = rename_metadata.fix_header(line, input.prefix)
    print(new_line)
    assert new_line == line, 'failed to skip GT'


def test_fixheader_multi():
    '''
        Test header only changes for first ID.
    '''
    input = Input()
    line = '##FORMAT=<ID=F1R2,Number=R,Type=Integer,ID=HELLO,Description="Count of reads in F1R2 pair orientation supporting each allele">\n'
    new_line = rename_metadata.fix_header(line, input.prefix)
    correct = '##FORMAT=<ID=START_F1R2,Number=R,Type=Integer,ID=HELLO,Description="Count of reads in F1R2 pair orientation supporting each allele">\n'
    print(new_line)
    assert new_line == correct, 'failed to replace only first'


def test_fixheader_null():
    '''
        Test header only changes for ID.
    '''
    input = Input()
    import pytest
    import exceptions
    line = '##FORMAT=Number=R,Type=Integer,Description="Count of reads in F1R2 pair orientation supporting each allele">\n'
    with pytest.raises(SystemExit) as pytest_wrapped_e:
        new_line = rename_metadata.fix_header(line, input.prefix)
    print('type', pytest_wrapped_e.type)
    assert pytest_wrapped_e.type == exceptions.SystemExit, 'failed to exit for missing ID'



