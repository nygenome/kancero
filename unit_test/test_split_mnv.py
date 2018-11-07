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

import split_mnv
import pysam


class Input(object):
    '''
        Input for tests
    '''
    def __init__(self):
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

# chr15    89185611    COSN27416224;COSN1181706    GA    G    .    PON    TYPE=DEL;called_by=mutect2;mutect2_DP=267;mutect2_ECNT=1;mutect2_NLOD=16.28;mutect2_N_ART_LOD=-0.3117;mutect2_POP_AF=1e-05;mutect2_P_CONTAM=0;mutect2_P_GERMLINE=-44.18;mutect2_RPA=11,9,10;mutect2_RU=A;mutect2_TLOD=6.72;num_callers=1;CSQ=-|intron_variant|MODIFIER|ABHD2|ENSG00000140526|Transcript|ENST00000352732|protein_coding||7/10|ENST00000352732.9:c.815+106del|||||||rs951262372||1||deletion|HGNC|HGNC:18717|1|P1|A|A|||RLBP1||||10|||||||||0.295|-0.448328|||||rs113210345|1.60379e-03|26188|||||||||||||||||||COSN27416224&COSN1181706;CancerGeneCensus=||||||||||;CosmicResistanceMutation=||    mutect2_GT:mutect2_AD:mutect2_AF:mutect2_F1R2:mutect2_F2R1:mutect2_MBQ:mutect2_MFRL:mutect2_MMQ:mutect2_MPOS:mutect2_SA_MAP_AF:mutect2_SA_POST_PROB:AD:DP:AF:F1R2:F2R1:FWD:REV:PROPER_PAIRED:NOT_PROPER_PAIRED    0/0:65,2:0.099:34,0:31,2:26:240,290:60:9:.:.:84,1:91:0.011:11,0:77,1:24,0:74,1:82,1:2,0    0/0/1:135,7:0.11:62,5:73,2:36:258,321:60:17:0.04,0.03,0.048:0.01,0.006287,0.983:186,7:201:0.0348:26,1:168,7:50,2:159,6:180,7:6,0


def test_determine_anchor_base():
    '''
        Check what start pos is.
    '''
    input = Input()
    record = input.bcf_in.next()
    start_pos = split_mnv.determine_anchor_base(record)
    assert start_pos == 1, 'failed to see anchor base'


def test_determine_anchor_base():
    '''
        Check what start pos is.
        '''
    input = Input()
    record = input.bcf_in.next()
    record.ref = 'ACT'
    start_pos = split_mnv.determine_anchor_base(record)
    assert start_pos == 0, 'Saw non-anchor base as anchor'


def test_get_type():
    '''
        Check what start pos is.  GA    G
    '''
    input = Input()
    record = input.bcf_in.next()
    record.ref = 'T'
    start_pos = split_mnv.get_type(record)
    assert start_pos == 'SNV', 'failed to type SNV'
    

def test_get_type_ins():
    '''
        Check what start pos is.  GA    G
    '''
    input = Input()
    record = input.bcf_in.next()
    record.ref = 'T'
    record.alts = ('TCGAA',)
    print(record.alts)
    start_pos = split_mnv.get_type(record)
    assert start_pos == 'INS', 'failed to type INS'

def test_get_type_multi():
    '''
        Check what start pos is.  GA    G
        '''
    input = Input()
    record = input.bcf_in.next()
    record.ref = 'T'
    record.alts = ('TCGAA','CCG')
    print(record.alts)
    start_pos = split_mnv.get_type(record)
    assert start_pos == 'MULTI', 'failed to type MULTI'


def test_get_type_del():
    '''
        Check what start pos is.  GA    G
        '''
    input = Input()
    record = input.bcf_in.next()
    record.ref = 'TCGAA'
    record.alts = ('T',)
    print(record.alts)
    start_pos = split_mnv.get_type(record)
    assert start_pos == 'DEL', 'failed to type DEL'


