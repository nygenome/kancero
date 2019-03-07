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

import add_civic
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
        self.csq_columns = self.bcf_in.header.info['CSQ'].description.split()[-1].split('|')
        self.ENST00000389048_7 = 'GGGGGCGGCAGCGGTGGTAGCAGCTGGTACCTCCCGCCGCCTCTGTTCGGAGGGTCGCGGGGCACCGAGGTGCTTTCCGGCCGCCCTCTGGTCGGCCACCCAAAGCCGCGGGCGCTGATGATGGGTGAGGAGGGGGCGGCAAGATTTCGGGCGCCCCTGCCCTGAACGCCCTCAGCTGCTGCCGCCGGGGCCGCTCCAGTGCCTGCGAACTCTGAGGAGCCGAGGCGCCGGTGAGAGCAAGGACGCTGCAAACTTGCGCAGCGCGGGGGCTGGGATTCACGCCCAGAAGTTCAGCAGGCAGACAGTCCGAAGCCTTCCCGCAGCGGAGAGATAGCTTGAGGGTGCGCAAGACGGCAGCCTCCGCCCTCGGTTCCCGCCCAGACCGGGCAGAAGAGCTTGGAGGAGCCAAAAGGAACGCAAAAGGCGGCCAGGACAGCGTGCAGCAGCTGGGAGCCGCCGTTCTCAGCCTTAAAAGTTGCAGAGATTGGAGGCTGCCCCGAGAGGGGACAGACCCCAGCTCCGACTGCGGGGGGCAGGAGAGGACGGTACCCAACTGCCACCTCCCTTCAACCATAGTAGTTCCTCTGTACCGAGCGCAGCGAGCTACAGACGGGGGCGCGGCACTCGGCGCGGAGAGCGGGAGGCTCAAGGTCCCAGCCAGTGAGCCCAGTGTGCTTGAGTGTCTCTGGACTCGCCCCTGAGCTTCCAGGTCTGTTTCATTTAGACTCCTGCTCGCCTCCGTGCAGTTGGGGGAAAGCAAGAGACTTGCGCGCACGCACAGTCCTCTGGAGATCAGGTGGAAGGAGCCGCTGGGTACCAAGGACTGTTCAGAGCCTCTTCCCATCTCGGGGAGAGCGAAGGGTGAGGCTGGGCCCGGAGAGCAGTGTAAACGGCCTCCTCCGGCGGGATGGGAGCCATCGGGCTCCTGTGGCTCCTGCCGCTGCTGCTTTCCACGGCAGCTGTGGGCTCCGGGATGGGGACCGGCCAGCGCGCGGGCTCCCCAGCTGCGGGGCCGCCGCTGCAGCCCCGGGAGCCACTCAGCTACTCGCGCCTGCAGAGGAAGAGTCTGGCAGTTGACTTCGTGGTGCCCTCGCTCTTCCGTGTCTACGCCCGGGACCTACTGCTGCCACCATCCTCCTCGGAGCTGAAGGCTGGCAGGCCCGAGGCCCGCGGCTCGCTAGCTCTGGACTGCGCCCCGCTGCTCAGGTTGCTGGGGCCGGCGCCGGGGGTCTCCTGGACCGCCGGTTCACCAGCCCCGGCAGAGGCCCGGACGCTGTCCAGGGTGCTGAAGGGCGGCTCCGTGCGCAAGCTCCGGCGTGCCAAGCAGTTGGTGCTGGAGCTGGGCGAGGAGGCGATCTTGGAGGGTTGCGTCGGGCCCCCCGGGGAGGCGGCTGTGGGGCTGCTCCAGTTCAATCTCAGCGAGCTGTTCAGTTGGTGGATTCGCCAAGGCGAAGGGCGACTGAGGATCCGCCTGATGCCCGAGAAGAAGGCGTCGGAAGTGGGCAGAGAGGGAAGGCTGTCCGCGGCAATTCGCGCCTCCCAGCCCCGCCTTCTCTTCCAGATCTTCGGGACTGGTCATAGCTCCTTGGAATCACCAACAAACATGCCTTCTCCTTCTCCTGATTATTTTACATGGAATCTCACCTGGATAATGAAAGACTCCTTCCCTTTCCTGTCTCATCGCAGCCGATATGGTCTGGAGTGCAGCTTTGACTTCCCCTGTGAGCTGGAGTATTCCCCTCCACTGCATGACCTCAGGAACCAGAGCTGGTCCTGGCGCCGCATCCCCTCCGAGGAGGCCTCCCAGATGGACTTGCTGGATGGGCCTGGGGCAGAGCGTTCTAAGGAGATGCCCAGAGGCTCCTTTCTCCTTCTCAACACCTCAGCTGACTCCAAGCACACCATCCTGAGTCCGTGGATGAGGAGCAGCAGTGAGCACTGCACACTGGCCGTCTCGGTGCACAGGCACCTGCAGCCCTCTGGAAGGTACATTGCCCAGCTGCTGCCCCACAACGAGGCTGCAAGAGAGATCCTCCTGATGCCCACTCCAGGGAAGCATGGTTGGACAGTGCTCCAGGGAAGAATCGGGCGTCCAGACAACCCATTTCGAGTGGCCCTGGAATACATCTCCAGTGGAAACCGCAGCTTGTCTGCAGTGGACTTCTTTGCCCTGAAGAACTGCAGTGAAGGAACATCCCCAGGCTCCAAGATGGCCCTGCAGAGCTCCTTCACTTGTTGGAATGGGACAGTCCTCCAGCTTGGGCAGGCCTGTGACTTCCACCAGGACTGTGCCCAGGGAGAAGATGAGAGCCAGATGTGCCGGAAACTGCCTGTGGGTTTTTACTGCAACTTTGAAGATGGCTTCTGTGGCTGGACCCAAGGCACACTGTCACCCCACACTCCTCAATGGCAGGTCAGGACCCTAAAGGATGCCCGGTTCCAGGACCACCAAGACCATGCTCTATTGCTCAGTACCACTGATGTCCCCGCTTCTGAAAGTGCTACAGTGACCAGTGCTACGTTTCCTGCACCGATCAAGAGCTCTCCATGTGAGCTCCGAATGTCCTGGCTCATTCGTGGAGTCTTGAGGGGAAACGTGTCCTTGGTGCTAGTGGAGAACAAAACCGGGAAGGAGCAAGGCAGGATGGTCTGGCATGTCGCCGCCTATGAAGGCTTGAGCCTGTGGCAGTGGATGGTGTTGCCTCTCCTCGATGTGTCTGACAGGTTCTGGCTGCAGATGGTCGCATGGTGGGGACAAGGATCCAGAGCCATCGTGGCTTTTGACAATATCTCCATCAGCCTGGACTGCTACCTCACCATTAGCGGAGAGGACAAGATCCTGCAGAATACAGCACCCAAATCAAGAAACCTGTTTGAGAGAAACCCAAACAAGGAGCTGAAACCCGGGGAAAATTCACCAAGACAGACCCCCATCTTTGACCCTACAGTTCATTGGCTGTTCACCACATGTGGGGCCAGCGGGCCCCATGGCCCCACCCAGGCACAGTGCAACAACGCCTACCAGAACTCCAACCTGAGCGTGGAGGTGGGGAGCGAGGGCCCCCTGAAAGGCATCCAGATCTGGAAGGTGCCAGCCACCGACACCTACAGCATCTCGGGCTACGGAGCTGCTGGCGGGAAAGGCGGGAAGAACACCATGATGCGGTCCCACGGCGTGTCTGTGCTGGGCATCTTCAACCTGGAGAAGGATGACATGCTGTACATCCTGGTTGGGCAGCAGGGAGAGGACGCCTGCCCCAGTACAAACCAGTTAATCCAGAAAGTCTGCATTGGAGAGAACAATGTGATAGAAGAAGAAATCCGTGTGAACAGAAGCGTGCATGAGTGGGCAGGAGGCGGAGGAGGAGGGGGTGGAGCCACCTACGTATTTAAGATGAAGGATGGAGTGCCGGTGCCCCTGATCATTGCAGCCGGAGGTGGTGGCAGGGCCTACGGGGCCAAGACAGACACGTTCCACCCAGAGAGACTGGAGAATAACTCCTCGGTTCTAGGGCTAAACGGCAATTCCGGAGCCGCAGGTGGTGGAGGTGGCTGGAATGATAACACTTCCTTGCTCTGGGCCGGAAAATCTTTGCAGGAGGGTGCCACCGGAGGACATTCCTGCCCCCAGGCCATGAAGAAGTGGGGGTGGGAGACAAGAGGGGGTTTCGGAGGGGGTGGAGGGGGGTGCTCCTCAGGTGGAGGAGGCGGAGGATATATAGGCGGCAATGCAGCCTCAAACAATGACCCCGAAATGGATGGGGAAGATGGGGTTTCCTTCATCAGTCCACTGGGCATCCTGTACACCCCAGCTTTAAAAGTGATGGAAGGCCACGGGGAAGTGAATATTAAGCATTATCTAAACTGCAGTCACTGTGAGGTAGACGAATGTCACATGGACCCTGAAAGCCACAAGGTCATCTGCTTCTGTGACCACGGGACGGTGCTGGCTGAGGATGGCGTCTCCTGCATTGTGTCACCCACCCCGGAGCCACACCTGCCACTCTCGCTGATCCTCTCTGTGGTGACCTCTGCCCTCGTGGCCGCCCTGGTCCTGGCTTTCTCCGGCATCATGATTGTGTACCGCCGGAAGCACCAGGAGCTGCAAGCCATGCAGATGGAGCTGCAGAGCCCTGAGTACAAGCTGAGCAAGCTCCGCACCTCGACCATCATGACCGACTACAACCCCAACTACTGCTTTGCTGGCAAGACCTCCTCCATCAGTGACCTGAAGGAGGTGCCGCGGAAAAACATCACCCTCATTCGGGGTCTGGGCCATGGCGCCTTTGGGGAGGTGTATGAAGGCCAGGTGTCCGGAATGCCCAACGACCCAAGCCCCCTGCAAGTGGCTGTGAAGACGCTGCCTGAAGTGTGCTCTGAACAGGACGAACTGGATTTCCTCATGGAAGCCCTGATCATCAGCAAATTCAACCACCAGAACATTGTTCGCTGCATTGGGGTGAGCCTGCAATCCCTGCCCCGGTTCATCCTGCTGGAGCTCATGGCGGGGGGAGACCTCAAGTCCTTCCTCCGAGAGACCCGCCCTCGCCCGAGCCAGCCCTCCTCCCTGGCCATGCTGGACCTTCTGCACGTGGCTCGGGACATTGCCTGTGGCTGTCAGTATTTGGAGGAAAACCACTTCATCCACCGAGACATTGCTGCCAGAAACTGCCTCTTGACCTGTCCAGGCCCTGGAAGAGTGGCCAAGATTGGAGACTTCGGGATGGCCCGAGACATCTACAGGGCGAGCTACTATAGAAAGGGAGGCTGTGCCATGCTGCCAGTTAAGTGGATGCCCCCAGAGGCCTTCATGGAAGGAATATTCACTTCTAAAACAGACACATGGTCCTTTGGAGTGCTGCTATGGGAAATCTTTTCTCTTGGATATATGCCATACCCCAGCAAAAGCAACCAGGAAGTTCTGGAGTTTGTCACCAGTGGAGGCCGGATGGACCCACCCAAGAACTGCCCTGGGCCTGTATACCGGATAATGACTCAGTGCTGGCAACATCAGCCTGAAGACAGGCCCAACTTTGCCATCATTTTGGAGAGGATTGAATACTGCACCCAGGACCCGGATGTAATCAACACCGCTTTGCCGATAGAATATGGTCCACTTGTGGAAGAGGAAGAGAAAGTGCCTGTGAGGCCCAAGGACCCTGAGGGGGTTCCTCCTCTCCTGGTCTCTCAACAGGCAAAACGGGAGGAGGAGCGCAGCCCAGCTGCCCCACCACCTCTGCCTACCACCTCCTCTGGCAAGGCTGCAAAGAAACCCACAGCTGCAGAGATCTCTGTTCGAGTCCCTAGAGGGCCGGCCGTGGAAGGGGGACACGTGAATATGGCATTCTCTCAGTCCAACCCTCCTTCGGAGTTGCACAAGGTCCACGGATCCAGAAACAAGCCCACCAGCTTGTGGAACCCAACGTACGGCTCCTGGTTTACAGAGAAACCCACCAAAAAGAATAATCCTATAGCAAAGAAGGAGCCACACGACAGGGGTAACCTGGGGCTGGAGGGAAGCTGTACTGTCCCACCTAACGTTGCAACTGGGAGACTTCCGGGGGCCTCACTGCTCCTAGAGCCCTCTTCGCTGACTGCCAATATGAAGGAGGTACCTCTGTTCAGGCTACGTCACTTCCCTTGTGGGAATGTCAATTACGGCTACCAGCAACAGGGCTTGCCCTTAGAAGCCGCTACTGCCCCTGGAGCTGGTCATTACGAGGATACCATTCTGAAAAGCAAGAATAGCATGAACCAGCCTGGGCCCTGAGCTCGGTCGCACACTCACTTCTCTTCCTTGGGATCCCTAAGACCGTGGAGGAGAGAGAGGCAATGGCTCCTTCACAAACCAGAGACCAAATGTCACGTTTTGTTTTGTGCCAACCTATTTTGAAGTACCACCAAAAAAGCTGTATTTTGAAAATGCTTTAGAAAGGTTTTGAGCATGGGTTCATCCTATTCTTTCGAAAGAAGAAAATATCATAAAAATGAGTGATAAATACAAGGCCCAGATGTGGTTGCATAAGGTTTTTATGCATGTTTGTTGTATACTTCCTTATGCTTCTTTCAAATTGTGTGTGCTCTGCTTCAATGTAGTCAGAATTAGCTGCTTCTATGTTTCATAGTTGGGGTCATAGATGTTTCCTTGCCTTGTTGATGTGGACATGAGCCATTTGAGGGGAGAGGGAACGGAAATAAAGGAGTTATTTGTAATGACTAA'

    
    def read_file(self, file, bad_start='#'):
        '''
            Convert file to list of lines.
        '''
        with open(file, 'r') as f:
            lines = [line for line in f if not line.startswith(bad_start)]
        return lines


    def tear_down():
        pass


def test_lengthen_AA():
    '''
        Convert from short protein names.
        '''
    input = Input()
    part = 'p.V569_Y578del'
    new = add_civic.Transcripts.lengthen_AA(part)
    print(new)
    assert new == 'p.Val569_Tyr578del', 'failed to lengthen protein code'


def test_lengthen_AA_many():
    '''
        Convert from short protein names.
        '''
    input = Input()
    part = 'p.K818_D820>N'
    new = add_civic.Transcripts.lengthen_AA(part)
    print(new)
    assert new == 'p.Lys818_Asp820>Asn', 'failed to lengthen protein code'


def test_lengthen_AA_fail():
    '''
        Convert from short protein names.
        '''
    input = Input()
    part = 'p.?fs'
    new = add_civic.Transcripts.lengthen_AA(part)
    print(new)
    assert new == part, 'failed to keep protein code same'


def test_ensembl_gene_id_entrez_id():
    '''
        Get entrez_id from ensemble transcript ID.
    '''
    input = Input()
    entrez_id = add_civic.ensembl_gene_id_entrez_id(input.ensembl_gene_id)
    print(entrez_id)
    assert entrez_id == '238', 'failed to get entrez_id'


def test_variants():
    '''
        Get sequence from ensemble transcript ID.
    '''
    input = Input()
    entrez_id = add_civic.ensembl_gene_id_entrez_id(input.ensembl_gene_id)
    gene = add_civic.Civic_gene(entrez_id)
    print(gene.civic_gene_id)
    print(gene.variants)
    correct = [307, 1275, 588, 1553, 514, 1492, 1683, 6, 1493, 528,
               1661, 550, 512, 5, 172, 170, 520, 501, 503, 9, 1295,
               839, 589, 1505, 8, 2218, 552, 171, 527, 308, 7, 549,
               2220, 1556, 1554, 500, 499, 551, 352, 513, 2635, 608, 173]
    assert gene.variants == correct, 'missed variants'
    assert gene.civic_gene_id == 1, 'missed variants'


def test_ensemble_lookup():
    input = Input()
    sequence = add_civic.Transcripts.query_ensembl(input.ensembl_transcript_id, input.VEP_version, type='cdna')
    assert input.ENST00000389048_7 == sequence, 'failed to lookup sequence'


def test_ensemble_lookup_37():
    input = Input()
    sequence = add_civic.Transcripts.query_ensembl('ENST00000389048.3', 'GRCh37', type='cdna')
    assert input.ENST00000389048_7 == sequence, 'failed to lookup sequence'


def test_ensemble_lookup_protein():
    input = Input()
    sequence = add_civic.Transcripts.query_ensembl('NP_004295.2', 'GRCh37', type='protein')
    print(sequence)
    assert sequence == False, 'failed to lookup sequence'


def test_get_civic_variant_id():
    '''
        Possible future feature after they switch to GRCh38
    '''
    chrom = 'chr2'
    hgvs_g = 'g.29432682C>G'
    civic_variant_id = add_civic.Civic_variant.get_civic_variant_id(chrom, hgvs_g)
    print(civic_variant_id)
    assert civic_variant_id == 308, 'failed to lookup civic variant id'

#NP_004295.2:p.Phe1245Cys
#    ENST00000389048.7

def test_in_civic():
    '''
        Test that you can get an existing variant.
        '''
    input = Input()
    var, match_strength = add_civic.in_civic(vep_hgvs_expressions=input.vep_hgvs_expressions,
                                             ensembl_gene_id=input.ensembl_gene_id,
                                             ensembl_transcript_id=input.ensembl_transcript_id,
                                             vep_chrom=input.chrom,
                                             vep_pos=input.pos,
                                             ref=input.ref,
                                             alt=input.alt,
                                             VEP_version=input.VEP_version)
    print(var, match_strength)
    print(var.name)
    print(var.civic_variant_id)
    print(var.civic_actionability_score)
    print(var.clinical_significances)
    print(var.drug_interaction_types)
    print(var.drug_names)
    print(var.disease_names)
    assert var.name == 'L1198F', 'wrong match name'
    assert match_strength == 'hgvs_match', 'wrong match strength'
    assert var.civic_variant_id == 1275, 'failed to get variant id'
    assert var.civic_actionability_score == 0.0, 'failed to get actionability_score'
    assert var.clinical_significances == [u'Sensitivity/Response', u'Uncertain Significance'], 'failed to get clinical significances'
    assert var.drug_interaction_types == [None, None], 'failed to get drug interactions'
    assert var.drug_names == [u'Crizotinib'], 'failed to get drug names'
    assert var.disease_names == [u'Non-small Cell Lung Carcinoma', u'Non-small Cell Lung Carcinoma'] , 'failed to get disease names'


def test_in_civic_mix():
    '''
        Test that you can get an existing variant with mismatched trancript ID.
    '''
    input = Input()
    HGVSc = 'ENST00000389048.7:c.3592C>T'
    var, match_strength = add_civic.in_civic(vep_hgvs_expressions=[HGVSc, input.HGVSp],
                                             ensembl_gene_id=input.ensembl_gene_id,
                                             ensembl_transcript_id=input.ensembl_transcript_id,
                                             vep_chrom=input.chrom,
                                             vep_pos=input.pos,
                                             ref=input.ref,
                                             alt=input.alt,
                                             VEP_version=input.VEP_version)

    print(var, match_strength)
    print(var.name)
    print(var.civic_variant_id)
    print(var.civic_actionability_score)
    print(var.clinical_significances)
    print(var.drug_interaction_types)
    print(var.drug_names)
    print(var.disease_names)
    assert var.name == 'L1198F', 'wrong match name'
    assert match_strength == 'hgvs_match', 'wrong match strength'
    assert var.civic_variant_id == 1275, 'failed to get variant id'
    assert var.civic_actionability_score == 0.0, 'failed to get actionability_score'
    assert var.clinical_significances == [u'Sensitivity/Response', u'Uncertain Significance'], 'failed to get clinical significances'
    assert var.drug_interaction_types == [None, None], 'failed to get drug interactions'
    assert var.drug_names == [u'Crizotinib'], 'failed to get drug names'
    assert var.disease_names == [u'Non-small Cell Lung Carcinoma', u'Non-small Cell Lung Carcinoma'] , 'failed to get disease names'


def test_write_civic():
    '''
        Test composing CIVIC annotation.
    '''
    input = Input()
    record = input.bcf_in.next()
    csq_values = record.info['CSQ'][0].split('|')
    csq_dict = dict(itertools.izip(input.csq_columns, csq_values))
    csq_dict['Gene'] = input.ensembl_gene_id
    csq_dict['HGVSc'] = 'ENST00000389048.7:c.3592C>T'
    csq_dict['Feature'] = 'ENST00000389048.7'
    csq_list = '|'.join([csq_dict[col] for col in input.csq_columns])
    record.info['CSQ'] = (csq_list,)
#    self.ensembl_transcript_id = 'ENST00000389048.7'
#    self.HGVSc = 'ENST00000389048.3:c.3592C>T'
#    self.HGVSp = 'ENSP00000353393.4:p.Lys1612%3D'
    annotation = add_civic.get_Civic(record, input.csq_columns, input.VEP_version)
    print(annotation)
    correct = 'L1198F|1275|0.0|Sensitivity/Response & Uncertain Significance|None & None|Crizotinib|Non-small Cell Lung Carcinoma & Non-small Cell Lung Carcinoma|hgvs_match'
    assert annotation == correct, 'Failed to compose correct annotation'


def test_blank_civic():
    '''
        Test composing CIVIC annotation.
    '''
    input = Input()
    record = input.bcf_in.next()
    csq_values = record.info['CSQ'][0].split('|')
    annotation = add_civic.get_Civic(record, input.csq_columns, input.VEP_version)
    print(annotation)
    correct = '|||||||'
    assert annotation == correct, 'Failed to compose skip missing annotation'


def test_in_civic_bad_ensemble_id():
    '''
        Test that you can get an existing variant.
    '''
    input = Input()
    var, match_strength = add_civic.in_civic(vep_hgvs_expressions=input.vep_hgvs_expressions,
                                             ensembl_gene_id='ENSGfake',
                                             ensembl_transcript_id=input.ensembl_transcript_id,
                                             vep_chrom=input.chrom,
                                             vep_pos=input.pos,
                                             ref=input.ref,
                                             alt=input.alt,
                                             VEP_version=input.VEP_version)
    print(var)
    assert var == False, 'returned result for bad gene id'


#def test_in_civic_protein():
#    '''
#        (NEED REFSEQ API) Test that you can get an existing variant.
#        '''
#    input = Input()
#    vep_hgvs_expressions = ['ENSTfake:c.fake', input.HGVSp]
#    var, match_strength = add_civic.in_civic(vep_hgvs_expressions,
#                                             input.ensembl_gene_id,
#                                             input.ensembl_transcript_id,
#                                             vep_chrom=input.chrom,
#                                             input.pos,
#                                             input.ref, input.alt,
#                                             input.VEP_version)
#    assert var == False, 'returned result for bad gene id'
#    assert match_strength == False, 'returned result for bad gene id'


