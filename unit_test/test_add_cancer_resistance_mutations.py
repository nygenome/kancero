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

import add_cancer_resistance_mutations
import pysam
import itertools
import pandas as pd


class Input(object):
    '''
        Input for tests
    '''
    def __init__(self):
        self.vcf_file = parent_dir + '/data/vep.vcf'
        self.bcf_in = pysam.VariantFile(self.vcf_file)
        self.csq_columns = self.bcf_in.header.info['CSQ'].description.split()[-1].split('|')
        self.cosmic_resistance_file = parent_dir + '/data/CosmicResistanceMutations.tsv'
        self.cosmic_resistance = pd.read_csv(self.cosmic_resistance_file, sep='\t')

    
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


def test_get_csqs():
    '''
        Test ability to parse csq
    '''
    import pprint
    input = Input()
    csq_columns = add_cancer_resistance_mutations.get_csq_columns(input.bcf_in)
    record = input.bcf_in.next()
    csq_dict = add_cancer_resistance_mutations.get_csqs(record, csq_columns)
    pprint.pprint(csq_dict)
    correct = 'ENSG00000140526'
    assert csq_dict[0]['Gene'] == correct, 'failed to get correct gene from CSQ'


def test_get_record_AA():
    '''
        Test Annotation lookup.
    '''
    input = Input()
    match_AAMutation = 'p.F359V'
    region_cosmic_resistance = input.cosmic_resistance
    key = 'ID Mutation'
    match_key = 'AA Mutation'
    result = add_cancer_resistance_mutations.get_record(match_AAMutation,
                                                        key,
                                                        region_cosmic_resistance,
                                                        match_key)
    print(result)
    assert result == 'COSM12620', 'failed to match record'


def test_dont_match_cosmic():
    '''
        Test no match.
    '''
    input = Input()
    record = input.bcf_in.next()
    genome = 'Human_GRCh38_full_analysis_set_plus_decoy_hla'
    csq_columns = add_cancer_resistance_mutations.get_csq_columns(input.bcf_in)
    result = add_cancer_resistance_mutations.match_cosmic(input.cosmic_resistance,
                                                          record, genome,
                                                          csq_columns)
    print('result', result)
    assert result == '||', 'failed to match record'


def test_match_cosmic():
    '''
        Test Full match.
    '''
    input = Input()
    record = input.bcf_in.next()
    record.info['CSQ'] = ('-|intron_variant|MODIFIER|ABHD2|ENSG00000140526|Transcript|ENST00000352732|protein_coding||7/10|ENST00000352732.9:c.815+106del|ENST00000352732.9:p.Tyr253Phe||||||rs951262372||1||deletion|HGNC|HGNC:18717|1|P1|A|A|||ABL1||||10|||||||||0.295|-0.448328|||||rs113210345|1.60379e-03|26188|||||||||||||||||||COSN27416224&COSN1181706',)
    genome = 'Human_GRCh38_full_analysis_set_plus_decoy_hla'
    csq_columns = add_cancer_resistance_mutations.get_csq_columns(input.bcf_in)
    result = add_cancer_resistance_mutations.match_cosmic(input.cosmic_resistance,
                                                          record, genome,
                                                          csq_columns)
    print('result', result)
    assert result == 'COSM12622|Imatinib|1', 'failed to match record'



def test_get_record():
    '''
        Test Annotation lookup.
        '''
    input = Input()
    match_CDS_Mutation = 'c.2369C>T'
    region_cosmic_resistance = input.cosmic_resistance
    key = 'ID Mutation'
    match_key = 'CDS Mutation'
    result = add_cancer_resistance_mutations.get_record(match_CDS_Mutation,
                                                        key,
                                                        region_cosmic_resistance,
                                                        match_key)
    print(result)
    assert result == 'COSM6240', 'failed to match record'

def test_get_csq_columns():
    '''
        Get entrez_id from ensemble transcript ID.
    '''
    input = Input()
    columns = add_cancer_resistance_mutations.get_csq_columns(input.bcf_in)
    print(columns)
    correct = ['Allele', 'Consequence', 'IMPACT', 'SYMBOL', 'Gene', 'Feature_type', 'Feature', 'BIOTYPE', 'EXON', 'INTRON', 'HGVSc', 'HGVSp', 'cDNA_position', 'CDS_position', 'Protein_position', 'Amino_acids', 'Codons', 'Existing_variation', 'DISTANCE', 'STRAND', 'FLAGS', 'VARIANT_CLASS', 'SYMBOL_SOURCE', 'HGNC_ID', 'TSL', 'APPRIS', 'GIVEN_REF', 'USED_REF', 'SOURCE', 'GENE_PHENO', 'NEAREST', 'SIFT', 'PolyPhen', 'DOMAINS', 'HGVS_OFFSET', 'CLIN_SIG', 'SOMATIC', 'PHENO', 'PUBMED', 'MOTIF_NAME', 'MOTIF_POS', 'HIGH_INF_POS', 'MOTIF_SCORE_CHANGE', 'CADD_PHRED', 'CADD_RAW', 'GnomadExomes', 'GnomadExomes_AF', 'GnomadExomes_AN', 'GnomadExomes_Hom', 'GnomadGenomes', 'GnomadGenomes_AF', 'GnomadGenomes_AN', 'GnomadGenomes_Hom', 'CLN', 'CLN_VARIATION_ID', 'CLN_MOLECULAR_CONSEQUENCE', 'CLN_CLINICAL_SIGNIFICANCE', 'CLN_CONFLICTED', 'CLN_REVIEW_STATUS', 'CLN_TRAITS', 'CLN_PMIDS', 'CLN_XREFS', 'CLN_ORIGIN', 'OMIM', 'OMIM_MUT', 'OMIM_NOMUT', 'CosmicCoding', 'CosmicCoding_CNT', 'CosmicCoding_CDS', 'CosmicCoding_AA', 'CosmicNonCoding']
    assert columns == correct, 'failed to read CSQ columns'


def test_lengthen_AA():
    '''
        Convert from short protein names.
    '''
    input = Input()
    part = 'V'
    new = add_cancer_resistance_mutations.lengthen_AA(part)
    print(new)
    assert new == 'Val', 'failed to lengthen protein code'


def test_lengthen_AA_double():
    '''
        Convert from short protein names.
        '''
    input = Input()
    part = 'VA'
    new = add_cancer_resistance_mutations.lengthen_AA(part)
    print(new)
    assert new == 'ValAla', 'failed to lengthen protein code'


def test_lengthen_AA_long():
    '''
        Convert from short protein names.
        '''
    input = Input()
    part = 'HisVal'
    new = add_cancer_resistance_mutations.lengthen_AA(part)
    print(new)
    assert new == 'HisVal', 'failed to keep protein code same'


def test_lengthen_AA_number():
    '''
        Convert from short protein names.
        '''
    input = Input()
    part = '344'
    new = add_cancer_resistance_mutations.lengthen_AA(part)
    print(new)
    assert new == '344', 'failed to keep protein code same'


def test_parse_hgvsp():
    '''
        Get coding mutations.
        '''
    input = Input()
    # deletions
    HGVSp = 'ENST00000352732.9:p.Val569_Tyr578del'
    observed_AAMutation = HGVSp.split(':')[1]
    AAMutations = ['p.V569_Y578del']
    print(add_cancer_resistance_mutations.parse_HGVSp(HGVSp, AAMutations), observed_AAMutation)
    assert add_cancer_resistance_mutations.parse_HGVSp(HGVSp, AAMutations), 'failed to match HGVC notation: deletions'
    # duplications
    HGVSp = 'ENST00000352732.9:p.76dupAla'
    observed_AAMutation = HGVSp.split(':')[1]
    AAMutations = ['p.76dupA']
    print(add_cancer_resistance_mutations.parse_HGVSp(HGVSp, AAMutations), observed_AAMutation)
    assert add_cancer_resistance_mutations.parse_HGVSp(HGVSp, AAMutations), 'failed to match HGVC notation: duplication'
    # insertions
    HGVSp = 'ENST00000352732.9:p.Thr1151_Leu1152insThr'
    observed_AAMutation = HGVSp.split(':')[1]
    AAMutations = ['p.T1151_L1152insT']
    print(add_cancer_resistance_mutations.parse_HGVSp(HGVSp, AAMutations), observed_AAMutation)
    assert add_cancer_resistance_mutations.parse_HGVSp(HGVSp, AAMutations), 'failed to match HGVC notation: insertion'
    # frame shift
    HGVSp = 'ENST00000352732.9:p.?fs'
    observed_AAMutation = HGVSp.split(':')[1]
    AAMutations =  ['p.?fs']
    print(add_cancer_resistance_mutations.parse_HGVSp(HGVSp, AAMutations), observed_AAMutation)
    assert add_cancer_resistance_mutations.parse_HGVSp(HGVSp, AAMutations), 'failed to match HGVC notation : frame shift'
    # mutation
    HGVSp = 'ENST00000352732.9:p.Lys818_Asp820>Asn'
    observed_AAMutation = HGVSp.split(':')[1]
    AAMutations =  ['p.K818_D820>N']
    print(add_cancer_resistance_mutations.parse_HGVSp(HGVSp, AAMutations), observed_AAMutation)
    assert add_cancer_resistance_mutations.parse_HGVSp(HGVSp, AAMutations), 'failed to match HGVC notation mutation'


def test_parse_hgvsc():
    '''
        Get coding mutations.
    '''
    input = Input()
    HGVSc = 'ENST00000352732.9:c.815+106del'
    CDSMutations = ['c.815+106del']
    print(add_cancer_resistance_mutations.parse_HGVSc(HGVSc, CDSMutations))
    assert add_cancer_resistance_mutations.parse_HGVSc(HGVSc, CDSMutations), 'failed to match HGVC notation'
