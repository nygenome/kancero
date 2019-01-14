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

import make_maf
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

def test_get_variant_classification():
    '''
        Check conversion from VEP consequence to MAF variant_classification
    '''
    consequences = 'intron_variant&NMD_transcript_variant'
    type = 'SNV'
    ref = 'A'
    alt = 'T'
    print(make_maf.get_variant_classification(consequences, type, ref, alt))
    assert make_maf.get_variant_classification(consequences, type, ref, alt) == 'Silent', 'failed to find silent variant'


def test_get_variant_classification():
    '''
        Check conversion from VEP consequence to MAF variant_classification
        '''
    consequences = 'missense_variant'
    type = 'SNV'
    ref = 'A'
    alt = 'T'
    print(make_maf.get_variant_classification(consequences, type, ref, alt))
    assert make_maf.get_variant_classification(consequences, type, ref, alt) == 'Missense_Mutation', 'failed to find Missense_Mutation'


def test_get_variant_classification_multi():
    '''
        Check conversion from VEP consequence to MAF variant_classification
        '''
    consequences = 'intron_variant&missense_variant'
    type = 'MNV'
    ref = 'AGC'
    alt = 'TCG'
    print(make_maf.get_variant_classification(consequences, type, ref, alt))
    correct = ['Missense_Mutation,Silent', 'Silent,Missense_Mutation']
    assert make_maf.get_variant_classification(consequences, type, ref, alt) in correct, 'failed to find Missense_Mutation and Silent'

def test_get_variant_classification_frame():
    '''
        Check conversion from VEP consequence to MAF variant_classification
    '''
    consequences = 'frameshift_variant'
    type = 'DEL'
    ref = 'AGC'
    alt = 'A'
    print(make_maf.get_variant_classification(consequences, type, ref, alt))
    assert make_maf.get_variant_classification(consequences, type, ref, alt) == 'Frame_Shift_Del', 'failed to find frameshift deletion'


def test_get_dbsnp_rs():
    '''
        TEST removal of cosmic and split of multiples
    '''
    Existing_variation = 'rs369838179&COSM3961543&COSM3961544'
    print(make_maf.get_dbsnp_rs(Existing_variation))
    assert make_maf.get_dbsnp_rs(Existing_variation) == 'rs369838179'


def test_get_dbsnp_rs_multi():
    '''
        TEST removal of cosmic and split of multiples
        '''
    Existing_variation = 'rs1491203882&rs796295951'
    print(make_maf.get_dbsnp_rs(Existing_variation))
    assert make_maf.get_dbsnp_rs(Existing_variation) == 'rs1491203882,rs796295951'


def test_ensembl_gene_id_entrez_id():
    '''
        Test gene id conversion
    '''
    input = Input()
    entrez_id = make_maf.ensembl_gene_id_entrez_id(input.ensembl_gene_id)
    print(entrez_id)
    assert '238' == entrez_id, 'failed to match entrez id'


def test_get_csq_columns():
    '''
        Get entrez_id from ensemble transcript ID.
        '''
    input = Input()
    columns = make_maf.get_csq_columns(input.bcf_in)
    print(columns)
    correct = ['Allele', 'Consequence', 'IMPACT', 'SYMBOL', 'Gene', 'Feature_type', 'Feature', 'BIOTYPE', 'EXON', 'INTRON', 'HGVSc', 'HGVSp', 'cDNA_position', 'CDS_position', 'Protein_position', 'Amino_acids', 'Codons', 'Existing_variation', 'DISTANCE', 'STRAND', 'FLAGS', 'VARIANT_CLASS', 'SYMBOL_SOURCE', 'HGNC_ID', 'TSL', 'APPRIS', 'GIVEN_REF', 'USED_REF', 'SOURCE', 'GENE_PHENO', 'NEAREST', 'SIFT', 'PolyPhen', 'DOMAINS', 'HGVS_OFFSET', 'CLIN_SIG', 'SOMATIC', 'PHENO', 'PUBMED', 'MOTIF_NAME', 'MOTIF_POS', 'HIGH_INF_POS', 'MOTIF_SCORE_CHANGE', 'CADD_PHRED', 'CADD_RAW', 'GnomadExomes', 'GnomadExomes_AF', 'GnomadExomes_AN', 'GnomadExomes_Hom', 'GnomadGenomes', 'GnomadGenomes_AF', 'GnomadGenomes_AN', 'GnomadGenomes_Hom', 'CLN', 'CLN_VARIATION_ID', 'CLN_MOLECULAR_CONSEQUENCE', 'CLN_CLINICAL_SIGNIFICANCE', 'CLN_CONFLICTED', 'CLN_REVIEW_STATUS', 'CLN_TRAITS', 'CLN_PMIDS', 'CLN_XREFS', 'CLN_ORIGIN', 'OMIM', 'OMIM_MUT', 'OMIM_NOMUT', 'CosmicCoding', 'CosmicCoding_CNT', 'CosmicCoding_CDS', 'CosmicCoding_AA', 'CosmicNonCoding']
    assert columns == correct, 'failed to read CSQ columns'


def test_get_csqs():
    '''
        Test ability to parse csq
        '''
    import pprint
    input = Input()
    csq_columns = make_maf.get_csq_columns(input.bcf_in)
    record = input.bcf_in.next()
    csq_dict = make_maf.get_csqs(record, csq_columns)
    pprint.pprint(csq_dict)
    correct = 'ENSG00000140526'
    assert csq_dict[0]['Gene'] == correct, 'failed to get correct gene from CSQ'


def test_get_csqs_columns():
    '''
        Test ability to parse csq
    '''
    input = Input()
    csq_columns = make_maf.get_csq_columns(input.bcf_in)
    assert csq_columns == input.csq_columns, 'failed to get correct CSQ column names'


def test_make_row():
    '''
        Test ability to make a maf row
    '''
    input = Input()
    record = input.bcf_in.next()
    maf_rows = []
    for maf_row in make_maf.make_row(record, input.csq_columns, input.bcf_in, library = 'WGS', normal='CA-0103N-D-E', tumor='CA-0103T-D-E', VEP_version='GRCh38'):
        maf_rows.append(maf_row)
        print('maf_row', maf_row)
    print('maf_rows', maf_rows)
    correct = ['ABHD2\t11057\tNYGenome\tGRCh38\tchr15\t89185612\t89185612\t+\tSilent\tDEL\tA\tA\t-\trs951262372\tbySubmitter\tCA-0103T-D-E\tCA-0103N-D-E\t\t\t\t\t\t\tUnknown\tUntested\tSomatic\tPhase_I\tWGS\tnone\t\t\tIllumina\t7\t186\t1\t84\tENST00000352732.9:c.815+106del\t\tABHD2\tHGNC\n']
    assert maf_rows == correct, 'failed to write expected MAF row'

def test_row_length():
    '''
        Compare row and header length.
    '''
    input = Input()
    header = ['Hugo_Symbol', 'Entrez_Gene_Id', 'Center', 'NCBI_Build', 'Chromosome', 'Start_Position', 'End_Position', 'Strand', 'Variant_Classification', 'Variant_Type', 'Reference_Allele', 'Tumor_Seq_Allele1', 'Tumor_Seq_Allele2', 'dbSNP_RS', 'dbSNP_Val_Status', 'Tumor_Sample_Barcode', 'Matched_Norm_Sample_Barcode', 'Match_Norm_Seq_Allele1', 'Match_Norm_Seq_Allele2', 'Tumor_Validation_Allele1', 'Tumor_Validation_Allele2', 'Match_Norm_Validation_Allele1', 'Match_Norm_Validation_Allele2', 'Verification_Status', 'Validation_Status', 'Mutation_Status', 'Sequencing_Phase', 'Sequence_Source', 'Validation_Method', 'Score', 'BAM_file', 'Sequencer', 't_alt_count', 't_ref_count', 'n_alt_count', 'n_ref_count', 'HGVSc', 'HGVSp', 'SYMBOL', 'SYMBOL_SOURCE']
    record = input.bcf_in.next()
    maf_rows = []
    for maf_row in make_maf.make_row(record, input.csq_columns, input.bcf_in, library = 'WGS', normal='CA-0103N-D-E', tumor='CA-0103T-D-E', VEP_version='GRCH38'):
        maf_rows.append(maf_row)
    cols = maf_rows[0].split('\t')
    assert len(cols) == len(header), 'length of header does not match length of columns'

def test_group_mnv():
    '''
        test conversion of DNP
    '''
    input = Input()
    record = input.bcf_in.next()
    record.ref = 'TA'
    record.alts = ('CG',)
    record.info['TYPE'] = 'MNV'
    new = make_maf.group_mnv(record)
    print(new.info['TYPE'])
    assert 'DNP' == new.info['TYPE']

def test_group_mnv_tnp():
    '''
        test conversion of TNP
        '''
    input = Input()
    record = input.bcf_in.next()
    record.ref = 'TAC'
    record.alts = ('CGA',)
    record.info['TYPE'] = 'MNV'
    new = make_maf.group_mnv(record)
    print(new.info['TYPE'])
    assert 'TNP' == new.info['TYPE']

def test_group_mnv_onp():
    '''
        test conversion of ONP
        '''
    input = Input()
    record = input.bcf_in.next()
    record.ref = 'ACCTAC'
    record.alts = ('TCGCGA',)
    record.info['TYPE'] = 'MNV'
    new = make_maf.group_mnv(record)
    print(new.info['TYPE'])
    assert 'ONP' == new.info['TYPE']


def test_group_mnv_snp():
    '''
        test conversion of SNV
        '''
    input = Input()
    record = input.bcf_in.next()
    record.ref = 'A'
    record.alts = ('T',)
    record.info['TYPE'] = 'SNV'
    new = make_maf.group_mnv(record)
    print(new.info['TYPE'])
    assert 'SNP' == new.info['TYPE']


def test_group_mnv_false():
    '''
        test conversion of ONP
        '''
    input = Input()
    record = input.bcf_in.next()
    record.ref = 'ACCTAC'
    record.alts = ('A',)
    record.info['TYPE'] = 'DEL'
    new = make_maf.group_mnv(record)
    print(new.info['TYPE'])
    assert 'DEL' == new.info['TYPE']

