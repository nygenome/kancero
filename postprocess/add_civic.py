#!/usr/bin/env python
#	USAGE: python cancer_gene_census.py cancer_gene_census.csv VCF VCF_OUT
#   DESCRIPTION: Annotates files by adding information about the
# Cosmic Genome Census entry for the nearest gene.
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 0.1
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################

# export PATH=/gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/bin:$PATH
#. /gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/etc/profile.d/conda.sh
#conda activate kancero

import sys
import os
import logging as log
import pandas as pd
import pysam
import itertools
import numpy as np
import requests
import mygene
import pprint
##########################################################################
##############                  Custom functions              ############
##########################################################################


def ensembl_gene_id_entrez_id(ensembl_gene_id):
    '''
        Returns entrez id from ensemble.
        False is used for regions that do not
        correspond to a gene region or Ensembl ID
    '''
    mg = mygene.MyGeneInfo()
    results = mg.query(ensembl_gene_id)
    try:
        entrez_id = str(results['hits'][0]['entrezgene'])
    except (KeyError, IndexError):
        entrez_id = False
        sys.stderr.write('WARNING: entrezgene not found for ' + str(ensembl_gene_id) + ' in ' + str(results) + '\n')
    return entrez_id


class Civic_gene(object):
    '''
        Get Civic gene id from ensembl_gene_id
    '''
    
    def __init__(self, entrez_id):
        self.entrez_id = entrez_id
        self.response = self.query_civic()
        self.civic_gene_id = self.get_gene_id()
        self.variants = self.get_variant_ids()


    def query_civic(self):
        '''
            Get civic ID from the API
        '''
        response = requests.get('https://civicdb.org/api/genes/'
                                + self.entrez_id
                                + '?identifier_type=entrez_id')
        assert response.ok, 'Failed to get response from civic' + str(response.status_code)
        return response
    
    
    def get_gene_id(self):
        '''
        Get civic ID from the API results
        '''
        civic_gene_id = self.response.json()['id']
        return civic_gene_id
    
    
    def get_variant_ids(self):
        '''
            Get civic variant ID from the API results
            '''
        variants = [variant['id'] for variant in self.response.json()['variants']]
        return variants


class Civic_variant(object):
    '''
        Get variant info from civic variant id
    '''
    
    def __init__(self, civic_variant_id):
        self.civic_variant_id = civic_variant_id
        self.response = self.query_civic()
        self.entrez_id = self.response.json()['entrez_id'] # gene id
        self.variant_types = [self.response.json()['variant_types'][i]['name']
                              for i in range(len(self.response.json()['variant_types']))]
#        if len(self.variant_types) > 1:
#            print(self.variant_types)
        self.hgvs_expressions = self.response.json()['hgvs_expressions']
        self.representative_transcript = self.response.json()['coordinates']['representative_transcript']
        self.representative_transcript2 = self.response.json()['coordinates']['representative_transcript2']
        self.civic_actionability_score = self.response.json()['civic_actionability_score']
        self.reference_bases = self.response.json()['coordinates']['reference_bases']
        self.reference_build = self.response.json()['coordinates']['reference_build']
        self.civic_actionability_score = self.response.json()['civic_actionability_score']
        self.clinical_significances = [self.response.json()['evidence_items'][i]['clinical_significance']
                                       for i in range(len(self.response.json()['evidence_items']))]
        self.drug_interaction_types = [self.response.json()['evidence_items'][i]['drug_interaction_type']
                                       for i in range(len(self.response.json()['evidence_items']))]
        try:
            self.drugs = [self.response.json()['evidence_items'][i]['drugs'][j]
                         for i in range(len(self.response.json()['evidence_items']))
                         for j in range(len(self.response.json()['evidence_items'][i]['drugs']))]
        except KeyError:
            self.drugs = [self.response.json()['evidence_items'][i]['drugs']
                          for i in range(len(self.response.json()['evidence_items']))]
        self.drug_names = [drug['name'] for drug in self.drugs]
        self.diseases = [self.response.json()['evidence_items'][i]['disease']
                         for i in range(len(self.response.json()['evidence_items']))]
        self.disease_names = [disease['name'] for disease in self.diseases]


    def query_civic(self):
        '''
            Get civic Variant from the API
        '''
        response = requests.get('https://civicdb.org/api/variants/'
                                + str(self.civic_variant_id))
        assert response.ok, 'Failed to get response from civic' + str(response.status_code)
        return response


class Transcripts(object):
    '''
        Test transcripts from potentially different
        genome builds for similarity.
    '''
    
    def __init__(self, ensembl_trans_id,
                 reference_build,
                 ensembl_trans_id2,
                 reference_build2,
                 hgvs_expressions):
        self.ensembl_trans_id = ensembl_trans_id
        self.reference_build = reference_build
        self.ensembl_trans_id2 = ensembl_trans_id2
        self.reference_build2 = reference_build2
        self.hgvs_expressions = hgvs_expressions
        print('test', self.ensembl_trans_id)
        self.same = self.same_variant(self.ensembl_trans_id)
        if self.same == None:
            for hgvs_expression in self.hgvs_expressions:
                if self.same != None \
                        and hgvs_expression_trans != None:
                    print(hgvs_expression_trans)
                    hgvs_expression_trans = hgvs_expression.split(':')[0]
                    self.same = self.same_variant(hgvs_expression_trans)
    

    def query_ensembl(self, ensembl_trans_id, reference_build, type='cdna'):
        '''
            get fasta record from ensembl.
            Build matches "VEP_version" in genome json
        '''
        if reference_build == 'GRCh38':
            response = requests.get('https://rest.ensembl.org/sequence/id/' \
                                    + ensembl_trans_id \
                                    + '?type=cdna;content-type=text/x-fasta',
                                    headers={ "Content-Type" : "text/x-fasta"})
        elif reference_build == 'GRCh37':
                response = requests.get('https://grch37.rest.ensembl.org/sequence/id/' \
                                        + ensembl_trans_id \
                                        + '?type=cdna;content-type=text/x-fasta',
                                        headers={ "Content-Type" : "text/x-fasta"})
        else:
            log.error('genome build not an option for transcript search ' + reference_build)
            sys.exit(1)
        # transcript not listed
        if response.status_code == 400:
            return False
        assert response.ok, 'Failed to get response from ensembl ' + str(response.status_code) + ' for ' + ensembl_trans_id
        sequence = ''.join(response.text.split('\n')[1:])
        return sequence


    def same_variant(self, ensembl_trans_id):
        '''
            Test that the transcript or protein is the same for both versions
        '''
        cdna = self.query_ensembl(ensembl_trans_id, self.reference_build,
                             type='cdna')
        cdna2 = self.query_ensembl(self.ensembl_trans_id2, self.reference_build2,
                              type='cdna')
        if cdna == cdna2:
            return True
        protein = self.query_ensembl(ensembl_trans_id, self.reference_build,
                                type='protein')
        protein2 = self.query_ensembl(self.ensembl_trans_id2, self.reference_build2,
                                 type='protein')
        if protein == protein2:
            return True
        if not cdna2 and not protein2:
            return None
        return False


    def same_hgvs_expressions(self, vep_hgvs_expression):
        '''
            Compare expressions if transcript or protein matches.
        '''
        vep_c_p = vep_hgvs_expression.split(':')[-1]
        for hgvs_expression in self.hgvs_expressions:
            c_p = hgvs_expression.split(':')[-1]
            if c_p == vep_c_p:
                return True
        return False


def in_civic(ensembl_gene_id, ensembl_transcript_id, HGVSc, HGVSp, VEP_version):
    '''
        Returns the variant if variant is in civic. Currently the
        transcript cDNA or translated Protein FASTA must match
        between the VEP annotated transcript and one of the civic
        representative_transcripts. If that matches then the
        VEP HGVSc or HGVSp must match a civic hgvs_expressions
        suffix. This allows matches between civic GRCh37 annotations
        and VEP GRCh38 annotations (where the number of bases to
        the variant are the same in the genome builds).
    '''
    entrez_id = ensembl_gene_id_entrez_id(ensembl_gene_id) # default '0'
    if entrez_id:
        gene = Civic_gene(entrez_id)
        for variant in gene.variants:
            var = Civic_variant(variant)
            # check that civic variant has a transcript associated
            if not var.representative_transcript is None:
                tran = Transcripts(ensembl_trans_id=var.representative_transcript,
                                   reference_build=var.reference_build,
                                   ensembl_trans_id2=ensembl_transcript_id,
                                   reference_build2=VEP_version,
                                   hgvs_expressions=var.hgvs_expressions)
                if tran.same:
                    for hgvs in [HGVSc, HGVSp]:
                        if tran.same_hgvs_expressions(hgvs):
                            return var
    return False


ensembl_gene_id = 'ENSG00000171094'
ensembl_transcript_id = 'ENST00000389048.7'
HGVSc = 'ENST00000389048.3:c.3592C>T'
HGVSp = 'ENSP00000353393.4:p.Lys1612%3D'
VEP_version = 'GRCh38'
var = in_civic(ensembl_gene_id, ensembl_transcript_id, HGVSc, HGVSp, VEP_version)

if var:
    print(var.civic_variant_id)
    print(var.civic_actionability_score)
    print(var.clinical_significances)
    print(var.drug_interaction_types)
    print(var.drug_names)
    print(var.disease_names)


#def convert_numpy(x):
#    '''
#        Convert Numpy nan to blank
#    '''
#    if isinstance(x, float):
#        if np.isnan(x):
#            return ''
#    return str(x)
#
#
#def get_gene_name(record, csq_columns):
#    '''
#        Get new INFO field results.
#    '''
#    csq_values = record.info['CSQ'][0].split('|')
#    csq_dict = dict(itertools.izip(csq_columns, csq_values))
#    gene_name = csq_dict['NEAREST']
#    return gene_name
#
#
#def modify_header(bcf_in):
#    '''
#        Add new INFO field
#    '''
#    bcf_in.header.info.add(id='CancerGeneCensus', number='.',
#                           type='String',
#                           description='Consequence annotations from \
#                           Cancer Gene Census. Format: \
#                           Tier|Hallmark|Somatic|Germline|Tumour Types(Somatic)|Tumour Types(Germline)|Cancer Syndrome|Tissue Type|Molecular Genetics|Role in Cancer|Mutation Types'
#                           )
#    return bcf_in
#
#
#def modify_record(record, cancer_gene_census, csq_columns):
#    '''
#        Add new INFO field to each record
#    '''
#    record.info['CancerGeneCensus'] = get_CancerGeneCensus(record, csq_columns,
#                                                   cancer_gene_census)
#    return record
#
#
#def get_census(cancer_gene_census_file):
#    '''
#        Read  in the Cancer Gene Census file
#    '''
#    cancer_gene_census = pd.read_csv(cancer_gene_census_file)
#    return cancer_gene_census
#
#
#def read_vcf(vcf_file):
#    '''
#        Read in annotated VCF file.
#    '''
#    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
#    return bcf_in
#
#
#def write_vcf(bcf_in, vcf_out_file, cancer_gene_census, csq_columns):
#    '''
#        Write out the download
#    '''
#    bcf_out = pysam.VariantFile(vcf_out_file, 'w', header=bcf_in.header)
#    for record in bcf_in.fetch():
#        record = modify_record(record, cancer_gene_census, csq_columns)
#        exit_status = bcf_out.write(record)
#        if exit_status != 0:
#            print(exit_status)
#
#def prep_resitance_mutations():
#    '''
#        Convert to new record from tsv file
#    '''
#
#
#def main():
#    '''
#        Annotates files by adding information about the
#        Cosmic Genome Census entry for the nearest gene
#    '''
#    cancer_gene_census_file = sys.argv[1]
#    vcf_file = sys.argv[2]
#    vcf_out_file = sys.argv[3]
#    cancer_gene_census = get_census(cancer_gene_census_file)
#    bcf_in = read_vcf(vcf_file)
#    bcf_in = modify_header(bcf_in)
#    csq_columns = bcf_in.header.info['CSQ'].description.split()[-1].split('|') # grab the definitions
#    write_vcf(bcf_in, vcf_out_file, cancer_gene_census, csq_columns)
#
#
###########################################################################
######       Execute main unless script is simply imported     ############
######                for individual functions                 ############
###########################################################################
#if __name__ == '__main__':
#    main()
