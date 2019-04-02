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
import pysam
import itertools
import requests
import mygene
import pprint
import numpy as np
from pyliftover import LiftOver
import time
##########################################################################
##############                  Custom functions              ############
##########################################################################


def ensembl_gene_id_entrez_id(ensembl_gene_id):
    '''
        Returns entrez id from ensemble.
        False is used for regions that do not
        correspond to a gene region or Ensembl ID
    '''
    entrez_id = False
    if ensembl_gene_id != '':
        mg = mygene.MyGeneInfo()
        results = mg.query(ensembl_gene_id)
        try:
            entrez_id = str(results['hits'][0]['entrezgene'])
        except (KeyError, IndexError):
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
        # transcript not listed
        if response.status_code == 400:
            return False
        elif response.status_code == 404:
            log.warning(' got 404 for https://civicdb.org/api/genes/' + self.entrez_id + '?identifier_type=entrez_id')
            return False
        else:
            assert response.ok, 'Failed to get response from civic' + str(response.status_code)
        return response
    
    
    def get_gene_id(self):
        '''
        Get civic ID from the API results
        '''
        if self.response:
            civic_gene_id = self.response.json()['id']
            return civic_gene_id
        return False
    
    
    def get_variant_ids(self):
        '''
            Get civic variant ID from the API results
            '''
        if self.response:
            variants = [variant['id'] for variant in self.response.json()['variants']]
            return variants
        return False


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
        self.name = self.response.json()['name']
        self.variant_bases = self.response.json()['coordinates']['variant_bases']
        self.reference_bases = self.response.json()['coordinates']['reference_bases']
        self.chrom = self.response.json()['coordinates']['chromosome']
        self.civic_pos = self.response.json()['coordinates']['start']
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

    
    @classmethod
    def get_civic_variant_id(cls, chrom, hgvs_g):
        '''
            Use chrom and HGVS g dot notation (for GRCH37) to get Civic ID.
            For example 'chr2:g.29432682C>G'
            GRCh38 will be default in the future for the service
        '''
        
        response = requests.get('http://myvariant.info/v1/variant/' + chrom + ':' + hgvs_g)
        # transcript not listed
        if response.status_code == 400:
            return False
        assert response.ok, 'Failed to get response from civic' + str(response.status_code)
        civic_variant_id = response.json()['civic']['variant_id']
        return civic_variant_id



class Transcripts(object):
    '''
        Test transcripts from potentially different
        genome builds for similarity.
    '''
    
    def __init__(self, civic_pos, vep_pos,
                 civic_chrom, vep_chrom,
                 vep_hgvs_expressions, reference_build,
                 ensembl_trans_id, ensembl_trans_id2,
                 vep_ensembl_trans_id, vep_reference_build,
                 hgvs_expressions, vep_bases, civic_bases):
        self.civic_pos = civic_pos
        self.vep_pos = vep_pos
        self.civic_chrom = civic_chrom
        self.vep_chrom = vep_chrom
        self.vep_hgvs_expressions = vep_hgvs_expressions
        self.ensembl_trans_id = ensembl_trans_id # civic representative_transcript
        self.ensembl_trans_id2 = ensembl_trans_id2 # civic representative_transcript2
        self.reference_build = reference_build
        self.vep_ensembl_trans_id = vep_ensembl_trans_id # VEP annotation
        self.vep_reference_build = vep_reference_build # VEP annotation
        self.hgvs_expressions = hgvs_expressions
        self.vep_bases = vep_bases
        self.civic_bases = civic_bases
        self.same = False
        if len(self.hgvs_expressions) > 0:
            self.same = self.compare()
        if len(self.hgvs_expressions) == 0 \
                or not self.same: # try comparing only representative transcript if needed
            if self.ensembl_trans_id:
                self.same_weak = self.same_variant(self.ensembl_trans_id)
                if not self.same_weak \
                    and self.ensembl_trans_id2:
                    self.same_weak = self.same_variant(self.ensembl_trans_id2)
                if self.same_weak:
                    self.same = self.same_bases()


    @classmethod
    def lifting_over(cls, chrom, pos):
        '''
            Convert positions so both are GRCh38
        '''
        # add chr prefix for liftover
        if not chrom.startswith('chr'):
            chrom = 'chr' + chrom
        lo = LiftOver('hg19', 'hg38')
        results = lo.convert_coordinate(chrom,
                                        pos)
        if not results:
            return False
        target_chromosome, target_pos, target_strand, conversion_chain_score = results[0]
        if len(results) > 1:
            log.warning('position maps to multiple genomic targets in GRCh38. skipping annotation... ' + str(chrom) + ' ' + str(pos))
            return False
        return target_pos


    def convert_position(self):
        '''
            Convert positions so both are GRCh38 (unless both are already GRCh37)
        '''
        # skip if both GRCh37 of GRCh38
        if self.reference_build == self.vep_reference_build:
            return self.civic_pos, self.vep_pos
        # convert is only one GRCh38
        elif self.reference_build == 'GRCh37':
            civic_pos = self.lifting_over(self.civic_chrom, self.civic_pos)
            return civic_pos, self.vep_pos
        elif self.vep_reference_build == 'GRCh37':
            vep_pos = self.lifting_over(self.vep_chrom, self.vep_pos)
            return self.civic_pos, vep_pos
    
    
    def same_bases(self):
        '''
            Compare ref and alt bases. Converts None to
            empty string for Civic bases. This search is not
            ideal because VEP will shift only protein the the
            3' end but our variants are left aligned. This can be
            helpful for variants with unambiguous locations.
        '''
        if self.civic_chrom and self.vep_chrom:
            civic_pos, vep_pos = self.convert_position()
            if  civic_pos == vep_pos \
                    and civic_pos \
                    and vep_pos:
                if not self.civic_bases['ref']:
                    self.civic_bases['ref'] = ''
                if not self.civic_bases['alt']:
                    self.civic_bases['alt'] = ''
                if self.civic_bases['ref'].upper() == self.vep_bases['ref'].upper() \
                        and self.civic_bases['alt'].upper() == self.vep_bases['alt'].upper():
                    return 'weak'
        return False
        
        
    def compare(self):
        '''
            Test if any HGVS expresssions match. Allows for older-version
            but identical trancript cDNA or protein sequence.
        '''
        for vep_hgvs in self.vep_hgvs_expressions:
            if self.same_hgvs_expressions(vep_hgvs):
                civic_hgvs = self.same_hgvs_expressions(vep_hgvs)
                civic_hgvs_expression_trans = civic_hgvs.split(':')[0]
                if civic_hgvs_expression_trans != '':
                    if self.same_variant(civic_hgvs_expression_trans,
                                         vep_ensembl_trans_id=vep_hgvs.split(':')[0]):
                        return True
        return False


    @classmethod
    def query_ensembl(cls, ensembl_trans_id, reference_build, type='cdna'):
        '''
            get fasta record from ensembl.
            Build matches "VEP_version" in genome json
        '''
        if reference_build == 'GRCh38':
            url = 'https://rest.ensembl.org/sequence/id/' \
                    + ensembl_trans_id \
                    + '?type=' + type + ';content-type=text/x-fasta'
        elif reference_build == 'GRCh37':
            url = 'https://grch37.rest.ensembl.org/sequence/id/' \
                    + ensembl_trans_id \
                    + '?type=' + type + ';content-type=text/x-fasta'
        else:
            log.error('genome build not an option for transcript search ' + reference_build)
            sys.exit(1)
        try:
            response = requests.get(url,
                                    headers={ "Content-Type" : "text/x-fasta"})
        except requests.exceptions.SSLError:
            time.sleep(5)
            try:
                response = requests.get(url,
                                        headers={ "Content-Type" : "text/x-fasta"})
            except requests.exceptions.SSLError:
                log.warning('Failed to wait long enough between responses and Max retries exceeded with url  for ' + ensembl_trans_id)
                return False
        # internal server error
        if response.status_code == 500:
            log.warning(url)
            log.warning('Failed to get response with server side error status code ' + str(response.status_code) + ' for ' + ensembl_trans_id)
            return False
        # transcript not listed
        if response.status_code == 400:
            return False
        assert response.ok, 'Failed to get response from ensembl ' + str(response.status_code) + ' for ' + ensembl_trans_id
        sequence = ''.join(response.text.split('\n')[1:])
        return sequence


    def same_variant(self, ensembl_trans_id, vep_ensembl_trans_id=False):
        '''
            Test that the transcript or protein is the same for both versions.
            If CIVIC or VEP transcript is not found in either database return None.
        '''
        if not vep_ensembl_trans_id:
            vep_ensembl_trans_id = self.vep_ensembl_trans_id
        cdna = Transcripts.query_ensembl(ensembl_trans_id, self.reference_build,
                                         type='cdna')
        protein = Transcripts.query_ensembl(ensembl_trans_id, self.reference_build,
                                            type='protein')
        if not cdna and not protein:
            return None
        vep_cdna = Transcripts.query_ensembl(vep_ensembl_trans_id, self.vep_reference_build,
                                             type='cdna')
        vep_protein = Transcripts.query_ensembl(vep_ensembl_trans_id, self.vep_reference_build,
                                                type='protein')
        if not vep_cdna and not vep_protein:
            return None
        if cdna == vep_cdna:
            return True
        if protein == vep_protein:
            return True
        return False


    @classmethod
    def lengthen_AA(cls, AAMutation):
        '''
            Lengthen to the three letter AA code
        '''
        AA_dict = {'Cys': 'C', 'Asp': 'D', 'Ser': 'S', 'Gln': 'Q', 'Lys': 'K',
            'Ile': 'I', 'Pro': 'P', 'Thr': 'T', 'Phe': 'F', 'Asn': 'N',
            'Gly': 'G', 'His': 'H', 'Leu': 'L', 'Arg': 'R', 'Trp': 'W',
            'Ala': 'A', 'Val':'V', 'Glu': 'E', 'Tyr': 'Y', 'Met': 'M',
            'Ter' : 'X'}
        lengthen_dict = {AA_dict[key]: key for key in AA_dict} # short to long
        long_mutation = ['' for AA in AAMutation]
        for i, AA in enumerate(AAMutation):
            if not AAMutation[i:i + 3] in AA_dict \
                    and AA in lengthen_dict:
                AA = lengthen_dict[AA]
            long_mutation[i] = AA
        return ''.join(long_mutation)


    def same_hgvs_expressions(self, vep_hgvs_expression):
        '''
            Compare expressions if transcript or protein matches.
        '''
        vep_c_p = vep_hgvs_expression.split(':')[-1]
        for hgvs_expression in self.hgvs_expressions:
            c_p = hgvs_expression.split(':')[-1]
            if c_p.startswith('p.'):
                c_p = Transcripts.lengthen_AA(c_p)
            if c_p == vep_c_p:
                return hgvs_expression
        return False


def in_civic(vep_hgvs_expressions,
             ensembl_gene_id, ensembl_transcript_id,
             vep_chrom, vep_pos, ref, alt,
             VEP_version):
    '''
        Returns the variant if variant is found in civic. Currently the
        transcript cDNA or translated Protein FASTA must match
        between the VEP annotated transcript and one of the civic HGVS
        transcripts. If that matches then the
        VEP HGVSc or HGVSp must match a civic hgvs_expressions
        suffix. This allows matches between civic GRCh37 annotations
        and VEP GRCh38 annotations (where the number of bases to
        the variant are the same in the genome builds). This type of
        match is logged as a 'hgvs_match'.
        
        If no HGVS expression exists in a CIVIC variant record
        than the CIVIC representative transcripts are compared to the
        VEP HGVS transcripts for a 'transcript_only_match'.
    '''
    entrez_id = ensembl_gene_id_entrez_id(ensembl_gene_id) # default '0'
    if entrez_id:
        gene = Civic_gene(entrez_id)
        if gene.variants:
            for variant in gene.variants:
                var = Civic_variant(variant)
                if len(var.variant_types) == 1:  # review calls with 1 variant type second
                    tran = Transcripts(var.civic_pos,
                                       vep_pos,
                                       var.chrom,
                                       vep_chrom,
                                       vep_hgvs_expressions,
                                       var.reference_build,
                                       ensembl_trans_id=var.representative_transcript,
                                       ensembl_trans_id2=var.representative_transcript2,
                                       vep_ensembl_trans_id=ensembl_transcript_id,
                                       vep_reference_build=VEP_version,
                                       hgvs_expressions=var.hgvs_expressions,
                                       vep_bases={'ref' : ref, 'alt' : alt},
                                       civic_bases={'ref' : var.reference_bases,
                                                    'alt' : var.variant_bases})
                    if tran.same:
                        if tran.same == 'weak':
                            return var, 'transcript_base_match'
                        return var, 'hgvs_match'
                    else: # review calls with 2+ variant types second
                        tran = Transcripts(var.civic_pos,
                                           vep_pos,
                                           var.chrom,
                                           vep_chrom,
                                           vep_hgvs_expressions,
                                           var.reference_build,
                                           ensembl_trans_id=var.representative_transcript,
                                           ensembl_trans_id2=var.representative_transcript2,
                                           vep_ensembl_trans_id=ensembl_transcript_id,
                                           vep_reference_build=VEP_version,
                                           hgvs_expressions=var.hgvs_expressions,
                                           vep_bases={'ref' : ref, 'alt' : alt},
                                           civic_bases={'ref' : var.reference_bases,
                                           'alt' : var.variant_bases})
                        if tran.same:
                            if tran.same == 'weak':
                                return var, 'transcript_base_match'
                            return var, 'hgvs_match'
    return False, False


def clean(entry):
    '''
        commas and semi-colons have meaning in VEP-style entries.
        The semi-colon is the sep for the INFO line and the comma
        is the sep for the VEP-style multi-allelic entry. replace
        these for saftey parsing
    '''
    entry = entry.replace(';', ' and ')
    entry = entry.replace(',', ' and ')
    return entry


def convert_numpy(x):
    '''
        Convert Numpy nan to blank
        '''
    if isinstance(x, float):
        if np.isnan(x):
            return ''
    return str(x)


def get_csqs(record, csq_columns):
    '''
        Get new INFO field results.
        '''
    alt_count = len(record.alts)
    csq_dicts = {}
    for i in range(alt_count):
        try:
            csq_line = record.info['CSQ'][i]
        except UnicodeDecodeError: # for names with accents and other unexpected characters (rare)
            line = str(record)
            csq_line = line.split('\t')[7].split('CSQ=')[1]
            csq_line = csq_line.split(';')[0]
        csq_line = csq_line.split(',')[i]
        csq_values = csq_line.split('|')
        csq_dict = dict(itertools.izip(csq_columns, csq_values))
        csq_dicts[i] = csq_dict
    return csq_dicts


def get_Civic(record, csq_columns, VEP_version):
    '''
        Get CIVIC results. Can't handle multi-allelic in
        present state
    '''
    csq_dicts = get_csqs(record, csq_columns)
    alt_count = len(record.alts)
    for i in range(alt_count):
        ensembl_gene_id = csq_dicts[i]['Gene']
        vep_hgvs_expressions = [csq_dicts[i]['HGVSc'], csq_dicts[i]['HGVSp']]
        if csq_dicts[i]['Feature_type'] == 'Transcript':
            ensembl_transcript_id = csq_dicts[i]['Feature']
        else:
            ensembl_transcript_id = False
        annotation = []
        alt = record.alts[i]
        var, match_strength = in_civic(vep_hgvs_expressions=vep_hgvs_expressions,
                                       ensembl_gene_id=ensembl_gene_id,
                                       ensembl_transcript_id=ensembl_transcript_id,
                                       vep_chrom=record.chrom,
                                       vep_pos=record.pos,
                                       ref=record.ref,
                                       alt=alt,
                                       VEP_version=VEP_version)
        if var:
            clinical_significances = ' & '.join([convert_numpy(x) for x in var.clinical_significances])
            drug_interaction_types = ' & '.join([convert_numpy(x) for x in var.drug_interaction_types])
            drug_names = ' & '.join([convert_numpy(x) for x in var.drug_names])
            disease_names = ' & '.join([convert_numpy(x) for x in var.disease_names])
            results = [var.name, var.civic_variant_id, var.civic_actionability_score,
                       clinical_significances, drug_interaction_types, drug_names,
                       disease_names, match_strength]
            results = [convert_numpy(x) for x in results]
            results = [clean(x) for x in results]
            annotation.append('|'.join(results))
    if len(annotation) == 0:
        return '|||||||'
    else:
        return ','.join(annotation)


def modify_header(bcf_in):
    '''
        Add new INFO field
    '''
    bcf_in.header.info.add(id='CIVIC', number='.',
                           type='String',
                           description='Actionability annotations from CIVIC. Format: variant_name|variant_id|actionability_score|clinical_significance|drug_interaction_type|drugs|disease|match_strength'
                           )
    return bcf_in


def modify_record(record, csq_columns, VEP_version):
    '''
        Add new INFO field to each record
    '''
    results = get_Civic(record, csq_columns, VEP_version)
    if results:
        record.info['CIVIC'] = results
    return record


def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
    '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


def write_vcf(bcf_in, vcf_out_file, csq_columns, VEP_version):
    '''
        Write out the download
    '''
    bcf_out = pysam.VariantFile(vcf_out_file, 'w', header=bcf_in.header)
    for record in bcf_in.fetch():
        record = modify_record(record, csq_columns, VEP_version)
        exit_status = bcf_out.write(record)
        if exit_status != 0:
            print(exit_status)


def main():
    '''
        Annotates files by adding information about the
        CIVIC entry for the gene annotated with HGVS notation
    '''
    vcf_file = sys.argv[1]
    vcf_out_file = sys.argv[2]
    VEP_version = sys.argv[3]
    bcf_in = read_vcf(vcf_file)
    bcf_in = modify_header(bcf_in)
    csq_columns = bcf_in.header.info['CSQ'].description.split()[-1].split('|') # grab the definitions
    write_vcf(bcf_in, vcf_out_file, csq_columns, VEP_version)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
