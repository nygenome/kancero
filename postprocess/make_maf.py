
#!/usr/bin/env python
#	USAGE: python make_maf.py VCF MAF LIBRARY GENOME
#   DESCRIPTION: Makes MAF file from VCF file.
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
import pandas as pd
import itertools
import mygene
import argparse
##########################################################################
##############                  Custom functions              ############
##########################################################################


def ensembl_gene_id_entrez_id(ensembl_gene_id):
    '''
        Returns entrez id from ensemble.
        False is used for regions that do not
        correspond to a gene region or Ensembl ID
    '''
    entrez_id = 0
    if ensembl_gene_id != '':
        mg = mygene.MyGeneInfo()
        results = mg.query(ensembl_gene_id)
        try:
            entrez_id = str(results['hits'][0]['entrezgene'])
        except (KeyError, IndexError):
            sys.stderr.write('WARNING: entrezgene not found for ' + str(ensembl_gene_id) + ' in ' + str(results) + '\n')
    return entrez_id


def get_csq_columns(bcf_in):
    '''
        get column names from the bar
        separated CSQ VEP annotation 
        results. CSQ are Consequence 
        annotations from Ensembl VEP.
    '''
    csq_columns = bcf_in.header.info['CSQ'].description.split()[-1].split('|') # grab the definitions
    return csq_columns


def get_csqs(record, csq_columns):
    '''
        Get new INFO field results.
    '''
    alt_count = len(record.alts)
    csq_values = []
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


def group_mnv(record):
    '''
        Convert inhouse MNV and SNV type to GDC-like calls.
        This does not work for multiple alts.
        Only the first alt will be considered because
        type only takes one value.
    '''
    if record.info['TYPE'] == 'SNV':
        record.info['TYPE'] = 'SNP'
    elif record.info['TYPE'] == 'MNV':
        if len(record.ref) == 2 \
                and len(record.alts[0]) == 2:
            record.info['TYPE'] = 'DNP'
        elif len(record.ref) == 3 \
                and len(record.alts[0]) == 3:
            record.info['TYPE'] = 'TNP'
        elif len(record.ref) > 3 \
                and len(record.alts[0]) > 3 \
                and len(record.ref) == len(record.alts[0]):
            record.info['TYPE'] = 'ONP'
    return record



def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
    '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


def make_row(record, csq_columns, bcf_in, library,
             normal, tumor, VEP_version='GRCH38'):
    '''
        Fill in MAF row
    '''
    #  =======================
    #  Get VEP annotation
    #  =======================
    csq_dicts = get_csqs(record, csq_columns)
    cosmic_resistance_annotation = {}
    if normal == bcf_in.header.samples[1]:
        normal_index = 1
        tumor_index = 0
    elif tumor == bcf_in.header.samples[1]:
        normal_index = 0
        tumor_index = 1
    
    for i, alt in enumerate(record.alts):
        if csq_dicts[i]['SYMBOL_SOURCE'] == 'HGNC':
            hugo = csq_dicts[i]['SYMBOL']
        else:
            hugo = 'Unknown'
        ensembl_gene_id = csq_dicts[i]['Gene']
        entrez_id = ensembl_gene_id_entrez_id(ensembl_gene_id) # default '0'
        center = 'NYGenome'
        ncbi_build = VEP_version
        chrom = record.chrom
        if record.info['TYPE'] == 'DEL':
            start = record.pos + 1 # skip anchor base
        else:
            start = record.pos
        # get end position for 1-based inclusive coordinates
        if record.info['TYPE'] == 'SNP':
            end = record.pos
        if record.info['TYPE'] == 'INS':
            end = record.pos + 1
        elif record.info['TYPE'] == 'DEL':
            end = (record.pos + 1) + len(record.ref) - len(alt) - 1 # add one to skip anchor
        else:
            end = record.pos + len(record.ref) - 1
        strand = '+'
        variant_classification = csq_dicts[i]['Consequence']
        record = group_mnv(record)
        variant_type = record.info['TYPE']
        if record.info['TYPE'] == 'INS':
            reference_allele = '-'
            Tumor_Seq_Allele1 = '-'
            Tumor_Seq_Allele2 = alt[1:]
        elif record.info['TYPE'] == 'DEL':
            reference_allele = record.ref[1:]
            Tumor_Seq_Allele1 = record.ref[1:]
            Tumor_Seq_Allele2 = '-'
        else:
            reference_allele = record.ref
            Tumor_Seq_Allele1 = record.ref
            Tumor_Seq_Allele2 = alt
        if csq_dicts[i]['Existing_variation'].startswith('rs'):
            dbSNP_RS = csq_dicts[i]['Existing_variation']
        else:
            dbSNP_RS = ''
        dbSNP_Val_Status = 'bySubmitter'
        Tumor_Sample_Barcode = bcf_in.header.samples[tumor_index]
        Matched_Norm_Sample_Barcode = bcf_in.header.samples[normal_index]
        Match_Norm_Seq_Allele1 = ''
        Match_Norm_Seq_Allele2 = ''
        Tumor_Validation_Allele1 = ''
        Tumor_Validation_Allele2 = ''
        Match_Norm_Validation_Allele1 = ''
        Match_Norm_Validation_Allele2 = ''
        Verification_Status = 'Unknown'
        Validation_Status = 'Untested'
        Mutation_Status = 'Somatic'
        Sequencing_Phase = 'Phase_I'
        Sequence_Source = library
        Validation_Method = 'none'
        Score = ''
        BAM_file= ''
        Sequencer = 'Illumina'
        if 'AD' in record.samples[bcf_in.header.samples[1]].keys() \
                and 'AD' in record.samples[bcf_in.header.samples[0]].keys():
            t_alt_count = record.samples[bcf_in.header.samples[tumor_index]]['AD'][1]
            t_ref_count = record.samples[bcf_in.header.samples[tumor_index]]['AD'][0]
            n_alt_count = record.samples[bcf_in.header.samples[normal_index]]['AD'][1]
            n_ref_count = record.samples[bcf_in.header.samples[normal_index]]['AD'][0]
        else:
            t_alt_count = ''
            t_ref_count = ''
            n_alt_count = ''
            n_ref_count = ''
        HGVSc = csq_dicts[i]['HGVSc']
        HGVSp = csq_dicts[i]['HGVSp']
        HGVSp_Short = ''
        line = [hugo, entrez_id, center, ncbi_build, chrom, start, end, strand,
                variant_classification, variant_type, reference_allele,
                Tumor_Seq_Allele1, Tumor_Seq_Allele2, dbSNP_RS,
                dbSNP_Val_Status, Tumor_Sample_Barcode,
                Matched_Norm_Sample_Barcode, Match_Norm_Seq_Allele1,
                Match_Norm_Seq_Allele2, Tumor_Validation_Allele1,
                Tumor_Validation_Allele2,
                Match_Norm_Validation_Allele1, Match_Norm_Validation_Allele2,
                Verification_Status, Validation_Status, Mutation_Status,
                Sequencing_Phase,
                Sequence_Source, Validation_Method, Score, BAM_file,
                Sequencer, t_alt_count, t_ref_count,
                n_alt_count, n_ref_count, HGVSc, HGVSp, HGVSp_Short]
        joined_line = '\t'.join([str(x) for x in line]) + '\n'
        yield joined_line


def write_file(bcf_in, out, csq_columns, library,
               normal, tumor, VEP_version):
    '''
        Write out the header
    '''
    with open(out, 'w') as o:
        header = ['Hugo_Symbol', 'Entrez_Gene_Id', 'Center', 'NCBI_Build', 'Chromosome', 'Start_Position', 'End_Position', 'Strand', 'Variant_Classification', 'Variant_Type', 'Reference_Allele', 'Tumor_Seq_Allele1', 'Tumor_Seq_Allele2', 'dbSNP_RS', 'dbSNP_Val_Status', 'Tumor_Sample_Barcode', 'Matched_Norm_Sample_Barcode', 'Match_Norm_Seq_Allele1', 'Match_Norm_Seq_Allele2', 'Tumor_Validation_Allele1', 'Tumor_Validation_Allele2', 'Match_Norm_Validation_Allele1', 'Match_Norm_Validation_Allele2', 'Verification_Status', 'Validation_Status', 'Mutation_Status', 'Sequencing_Phase', 'Sequence_Source', 'Validation_Method', 'Score', 'BAM_file', 'Sequencer', 't_alt_count', 't_ref_count', 'n_alt_count', 'n_ref_count', 'HGVSc', 'HGVSp', 'HGVSp_Short']
        o.write('\t'.join(header) + '\n')
        for record in bcf_in.fetch():
            for alt_line in make_row(record, csq_columns, bcf_in, library,
                                     normal, tumor, VEP_version='GRCH38'):
                o.write(alt_line)



def main():
    '''
        Script to make MAF file from VEP annotated VCF files
    '''
    ######################################################################
    ############        Get commandline arguments             ############
    ######################################################################
    parser = argparse.ArgumentParser(
                                     description='DESCRIPTION: Takes in a VCF \
                                     file and returns a MAF. Command-line \
                                     options that may be omitted (i.e. are NOT \
                                     required) are shown in square brackets.')
                                     #    Documentation parameters
    #    Parameter options
    parser.add_argument('-v', '--vcf',
                     dest='vcf_file',
                     help='Annotated VCF file')
    parser.add_argument('-m', '--maf',
                     dest='maf',
                     help='MAF output file')
    parser.add_argument('-l', '--library',
                     dest='library',
                     help='Sequence library type',
                     choices=['WGS', 'Exome'])
    parser.add_argument('-vep', '--vep-version',
                     dest='VEP_version',
                     help='VEP genome version',
                     choices=['GRCh37', 'GRCh38'])
    parser.add_argument('-t', '--tumor',
                     dest='tumor',
                     help='Tumor sample name')
    parser.add_argument('-n', '--normal',
                        dest='normal',
                        help='Normal sample name')
    args = parser.parse_args()
    assert os.path.isfile(args.vcf_file), 'Failed to find caller VCF call file :' + args.vcf_file
    assert os.path.isdir(os.path.dirname(args.maf)), 'Failed to find directory for ' + args.maf
    bcf_in = read_vcf(args.vcf_file)
    csq_columns = get_csq_columns(bcf_in)
    write_file(bcf_in, args.maf, csq_columns, args.library,
               args.normal, args.tumor, args.VEP_version)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
