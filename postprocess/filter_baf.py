#!/usr/bin/env python2.7
#	USAGE: python filter_baf.py VCF OUT
#   DESCRIPTION: Filter VCF for lines with a rsID in the Existing variation annotation from VEP
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2019) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 0.1
# Author: Kanika Arora (karora@nygenome.org) and Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
import pysam
import itertools
##########################################################################
##############                  Custom functions              ############
##########################################################################


def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
        '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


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


def get_dbsnp_rs(Existing_variation):
    '''
        Remove Cosmic IDs and split by comma.
        '''
    ids = Existing_variation.split('&')
    good_ids = [id for id in ids if id.startswith('rs')]
    return good_ids


def get_rsID(csq_dicts):
    '''
        Get dbSNP annotation.
    '''
    dbSNP_RSs = get_dbsnp_rs(csq_dicts['Existing_variation'])
    return dbSNP_RSs


def filter_novel(record, csq_columns):
    '''
        Filter rows that do not include
        variants found in dbSNP or that do not
        have a 'HIGH' or 'MODERATE' impact.
    '''
    csq_dicts = get_csqs(record, csq_columns)
    for i, alt in enumerate(record.alts):
        dbSNP_RSs = get_rsID(csq_dicts[i])
        if len(dbSNP_RSs) > 0:
            print(dbSNP_RSs)
            return True
        impact = csq_dicts[i]['IMPACT']
        if impact in ['HIGH', 'MODERATE']:
            return True
    return False


def write_file(bcf_in, vcf_out_file, csq_columns):
    '''
        Write out the header
        '''
    #  =====================
    #  Write out split VCF
    #  =====================
    bcf_out = pysam.VariantFile(vcf_out_file, 'w', header=bcf_in.header)
    for record in bcf_in.fetch():
        if filter_novel(record, csq_columns):
            exit_status = bcf_out.write(record)
            if exit_status != 0:
                print(exit_status)
    return True


def main():
    '''
        Filter VCF for lines with a dbSNP rsID
    '''
    #  ==========================
    #  Input variables
    #  ==========================
    vcf_file = sys.argv[1]
    vcf_out_file = sys.argv[2]
    assert os.path.isfile(vcf_file), 'Failed to find VCF file :' + vcf_file
    assert os.path.isdir(os.path.dirname(vcf_out_file)), 'Failed to find directory for ' + vcf_out_file
    #  ==========================
    #  Run filter
    #  ==========================
    bcf_in = read_vcf(vcf_file)
    csq_columns = get_csq_columns(bcf_in)
    write_file(bcf_in, vcf_out_file, csq_columns)



##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################


if __name__ == '__main__':
    main()
