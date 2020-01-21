#!/usr/bin/env python2.7
#	USAGE: python filter_vcf.py GRM_FILE VCF_FILE OUT_FILE
#   DESCRIPTION:
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 0.2
# Author: Kanika Arora (karora@nygenome.org) and Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
import logging as log
import pysam
##########################################################################
##############                  Custom functions              ############
##########################################################################


def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
    '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


def is_germline(germ_in, record, alt):
    '''
        Check if matching variant is in the GRM VCF.
    '''
    for germ_record in germ_in.fetch(record.contig, record.pos - 1, record.pos):
        if germ_record.ref == record.ref:
            for alt_index, germ_alt in enumerate(germ_record.alts):
                if germ_alt == alt:
                    return True
    return False


def filter_vcf(bcf_in, bcf_out, germ_in):
    '''
        Keep only sites that are PASS in the filter
        column and are represented in dbSNP.
    '''
    for record in bcf_in.fetch():
        filters = record.filter.keys()
        filter = True
        for alt in record.alts:
            if is_germline(germ_in, record, alt):
                filter = False
        if not filter:
            if (len(filters) == 1 and (filters[0] == 'PASS')) or (len(filters) == 0):
                exit_status = bcf_out.write(record)
                if exit_status != 0:
                    print(exit_status)


def main():
    '''
        Only print records that are in dbSNP and PASS filters.
    '''
    germ_file = sys.argv[1]
    vcf_file = sys.argv[2]
    out_file = sys.argv[3]
    assert os.path.isfile(germ_file), 'Failed to find germline database VCF file :' + germ_file
    assert os.path.isfile(vcf_file), 'Failed to find germline VCF call file :' + vcf_file
    assert os.path.isdir(os.path.dirname(out_file)), 'Failed to find directory for ' + out_file
    germ_in = read_vcf(germ_file)
    bcf_in = read_vcf(vcf_file)
    bcf_out = pysam.VariantFile(out_file, 'w', header=bcf_in.header)
    filter_vcf(bcf_in, bcf_out, germ_in)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
