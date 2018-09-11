#!/usr/bin/env python2.7
# USAGE: header_blank_vcf.py VCF_IN FULL_VCF VCF_OUT
# DESCRIPTION: Print a VCF file header if a VCF file is blank
# Version 1.0


import sys
import os
import pysam


def is_empty(file):
    '''
        Test if file is empty.
    '''
    return os.stat(file).st_size == 0


def read_vcf(full_vcf_file):
    '''
        Read in VCF file.
    '''
    bcf_in = pysam.VariantFile(full_vcf_file)  # auto-detect input format
    return bcf_in


def write_vcf(bcf_in, vcf_out_file):
    '''
        Write out a header if VCF file is blank
    '''
    bcf_out = pysam.VariantFile(vcf_out_file, 'w', header=bcf_in.header)
    return True


#  =====================
#  Main
#  =====================
if __name__ == "__main__":
    vcf_file = sys.argv[1]
    full_vcf_file = sys.argv[2]
    vcf_out_file = sys.argv[3]
    if is_empty(vcf_file):
        bcf_in = read_vcf(full_vcf_file)
        write_vcf(bcf_in, vcf_out_file)

