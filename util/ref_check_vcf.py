#!/usr/bin/env python2.7
#
#   USAGE: ref_check_vcf.py FA2BIT VCF
#   DESCRIPTION: Script to Compare REF value in a VCF to the reference FASTA file.
#   Corrects lines where the reference does not match the FASTA file.
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0
# Author: Jennifer M Shelton, Nicolas Robine
##################### /COPYRIGHT ###############################################
################################################################################
import os
import sys
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
import argparse
import pandas as pd
import numpy as np
import py2bit
import pysam


def bad_base(contig, pos, ref, twobit):
    '''
        Get base in Reference FASTA.
    '''
    start = pos - 1
    end = start + len(ref)
    euref = twobit.sequence(contig, start, end)
    if euref == ref:
        return False
    else:
        return euref


def resolve_ref(vcf_file, vcf_out_file, fa2bit):
    '''
        Compare REF value in a VCF to the reference FASTA file.
        Return a corrected line if needed.
    '''
    #  =====================
    #  generate 2bit
    #  =====================
    # open and store soft masked regions
    twobit = py2bit.open(fa2bit, True)
    #  =====================
    #  test if renaming should occur
    #  =====================
    rename = False
    if vcf_out_file == vcf_file:
        vcf_out_file = vcf_file + '_tmp.vcf'
        rename = True
    #  =====================
    #  Read in VCF file
    #  =====================
    # auto-detect input format
    bcf_in = pysam.VariantFile(vcf_file)
    #  =====================
    #  Write out VCF
    #  =====================
    bcf_out = pysam.VariantFile(vcf_out_file, 'w', header=bcf_in.header)
    for record in bcf_in.fetch():
        replace = bad_base(record.contig, record.pos, record.ref, twobit)
        if replace:
            record.ref = replace
        exit_status = bcf_out.write(record)
        if exit_status != 0:
            print('exit_status', exit_status)
    #  =====================
    #  rename output VCF
    #  =====================
    if rename:
        vcf_test_file = vcf_file + '_pre_corrected_ref.vcf'
        shutil.copy(vcf_file, vcf_test_file) # temp copy to compare
        shutil.move(vcf_out_file, vcf_file)
    #  =====================
    #  close functions
    #  =====================
    bcf_in.close()
    bcf_out.close()


def main():
    '''
    Script to Compare REF value in a VCF to the reference FASTA file.
    '''
    fa2bit  = sys.argv[1]
    vcf_file  = sys.argv[2]
    vcf_out_file = sys.argv[3]
    resolve_ref(vcf_file, vcf_out_file, fa2bit)
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()

