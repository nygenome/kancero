# USAGE : python2.7 remove_col_prefix.py file
# DESCRIPTION : remove chr from first column in a space separated file.
# Replaces original file.
import vcf
#from shutil import move
#from tempfile import NamedTemporaryFile
#import pandas as pd
#import sys
#import csv

#pileup_file = sys.argv[1]
#
#
#import vcf
vcf_file='/gpfs/commons/datasets/old-nygc-resources/Somatic_Pipelines/FACETs_v0.5.2/dbsnp_137--1000Gp3.snv.union.uniq.vcf'
vcf_out_file='/gpfs/commons/datasets/old-nygc-resources/Somatic_Pipelines/FACETs_v0.5.2/dbsnp_137--1000Gp3.snv.union.uniq_chr.vcf'

def load_vcf(vcf_in):
    '''
        Load a VCF file as an object.
        '''
    vcf_reader = vcf.Reader(vcf_in)
    return vcf_reader


def change_chrom(vcf_file):
    '''
        Change chromosome prefix for a headerless VCF file.
    '''
    with open(vcf_file) as vcf_in:
        vcf_reader = load_vcf(vcf_in)
        with open(vcf_out_file, 'w') as tmp:
            vcf_writer = vcf.Writer(tmp, vcf_reader)
            for record in vcf_reader:
                print(record.CHROM)
                record.CHROM =  'chr' + record.CHROM
                print(record.CHROM)
                vcf_writer.write_record(record)

change_chrom(vcf_file)
