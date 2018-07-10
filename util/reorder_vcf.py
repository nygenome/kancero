#!/usr/bin/env python2.7
# USAGE: reorder_vcf.py VCF_IN VCF_OUT NORMAL TUMOR
# DESCRIPTION: Print a VCF file with the sample order indicated in the 3rd
# and 4th arguments

import sys
import vcf
import pprint


def load_vcf(vcf_in):
    '''
        Load a VCF file as an object.
    '''
    vcf_reader = vcf.Reader(vcf_in)
    return vcf_reader


def reorder_column(vcf_file, vcf_out_file, normal, tumor):
    '''
        Order columns Normal and then Tumor
    '''
    rename = False
    if vcf_out_file == vcf_file:
        vcf_out_file = vcf_file + '_tmp.vcf'
        rename = True
    with open(vcf_out_file, 'w') as vcf_out:
        with open(vcf_file) as vcf_in:
            vcf_reader = load_vcf(vcf_in)
            #  ==============================
            #  enforce order but allow tool
            #  to use generic sample names
            #  ==============================
            print(vcf_reader.samples)
            if 'TUMOR' in vcf_reader.samples and \
                    'NORMAL' in vcf_reader.samples:
                normal = 'NORMAL'
                tumor ='TUMOR'
            #  ==============================
            #  order Normal, Tumor in header
            #  ==============================
            vcf_reader.samples = [normal, tumor]
            vcf_writer = vcf.Writer(vcf_out, vcf_reader)
            for record in vcf_reader:
                #  ==============================
                #  order Normal, Tumor in record
                #  ==============================
                record.samples = [record.samples[record._sample_indexes[normal]],
                                  record.samples[record._sample_indexes[tumor]]]
                vcf_writer.write_record(record)
    if rename:
        vcf_test_file = vcf_file + '_pre_reorder.vcf'
        shutil.copy(vcf_file, vcf_test_file) # temp copy to compare
        shutil.move(vcf_out_file, vcf_file)


#  =====================
#  Main
#  =====================
if __name__ == "__main__":
    vcf_file = sys.argv[1]
    vcf_out_file = sys.argv[2]
    normal = sys.argv[3]
    tumor = sys.argv[4]
    reorder_column(vcf_file, vcf_out_file, normal, tumor)

