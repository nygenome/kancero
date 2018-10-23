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
# Version: 0.1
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


class Variant(object):
    '''
        VCF or BED file variant.
    '''
    def __init__(self, chrom, pos, ref=None, alt=None, record=None):
        self.chrom = chrom
        self.pos = pos
        self.ref = ref
        self.alt = alt
        self.record = record
        self.samples = self.record.samples.keys()
    
    
    def test_af(self):
        '''
            Test if AF > 0.01 in one germline database.
        '''
        for sample_name in self.samples:
            if self.record.samples[sample_name]['AF'] > 0.01:
                return True
        return False
    

    def make_key(self):
        '''
            Make a key because pysam currently fails
            to read index from non-compresssed VCF files.
        '''
        if self.test_af():
            self.key = '|'.join([str(x) for x in [self.chrom, self.pos,
                                                  self.ref, self.alt]])
            return self.key
        return False


def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
        '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


def add_filter_header(bcf_out,
                      id,
                      description):
    '''
        Add new FILTER field
    '''
    bcf_out.header.filters.add(id=id,
                               number=None,
                               type=None,
                               description=description)
    return bcf_out



def record_keys(germ_in):
    '''
        Record variants to compare to later.
    '''
    germs = set()
    for record in germ_in.fetch():
        for alt in record.alts:
            var = Variant(chrom=record.contig,
                          pos=record.pos,
                          ref=record.ref,
                          alt=alt,
                          record=record)
            if var.make_key():
                germs.update(set([var.key]))
    return germs


def is_germline(germs, var):
    '''
        Check if matching variant is in the GRM VCF.
    '''
    if var.make_key() in germs:
        return True
    return False


def filter_vcf(bcf_in, bcf_out, germs):
    '''
        Change filter column from PASS to GRM or
        add GRM to filters.
    '''
    for record in bcf_in.fetch():
        filters = record.filter.keys()
        filter = False
        for alt in record.alts:
            var = Variant(chrom=record.contig,
                          pos=record.pos,
                          ref=record.ref,
                          alt=alt)
            filter = False
            if is_germline(germs, var):
                filter = True
        if filter:
            if len(filters) == 1 and filters[0] == 'PASS':
                record.filter.clear()
            record.filter.add('GRM')
        exit_status = bcf_out.write(record)
        if exit_status != 0:
            print(exit_status)


def main():
    '''
        Change filter column from PASS to GRM or
        add GRM to filters.
    '''
    germ_file = sys.argv[1]
    vcf_file = sys.argv[2]
    out_file = sys.argv[3]
    assert os.path.isfile(germ_file), 'Failed to find germline VCF call file :' + germ_file
    assert os.path.isfile(vcf_file), 'Failed to find somatic VCF call file :' + vcf_file
    assert os.path.isdir(os.path.dirname(out_file)), 'Failed to find directory for ' + out_file
    germ_in = read_vcf(germ_file)
    germs = record_keys(germ_in)
    bcf_in = read_vcf(vcf_file)
    bcf_in = add_filter_header(bcf_in,
                               id='GRM',
                               description='Known germline variant')
    bcf_out = pysam.VariantFile(out_file, 'w', header=bcf_in.header)
    filter_vcf(bcf_in, bcf_out, germs)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()