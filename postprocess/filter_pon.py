#!/usr/bin/env python2.7
#	USAGE: python filter_pon.py GRM_FILE VCF_FILE OUT_FILE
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
    def __init__(self, chrom, pos, ref=None, alt=None):
        self.chrom = chrom
        self.pos = pos
        self.ref = ref
        self.alt = alt


    def make_key(self):
        '''
            Make a key because pysam currently fails
            to read index from non-compresssed VCF files.
        '''
        self.key = '|'.join([str(x) for x in [self.chrom, self.pos,
                                              self.ref, self.alt]])
        return self.key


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


def is_artifact(pon_in, var, threshold=2):
    '''
        Check if matching variant is in the GRM VCF.
        Requires that variant be in 2+ unique samples.
        Change the default threshold to change the required number
        of sample in the PON.
    '''
    pon_keys = set()
    print(var.chrom,
          var.pos - 1,
          var.pos + len(var.alt) - 1)
    for record in pon_in.fetch(var.chrom,
                                var.pos - 1,
                                var.pos + len(var.alt) - 1):
        for num, alt in enumerate(record.alts):
            if record.info['TotalUniqueSamples'] >= threshold:
                var = Variant(chrom=record.contig,
                              pos=record.pos,
                              ref=record.ref,
                              alt=alt)
                pon_keys.update(set([var.make_key()]))
    if var.make_key() in pon_keys:
        return True
    return False


def filter_vcf(bcf_in, bcf_out, pon_in):
    '''
        Change filter column from PASS to PON or
        add PON to filters.
    '''
    for record in bcf_in.fetch():
        filters = record.filter.keys()
        filter = False
        for num, alt in enumerate(record.alts):
            var = Variant(chrom=record.contig,
                          pos=record.pos,
                          ref=record.ref,
                          alt=alt)
            if is_artifact(pon_in, var):
                filter = True
        if filter:
            if len(filters) == 1 and filters[0] == 'PASS':
                record.filter.clear()
            record.filter.add('PON')
        exit_status = bcf_out.write(record)
        if exit_status != 0:
            print(exit_status)


def main():
    '''
        Change filter column from PASS to PON or
        add PON to filters.
    '''
    pon_file = sys.argv[1]
    vcf_file = sys.argv[2]
    out_file = sys.argv[3]
    assert os.path.isfile(pon_file), 'Failed to find PON VCF location file :' + pon_file
    assert os.path.isfile(vcf_file), 'Failed to find somatic VCF call file :' + vcf_file
    assert os.path.isdir(os.path.dirname(out_file)), 'Failed to find directory for ' + out_file
    pon_in = read_vcf(pon_file)
    bcf_in = read_vcf(vcf_file)
    bcf_in = add_filter_header(bcf_in,
                               id='PON',
                               description='Variant is in the panel of normals (PON)')
    bcf_out = pysam.VariantFile(out_file, 'w', header=bcf_in.header)
    filter_vcf(bcf_in, bcf_out, pon_in)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()