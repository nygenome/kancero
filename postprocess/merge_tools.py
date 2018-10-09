#!/usr/bin/env python2.7
#	USAGE: python merge_prep.py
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
import collections
##########################################################################
##############                  Custom functions              ############
##########################################################################
class Naming(object):
    '''
        Split based on tumor or normal identity. Assumes id is
        <tool>_<sample_name>.
    '''
    
    def __init__(self, samples):
        self.samples = samples
        self.get_lists()
        self.get_originals()
    
    
    def get_lists(self):
        '''
            Make list of tumor-only and normal-only sample names
        '''
        self.normal_samples = self.samples[::2]
        self.tumor_samples = self.samples[1::2]
        self.pairs = [sample_name for sample_name in zip(self.normal_samples, self.tumor_samples)]


    def get_originals(self):
        '''
            get original sample names
        '''
        normal = self.samples[0]
        tumor = self.samples[1]
        self.normal = '_'.join(normal.split('_')[1:])
        self.tumor = '_'.join(tumor.split('_')[1:])


class Variant(Naming):
    '''
        Import a pysam record. and write out from record.
        The class allows editing of fixed elements like 
        the min number of samples in the VCF.
    '''
    
    def __init__(self, record, samples):
        self.record = record
        self.line = str(record)
        self.samples = samples
        Naming.__init__(self, self.samples)
        self.parts = self.line.split('\t')
        # VCF columns
        self.chrom = self.parts[0]
        self.pos = self.parts[1]
        self.id = self.parts[2]
        self.ref = self.parts[3]
        self.alts = self.parts[4]
        self.qual = self.parts[5]
        self.filters = self.parts[6]
        self.info = self.parts[7]
        self.format = ':'.join([key for key in self.get_uniq_keys()])
        self.find_tools()


    def replace_empty(self, value, sep=','):
        '''
            Test if a format field is not empty. In pysam this will be
            a tuple with None as the only value.
        '''
        if isinstance(value, tuple):
            if len(value) == 1 and value[0] == None:
                return '.'
        elif value == None:
            return '.'
        if isinstance(value, collections.Iterable) or isinstance(value, tuple):
            joined = []
            for i in value:
                if i == None:
                    joined.append('')
                else:
                    joined.append(str(i))
            return sep.join(joined)
        return str(value)


    def not_empty(self, value):
        '''
            Test if a format field is not empty. In pysam this will be
            a tuple with None as the only value.
        '''
        if isinstance(value, tuple):
            if len(value) == 1 and value[0] == None:
                return False
        if value == None:
            return False
        if value == '.':
            return False
        return True
                
                
    def find_tools(self):
        '''
            Return list of samples with keys
        '''
        self.final_normal_samples = []
        self.final_tumor_samples = []
        for pair in self.pairs:
            found_keys = []
            for sample_name in pair:
                found_keys += [key for key in self.uniq_keys if self.not_empty(self.record.samples[sample_name][key])]
            if len(found_keys) > 0:
                self.final_normal_samples.append(pair[0])
                self.final_tumor_samples.append(pair[1])



    def find_keys(self, record, sample_name):
        '''
            Return list of keys with values
        '''
        format_keys = record.samples[sample_name].keys()
        found_keys = [key for key in format_keys if self.not_empty(record.samples[sample_name][key])]
        return found_keys


    def get_uniq_keys(self):
        '''
            Return a key/value pairs for any key with a value for on tool's results.
        '''
        seen = set()
        seen_add = seen.add
        found_keys = reduce(list.__add__,
                            [self.find_keys(self.record, sample_name) for sample_name in self.samples],
                            [])
        self.uniq_keys = [key for key in found_keys if not (key in seen or seen_add(key))]
        return self.uniq_keys
    
    
    def reduce_samples(self, samples):
        '''
            Find all keys with a value for any sample. Return '.' for missing values.
        '''
        uniq_keys = self.get_uniq_keys()
        sample_result = []
        for sample_name in samples:
            sample_result.append(':'.join([self.replace_empty(self.record.samples[sample_name][key]) for key in uniq_keys if sample_name.split('_')[0] == key.split('_')[0]]))
        return ':'.join(sample_result)

    
    def write(self):
        '''
            Return a reformatted string from a pysam object.
        '''
        line = [self.chrom,
                self.pos,
                self.id,
                self.ref,
                self.alts,
                self.qual,
                self.filters,
                self.info,
                self.format]
        line += [self.reduce_samples(self.final_normal_samples)]
        line += [self.reduce_samples(self.final_tumor_samples)]
        self.new_line = '\t'.join(line) + '\n'
        return self.new_line


def load_header(bcf_in):
    '''
        Load a VCF file header as a list of lines.
    '''
    header = '\n'.join(str(bcf_in.header).split('\n')[:-1])
    return header



def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
        '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in




def vcf_writer(header, bcf_in, vcf_out_file):
    '''
        Write out the VCF file with corrected information
    '''
    with open(vcf_out_file, 'w') as vcf_out:
        for line in header[:-1]:
            vcf_out.write(line)
        samples = [sample_name for sample_name in bcf_in.header.samples]
        names = Naming(samples)
        vcf_out.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT',
                       'QUAL', 'FILTER', 'INFO', 'FORMAT',
                       names.normal, names.tumor]) + '\n')
        for record in bcf_in.fetch():
            line = Variant(record, samples).write()
            vcf_out.write(line)


def main():
    '''
        Prepare the VCF file for merging by:
        1) Split MNV records to one line per nucleotide
    '''
    #  ==========================
    #  Input variables
    #  ==========================
    vcf_in = sys.argv[1]
    vcf_out_file = sys.argv[2]
    
    assert os.path.isfile(vcf_in), 'Failed to find caller VCF call file :' + vcf_in
    assert os.path.isdir(os.path.dirname(vcf_out_file)), 'Failed to find directory for ' + vcf_out_file
    #  ==========================
    #  Run prep
    #  ==========================
    vcf_reader = read_vcf(vcf_in)
    header = load_header(vcf_reader)
    vcf_writer(header, vcf_reader, vcf_out_file)



##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################


if __name__ == '__main__':
    main()