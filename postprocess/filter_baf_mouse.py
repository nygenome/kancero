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
import numpy as np
from collections import Counter
import pandas as pd
import itertools
##########################################################################
##############                  Custom functions              ############
##########################################################################

# run through pre-filtered VARs (filtered to vars that exist in mouse dbSNP)
# randomly remove all vars that do not have High impact and that are not on genes in CGC


class VCF():
    
    def __init__(self):
        '''
            Load VCF and backup
        '''
#        self.cosmic_census_file = cosmic_census_file
        self.vcf_backup = self.load_utf_backup(self.vcf_file)
        self.bcf_in = self.read_vcf(self.vcf_file)
        self.open_out()
        self.set_csq_columns()
#        super().__init__(csq_columns=self.csq_columns,
#                         cosmic_census_file=self.cosmic_census_file)
    def open_out(self):
        ''' Open VCF file for writing to'''
        self.bcf_out = pysam.VariantFile(self.out_file, 'w', header=self.bcf_in.header)

    def read_vcf(self, vcf_file):
        '''
        Read in annotated VCF file.
        '''
        bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
        return bcf_in
    
    def find_header(self, vcf_file):
        '''
            Get VCF header line numbers (because pandas can't skip
            based on > 1 character words. ## is a comment in VCF but
            # can occur in the VCF INFO fields.
        '''
        try:
            with open(vcf_file) as vcf:
                for i, line in enumerate(vcf):
                    if line.startswith('#'):
                        last = i
        except UnicodeDecodeError:
            with open(vcf_file, encoding='latin-1') as vcf:
                for i, line in enumerate(vcf):
                    if line.startswith('#'):
                        last = i
        return last + 1
    
    def load_utf_backup(self, vcf_file, germ=False):
        '''
            Load searchable VCF for lines that are not ASCII.
        '''
        last = self.find_header(vcf_file)
        if germ:
            header = ['chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'INFO', 'format', 'normal']
        else:
            header = ['chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'INFO', 'format', 'normal', 'tumor']
        try:
            data = pd.read_csv(vcf_file, skiprows=last, sep='\t',
                               names=header, encoding = 'utf8', dtype = {'chrom' : str})
        except UnicodeDecodeError:
            data = pd.read_csv(vcf_file, skiprows=last, sep='\t',
                               names=header, encoding = 'latin-1', dtype = {'chrom' : str})
        return data

    def set_csq_columns(self, source='CSQ'):
        '''
            get column names from the bar
            separated CSQ VEP annotation
            results. CSQ are Consequence
            annotations from Ensembl VEP.
        '''
        if source == 'CSQ':
            self.csq_columns = self.bcf_in.header.info[source].description.split()[-1].split('|') # grab the definitions
        else:
            self.csq_columns = self.bcf_in.header.info[source].description.split('Format: ')[-1].lstrip().split('|') # grab the definitions

    def get_csqs(self, record, source='CSQ'):
        '''
            Get new INFO field results. Works with (python3). Skip lines starting with '#' for vcf backup.
            Because # can occur in info lines from VEP it can't be used as a comment character
        '''
        alt_count = len(record.alts)
        csq_values = []
        csq_dicts = {}
        for i in range(alt_count):
            try:
                csq_line = record.info[source][i]
            except UnicodeDecodeError: # for CSQ results with accents and other unexpected non-ascii characters (rare)
                line_data = self.vcf_backup[(self.vcf_backup.chrom == record.chrom)
                                       & (self.vcf_backup.pos == record.pos)
                                       & (self.vcf_backup.ref == record.ref)
                                       & (self.vcf_backup.alt == ','.join(record.alts))]
                csq_line = line_data.INFO.values.tolist()[0].split(source + '=')[1]
                csq_line = csq_line.split(';')[0]
            csq_line = csq_line.split(',')[i]
            csq_values = csq_line.split('|')
            try:
                # Works with (python2)
                csq_dict = dict(itertools.izip(self.csq_columns, csq_values))
            except AttributeError:
                # Works with (python3)
                csq_dict = dict(zip(self.csq_columns, csq_values))
            csq_dicts[i] = csq_dict
        return csq_dicts


class Novel(VCF):
    '''
        Load and query germline mutations.
    '''
    def __init__(self, vcf_file, cosmic_census_file, out_file):
        self.vcf_file = vcf_file
        self.out_file = out_file
        self.cosmic_census_file = cosmic_census_file
        super().__init__()
        self.load_cgc()
    
    def load_cgc(self):
        self.cosmic_census = pd.read_csv(self.cosmic_census_file, dtype={'Tier': str})
    
    def lookup(self, gene):
        '''search the CGC-table for a gene (using mouse ortholog)'''
        if gene in self.cosmic_census['Gene Symbol'].values:
            self.tier = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                               'Tier'].values[0]

    def check_tier(self, i, record):
        '''
            Get the tier for any gene with an ortholog in the CGC.
        '''
        gene = self.csq_dicts[i]['SYMBOL']
        self.tier = self.lookup(gene)
    
    def filter_novel(self, i, record):
        '''
            Lines are kept if they have:
            'HIGH' or 'MODERATE' impact and
            the human ortholog is in CGC (either tier 1 or 2 is fine)
        '''
        self.csq_dicts = self.get_csqs(record)
#        self.set_cgc_dicts(i, record)
        for i, alt in enumerate(record.alts):
            impact = self.csq_dicts[i]['IMPACT']
            tier = self.check_tier(i, record)
            if impact in ['HIGH', 'MODERATE'] and \
                    tier in ['1', '2']:
                return True
        return False


class Downsample(Novel):
    '''
        Downsample data to hit some approximate max number of
        points in a plot.
    '''
    
    def __init__(self, vcf_file, cosmic_census_file, out_file,
                 max=100000):
        self.max = max
        self.cosmic_census_file = cosmic_census_file
        self.vcf_file = vcf_file
        self.get_count()
        self.prob = False
        if self.call_count > self.max:
            self.prob = self.get_prob_for_plot()
        super().__init__(vcf_file=self.vcf_file, cosmic_census_file=self.cosmic_census_file,
                         out_file=out_file)
    
    def get_count(self):
        with open(self.vcf_file) as v:
            self.call_count = len([line for line in v if not line.startswith('#')])
            print(self.call_count)

    def get_prob_for_plot(self):
        '''
            Determine the probability that a point should be included.
        '''
        prob_true = float(self.max) / self.call_count
        prob_false = 1 - prob_true
        return [prob_false, prob_true]

    def roll(self):
        return bool(np.random.choice(a=[0, 1], p=self.prob))



def filter_vcf(vcf_file, cosmic_census_file, out_file):
    '''
        Skip printing random records.
    '''
    down = Downsample(vcf_file, cosmic_census_file, out_file)
    for record in down.bcf_in.fetch():
        write = False
        if down.prob:
            if down.roll():
                write = True
            else:
                alt_count = len(record.alts)
                for i in range(alt_count):
                    if down.filter_novel(i, record):
                        write = True
        else:
            write = True
        if write:
            exit_status = down.bcf_out.write(record)
            if exit_status != 0:
                print(exit_status)



def main():
    '''
        Skip printing random records. Reduce to 100,000 records.
        Python 3 script.
    '''
    vcf_file = sys.argv[1]
    cgc_file = sys.argv[2]
    out_file = sys.argv[3]
    assert os.path.isfile(vcf_file), 'Failed to find somatic VCF call file :' + vcf_file
    assert os.path.isfile(cgc_file), 'Failed to find CGC ortholog file :' + vcf_file
    assert os.path.isdir(os.path.dirname(out_file)), 'Failed to find directory for ' + out_file
    print('Loading vcf')
    filter_vcf(vcf_file=vcf_file, cosmic_census_file=cgc_file, out_file=out_file)
#    searches = Novel(vcf_file=vcf_file, cosmic_census_file=cgc_file)
#    for record in bcf_in.fetch():
#        if searches.filter_novel(record):
#            print(str(record))
#    bcf_in = read_vcf(vcf_file)
#    bcf_out = pysam.VariantFile(out_file, 'w', header=bcf_in.header)
#    print('filtering vcf')
#    filter_vcf(vcf_file, bcf_in, bcf_out)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
