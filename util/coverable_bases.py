#!/usr/bin/env python2
#  USAGE: coverable_bases.py Human_GRCh38_full_analysis_set_plus_decoy_hla
#  DESCRIPTION: Use reference abbreviatino to gather description of genome.
#    Should run python installed in
#    /gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/envs/kancero/bin/python

import py2bit
import json
import re
import sys
import os
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))



class Genome(object):
    '''
        Class to describe or calculate details about a genome.
    '''
    
    
    def __init__(self, parent_dir, reference):
        self.parent_dir = parent_dir
        self.reference = reference
        self.genome_templates_file = '../config/dna_genome_references.json'
        self.genome_templates = self.read_template()
        self.canonical_chroms = self.make_chroms()
        self.tb = self.make_tb()
        self.seq_lengths = self.parse_length() # non-ambiguous lengths
        self.mappable_bases = sum(self.seq_lengths)



    def read_template(self):
        '''
            Read in JSON template of analysis steps in dictionary form.
        '''
        genomes_file = os.path.join(self.parent_dir,
                                  self.genome_templates_file)
        with open(genomes_file) as steps:
            genome_templates = json.load(steps)
            if len(genome_templates) == 0:
                log.error('Config file missing options or not able to load: '
                          '{0}'.format(genomes_file))
                sys.exit(1)
        return(genome_templates)


    def get_from_dict(self, key):
        '''
            Get commonly needed variables for the pipe namespace.
            Returns result in a list.
        '''
        value = self.genome_templates[self.reference][key]
        return value


    def make_chroms(self):
        '''
            Make autosome lists. Ignores M and Y.
        '''
        chrom_list_file = self.get_from_dict('chrom_lengths')
        chroms = []
        with open(chrom_list_file) as chrom_list:
            for line in chrom_list:
                chrom = line.split('\t')[0]
                if not re.search('[M|Y]', chrom):
                    chroms.append(chrom)
        return chroms


    def make_tb(self):
        '''
            Make a twobit object.
        '''
        twobit_file = self.get_from_dict('reference_2bit')
        tb = py2bit.open(twobit_file)
        return tb

    def parse_length(self):
        '''
            Make list of long integers from py2bit
        '''
        lengths = [self.tb.chroms()[chrom] for chrom in self.canonical_chroms]
        ambiguous_base_coord = {chrom: self.tb.hardMaskedBlocks(chrom) for chrom in self.canonical_chroms}
        ambiguous_bases = []
        for chrom in self.canonical_chroms:
            ambiguous_bases.append(reduce((lambda length, coord : length + (coord[1] - coord[0])), ambiguous_base_coord[chrom], 0))
        seq_lengths = [length - ambiguous_bases[i] for i, length in enumerate(lengths)]
        return seq_lengths



reference = sys.argv[1]
genome = Genome(parent_dir, reference)
print(genome.seq_lengths)
print(genome.mappable_bases)







