
#!/usr/bin/env python
#	USAGE: python make_maf.py VCF MAF LIBRARY GENOME
#   DESCRIPTION: Makes MAF file from VCF file.
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 0.1
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################

# export PATH=/gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/bin:$PATH
#. /gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/etc/profile.d/conda.sh
#conda activate kancero

import sys
import os
import logging as log
import pysam
import itertools
import re
from collections import OrderedDict
##########################################################################
##############                  Custom functions              ############
##########################################################################

# DONE: Error: Metadata ID contains a character different from alphanumeric, dot, underscore and dash. This occurs 525 time(s), first time in line 2976.
#  (##contig=<ID=HLA-A*01:01:01:01,length=3503,a...
# DONE: Error: Error in meta-data section. This occurs 1 time(s), first time in line 3501.
#Error: Format is not a colon-separated list of alphanumeric strings. This occurs 1838 time(s), first time in line 3534.
# DONE: Warning: A valid 'reference' entry is not listed in the meta section. This occurs 1 time(s), first time in line 3534.

class Variant(object):


    def __init__(self, line):
        self.line = line
        self.parts = line.split('\t')
        # VCF columns
        self.chrom = self.parts[0]
        self.pos = self.parts[1]
        self.id = self.parts[2]
        self.ref = self.parts[3]
        self.alts = self.parts[4].split(',')
        self.qual = self.parts[5]
        self.filters = self.parts[6].split(';')
        self.info = self.parts[7].split(';')
        self.format = self.parts[8].split(':')
        self.samples = self.parts[9:]
        # modify
        self.info_dict = self.get_info()
        self.fix_format()


    def get_info(self):
        '''
            Get current info line
        '''
        info_dict = OrderedDict()
        for item in self.info:
            if '=' in item:
                info_dict.update({item.split('=')[0] : item.split('=')[1]})
            else:
                info_dict.update({item : None})
        return info_dict
    
    
    def fix_format(self):
        '''
            Remove underscores as needed.
        '''
        new_format = [key.replace('_', '') for key in self.format]
        self.format = new_format


    def write(self):
        line = [self.chrom,
                self.pos,
                self.id,
                self.ref,
                ','.join(self.alts),
                str(self.qual),
                ';'.join(self.filters),
                ';'.join(['='.join([x for x in [key, value] if x != None]) for key, value in self.info_dict.iteritems()]),
                ':'.join(self.format)]
        line += self.samples
        self.new_line = '\t'.join(line)
        return self.new_line


def fix_header(line):
    '''
        Remove underscores as needed.
    '''
    if '##FORMAT=' in line:
        id = re.search('ID=(?P<id>[^>,]+)', line)
        if id == None:
            log.error('FORMAT or INFO line missing ID field: ' + line)
            sys.exit()
        if '_' in id.group(1):
            line = line.replace('ID=' + id.group(1),
                                'ID=' + id.group(1).replace('_', ''))
    return line


class Clean_vcf(object):


    def __init__(self, bcf_in, reference):
        self.contig_pattern = re.compile('^[A-Za-z0-9._-]+$') # for contigs
        self.reference = reference
        self.bcf_in = bcf_in
        self.remove_contig(self.contig_pattern)
        self.add_reference()
        self.good_header_lines = self.fix_vep()

    
    def remove_contig(self, contig_pattern):
        '''
            To fix
            ERROR: Metadata ID contains a character different
            from alphanumeric, dot, underscore and dash.
        '''
        for contig in self.bcf_in.header.contigs.keys():
            if not re.match(contig_pattern, contig):
                self.bcf_in.header.contigs.remove_header(contig)


    def add_reference(self):
        '''
            Add reference line if missing
            Warning: A valid 'reference' entry
            is not listed in the meta section.
        '''
        if not "##reference=" in str(self.bcf_in.header):
            self.bcf_in.header.add_meta(key='reference', value=self.reference)

    def fix_vep(self):
        '''
            Fix bad line added by VEP
            #Error: Error in meta-data section. This
            occurs 1 time(s), first time in line 3501.
        '''
        vep_lines = [line for line in str(self.bcf_in.header).split('\n') if line.startswith('##VEP=')]
        good_lines = [line for line in str(self.bcf_in.header).split('\n') if not line.startswith('##VEP=')]
        good_lines = [line for line in good_lines if not line == '']
        pairs = vep_lines[0].split('" ')
        meta = [pair.split('=')[0].upper() + '="' + pair.split('=')[1].replace('"', '') + '"'  for pair in pairs]
        meta = [part.replace('##VEP', 'VEP') for part in meta]
        self.bcf_in.header.add_meta(key='VEP', value='<' + ','.join(meta) + '>')
        new_vep_lines = [line for line in str(self.bcf_in.header).split('\n') if line.startswith('##VEP=')]
        good_lines.insert(-1, new_vep_lines[-1]) # insert the corrected line
        return good_lines


def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
    '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in

def fix_format_values(record, bcf_in):
    '''
        Fix caller issues when for example Mutect2 defines 'SA_MAP_AF' as
        a value with Number=3,Type=Float and then fills in normal with 0.
        Replace empty values with . and make a tuple with None for
        any missing values.
    '''
    for key in record.format.keys():
        count = bcf_in.header.formats[key].number
        if count > 1 and str(bcf_in.header.formats[key].number).isdigit():
            for sample_name in record.samples.keys():
                record_count = len(record.samples[sample_name][key])
                if record_count != count:
                    log.warning(str(count) + ' (number in metadata) does not match number in sample ' + sample_name +  ', ' + str(record.samples[sample_name][key]) + ' for ' + key)
                    if record_count < count:
                        record.samples[sample_name][key] = record.samples[sample_name][key] + (None,) * (count - record_count)
                    if record_count > count:
                        record.samples[sample_name][key] = record.samples[sample_name][key][0:count]

    return record


def write_file(bcf_in, better_vcf):
    '''
        Write out the file
    '''
    for line in better_vcf.good_header_lines:
         yield fix_header(line) + '\n'
    for record in bcf_in.fetch():
        record = fix_format_values(record, bcf_in)
        line = Variant(str(record))
        yield line.write()


def main():
    '''
        Fixes the following known issues with detailed VCF files:
        #Error: Metadata ID contains a character different from alphanumeric, dot, underscore and dash. This occurs 525 time(s), first time in line 2976.
                (##contig=<ID=HLA-A*01:01:01:01,length=3503,a...
        )
        #Error: Error in meta-data section. This occurs 1 time(s), first time in line 3501.
        #Error: Format is not a colon-separated list of alphanumeric strings. This occurs 1838 time(s), first time in line 3534.
        #Warning: A valid 'reference' entry is not listed in the meta section. This occurs 1 time(s), first time in line 3534.

    '''
    vcf_file = sys.argv[1]
    assert os.path.isfile(vcf_file), 'Failed to find caller VCF call file :' + vcf_file
    reference = '/gpfs/commons/datasets/old-nygc-resources/GRCh38_1000genomes/GRCh38_full_analysis_set_plus_decoy_hla.fa'
    bcf_in = read_vcf(vcf_file)
    better_vcf = Clean_vcf(bcf_in, reference)
    for line in write_file(bcf_in, better_vcf):
        sys.stdout.write(line)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
