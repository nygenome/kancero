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
import pandas as pd
import itertools
import re
##########################################################################
##############                  Custom functions              ############
##########################################################################
base_pattern = re.compile(r'^[ACGTN]+$')



def read_vcf(vcf_file):
    '''
        Read in annotated VCF file.
        '''
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


def add_info_header(bcf_out,
                    id,
                    number,
                    type,
                    description):
    '''
        Add new INFO field
    '''
    bcf_out.header.info.add(id=id,
                            number=number,
                            type=type,
                            description=description)
    return bcf_out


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


def remove_filters_header(bcf_out):
    '''
        Remove all filters except PASS
    '''
    for id in bcf_out.header.filters.keys():
        if not id in ['PASS','SUPPORT']:
            bcf_out.header.filters.remove_header(id)
    return bcf_out


def pass_alleles(record, base_pattern=base_pattern):
    '''
        Pass lines that have no special characters in REF/ALT
    '''
    passed = True
    alleles = list(record.alts) + [record.ref]
    for allele in alleles:
        if not re.match(base_pattern, allele):
            passed = False
    return passed


def prep_record(record, tool, passing, support):
    '''
        Pass lines that have no special characters in ALT/REF
    '''
    record.id = None
    record.qual = None
    if passing:
        if support:
            record.info['supported_by'] = (tool,)
        else:
            record.info['called_by'] = (tool,)
            record.info['num_callers'] = 1
    return record


def write_file(bcf_in, bcf_out, tool, filter=True):
    '''
       Filter based on FILTER column,
       also filter lines with special characters in ALT/REF
    '''
    passing = False
    support = False
    if tool in ['mantaSV', 'manta']:
        support = True
    for record in bcf_in.fetch():
        filters = record.filter.keys()
        #  ====================
        #  Passing variants
        #  ====================
        if len(filters) == 1 and \
                filters[0] == 'PASS':
            passing = True
            write = True
            if support:
                record.filter.clear()
                record.filter.add('SUPPORT')
        #  ====================
        #  Failing variants
        #  ====================
        else:
            if filter:
                write = False
            else:
                write = True
        if write and not pass_alleles(record):
            write = False
        if write:
            record = prep_record(record, tool, passing, support)
            exit_status = bcf_out.write(record)
            if exit_status != 0:
                print(exit_status)
    return True


def main():
    '''
        Prepare the VCF file for merging by:
        1) add tool + '_' to all INFO and FORMAT def lines
        2) 'TYPE' is added
        3) 'called_by' is added
        4) 'num_callers' is added
        5) filter lines with special characters in REF/ALT (e.g. <DEL> in manta)
        6) fill in 'TYPE', 'called_by', 'num_callers'
        7) 'SUPPORT' FILTER line is added
        8) non 'PASS'/'SUPPORT' FILTER lines are removed (if filter)
    '''
    #  ==========================
    #  Input variables
    #  ==========================
    vcf_file = sys.argv[1]
    out = sys.argv[2]
    tool = sys.argv[3]
    
    filter = True
    
    assert os.path.isfile(vcf_file), 'Failed to find caller VCF call file :' + vcf_file
    assert os.path.isdir(os.path.dirname(out)), 'Failed to find directory for ' + out
    #  ==========================
    #  Run prep
    #  ==========================
    bcf_in = read_vcf(vcf_file)
    bcf_in = add_info_header(bcf_out=bcf_in,
                              id='called_by',
                              number='.',
                              type='String',
                              description='Name of the variant caller(s) that the variant was called by')
    bcf_in = add_info_header(bcf_out=bcf_in,
                              id='num_callers',
                              number='1',
                              type='Integer',
                              description='Number of callers')
    bcf_in = add_info_header(bcf_out=bcf_in,
                              id='supported_by',
                              number='.',
                              type='String',
                              description='Name of the tool(s) apart from the main variant callers in the pipeline that support the variant')
    bcf_in = add_filter_header(bcf_out=bcf_in,
                              id='SUPPORT',
                              description='Variant from Validation caller')
    bcf_out = pysam.VariantFile(out, 'w', header=bcf_in.header)
    if filter:
        bcf_out = remove_filters_header(bcf_out)
    write_file(bcf_in,
               bcf_out,
               tool=tool,
               filter=filter)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################


if __name__ == '__main__':
    main()