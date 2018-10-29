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
##########################################################################
##############                  Custom functions              ############
##########################################################################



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


def get_type(record):
    '''
        Fill in the type field.
    '''
    if len(record.ref) == 1 and len(record.alts[0]) == 1:
        type = 'SNV'
    elif ',' in record.ref or ',' in record.alts[0]:
        type = 'MULTI'
    elif len(record.ref) == 1 and len(record.alts[0]) > 1 and record.ref[0] == record.alts[0][0]:
        type = 'INS'
    elif len(record.ref) > 1 and len(record.alts[0]) == 1 and record.ref[0] == record.alts[0][0]:
        type = 'DEL'
    else:
        type = 'COMPLEX'
    return type


def write_file(bcf_in, bcf_out, tool):
    '''
       Split MNV records
    '''
    for record in bcf_in.fetch():
        if len(record.alts) > 1:
            log.error('VCF file must have only one ALT per line')
            sys.exit(1)
        is_mnv = False
        if len(record.ref) > 1:
            if len(record.ref) == len(record.alts[0]):
                #  =================================
                #  determine anchor base
                #  =================================
                # without anchor base
                start_pos = 0
                # with anchor base
                for alt in record.alts:
                    if alt == record.ref:
                        start_pos = 1
                mnv_id = '_'.join([tool, record.contig, str(record.pos),
                                   record.ref, record.alts[0]])
                refs = list(record.ref)
                alts = list(record.alts[0])
                orig_record = record.copy()
                # print full record
                record.pos = record.pos + start_pos
                record.ref = record.ref[start_pos:]
                record.alts = [record.alts[0][start_pos:]]
                record.info['TYPE'] = 'MNV'
                record.info['MNV_ID'] = [mnv_id] # change if never multi-allelic
                exit_status = bcf_out.write(record)
                if exit_status != 0:
                    print(exit_status)
                # print split records (skipping the first anchor base)
                for i in range(start_pos, len(refs)):
                    new_record = orig_record.copy()
                    new_record.ref = refs[i]
                    new_record.alts = [alts[i]]
                    new_record.pos = orig_record.pos + i
                    new_record.info['TYPE'] = 'SNV' # change if multi-allelic
                    new_record.info['MNV_ID'] = [mnv_id] # change if never multi-allelic
                    exit_status = bcf_out.write(new_record)
                    if exit_status != 0:
                        print(exit_status)
                is_mnv = True
        if not is_mnv:
            # print non-MNVs
            record.info['TYPE'] = get_type(record) # change if multi-allelic
            exit_status = bcf_out.write(record)
            if exit_status != 0:
                print(exit_status)
    return True


def main():
    '''
        Prepare the VCF file for merging by:
        1) Split MNV records to one line per nucleotide
    '''
    #  ==========================
    #  Input variables
    #  ==========================
    vcf_file = sys.argv[1]
    out = sys.argv[2]
    tool = sys.argv[3]
    
    assert os.path.isfile(vcf_file), 'Failed to find caller VCF call file :' + vcf_file
    assert os.path.isdir(os.path.dirname(out)), 'Failed to find directory for ' + out
    #  ==========================
    #  Run prep
    #  ==========================
    bcf_in = read_vcf(vcf_file)
    bcf_in = add_info_header(bcf_out=bcf_in,
                              id='MNV_ID',
                              number='.',
                              type='String',
                              description='ID of multi-nucleotide variant (MNV) that the SNV is part of')
    bcf_in = add_info_header(bcf_out=bcf_in,
                           id='TYPE',
                           number='1',
                           type='String',
                           description='Variant type (SNV,INS,DEL,MNV,COMPLEX,MULTI)')
    bcf_out = pysam.VariantFile(out, 'w', header=bcf_in.header)
    write_file(bcf_in,
               bcf_out,
               tool)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################


if __name__ == '__main__':
    main()
