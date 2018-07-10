#!/usr/bin/env python
#	USAGE: import bio_io
#   DESCRIPTION: Functions for common tasks with sequence data files. For more
#   details see help(bio_io).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2015) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
util_dir = os.path.abspath(parent_dir + '/../util')
sys.path.append(util_dir)
import general
import re
##########################################################################
##############                  Custom functions              ############
##########################################################################
def fasta_generator(fasta_file):
    '''
        Works for file or stdin to signify standard in. Delivers one FASTA 
        record at a time (as two items: header/description
        and the sequence) per call of the generator for each line in the FASTA
        file.
    '''
    header = None
    for line in open_file_std_in(fasta_file):
        line = line.rstrip()
        if line[0] == '>':
            if header:
                yield(header,seq)
            header = line[1:]
            seq = ''
        else:
            seq += line
    yield(header,seq)

def fasta_generator_II(fasta_file):
    '''
        Delivers one FASTA record at a time (as three: items sequence id,
        description and the sequence) per call of the generator for each 
        line in the FASTA file.
    '''
    header = None
    for line in open_file_std_in(fasta_file):
        line = line.rstrip()
        if line[0] == '>':
            if header:
                yield(id,desc,seq)
            header = line[1:]
            current_words = re.split('\s+',header) # grab first word in description
            id = current_words[0]
            desc = ' '.join(current_words[1:])
            seq = ''
        else:
            seq += line
    yield(id,desc,seq)

def open_file_std_in(file):
    '''
        Opens a file to be read or opens STDIN stream for generators to
        iterate over.
    '''
    if file != 'stdin':
        opened = open(file, 'r')
    else:
        opened = sys.stdin
    return(opened)

def wrap_seq_60(id,desc,seq,wrap=60):
    '''
        Wraps FASTA sequences to 60 lines. To change the wrap
        length use the 'wrap' argument.
        '''
    full_record = ''
    if desc != '':
        full_record = '>' + id + ' ' + desc + '\n'
    else:
        full_record = '>' + id + '\n'
    for x in xrange(0, len(seq), wrap):
        full_record += seq[x:x+wrap] + '\n'
    return(full_record)

def wrap_60(fasta_file,wrap=60):
    '''
        Wraps FASTA files to 60 lines with a generator. To change the wrap
        length use the 'wrap' argument.
    '''
    (out_path,out_basename,out_ext)=general.parse_filename(fasta_file)
    file_with_wrapping = out_path + '/' + out_basename + '_wrapped.fa'
    fixed_fasta=general.open_write_file(file_with_wrapping)
    for record in fasta_generator(fasta_file):
        header,seq = record
        fixed_fasta.write('>' + header + '\n')
        for x in xrange(0, len(seq), wrap):
            fixed_fasta.write(seq[x:x+wrap] + '\n')
    fixed_fasta.close()
    return(file_with_wrapping)
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    '''
        By default the script will wrap a fasta file at 60 characters per line.
    '''
#    main()
    fasta = sys.argv[1]
    wrap_60(fasta)