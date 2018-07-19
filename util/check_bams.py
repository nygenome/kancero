#!/gpfs/commons/home/jshelton/miniconda2/bin/python2.7
#
#   USAGE: check_bams.py tumor_normal_pairs.txt project_dir > new_tumor_normal_pairs.txt
#   DESCRIPTION: Filters Pairs if no BAMs exist
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0
# Author: Jennifer M Shelton, Nicolas Robine
##################### /COPYRIGHT ###############################################
import pandas as pd
import os
import sys
import logging as log
import csv
import glob


def read_tumor_normal_pairs(file):
    '''
        Read in a file skipping lines that begin with #
    '''
    data = pd.read_csv(file, comment='#', sep='\t')
    if data.columns.size == 2:
        data.columns = ['tumor', 'normal']
    elif data.columns.size == 3:
        data.columns = ['tumor', 'normal', 'participant']
    else:
        log.error('Pairs file has more than three or less than two columns?')
    data['tumor'] = data.tumor.apply(str)
    data['normal'] = data.normal.apply(str)
    return data


def resolve_input_path(file):
    '''
        Input paths that pre-exist a run may be in a new directory
        Function recursively searches potential alternate parent
        directories for the input filename. Takes the first match.
        If fast is True only the first quick searches will be run.
    '''
    basename = os.path.basename(file)
    # ER output
    likely_paths = glob.glob(os.path.dirname(file).replace('/compbio/', '/') + '/' + basename)
    # compbio output
    likely_paths += glob.glob(file)
    print(os.path.dirname(file).replace('/compbio/', '/') + '/' + basename)
    if len(likely_paths) > 0:
        return likely_paths[0]
    log.warning('missing file :' + basename)
    return False


def check_pair(row):
    if not row.tumor_bam:
        return False
    elif not row.normal_bam:
        return False
    else:
        return True


def check_bams(data, project):
    '''
        Check if BAMs exist.
    '''
    data['tumor_bam'] = data.apply(lambda row: project + '/Sample_' + row.tumor + '/compbio/analysis/' + row.tumor + '.final.bam', axis=1)
    data['normal_bam'] = data.apply(lambda row: project + '/Sample_' + row.normal + '/compbio/analysis/' + row.normal + '.final.bam', axis=1)
    data['tumor_bam'] = data.apply(lambda row: resolve_input_path(row.tumor_bam), axis=1)
    data['normal_bam'] = data.apply(lambda row: resolve_input_path(row.normal_bam), axis=1)
    data['good_pair'] = data.apply(lambda row: check_pair(row), axis=1)
    good_pairs = data.loc[data.good_pair][['tumor', 'normal']]
    return good_pairs


def write_pairs_file(good_pairs):
    good_pairs.to_csv(sys.stdout, sep='\t',
                      index=False, header=None,
                      quoting=csv.QUOTE_NONE)

#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################

def main():
    '''
        Script to run test workflow for...
    '''
    tumor_normal_pairs = sys.argv[1]
    project = sys.argv[2]
    if not os.path.isfile(tumor_normal_pairs):
        log.error('cannot find pairs file :' + tumor_normal_pairs)
    if not os.path.isdir(project):
        log.error('cannot find project directory :' + project)
    data = read_tumor_normal_pairs(tumor_normal_pairs)
    good_pairs = check_bams(data, project)
    write_pairs_file(good_pairs)
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
