#!/usr/bin/env python2.7
# =============================================================================
#	USAGE: methyl_map.py [-h] [-v] [-q] [-c] [--repository REPOSITORY]
#    --project PROJECT --sample SAMPLE
#   DESCRIPTION: Find files for a given sample.
# =============================================================================
# =============================================================================
# ================== COPYRIGHT  ===============================================
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0.2
# Author: Jennifer M Shelton, Nicolas Robine
# =================== /COPYRIGHT ==============================================
# =============================================================================
import os
import sys
import logging as log
import argparse
import general
import re
import glob
import shutil
# ========================================================================
# ============                  Custom classes                ============
# ========================================================================
class dev_colors:
    '''
        Fonts to indicate when script is under development
    '''
    WARNING = '\033[0;95m'
    BACKGROUND = '\033[10;44m'
    ENDC = '\033[0m'
    BOLD = '\033[1m'
# ========================================================================
# ============                  Custom functions              ============
# ========================================================================
sample_line = re.compile(r'CA-.....-D-W,.*') # find relevant lines
date_line = re.compile(r'Date, .*')

def color_errors_warnings(f_text):
    '''
        Print magenta notice when script is under development.
    '''
    print(dev_colors.WARNING + dev_colors.BOLD + dev_colors.BACKGROUND +
          f_text + dev_colors.ENDC)

def get_beta_files(sample):
    '''
        Returns file path based on project and sample.
    '''
    beta_M = glob.glob('/data/analysis/DarnellR/Project_DAR_10635_Methylation/analysis.CAtest/*.funNorm.' + sample + '.beta_M.txt')
    if len(beta_M) != 1 :
        log.error('should have one beta_M file not ' + str(len(beta_M)) + ' :\n' + '\n'.join(beta_M))
    try:
        file = beta_M[0]
        return(file)
    except IndexError:
        return(None)
skip_temp = re.compile(r'.*CAtest.*')  # not approved by Will
keep_temp = re.compile('.*(20160503|20160718|20160829).*')  # approved by Will


def get_files(sample, project_name):
    '''
        Returns file paths based on timestamped run CSV files. Below are the 
        only valid paths:
        idat.20160503
        idat.20160718
        idat.20160829
    '''
    # ================================
    # For now screen out files not
    # approved by Will
    # ================================
    csvs = [file for file in glob.glob('/data/analysis/DarnellR/Project_DAR_10635_Methylation/idat.*/*csv') if not skip_temp.match(file)]
    # ================================
    # For now keep only files
    # approved by Will
    # ================================
    csvs = [file for file in csvs if keep_temp.match(file)]
#    print('\n'.join(csvs))
    green = False
    red = False
    for csv_file in csvs:
        with open(csv_file) as csv:
            for line in csv:
                if sample_line.match(line):
                    (Sample_Name,Sample_Well,Sample_Plate,Sample_Group,Pool_ID,
                    Sentrix_ID,Sentrix_Position,Sample_ID) = line.split(',')
                    if date_line.match(line):
                        parts = line.split(' ')
                        date = '_'.join([parts[6], parts[2], parts[3]])
#                        print(date)
                    if Sample_Name == sample and Sample_Group == project_name:
                        prefix = '/data/analysis/DarnellR/Project_DAR_10635_Methylation/idat.*/' + Sentrix_ID + '/' + Sentrix_ID + '_' + Sentrix_Position
                        green_file = prefix + '_Grn.idat'
                        red_file = prefix + '_Red.idat'
                        if not red and not green:
                            green = [file for file in glob.glob(green_file) if not skip_temp.match(file)]
                            red = [file for file in glob.glob(red_file) if not skip_temp.match(file)]
                        else:
                            log.error('More than one record exists for this'
                                      ' sample for:\n' + '\n'.join(red + green))
                            sys.exit(1)
    if not red or not green:
        log.error('missing methylation record file. Red :' + str(red) + ' Green: ' + str(green))
        pass
    elif len(red) > 1 or len(green) > 1:
        log.error('more than one output file found:\n' +
                  '\n'.join(red + green))
        sys.exit(1)
    elif len(red) == 0 or len(green) == 0:
        log.warning('missing file(s). Looking for :\n' +
                    str(red_file) + ' ' + str(green_file) +
                    '\nfound: ' + str(red) + ' ' + str(green))
        pass
    else:
        return(red[0], green[0])


def get_destination(project_name, project, bs_project_name=None):
    '''
        Takes the WGS directory and replaces WGS with BSArray. Creates 
        this as a project directory. Copies files to this location.
    '''
    if not bs_project_name:
        bs_project_name = re.sub('WGS', 'BSArray', project_name)
    bs_project = project + '/../Project_' + bs_project_name
    return(bs_project_name, bs_project)


def organize_files(bs_project_name, bs_project, files):
    '''
        Copies files to Methylation directory (Unless they already exist!). 
        Returns new file paths.
    '''
    if not os.path.isdir(bs_project):
        general.mk_out_sub_directory(bs_project)
    files_to_deliver = []
#    print(files)
    for file in files:
        path, basename, ext = general.parse_filename(file)
        general.path_check(file)
        new_file = os.path.abspath(os.path.join(bs_project, basename + ext))
        if not os.path.isfile(new_file):
#            print(file,bs_project)
            shutil.copy(file,bs_project)
        else:
            log.warning('Methylation file already exists at ' + new_file)
        files_to_deliver.append(new_file)
    return(files_to_deliver)


# ========================================================================
# ============         Print informative message              ============
# ========================================================================


def doc():
    '''
        Print standard information about script.
    '''
    log.info('###########################################################')
    log.info('#  methyl_map.py Version 1.0.1                            #')
    log.info('#                                                         #')
    log.info('#  Created by Jennifer M Shelton 09/09/16                 #')
    log.info('#  https://github.com/nygenome/kancero                    #')
    log.info('#  python methyl_map.py --help # for usage/options        #')
    log.info('###########################################################')
#color_errors_warnings('       Warning: Script currently under development!! ')
# uncomment line above for development versions


def main():
    '''
        Script to run test workflow for Delivery requests for finished
        Cancer Alliance projects.
    '''
    # ====================================================================
    # ============         Get commandline arguments             =========
    # ====================================================================
    parser = argparse.ArgumentParser(
                                     description='Find files for a given '
                                     'sample.')
                                     #    Documentation parameters
    parser.add_argument('-v', '--verbose', action='store_true',
                     dest='verbose', help='Runs reporting status updates',
                     default=True)
    parser.add_argument('-q', '--quiet', action='store_false',
                     dest='verbose', help='Does not report status updates')
    parser.add_argument('-c', '--colorized',
                     help='Colorizes log reports. Use less -r to view long '
                        'outputs',
                     action='store_true', dest='colorized')
    #    Parameter options
    parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
    parser.add_argument('--repository', help='Somatic subdirectory [script '
                        'location by default]', action='store',
                        default=parent_dir)
    parser.add_argument('--project_name',dest='project_name',
                        help='Project name',
                     required=True)
    parser.add_argument('--project',dest='project',
                     help='Project directory (constructed from the project'
                        'name for Cancer Alliance projects by default).',
                     required=False)
    parser.add_argument('--sample',dest='sample',
                     help='Sample name.',
                     required=True)
    args = parser.parse_args()
    if args.verbose:
        log.basicConfig(format='%(levelname)s:  %(message)s', level=log.DEBUG)
        doc()
        log.info('Output is verbose. Run with -q, --quiet flag to suppress '
                 'full output.')
    else:
        log.basicConfig(format='%(levelname)s: %(message)s')
    if args.colorized:
        import Colorer
    log.info('#######################################')
    log.info('# Getting samples...')
    log.info('#######################################')
    repository = general.convert_to_full(args.repository)
    general.path_check(repository)
    red, green = get_files(args.sample, args.project_name)
    sys.stdout.write(red,)
    sys.stdout.write(green)
    log.info('#######################################')
    log.info('# Getting samples...')
    log.info('#######################################')
# ========================================================================
# ===       Execute main unless script is simply imported     ============
# ===                for individual functions                 ============
# ========================================================================
if __name__ == '__main__':
    main()
