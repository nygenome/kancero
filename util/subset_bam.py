import parabam
import pysam
import re
import sys
import argparse
import os
import logging as log

class dev_colors:
    '''
        Fonts to indicate when script is under development
        '''
    WARNING = '\033[0;95m'
    BACKGROUND = '\033[10;44m'
    ENDC = '\033[0m'
    BOLD = '\033[1m'


def subset(bam, rule, temp_dir, pysam_alnfile,
           chroms = ['chr6', '6'],
           threads=16):
    '''
        Takes in a BAM file and opptionally a new list of chromosomes and 
        reads that map to them (default is chr6 or 6)
    '''
    threads = int(threads)
    subset_list = ['chr6']
    para_instance = parabam.Subset(total_procs=threads,
                                   temp_dir=temp_dir,
                                   task_size=250000)
    seq_id_pattern = re.compile('|'.join(chroms))
    hlabam_constants = {'thresh' : 1,
                        'seq_id_pattern' : seq_id_pattern,
                        'pysam_alnfile' : pysam_alnfile}
    hlabam_paths = para_instance.run(input_paths=[bam],
                                    subsets=subset_list,
                                    constants = hlabam_constants,
                                    rule = rule)

def open_bam(bam):
    '''
        Import into pysam.
    '''
    pysam_alnfile = pysam.AlignmentFile(bam, 'rb')
    return pysam_alnfile


def rule(read, constants, master):
    '''
        Returns reads that map to chr6 or 6
    '''
    if read.is_unmapped:
        return False
    seq_id_pattern = constants['seq_id_pattern']
    pysam_alnfile = constants['pysam_alnfile']
    reference_name = pysam_alnfile.get_reference_name(read.reference_id)
    if re.match(seq_id_pattern, reference_name):
        return True
    return False

##########################################################################
##############         Print informative message              ############
##########################################################################


def color_errors_warnings(f_text):
    '''
        Print magenta notice when script is under development
        '''
    sys.stderr.write(dev_colors.WARNING + dev_colors.BOLD + dev_colors.BACKGROUND +
                     f_text + dev_colors.ENDC + '\n')


def doc():
    '''
        Print standard information about script.
        '''
    log.info('###########################################################')
    log.info('#  exclude_bam.py Version 1.0.0                           #')
    log.info('#                                                         #')
    log.info('#  Created by Jennifer M Shelton 06/01/17                 #')
    log.info('#  https://github.com/nygenome/dna-methods                #')
    log.info('#  python exclude_bam.py --help # for usage/options       #')
    log.info('###########################################################')
color_errors_warnings('       Warning: Script currently under development!!       ')
# uncomment line above for development versions


def main():
    '''
        Script to run BAM file prep workflows
    '''
    ######################################################################
    ############        Get commandline arguments             ############
    ######################################################################
    parser = argparse.ArgumentParser(
                                     description='DESCRIPTION: Takes in a BAM \
                                     file and opptionally a new list of \
                                     chromosomes and returns reads that map to \
                                     them (default is chr6 or 6). Command-line \
                                     options that may be omitted (i.e. are NOT \
                                     required) are shown in square brackets.')
                                     #    Documentation parameters
    parser.add_argument('-v', '--verbose', action='store_true',
                     dest='verbose', help='Runs reporting status updates',
                     default=True)
    parser.add_argument('-q', '--quiet', action='store_false',
                     dest='verbose', help='Does not report status updates')
    parser.add_argument('-c', '--colorized',
                     help='Colorizes log reports. Use less -r to view long outputs',
                     action='store_true',dest='colorized')
    #    Parameter options
    parser.add_argument('-t', '--temp_dir',
                        dest='temp_dir',
                        help='Directory for split temp BAMs')
    parser.add_argument('-b', '--bam',
                        dest='bam',
                        help='BAM file',
                        required=True)
    parser.add_argument('-j', '--threads',
                        dest='threads',
                        help='number of threads')
    args = parser.parse_args()
    if args.verbose:
        log.basicConfig(format='%(levelname)s:  %(message)s', level=log.DEBUG)
        doc()
        log.info('Output is verbose. Run with -q, --quiet flag to suppress full output.')
    else:
        log.basicConfig(format='%(levelname)s: %(message)s')
    if args.colorized:
        import Colorer
    assert os.path.isfile(args.bam), 'Cannot find input BAM file' + args.bam
    pysam_alnfile = open_bam(args.bam)
    subset(bam=args.bam, rule=rule,
           temp_dir=args.temp_dir,
           threads=args.threads,
           pysam_alnfile=pysam_alnfile)
    log.info('#######################################')
    log.info('# Done subsetting file.')
    log.info('#######################################')

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()

