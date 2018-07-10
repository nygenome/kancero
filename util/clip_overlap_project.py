#!/usr/bin/env python

#
# Creates a copy of the project directory structure and places BAMs with clipped
# overlaps in it.
#
# Version 0.5 2014-11-15
# Vladimir Vacic (vvacic@nygenome.org)
# New York Genome Center
#


import glob
import os
import re
import shutil
import subprocess
import sys


if len(sys.argv) is not 2:
    print 'Usage: {0} PROJECT_DIR\n'.format(sys.argv[0])
    sys.exit(1)


PROJECT_DIR = sys.argv[1]

if not os.path.isdir(PROJECT_DIR):
    sys.stderr.write('ERROR: Project directory {0} cannot be found.\n'.format(PROJECT_DIR))
    sys.exit(1)


CLIPPED_DIR = re.sub('/$', '', PROJECT_DIR) + '_clip'

if os.path.exists(CLIPPED_DIR) or os.path.isdir(CLIPPED_DIR):
    print '\n================================================================================'
    print '__        ___    ____  _   _ ___ _   _  ____ _ _ _ '
    print '\ \      / / \  |  _ \| \ | |_ _| \ | |/ ___| | | |'
    print ' \ \ /\ / / _ \ | |_) |  \| || ||  \| | |  _| | | |'
    print '  \ V  V / ___ \|  _ <| |\  || || |\  | |_| |_|_|_|'
    print '   \_/\_/_/   \_\_| \_\_| \_|___|_| \_|\____(_|_|_)'
    print
    print '================================================================================\n'

    print 'Clipped project directory {0} already exists.'.format(CLIPPED_DIR)
    print 'Running this script again will overwrite the existing clipped files.'
    print

    while True:
        sys.stdout.write('Do you wish to continue? [y/n] ')
        choice = raw_input().lower()

        if 'y'==choice or 'Y'==choice:
            break
        elif 'n'==choice or 'N'==choice:
            sys.exit(1)
        else:
            sys.stdout.write('Please answer yes or no.\n\n')

else:
    os.makedirs(CLIPPED_DIR, 0770)
    shutil.copytree(os.path.join(PROJECT_DIR, 'metadata'), os.path.join(CLIPPED_DIR, 'metadata'), symlinks=True) 


bams_to_be_clipped = glob.glob(os.path.join(PROJECT_DIR, 'Sample_*', 'analysis', '*.final.bam'))

for bam in bams_to_be_clipped:
    bam_destination_dir = re.sub(PROJECT_DIR, CLIPPED_DIR, os.path.dirname(bam))
    if not os.path.isdir(bam_destination_dir):
        os.makedirs(bam_destination_dir, 0770)

    subprocess.call('qsub -P compbio ./clip_overlap_index_bam.sh {0} {1}'.format(bam, bam_destination_dir), shell=True)


