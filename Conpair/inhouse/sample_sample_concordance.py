#!/usr/bin/env python2.7
#
# Script to estimate a sample-sample concordance
#
# version 2.0 2016-03-09
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#

import os
import sys
import optparse
from collections import defaultdict

desc = """Program to vo estimate a sample-sample concordance"""
parser = optparse.OptionParser(version='%prog version 2.0 9/March/2016', description=desc)
parser.add_option('-P', '--project_dir', help='PROJECT_DIR [mandatory field]', action='store')
parser.add_option('-G', '--genotypes_file', help='GENOTYPE MATRIX [mandatory field]', action='store')
parser.add_option('-O', '--output_dir', help='OUTPUT DIRECTORY [mandatory field]', action='store')
parser.add_option('-R', '--repository', help='REPOSITORY [mandatory field]', action='store')
parser.add_option('-F', '--tumor_normal_file', help='TAB-SEPARATED METADATA FILE', action='store')
##parser.add_option('-H', '--normal_homozygous_markers_only', help='USE ONLY MARKERS THAT ARE HOMOZYGOUS IN THE NORMAL SAMPLE (concordance will not be affected by CNV)', default=False, action='store_true')

(opts, args) = parser.parse_args()

if not opts.project_dir or not opts.genotypes_file or not opts.output_dir or not opts.repository:
    parser.print_help()
    sys.exit(1)

PROJECT_DIR = opts.project_dir
INFILE = open(opts.genotypes_file)
OUTPUT_DIR = opts.output_dir
REPOSITORY = opts.repository
##HOMOZ_ONLY = opts.normal_homozygous_markers_only

if not opts.tumor_normal_file:
    TUMOR_NORMAL_FILE = os.path.join(PROJECT_DIR, 'metadata', 'tumor_normal_pairs.txt')
else:
    TUMOR_NORMAL_FILE = opts.tumor_normal_file

if not os.path.exists(TUMOR_NORMAL_FILE):
    print('ERROR: Tumor-normal file {0} cannot be found.'.format(TUMOR_NORMAL_FILE))
    sys.exit(1)

if not os.path.isdir(OUTPUT_DIR):
    os.system('mkdir ' + OUTPUT_DIR)
    os.system('chmod 770 {0}'.format(OUTPUT_DIR))

metadata_file = open(TUMOR_NORMAL_FILE)
TNs = [line.rstrip().split("\t") for line in metadata_file if "#" not in line]
TUMORS = list(set([t[0] for t in TNs]))
NORMALS = list(set([n[1] for n in TNs]))
metadata_file.close()

samples_line = INFILE.readline()
samples = samples_line.rstrip().split("\t")[2:]

lines = [l.split() for l in INFILE]
INFILE.close()

data = zip(*lines)[2:]

D = dict([k, v] for k, v in zip(samples, data))

for i in xrange(0, len(samples)):
    for j in xrange(i+1, len(samples)):
        s1 = samples[i]
        C = defaultdict(int)
        s2 = samples[j]
        if s2 in TUMORS and s1 in NORMALS:
            temp = s1
            s1 = s2
            s2 = temp
        for x, y in zip(D[s1], D[s2]):
            C[x + "-" + y] += 1
        
        outtab = '{0}/{1}--{2}_concordance.tab'.format(OUTPUT_DIR, s1, s2)
        f = open(outtab, 'w')
        f.write(s1 + "/" + s2 + "\t0/0\t0/1\t1/1\tNA\n")
        for z in ["0/0", "0/1", "1/1", "NA"]:
            f.write(z + "\t" + str(C[z + "-0/0"]) + "\t" + str(C[z + "-0/1"]) + "\t" + str(C[z + "-1/1"]) + "\t" + str(C[z + "-NA"]) + "\n")
        f.close()
        os.system('chmod -f 660 {0}'.format(outtab))
        
        if [s1, s2] in TNs:
            outplot = '{0}/{1}--{2}_concordance.pdf'.format(OUTPUT_DIR, s1, s2)
            os.system('{0}/plot_sample_sample_genotypes.r {1} {2}'.format(REPOSITORY, outtab, outplot))
            os.system('chmod -f 660 {0}'.format(outplot))
        elif [s2, s1] in TNs:
            outplot = '{0}/{1}--{2}_concordance.pdf'.format(OUTPUT_DIR, s2, s1)
            os.system('{0}/plot_sample_sample_genotypes.r {1} {2}'.format(REPOSITORY, outtab, outplot))
            os.system('chmod -f 660 {0}'.format(outplot))
