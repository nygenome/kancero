#!/usr/bin/env python2.7
#
# Script to create a concordance matrix - requires a set of output files returned by sample_sample_concordance.py
#
# version 2.0 2016-03-09
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#

import os
import sys
import optparse
from collections import defaultdict

desc = """Program to to create a concordance matrix"""
parser = optparse.OptionParser(version='%prog version 2.0 9/March/2016', description=desc)
parser.add_option('-P', '--project_dir', help='PROJECT_DIR [mandatory field]', action='store')
parser.add_option('-I', '--input_dir', help='SAMPLE-SAMPLE INPUT DIR [mandatory field]', action='store')
parser.add_option('-O', '--output_dir', help='OUTPUT DIR [mandatory field]', action='store')
parser.add_option('-F', '--tumor_normal_file', help='TAB-SEPARATED METADATA FILE', action='store')
parser.add_option('-H', '--normal_homozygous_markers_only', help='USE ONLY MARKERS THAT ARE HOMOZYGOUS IN THE NORMAL SAMPLE (concordance will not be affected by CNV)', default=False, action='store_true')

(opts, args) = parser.parse_args()

if not opts.project_dir or not opts.input_dir or not opts.output_dir:
    parser.print_help()
    sys.exit(1)

PROJECT_DIR = opts.project_dir
SAMPLE_SAMPLE_DIR = opts.input_dir
OUTPUT_DIR = opts.output_dir
HOMOZ_ONLY = opts.normal_homozygous_markers_only

def parse_sample_sample_concordance_tab(file, normal_homozygous_only=False):
    f = open(file)
    L = [line.rstrip().split("\t") for line in f]
    f.close()
    if normal_homozygous_only:
        # concord = homozygous_ref_in_both + homozygous_alt_in_both
        concord = int(L[1][1]) + int(L[3][3])
        # sum_all = (sum_all_loci) - (sum_loci_het_in_normal)
        sum_all = sum(map(int, L[1][1:4]) + map(int, L[2][1:4]) + map(int, L[3][1:4])) - sum(map(int, [x[2] for x in L[1:4]]))
    else:
        # concord = homozygous_ref_in_both + het_ref_alt_in_both + homozygous_alt_in_both
        concord = int(L[1][1]) + int(L[2][2]) + int(L[3][3])
        # sum_all = (sum_all_loci)
        sum_all = sum(map(int, L[1][1:4]) + map(int, L[2][1:4]) + map(int, L[3][1:4]))
    if sum_all == 0:
        return('-1')
    ratio = float(concord)/sum_all
    perc = str(round(100*ratio,1))
    return(perc)


if not opts.tumor_normal_file:
    METADATA_FILE = os.path.join(PROJECT_DIR, 'metadata', 'tumor_normal_pairs.txt')
else:
    METADATA_FILE = opts.tumor_normal_file

TUMOR = []
NORMAL = []

M = open(METADATA_FILE)
for line in M:
    if not "#" in line:
        parts = line.rstrip().split("\t")
        t = parts[0]
        n = parts[1]
        if t not in TUMOR:
            TUMOR.append(t)
        if n not in NORMAL:
            NORMAL.append(n)
M.close()


OUTFILE = open(OUTPUT_DIR + "/tumor_normal_concordance_matrix.tab", 'w')
OUTFILE.write("\t" + "\t".join(NORMAL) + "\n")

for t in TUMOR:
    OUTFILE.write(t)
    
    for n in NORMAL:
        if t == n:
            OUTFILE.write("\t100")
            continue
        file = SAMPLE_SAMPLE_DIR + "/" + t + "--" + n + "_concordance.tab"
        if not os.path.exists(file):
            file = SAMPLE_SAMPLE_DIR + "/" + n + "--" + t + "_concordance.tab"
        res = parse_sample_sample_concordance_tab(file, normal_homozygous_only=HOMOZ_ONLY)
        OUTFILE.write("\t" + res)
    OUTFILE.write("\n")

OUTFILE.close()


OUTFILE = open(OUTPUT_DIR + "/tumor_tumor_concordance_matrix.tab", 'w')
OUTFILE.write("\t" + "\t".join(TUMOR) + "\n")

for t in TUMOR:
    OUTFILE.write(t)
    for t2 in TUMOR:
        if t == t2:
            OUTFILE.write("\t100")
            continue
        file = SAMPLE_SAMPLE_DIR + "/" + t + "--" + t2 + "_concordance.tab"
        if not os.path.exists(file):
            file = SAMPLE_SAMPLE_DIR + "/" + t2 + "--" + t + "_concordance.tab"
        res = parse_sample_sample_concordance_tab(file)
        OUTFILE.write("\t" + res)
    OUTFILE.write("\n")

OUTFILE.close()


OUTFILE = open(OUTPUT_DIR + "/normal_normal_concordance_matrix.tab", 'w')
OUTFILE.write("\t" + "\t".join(NORMAL) + "\n")

for n in NORMAL:
    OUTFILE.write(n)
    for n2 in NORMAL:
        if n == n2:
            OUTFILE.write("\t100")
            continue
        file = SAMPLE_SAMPLE_DIR + "/" + n + "--" + n2 + "_concordance.tab"
        if not os.path.exists(file):
            file = SAMPLE_SAMPLE_DIR + "/" + n2 + "--" + n + "_concordance.tab"
        res = parse_sample_sample_concordance_tab(file)
        OUTFILE.write("\t" + res)
    OUTFILE.write("\n")

OUTFILE.close()

os.system('chmod -f 660 {0}'.format(OUTPUT_DIR + "/tumor_normal_concordance_matrix.tab"))
os.system('chmod -f 660 {0}'.format(OUTPUT_DIR + "/tumor_tumor_concordance_matrix.tab"))
os.system('chmod -f 660 {0}'.format(OUTPUT_DIR + "/normal_normal_concordance_matrix.tab"))



