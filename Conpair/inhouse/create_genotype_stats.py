#!/usr/bin/env python2.7

#
# Version 1.0 2014-11-04
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#

import sys
import os
from collections import defaultdict

if len(sys.argv) != 3:
    sys.stderr.write("Usage: {0} GENOTYPE_TAB OUTFILE\n".format(sys.argv[0]))
    sys.exit(1)
    
GENOTYPE_FILE = sys.argv[1]
OUTFILE = sys.argv[2]

if not os.path.exists(GENOTYPE_FILE):
    print('ERROR: Genotype file {0} cannot be found.'.format(GENOTYPE_FILE))
    sys.exit(1)
    
genotype_tab = open(GENOTYPE_FILE)
SAMPLES = genotype_tab.readline().rstrip().split("\t")[2:]

D = defaultdict(lambda : defaultdict(int))
for line in genotype_tab:
    line = line.rstrip().split("\t")[2:]
    for i in xrange(0, len(line)):
        D[SAMPLES[i]][line[i]] += 1

genotype_tab.close()

out = open(OUTFILE, 'w')
out.write("\t" + "\t".join(SAMPLES) + "\n")
for g in ["0/0", "0/1", "1/1", "NA"]:
    out.write(g)
    for s in SAMPLES:
        out.write("\t" + str(D[s][g]))
    out.write("\n")
out.close()

os.system('chmod 660 {0}'.format(OUTFILE))