#!/usr/bin/env python2.7

# New York Genome Center
# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2014) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 0.2
# Author: Ewa A Grabowska (egrabowska@nygenome.org)

import sys
import os
import argparse
import math
import imp
import glob
import pandas as pd
from collections import defaultdict

desc = """Program to generate genotype matrix for all samples in the project based on pileup files"""
parser = argparse.ArgumentParser(version='%prog version 0.2 20/May/2016', description=desc)
parser.add_argument('-P', '--pileup_manifest', help='Manifest of pileup files [mandatory field]')
parser.add_argument('-F', '--tumor_normal_pairs', help='METADATA FILE WITH TAB-SEPARATED T/N PAIRS IN EACH LINE', required=True)
parser.add_argument('-D', '--conpair_dir', help='CONPAIR DIR', required=True)
parser.add_argument('-M', '--markers', help='MARKER FILE', required=True)
parser.add_argument('-C', '--min_cov', help='MIN COVERAGE TO CALL GENOTYPE', default=10, type=int)
parser.add_argument('-O', '--outfile', help='TXT OUTPUT FILE [stdout by default]', default="-")
parser.add_argument('-Q', '--min_mapping_quality', help='MIN MAPPING QUALITY', default=10, type=int)
parser.add_argument('-B', '--min_base_quality', help='MIN BASE QUALITY', default=20, type=int)
##parser.add_argument('-H', '--normal_homozygous_markers_only', help='USE ONLY MARKERS THAT ARE HOMOZYGOUS IN THE NORMAL SAMPLE (concordance will not be affected by CNV)', default=False, action='store_true')

args = parser.parse_args()

#if args.conpair_dir:
CONPAIR_DIR = args.conpair_dir
#else:
#    CONPAIR_DIR = os.environ['CONPAIR_DIR']

sys.path.append(CONPAIR_DIR + '/modules/')

ContaminationMarker = imp.load_source('/ContaminationMarker', CONPAIR_DIR + '/modules/ContaminationMarker.py')

if not args.pileup_manifest or not args.tumor_normal_pairs:
    parser.print_help()
    sys.exit(1)

MARKER_FILE = args.markers

if not os.path.exists(args.pileup_manifest):
    print('ERROR: Pileuo manifest {0} cannot be found.'.format(args.pileup_manifest))
    sys.exit(2)

if not os.path.exists(MARKER_FILE):
    print('ERROR: Marker file {0} cannot be found.'.format(MARKER_FILE))
    sys.exit(2)
    
if args.outfile != "-":
    outfile = open(args.outfile, 'w')
    
Markers = ContaminationMarker.get_markers(MARKER_FILE)
COVERAGE_THRESHOLD = args.min_cov
MMQ = args.min_mapping_quality
MBQ = args.min_base_quality
##AA_BB_only = args.normal_homozygous_markers_only

pairs_UniqueSamples = []
f = open(args.tumor_normal_pairs)
for line in f:
    if "#" in line:
        continue
    line = line.split()
    pairs_UniqueSamples.append(line[0])
    pairs_UniqueSamples.append(line[1])
f.close()
pairs_UniqueSamples = list(set(pairs_UniqueSamples))

print("Analysing {} unique samples....".format(str(len(pairs_UniqueSamples))))

data = pd.read_csv(args.pileup_manifest)
D = {}

UniqueSamples = data.sample_id


if len(pairs_UniqueSamples) != len(UniqueSamples):
    missing = [sample for sample in pairs_UniqueSamples if not sample in UniqueSamples.unique()]
    print('ERROR: some samples are missing from the manifest indicating they had no Conpair output when kancero was called :' ,  missing)

for sample in UniqueSamples:
    pileup_file = data[(data.sample_id == sample)].pileup.values[0]
    genotype_likelihoods = ContaminationMarker.genotype_likelihoods_for_markers(Markers, pileup_file, min_map_quality=MMQ, min_base_quality=MBQ)
    D[sample] = genotype_likelihoods


if args.outfile != "-":
    outfile = open(args.outfile, 'w')
    outfile.write("chr\tpos\t" + "\t".join(str(e) for e in UniqueSamples) + "\n")
else:
    print("chr\tpos\t" + "\t".join(str(e) for e in UniqueSamples))

G = ['0/0', '0/1', '1/1']

for marker in Markers:
    line_to_output = "\t".join(marker.split(":"))
    for sample in UniqueSamples:
        GL = D[sample][marker]
        if GL is None or GL['coverage'] < COVERAGE_THRESHOLD:
            line_to_output += "\tNA"
            continue
        genotype = G[GL['likelihoods'].index(max(GL['likelihoods']))]
        line_to_output += "\t" + genotype
    if args.outfile != "-":
        outfile.write(line_to_output + "\n")
    else:
        print(line_to_output)
            
        

    


