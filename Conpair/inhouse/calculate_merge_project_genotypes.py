#!/usr/bin/env python2.7

# New York Genome Center
# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2014) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 0.1
# Author: Ewa A Grabowska (egrabowska@nygenome.org)

import sys
import os
import optparse
import math
import imp
from collections import defaultdict

desc = """Program to generate genotype matrix for all samples in the project based on pileup files"""
parser = optparse.OptionParser(version='%prog version 0.1 7/March/2016', description=desc)
parser.add_option('-P', '--pileup_dir', help='DIR WITH ALL PILEUP FILES [mandatory field]', action='store')
parser.add_option('-F', '--tumor_normal_pairs', help='METADATA FILE WITH TAB-SEPARATED T/N PAIRS IN EACH LINE', action='store')
parser.add_option('-D', '--conpair_dir', help='CONPAIR DIR [$CONPAIR_DIR by default]', action='store')
parser.add_option('-M', '--markers', help='MARKER FILE [Conpair-GRCh37-default]', action='store')
parser.add_option('-C', '--min_cov', help='MIN COVERAGE TO CALL GENOTYPE', default=10, type='int', action='store')
parser.add_option('-O', '--outfile', help='TXT OUTPUT FILE [stdout by default]', default="-", type='string', action='store')
parser.add_option('-Q', '--min_mapping_quality', help='MIN MAPPING QUALITY', default=10, type='int', action='store')
parser.add_option('-B', '--min_base_quality', help='MIN BASE QUALITY', default=20, type='int', action='store')
parser.add_option('--pileup_extension', help='PILEUP FILE NAME FORMAT: sample_id + pileup_extension [.pileup.txt by default]', default=".pileup.txt", action='store' )
##parser.add_option('-H', '--normal_homozygous_markers_only', help='USE ONLY MARKERS THAT ARE HOMOZYGOUS IN THE NORMAL SAMPLE (concordance will not be affected by CNV)', default=False, action='store_true')

(opts, args) = parser.parse_args()

if opts.conpair_dir:
    CONPAIR_DIR = opts.conpair_dir
else:
    CONPAIR_DIR = os.environ['CONPAIR_DIR']
    
sys.path.append(CONPAIR_DIR + '/modules/')

ContaminationMarker = imp.load_source('/ContaminationMarker', CONPAIR_DIR + '/modules/ContaminationMarker.py')

if not opts.pileup_dir or not opts.tumor_normal_pairs:
    parser.print_help()
    sys.exit(1)

if opts.markers:
    MARKER_FILE = opts.markers
else:
    MARKER_FILE = os.path.join(CONPAIR_DIR, 'data', 'markers', 'GRCh37.autosomes.phase3_shapeit2_mvncall_integrated.20130502.SNV.genotype.sselect_v4_MAF_0.4_LD_0.8.txt')

if not os.path.exists(MARKER_FILE):
    print('ERROR: Marker file {0} cannot be find.'.format(MARKER_FILE))
    sys.exit(2)
    
if opts.outfile != "-":
    outfile = open(opts.outfile, 'w')
    
Markers = ContaminationMarker.get_markers(MARKER_FILE)
COVERAGE_THRESHOLD = opts.min_cov
MMQ = opts.min_mapping_quality
MBQ = opts.min_base_quality
##AA_BB_only = opts.normal_homozygous_markers_only

UniqueSamples = []
f = open(opts.tumor_normal_pairs)
for line in f:
    if "#" in line:
        continue
    line = line.split()
    UniqueSamples.append(line[0])
    UniqueSamples.append(line[1])
f.close()
UniqueSamples = list(set(UniqueSamples))

print("Analysing {} unique samples....".format(str(len(UniqueSamples))))

D = {}
for sample in UniqueSamples:
    pileup_file = os.path.join(opts.pileup_dir, sample + opts.pileup_extension)
    if not os.path.exists(pileup_file):
        print('ERROR: Pileup file {0} cannot be find.'.format(pileup_file))
        sys.exit(1)
    genotype_likelihoods = ContaminationMarker.genotype_likelihoods_for_markers(Markers, pileup_file, min_map_quality=MMQ, min_base_quality=MBQ)
    D[sample] = genotype_likelihoods


if opts.outfile != "-":
    outfile = open(opts.outfile, 'w')
    outfile.write("chr\tpos\t" + "\t".join(UniqueSamples) + "\n")
else:
    print("chr\tpos\t" + "\t".join(UniqueSamples))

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
    if opts.outfile != "-":
        outfile.write(line_to_output + "\n")
    else:
        print(line_to_output)
            
        

    


