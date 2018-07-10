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
import imp
from collections import defaultdict
import numpy as np
from math import log10
from math import pow


HOMOZYGOUS_P_VALUE_THRESHOLD = 0.999

desc = """Program to estimate tumor-normal sample contamination"""
parser = optparse.OptionParser(version='%prog version 0.1 30/October/2015', description=desc)
parser.add_option('-T', '--tumor_pileup', help='TUMOR PILEUP FILE [mandatory field]', type='string', action='store')
parser.add_option('-N', '--normal_pileup', help='NORMAL PILEUP FILE [mandatory field]', type='string', action='store')
parser.add_option('-D', '--conpair_dir', help='CONPAIR DIR [$CONPAIR_DIR by default]', action='store')
parser.add_option('-M', '--markers', help='MARKER FILE', type='string', action='store')
parser.add_option('-O', '--outfile', help='TXT OUTPUT FILE [stdout by default]', default="-", type='string', action='store')
parser.add_option('-P', '--precision', help='PRECISION IN THE 0%-10% RANGE', type='float', default=0.001, action='store')
parser.add_option('-Q', '--min_mapping_quality', help='MIN MAPPING QUALITY', default=10, type='int', action='store')

(opts, args) = parser.parse_args()

if opts.conpair_dir:
    CONPAIR_DIR = opts.conpair_dir
else:
    CONPAIR_DIR = os.environ['CONPAIR_DIR']

sys.path.append(CONPAIR_DIR + '/modules')

ContaminationModel = imp.load_source('/ContaminationModel', CONPAIR_DIR + '/modules/ContaminationModel.py')
ContaminationMarker = imp.load_source('/ContaminationMarker', CONPAIR_DIR + '/modules/ContaminationMarker.py')
Genotypes = imp.load_source('/Genotypes', CONPAIR_DIR + '/modules/Genotypes.py')

if not opts.tumor_pileup or not opts.normal_pileup:
    parser.print_help()
    sys.exit(1)
    
if not os.path.exists(opts.tumor_pileup):
    print('ERROR: Input tumor file {0} cannot be find.'.format(opts.tumor_pileup))
    sys.exit(1)
    
if not os.path.exists(opts.normal_pileup):
    print('ERROR: Input normal file {0} cannot be find.'.format(opts.normal_pileup))
    sys.exit(1)
    
if opts.markers:
    MARKER_FILE = opts.markers
else:
    MARKER_FILE = os.path.join(CONPAIR_DIR, 'data', 'markers', 'GRCh37.autosomes.phase3_shapeit2_mvncall_integrated.20130502.SNV.genotype.sselect_v4_MAF_0.4_LD_0.8.txt')

if not os.path.exists(MARKER_FILE):
    print('ERROR: Marker file {0} cannot be find.'.format(MARKER_FILE))
    sys.exit(2)

PRECISION = opts.precision
MMQ = opts.min_mapping_quality

def log10p(f):
    try:
        x = log10(f)
    except:
        x = -300
    return(x)


def drange(start, stop, step):
    r = start
    while r < stop:
        yield r
        r += step

checkpoints = [i for i in drange(0.0, 0.10 + opts.precision, opts.precision)]
checkpoints += [i for i in drange(0.10 + 0.01, 1.0 + 0.01, 0.01)]

Markers = ContaminationMarker.get_markers(MARKER_FILE)

Scores = ContaminationModel.create_conditional_likelihood_of_base_dict(checkpoints)
Normal_homozygous_genotype = defaultdict(lambda: defaultdict())

checkpoints = [i for i in drange(0.0, 0.10 + opts.precision, opts.precision)]
checkpoints += [i for i in drange(0.10 + 0.01, 0.5 + 0.01, 0.01)]

if opts.outfile != "-":
    outfile = open(opts.outfile, 'w')

file = open(opts.normal_pileup)
Data = []
for line in file:
    if line.startswith("[REDUCE RESULT]"):
	continue   
    pileup = ContaminationMarker.parse_mpileup_line(line, min_map_quality=MMQ)
    try:
        marker = Markers[pileup.chrom + ":" + pileup.pos]
    except:
        continue
    
    if pileup.Quals[marker.ref] == [] and pileup.Quals[marker.alt] == []:
        continue

    RAF = marker.RAF
    ref_basequals = pileup.Quals[marker.ref]
    alt_basequals = pileup.Quals[marker.alt]
    
    AA_likelihood, AB_likelihood, BB_likelihood = Genotypes.compute_genotype_likelihood(pileup.Quals[marker.ref], pileup.Quals[marker.alt], normalize=True)

    if AA_likelihood >= HOMOZYGOUS_P_VALUE_THRESHOLD:
        Normal_homozygous_genotype[pileup.chrom][pileup.pos] = {'genotype': marker.ref, 'AA_likelihood': AA_likelihood, 'AB_likelihood': AB_likelihood, 'BB_likelihood': BB_likelihood}
    elif BB_likelihood >= HOMOZYGOUS_P_VALUE_THRESHOLD:
        Normal_homozygous_genotype[pileup.chrom][pileup.pos] = {'genotype': marker.alt, 'AA_likelihood': AA_likelihood, 'AB_likelihood': AB_likelihood, 'BB_likelihood': BB_likelihood}
        
    
    p_AA, p_AB, p_BB = Genotypes.RAF2genotypeProb(RAF)
    lPAA = log10p(p_AA)
    lPAB = log10p(p_AB)
    lPBB = log10p(p_BB)
    
    # AA_AA, AA_BB, AA_AB, AB_AB, AB_AA, AB_BB, BB_BB, BB_AA, BB_AB

    
    priors = [lPAA*2, lPAA+lPBB, lPAA+lPAB, lPAB*2, lPAB+lPAA, lPAB+lPBB, lPBB*2, lPBB+lPAA, lPBB+lPAB]
    marker_data = [priors, ref_basequals, alt_basequals]
    Data.append(marker_data)
    
file.close()

D = np.zeros([len(checkpoints), 1],dtype='float64')
for marker_data in Data:
    A = np.zeros([len(checkpoints), 9],dtype='float64')
    for i in xrange(0, len(checkpoints)):
        A[i] += marker_data[0]
    A = ContaminationModel.likelihood_per_marker(A, Scores, checkpoints, marker_data[1], marker_data[2])
    for i in xrange(0, len(checkpoints)):
        D[i] += log10p(sum([pow(10,x ) for x in A[i]]))


cont = checkpoints[np.argmax(D)]

if opts.outfile == "-":
    print("Normal sample contamination level: " + str(100.0*cont) + "%")
else:
    outfile.write("Normal sample contamination level: " + str(100.0*cont) + "%\n")




file = open(opts.tumor_pileup)
checkpoints = [i for i in drange(0.0, 0.10 + opts.precision, opts.precision)]
checkpoints += [i for i in drange(0.10 + 0.01, 1.0 + 0.01, 0.01)]
Data = []
for line in file:
    if line.startswith("[REDUCE RESULT]"): 
        continue
    pileup = ContaminationMarker.parse_mpileup_line(line, min_map_quality=MMQ)
    
    try:
        normal_hom_genotype = Normal_homozygous_genotype[pileup.chrom][pileup.pos]['genotype']
    except:
        continue
    
    
    try:
        marker = Markers[pileup.chrom + ":" + pileup.pos]
    except:
        continue
    
    if pileup.Quals[marker.ref] == [] and pileup.Quals[marker.alt] == []:
        continue
    
    RAF = marker.RAF
    ref_basequals = pileup.Quals[marker.ref]
    alt_basequals = pileup.Quals[marker.alt]
    
    Normal_info = Normal_homozygous_genotype[pileup.chrom][pileup.pos]
    AA_likelihood = Normal_info['AA_likelihood']
    AB_likelihood = Normal_info['AB_likelihood']
    BB_likelihood = Normal_info['BB_likelihood']
    nlPAA = log10p(AA_likelihood)
    nlPAB = log10p(AB_likelihood)
    nlPBB = log10p(BB_likelihood)
    
    
    p_AA, p_AB, p_BB = Genotypes.RAF2genotypeProb(RAF)
    lPAA = log10p(p_AA)
    lPAB = log10p(p_AB)
    lPBB = log10p(p_BB)
    priors = [lPAA+nlPAA, lPBB+nlPAA,lPAB+nlPAA, lPAB+nlPAB, lPAA+nlPAB, lPBB+nlPAB, lPBB+nlPBB, lPAA+nlPBB, lPAB+nlPBB]
    marker_data = [priors, ref_basequals, alt_basequals]
    Data.append(marker_data)
    
file.close()



D = np.zeros([len(checkpoints), 1],dtype='float64')
for marker_data in Data:
    A = np.zeros([len(checkpoints), 9],dtype='float64')
    for i in xrange(0, len(checkpoints)):
        A[i] += marker_data[0]
    A = ContaminationModel.likelihood_per_marker(A, Scores, checkpoints, marker_data[1], marker_data[2])
    for i in xrange(0, len(checkpoints)):
        D[i] += log10p(sum([pow(10,x ) for x in A[i]]))
    

cont = checkpoints[np.argmax(D)]


if opts.outfile == "-":
    print("Tumor sample contamination level: " + str(100.0*cont) + "%")
else:
    outfile.write("Tumor sample contamination level: " + str(100.0*cont) + "%\n")
    outfile.close()

