#!/usr/bin/env python2.7

#
# Version 0.5 2015-09-02
# Ewa Grabowska (egrabowska@nygenome.org)
# New York Genome Center
#


import sys
import os
import numpy as np
from collections import defaultdict
from math import log10
##from Genotypes import *

baseQ_max = 60

def phred2prob(Q):
    return(np.float64(10.0**(-float(Q)/10)))


def create_conditional_likelihood_of_base_dict(checkpoints):
    
    D = defaultdict(lambda: defaultdict(dict))
    for bq in xrange(0, baseQ_max+1):
        Q = phred2prob(bq)/3

        f_AAAA_A = lambda x: (1-Q)
        f_AAAA_B = lambda x: Q
        f_BBBB_B = lambda x: (1-Q)
        f_ABAB_A = lambda x: 0.5
        f_ABAB_B = lambda x: 0.5
        
        f_AABB_A = lambda x: ((1-x) * (1 - Q)) + (x * Q)
        f_AABB_B = lambda x: (x * (1 - Q)) + ((1-x) * Q)
        f_AABA_A = lambda x: (1-0.5*x) * (1 - Q) + (0.5*x * Q)
        f_AABA_B = lambda x: (0.5*x) * (1 - Q) + (1-0.5*x) * Q
            
        f_ABAA_A = lambda x: (0.5 + 0.5*x) * (1 - Q) + (1-x)*0.5*Q
        f_ABAA_B = lambda x: (1-x)*0.5 * (1 - Q) + (0.5 + 0.5*x)  * Q
        for v in checkpoints:
            D['AABB_A'][v][bq] = log10(np.float64(f_AABB_A(v)))
            D['AABB_B'][v][bq] = log10(np.float64(f_AABB_B(v)))
            
            D['AABA_A'][v][bq] = log10(np.float64(f_AABA_A(v)))
            D['AABA_B'][v][bq] = log10(np.float64(f_AABA_B(v)))
            
            D['ABAA_A'][v][bq] = log10(np.float64(f_ABAA_A(v)))
            D['ABAA_B'][v][bq] = log10(np.float64(f_ABAA_B(v)))
            
            D['AAAA_A'][v][bq] = log10(np.float64(f_AAAA_A(v)))
            D['AAAA_B'][v][bq] = log10(np.float64(f_AAAA_B(v)))
            
            D['ABAB_A'][v][bq] = log10(np.float64(f_ABAB_A(v)))
            D['ABAB_B'][v][bq] = log10(np.float64(f_ABAB_B(v)))
            
    return(D)



def likelihood_per_marker(A, Scores, checkpoints, ref_basequals, alt_basequals):
    
    for bq in ref_basequals:
        for i in xrange(0, len(checkpoints)):
            v = checkpoints[i]
            ref_part = [Scores['AAAA_A'][v][bq], Scores['AABB_A'][v][bq], Scores['AABA_A'][v][bq], Scores['ABAB_A'][v][bq], Scores['ABAA_A'][v][bq], Scores['ABAA_B'][v][bq], Scores['AAAA_B'][v][bq], Scores['AABB_B'][v][bq], Scores['AABA_B'][v][bq]]
            A[i] += ref_part
    for bq in alt_basequals:
        for i in xrange(0, len(checkpoints)):
            v = checkpoints[i]
            alt_part = [Scores['AAAA_B'][v][bq], Scores['AABB_B'][v][bq], Scores['AABA_B'][v][bq], Scores['ABAB_B'][v][bq], Scores['ABAA_B'][v][bq], Scores['ABAA_A'][v][bq], Scores['AAAA_A'][v][bq], Scores['AABB_A'][v][bq], Scores['AABA_A'][v][bq]]
            A[i] += alt_part
    return(A)

