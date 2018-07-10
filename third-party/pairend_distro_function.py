#!/usr/bin/env python
#  (c) 2012 - Ryan M. Layer
#  Hall Laboratory
#  Quinlan Laboratory
#  Department of Computer Science
#  Department of Biochemistry and Molecular Genetics
#  Department of Public Health Sciences and Center for Public Health Genomics,
#  University of Virginia
# Refactored by Jennifer M Shelton to be a callable function 01/21/18
#  rl6sf@virginia.edu

import sys
from operator import itemgetter
from optparse import OptionParser
import pysam


def median(L):
    if len(L) % 2 == 1:
        return L[len(L)/2]
    mid = len(L) / 2 - 1
    return (L[mid] + L[mid+1]) / 2.0


def unscaled_upper_mad(xs):
    """Return a tuple consisting of the median of xs followed by the
    unscaled median absolute deviation of the values in xs that lie
    above the median.
    """
    xs.sort()
    med = median(xs)
    umad = median([x - med for x in xs if x > med])
    return med, umad


def mean_std(L):
    s = sum(L)
    mean = s / float(len(L))
    sq_sum = 0.0
    for v in L:
        sq_sum += (v - mean)**2.0
    var = sq_sum / float(len(L))
    return mean, var**0.5


def get_paired_end_metrics(bam, read_length, output_file, number=10000,
                           extend=5, mads=10, testing=False):
    '''
        return values for lumpy call.
        read_length = sequence read length
        num = Number to sample
        mads = Outlier cutoff in # of median absolute deviations (unscaled, upper only)
    '''
    required = 97
    restricted = 3484
    flag_mask = required | restricted

    L = []
    c = 0
    
    if not testing:
        sam = pysam.AlignmentFile(bam, 'rb')
        for num, record in enumerate(sam):
            if c >= number:
                break
            flag = int(record.flag)
            refname = record.reference_name
            mate_refname = record.next_reference_name
            isize = int(record.template_length)
            want = mate_refname == refname and flag & flag_mask == required and isize >= 0
            if want:
                c += 1
                L.append(isize)
        # warn if very few elements in distribution
        min_elements = 1000
        if len(L) < min_elements:
            sys.stderr.write("Warning: only %s elements in distribution (min: %s)\n" % (len(L), min_elements))
            mean = "NA"
            stdev = "NA"
        else:
            # Remove outliers
            med, umad = unscaled_upper_mad(L)
            upper_cutoff = med + mads * umad
            L = [v for v in L if v < upper_cutoff]
            new_len = len(L)
            removed = c - new_len
            sys.stderr.write("Removed %d outliers with isize >= %d\n" %
                (removed, upper_cutoff))
            c = new_len

            mean, stdev = mean_std(L)
            start = int(read_length)
            end = int(mean + extend * stdev)

            H = [0] * (end - start + 1)
            s = 0

            for x in L:
                if (x >= start) and (x <= end):
                    j = int(x - start)
                    H[j] = H[ int(x - start) ] + 1
                    s += 1

            f = open(output_file, 'w')

            for i in range(end - start):
                o = str(i) + "\t" + str(float(H[i])/float(s)) + "\n"
                f.write(o)


            f.close()
            return mean, stdev
    elif testing:
        return 300, 20

