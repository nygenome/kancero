#!/usr/bin/env python

import pysam
import pandas as pd
import sys

class Wiggle():
    def __init__(self,
                 bam,
                 bed,
                 window=1000000,
                 mapping_quality=20):
        '''count reads in intervals
        '''
        self.window = window
        self.mapping_quality = mapping_quality
        self.bed = bed
        samfile = pysam.AlignmentFile(bam, "rb")
        self.chrom = False
        for chrom, start, end in self.get_intervals():
            self.write_header(chrom)
            self.chrom = chrom
            # only have this error trap for test data where contigs have chr for  
            # contigs of GRCh37
            try:
                count = samfile.count(chrom, start, end,
                                      read_callback=self.check_read)
            except ValueError:
                count = samfile.count('chr' + chrom, start, end,
                                      read_callback=self.check_read)
            sys.stdout.write(str(count) + '\n')

    def write_header(self, chrom):
        if self.chrom != chrom:
            if not 'chr' in chrom:
                chrom = 'chr' + chrom
            sys.stdout.write('fixedStep chrom=' + chrom + ' start=1 step=' + str(self.window) + ' span=' + str(self.window) + '\n')

    def check_read(self, read):
        '''https://github.com/shahcompbio/hmmcopy_utils/blob/master/src/bin/readCounter.cpp
            Script only filters for duplicate reads and
            read.MapQuality >= quality
            We are getting a small number of additional reads after filtering secondary and supplementary
        '''
        if not read.is_supplementary and \
                not read.is_secondary and \
                not read.is_duplicate and \
                not read.is_qcfail:
            return read.mapping_quality >= self.mapping_quality
        return False

    def get_intervals(self):
        with open(self.bed) as bed:
            for line in bed:
                if not line.startswith('#'):
                    sections = line.rstrip().split()
                    chrom = str(sections[0])
                    start = int(sections[1])
                    end = int(sections[2])
                    yield chrom, start, end


def main():
    bam = sys.argv[1]
    bed = sys.argv[2]
    window = sys.argv[3]
    mapping_quality = int(sys.argv[4])
    Wiggle(bam, bed,
           window=window,
           mapping_quality=mapping_quality)

if __name__ == "__main__":
    # execute only if run as a script
    main()
