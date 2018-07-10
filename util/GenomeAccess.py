#!/bin/env python

import sys
import os
import gzip


class GenomeAccess:

    genomicFile = None
    genomicIndexFile = None
    allChromosomes = None

    
    def __createIndexFile(self, file):

        from pysam import faidx

        faidx(file)


    def __chromNames(self):

        file = open(self.genomicIndexFile)

        Chr = []

        while True:
            line = file.readline()
            if not line:
                break
            line = line.split()
            Chr.append(line[0])

        file.close()

        self.allChromosomes = Chr

    def __initiate(self):
        self._Indexing = {}
        f = open(self.genomicIndexFile, 'r')
        while True:
            line = f.readline()
            if not line:
                break
            line = line.split()
            self._Indexing[line[0]] = {'length': int(line[1]), 'startBit': int(line[2]), 'seqLineLength': int(line[3]), 'lineLength': int(line[4])}
        f.close()
        
        if self.genomicFile.endswith(".gz"):
            self.__f = gzip.open(self.genomicFile, 'rb')
        else:
            self.__f = open(self.genomicFile, 'r')

    def close(self):

        self.__f.close()

    def _load_genome(self, file):
        
        if file.endswith('.fa.gz'):
            if os.path.exists(file[:-3] + ".fai") == False:
                self.__createIndexFile(file[:-3])
            self.genomicIndexFile =  file[:-3] + ".fai"
        else:
            if os.path.exists(file + ".fai") == False:
                self.__createIndexFile(file)
            self.genomicIndexFile =  file + ".fai"
        
        self.genomicFile = file
        self.__chromNames()
        self.__initiate()

        return(self)


            
    def getSequence(self, chr, start=1, stop=None):
        
        if chr not in self.allChromosomes:
            print("Unknown chromosome!")
            return(-1)
        
        if stop is None:
            stop = self._Indexing[chr]['length']
        

        self.__f.seek(self._Indexing[chr]['startBit']+start-1+(start-1)/self._Indexing[chr]['seqLineLength'])
        
        l = stop-start+1
        x = 1 + l/self._Indexing[chr]['seqLineLength']
        
        w = self.__f.read(l+x)
        w = w.replace("\n", "")[:l]
        return w.upper()

        


def openRef(file="/gpfs/commons/datasets/old-nygc-resources/Indexes/bwa/human_g1k_v37.fasta"):

    if os.path.exists(file) == False:
        print("The input file: " + file + " does NOT exist!")
        sys.exit(1)
        

    if file.endswith('.fa.gz'):
        g_a = GenomeAccess()
        return(g_a._load_genome(file))
        
    elif file.endswith('.fa') or file.endswith('.fasta'):
        g_a = GenomeAccess()
        return(g_a._load_genome(file))

    else:
        print("Unrecognizable format of the file: " + file)
        sys.exit(1)


