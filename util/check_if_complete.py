#!/usr/bin/env python
# Version 0.1 (2016-02-08)
# Kanika Arora (karora@nygenome.org)

import sys
import os

class bcolors:
    HEADER = '\033[95m'
    OKBLUE = '\033[94m'
    OKGREEN = '\033[92m'
    WARNING = '\033[93m'
    FAIL = '\033[91m'
    ENDC = '\033[0m'
    BOLD = '\033[1m'
    UNDERLINE = '\033[4m'

def count_variants(file):
    ## count number of variants in a VCF or annotated.txt file
    f=open(file)
    count = 0
    for line in f.readlines():
	if line.startswith("#") or line.startswith("CHROM"):
	    continue
	else:
	    count+=1
    f.close()
    return(count)

def get_missing_chr(file):
    ## Get chromosomes for which no variants are called in a file
    f = open(file)
    hash = dict()
    for line in f.readlines():
        if line.startswith("#"):
            continue
        toks = line.strip().split("\t")
        if toks[0] not in hash:
            hash[toks[0]]=0
        hash[toks[0]]+=1
    f.close()
    warning_for_chr=[]
    for chr in ["1","2","3","4","5","6","7","8","9","10","11","12","13","14","15","16","17","18","19","20","21","22","X"]:
        if chr not in hash:
            warning_for_chr.append(chr)
    return(warning_for_chr)


if len(sys.argv) < 2:
    print 'Usage: {0} PROJECT_DIR [TUMOR_NORMAL_PAIRS.TXT file].'.format(sys.argv[0])
    sys.exit()
PROJECT=sys.argv[1]
if len(sys.argv) > 2:
    TUMOR_NORMAL_PAIRS = sys.argv[2]
else:
    TUMOR_NORMAL_PAIRS = '{0}/metadata/tumor_normal_pairs.txt'.format(PROJECT)

if not os.path.exists(TUMOR_NORMAL_PAIRS):
    print 'ERROR: Required file {0} does not exist.'.format(TUMOR_NORMAL_PAIRS)
    sys.exit()
version = "5B"
if version == "5B":
    suffix_list = ['snv.mutect.v1.1.7.vcf', 'snv.strelka.v1.0.14.vcf', 'snv.lofreq.v2.1.3a.vcf', 'indel.scalpel.v0.5.3.vcf', 'indel.pindel.v0.2.5a8.vcf', 'indel.strelka.v1.0.14.vcf', "snv.union.v"+version+".annotated.vcf", "indel.union.v"+version+".annotated.vcf", "union.v"+version+".annotated.vcf"]
elif version == "5":
    suffix_list = ['snv.mutect.v1.1.4.vcf', 'snv.strelka.v1.0.13.vcf', 'snv.lofreq.v2.0.0.vcf', 'indel.scalpel.v0.4.1.vcf', 'indel.pindel.v0.2.5a8.vcf', 'indel.strelka.v1.0.13.vcf', "snv.union.v"+version+".annotated.vcf", "indel.union.v"+version+".annotated.vcf", "union.v"+version+".annotated.vcf"]

f=open(TUMOR_NORMAL_PAIRS) ###_snv-complete.txt'.format(PROJECT))

for line in f.readlines():
    # Read tumor-normal pairing information 
    if line.startswith("#"):
	continue
    toks = line.strip().split("\t")
    tumor = toks[0]
    normal = toks[1]
    print "-"*50
    num_warnings=0
    num_errors=0
    print 'Checking files for {0}--{1}'.format(tumor, normal)

    if not os.path.isdir('{0}/Sample_{1}'.format(PROJECT,tumor)):
	print bcolors.FAIL + 'ERROR: Sample directory {0}/Sample_{1} does not exist.'.format(PROJECT,tumor) + bcolors.ENDC
	continue
    if not os.path.isdir('{0}/Sample_{1}/analysis'.format(PROJECT,tumor)):
        print bcolors.FAIL + 'ERROR: Analysis directory {0}/Sample_{1}/analysis does not exist.'.format(PROJECT,tumor) + bcolors.ENDC
        continue

    for suffix in suffix_list:
	if "union" in suffix and num_errors > 0: 
	    ## do not look for union files if at least one of the caller files is missing
	    continue
	FILE='{0}/Sample_{1}/analysis/{1}--{2}.{3}'.format(PROJECT,tumor, normal, suffix)

        if not os.path.isfile(FILE):
	    print bcolors.FAIL + 'ERROR: {0} does not exist.'.format(FILE) + bcolors.ENDC
	    num_errors+=1
	    continue
	missing_chromosomes = get_missing_chr(FILE)
	if len(missing_chromosomes) > 0:
	    num_warnings+=1
	    print bcolors.WARNING + 'WARNING: No mutations found in chromosome(s) {0} in file {1}'.format(",".join(missing_chromosomes),FILE) + bcolors.ENDC
    if num_errors > 0:
	continue

    # If all caller outputs exist, check if the number of variants in the union.vcf file and union.annotated.txt are the same 
    num_calls_union_vcf = count_variants('{0}/Sample_{1}/analysis/{1}--{2}.union.v{3}.vcf'.format(PROJECT,tumor, normal, version))
    num_calls_union_txt = count_variants('{0}/Sample_{1}/analysis/{1}--{2}.union.v{3}.annotated.txt'.format(PROJECT,tumor, normal, version))
    if num_calls_union_vcf != num_calls_union_txt:
	num_warnings+=1
	print bcolors.WARNING + 'WARNING: Number of variants in {0}/Sample_{1}/analysis/{1}--{2}.union.v{3}.vcf and {0}/Sample_{1}/analysis/{1}--{2}.union.v{3}.annotated.txt are different.'.format(PROJECT,tumor, normal, version) + bcolors.ENDC

    if num_warnings == 0 and num_errors == 0:
	print bcolors.OKGREEN + 'All files look okay' + bcolors.ENDC
f.close()
