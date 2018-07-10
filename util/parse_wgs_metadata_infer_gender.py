#!/usr/bin/python

# Parses normal bedtools coverage files and creates gender.txt file.

########################################
# Version 0.1 (2016-07-22)
# Kanika Arora (karora@nygenome.org)
# New York Genome Center
########################################

import os
import sys
import argparse

########## Classes and Functions ##########

class ArgumentParser(argparse.ArgumentParser):
    def error(self, message):
	self.print_help(sys.stderr)
	self.exit(2, '\nERROR: %s\n\n' % (message))

def check_if_exists(file_or_dir_path, type=""):
    if type=="file":
        if not os.path.isfile(file_or_dir_path):
            print("ERROR: Required file {0} does not exist. Cannot run.".format(file_or_dir_path))
            sys.exit(1)
    elif type=="directory":
        if not os.path.isdir(file_or_dir_path):
            print("ERROR: Required file {0} does not exist. Cannot run.".format(file_or_dir_path))
            sys.exit(1)
    else:
        if not os.path.exists(file_or_dir_path):
            print("ERROR: {0} does not exist. Cannot run.".format(file_or_dir_path))
            sys.exit(1)

# GRCh37
auto_mappable = dict()
auto_mappable["GRCh37"] = 2881033286 - 196454806
x_mappable = dict()
x_mappable["GRCh37"] = 155270560 - 4170000
y_mappable = dict()
y_mappable["GRCh37"] = 59373566 - 33720000

################### Main ###################
parser = ArgumentParser(prog='parse_wgs_metadata_infer_gender.py', description='Parses normal bedtools coverage files and creates gender.txt file.', epilog='', formatter_class=lambda prog: argparse.ArgumentDefaultsHelpFormatter(prog, max_help_position=100, width=150))
parser.add_argument('-v', '--version', help='Print script version and exit.', action='store_true', default=False)
parser.add_argument('-p', '--project', help='WGS project directory.', required=True)
parser.add_argument('-t', '--tn_pairs', help='Tumor-normal pairing file (default: <PROJECT>/metadata/tumor_normal_pairs.txt')
parser.add_argument('-c', '--bedtools_cov_suffix',help='suffix for bedtools coverage file. File has to be in Sample_<sample>/qc directory.', default=".BedTools.coverage")
parser.add_argument('-r', '--reference', help='Reference genome.', default='GRCh37', choices=['GRCh37'])
args = parser.parse_args()
if args.version is True:
    print "="*10 + "parse_wgs_metadata_infer_gender" + "="*10 + "\n Version 0.1 (2016-07-22)\n Kanika Arora (karora@nygenome.org)\n New York Genome Center\n" + "="*52
    sys.exit()

PROJECT=args.project
if 'tn_pairs' in args and args.tn_pairs is not None:
    TN_PAIRS=args.tn_pairs
else:
    TN_PAIRS=os.path.join(PROJECT,"metadata","tumor_normal_pairs.txt")

## check if directories and files exist ##
check_if_exists(PROJECT,type="directory")
check_if_exists(TN_PAIRS,type="file")

REFERENCE=args.reference

t=open(TN_PAIRS)
for tn_line in t:
    if tn_line.startswith("#"):
	continue
    toks=tn_line.strip().split("\t")
    tumor=toks[0]
    normal=toks[1]
    auto_mean = 0
    x_mean = 0
    y_mean = 0
    bedtools_file = os.path.join(PROJECT,"Sample_"+normal,"qc",normal+args.bedtools_cov_suffix)
    check_if_exists(bedtools_file,type="file")
    f = open(bedtools_file)
    o = open(os.path.join(PROJECT,"Sample_"+normal,"qc",normal+".gender.txt"), "w")
    o.write("Sample\tAutosomal_Mean_Cov\tX_Mean_Cov\tY_Mean_Cov\tGender_Infered\n")
    for line in f:
        toks = line.strip().split()

        if toks[0] in ['1','2','3','4','5','6','7','8','9','10','11','12','13','14','15','16','17','18','19','20','21','22']:
            auto_mean += int(toks[1]) * int(toks[2])

        if toks[0]=='X':
            x_mean += int(toks[1]) * int(toks[2])

        if toks[0]=='Y':
            y_mean += int(toks[1]) * int(toks[2])

    normal_auto_mean = auto_mean*1.0/auto_mappable[REFERENCE]
    normal_x_mean = x_mean*1.0/x_mappable[REFERENCE]
    normal_y_mean = y_mean*1.0/y_mappable[REFERENCE]

    if x_mean>0 and y_mean>0:
        if (normal_x_mean > 0.75 * normal_auto_mean):
            o.write('{0}\t{1}\t{2}\t{3}\tFEMALE'.format(normal, normal_auto_mean, normal_x_mean, normal_y_mean))
        else:
            o.write('{0}\t{1}\t{2}\t{3}\tMALE'.format(normal, normal_auto_mean, normal_x_mean, normal_y_mean))
    f.close()
    o.close()
t.close()
 
