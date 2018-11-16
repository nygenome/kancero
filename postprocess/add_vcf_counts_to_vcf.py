#!/usr/bin/env python2.7

################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 0.5 (2018-09-05)
# Author: Kanika Arora (karora@nygenome.org)
##################### /COPYRIGHT ###############################################
################################################################################


import pysam
import sys
import argparse
import os
import re

header=dict()

def add_new_header_field(KEY, VALUE):
    if KEY not in header:
        header[KEY]=''
    header[KEY]=header[KEY]+"##{0}={1}\n".format(KEY,VALUE)

class ArgumentParser(argparse.ArgumentParser):
    def error(self, message):
        self.print_help(sys.stderr)
        self.exit(2, '\nERROR: %s\n\n' % (message))

def check_if_exists(file_or_dir_path, type="file"):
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

def compute_vaf(alt_count,dp):
    '''
        Compute VAF from dp and alt_count.
    '''
    if not isinstance(alt_count,(int,long)):
        if str(int(alt_count)) == alt_count:
            alt_count=int(alt_count)
        else:
            raise ValueError("alt_count should be an integer. "+alt_count+" provided. Cannot run")
    if not isinstance(dp,(int,long)):
        if str(int(dp)) == dp:
            dp=int(dp)
        else:
            raise ValueError("dp should be an integer. "+dp+" provided. Cannot run")
    if alt_count > dp:
        raise ValueError("alt_count {0} is greater than depth {1}.".format(alt_count,dp))
    return (0 if dp==0 else round(float(alt_count)/dp,4))


def is_complex(ref, alt):
    '''
        Test if a variant is complex. Skips variants
        with an anchor base.
    '''
    complex = False
    if len(ref) != len(alt) \
        and len(ref) > 1 \
        and len(alt) > 1 \
        and ref[0] != alt[0]:
            complex = True
    return complex


def is_too_long(ref, alt, MAX_INDEL_LEN):
    '''
    Test if an INDEL is too long given the length cut off.
    '''
    too_long = False
    if (len(ref) > MAX_INDEL_LEN or len(alt) > MAX_INDEL_LEN):
        too_long = True
    return too_long


def read_pileup_return_count(samfile, chr, pos, ref,
                             alt, MIN_MQ=10, MIN_BQ=10,
                             testing=False):
    ref_reads=dict()
    alt_reads=dict()
    other_reads=dict()
    all_reads=dict()
    other_alleles=dict()
    f1r2_reads=dict()
    f2r1_reads=dict()
    properly_paired_reads=dict()
    fwd_reads=dict()
    rev_reads=dict()
    pileup=samfile.pileup(chr, pos - 1, pos)
    for pileupcolumn in pileup:
        if pileupcolumn.pos == pos - 1:
            for pileupread in pileupcolumn.pileups:
                # if the position in the read is .is_del pos is none so take next
                pos_in_read = pileupread.query_position_or_next
#                print ('pos_in_read', pos_in_read, pos, ref, alt)
#                print('VERSION', pysam.__version__)
#               ==========================
#               pysam == 0.8.2.1 or pos_in_read == None for some lines breaking the script
                #  ==========================
                #  pysam filters secondary, dup, and qcfail by default unless nofilter is used
                #  ==========================
                BQ = pileupread.alignment.query_qualities[pos_in_read]
                MQ = pileupread.alignment.mapping_quality
                if testing:
                    if pileupread.alignment.is_duplicate:
                        print('is_duplicate')
                        sys.exit(0)
                    if pileupread.alignment.is_qcfail:
                        print('is_qcfail')
                        sys.exit(0)
                if BQ < MIN_BQ \
                        or MQ < MIN_MQ \
                        or pileupread.alignment.is_supplementary:
                    continue
                read_name = pileupread.alignment.query_name
                # Check strand of reads
                if pileupread.alignment.is_reverse is False:
                    fwd_reads[read_name]=1
                else:
                    rev_reads[read_name]=1
                #Check if properly paired
                if pileupread.alignment.is_proper_pair is True:
                    properly_paired_reads[read_name]=1
                    #If properly paired, check if read-pair in F1R2 or F2R1 orientation
                    if pileupread.alignment.is_reverse is False and pileupread.alignment.is_read1:
                        f1r2_reads[read_name]=1
                    else:
                        f2r1_reads[read_name]=1
                if pos_in_read + len(ref) > pileupread.alignment.query_alignment_end or pos_in_read + len(alt) > pileupread.alignment.query_alignment_end:
                    continue                
                if read_name not in all_reads:
                    all_reads[read_name]=0
                all_reads[read_name]+=1
                ## Check if read has ref allele or alt allele
                if pileupread.indel == 0 and pileupread.alignment.query_sequence[pos_in_read:pos_in_read+len(ref)] == ref:
                    if read_name not in ref_reads:
                        ref_reads[read_name]=0
                    ref_reads[read_name]+=1
                elif pileupread.indel == len(alt) - len(ref) and pileupread.alignment.query_sequence[pos_in_read:pos_in_read+len(alt)] == alt:
                    if read_name not in alt_reads:
                        alt_reads[read_name]=0
                    alt_reads[read_name]+=1
                else:
                    if read_name not in other_reads:
                        other_reads[read_name]=0
                    other_reads[read_name]+=1
    remove_reads=dict()
    for key in ref_reads:
        if ref_reads[key] != all_reads[key]:
            remove_reads[key]=1
    for key in alt_reads:
        if alt_reads[key] != all_reads[key]:
            remove_reads[key]=1
    for key in other_reads:
        if other_reads[key] != all_reads[key]:
            remove_reads[key]=1
    for key in remove_reads:
        ref_reads.pop(key,None)
        alt_reads.pop(key,None)
        other_reads.pop(key,None)
        all_reads.pop(key,None)
    ref_count=len(ref_reads.keys())
    alt_count=len(alt_reads.keys())
    other_count=len(other_reads.keys())
    dp=len(all_reads.keys())
    vaf=compute_vaf(alt_count,dp)
    f1r2_ref=len(list(set(ref_reads.keys()) & set(f1r2_reads.keys())))
    f1r2_alt=len(list(set(alt_reads.keys()) & set(f1r2_reads.keys())))
    f2r1_ref=len(list(set(ref_reads.keys()) & set(f2r1_reads.keys())))
    f2r1_alt=len(list(set(alt_reads.keys()) & set(f2r1_reads.keys())))
    fwd_ref=len(list(set(ref_reads.keys()) & set(fwd_reads.keys())))
    fwd_alt=len(list(set(alt_reads.keys()) & set(fwd_reads.keys())))
    rev_ref=len(list(set(ref_reads.keys()) & set(rev_reads.keys())))
    rev_alt=len(list(set(alt_reads.keys()) & set(rev_reads.keys())))
    proper_paired_ref=len(list(set(ref_reads.keys()) & set(properly_paired_reads.keys())))
    proper_paired_alt=len(list(set(alt_reads.keys()) & set(properly_paired_reads.keys())))
    not_proper_paired_ref=len(ref_reads.keys())-proper_paired_ref
    not_proper_paired_alt=len(alt_reads.keys())-proper_paired_alt
    #new_ids=["AD","DP","AF","F1R2","F2R1","FWD","REV","PROPER_PAIRED","NOT_PROPER_PAIRED"]
    return('{0},{1}'.format(ref_count,alt_count), str(dp), str(vaf),'{0},{1}'.format(f1r2_ref,f1r2_alt), '{0},{1}'.format(f2r1_ref,f2r1_alt), '{0},{1}'.format(fwd_ref,fwd_alt), '{0},{1}'.format(rev_ref,rev_alt), '{0},{1}'.format(proper_paired_ref,proper_paired_alt), '{0},{1}'.format(not_proper_paired_ref,not_proper_paired_alt))


def __main__():
    parser = ArgumentParser(prog='parse_vcf_add_pileup_counts',
                            description='Runs pileup on tumor and normal bam files to compute allele counts for bi-allelic SNV variants in VCF file and adds pileup format columns to the VCF file.', epilog='',
                            formatter_class=lambda prog: argparse.ArgumentDefaultsHelpFormatter(prog, max_help_position=100, width=150))
    parser.add_argument('-t', '--tumor_bam', help = 'Tumor BAM file.', required=True)
    parser.add_argument('-n', '--normal_bam', help = 'Normal BAM file.', required=True)
    parser.add_argument('-v', '--vcf', help = 'SNV VCF file.', required=True)
    parser.add_argument('-o', '--output', help = 'Output VCF file.', required=True)
    parser.add_argument('-b', '--min_base_quality', help='Minimum base quality', default=10, type=int)
    parser.add_argument('-m', '--min_mapping_quality', help='Minimum mapping quality',
                        default=10, type=int)
    parser.add_argument('-i', '--max_indel_len_for_count',
                        help='Maximum indel length for generating counts',
                        default=10, type=int)
    args=parser.parse_args()
    # name variables
    TBAM=args.tumor_bam
    NBAM=args.normal_bam
    VCF=args.vcf
    OUT=args.output
    MIN_BQ=args.min_base_quality
    MIN_MQ=args.min_mapping_quality
    MAX_INDEL_LEN=args.max_indel_len_for_count
    # test files
    check_if_exists(TBAM)
    check_if_exists(NBAM)
    check_if_exists(VCF)

    TumorSamFile=pysam.AlignmentFile(TBAM, "rb")
    NormalSamFile=pysam.AlignmentFile(NBAM, "rb")

    f=open(VCF)
    o=open(OUT,"w")
    seen=0
    for line in f:
        if line.startswith("#"):
            o.write(line)
            if line.startswith("##FORMAT") and seen==0:
                o.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles. Not annotated for indels greater than ' + str(MAX_INDEL_LEN) + ' bp">\n')
                o.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth of coverage: Number of reads covering site">\n')
                o.write('##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction of alternate allele in the sample. Not annotated for indels greater than ' + str(MAX_INDEL_LEN) + ' bp">\n')
                o.write('##FORMAT=<ID=F1R2,Number=R,Type=Integer,Description="Count of reads in F1R2 pair orientation supporting each allele. Not annotated for indels greater than ' + str(MAX_INDEL_LEN) + ' bp">\n')
                o.write('##FORMAT=<ID=F2R1,Number=R,Type=Integer,Description="Count of reads in F2R1 pair orientation supporting each allele. Not annotated for indels greater than ' + str(MAX_INDEL_LEN) + ' bp">\n')
                o.write('##FORMAT=<ID=FWD,Number=R,Type=Integer,Description="Count of reads in forward strand supporting each allele. Not annotated for indels greater than ' + str(MAX_INDEL_LEN) + ' bp">\n')
                o.write('##FORMAT=<ID=REV,Number=R,Type=Integer,Description="Count of reads in forward strand supporting each allele. Not annotated for indels greater than ' + str(MAX_INDEL_LEN) + ' bp">\n')
                o.write('##FORMAT=<ID=PROPER_PAIRED,Number=R,Type=Integer,Description="Count of reads that are properly paired supporting each allele. Not annotated for indels greater than ' + str(MAX_INDEL_LEN) + ' bp">\n')
                o.write('##FORMAT=<ID=NOT_PROPER_PAIRED,Number=R,Type=Integer,Description="Count of reads that are not properly paired (discordant read pairs) supporting each allele. Not annotated for indels greater than ' + str(MAX_INDEL_LEN) + ' bp">\n')
                seen=1
        else:
            new_ids=["AD", "DP", "AF", "F1R2", "F2R1", "FWD", "REV",
                     "PROPER_PAIRED", "NOT_PROPER_PAIRED"]
            line=line.strip()
            toks=line.split("\t")
            chrom = toks[0]
            pos = toks[1]
            ref = toks[3]
            alt = toks[4]
            too_long = is_too_long(ref, alt, MAX_INDEL_LEN)
            complex = is_complex(ref, alt)
            if complex or too_long:
                o.write("\t".join(toks)+"\n")
            else:
                toks[8] = toks[8]+":"+":".join(new_ids)
                (AD,DP,AF,F1R2,F2R1,FWD,REV,PROPER_PAIRED,NOT_PROPER_PAIRED) = read_pileup_return_count(NormalSamFile, chrom,
                                                                                                        int(pos),
                                                                                                        ref, alt,
                                                                                                        MIN_MQ=10, MIN_BQ=10)
                toks[9]=toks[9]+":"+":".join([AD, DP, AF, F1R2, F2R1, FWD, REV,
                                              PROPER_PAIRED, NOT_PROPER_PAIRED])
                (AD,DP,AF,F1R2,F2R1,FWD,REV,PROPER_PAIRED,NOT_PROPER_PAIRED) = read_pileup_return_count(TumorSamFile, chrom,
                                                                                                        int(pos),
                                                                                                        ref, alt,
                                                                                                        MIN_MQ=10, MIN_BQ=10)
                toks[10]=toks[10]+":"+":".join([AD, DP, AF, F1R2, F2R1, FWD, REV,
                                                PROPER_PAIRED, NOT_PROPER_PAIRED])
                o.write("\t".join(toks)+"\n")
    f.close()
    o.close()

if __name__ == "__main__":
    __main__()

