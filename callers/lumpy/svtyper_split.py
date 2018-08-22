#!/gpfs/commons/home/jshelton/miniconda2/bin/conda-execute
# conda execute
# env:
#  - python >=2.7
#  - pysam >= 0.11.2.1
# run_with: python

# USAGE: svtyper_split.py VCF [TUMOR] NORMAL
# DESCRIPTION: splits VCF files
# Version: 1.0

import sys
import pysam
import re


def make_chroms(chrom_list_file):
        '''
            Make autosome lists. Ignores M.
        '''
        chroms = []
        with open(chrom_list_file) as chrom_list:
            for line in chrom_list:
                chrom = line.split('\t')[0]
                if not re.search('[M]', chrom):
                    chroms.append(chrom)
        return chroms


def read_vcf(vcf_file):
    '''
        Read VCF file
    '''
    #  =====================
    #  Ingest VCF
    #  =====================
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


def write_vcf(vcf_out_file, bcf_in, chrom, sv_hash):
    '''
        Write out to vcf if chrom is in list. Add second in pair 
        if call is the first in a pair.
    '''
    #  =====================
    #  Write out split VCF
    #  =====================
    bcf_out = pysam.VariantFile(vcf_out_file, 'w', header=bcf_in.header)
    for record in bcf_in.fetch():
        if record.contig == chrom:
            if record.id.endswith('_2'):
                pass
            elif record.id.endswith('_1'):
                exit_status = bcf_out.write(record)
                if exit_status != 0:
                    print(exit_status)
                # get paired SV call into the same split
                exit_status = bcf_out.write(sv_hash[re.sub(r'_1$', '_2', record.id)])
                if exit_status != 0:
                    print(exit_status)
            else:
                exit_status = bcf_out.write(record)
                if exit_status != 0:
                    print(exit_status)
    return True


def review_vcf(bcf_in):
    '''
        Make list and dictionary for split.
    '''
    sv_hash = {}
    chroms = []
    for record in bcf_in.fetch():
        chroms.append(record.contig)
        sv_hash[record.id] = record
    return sv_hash


def split_vcf(bcf_in, vcf_out_file_prefix, chroms, sv_hash):
    '''
        Split dictionary and write splits.
    '''
    # sort keys to group paired calls
    for chrom in chroms:
        vcf_out_file = vcf_out_file_prefix + '.' + str(chrom) + '.vcf'
        write_vcf(vcf_out_file, bcf_in, chrom, sv_hash)
    return True


def main(vcf_file, vcf_out_file_prefix, chrom_list_file):
    '''
     Splits VCF files
    '''
    chroms = make_chroms(chrom_list_file)
    bcf_in = read_vcf(vcf_file)
    sv_hash = review_vcf(bcf_in)
    split_vcf(bcf_in, vcf_out_file_prefix, chroms, sv_hash)



#  =====================
#  Main
#  =====================
if __name__ == "__main__":
    vcf_file = sys.argv[1]
    vcf_out_file_prefix = sys.argv[2]
    chrom_list_file = sys.argv[3]
    main(vcf_file, vcf_out_file_prefix, chrom_list_file)


