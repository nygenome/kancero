#!/gpfs/commons/home/jshelton/miniconda2/bin/conda-execute
# conda execute
# env:
#  - python >=2.7
#  - pysam >= 0.11.2.1
# run_with: python

# USAGE: vcf_split.py VCF VCF_OUT_PREFIX CHROM_LIST
# DESCRIPTION: splits VCF files
# Version: 1.0

import sys
import pysam
import re


def make_chroms(chrom_list_file):
        '''
            Make autosome lists. Ignores M and Y.
        '''
        chroms = []
        with open(chrom_list_file) as chrom_list:
            for line in chrom_list:
                chrom = line.split('\t')[0]
                if not re.search('[M|Y]', chrom):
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


def write_vcf(vcf_out_file, bcf_in, chrom:
    '''
        Write out to vcf if chrom is in list.
    '''
    #  =====================
    #  Write out split VCF
    #  =====================
    bcf_out = pysam.VariantFile(vcf_out_file, 'w', header=bcf_in.header)
    for record in bcf_in.fetch():
        if record.contig == chrom:
            exit_status = bcf_out.write(record)
            if exit_status != 0:
                print(exit_status)
    return True


def split_vcf(bcf_in, vcf_out_file_prefix, chroms):
    '''
        Split dictionary and write splits.
    '''
    # sort keys to group paired calls
    for chrom in chroms:
        vcf_out_file = vcf_out_file_prefix + '.' + str(chrom) + '.vcf'
        write_vcf(vcf_out_file, bcf_in, chrom)
    return True


def main(vcf_file, vcf_out_file_prefix, chrom_list_file):
    '''
     Splits VCF files
    '''
    chroms = make_chroms(chrom_list_file)
    bcf_in = read_vcf(vcf_file)
    split_vcf(bcf_in, vcf_out_file_prefix, chroms)



#  =====================
#  Main
#  =====================
if __name__ == "__main__":
    vcf_file = sys.argv[1]
    vcf_out_file_prefix = sys.argv[2]
    chrom_list_file = sys.argv[3]
    main(vcf_file, vcf_out_file_prefix, chrom_list_file)


