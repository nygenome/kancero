#!/gpfs/commons/home/jshelton/miniconda2/bin/conda-execute
# conda execute
# env:
#  - python >=2.7
#  - pysam >= 0.11.2.1
# run_with: python

# USAGE: svtyper_filter.py VCF VCF_OUT TUMOR NORMAL
# DESCRIPTION: Removes records if normal 'AO' is 0 and tumor
# 'AO' is greater than 0
# ##FORMAT=<ID=AO,Number=A,Type=Integer,Description="Alternate allele observations, with partial observations recorded fractionally">
# Version: 1.0

import sys
import pysam


def read_vcf(vcf_file):
    '''
        Read VCF file
    '''
    #  =====================
    #  Ingest VCF
    #  =====================
    bcf_in = pysam.VariantFile(vcf_file)  # auto-detect input format
    return bcf_in


def review_vcf(bcf_in):
    '''
        To be able to write from a VCF file without index
    '''
    #  =====================
    #  Ingest VCF
    #  =====================
    chroms = []
    for record in bcf_in.fetch():  # auto-detect input format
        chroms.append(record.contig)
    return True


def write_vcf(vcf_out_file, bcf_in, tumor, normal):
    '''
        Write out to vcf if normal AO is 0 and
        the tumor AO is not 0.
    '''
    #  =====================
    #  Write out split VCF
    #  =====================
    bcf_out = pysam.VariantFile(vcf_out_file, 'w', header=bcf_in.header)
    for record in bcf_in.fetch():
        if check_ao(record, normal):
            if not check_ao(record, tumor):
                exit_status = bcf_out.write(record)
                if exit_status != 0:
                    print(exit_status)
    return True


def check_ao(record, sample_name):
    '''
        Test if AO is equal to 0. Let calls PASS if no genotyping was done 
        because coverage was too high.
    '''
    if 'AO' in record.samples[sample_name].keys():
        ao = record.samples[sample_name]['AO'][0]
        if ao == 0:
            return True
    else:
        return True
    return False



def main(vcf_file, vcf_out_file, tumor, normal):
    '''
     Splits VCF files
    '''
    bcf_in = read_vcf(vcf_file)
    review_vcf(bcf_in)
    write_vcf(vcf_out_file, bcf_in, tumor, normal)



#  =====================
#  Main
#  =====================
if __name__ == "__main__":
    vcf_file = sys.argv[1]
    vcf_out_file = sys.argv[2]
    tumor = sys.argv[3]
    normal = sys.argv[4]
    main(vcf_file, vcf_out_file, tumor, normal)


