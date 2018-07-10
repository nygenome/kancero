#!/usr/bin/env python2.7
# USAGE: add_vcf_command.py VCF_IN VCF_OUT
# DESCRIPTION: Print a VCF file for Passing variants without INFO information
# other than AF
import sys



def make_af_vcf(vcf_file, vcf_out_file):
    '''
        Print out content with only AF info.
        ##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency among genotypes, for each ALT allele, in the same order as listed">
    '''
    with open(vcf_out_file, 'w') as vcf_out:
        with open(vcf_file) as vcf_in:
            for line in vcf_in:
                if line.startswith('#'):
                    if line.startswith('##INFO=<ID=AF,Number=A,'):
                        vcf_out.write(line)
                    elif line.startswith('##INFO=<ID='):
                        pass
                    else:
                        vcf_out.write(line)
                else:
                    chrom, pos, id, ref, alt, qual, filter, info = line.split('\t')
                    if filter == 'PASS':
                        infos = { key_value.split('=')[0] : key_value.split('=')[1] for key_value in info.split(';') if '=' in key_value}
                        new_line = [chrom, pos, id, ref, alt, qual, filter, 'AF=' + infos['AF']]
                        vcf_out.write('\t'.join(new_line) + '\n')


#  =====================
#  Main
#  =====================
if __name__ == "__main__":
    vcf_file = sys.argv[1]
    vcf_out_file = sys.argv[2]
    make_af_vcf(vcf_file, vcf_out_file)

