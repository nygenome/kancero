#!/usr/bin/env python2.7
# USAGE: fix_chrom_vcf.py VCF_IN VCF_OUT
# DESCRIPTION: Print a VCF file for with chr added to the chrom (does not
# fix config header lines because the current file has none)

import sys
import vcf
import re


def load_vcf(vcf_in):
    '''
        Load a VCF file as an object.
        '''
    vcf_reader = vcf.Reader(vcf_in)
    return vcf_reader


def fix_chrom(vcf_file, fixed_vcf, prefix='chr'):
    '''
        Update records
    '''
    with open(fixed_vcf, 'w') as vcf_out:
        with open(vcf_file) as vcf_in:
            vcf_reader = load_vcf(vcf_in)
            vcf_writer = vcf.Writer(vcf_out, vcf_reader)
            for record in vcf_reader:
                record.CHROM = 'chr' + str(record.CHROM)
                if record.CHROM == 'chrMT':
                    record.CHROM = 'chrM'
                vcf_writer.write_record(record)
    return True


def make_chroms(chrom_list_file):
    '''
        Make autosome lists. Ignores M and Y.
    '''
    chroms = []
    with open(str(chrom_list_file)) as chrom_list:
        for line in chrom_list:
            chrom = line.split('\t')[0]
            if not re.search('[M|Y]', chrom):
                chroms.append(chrom)
    return chroms


def fix_chrom_dictionary(fixed_vcf, fixed_vcf_header, chroms, prefix='chr'):
    '''
        Update header
    '''
    with open(fixed_vcf_header, 'w') as vcf_out:
        with open(fixed_vcf) as vcf_in:
            for line in vcf_in:
                # ##contig=<ID=1,length=248956422>
                if '##contig=<ID=' in line:
                    contig = re.match('##contig=<ID=(.*)(,.*)',line).group(1)
                    rest = re.match('##contig=<ID=(.*)(,.*)',line).group(2)
                    if prefix + contig in chroms:
                        vcf_out.write('##contig=<ID=' + prefix + contig + rest + '\n')
                    else:
                        pass # skip non-canonical chromosomes
                elif line[0] != '#':
                    parts = line.split('\t')
                    if parts[0] in chroms:
                        vcf_out.write(line)
                else:
                    vcf_out.write(line)
    return True



#  =====================
#  Main
#  =====================
if __name__ == "__main__":
#    python2.7 /gpfs/commons/home/jshelton/pipelines/somatic/util/fix_chrom_vcf.py \
#    gnomad.genomes.r2.0.2.sites.ALL.liftover.b38.vcf \
#    gnomad.genomes.r2.0.2.sites.ALL.liftover.b38.chr.vcf \
#    /gpfs/commons/home/jshelton/Annotation/GRCh38/chrom_lengths.txt
    vcf_file = sys.argv[1]
    fixed_vcf = sys.argv[2]
    if len(sys.argv) > 3:
        chrom_list_file = sys.argv[3]
    #    chrom_list_file = '/gpfs/commons/datasets/old-nygc-resources/Annotation/GRCh37/chrom_lengths.txt'
    #    chrom_list_file = '/gpfs/commons/home/jshelton/Annotation/GRCh38/chrom_lengths.txt'
    chroms = make_chroms(chrom_list_file)
#    fix_chrom(vcf_file, fixed_vcf, prefix='chr') # turn off because already ran
    if len(sys.argv) > 3:
        fixed_vcf_header = fixed_vcf.replace('.vcf', '_header.vcf')
        fix_chrom_dictionary(fixed_vcf, fixed_vcf_header, chroms, prefix='chr')

