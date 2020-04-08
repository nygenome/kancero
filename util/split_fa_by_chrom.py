import os
import sys
def read_chrom(chrom_file):
    '''
        Read chrom file.
        '''
    with open(chrom_file) as chrom:
        chroms = [line.rstrip().split('\t')[0] for line in chrom]
    return chroms

def read_fasta(fasta_file, chrom_file, out_base):
    '''
        Read interval list file.
        '''
#    out_base = '/gpfs/commons/groups/nygcfaculty/kancero/data/Human_GRCh38_external/chromosomes/genome_'
    if chrom_file:
        chroms = read_chrom(chrom_file)
    out_file = False
    with open(fasta_file) as fasta:
        write = True
        for line in fasta:
            if line.startswith('>'):
                current = line.split()[0].replace('>', '')
                if out_file:
                    out_fasta.close()
                out_file = out_base + current + '.fasta'
                if chrom_file:
                    if not current in chroms:
                        write = False
                if write:
                    out_fasta = open(out_file, 'w')
            if write:
                out_fasta.write(line)



def main():
    '''
        Makes FASTA files of each chrom from the main ref.
        '''
    assert os.path.isfile(sys.argv[1]); 'Failed to open reference FASTA file'
    fasta_file = sys.argv[1]
    out_base = sys.argv[2]
    chrom_file = False
    if len(sys.argv) > 3:
        chrom_file = sys.argv[3]
    read_fasta(fasta_file, chrom_file, out_base)

main()
