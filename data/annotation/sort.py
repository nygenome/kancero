from collections import OrderedDict

chrom_order = ['chr1', 'chr2', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9', 'chr10', 'chr11', 'chr12', 'chr13', 'chr14', 'chr15', 'chr16', 'chr17', 'chr18', 'chr19', 'chr20', 'chr21', 'chr22', 'chrX', 'chrY']
sorted_lines = {chrom : {} for chrom in chrom_order}
with open('/nethome/jshelton/pipelines/somatic/data/annotation/refGene_GRCh38_filt.txt') as refgene:
    for line in refgene:
        parts = line.split()
        sorted_lines[parts[2]][int(parts[4])] = line

for chrom in chrom_order:
    chrom_dict = sorted_lines[chrom]
    chrom_dict_sorted = OrderedDict(sorted(chrom_dict.items(), key=lambda t: t[0]))
    for pos in chrom_dict_sorted:
        print(chrom_dict_sorted[pos])