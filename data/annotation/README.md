#################################
# GatK geneList creation
#################################

# Followed http://gatkforums.broadinstitute.org/gatk/discussion/1329/where-can-i-get-a-gene-list-in-refseq-format

# http://genome.ucsc.edu/cgi-bin/hgTables?hgsid=585847867_RkvodyGEHB3pFJA7mut4FEGQtQL1&clade=mammal&org=Human&db=hg38&hgta_group=genes&hgta_track=refSeqComposite&hgta_table=0&hgta_regionType=genome&position=chr9%3A133252000-133280861&hgta_outputType=primaryTable&hgta_outFileName=

for i in {1..22}; do
    grep -e "\tchr${i}\t" /Users/jshelton/Downloads/refGene_GRCh38.txt >> /Users/jshelton/Downloads/refGene_GRCh38_filt.txt
done

for i in X Y; do
    grep -e "\tchr${i}\t" /Users/jshelton/Downloads/refGene_GRCh38.txt >> /Users/jshelton/Downloads/refGene_GRCh38_filt.txt
done


# the gene list needs to be coordiant sorted so...

```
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
```
