#!/gpfs/commons/home/jshelton/miniconda2/bin/python2.7
# conda execute
# env:
#  - python >=2.7
#  - pandas
#  - ggplot >=0.11.5

# Earlier versons of ggplot may not have a save() method
from __future__ import absolute_import
import os
import json
import re
# required to avoid save() trying to
# open a window for the plot based on
# shell $DISPLAY
import matplotlib
matplotlib.use('Agg')

import pandas as pd
from ggplot import *

parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))

################################################################################
#	USAGE:  conda execute plot_bin_cov.py out_binest_v0.3.1.txt
#   DESCRIPTION: Script to plot binest coverage per chromosome.
#   Created by Rajeeva Musunuri, Jennifer M Shelton
################################################################################
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2017) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 0.1
# Author: Rajeeva Musunuri, Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################

def make_chroms(reference):
    '''
        Make autosomes and X lists to plot up with.
    '''
    genome_temp_file = os.path.join(parent_dir, '../config/dna_genome_references.json')
    with open(genome_temp_file) as genome_temp:
        genome_templates = json.load(genome_temp)
    if len(genome_templates) == 0:
        log.error('DNA config file missing options or not able to load: '
                  '{0}'.format(genome_templates_file))
        sys.exit(1)
    chrom_list_file = [genome_templates[reference]['chrom_lengths']]
    chroms = []
    with open(str(chrom_list_file[0])) as chrom_list:
        for line in chrom_list:
            chrom = line.split('\t')[0]
            if not re.search('[M|Y]', chrom):
                chroms.append(chrom)
    return chroms



def plot_bins(bin_data_file, reference):
    '''
        Plot normalized coverage by chromosomes for all sample
    '''
    df = pd.read_csv(bin_data_file, delimiter="\t", dtype={"CHROM": str})
    base = os.path.dirname(bin_data_file)
    chroms = make_chroms(reference)
    # use only autosomes and X chroms
    df = df[(df.NORMALIZED_SIZE <= 2) & (df.CHROM.isin(chroms))
            ]
    for sample in df.SAMPLE.unique():
        title = "{} - per chromosome normalized coverage density".format(sample)
        # ggpy sorts the data frame by keys before plotting... Aargh!
        # no straight forward way to turn it off. quick and dirty. YOLO.
        # So chromosomes plotted in lexicographic order.
        df_sample = df[df.SAMPLE == sample]
        # for now fill is broken in ggplot but will add it back when available!
        plot = ggplot(aes(x="NORMALIZED_SIZE", color="CHROM"), data=df_sample) \
            + geom_density(aes(size=2)) \
            + facet_grid("CHROM", scales="free_y") \
            + ylab("Density") \
            + xlab("Normalized coverage") \
            + geom_vline(x=1.0, color="black", size=0.5) \
            + ggtitle(title) \
            + theme(axis_text_y = element_text(size=6))
        # no strip_text_y in pygg
        out_plot = "{}/{}.normalized_coverage_by_chrom.binest.pdf".format(base,sample)
        plot.save(out_plot, width=None, height=None, dpi=600)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description='Plot per chrom normalized coverage density.')
    parser.add_argument('bin_data_file', type=str, nargs='+', help='Normalized bin sizes output from binest')
    parser.add_argument('reference', type=str, help='Reference genome name (e.g. Human_GRCh37)')
    args = parser.parse_args()
    for data_file in args.bin_data_file:
        plot_bins(data_file, args.reference)

