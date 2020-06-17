
import prep_reports
import prep
import sys
import logging as log
import os
import json
import argparse
import oncoplot
import report_project
import plotly.offline as po
import pandas as pd

def get_genes(genes_file):
    '''
        Get genes candidates for oncoprint from a file.
        By default all genes are considered and the top 15 are
        shown in oncoprint. If a file is provided only genes from
        the file can be included in the top 15 shown in the oncoprint.
    '''
    if genes_file:
        data = pd.read_csv(genes_file, header=None)
        return data[0].tolist()
    else:
        return False

class Oncoprint():
    
    def __init__(self, project_info_file, filename, cgc=True, rows=15,
                 kind_colors=False, primary_level=False,
                 group=False, genes=False, filter=True, title='Oncoprint'):
        '''Create and oncoprint alone'''
        self.cgc = cgc
        self.rows=15
        self.filename = filename
        self.project_info = self.read_json(project_info_file)
        self.filter = filter
        self.title = title
        if kind_colors:
            self.kind_colors_filename = kind_colors
            self.kind_colors = self.read_json(self.kind_colors_filename)
        else:
            self.kind_colors = {}
            self.kind_colors_filename = self.filename.replace('.html', '.kind_colors.json')
        self.sample_ids = self.project_info['sample_ids'] # dictionary with the pairnames for keys
        self.sample_list = self.sample_ids[list(self.sample_ids.keys())[0]]['samples'] # ordered samples
        self.pair_names = self.sample_ids[list(self.sample_ids.keys())[0]]['pair_names'] # ordered pairnames
        self.meta_file = self.project_info['sample_metadata']
        self.organism = self.project_info['sample_ids'][self.pair_names[0]]['organism']
        self.cosmic_census_file = self.project_info['sample_ids'][self.pair_names[0]]['cosmic_census'][0]
        self.primary_level = primary_level
        self.group = group
        self.genes = get_genes(genes)
        self.gather_general()
        #  ==================================
        #  Prep data for all figs for each sample
        #  ==================================
        for sample_id in self.pair_names:
            self.add_sample(sample_id)
        #  ==================================
        #  Prep Onco heatmap
        #  ==================================
        self.prep_heatmap()
        self.plot_oncoprint()
        self.send_to_file()
            
            
    def gather_general(self):
        self.meta, self.main_class, self.main_class_types = prep_reports.prep_meta(self.meta_file,
                                                                                   self.pair_names,
                                                                                   main_row=1)
        #  ==================================
        #  oncoprint object for all genes
        #  ==================================
        self.onco = prep_reports.Onco(sample_ids=self.pair_names,
                                      main_class=self.main_class,
                                      rows=self.rows,
                                      meta=self.meta,
                                      primary_level=self.primary_level,
                                      group=self.group,
                                      genes=self.genes,
                                      organism=self.organism,
                                      cosmic_census_file=self.cosmic_census_file)

    def add_sample(self, sample_id):
        ''' add a sample to a oncoprint'''
        vcf_file = self.project_info['sample_ids'][sample_id]['union_annotated_vaf'][0]
        cnv_file = self.project_info['sample_ids'][sample_id]['cnv_file'][0]
        supplemental_vcf = prep.VCF(vcf_file,
                                    cosmic_census_file=self.cosmic_census_file)
        data = prep_reports.prep_data(supplemental_vcf)
        # filter for PASS or SUPPORT
        data = data[(data.var_filter.isin(['PASS', 'SUPPORT']))].copy()
        self.onco.add_sample(data, cnv_file, sample_id, supplemental_vcf)
    
    def prep_heatmap(self):
        if self.cgc:
            self.onco.full_data = self.onco.join_samples(self.onco.full_list_cgc)
            self.onco.heat_map = self.onco.join_samples_heatmap(self.onco.heat_maps_cgc)
            self.onco.sorted_complex_heatmap = self.onco.prep_onco(self.onco.heat_map,
                                                                   filter=self.filter)
        else:
            self.onco.full_data = self.onco.join_samples(self.onco.full_list)
            self.onco.heat_map = self.onco.join_samples_heatmap(self.onco.heat_maps)
            self.onco.sorted_complex_heatmap = self.onco.prep_onco(self.onco.heat_map,
                                                                   filter=self.filter)
        self.onco_plot_components = prep_reports.Onco_plot_components(self.meta,
                                                                      self.main_class,
                                                                      self.onco.sorted_complex_heatmap.head(self.rows),
                                                                      self.onco.full_data,
                                                                      kind_colors=self.kind_colors)
            
    def plot_oncoprint(self):
        ''' create figure'''
        cnv_heatmap = self.onco_plot_components.cnv_heatmap
        snv_indel_heatmap = self.onco_plot_components.snv_indel_heatmap
        meta_data = self.onco_plot_components.meta_data
        patient_meta_data = self.onco_plot_components.patient_meta_data
        self.onco_plot = oncoplot.draft(cnv_heatmap,
                                        snv_indel_heatmap,
                                        self.onco_plot_components.sorted_complex_heatmap,
                                        meta_data, patient_meta_data,
                                        self.onco_plot_components,
                                        self.kind_colors_filename,
                                        title=self.title)
        self.onco_fig = report_project.Fig(self.onco_plot,
                                           remove_buttons=['zoom2d',
                                                           'zoomIn2d',
                                                           'zoomOut2d',
                                                           'sendDataToCloud',
                                                           'toggleSpikelines',
                                                           'autoScale2d',
                                                           'select2d',
                                                           'lasso2d'])

    def send_to_file(self):
        print('legend_x', self.onco_fig.fig.layout.legend.x, 'width', self.onco_fig.fig.layout['width'],
              'height', self.onco_fig.fig.layout['height'])
        po.plot(self.onco_fig.fig, filename=self.filename)
    
    def read_json(self, filename):
        """
        Read a JSON configuration file.
        """
        if not os.path.isfile(filename):
            print('ERROR: JSON file {0} cannot be found.'.format(filename))
            sys.exit(1)
        else:
            json_file = open(filename)
            obj = json.load(json_file)
#            try:
#                obj = json.load(json_file)
#            except (RuntimeError, TypeError, NameError, ValueError):
#                print('ERROR: JSON file {0} cannot be parsed.'.format(filename))
#                sys.exit(1)
            json_file.close()
            return obj




parser = argparse.ArgumentParser(description='Preps individual oncoprints')

parser.add_argument('-i', '--input-json',
                    help='Input JSON file with data on the project.', required=True)
parser.add_argument('-o', '--output-html',
                    help='Output HTML file.', required=True)
parser.add_argument('-c', '--color-json',
                    help='Color map for project metadata.',
                    required=False, default=False)
parser.add_argument('--incude-non-cgc',
                    help='Do not restrict oncoprint to only CGC genes',
                    action='store_true')
parser.add_argument('-r', '--rows',
                    help='Number of genes to show in oncoprint (15 is default and recommended)',
                    default=15, required=False)
parser.add_argument('-p', '--primary-level',
                    help=''.join(['The level from the main class ',
                                  '(the second column in the metadata)',
                                  ' that is used to order genes in the oncoprint']),
                    default=False, required=False)
parser.add_argument('-t', '--title',
                    help=''.join(['Title for plot ',
                                  'default=Oncoprint']),
                    default=Oncoprint, required=False)
parser.add_argument('-g', '--genes',
                    help=''.join(['A file containing the gene symbols that can be included',
                                  ' in the oncoprint. One symbol per line. By default all',
                                  ' genes are considered and the top 15'
                                  ' are shown.']),
                    default=False, required=False)
parser.add_argument('--group',
                    help=''.join(['Sort oncoprint columns by level from the main class ',
                                  '(the second column in the metadata file)']),
                    action='store_true')
parser.add_argument('--skip-filter',
                    help=''.join(['Do not filter oncoprint to only rows that include a HIGH ',
                                  'or MODERATE variant in at least one sample.']),
                    action='store_true')


args = parser.parse_args()


project_info_file = args.input_json
filename = args.output_html
cgc = args.incude_non_cgc
kind_colors = args.color_json
rows = args.rows
filter = not args.skip_filter
title=args.title

primary_level = args.primary_level
genes = args.genes
group = args.group

if not filename.endswith('.html'):
    log.error('output file must be an html file')
    sys.exit(0)
Oncoprint(project_info_file=project_info_file,
          filename=filename,
          cgc=cgc,
          rows=rows,
          kind_colors=kind_colors,
          primary_level=primary_level,
          group=group,
          genes=genes,
          filter=filter,
          title=title)
