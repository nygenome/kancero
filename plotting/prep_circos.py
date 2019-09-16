import sys
import os
import json
import prep
import plot
import circos
import plotly.graph_objects as go
import plotly.offline as po

import plotly.offline as po
import numpy as np
import plotly.figure_factory as ff
import webcolors
import pandas as pd

#po.init_notebook_mode(connected=True)


# docs
import logging as log
log.basicConfig(level=log.DEBUG)




class Prep(object):


    def __init__(self, project_info, internal=True):
        '''
            Generic data prep and for genomics projects and
            steps to compose circos plot objects
        '''
        self.project_info = project_info
        info = self.read_json(self.project_info)
        self.clockwise = True
        self.sample_id = info['sample_id']
        self.out_dir = info['out_dir']
        self.reports_out_dir = info['reports_out_dir']
        if not os.path.exists(self.out_dir):
            os.makedirs(self.out_dir)
        self.library = info['library']
        self.chroms = info['chroms']
        self.organism = info['organism']
        self.circos_plot_file = self.reports_out_dir + '/' +  self.sample_id + '.v6.circos.high-conf.html'
        self.union_annotated_vaf = info['union_annotated_vaf'][0]
        self.sv_bedpe_high = info['sv_bedpe_high'][0]
        self.cnv_file = info['cnv_file'][0] # file is like biqsec2 but with annotations
        self.karyotype = info['karyotype'][0]
        self.cosmic_census_file = info['cosmic_census'][0]
        self.internal = internal
        if self.organism in ['Human']:
            self.cgc = True
        else:
            self.cgc = False
        if self.cosmic_census_file != '':
            self.cosmic_census = pd.read_csv(self.cosmic_census_file, dtype={'Tier': str})
        else:
            self.cosmic_census_file = False
            self.cosmic_census = False
        log.info('DATA PREP: genome features')
        self.lengths, self.running_lengths = prep.describe_genome(self.union_annotated_vaf,
                                                                  self.chroms)
        log.info('DATA PREP: small variants')
        self.data, self.tools_list = prep.get_vaf(self.union_annotated_vaf,
                                                  self.chroms,
                                                  self.running_lengths,
                                                  cosmic_census_file=self.cosmic_census_file)
        log.info('DATA PREP: Copy Number')
        self.cnv_data = prep.prep_annotated_cnv(self.cnv_file,
                                                self.chroms,
                                                self.running_lengths,
                                                organism=self.organism,
                                                cosmic_census_file=self.cosmic_census_file)
        self.pass_data = prep.filter_non_pass(self.data)
        self.high_confidence_data = prep.filter_low_confidence(self.data)
        self.data_severe_all = prep.filter_for_severe(self.data)
        self.data_cgc_all = prep.filter_for_cgc(self.data)
        self.data_severe = prep.filter_for_severe(self.high_confidence_data)
        self.data_cgc = prep.filter_for_cgc(self.high_confidence_data)
        self.sv_data_high = prep.read_sv(self.sv_bedpe_high)
        #  ================
        #  Add key gap
        #  ================
        self.genome_length = self.running_lengths[-1]
        self.key_gap = self.genome_length * 0.025
        self.key_gap_on_circ = 2 * np.pi * 0.025
        self.lengths += [self.key_gap]
        self.running_lengths += [self.genome_length + self.key_gap]
        self.chroms += ['Key']
        self.formatted_chroms = [chrom.replace('chr', '') for chrom in self.chroms]

    
    def read_json(self, filename):
        """
        Read a JSON configuration file.
        """
        if not os.path.isfile(filename):
            print('ERROR: JSON file {0} cannot be found.'.format(filename))
            sys.exit(1)
        else:
            json_file = open(filename)
            try:
                obj = json.load(json_file)
            except (RuntimeError, TypeError, NameError, ValueError):
                print('ERROR: JSON file {0} cannot be parsed.'.format(filename))
                sys.exit(1)
            json_file.close()
            return obj


    def plot_circos(self):
        '''
            Layout the background ideograms and the features.
        '''
        plot_colors = plot.Colors()
        self.ideo = circos.Ideo_values(self)
        self.ideo_intervals = circos.get_ideogram_interval(self.ideo.len_on_unit_circ, self.ideo.gap)
        self.layout = circos.make_layout('',
                                         800, upper=2.2, lower=-2.2) # 1200
         #  ======================
         #  Make ideograms
         #  ======================
        log.info('making chrom ideogram...')
        ideograms, self.layout = circos.make_ring(self.ideo_intervals,
                                                  self.ideo.chrom_color_dict,
                                                  self.layout,
                                                  self.ideo.genome_length,
                                                  self.ideo.chroms,
                                                  width=0.25,
                                                  arc_start=self.ideo.chrom_range[0],
                                                  arc_end=self.ideo.chrom_range[1],
                                                  clockwise=self.clockwise)
        self.ideograms = ideograms
        log.info('making mutation ideogram...')
        self.mut_colors = [plot_colors.circos_bg] * len(self.ideo.chroms)
        ideograms, self.layout = circos.make_ring(self.ideo_intervals,
                                                  self.mut_colors,
                                                  self.layout,
                                                  self.ideo.genome_length,
                                                  opacity=0.6, width=0.25,
                                                  arc_start=self.ideo.mut_range[0],
                                                  arc_end=self.ideo.mut_range[1],
                                                  hover=False,
                                                  clockwise=self.clockwise)
        self.ideograms += ideograms
        log.info('making inversion ideogram...')
        self.inv_colors = [plot_colors.circos_bg] * len(self.ideo.chroms)
        ideograms, self.layout = circos.make_ring(self.ideo_intervals,
                                                  self.inv_colors,
                                                  self.layout,
                                                  self.ideo.genome_length,
                                                  opacity=0.6, width=0.25,
                                                  arc_start=self.ideo.inv_bp_range[0],
                                                  arc_end=self.ideo.inv_bp_range[1],
                                                  hover=False,
                                                  clockwise=self.clockwise)
        self.ideograms += ideograms
        log.info('making deletion BP ideogram...')
        self.del_colors = [plot_colors.circos_bg] * len(self.ideo.chroms)
        ideograms, self.layout = circos.make_ring(self.ideo_intervals,
                                                  self.del_colors,
                                                  self.layout,
                                                  self.ideo.genome_length,
                                                  opacity=0.6, width=0.25,
                                                  arc_start=self.ideo.del_bp_range[0],
                                                  arc_end=self.ideo.del_bp_range[1],
                                                  hover=False,
                                                  clockwise=self.clockwise)
        self.ideograms += ideograms
        log.info('making deletion ideogram...')
        ideograms, self.layout = circos.make_ring(self.ideo_intervals,
                                                  self.del_colors,
                                                  self.layout,
                                                  self.ideo.genome_length,
                                                  opacity=0.6, width=0.25,
                                                  arc_start=self.ideo.del_range[0],
                                                  arc_end=self.ideo.del_range[1],
                                                  hover=False,
                                                  clockwise=self.clockwise)
        self.ideograms += ideograms
        log.info('adding amplifications...')
        self.amp_colors = [plot_colors.circos_bg] * len(self.ideo.chroms)
        ideograms, self.layout = circos.make_ring(self.ideo_intervals,
                                                  self.amp_colors,
                                                  self.layout,
                                                  self.ideo.genome_length,
                                                  width=0.25,
                                                  opacity=0.6,
                                                  arc_start=self.ideo.amp_range[0],
                                                  arc_end=self.ideo.amp_range[1],
                                                  hover=False,
                                                  clockwise=self.clockwise)
        self.ideograms += ideograms
        log.info('adding BP amplifications...')
        ideograms, self.layout = circos.make_ring(self.ideo_intervals,
                                                  self.amp_colors,
                                                  self.layout,
                                                  self.ideo.genome_length,
                                                  width=0.25,
                                                  opacity=0.6,
                                                  arc_start=self.ideo.amp_bp_range[0],
                                                  arc_end=self.ideo.amp_bp_range[1],
                                                  hover=False,
                                                  clockwise=self.clockwise)
        self.ideograms += ideograms
        #  ======================
        #  Add features
        #  ======================
        log.info('adding deletions...')
        for row in self.ideo.del_data.iterrows():
            arc_range = circos.pos_to_circos(row[1].plot_copyRatio,
                                      log2copyRatio_range=[-0.235, -3.0],
                                      feat_range=self.ideo.del_range)
            start = self.ideo.adjust_for_gap(row[1].start, row[1].chr)
            end = self.ideo.adjust_for_gap(row[1].end, row[1].chr)
            ideo_del_starts = circos.loc_on_unit_circle([start], self.ideo.genome_length)
            ideo_del_ends = circos.loc_on_unit_circle([end], self.ideo.genome_length)
            #  ======================================
            #  Get annotation for CNV
            #  ======================================
            annotations = {result.split('=')[0]: result.split('=')[-1] for result in row[1]['info'].split(';')}
            if 'Cancer_census' in annotations:
                cgc_annotations = annotations['Cancer_census'].split(',')
                if any(['|' in possible for possible in cgc_annotations]):
                    cgc = [hit.split('|')[0] for hit in cgc_annotations]
                    tiers = [hit.split('|')[1] for hit in cgc_annotations]
                else:
                    cgc = annotations['Cancer_census'].split(',')
                    tiers = ''
            elif not self.cgc:
                genes = []
                cgc = []
                tiers = []
                for field in ['Contained', 'DisruptR', 'DisruptL']:
                    if field in row[1]['info']:
                        for gene in row[1]['info'].split(field + '=')[1].split(';')[0].split(','):
                            genes.append(gene)
                for gene in list(set(genes)):
                    if gene in self.cosmic_census['Gene Symbol'].values:
                        current_tier = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                                              'Tier'].values[0]
                        cgc.append(gene)
                        tiers.append(current_tier)
            else:
                cgc = ''
                tiers = ''
            annotation = {'type' : 'DEL',
                            'log2' : str(round(row[1].log2, 2)),
                            'tier' : tiers,
                            'CGC' : cgc}
            if 'COSMIC' in annotations:
                annotation['COSMIC'] = 'True'
            ideo_del, self.layout = circos.make_cnv([[ideo_del_starts[0], ideo_del_ends[0]]],
                                                    [plot_colors.deletion],
                                                    self.layout,
                                                    name='CNV',
                                                    text=circos.make_text(annotation),
                                                    width=0.25,
                                                    arc_start=arc_range[0],
                                                    arc_end=arc_range[1],
                                                    clockwise=self.clockwise)
            self.ideograms += ideo_del
        log.info('adding amplifications...')
        for row in self.ideo.amp_data.iterrows():
            arc_range = circos.pos_to_circos(row[1].plot_copyRatio,
                                             log2copyRatio_range=[0.2, 3.0],
                                             feat_range=self.ideo.amp_range,
                                             amplification=True)
            start = self.ideo.adjust_for_gap(row[1].start, row[1].chr)
            end = self.ideo.adjust_for_gap(row[1].end, row[1].chr)
            ideo_amp_starts =  circos.loc_on_unit_circle([start], self.ideo.genome_length)
            ideo_amp_ends =  circos.loc_on_unit_circle([end], self.ideo.genome_length)
            #  ======================================
            #  Get annotation for CNV
            #  ======================================
            annotations = {result.split('=')[0]: result.split('=')[-1] for result in row[1]['info'].split(';')}
            if 'Cancer_census' in annotations:
                cgc_annotations = annotations['Cancer_census'].split(',')
                if any(['|' in possible for possible in cgc_annotations]):
                    cgc = [hit.split('|')[0] for hit in cgc_annotations]
                    tiers = [hit.split('|')[1] for hit in cgc_annotations]
                else:
                    cgc = annotations['Cancer_census'].split(',')
                    tiers = ''
            elif not self.cgc:
                genes = []
                cgc = []
                tiers = []
                for field in ['Contained', 'DisruptR', 'DisruptL']:
                    if field in row[1]['info']:
                        for gene in row[1]['info'].split(field + '=')[1].split(';')[0].split(','):
                            genes.append(gene)
                for gene in list(set(genes)):
                    if gene in self.cosmic_census['Gene Symbol'].values:
                        current_tier = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                                              'Tier'].values[0]
                        cgc.append(gene)
                        tiers.append(current_tier)
            else:
                cgc = ''
                tiers = ''
            annotation = {'type' : 'AMP',
                            'log2' : str(round(row[1].log2, 2)),
                            'tier' : tiers,
                            'CGC' : cgc}
#            annotations = {result.split('=')[0]: result.split('=')[-1] for result in row[1]['info'].split(';')}
#            disrupted = annotations['DisruptL'].split(',')
#            disrupted += annotations['DisruptR'].split(',')
#            annotation = {'type' : 'AMP',
#                            'log2' : str(round(row[1].log2, 2)),
#                            'disrupted' : disrupted}
            if 'COSMIC' in annotations:
                annotation['COSMIC'] = 'True'
#            if 'Cancer_census' in annotations:
#                annotation['CGC'] = annotations['Cancer_census'].split(',')
            ideo_amp, self.layout = circos.make_cnv([[ideo_amp_starts[0],
                                                      ideo_amp_ends[0]]],
                                                    [plot_colors.amplification],
                                                    self.layout,
                                                    name='CNV',
                                                    text=circos.make_text(annotation),
                                                    width=0.25,
                                                    arc_start=arc_range[0],
                                                    arc_end=arc_range[1],
                                                    clockwise=self.clockwise)
            self.ideograms += ideo_amp
        log.info('adding inversion breakpoints...')
        ideo_rib, self.layout = circos.make_breakpoint(self.ideo.sv_data_high_inv,
                                                       plot_colors.inversion,
                                                       self.layout, self.ideo,
                                                       type='INV',
                                                       width=0.25,
                                                       opacity=0.7,
                                                       arc_start=self.ideo.inv_bp_range[0],
                                                       arc_end=self.ideo.inv_bp_range[1],
                                                       clockwise=self.clockwise)
        self.ideograms += ideo_rib
        log.info('adding duplication breakpoints...')
        ideo_rib, self.layout = circos.make_breakpoint(self.ideo.sv_data_high_dup,
                                                       plot_colors.amplification,
                                                       self.layout, self.ideo,
                                                       type='DUP',
                                                       width=0.25,
                                                       opacity=0.7,
                                                       arc_start=self.ideo.amp_bp_range[0],
                                                       arc_end=self.ideo.amp_bp_range[1],
                                                       clockwise=self.clockwise)
        self.ideograms += ideo_rib
        log.info('adding deletion breakpoints...')
        ideo_rib, self.layout = circos.make_breakpoint(self.ideo.sv_data_high_del,
                                                       plot_colors.deletion,
                                                       self.layout, self.ideo,
                                                       type='DEL',
                                                       width=0.25,
                                                       opacity=0.7,
                                                       arc_start=self.ideo.del_bp_range[0],
                                                       arc_end=self.ideo.del_bp_range[1],
                                                       clockwise=self.clockwise)
        self.ideograms += ideo_rib
        log.info('adding arcs...')
        for row in self.ideo.sv_data_high_tra.iterrows():
            start = self.ideo.adjust_for_gap(row[1].start1, row[1].chr1)
            end = self.ideo.adjust_for_gap(row[1].start2, row[1].chr2)
            if self.clockwise:
                r = circos.loc_on_unit_circle(start, self.ideo.genome_length,
                                              clockwise=self.clockwise)
                l = circos.loc_on_unit_circle(end, self.ideo.genome_length,
                                            clockwise=self.clockwise)
            else:
                l = circos.loc_on_unit_circle(start, self.ideo.genome_length,
                                              clockwise=self.clockwise)
                r = circos.loc_on_unit_circle(end, self.ideo.genome_length,
                                            clockwise=self.clockwise)
            # l = ideo.cumulative_pos_dict['chr2']
            # r = ideo.cumulative_pos_dict['chr4'] # (248956422, 689445510)
#            color = self.ideo.make_color_sv(row, type='TRA',
#                                            chrom=False)
            self.layout['shapes'] += (circos.make_rib(l, r,
                                                      self.ideo.chrom_color_dict[row[1].chr1],
                                                      'rgba(175,175,175,0.0)'), )
            text = circos.make_text_sv(row, type='TRA')
            self.ideograms += circos.make_rib_hover(l, r,
                                                    color=self.ideo.chrom_color_dict[row[1].chr1],
                                                    text=text,
                                                    radius=0.2)
        log.info('adding variants...')
        for row in self.data_cgc.iterrows():
            if row[1].impact in ['HIGH', 'MODERATE']:
                arc_range = circos.pos_to_circos(row[1].vaf,
                                                 log2copyRatio_range=[0, 100],
                                                 feat_range=self.ideo.mut_range)
                start = self.ideo.adjust_for_gap(row[1].position, row[1].vcf_chrom)
                annotation = {'type' : row[1].call_type}
                if len(row[1].impact) > 0:
                    annotation['impact'] = [row[1].impact]
                if len(row[1].clin_sig) > 0:
                    annotation['clin sig'] = [row[1].clin_sig]
                if len(row[1].sift) > 0:
                    annotation['sift'] = [row[1].sift]
                if len(row[1].fathmm_somatic) > 0:
                    annotation['fathmm somatic'] = [row[1].fathmm_somatic]
                if len(row[1].gene) > 0:
                    annotation['gene'] = [row[1].gene]
                text = circos.make_text(annotation)
                name = 'CGC'
                # was plot_colors.cancer_gene_census
                self.ideograms += circos.plot_point(start,
                                                    self.ideo.genome_length,
                                                    name,
                                                    plot_colors.mutation,
                                                    text,
                                                    radius=arc_range[0],
                                                    width=0.25,
                                                    clockwise=self.clockwise)
        self.ideograms += self.ideo.plot_key()
        self.ideograms += self.ideo.plot_chroms()

        log.info('adding Karyotype bands to chrom ideogram...')
        for row in self.ideo.band_data.iterrows():
            chrom = row[1].dash_parent_chr.replace('hs', '')
            chrom = row[1].dash_parent_chr.replace('mm', '')
            if not chrom in ['Y', 'chrY']:
                start = self.ideo.adjust_for_gap(row[1].START, chrom)
                end = self.ideo.adjust_for_gap(row[1].END, chrom)
                ideo_band_starts = circos.loc_on_unit_circle([start], self.ideo.genome_length)
                ideo_band_ends = circos.loc_on_unit_circle([end], self.ideo.genome_length)
                ideograms, self.layout = circos.make_ring([[ideo_band_starts[0],
                                                            ideo_band_ends[0]]],
                                                          [self.ideo.band_colors[row[1].COLOR]],
                                                          self.layout,
                                                          self.ideo.genome_length,
                                                          width=0.25,
                                                          karyotype=True,
                                                          arc_start=self.ideo.chrom_range[0],
                                                          arc_end=self.ideo.chrom_range[1],
                                                          hover=False,
                                                          clockwise=self.clockwise)
                self.ideograms += ideograms
        layers = self.ideograms # remove
        return layers, self.layout, self.ideo



def __main__():
    project_info = sys.argv[1]
    if len(sys.argv) > 2 and sys.argv[2] == '--internal':
        internal = True
    else:
        internal = False
    log.info('PARSING: genome features...')
    results = Prep(project_info=project_info,
                   internal=internal)
    log.info('COMPOSING PLOT: make plot objects...')
    layers, layout, ideo = results.plot_circos()
    log.info('PLOTTING: circos diagram...')
    fig = ideo.create_fig(layers, layout=layout)
    ideo.create_file(fig, filename=results.circos_plot_file)



if __name__ == "__main__":
    __main__()



