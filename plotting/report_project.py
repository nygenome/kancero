import pandas as pd
import numpy as np
import pysam
import itertools
import prep_reports
import plot_reports
import prep
import plot
import os
import sys
import json
import compose_reports
import oncoplot
import prep
from collections import OrderedDict
import plotly.offline as po
import re

class Data():
    '''
        Prep and store data for plotting.
    '''
    
    def __init__(self, project_info_file, internal):
        self.plot_colors = plot.Colors()
        self.internal = internal
        self.project_info = self.read_json(project_info_file)
        self.out_dir = self.project_info['out_dir']
        self.project_name = self.project_info['project_name']
        self.kind_colors_filename = self.out_dir + '/' + self.project_name + '.v6.kind_colors.json'
        self.kind_colors_filename_cgc = self.out_dir + '/' + self.project_name + '.v6.cgc.kind_colors.json'
        self.sample_ids = self.project_info['sample_ids'] # dictionary with the pairnames for keys
        self.meta_file = self.project_info['sample_metadata']
        self.library = self.project_info['library']
        if self.meta_file == 'False':
            self.meta_file = False
        try:
            self.primary_level = self.project_info['primary_level']
            self.group = self.project_info['group']
            self.genes = self.project_info['genes']
        except KeyError:
            self.primary_level = False
            self.group = False
            self.genes = False
        self.t_t_concordance_file = self.project_info['t_t_concordance_file'][0]
        self.t_n_concordance_file = self.project_info['t_n_concordance_file'][0]
        self.sample_list = self.sample_ids[list(self.sample_ids.keys())[0]]['samples'] # ordered samples
        self.pair_names = self.sample_ids[list(self.sample_ids.keys())[0]]['pair_names'] # ordered pairnames
        self.chroms = self.project_info['sample_ids'][self.pair_names[0]]['chroms']
        self.organism = self.project_info['sample_ids'][self.pair_names[0]]['organism']
        self.lengths, self.running_lengths = prep.describe_genome(self.project_info['sample_ids'][self.pair_names[0]]['union_annotated_vaf'][0],
                                                                  self.chroms)
        self.cosmic_census_file = self.project_info['sample_ids'][self.pair_names[0]]['cosmic_census'][0]
        self.tumor_list = set([self.sample_ids[o]['tumor'] for o in self.sample_ids])
        self.normal_list = set([self.sample_ids[o]['normal'] for o in self.sample_ids])
        self.vaf_cols = {}
        self.confidence_cols_snv = {}
        self.tool_cols_snv = {}
        self.confidence_cols_indel = {}
        self.confidence_cols_sv = {}
        self.tool_cols_indel = {}
        self.signatures_cols = {}
        self.insert_size_cols = {}
        self.quality_cols = {}
        self.flagstat_cols = {}
        self.coverage_cols = {}
        self.mantis_cols = {}
        self.autocorr_cols = {}
        self.contamination_cols = {}
        self.concordance_cols = {}
        self.resource_align =  self.sample_ids[list(self.sample_ids.keys())[0]]['align_refs']
        self.resource_calling = self.sample_ids[list(self.sample_ids.keys())[0]]['calling_refs']
        self.resource_annot = self.sample_ids[list(self.sample_ids.keys())[0]]['annot_refs']
        # make metadata table
        self.meta, self.main_class, self.main_class_types = prep_reports.prep_meta(self.meta_file,
                                                                                   self.pair_names,
                                                                                   main_row=1)
        if self.main_class != 'default':
            self.pair_names = self.meta.sort_values(self.main_class).pair_name.values.tolist()
            self.meta, self.main_class, self.main_class_types = prep_reports.prep_meta(self.meta_file,
                                                                                       self.pair_names,
                                                                                       main_row=1)
        # get data needed from each sample
        #  ==================================
        #  oncoprint object for all genes
        #  ==================================
        rows=15
        self.onco = prep_reports.Onco(sample_ids=self.pair_names,
                                      main_class=self.main_class,
                                      rows=rows,
                                      meta=self.meta,
                                      primary_level=self.primary_level,
                                      group=self.group,
                                      genes=self.genes,
                                      organism=self.organism,
                                      cosmic_census_file=self.cosmic_census_file,
                                      library=self.library)
#        if self.internal:
        #  ==================================
        #  Prep CNV heatmap
        #  ==================================
        self.cnv = prep_reports.CNV(chroms=self.chroms,
                                    running_lengths=self.running_lengths,
                                    organism=self.organism,
                                    cosmic_census_file=self.cosmic_census_file)
        #  ==================================
        #  Prep data for all figs for each sample
        #  ==================================
        for sample_id in self.pair_names:
            self.general_prep(sample_id)
        #  ==================================
        #  Join CNV heatmap
        #  ==================================
        self.cnv.join_samples() # create sorted annotated table of CNVs
        #  ==================================
        #  Prep Onco heatmap
        #  ==================================
        if self.internal:
            self.onco.full_data = self.onco.join_samples(self.onco.full_list)
            self.onco.heat_map = self.onco.join_samples_heatmap(self.onco.heat_maps)
            self.onco.sorted_complex_heatmap = self.onco.prep_onco(self.onco.heat_map)
            self.onco.heat_map.to_csv(self.out_dir + '/' + self.project_name + '.heatmap.csv', index=False)
            self.onco.full_data.to_csv(self.out_dir + '/' + self.project_name + '.full_data.csv', index=False)
        self.onco.full_data_cgc = self.onco.join_samples(self.onco.full_list_cgc)
        self.onco.heat_map_cgc = self.onco.join_samples_heatmap(self.onco.heat_maps_cgc)
        self.onco.sorted_complex_heatmap_cgc = self.onco.prep_onco(self.onco.heat_map_cgc)
        # Small onco plot of all variants
        if self.internal:
            self.onco_plot_components = prep_reports.Onco_plot_components(self.meta,
                                                                          self.main_class,
                                                                          self.onco.sorted_complex_heatmap.head(rows),
                                                                          self.onco.full_data,
                                                                          self.library)
            # plot oncoplot
            cnv_heatmap = self.onco_plot_components.cnv_heatmap
            sv_heatmap = self.onco_plot_components.sv_heatmap
            snv_indel_heatmap = self.onco_plot_components.snv_indel_heatmap
            meta_data = self.onco_plot_components.meta_data
            patient_meta_data = self.onco_plot_components.patient_meta_data
            self.onco_plot = oncoplot.draft(cnv_heatmap,
                                            snv_indel_heatmap,
                                            sv_heatmap,
                                            self.onco_plot_components.sorted_complex_heatmap,
                                            meta_data, patient_meta_data,
                                            self.onco_plot_components,
                                            kind_colors_filename=self.kind_colors_filename,
                                            library=self.library)
        # make dictionary for main class {'brain' : [sample1, sample2], 'lung' : [sample3, sample5]}
        #  ==================================
        #  CGC oncoplot
        #  ==================================
        # Small onco plot of all variants
        self.onco_plot_components_cgc = prep_reports.Onco_plot_components(self.meta,
                                                                          self.main_class,
                                                                          self.onco.sorted_complex_heatmap_cgc.head(rows),
                                                                          self.onco.full_data_cgc,
                                                                          cgc=True,
                                                                          library=self.library)
        # plot oncoplot
        cnv_heatmap = self.onco_plot_components_cgc.cnv_heatmap
        sv_heatmap = self.onco_plot_components_cgc.sv_heatmap
        snv_indel_heatmap = self.onco_plot_components_cgc.snv_indel_heatmap
        meta_data = self.onco_plot_components_cgc.meta_data
        patient_meta_data = self.onco_plot_components_cgc.patient_meta_data
        self.onco_fig_cgc = oncoplot.draft(cnv_heatmap,
                                           snv_indel_heatmap,
                                           sv_heatmap,
                                           self.onco_plot_components_cgc.sorted_complex_heatmap,
                                           meta_data, patient_meta_data,
                                           self.onco_plot_components_cgc,
                                           kind_colors_filename=self.kind_colors_filename_cgc,
                                           library=self.library)
        #  ==================================
        #  caller bar plots
        #  ==================================
        self.vaf_data = self.concat_samples(self.vaf_cols)
        self.tool_data_snv = self.concat_samples(self.tool_cols_snv, axis=0)
        self.confidence_data_snv = self.concat_samples(self.confidence_cols_snv, axis=0)
        self.confidence_data_sv = self.concat_samples(self.confidence_cols_sv, axis=0)
        self.confidence_data_indel = self.concat_samples(self.confidence_cols_indel, axis=0)
        self.tool_data_indel = self.concat_samples(self.tool_cols_indel, axis=0)
        # DeconstructSigs data
        self.signatures_data = self.concat_samples(self.signatures_cols, axis=0)
        self.insert_size_data = self.concat_samples(self.insert_size_cols, paired=False, axis=0, removeDupes=True)
        self.quality_data = self.concat_samples(self.quality_cols, paired=False, axis=0, removeDupes=True)
        self.flagstat_data = self.concat_samples(self.flagstat_cols, paired=False, axis=0, removeDupes=True)
        self.coverage_data = self.concat_samples(self.coverage_cols, paired=False, axis=0, removeDupes=True)
        self.mantis_data = self.concat_samples(self.mantis_cols, axis=0)
        self.autocorr_data = self.concat_samples(self.autocorr_cols, paired=False, axis=0, removeDupes=True)
        self.contamination_data = self.concat_samples(self.contamination_cols, axis=0, removeDupes=True)
        self.t_t_concordance_data = prep_reports.prep_concordance(self.t_t_concordance_file, self.sample_list)
        self.t_n_concordance_data = prep_reports.prep_concordance(self.t_n_concordance_file, self.sample_list)
        self.resource_data = prep_reports.prep_resources(self.resource_align, self.resource_calling, self.resource_annot)
        

    def general_prep(self, sample_id):
        '''Read in main files for a sample_id'''
        vcf_file = self.project_info['sample_ids'][sample_id]['union_annotated_vaf'][0]
        signatures = self.project_info['sample_ids'][sample_id]['signatures'][0]
        cnv_file = self.project_info['sample_ids'][sample_id]['cnv_file'][0]
        if self.project_info['library'] == 'WGS':
            sv_bedpe_file = self.project_info['sample_ids'][sample_id]['sv_bedpe'][0]
            sv_bedpe_high_file = self.project_info['sample_ids'][sample_id]['sv_bedpe_high'][0]
        else:
            sv_bedpe_file = 'NA'
            sv_bedpe_high_file = 'NA'
        insert_size = self.project_info['sample_ids'][sample_id]['insert_dist_file'][0]
        insert_size_normal = self.project_info['sample_ids'][sample_id]['insert_dist_file_normal'][0]
        coverage = self.project_info['sample_ids'][sample_id]['coverage_file'][0]
        coverage_normal = self.project_info['sample_ids'][sample_id]['coverage_file_normal'][0]
        quality = self.project_info['sample_ids'][sample_id]['quality_cycle_file'][0]
        quality_normal = self.project_info['sample_ids'][sample_id]['quality_cycle_file_normal'][0]
        flagstat = self.project_info['sample_ids'][sample_id]['flagstat_file'][0]
        flagstat_normal = self.project_info['sample_ids'][sample_id]['flagstat_file_normal'][0]
        autocorr_tumor = self.project_info['sample_ids'][sample_id]['autocorr_file_tumor'][0]
        autocorr_normal = self.project_info['sample_ids'][sample_id]['autocorr_file_normal'][0]
        contamination = self.project_info['sample_ids'][sample_id]['conpair_contamination_file'][0]
        sample_concordance = self.project_info['sample_ids'][sample_id]['conpair_concordance_file'][0]
        tumor = self.project_info['sample_ids'][sample_id]['tumor']
        normal = self.project_info['sample_ids'][sample_id]['normal']
        mantis = self.project_info['sample_ids'][sample_id]['mantis'][0]
        supplemental_vcf = prep.VCF(vcf_file,
                                    cosmic_census_file=self.cosmic_census_file)
        data = prep_reports.prep_data(supplemental_vcf)
        # filter for PASS or SUPPORT
        data = data[(data.var_filter.isin(['PASS', 'SUPPORT']))].copy()
        self.onco.add_sample(data, cnv_file, sample_id, supplemental_vcf, sv_bedpe_file)
#        if self.internal:
        self.cnv.add_sample(cnv_file=cnv_file, sample_id=sample_id)
        self.high_confidence_data = prep.filter_low_confidence(data)
        self.vaf_cols[sample_id] = prep_reports.prep_vafs(self.high_confidence_data, sample_id)
        self.confidence_cols_sv[sample_id] = prep_reports.prep_sv(sv_bedpe_file, sv_bedpe_high_file,
                                                                  sample_id, library=self.project_info['library'])
        self.confidence_cols_snv[sample_id] = prep_reports.prep_confidenceplots(data, sample_id, call_type = 'SNV')
        self.tool_cols_snv[sample_id] = prep_reports.prep_tool(data, sample_id, call_types = ['SNV', 'MNV'])
        self.confidence_cols_indel[sample_id] = prep_reports.prep_confidenceplots(data, sample_id, call_type = 'INDEL')
        self.tool_cols_indel[sample_id] = prep_reports.prep_tool(data, sample_id, call_types = ['INS', 'DEL'])
        self.signatures_cols[sample_id] = prep_reports.prep_signatures(signatures, sample_id)
        self.insert_size_cols[tumor] = prep_reports.prep_insert_size(insert_size, tumor, 'tumor')
        self.insert_size_cols[normal] = prep_reports.prep_insert_size(insert_size_normal, normal, 'normal')
        self.coverage_cols[tumor] = prep_reports.prep_coverage(coverage, tumor, 'tumor', self.project_info['library'])
        self.coverage_cols[normal] = prep_reports.prep_coverage(coverage_normal, normal, 'normal', self.project_info['library'])
        self.quality_cols[tumor] = prep_reports.prep_quality(quality, tumor, 'tumor')
        self.quality_cols[normal] = prep_reports.prep_quality(quality_normal, normal, 'normal')
        self.flagstat_cols[tumor] = prep_reports.prep_flagstat(flagstat, tumor)
        self.flagstat_cols[normal] = prep_reports.prep_flagstat(flagstat_normal, normal)
        self.mantis_cols[sample_id] = prep_reports.prep_mantis(mantis, sample_id)
        self.autocorr_cols[tumor] = prep_reports.prep_autocorr(autocorr_tumor, tumor, 'tumor', self.project_info['library'])
        self.autocorr_cols[normal] = prep_reports.prep_autocorr(autocorr_normal, normal, 'normal', self.project_info['library'])
        self.contamination_cols[sample_id] = prep_reports.prep_contamination(contamination, tumor, normal, sample_id)

    def concat_samples(self, data_dict, axis=1, paired = True, removeDupes=False):
        ''' Join data into one data frame including all samples'''
        if paired:
            sample_ids = self.sample_ids
        else:
            sample_ids = self.sample_list
        if removeDupes:
            sample_ids = list(OrderedDict.fromkeys(sample_ids))
        data_frames = [data_dict[sample_id] for sample_id in
                       sample_ids if not isinstance(data_dict[sample_id], type(None))]
        if len(data_frames) == 0:
            return None
        data = pd.concat([data_dict[sample_id] for sample_id in
                      sample_ids if not isinstance(data_dict[sample_id], type(None))],
                     axis=axis, sort=False)
        return data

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


class Fig():
    ''' Create the script and div string for a single figure'''

    def __init__(self, fig,
                 remove_buttons=['sendDataToCloud',
                                 'toggleSpikelines',
                                 'autoScale2d',
                                 'select2d',
                                 'lasso2d']):
        self.fig = fig
        self.remove_buttons = remove_buttons
        self.script, self.div = self.create_html()

    def create_html(self):
        '''
         Get div for plotly fig
         ['sendDataToCloud', 'toggleSpikelines', 'hoverCompareCartesian',
         'zoom2d', 'zoomIn2d', 'zoomOut2d',
         'autoScale2d', 'resetScale2d', 'select2d',
         'lasso2d']
         '''
        plotly_div = po.plot(self.fig,
                             include_plotlyjs=False,
                             output_type='div',
                             config={'modeBarButtonsToRemove':
                             self.remove_buttons},
                             auto_open=False)
        plotly_div = re.sub(r'\n\s+' , '\n', plotly_div)
        div_list = plotly_div.split('</div>')
        div = '\n' + div_list[0].strip() + '</div>\n'
        script = '\n' + div_list[1].split('<div')[-1] + '\n'
        return script, div


class Figs(Data):
    '''Draft all figure objects'''
    def __init__(self, project_info_file, internal=False):
        self.internal = internal
        Data.__init__(self, project_info_file, internal=self.internal)
        self.out_dir = self.project_info['out_dir']
        if not os.path.exists(self.out_dir):
            os.makedirs(self.out_dir)
        self.project = self.project_info['project']
        self.project_name = self.project_info['project_name']
        try:
            self.cosmic_v3 = self.project_info['cosmic_v3']
        except KeyError: 
            self.cosmic_v3 = False
        if self.cosmic_v3:
            self.report_name = self.project_name + '.v6.cosmicv3.final.report.md'
            self.report_supplemental_name = self.project_name + '.v6.cosmicv3.supplemental.report.md'
        else:
            self.report_name = self.project_name + '.v6.final.report.md'
            self.report_supplemental_name = self.project_name + '.v6.supplemental.report.md'
        if self.internal:
            self.out_md = self.out_dir + '/' + self.report_supplemental_name
        else:
            self.out_md = self.out_dir + '/' + self.report_name
        self.header_file = self.out_dir + '/' + self.project_name + '.v6.report_header.txt'
        self.header_supplemental_file = self.out_dir + '/' + self.project_name + '.v6.supplemental.report_header.txt'
        self.library = self.project_info['library']
        self.report_sort_varcount_by_sample = self.project_info['report_sort_varcount_by_sample']
        self.report_sort_qc_by_sample = self.project_info['report_sort_qc_by_sample']
        count, format = self.set_count(count=len(self.pair_names), qc=False)
        vaf_fig = plot_reports.plot_vaf(self.vaf_data, self.pair_names, count, format)
#        if self.internal:
        #  ==================================
        #  Plot CNV heatmap
        #  ==================================
        cnv_plot = plot_reports.CNV_plot(cnv_data=self.cnv.cnv_data,
                                         running_lengths=self.running_lengths,
                                         chroms=self.chroms)
        confidence_fig_snv = plot_reports.plot_confidence(self.confidence_data_snv,
                                                          sample_ids=plot_reports.reorder_samples(
                                                              self.report_sort_varcount_by_sample,
                                                              self.confidence_data_snv,
                                                              'count',
                                                              self.pair_names)
                                                         )
        snv_bad_callers = ['manta', 'strelka2_SNVs', 'svaba']
        tool_fig_snv = plot_reports.plot_tool(self.tool_data_snv,
                                              bad_callers=snv_bad_callers,
                                              sample_ids=self.pair_names)
        confidence_fig_indel = plot_reports.plot_confidence(self.confidence_data_indel,
                                                          sample_ids=plot_reports.reorder_samples(
                                                              self.report_sort_varcount_by_sample,
                                                              self.confidence_data_snv,
                                                              'count',
                                                              self.pair_names)
                                                           )
        indel_bad_callers = ['manta', 'strelka2_SNVs']
        tool_fig_indel = plot_reports.plot_tool(self.tool_data_indel,
                                                bad_callers=indel_bad_callers,
                                                sample_ids=self.pair_names)
        confidence_fig_sv = plot_reports.plot_confidence(self.confidence_data_sv,
                                                         sample_ids=plot_reports.reorder_samples(
                                                              self.report_sort_varcount_by_sample,
                                                              self.confidence_data_snv,
                                                              'count',
                                                              self.pair_names)
                                                        )
        count, format = self.set_count(count=len(self.pair_names), qc=False)
        signatures_fig = False
        if self.signatures_data is not None:
            signatures_fig = plot_reports.plot_signatures(self.signatures_data,
                                                          sample_ids=self.pair_names,
                                                          count=count, format=format)
        mantis_fig = False
        if self.mantis_data is not None:
            mantis_fig = plot_reports.plot_mantis(self.mantis_data,
                                                  plot_reports.reorder_samples(
                                                                               self.report_sort_varcount_by_sample,
                                                                               self.confidence_data_snv,
                                                                               'count',
                                                                               self.pair_names))
        resource_fig = plot_reports.plot_resources(self.resource_data)
        # Make QC plots
        autocorr_fig = None
        contamination_fig = None
        insert_size_fig = None
        quality_fig = None
        flagstat_fig = None
        coverage_fig = None
        t_t_concordance_fig = None
        t_n_concordance_fig = None
        if self.autocorr_data is not None:
            autocorr_fig = plot_reports.plot_autocorr(self.autocorr_data, 
                                                      plot_reports.reorder_samples(
                                                            self.report_sort_qc_by_sample,
                                                            self.autocorr_data, 
                                                            'autocorrelation', 
                                                            self.sample_list
                                                        ),
                                                      library=self.library)
        if self.contamination_data is not None:
            contamination_fig = plot_reports.plot_contamination(self.contamination_data,
                                                                plot_reports.reorder_samples(
                                                                    self.report_sort_qc_by_sample,
                                                                    self.contamination_data, 
                                                                    'contamination', 
                                                                    self.sample_list
                                                                ),
                                                                library=self.library)
        if self.insert_size_data is not None:
            insert_size_fig = plot_reports.plot_insert_size(self.insert_size_data)
        if self.quality_data is not None:
            quality_fig = plot_reports.plot_quality(self.quality_data)
        if self.flagstat_data is not None:
            flagstat_fig = plot_reports.plot_flagstat(self.flagstat_data)
        if self.coverage_data is not None:
            coverage_fig = plot_reports.plot_coverage(self.coverage_data, 
                                                      plot_reports.reorder_samples(
                                                            self.report_sort_qc_by_sample,
                                                            self.coverage_data, 
                                                            'mean_cov', 
                                                            self.sample_list
                                                        )
                                                     )
        if self.t_t_concordance_data is not None:
            t_t_concordance_fig = plot_reports.plot_concordance(self.t_t_concordance_data,
                                                             columns=['Tumor', 'Tumor'])
        if self.t_n_concordance_data is not None:
            t_n_concordance_fig = plot_reports.plot_concordance(self.t_n_concordance_data,
                                                             columns=['Tumor', 'Normal'])
#        if self.internal:
        # CNV plot
        self.cnv_plot = Fig(cnv_plot.fig,
                           remove_buttons=['zoom2d',
                                           'zoomIn2d',
                                           'zoomOut2d',
                                           'sendDataToCloud',
                                           'toggleSpikelines',
                                           'autoScale2d',
                                           'select2d',
                                           'lasso2d'])
        if self.organism != 'Human':
            #  =======================
            #  Mouse projects
            #  =======================
            # QUAL, Insert, Contamination etc QC arrangement, Coverage
            xs = [['Cycle', 'Insert size', ''],
                  ['Coverage', '', '']]
            ys = [['Phred quality', 'Density', 'Score'],
                  ['', '', '']]
            names = ['A) Quality by cycle', 'B) Insert size','C) Flagstat', 'D) Coverage', '','']
            figs = [quality_fig, insert_size_fig, flagstat_fig, coverage_fig, None, None]
            qual_fig_join = plot_reports.join_plots(figs,
                                                    names=names,
                                                    format='full',
                                                    count=20, #add adjustable y-axis for mouse (as for human)
                                                    xs=xs, ys=ys,
                                                    yaxes=[[True, True, True],
                                                           [True, False, False]],
                                                    showlegends=[[False, False, False],
                                                                 [True, False, False]],
                                                    barmode='stack')
            self.qual_fig = Fig(qual_fig_join)
        elif self.organism == 'Human':
            #  =======================
            #  Human projects
            #  =======================
            # Concordance etc QC arrangement
            xs = [['', '']]
            ys = [['', '']]
            names = ['A) Tumor-tumor concordance', 'B) Tumor-normal concordance']
            figs = [t_t_concordance_fig, t_n_concordance_fig]
            count, format = self.set_count(len(self.pair_names) * 2.1, qc=True)
            concordance_fig_join = plot_reports.join_plots(figs,
                                                        names=names,
                                                        format=format,
                                                        count=count,
                                                        xs=xs, ys=ys,
                                                        yaxes=[[True, False]],
                                                        showlegends=[[False, False]])
            # manually reset colorscale
            concordance_fig_join.update_xaxes(type='category')
            concordance_fig_join.update_yaxes(type='category')
            concordance_fig_join.layout['coloraxis'].colorscale = ((0.0, '#C3E4ED'), (1.0, '#0080ff'))
            self.concordance_fig = Fig(concordance_fig_join)
            # QUAL, Insert, Contamination etc QC arrangement
            xs = [['Cycle', 'Insert size', '']]
            ys = [['Phred quality', 'Density', 'Score']]
            names = ['C) Quality by cycle', 'D) Insert size','E) Flagstat']
            figs = [quality_fig, insert_size_fig, flagstat_fig]
            qual_fig_join = plot_reports.join_plots(figs,
                                                    names=names,
                                                    format='full',
                                                    count=10,
                                                    xs=xs, ys=ys,
                                                    yaxes=[[True, True, True]],
                                                    showlegends=[[False, False, False]],
                                                    barmode='stack')
            self.qual_fig = Fig(qual_fig_join)
            # Coverage Autocorrelatio QC arrangement
            ys = [['', '', '']]
            if self.library == 'WGS':
                names = ['F) Contamination','G) Coverage', 'H) Autocorrelation']
                xs = [['Contamination (%)', 'Coverage', 'Autocorrelation']]
            else:
                names = ['F) Contamination','G) Coverage', '']
                xs = [['Contamination (%)', 'Coverage', '']]
            figs = [contamination_fig, coverage_fig, autocorr_fig]
            count, format = self.set_count(len(self.pair_names), qc=True)
            coverage_fig_join = plot_reports.join_plots(figs,
                                                        names=names,
                                                        format=format,
                                                        count=count,
                                                        xs=xs, ys=ys,
                                                        shared_yaxes=True,
                                                        yaxes=[[True, False, False]],
                                                        showlegends=[[False, True, False]],
                                                        barmode='stack')
            self.coverage_fig = Fig(coverage_fig_join)
        self.vaf_fig = Fig(vaf_fig,
                           remove_buttons=['zoom2d',
                                           'zoomIn2d',
                                           'zoomOut2d',
                                           'sendDataToCloud',
                                           'toggleSpikelines',
                                           'autoScale2d',
                                           'select2d',
                                           'lasso2d'])
        self.tool_fig_snv = Fig(tool_fig_snv)
        #  =======================
        #  project has SV data...
        #  =======================
        if confidence_fig_sv == None:
            if self.mantis_data is not None:
                names=['SNV',
                       'INDEL',
                       '']
                ys = [['', '','']]
                xs = [['Count', 'Count', 'MSI']]
                figs = [confidence_fig_snv,
                        confidence_fig_indel,
                        mantis_fig]
                col_widths=[0.475,0.475,0.05]
                count, format = self.set_count(len(self.pair_names) + 2, qc=True)
                confidence_fig_join = plot_reports.join_plots(figs,
                                                              names=names,
                                                              format=format,
                                                              count=count,
                                                              shared_yaxes=True,
                                                              xs=xs, ys=ys,
                                                              yaxes=[[True, False, False]],
                                                              xaxes=[[True, True, False]],
                                                              showlegends=[[False, True, True]],
                                                              barmode='stack',
                                                              col_widths=col_widths
                                                             )
            else:
                names=['SNV',
                       'INDEL']
                ys = [['', '']]
                xs = [['Count', 'Count']]
                figs = [confidence_fig_snv,
                        confidence_fig_indel]
                col_widths=[0.480,0.475]
                count, format = self.set_count(len(self.pair_names) + 2, qc=True)
                confidence_fig_join = plot_reports.join_plots(figs,
                                                              names=names,
                                                              format=format,
                                                              count=count,
                                                              shared_yaxes=True,
                                                              xs=xs, ys=ys,
                                                              yaxes=[[True, False]],
                                                              xaxes=[[True, True]],
                                                              showlegends=[[False, True]],
                                                              barmode='stack',
                                                              col_widths=col_widths
                                                             )
        else:
            #  ================================
            #  project does not have SV data...
            #  ================================
            if self.mantis_data is not None:
                names=['SNV',
                       'INDEL',
                       'SV',
                       '']
                ys = [['', '', '', '']]
                xs = [['Count', 'Count', 'Count', 'MSI']]
                figs = [confidence_fig_snv,
                        confidence_fig_indel,
                        confidence_fig_sv,
                        mantis_fig]
                col_widths=[0.316,0.316, 0.316,0.05]
                count, format = self.set_count(len(self.pair_names) + 2, qc=True)
                confidence_fig_join = plot_reports.join_plots(figs,
                                                              names=names,
                                                              format=format,
                                                              count=count,
                                                              shared_yaxes=True,
                                                              xs=xs, ys=ys,
                                                              yaxes=[[True, False, False, False]],
                                                              xaxes=[[True, True, True, False]],
                                                              showlegends=[[False, True, False, True]],
                                                              barmode='stack',
                                                              col_widths=col_widths
                                                              )
            else:
                names=['SNV',
                       'INDEL',
                       'SV']
                ys = [['', '', '']]
                xs = [['Count', 'Count', 'Count']]
                figs = [confidence_fig_snv,
                        confidence_fig_indel,
                        confidence_fig_sv]
                col_widths=[0.321,0.316, 0.316]
                count, format = self.set_count(len(self.pair_names) + 2, qc=True)
                confidence_fig_join = plot_reports.join_plots(figs,
                                                              names=names,
                                                              format=format,
                                                              count=count,
                                                              shared_yaxes=True,
                                                              xs=xs, ys=ys,
                                                              yaxes=[[True, False, False]],
                                                              xaxes=[[True, True, True]],
                                                              showlegends=[[False, True, False]],
                                                              barmode='stack',
                                                              col_widths=col_widths
                                                              )
        confidence_fig_join.layout['yaxis']['tickfont']['size'] = 8
        self.confidence_fig = Fig(confidence_fig_join,
                                  remove_buttons=['zoom2d',
                                                  'zoomIn2d',
                                                  'zoomOut2d',
                                                  'sendDataToCloud',
                                                  'toggleSpikelines',
                                                  'autoScale2d',
                                                  'select2d',
                                                  'lasso2d'])
        self.tool_fig_indel = Fig(tool_fig_indel)
        if self.signatures_data is not None:
            signatures_fig.layout['hoverlabel']['font']['size'] = 8
            self.signatures_fig = Fig(signatures_fig,
                                      remove_buttons=['zoom2d',
                                                      'zoomIn2d',
                                                      'zoomOut2d',
                                                      'sendDataToCloud',
                                                      'toggleSpikelines',
                                                      'autoScale2d',
                                                      'select2d',
                                                      'lasso2d'])
        if self.mantis_data is not None:
            self.mantis_fig = Fig(mantis_fig,
                                  remove_buttons=['zoom2d',
                                                  'zoomIn2d',
                                                  'zoomOut2d',
                                                  'sendDataToCloud',
                                                  'toggleSpikelines',
                                                  'autoScale2d',
                                                  'select2d',
                                                  'lasso2d'])
        self.onco_cgc_fig = Fig(self.onco_fig_cgc,
                                remove_buttons=['zoom2d',
                                                'zoomIn2d',
                                                'zoomOut2d',
                                                'sendDataToCloud',
                                                'toggleSpikelines',
                                                'autoScale2d',
                                                'select2d',
                                                'lasso2d'])
        if self.internal:
            self.onco_fig = Fig(self.onco_plot,
                                remove_buttons=['zoom2d',
                                                'zoomIn2d',
                                                'zoomOut2d',
                                                'sendDataToCloud',
                                                'toggleSpikelines',
                                                'autoScale2d',
                                                'select2d',
                                                'lasso2d'])
        self.resource_fig = Fig(resource_fig,
                                  remove_buttons=['zoom2d',
                                                  'zoomIn2d',
                                                  'zoomOut2d',
                                                  'sendDataToCloud',
                                                  'toggleSpikelines',
                                                  'autoScale2d',
                                                  'select2d',
                                                  'lasso2d'])
        compose_reports.make_files(self)

    def set_count(self, count, qc=False):
        '''
            Switch between labeled and unlabeled figures based on height.
        '''
        if qc:
            if count > 8:
                return 15, 'compress'
        elif count > 25:
            return 25, 'compress'
        return count, 'full'


def main():
    project_info_file = sys.argv[1]
    if len(sys.argv) > 2 and sys.argv[2] == '--internal':
        internal = True
    else:
        internal = False
    figures = Figs(project_info_file, internal=internal)



##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()

