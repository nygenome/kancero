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


class Vcf(prep.CGC):
    '''
        Load a VCF file and make a utf-8 or latin-1 friendly backup.
    '''
    
    def __init__(self, vcf, germ=False,
                 cosmic_census_file=False):
        '''
            Load a VCF for parsing.
            Loads CGC from prep.py This can be used to lookup "Role in Cancer"
        '''
        self.germ = germ
        self.vcf = vcf
        self.bcf_in = self.load_vcf()
        self.vcf_backup = self.load_utf_backup(self.germ) # boolean for if header will include Tumor and Normal
        self.cosmic_census_file = cosmic_census_file
        super().__init__(bcf_in=self.bcf_in,
                         csq_columns=self.csq_columns,
                         cosmic_census_file=self.cosmic_census_file,
                         vcf_backup=self.vcf_backup)
    
    def load_vcf(self):
        '''
            Load a VCF file.
        '''
        bcf_in = pysam.VariantFile(self.vcf)  # auto-detect input format
        self.csq_columns = self.get_csq_columns(bcf_in)
        self.cgc_columns = self.get_csq_columns(bcf_in, source='CancerGeneCensus')
        assert 'IMPACT' in self.csq_columns, 'VCF missing IMPACT'
        assert 'Consequence' in self.csq_columns, 'VCF missing Consequence'
        assert 'HGVSc' in self.csq_columns, 'VCF missing HGVSc'
        assert 'HGVSp' in self.csq_columns, 'VCF missing HGVSp'
        assert 'SYMBOL' in self.csq_columns, 'VCF missing SYMBOL'
        assert 'FATHMM' in self.csq_columns, 'VCF missing FATHMM'
        assert 'FATHMM_SOMATIC' in self.csq_columns, 'VCF missing FATHMM_SOMATIC'
        assert 'Tier' in self.cgc_columns, 'VCF missing Tier'
        return bcf_in
    
    def find_header(self):
        '''
            Get VCF header line numbers (because pandas can't skip
            based on > 1 character words. ## is a comment in VCF but
            # can occur in the VCF INFO fields.
        '''
        try:
            with open(self.vcf) as vcf:
                for i, line in enumerate(vcf):
                    if line.startswith('#'):
                        last = i
        except UnicodeDecodeError:
            with open(self.vcf, encoding='latin-1') as vcf:
                for i, line in enumerate(vcf):
                    if line.startswith('#'):
                        last = i
        return last + 1

    def load_utf_backup(self, germ=False):
        '''
            Load searchable VCF for lines that are not ASCII.
        '''
        last = self.find_header()
        if germ:
            header = ['chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'INFO', 'format', 'normal']
        else:
            header = ['chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'INFO', 'format', 'normal', 'tumor']
        try:
            data = pd.read_csv(self.vcf, skiprows=last, sep='\t',
                               names=header, encoding = 'utf8', dtype = {'chrom' : str})
        except UnicodeDecodeError:
            data = pd.read_csv(self.vcf, skiprows=last, sep='\t',
                               names=header, encoding = 'latin-1', dtype = {'chrom' : str})
        return data

    def get_csq_columns(self, bcf_in, source='CSQ', vcf_backup=False):
        '''
            get column names from the bar
            separated CSQ VEP annotation
            results. CSQ are Consequence
            annotations from Ensembl VEP.
            '''
        if source == 'CSQ':
            csq_columns = bcf_in.header.info[source].description.split()[-1].split('|') # grab the definitions
        else:
            csq_columns = bcf_in.header.info[source].description.split('Format: ')[-1].lstrip().split('|') # grab the definitions
        return csq_columns

    def get_csqs(self, record, csq_columns, source='CSQ', vcf_backup=False):
        '''
            Get new INFO field results. Works with (python3). Skip lines starting with '#' for vcf backup.
            Because # can occur in info lines from VEP it can't be used as a comment character
        '''
        if source == 'CSQ':
            cols = self.csq_columns
        elif source == 'CancerGeneCensus':
            cols = self.cgc_columns
        alt_count = len(record.alts)
        csq_values = []
        csq_dicts = {}
        for i in range(alt_count):
            try:
                csq_line = record.info[source][i]
            except UnicodeDecodeError: # for CSQ results with accents and other unexpected non-ascii characters (rare)
                line_data = vcf_backup[(vcf_backup.chrom == record.chrom)
                                       & (vcf_backup.pos == record.pos)
                                       & (vcf_backup.ref == record.ref)
                                       & (vcf_backup.alt == ','.join(record.alts))]
                csq_line = line_data.INFO.values.tolist()[0].split(source + '=')[1]
                csq_line = csq_line.split(';')[0]
            csq_line = csq_line.split(',')[i]
            csq_values = csq_line.split('|')
            try:
                # Works with (python2)
                csq_dict = dict(itertools.izip(cols, csq_values))
            except AttributeError:
                # Works with (python3)
                csq_dict = dict(zip(cols, csq_values))
            csq_dicts[i] = csq_dict
        return csq_dicts
    
    def lookup_role_in_cancer(self, gene):
        '''
            Check if gene is listed as a oncogene or supressor (TSG)
        '''
        self.tsg = 0
        self.oncogene = 0
        self.fusion = 0
        if gene in self.cosmic_census['Gene Symbol'].values:
            role = self.cosmic_census.loc[(self.cosmic_census['Gene Symbol'] == gene),
                                               'Role in Cancer'].values[0]
            try:
                roles = [role.strip() for role in role.split(',')]
            except AttributeError:
                roles = []
            if 'TSG' in roles:
                self.tsg = 1
            if 'fusion' in roles:
                self.fusion = 1
            if 'oncogene' in roles:
                self.oncogene = 1


class Data():
    '''
        Prep and store data for plotting.
    '''
    
    def __init__(self, project_info_file, internal):
        self.plot_colors = plot.Colors()
        self.internal = internal
        self.project_info = self.read_json(project_info_file)
        self.sample_ids = self.project_info['sample_ids'] # dictionary with the pairnames for keys
        self.meta_file = self.project_info['sample_metadata']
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
#        self.sample_list = self.sample_list.reverse()
        self.pair_names = self.sample_ids[list(self.sample_ids.keys())[0]]['pair_names'] # ordered pairnames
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
        self.mafs = []
        self.resource_align =  self.sample_ids[list(self.sample_ids.keys())[0]]['align_refs']
        self.resource_calling = self.sample_ids[list(self.sample_ids.keys())[0]]['calling_refs']
        self.resource_annot = self.sample_ids[list(self.sample_ids.keys())[0]]['annot_refs']
        for sample_id in self.pair_names:
            maf = self.project_info['sample_ids'][sample_id]['maf'][0]
            self.mafs.append(maf)
        # make metadata table
        rows=15
        self.meta, self.main_class, self.main_class_types = prep_reports.prep_meta(self.meta_file,
                                                                                   self.pair_names,
                                                                                   self.mafs,
                                                                                   main_row=1)
        # get data needed from each sample
        #  ==================================
        #  full oncoplot
        #  ==================================
        self.onco = prep_reports.Onco(sample_ids=self.pair_names,
                                      main_class=self.main_class,
                                      rows=rows,
                                      meta=self.meta,
                                      primary_level=self.primary_level,
                                      group=self.group,
                                      genes=self.genes)
        if self.internal:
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
        if self.internal:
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
        self.onco.full_data_cgc = self.onco.join_samples(self.onco.full_list_cgc)
        self.onco.heat_map_cgc = self.onco.join_samples_heatmap(self.onco.heat_maps_cgc)
        self.onco.sorted_complex_heatmap_cgc = self.onco.prep_onco(self.onco.heat_map_cgc)
        #pd.set_option('display.width', 150)
        # Small onco plot of all variants
        if self.internal:
            self.onco_plot_components = prep_reports.Onco_plot_components(self.meta,
                                                                          self.main_class,
                                                                          self.onco.sorted_complex_heatmap.head(rows),
                                                                          self.onco.full_data)
            # plot oncoplot
            data = self.onco_plot_components.cnv_heatmap
            meta_data = self.onco_plot_components.meta_data
            patient_meta_data = self.onco_plot_components.patient_meta_data
            self.onco_fig = oncoplot.draft(data,
                                           self.onco_plot_components.sorted_complex_heatmap,
                                           meta_data, patient_meta_data,
                                           self.onco_plot_components)
#        oncoplot.plot(fig, filename)
        # make dictionary for main class {'brain' : [sample1, sample2], 'lung' : [sample3, sample5]}
        #  ==================================
        #  CGC oncoplot
        #  ==================================
        # Small onco plot of all variants
        self.onco_plot_components_cgc = prep_reports.Onco_plot_components(self.meta,
                                                                          self.main_class,
                                                                          self.onco.sorted_complex_heatmap_cgc.head(rows),
                                                                          self.onco.full_data_cgc,
                                                                          cgc=True)
        # plot oncoplot
        data = self.onco_plot_components_cgc.cnv_heatmap
#        filename = self.onco_plot_components_cgc.filename
        meta_data = self.onco_plot_components_cgc.meta_data
        #print(meta_data.to_json())
        patient_meta_data = self.onco_plot_components_cgc.patient_meta_data
        self.onco_fig_cgc = oncoplot.draft(data, self.onco_plot_components_cgc.sorted_complex_heatmap,
                             meta_data, patient_meta_data,
                             self.onco_plot_components_cgc)
#        oncoplot.plot(fig, filename)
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
        supplemental_vcf = Vcf(vcf=vcf_file,
                               cosmic_census_file=self.cosmic_census_file)
        data = prep_reports.prep_data(supplemental_vcf)
        self.onco.add_sample(data, cnv_file, sample_id, supplemental_vcf)
        if self.internal:
            self.cnv.add_sample(cnv_file=cnv_file, sample_id=sample_id)
        self.vaf_cols[sample_id] = prep_reports.prep_vafs(data, sample_id)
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
    ''' A single figure'''

    def __init__(self, fig,
                 remove_buttons=['sendDataToCloud',
                                 'toggleSpikelines',
                                 'autoScale2d',
                                 'select2d',
                                 'lasso2d']):
         self.script, self.div = plot_reports.create_html(fig,
                                                          remove_buttons=remove_buttons)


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
        self.report_name = self.project_name + '.v6.final.report.md'
        self.report_supplemental_name = self.project_name + '.v6.supplemental.report.md'
        if self.internal:
            self.out_md = self.out_dir + '/' + self.report_supplemental_name
        else:
            self.out_md = self.out_dir + '/' + self.report_name
        self.header_file = self.out_dir + '/' + self.project_name + '.v6.report_header.txt'
        self.header_supplemental_file = self.out_dir + '/' + self.project_name + '.v6.supplemental.report_header.txt'
        self.library = self.project_info['library']
        self.organism = self.project_info['sample_ids'][self.pair_names[0]]['organism']
        self.report_sort_varcount_by_sample = self.project_info['report_sort_varcount_by_sample']
        self.report_sort_qc_by_sample = self.project_info['report_sort_qc_by_sample']
        
        count, format = self.set_count(count=len(self.pair_names), qc=False)
        vaf_fig = plot_reports.plot_vaf(self.vaf_data, self.pair_names, count, format)
        if self.internal:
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
        signatures_fig = plot_reports.plot_signatures(self.signatures_data,
                                                      sample_ids=self.pair_names,
                                                      count=count, format=format)
        mantis_fig = plot_reports.plot_mantis(self.mantis_data,  
                                              plot_reports.reorder_samples(
                                                  self.report_sort_varcount_by_sample,
                                                  self.confidence_data_snv,
                                                  'count',
                                                  self.pair_names)
                                             )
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
        # manually reset
        concordance_fig_join.layout['coloraxis'].colorscale = ((0.0, '#C3E4ED'), (1.0, '#0080ff'))
        self.concordance_fig = Fig(concordance_fig_join)
        # QUAL, Insert, Contamination etc QC arrangement
        xs = [['Cycle', 'Insert size', '']]
        ys = [['Phred quality', 'Density', 'Percent']]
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
            xs = [['Contamination (%)', 'Coverage (reads)', 'Autocorrelation']]
        else:
            names = ['F) Contamination','G) Coverage', '']
            xs = [['Contamination (%)', 'Coverage (reads)', '']]
        figs = [contamination_fig, coverage_fig, autocorr_fig]
        count, format = self.set_count(len(self.pair_names), qc=True)
        coverage_fig_join = plot_reports.join_plots(figs,
                                                    names=names,
                                                    format=format,
                                                    count=count,
                                                    xs=xs, ys=ys,
                                                    shared_yaxes=False,
                                                    yaxes=[[False, False, False]],
                                                    showlegends=[[False, True, False]],
                                                    barmode='stack')
        self.coverage_fig = Fig(coverage_fig_join)
        if self.internal:
            self.cnv_fig = Fig(cnv_fig,
                               remove_buttons=['zoom2d',
                                               'zoomIn2d',
                                               'zoomOut2d',
                                               'sendDataToCloud',
                                               'toggleSpikelines',
                                               'autoScale2d',
                                               'select2d',
                                               'lasso2d'])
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
        
        if confidence_fig_sv == None:
            ys = [['', '','']]
            xs = [['Count', 'Count', 'MSI']]
            figs = [confidence_fig_snv,
                    confidence_fig_indel,
                    mantis_fig]
            count, format = self.set_count(len(self.pair_names) + 2, qc=True)
            confidence_fig_join = plot_reports.join_plots(figs,
                                                          names=['SNV',
                                                                 'INDEL',
                                                                 'MSI'],
                                                          format=format,
                                                          count=count,
                                                          shared_yaxes=True,
                                                          xs=xs, ys=ys,
                                                          yaxes=[[True, False, False]],
                                                          xaxes=[[True, True, False]],
                                                          showlegends=[[False, True, True]],
                                                          barmode='stack',
                                                          col_widths=[0.475,0.475,0.05]
                                                         )
        else:
            ys = [['', '', '', '']]
            xs = [['Count', 'Count', 'Count', 'MSI']]
            figs = [confidence_fig_snv,
                    confidence_fig_indel,
                    confidence_fig_sv,
                    mantis_fig]
            count, format = self.set_count(len(self.pair_names) + 2, qc=True)
            confidence_fig_join = plot_reports.join_plots(figs,
                                                          names=['SNV',
                                                                 'INDEL',
                                                                 'SV',
                                                                 'MSI'],
                                                          format=format,
                                                          count=count,
                                                          shared_yaxes=True,
                                                          xs=xs, ys=ys,
                                                          yaxes=[[True, False, False, False]],
                                                          xaxes=[[True, True, True, False]],
                                                          showlegends=[[False, True, False, True]],
                                                          barmode='stack',
                                                          col_widths=[0.316,0.316, 0.316,0.05]
                                                          )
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
        self.signatures_fig = Fig(signatures_fig,
                                  remove_buttons=['zoom2d',
                                                  'zoomIn2d',
                                                  'zoomOut2d',
                                                  'sendDataToCloud',
                                                  'toggleSpikelines',
                                                  'autoScale2d',
                                                  'select2d',
                                                  'lasso2d'])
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
        self.onco_fig = Fig(self.onco_fig,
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
            if count > 15:
                return 15, 'compress'
        elif count > 25:
            return 25, 'compress'
        return count, 'full'


def main():
    if len(sys.argv) > 1:
        project_info_file = sys.argv[1]
    else:
        project_info_file = "/gpfs/commons/groups/compbio/jshelton/Project_MIL_13859_B01_SOM_AnalysisOnly/compbio/Reports/tmp/project_report_v6.json"
    figures = Figs(project_info_file)



##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()

