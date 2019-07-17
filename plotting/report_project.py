import pandas as pd
import numpy as np
import pysam
import itertools
import prep_reports
import plot_reports
import plot
import os
import sys
import json
import compose_reports



class Vcf():
    '''
        Load a VCF file and make a utf-8 or latin-1 friendly backup.
    '''
    
    def __init__(self, vcf, germ=False):
        '''
            Load a VCF for parsing.
        '''
        self.germ = germ
        self.vcf = vcf
        self.bcf_in = self.load_vcf()
        self.vcf_backup = self.load_utf_backup(self.germ)
    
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


class Data():
    '''
        Prep and store data for plotting.
    '''
    
    def __init__(self, project_info_file):
        self.plot_colors = plot.Colors()
        self.project_info = self.read_json(project_info_file)
        self.sample_ids = self.project_info['sample_ids']
        self.tool_cols = {}
        self.confidence_cols_snv = {}
        self.overlap_cols_snv = {}
        self.confidence_cols_indel = {}
        self.overlap_cols_indel = {}
        self.sub_cols = {}
        for sample_id in self.sample_ids:
            self.general_prep(sample_id)
        self.tool_data = self.concat_samples(self.tool_cols)
#        print(self.tool_data)
        self.confidence_data_snv = self.concat_samples(self.confidence_cols_snv)
        self.overlap_data_snv = self.concat_samples(self.overlap_cols_snv)
        self.confidence_data_indel = self.concat_samples(self.confidence_cols_indel)
        self.overlap_data_indel = self.concat_samples(self.overlap_cols_indel)
#        print(self.confidence_data)
        self.sub_data = self.concat_samples(self.sub_cols)
#        print(self.sub_data)
        


    def general_prep(self, sample_id):
        '''Read in main files for a sample_id'''
        vcf_file = self.project_info['sample_ids'][sample_id]['supplemental_vcf']
        supplemental_vcf = Vcf(vcf=vcf_file)
        data = prep_reports.prep_data(supplemental_vcf)
        tools_list = data.tool.unique()
        self.tool_cols[sample_id] = prep_reports.prep_toolplots(data, sample_id)
        self.confidence_cols_snv[sample_id] = prep_reports.prep_confidenceplots(data, sample_id, call_types = ['SNV', 'MNV'])
        self.overlap_cols_snv[sample_id] = prep_reports.prep_overlaps(data, sample_id, call_types = ['SNV', 'MNV'])
        self.confidence_cols_indel[sample_id] = prep_reports.prep_confidenceplots(data, sample_id, call_types = ['INS', 'DEL'])
        self.overlap_cols_indel[sample_id] = prep_reports.prep_overlaps(data, sample_id, call_types = ['INS', 'DEL'])
        self.sub_cols[sample_id] = prep_reports.prep_substitutions(data, sample_id,
                                                                   self.plot_colors.substitutions)

    def concat_samples(self, data_dict):
        ''' Join data into one data frame including all samples'''
        data = pd.concat([data_dict[sample_id] for sample_id in
                          self.sample_ids],
                         axis=1)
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
                                 'hoverCompareCartesian',
                                 'zoom2d',
                                 'zoomIn2d',
                                 'zoomOut2d',
                                 'autoScale2d',
                                 'resetScale2d',
                                 'select2d',
                                 'lasso2d']):
         self.script, self.div = plot_reports.create_html(fig,
                                                          remove_buttons=remove_buttons)


class Figs(Data):
    '''Draft all figure objects'''
    def __init__(self, project_info_file, internal=False):
        self.internal = internal
        Data.__init__(self, project_info_file)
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
        sub_fig = plot_reports.plot_substitutions(self.sub_data,
                                        self.plot_colors.mutsig_dict,
                                        self.plot_colors.substitutions)
        confidence_fig_snv = plot_reports.plot_confidence(self.confidence_data_snv)
        overlap_fig_snv = plot_reports.plot_overlap(self.overlap_data_snv)
        confidence_fig_indel = plot_reports.plot_confidence(self.confidence_data_indel)
        overlap_fig_indel = plot_reports.plot_overlap(self.overlap_data_indel)
        self.sub_fig = Fig(sub_fig)
        self.confidence_fig_snv = Fig(confidence_fig_snv)
        self.overlap_fig_snv = Fig(overlap_fig_snv)
        self.confidence_fig_indel = Fig(confidence_fig_indel)
        self.overlap_fig_indel = Fig(overlap_fig_indel)
        compose_reports.make_files(self)




def main():
    
    if sys.argv[1]:
        project_info_file = sys.argv[1]
    else:
        project_info_file = "/gpfs/commons/groups/compbio/jshelton/Project_MIL_13859_B01_SOM_AnalysisOnly/compbio/Reports/tmp/project_report_v6.json"
    figures = Figs(project_info_file)
#    project_info = read_json(project_info_file)
#    tool_cols = {}
#    confidence_cols = {}
#    sub_cols = {}
#    for sample_id in project_info['sample_ids']:
#        vcf_file = project_info['sample_ids'][sample_id]['supplemental_vcf']
#        supplemental_vcf = Vcf(vcf=vcf_file)
#        data = prep_reports.prep_data(supplemental_vcf)
#        tools_list = data.tool.unique()
#        print(data.head())
#        tool_cols[sample_id] = prep_reports.prep_toolplots(data, sample_id)
#        confidence_cols[sample_id] = prep_reports.prep_confidenceplots(data, sample_id)
#        sub_cols[sample_id] = prep_reports.prep_substitutions(data, sample_id)
#    tool_data = pd.concat([tool_cols[sample_id] for sample_id in
#                           project_info['sample_ids']],
#                          axis=1)
#    confidence_data = pd.concat([confidence_cols[sample_id] for sample_id
#                                 in project_info['sample_ids']],
#                                axis=1)
#    print(tool_data)
#    print('NEXT')
#    print(confidence_data)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()

