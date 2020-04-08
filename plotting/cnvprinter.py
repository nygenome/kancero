import prep
import logging as log
import os
import json
import argparse
import compose_cnv
import plot

class Prep():
    
    def __init__(self, info):
        self.sizing_mode = "scale_width"
        self.sample_id = info['sample_id']
        self.normal = info['normal']
        self.tumor = info['tumor']
        self.out_dir = info['out_dir']
        self.chroms = info['chroms']
        self.library = info['library']
        self.internal = False
        self.tumor_only = True
        self.baf_file = False
        self.organism = info['organism']
        self.cosmic_census = info['cosmic_census'][0]
        self.cnv_file = info['cnv_file'][0]
        log.info('DATA PREP: genome features')
#        self.union_annotated_vaf = /gpfs/internal/analysis/tuvesond-528/Project_TUV_14158_B01_SOM_Exome/Sample_hF116/analysis/hF116--NA12878.union.v5B.annotated.vcf
        self.union_annotated_vaf = '/gpfs/internal/analysis/tuvesond-528/Project_TUV_14158_B01_SOM_Exome/Sample_' + self.tumor + '/analysis/' + self.tumor + '--NA12878.union.v5B.annotated.vcf'
        self.lengths, self.running_lengths = prep.describe_genome(self.union_annotated_vaf, self.chroms)
        self.plot_chroms = [chrom.replace('chr', '') for chrom in self.chroms]
        self.project_name = info['project_name']
        self.report_name = self.sample_id + '.v6.cnv.report.html'
        self.out_html = self.out_dir + '/' + self.report_name
        self.report_name_md = self.sample_id + '.v6.cnv.report.md'
        self.header_file = self.out_dir + '/' + self.sample_id + '.v6.report_header.txt'
        self.out_md = self.out_dir + '/' + self.report_name_md
        log.info('DATA PREP: Copy Number')
        self.cnv_data = prep.prep_annotated_cnv(self.cnv_file,
                                                self.chroms,
                                                self.running_lengths,
                                                self.organism,
                                                self.cosmic_census)
        # CNV table
        cnv_types = ['Amplification', 'Deletion']
        self.cnv_varied = self.cnv_data[(self.cnv_data.kind.isin(cnv_types))].copy()
        data_count = self.cnv_varied.kind.value_counts()
        self.cnv_table_data = data_count.rename_axis('call_type').reset_index(name='counts')
        self.p_upset_cnv_table = plot.make_key(self.cnv_table_data,
                                               headers=['CNVs', 'Segment counts'])
#        self.p_upset_cnv_table = plot.make_table(self.cnv_table_data,
#                                                 headers=['Variant type', 'counts'],
#                                                 width=upset_width, height=400)

#    def plot_upset(self):
    def plot_cnv_table(self):
        #  ==============================
        #  add CNV tables
        #  ==============================
        self.cnv_data_amp = prep.clean_cnv_table(self.cnv_data, kind='Amplification')
        self.cnv_data_del = prep.clean_cnv_table(self.cnv_data, kind='Deletion')
        cnv_data_amp = plot.round_table(self.cnv_data_amp, to_round=False)
        self.p_cnv_amp_table = plot.make_html_table(cnv_data_amp,
                                                    name='cnv_amp_table',
                                                    col_widths=['23%','5%','3%','28%','28%','14%'],
                                                    searching=True,
                                                    scroll=True)
        cnv_data_del = plot.round_table(self.cnv_data_del, to_round=False)
        self.p_cnv_del_table  = plot.make_html_table(cnv_data_del,
                                                     name='cnv_del_table',
                                                     col_widths=['23%','5%','3%','28%','28%','14%'],
                                                     searching=True,
                                                     scroll=True)

    def plot_cnv(self, linked=False):
        '''
        PLOT CNV DIAGRAM OF all call types.
        '''
        if linked:
            shared_x = self.link_p_vaf
            source = self.link_source
        else:
            shared_x = False
            source = False
        cnv = plot.plot_cnv(self.cnv_data, source=source,
                            chroms=self.plot_chroms, lengths=self.lengths,
                            running_lengths=self.running_lengths,
                            shared_x_range=shared_x, library=self.library)
        if linked:
            self.link_cnv = cnv
        else:
            self.cnv = cnv

class Run_reports():
    '''
    '''
    def __init__(self, project_info_file):
        self.project_info = self.read_json(project_info_file)
        self.sample_ids = self.project_info['sample_ids'] # dictionary with the pairnames for keys
        self.pair_names = self.sample_ids[list(self.sample_ids.keys())[0]]['pair_names'] # ordered pairnames
        for pair_name in self.pair_names:
            print(pair_name)
            results = Prep(info=self.project_info['sample_ids'][pair_name])
            results.plot_cnv_table()
            results.plot_cnv(linked=False)
            compose_cnv.make_files(results, appendix=False)

    def read_json(self, filename):
        """
        Read a JSON configuration file.
        """
        if not os.path.isfile(filename):
            print('ERROR: JSON file {0} cannot be found.'.format(filename))
            sys.exit(1)
        else:
            print(filename)
            json_file = open(filename)
            obj = json.load(json_file)
#            try:
#                obj = json.load(json_file)
#            except (RuntimeError, TypeError, NameError, ValueError):
#                print('ERROR: JSON file {0} cannot be parsed.'.format(filename))
#                sys.exit(1)
            json_file.close()
            return obj


# get args
parser = argparse.ArgumentParser(description='Preps individual oncoprints')
parser.add_argument('-i', '--input-json',
                    help='Input JSON file with data on the project.', required=True)
args = parser.parse_args()
project_info_file = args.input_json

Run_reports(project_info_file=project_info_file)



#    . /gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/etc/profile.d/conda.sh
#    conda activate report

#    time python kancero/plotting/cnvprinter.py \
#    --input-json Project_project_name/compbio/Reports/tmp/project_name/project_report_v6.json
#
#    for md in Project_project_name/compbio/Reports/tmp/*--*/*--*.v6.cnv.report.md; do
#        tmp_dir=$( dirname $md )
#        header=$( echo $md | sed 's/.v6.cnv.report.md/.v6.report_header.txt/')
#        nav="${tmp_dir}/nav"
#        report_name=$( basename $md | sed 's/.md/.html/')
#        report_html="Project_project_name/compbio/Reports/${report_name}"
#    cd \
#    /gpfs/commons/groups/nygcfaculty/kancero/bin/pandoc-toc-sidebar/ \
#    && \
#    /gpfs/commons/groups/nygcfaculty/kancero/envs/miniconda2/envs/plotly/bin/pandoc \
#    --self-contained \
#    --toc \
#    --highlight-style=haddock \
#    -f markdown \
#    -t html5 \
#    --include-in-header ${header} \
#    --template=toc-sidebarL.html \
#    -B ${nav} \
#    ${md} \
#    > ${report_html}
#    done

