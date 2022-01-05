import sys
import os
import json
import plot
import prep
import compose_plots
import prep_circos
import pandas as pd
# basic viewing
# export to html
#from bokeh.plotting import output_file, save
# split plots into multiple documents

# docs
import logging as log
log.basicConfig(level=log.DEBUG)




class Prep(object):


    def __init__(self, project_info, internal=True):
        self.project_info = project_info
        info = self.read_json(self.project_info)
        self.sizing_mode = "scale_width"
        self.sample_id = info['sample_id']
        self.normal = info['normal']
        self.tumor = info['tumor']
        self.out_dir = info['out_dir']
        self.chroms = info['chroms']
        self.organism = info['organism']
        self.VEP_version = info['VEP_version']
        self.hc_vcf = info['hc_vcf'][0]
        self.exome_cov_n = info['exome_cov_n'][0]
        self.exome_cov_t = info['exome_cov_t'][0]
        self.wgs_cov_n = info['wgs_cov_n'][0]
        self.wgs_cov_t = info['wgs_cov_t'][0]
        self.cosmic_census = info['cosmic_census'][0]
        self.karyotype = info['karyotype'][0]
        if self.karyotype == '':
            self.karyotype = False
        self.cosmic_v3 = info['cosmic_v3']
        if self.cosmic_v3 == '':
            self.cosmic_v3 = False
        self.no_circos = info['no_circos']
        if self.no_circos == '':
            self.no_circos = False
        self.resource_versions = prep.get_metadata(info['union_annotated_vaf'][0],
                                                  info['pipeline_version'],
                                                  info['platform'],
                                                  info['library'])
        self.align_refs = pd.DataFrame(info['align_refs'], columns = ['Tool','Version'])
        self.calling_refs = pd.DataFrame(info['calling_refs'], columns = ['Tool','Version'])
        self.annot_refs = pd.DataFrame(info['annot_refs'], columns = ['Tool','Version'])
        self.tool_versions = prep.make_tool_table([self.align_refs,
                                                   self.calling_refs,
                                                   self.annot_refs])
        self.pipeline_version = info['pipeline_version']
        self.platform = info['platform']
        self.internal = internal
        if not os.path.exists(self.out_dir):
            os.makedirs(self.out_dir)
        self.library = info['library']
        self.severe = info['severe']
        self.project_name = info['project_name']
        if self.cosmic_v3:
            self.report_name = self.sample_id + '.v6.cosmicv3.final.report.md'
            self.report_supplemental_name = self.sample_id + '.v6.cosmicv3.supplemental.report.md'
        else:
            self.report_name = self.sample_id + '.v6.final.report.md'
            self.report_supplemental_name = self.sample_id + '.v6.supplemental.report.md'
        self.tumor_only = False
        if self.normal in ['NA12878', 'C57BL-6J-TruSeqPCRfree-Mouse']:
            self.tumor_only = True
        if self.internal:
            self.out_md = self.out_dir + '/' + self.report_supplemental_name
        else:
            self.out_md = self.out_dir + '/' + self.report_name
        self.header_file = self.out_dir + '/' + self.sample_id + '.v6.report_header.txt'
        self.header_supplemental_file = self.out_dir + '/' + self.sample_id + '.v6.supplemental.report_header.txt'
        self.union_annotated_vaf = info['union_annotated_vaf'][0]
        self.tri_nuc_file = info['tri_nuc_file'][0]
        if self.tri_nuc_file == 'NA':
            self.tri_nuc_file = False
        self.reconstructed = info['reconstructed'][0]
        self.signatures = info['signatures'][0]
        self.diff_txt = info['diff_txt'][0]
        self.hla_file = info['hla_file'][0]
        self.kourami_file = info['kourami_file'][0]
        if self.kourami_file == 'NA':
            self.kourami_file = False
        self.mantis = info['mantis'][0]
        if self.mantis == 'NA':
            self.mantis = False
        if not self.tumor_only:
            self.baf_file = info['baf_file'][0]
            if self.baf_file == 'NA':
                self.baf_file = False
        if self.library == 'WGS':
            self.sv_bedpe = info['sv_bedpe'][0]
            self.sv_bedpe_high = info['sv_bedpe_high'][0]
            self.cov_by_chrom_n = prep.prep_cov_by_chrom_wgs(self.wgs_cov_n)
            self.cov_by_chrom_t = prep.prep_cov_by_chrom_wgs(self.wgs_cov_t)
        elif self.library == 'Exome':
#            elif self.library == 'Exome':
            self.cov_by_chrom_n = prep.prep_cov_by_chrom_exome(self.exome_cov_n)
            self.cov_by_chrom_t = prep.prep_cov_by_chrom_exome(self.exome_cov_t)
        if not self.cov_by_chrom_t.empty and not self.cov_by_chrom_n.empty:
            self.density_datasets_n, self.max_density_n = plot.compile_density(self.cov_by_chrom_n, self.chroms)
            self.density_datasets_t, self.max_density_t = plot.compile_density(self.cov_by_chrom_t, self.chroms)
        self.cnv_file = info['cnv_file'][0] # file is like biqsec2 but with annotations
#        self.knownGene_intervals_bed = '/Users/jshelton/pipelines/somatic/data/interval_lists/knownGene_hg19_exons_padding_5_union.bed'
        if self.cnv_file == 'NA':
            self.cnv_file = False
        log.info('DATA PREP: genome features')
        self.lengths, self.running_lengths = prep.describe_genome(self.union_annotated_vaf, self.chroms)
        self.plot_chroms = [chrom.replace('chr', '') for chrom in self.chroms]
#        knownGene_intervals = prep.get_features(self.knownGene_intervals_bed)
        log.info('DATA PREP: small variants')
        self.data, self.tools_list = prep.get_vaf(union_annotated_vaf=self.union_annotated_vaf,
                                                  chroms=self.chroms,
                                                  running_lengths=self.running_lengths,
                                                  cosmic_census_file=self.cosmic_census)
        log.info('DATA PREP: Copy Number')
        if self.cnv_file:
            self.cnv_data = prep.prep_annotated_cnv(self.cnv_file,
                                                    self.chroms,
                                                    self.running_lengths,
                                                    self.organism,
                                                    self.cosmic_census)
        self.pass_data = prep.filter_non_pass(self.data)
#        self.support_data = prep.filter_non_support(self.pass_data)
#        self.unsupport_data = prep.filter_supported(self.pass_data)
        self.high_confidence_data = prep.filter_low_confidence(self.data)
        self.data_severe_all = prep.filter_for_severe(self.data)
        self.data_cgc_all = prep.filter_for_cgc(self.data)
        self.data_severe = prep.filter_for_severe(self.high_confidence_data)
        self.data_cgc = prep.filter_for_cgc(self.high_confidence_data)
#        self.joint_counts_data = prep.get_joint_call_percent(self.data,
#                                                             self.tools_list)
#        log.info('PARSING: Known genes')
#        self.knownGene_intervals = prep.get_features(self.knownGene_intervals_bed)
#        self.knownGene_intervals = prep.genomic_cumsum(self.knownGene_intervals,
#                                                       self.chroms,
#                                                       self.running_lengths) # add cummulative coordinates
        log.info('DATA PREP: MUT Profile')
        if self.tri_nuc_file:
            self.tri_nuc, self.reconstructed_data, self.mp_v_reconstructed_mp = prep.prep_sig(self.tri_nuc_file,
                          self.reconstructed,
                          self.diff_txt)
        else:
            self.tri_nuc, self.reconstructed_data, self.mp_v_reconstructed_mp = (False, False, False)
        if not self.tumor_only and self.baf_file:
            log.info('DATA PREP: BAF')
            self.baf_data = prep.read_baf(self.baf_file)
            self.baf_data = prep.prep_baf_by_position(self.baf_data,
                                                      self.chroms,
                                                      self.running_lengths)
            self.cgc_baf_data = prep.read_cgc_baf(self.baf_data, self.hc_vcf,
                                                  self.chroms, self.running_lengths,
                                                  organism=self.organism,
                                                  cosmic_census_file=self.cosmic_census)
        else:
            self.baf_file = False
        if self.library == 'WGS':
            log.info('DATA PREP: SV')
            self.fusions_found = prep.get_fusions(self.sv_bedpe_high,
                                                  self.running_lengths,
                                                  self.chroms)
    
    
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


    def plot_legend(self):
        self.p_legend = plot.make_report_legend()
    
    
    def plot_upset(self):
        '''
            Summarize calling with upset plots
        '''
        plot_colors = plot.Colors()
#        call_types = ['SNV', 'MNV']
        call_types = ['SNV', 'MNV']
        #  =======================
        #  all calls
        #  =======================
        snv_bad_callers = ['manta', 'strelka2_SNVs', 'svaba']
        if self.internal:
            self.data_small_var = self.data[(self.data.call_type.isin(call_types))].copy()
        else:
            self.data_small_var = self.pass_data[(self.pass_data.call_type.isin(call_types))].copy()
        self.upset_data = prep.get_upset(self.data_small_var,
                                         bad_callers=snv_bad_callers)
        self.side_data = prep.get_side_data(self.upset_data)
        # add call quality counts
        self.upset_data = prep.refine_upset(self.upset_data, self.data_small_var,
                                       bad_callers=snv_bad_callers)
        self.side_data = prep.refine_side_data(self.side_data, self.data_small_var,
                                          bad_callers=snv_bad_callers)
        self.upset_data_small = self.upset_data.copy()
        self.side_data_small = self.side_data.copy()
        # make plot object
        self.data_small_var_pass = self.pass_data[(self.pass_data.call_type.isin(call_types))].copy()
        self.table_data_small = prep.summarize_calling_light(self.data_small_var_pass)
        self.p_upset_small_table = plot.make_key(self.table_data_small,
                                                   headers=['Variant type', 'counts'])
        upset_width = 400
#        self.p_upset_small_table = plot.make_table(self.table_data_small,
#                                                   headers=['Variant type', 'counts'],
#                                                   width=upset_width, height=400)
        self.p_small_upset = plot.arrange_upset(self.upset_data, self.side_data,
                                                color=plot_colors.overall,
                                                table_top=self.p_upset_small_table,
                                                table_bottom=None, library=self.library,
                                                title='SNVs and MNVs')
        #  =======================
        #  large variants
        #  =======================
        call_types = ['DEL', 'INS', 'COMPLEX']
        indel_bad_callers = ['manta', 'strelka2_SNVs']
        # all calls
        if self.internal:
            self.data_large_var = self.data[(self.data.call_type.isin(call_types))].copy()
        else:
            self.data_large_var = self.pass_data[(self.pass_data.call_type.isin(call_types))].copy()
        self.upset_data = prep.get_upset(self.data_large_var,
                                    bad_callers=indel_bad_callers)
        self.side_data = prep.get_side_data(self.upset_data)
        # add call quality counts
        self.upset_data = prep.refine_upset(self.upset_data, self.data_large_var,
                                       bad_callers=indel_bad_callers)
        self.side_data = prep.refine_side_data(self.side_data, self.data_large_var,
                                         bad_callers=indel_bad_callers)
        self.upset_data_large = self.upset_data.copy()
        self.side_data_large = self.side_data.copy()
        # make plot object
        self.data_large_var_pass = self.pass_data[(self.pass_data.call_type.isin(call_types))].copy()
        self.table_data_large = prep.summarize_calling_light(self.data_large_var_pass)
        self.p_upset_large_table = plot.make_key(self.table_data_large,
                                                   headers=['Variant type', 'counts'])
#        self.p_upset_large_table = plot.make_table(self.table_data_large,
#                                                 headers=['Variant type', 'counts'],
#                                                 width=upset_width, height=400)
        self.p_large_upset = plot.arrange_upset(self.upset_data, self.side_data,
                                                color=plot_colors.overall,
                                                table_top=self.p_upset_large_table,
                                                table_bottom=None, library=self.library,
                                                title='INDELs and COMPLEX')
        # CNV table
        if self.cnv_file:
            cnv_types = ['Amplification', 'Deletion']
            self.cnv_varied = self.cnv_data[(self.cnv_data.kind.isin(cnv_types))].copy()
            data_count = self.cnv_varied.kind.value_counts()
            self.cnv_table_data = data_count.rename_axis('call_type').reset_index(name='counts')
            self.p_upset_cnv_table = plot.make_key(self.cnv_table_data,
                                                     headers=['CNVs', 'Segment counts'])
#        self.p_upset_cnv_table = plot.make_table(self.cnv_table_data,
#                                                 headers=['Variant type', 'counts'],
#                                                 width=upset_width, height=400)
        else:
            self.cnv_table_data = None
            self.p_upset_cnv_table = None
        if self.library == 'WGS':
            #  =======================
            #  SVs
            #  =======================
            self.sv_data = prep.read_sv(self.sv_bedpe)
            self.sv_data_high = prep.read_sv(self.sv_bedpe_high)
            self.upset_data = prep.get_upset(self.sv_data,
                                        bad_callers=[],
                                        sv=True)
            self.upset_data = prep.refine_upset_sv(self.upset_data, self.sv_data_high,
                                                   bad_callers=[])
            self.side_data = prep.get_side_data(self.upset_data)
            # make plot object
            self.table_data_sv = prep.summarize_calling_light(self.sv_data,
                                                           sv=True,
                                                           sv_high=self.sv_data_high)
            self.p_upset_sv_table = plot.make_key(self.table_data_sv,
                                                    headers=['Variant type', 'counts'])
#            self.p_upset_sv_table = plot.make_table(self.table_data_sv,
#                                                    headers=['Variant type', 'counts'],
#                                                    width=upset_width, height=200)
            self.p_sv_upset = plot.arrange_upset(self.upset_data,
                                                 self.side_data, color=plot_colors.overall,
                                                 table_top=self.p_upset_sv_table,
                                                 table_bottom=self.p_upset_cnv_table,
                                                 library=self.library,
                                                 title='SV')
        #  ==============================
        #  HIGH and MODERATE BAF data
        #  ==============================
        links = False
        if self.organism == 'Human':
            links = True
        if self.baf_file:
            if not isinstance(self.cgc_baf_data, type(None)):
                self.high_cgc_baf_data = prep.clean_var_table(self.cgc_baf_data, impact='HIGH', germ=True)
                self.mod_cgc_baf_data = prep.clean_var_table(self.cgc_baf_data, impact='MODERATE', germ=True)
                #link = {'CosmicID' : 'link',
                #        'Gene' : 'gene_link'}
            #['gene','HGVSp_short','coordinates','variant_effect','cosmic','cosmic_count','normal_vaf','baf','link','gene_link']
                high_cgc_baf_data = plot.round_table(self.high_cgc_baf_data, to_round=['Tumor_VAF', 'Normal_VAF'])
                self.p_high_cgc_baf_table = plot.make_html_table(high_cgc_baf_data,
                                                                 name='high_cgc_baf_table',
                                                                 col_widths=['10%','10%','10%','20%',
                                                                             '20%','10%','10%','10%'],
                                                                 links=links)
            #['gene','HGVSp_short','coordinates','variant_effect','cosmic','cosmic_count','normal_vaf','baf','link','gene_link','polyphen','fathmm_somatic','sift']
                mod_cgc_baf_data = plot.round_table(self.mod_cgc_baf_data, to_round=['Tumor_VAF', 'Normal_VAF'])
                self.p_mod_cgc_baf_table = plot.make_html_table(mod_cgc_baf_data,
                                                                name='mod_cgc_baf_table',
                                                                col_widths=['10%','10%','10%','10%','5%',
                                                                            '20%','5%','10%','10%','10%'],
                                                                links=links,
                                                                searching=True,
                                                                scroll=True)
        #  ==============================
        #  add SV tables
        #  ==============================
        if self.library == 'WGS':
            self.sv_table_data = prep.clean_sv_table(self.sv_data,
                                                     self.organism,
                                                     self.cosmic_census)
            sv_table_data = plot.round_table(self.sv_table_data, to_round=False)
            self.p_sv_table = plot.make_html_table(sv_table_data,
                                                   name='sv_table',
                                                   col_widths=['25%','25%','10%','20%','20%'],
                                                   searching=True,
                                                   scroll=True)
        #  ==============================
        #  add CNV tables
        #  ==============================
        if self.cnv_file:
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
#        self.tool_version_table = plot.make_table(self.tool_versions, width=300, height=375)
#        self.resource_version_table = plot.make_table(self.resource_versions, width=300, height=375)
#        self.resource_version_button = plot.get_download_button(table_data=self.resource_versions,
#                                                         label='Download tool and reference versions',
#                                                         filename='cnv_data_del.csv')
        # add 'clin_sig' after checking
        #  ==================================
        #  HIGH and MODERATE SNPs and INDELs
        #  ==================================
        self.high_cgc_data = prep.clean_var_table(self.data_cgc, impact='HIGH')
        self.mod_cgc_data = prep.clean_var_table(self.data_cgc, impact='MODERATE')
        high_cgc_data = plot.round_table(self.high_cgc_data, to_round=['VAF'])
        self.p_high_cgc_table = plot.make_html_table(high_cgc_data,
                                                     name='high_cgc_table',
                                                     col_widths=['10%','10%','10%','20%','20%','10%','10%'],
                                                     links=links,
                                                     searching=True,
                                                     scroll=True)
    #['gene','HGVSp_short','coordinates','variant_effect','cosmic','cosmic_count','vaf','link','gene_link','polyphen','fathmm_somatic','sift']
        mod_cgc_data = plot.round_table(self.mod_cgc_data, to_round=['VAF'])
        self.p_mod_cgc_table = plot.make_html_table(mod_cgc_data,
                                                     name='mod_cgc_table',
                                                     col_widths=['10%','10%','10%','15%','10%',
                                                                 '5%','5%','10%','10%','10%'],
                                                     links=links,
                                                     searching=True,
                                                     scroll=True)
        # severe
        self.severe_data = prep.clean_var_table(self.data_severe, impact=False)
        shared = [index for index in self.severe_data.index if index in self.high_cgc_data.index]
        self.severe_data = self.severe_data.drop(shared).copy()
        shared = [index for index in self.severe_data.index if index in self.mod_cgc_data.index]
        self.severe_data = self.severe_data.drop(shared).copy()
        if self.severe:
            self.p_severe_table = plot.make_html_table(self.severe_data,
                                                       name='severe_table',
                                                       col_widths=['10%','10%','10%','15%',
                                                                   '10%','5%','5%','10%','10%','10%'])
        # HLA
        if self.kourami_file:
            self.kourami_data_table = prep.prep_kourami(self.kourami_file)
            kourami_data_table = plot.round_table(self.kourami_data_table, to_round=False)
            self.kourami_table  = plot.make_html_table(kourami_data_table,
                                                       name='kourami_table',
                                                       col_widths=['16%','14%','14%','14%','14%','14%'])
        if not self.tumor_only:
            if self.hla_file != 'NA':
                self.hla_data_table  = prep.prep_hla(self.hla_file)
                hla_data_table = plot.round_table(self.hla_data_table, to_round=False)
                self.hla_table  = plot.make_html_table(hla_data_table,
                                                 name='hla_table',
                                                 col_widths=['20%','20%','20%'])
        # Mantis
        if self.mantis:
            self.mantis_data  = prep.prep_mantis(self.mantis, self.normal)
            mantis_data = plot.round_table(self.mantis_data, to_round=False)
            self.mantis_table  = plot.make_html_table(mantis_data,
                                             name='mantis_table',
                                             col_widths=['33%','33%','33%'])


    def plot_cov_by_chrom(self):
        '''
            Plot coverage by chromosome plot.
        '''
        if not self.cov_by_chrom_t.empty and not self.cov_by_chrom_n.empty:
            self.cov_by_chrom_plot = plot.plot_cov_by_chrom(self.density_datasets_n,
                                                            self.density_datasets_t,
                                                            self.max_density_n,
                                                            self.max_density_t,
                                                            self.chroms)
        else:
            self.cov_by_chrom_plot = None
    
    
    def plot_venn(self):
        '''
            PLOT VENN DIAGRAM OF all call types.
        '''
        output_file = self.out_dir + 'example_venn.png'
        plot.plot_overlap_venn(self.data, output_file)
        self.venn_png = output_file
    

    def plot_mut_sig(self, linked=False, internal=True):
        '''
            Plot mutational signatures.
        '''
        if self.tri_nuc_file:
            self.signatures_data = prep.prep_signatures(self.signatures)
            signatures_data = plot.round_table(self.signatures_data, to_round=False)
            self.signatures_table  = plot.make_html_table(signatures_data,
                                             name='mut_sigs_table',
                                             col_widths=['50%','50%'])
            if self.tumor in self.tri_nuc.index:
                mut_sample_id = self.tumor
            else:
                mut_sample_id = self.sample_id
            self.mut_sigs = plot.plot_sigs(sample=mut_sample_id,
                                           tri_nuc=self.tri_nuc,
                                           reconstructed_data=self.reconstructed_data,
                                           mp_v_reconstructed_mp=self.mp_v_reconstructed_mp,
                                           sizing_mode=self.sizing_mode)
    #        self.mut_sigs_button = plot.get_download_button(table_data=self.signatures_data,
    #                                                  label='Download mutational signatures table',
    #                                                  filename='mutational_signatures.csv')


    def plot_vaf_baf(self, linked=False, internal=True):
        '''
            Plot VAF and BAF
        '''
        log.info('COMPOSING PLOT: VAF and BAF')
        p_vaf, p_widgetbox, source = plot.plot_vaf_position(self.high_confidence_data,
                                                            self.data_severe,
                                                            self.data_cgc,
                                                            self.tools_list,
                                                            self.plot_chroms,
                                                            self.lengths,
                                                            self.running_lengths,
                                                            library=self.library,
                                                            internal=internal,
                                                            severe=self.severe)
        if linked:
            self.link_source = source
            self.link_p_vaf = p_vaf
            self.link_p_widgetbox = p_widgetbox
            shared_x = self.link_p_vaf
        else:
            self.source = source
            self.p_vaf = p_vaf
            self.p_widgetbox = p_widgetbox
            shared_x = False
        if not self.tumor_only and self.baf_file:
            p_baf, baf_widgetbox = plot.plot_baf_by_position(self.baf_data,
                                                             self.cgc_baf_data,
                                                             self.running_lengths,
                                                             self.plot_chroms,
                                                             shared_x_range=shared_x,
                                                             lengths=self.lengths,
                                                             library=self.library,
                                                             internal=internal)
            if linked:
                self.link_p_baf = p_baf
                self.link_baf_widgetbox = baf_widgetbox
            else:
                self.p_baf = p_baf
                self.baf_widgetbox = baf_widgetbox
#        log.info('COMPOSING PLOT: Known genes')
#        self.p_known_genes = plot.plot_gene_annotation(self.knownGene_intervals,
#                                                       self.running_lengths,
#                                                       self.lengths, self.chroms,
#                                                       shared_x_range=self.p_vaf)


    def plot_cnv(self, linked=False):
        '''
        PLOT CNV DIAGRAM OF all call types.
        '''
        if linked:
            shared_x = self.link_p_vaf
            source = self.link_source
        else:
            shared_x = False
            source = self.source
        if self.cnv_file:
            cnv = plot.plot_cnv(self.cnv_data, source=source,
                                chroms=self.plot_chroms, lengths=self.lengths,
                                running_lengths=self.running_lengths,
                                shared_x_range=shared_x, library=self.library)
            if linked:
                self.link_cnv = cnv
            else:
                self.cnv = cnv
        else:
            self.link_cnv = None
            self.cnv = None


    def plot_fusions(self, linked=False):
        '''
            Plot fushions.
            # {"TH": "deletion",
            # "HT": "tandem_duplication",
            # "HH": "head_to_head",
            # "TT": "tail_to_tail"}
        '''
        log.info('COMPOSING PLOT: SVs')
        if linked:
            shared_x = self.link_p_vaf
        else:
            shared_x = False
        plot_colors = plot.Colors()
        p_translocation = plot.plot_fusion(self.fusions_found,
                                           fusion_type='translocation',
                                           fusion_color='#824000',
                                           fusion_title='Translocation',
                                           running_lengths=self.running_lengths,
                                           lengths=self.lengths, chroms=self.plot_chroms,
                                           shared_x_range=shared_x,
                                           label_x=False)
        if linked:
            self.link_p_translocation = p_translocation
        else:
            self.p_translocation = p_translocation
        if not shared_x:
            if linked:
                shared_x = self.link_p_translocation
            else:
                shared_x = self.p_translocation
        # plots both 'tail_to_tail' and 'head_to_head'
        p_head_to_head = plot.plot_fusion(self.fusions_found,
                                           fusion_type='head_to_head',
                                           fusion_color=plot_colors.inversion,
                                           fusion_title='Inversion',
                                           running_lengths=self.running_lengths,
                                           lengths=self.lengths, chroms=self.plot_chroms,
                                           shared_x_range=shared_x,
                                           label_x=False,
                                           label_y=True)
        p_tandem_dup = plot.plot_fusion(self.fusions_found,
                                        fusion_type='duplication',
                                        fusion_color=plot_colors.amplification,
                                        fusion_title='Duplication',
                                        running_lengths=self.running_lengths,
                                        lengths=self.lengths, chroms=self.plot_chroms,
                                        shared_x_range=shared_x,
                                        label_x=False)
        p_deletion = plot.plot_fusion(self.fusions_found,
                                        fusion_type='deletion',
                                        fusion_color=plot_colors.deletion,
                                        fusion_title='Deletion',
                                        running_lengths=self.running_lengths,
                                        lengths=self.lengths, chroms=self.plot_chroms,
                                        shared_x_range=shared_x,
                                        label_x=True)
        if linked:
            self.link_p_head_to_head = p_head_to_head
            self.link_p_tandem_dup = p_tandem_dup
            self.link_p_deletion = p_deletion
        else:
            self.p_head_to_head = p_head_to_head
            self.p_tandem_dup = p_tandem_dup
            self.p_deletion = p_deletion

                
    def plot_p_dist(self, linked=False):
        if linked:
            shared_x = self.link_p_vaf
            source = self.link_source
        else:
            shared_x = False
            source = self.source
        p_dist, source = plot.plot_distance_to_last(self.high_confidence_data,
                                                    self.tools_list,
                                                    source,
                                                    self.plot_chroms,
                                                    self.lengths,
                                                    self.running_lengths,
                                                    library=self.library,
                                                    shared_x_range=shared_x,
                                                    internal=self.internal)
        if linked:
            self.link_p_dist = p_dist
            self.link_source = source
        else:
            self.p_dist = p_dist
            self.source = source
            

    
    def plot_vafs_by_tool(self, internal=True):
        '''
            PLot VAF distributions.
        '''
        self.p_vafs_by_tool = plot.plot_vafs_hist(self.high_confidence_data,
                                                  self.tools_list,
                                                  internal=internal)
    
    
    def plot_vaf_vaf_plots(self, internal=True):
        '''
            Plot VAF by VAF plots.
        '''
        self.vaf_vaf_plots_pass = plot.plot_vaf_vaf(self.pass_data,
                                                    self.data_severe_all,
                                                    self.data_cgc_all,
                                                    self.tools_list,
                                                    library=self.library,
                                                    internal=internal)
        self.vaf_vaf_plots = plot.plot_vaf_vaf(self.data,
                                               self.data_severe_all,
                                               self.data_cgc_all,
                                               self.tools_list,
                                               library=self.library,
                                               internal=internal)

    def plot_circos(self):
        '''
            Plot circos plot.
        '''
        log.info('PREPING PLOT: make circos plot objects...')
        circos = prep_circos.Prep(project_info=self.project_info,
                                   internal=self.internal)
        log.info('COMPOSING CIRCOS PLOT: make plot objects...')
        layers, layout, ideo = circos.plot_circos()
        log.info('PLOTTING CIRCOS: circos diagram...')
        fig = ideo.create_fig(layers, layout=layout)
        self.circos_script, self.circos_div = ideo.create_html(fig)



def __main__():
    appendix=False
    project_info = sys.argv[1]
    if len(sys.argv) > 2 and sys.argv[2] == '--internal':
        internal = True
    else:
        internal = False
    log.info('PARSING: genome features')
    results = Prep(project_info=project_info,
                   internal=internal)
    log.info('COMPOSING PLOT: make plot objects')
    results.plot_legend()
    log.info('PLOTTING: upset diagrams')
    results.plot_cov_by_chrom()
    results.plot_upset()
    log.info('COMPOSING PLOT: make more plot objects')
    results.plot_vaf_baf(linked=True, internal=internal)
    results.plot_cnv(linked=True)
    results.plot_p_dist(linked=True)
    results.plot_mut_sig(internal=internal)
    if results.library == 'WGS':
        results.plot_fusions(linked=True)
        if results.karyotype and not results.no_circos:
            results.plot_circos()
    # make files
    compose_plots.make_files(results, appendix=appendix)


if __name__ == "__main__":
    __main__()



