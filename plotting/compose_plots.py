import os
import re
import plot
import bokeh

# basic viewing
from bokeh.layouts import gridplot
from bokeh.layouts import column
# export to html
from bokeh.plotting import output_file, save
from bokeh.embed import components

# split plots into multiple documents

from bokeh.plotting import figure, curdoc
from bokeh.models import ColumnDataSource, Range1d

# docs
import logging as log
log.basicConfig(level=log.DEBUG)

# docs
import logging as log


class Md(object):
    '''
        Write MD for pandoc and include HTML bokeh plots.
        
        Removed:
        severe: indicates the variant has on or more of the following anotations
        - VariantEffectPredictor(VEP) predicts impact as "HIGH"
        - VEP annotates Clinical Significance as "pathogenic" or "likely_pathogenic"
        - SIFT prediction for the variant is "deleterious"
        - FATHMM SOMATIC annotation for the variant is "CANCER"
    '''

    def __init__(self, report,
                 header_file,
                 header='NYGC Annotated Somatic Variant Report',
                 default='show',
                 section_header='Overview',
                 section_content='''CancerGeneCensus(CGC):  indicates a variant is on a tier 1 gene listed in the CancerGeneCensus. Variant may be anywhere in the gene (e.g. coding or intronic regions)
                     ''',
                 figures = None,
                 plotly=False,
                 format='html'):
        # set doc top
        self.header_file = header_file
        self.default = default
        self.header = ['%' + header]
#        self.header.append('<title>NYGC Report ' + '</title>')
        self.bokeh_version = bokeh.__version__
        # '<link rel="stylesheet" href="https://maxcdn.bootstrapcdn.com/bootstrap/3.3.1/css/bootstrap.min.css">',
        new = ['<script src="https://cdn.plot.ly/plotly-latest.min.js"></script>',
               '<link rel="stylesheet" href="https://maxcdn.bootstrapcdn.com/bootstrap/3.3.1/css/bootstrap.min.css">']
        self.header_includes = ['<link rel="stylesheet" href="https://cdn.pydata.org/bokeh/release/bokeh-' + self.bokeh_version + '.min.css" type="text/css" />',
                                '<link rel="stylesheet" href="https://cdn.pydata.org/bokeh/release/bokeh-widgets-' + self.bokeh_version + '.min.css" type="text/css" />',
                                '<link rel="stylesheet" href="https://cdn.pydata.org/bokeh/release/bokeh-tables-' + self.bokeh_version + '.min.css" type="text/css">',
                                '<script type="text/javascript" src="https://cdn.pydata.org/bokeh/release/bokeh-' + self.bokeh_version + '.min.js"></script>',
                                '<script type="text/javascript" src="https://cdn.pydata.org/bokeh/release/bokeh-api-' + self.bokeh_version + '.min.js"></script>',
                                '<script type="text/javascript" src="https://cdn.pydata.org/bokeh/release/bokeh-widgets-' + self.bokeh_version + '.min.js"></script>',
                                '<script type="text/javascript" src="https://cdn.pydata.org/bokeh/release/bokeh-tables-' + self.bokeh_version + '.min.js"></script>']
        self.header_includes = new + list(self.header_includes)
#            self.header += '![NYGC]("/Users/jshelton/Desktop/bokeh_report/draft/NYGC_Logo.png")\n'
        self.report = report
        # start doc
        self.start_header()
        for line in self.header:
            self.report.write(line)
        self.body = []
        self.update_doc(section_header, section_content, figures, header=True)
    
        
    def update_doc(self, section_header, section_content,
                   figures, section_footer=False, plotly=False,
                   header=False):
        '''
            Add a new section
        '''
        print('ADDING... ' + section_header)
        self.section_content = section_content
        if not header:
            self.section_header = '\n### ' + section_header # level 3 headers
            if self.default == 'show':
                self.section_content = ['<details open><summary>Hide</summary>',  self.section_content]
            elif self.default == 'hide':
                self.section_content = ['<details><summary>Show</summary>', self.section_content]
        else:
            self.section_header = ''
            self.section_content = [self.section_content]
        if not figures:
            self.figures = []
        else:
            self.figures = figures
        if plotly:
            for script, div in self.figures:
                self.section_content.append(div)
                self.section_content.append(script)
        else:
            for script, div in self.figures:
                self.section_content.append(div)
                self.add_to_header(script)
        if section_footer:
            self.section_content.append(section_footer)
        if not header:
            self.section_content.append('</details>')
        for line in self.add_to_body():
            self.report.write(line)


    def start_header(self):
        '''
            Compose start of header for reports.
            Also prep MD header.
        '''
        with open(self.header_file, 'w') as header_include:
            for line in self.header_includes:
                header_include.write(line + '\n')
        self.header = [line + '\n' for line in self.header]


    def add_to_header(self, header_include_line):
        '''
            Add to header for reports.
        '''
        with open(self.header_file, 'a') as header_include:
            header_include.write(header_include_line + '\n')


    def add_to_body(self):
        '''
            Compose new section.
        '''
        return [section + '\n' for section in [self.section_header] + self.section_content]


    def write(self):
        '''
            Write out MD file
        '''
        print('Writing...')
        for line in self.header + self.body:
            yield line



class Plot_bokeh(object):
    
    
    def __init__(self, p, name, dir,
                 png_file=False, title=False,
                 plot_width=450, plot_height=450,
                 h=4.5, w=4.5, from_png=False,
                 bokeh=True):
        self.p = p
        self.bokeh = bokeh
        if self.bokeh:
            self.script, self.div = components(self.p)
        self.name = name
        self.dir = dir
        self.png_file = png_file
        self.title = title
        self.h = h
        self.w = w
        self.plot_width = plot_width
        self.plot_height = plot_height
        self.from_png = from_png
        self.html_file = self.dir + '/' + self.name + '.html'
        log.info('Plotting... ' + self.name)
        if self.png_file:
            self.bokeh_png()
        else:
            self.plot_bokeh()


    def plot_bokeh(self):
        '''
            Make a standalone html plot
        '''
        output_file(self.html_file, mode='inline')
        if self.from_png:
            curdoc().add_root(self.p)
        save(self.p)


    def bokeh_png(self):
        '''
            Read in PNG figures. Save as HTML files.
        '''
        png = os.path.basename(self.png_file)
        static_source = ColumnDataSource({'url' : [png]})
        tools = []
        static_plot = figure(plot_width=self.plot_width,
                             plot_height=self.plot_height,
                             tools=tools,
                             title=self.title)
        static_plot.toolbar.logo = None
        static_plot.toolbar_location = None
        static_plot.x_range=Range1d(start=-2, end=2)
        static_plot.y_range=Range1d(start=-2, end=2)
        static_plot.xaxis.visible = None
        static_plot.yaxis.visible = None
        static_plot.xgrid.grid_line_color = None
        static_plot.ygrid.grid_line_color = None
        static_plot.image_url(url='url', x=0, y = 0,
                              h=self.h, w=self.w, anchor='center',
                              source=static_source)
        static_plot.outline_line_alpha = 0
        self.p = static_plot


def make_files(results, appendix=False):
    '''
        Print out plots made for report.
        Removed :
        severe\n: indicates the variant is High Confidence and has on or more of the following anotations\n\n* VariantEffectPredictor(VEP) predicts impact as "HIGH"\n\n* VEP annotates Clinical Significance as "pathogenic" or "likely_pathogenic"\n\n* SIFT prediction for the variant is "deleterious"\n\n* FATHMM SOMATIC annotation for the variant is "CANCER".\n\n
    '''
    sizing_mode = results.sizing_mode
    legend = Plot_bokeh(results.p_legend, name='legend',
                        dir=results.out_dir)
    log.info('PLOTTING: appendix')
    #  ===============================
    #  make general plots
    #  ===============================
    if results.tumor_only:
        if results.library == 'WGS':
            if results.internal:
                p = layout([[results.link_p_translocation],
                            [results.link_p_head_to_head],
                            [results.link_p_tandem_dup],
                            [results.link_p_deletion],
                            [results.link_cnv],
                            [results.link_p_widgetbox],
                            [results.link_p_vaf],
                            [results.link_p_dist]], sizing_mode=sizing_mode)
            else:
                p = gridplot([[results.link_p_translocation],
                              [results.link_p_head_to_head],
                              [results.link_p_tandem_dup],
                              [results.link_p_deletion],
                              [results.link_cnv],
                              [results.link_p_vaf],
                              [results.link_p_dist]], sizing_mode=sizing_mode)
        else:
            if results.internal:
                p = gridplot([[results.link_cnv],
                              [results.link_p_widgetbox],
                              [results.link_p_vaf],
                              [results.link_p_dist]], sizing_mode=sizing_mode)
            else:
                p = gridplot([[results.link_cnv],
                              [results.link_p_vaf],
                              [results.link_p_dist]], sizing_mode=sizing_mode)
    else:
        if results.library == 'WGS':
            if results.internal:
                p = gridplot([[results.link_p_translocation],
                              [results.link_p_head_to_head],
                              [results.link_p_tandem_dup],
                              [results.link_p_deletion],
                              [results.link_cnv],
                              [results.link_baf_widgetbox],
                              [results.link_p_baf],
                              [results.link_p_widgetbox],
                              [results.link_p_vaf],
                              [results.link_p_dist]], sizing_mode=sizing_mode)
            else:
                p = gridplot([[results.link_p_translocation],
                              [results.link_p_head_to_head],
                              [results.link_p_tandem_dup],
                              [results.link_p_deletion],
                              [results.link_cnv],
                              [results.link_p_baf],
                              [results.link_p_vaf],
                              [results.link_p_dist]], sizing_mode=sizing_mode)
        else:
            if results.internal:
                p = gridplot([[results.link_cnv],
                              [results.link_baf_widgetbox],
                              [results.link_p_baf],
                              [results.link_p_widgetbox],
                              [results.link_p_vaf],
                              [results.link_p_dist]], sizing_mode=sizing_mode)
            else:
                p = gridplot([[results.link_cnv],
                              [results.link_p_baf],
                              [results.link_p_vaf],
                              [results.link_p_dist]], sizing_mode=sizing_mode)
    variants_all_plots = Plot_bokeh(p, name='variants_all_plots',
                                  dir=results.out_dir)
    results.plot_vaf_baf(linked=False, internal=True)
    results.plot_cnv(linked=False)
    if results.library == 'WGS':
        results.plot_fusions(linked=False)
    results.plot_p_dist(linked=False)
    results.plot_vafs_by_tool(internal=results.internal)
    results.plot_vaf_vaf_plots(internal=results.internal)
    # make upsets
    if results.library == 'WGS':
        p = gridplot([[results.p_small_upset],
                      [results.p_large_upset],
                      [results.p_sv_upset]],
                 sizing_mode=sizing_mode)
        all_upset = Plot_bokeh(p=p, name='upset_all',
                               dir=results.out_dir,
                               title='All Upset Plots')
        log.info('PLOTTING: individual views')
        p = gridplot([[results.p_translocation],
                      [results.p_head_to_head],
                      [results.p_tandem_dup],
                      [results.p_deletion]],
                     sizing_mode=sizing_mode)
        sv_position = Plot_bokeh(p, name='sv_position',
                                 dir=results.out_dir)
    else:
        p = gridplot([[results.p_small_upset],
                      [results.p_large_upset]],
                 sizing_mode=sizing_mode)
        all_upset = Plot_bokeh(p=p, name='upset_all',
                              dir=results.out_dir,
                              title='All Upset Plots')
    log.info('PLOTTING: CNV tables') # fixed size
    cnv_amp_table = Plot_bokeh(gridplot([[results.p_cnv_amp_table],
                                         [results.p_cnv_amp_button]],
                                        sizing_mode="stretch_width"),
                               name='cnv_amp_table',
                               dir=results.out_dir)
    cnv_del_table = Plot_bokeh(gridplot([[results.p_cnv_del_table],
                                         [results.p_cnv_del_button]],
                                        sizing_mode="stretch_width"),
                               name='cnv_del_table',
                               dir=results.out_dir)
    log.info('PLOTTING: SNV INDEL tables') # fixed size
    high_cgc_table = Plot_bokeh(gridplot([[results.p_high_cgc_table],
                                          [results.p_high_cgc_button]],
                                        sizing_mode="stretch_width"),
                               name='high_cgc_table',
                               dir=results.out_dir)
    mod_cgc_table = Plot_bokeh(gridplot([[results.p_mod_cgc_table],
                                         [results.p_mod_cgc_button]],
                                        sizing_mode="stretch_width"),
                               name='mod_cgc_table',
                               dir=results.out_dir)
    log.info('PLOTTING: BAF het SNV tables') # fixed size
    high_cgc_baf_table = Plot_bokeh(gridplot([[results.p_high_cgc_baf_table],
                                          [results.p_high_cgc_baf_button]],
                                        sizing_mode="stretch_width"),
                               name='high_cgc_baf_table',
                               dir=results.out_dir)
    mod_cgc_baf_table = Plot_bokeh(gridplot([[results.p_mod_cgc_baf_table],
                                         [results.p_mod_cgc_baf_button]],
                                        sizing_mode="stretch_width"),
                               name='mod_cgc_baf_table',
                               dir=results.out_dir)
    mut_sigs = Plot_bokeh(gridplot([[results.mut_sigs]],
                                   sizing_mode=sizing_mode),
                          name='mut_profile',
                          dir=results.out_dir)
    mut_sigs_table = Plot_bokeh(gridplot([[results.signatures_table],
                                        [results.mut_sigs_button]]),
                          name='mut_table',
                          dir=results.out_dir)
    hla_table = Plot_bokeh(gridplot([[results.hla_table],
                                     [results.hla_button]]),
                    name='hla_table',
                    dir=results.out_dir)
    mantis_table = Plot_bokeh(gridplot([[results.mantis_table]]),
                           name='mantis_table',
                           dir=results.out_dir)
    if results.severe: # fixed size
        severe_table = Plot_bokeh(gridplot([[results.p_severe_table]]),
                                  name='severe_table',
                                  dir=results.out_dir)
    log.info('PLOTTING: Appendix version tables')
    #gridplot to add resource table as well
    version_table = Plot_bokeh(gridplot([[results.tool_version_table,results.resource_version_table]]),
                                name='version_table',
                                dir=results.out_dir)
    # BAF
    if not results.tumor_only:
        if results.internal:
            p = gridplot([[results.baf_widgetbox],
                          [results.p_baf]],
                         sizing_mode=sizing_mode)
        else:
            p = gridplot([[results.p_baf]],
                         sizing_mode=sizing_mode)
        baf_position = Plot_bokeh(p, name='baf_position',
                                dir=results.out_dir)
    # Distance to last
    p = gridplot([[results.p_dist]])
    snv_density = Plot_bokeh(p, name='snv_density',
                            dir=results.out_dir)
    if results.internal:
        p = gridplot([[results.p_widgetbox],
                      [results.p_vaf]],
                     sizing_mode=sizing_mode)
    else:
        p = gridplot([[results.p_vaf]],
                     sizing_mode=sizing_mode)
    # Var by position
    vaf_position = Plot_bokeh(p, name='vaf_position',
                             dir=results.out_dir)
    p2 = gridplot([[results.p_vafs_by_tool]],
                  sizing_mode=sizing_mode)
    caller_agreement = Plot_bokeh(p2, name='caller_agreement',
                                  dir=results.out_dir)
    evidence_in_normal = Plot_bokeh(results.vaf_vaf_plots, name='evidence_in_normal',
                                    dir=results.out_dir)
    evidence_in_normal_pass = Plot_bokeh(results.vaf_vaf_plots_pass,
                                         name='evidence_in_normal_high',
                                         dir=results.out_dir)
    # CNV
    cnv = Plot_bokeh(gridplot([[results.cnv]],
                              sizing_mode=sizing_mode),
                      name='cnv',
                      dir=results.out_dir)
    with open(results.out_md, 'w') as report:
        basic_info = ''.join(['\n\n<b>Tumor :</b> ' + results.tumor +
                              '\n<b>Normal :</b> ' + results.normal +
                              '\n\n<b>Project :</b> ' + results.project_name])
#        basic_info = ''.join(['\n\nSample\n: ' + results.sample_id +
#                      '\n\nProject\n: ' + results.project_name +
#                      '\n\nReference\n: ' + results.VEP_version +
#                      '\n\nLibrary\n: ' + results.library])
#        basic_info_cont = ''.join(['\n\nPlatform\n: ' + results.platform +
#                                 '\n\nAnalyst\n: ' + results.analyst +
#                                 '\n\nPipeline\n: NYGC Somatic Pipeline v' + results.pipeline_version + '\n\n'])
        logo = '<img src="NY-Genome-Logo.jpg" class="center">' + ('\n' * 4)
        section_content = ''.join([logo, basic_info])

#                                       \n\nSample\n: ' + results.sample_id +
#                '\n\nProject\n: ' + results.project_name +
#                '\n\nReference\n: ' + results.VEP_version +
#                '\n\nLibrary\n: ' + results.library +
#                '\n\nPlatform\n: ' + results.platform +
#                '\n\nAnalyst\n: ' + results.analyst +
#                '\n\nPipeline\n: NYGC Somatic Pipeline v' + results.pipeline_version + '\n\n'])
        if results.internal:
            header_file = results.header_supplemental_file
        else:
            header_file = results.header_file
        md_content = Md(report=report,
                        header_file=header_file,
                        header='NYGC Somatic Report ' + results.sample_id,
                        section_header='Overview',
                        section_content=section_content,
                        figures = None)
        #  =======================
        #  Section (try 1 newline) try this next   ~
        #  =======================

        if results.library == 'WGS':
            section_content = '\n\nNYGC rejected\n: Variants that were called by at least one caller but rejected in one of the NYGC filtering steps.\n\nAll somatic\n:All PASS-filtered calls by the NYGC pipeline.\n\nHigh Confidence\n:\n\n* SNVS/Indels: "All Somatic" calls that were called by two or more tools or called by one caller and validated by Lancet validation calls or Manta SV calls\n\n* SVs:  "All Somatic" calls called by two or more callers, or called by Manta or Lumpy with either additional support from nearby CNV changepoint or split-read support from SplazerS\n\nCancerGeneCensus(CGC)\n: indicates a variant is High Confidence and is on a gene listed in the CancerGeneCensus. Variant may be anywhere in the gene (e.g. coding or intronic regions). Must also be Tier 1 and a variant with HIGH or MODERATE impact.\n\n* NOTE: Report excludes variants <500bp for SVs.\n\n'

        else:
            section_content = '\n\nNYGC rejected\n: Variants that were called by at least one caller but rejected in one of the NYGC filtering steps.\n\nAll somatic\n: All PASS-filtered calls by the NYGC pipeline.\n\nLow Confidence\n: All Somatic calls that were only called by one caller.\n\nHigh Confidence\n: All Somatic calls that were called by two or more callers.\n\nCancerGeneCensus(CGC)\n: High Confidence variants that overlap genes listed in the Tier 1 Cancer Gene Census list from COSMIC.\n\n'
        md_content.update_doc(section_header='Key terms',
                              section_content=section_content,
                              figures=None)
        #  =======================
        #  Section
        #  =======================
        section_content = '''Upset plots showing agreement between callers.\n\n'''
        section_footer =''
        if results.library == 'WGS':
            section_footer = '\n\n* NOTE: Lancet is only run on exonic regions, and also in validation mode to confirm variants called by 1 caller.\n\n'
        md_content.update_doc(section_header='Caller agreement',
                              section_content=section_content,
                              section_footer=section_footer,
                              figures=[(all_upset.script, all_upset.div)])
        #  =======================
        #  Section
        #  =======================
        section_content = 'Variant allele frequency distribution of High Confidence SNVs'
        md_content.update_doc(section_header='VAF distribution',
                              section_content=section_content,
                              figures=[(caller_agreement.script, caller_agreement.div)])
        if results.internal:
            #  =======================
            #  Section
            #  =======================
            section_content = 'Evidence of tumor call in normal sample. Diagram shows all passing SNV calls. Calls in genes listed in the CancerGeneCensus and/or calls classified as severe are shown if they are SNV calls made by the current tool...'
            md_content.update_doc(section_header='Evidence in Normal',
                                  section_content=section_content,
                                  figures=[(evidence_in_normal.script, evidence_in_normal.div)])
        #  =======================
        #  Main linked Section
        #  =======================
        if results.library == 'WGS':
            section_content = '''\n\n<b>SV:</b> High Confidence SV calls\n\n<b>CNV:</b> Amplification: log2 > 0.2. Deletion: log2 < -0.235.\n\n<b>BAF</b>: B-Allele Frequency\n\n<b>VAF:</b> Variant allele frequency of High Confidence SNVs.\n\n<b>Intermutation distance:</b> Distance between all High Confidence SNV calls\n\n'''
        else:
            section_content = '''\n\n<b>CNV:</b> Amplification: log2 > 0.2. Deletion: log2 < -0.235.\n\n<b>BAF:</b> B-Allele Frequency\n\n<b>VAF:</b> Variant allele frequency of High Confidence SNVs.\n\n<b>Intermutation distance:</b> Distance between all High Confidence SNV calls\n\n'''
        md_content.update_doc(section_header='Variants Profile',
                              section_content=section_content,
                              figures=[(variants_all_plots.script, variants_all_plots.div)])
        if results.library == 'WGS':
            #  =======================
            #  Circos diagram
            #  =======================
            section_content = '''Large and small variants by position.\n\nSV\n: Plot shows all High Confidence SV calls\n\nCNV\n: Amplification is with a log2 FC greater than 0.2. A deletion is any call with a log2 FC less than -0.235. Amplifications and deletions that are > 4 and < -4 are plotted on the top or bottom of the y-axis.\n\nBAFs\n: B-Allele Frequency (BAF) from germline variants. Includes HIGH or MODERATE impact heterozygous SNVs in Tier 1 Cancer Census Genes. Calls with AF < 1% in 1000G and gnomAD were excluded.\n\nVAFs\n: Variant allele frequency (VAF) for High Confidence SNVs and CGC calls\n\nDistance between SNVs\n: Distance to previous variant. Plot shows all High Confidence SNV calls\n\n'''
            md_content.update_doc(section_header='Circos plot',
                                  section_content=section_content,
                                  figures=[(results.circos_script, results.circos_div)],
                                  plotly=True)
        #  =======================
        #  HIGH CGC Tables
        #  =======================
        section_content = '''HIGH impact High Confidence SNVs/INDELs in Tier 1 Cancer Census Genes. The variant is assumed to have high (disruptive) impact in the protein, probably causing protein truncation, loss of function or triggering nonsense mediated decay.\n'''
        md_content.update_doc(section_header='Somatic: HIGH SNVs/INDELs',
                                      section_content=section_content,
                                      figures=[(high_cgc_table.script, high_cgc_table.div)])
        #  =======================
        #  MODERATE CGC Tables
        #  =======================
        section_content = '''MODERATE impact heterozygous SNVs in Tier 1 Cancer Census Genes. Calls with AF < 1% in 1000G and gnomAD were excluded. MODERATE variants are non-disruptive variants that might change protein effectiveness.\n'''
        md_content.update_doc(section_header='Somatic: MODERATE SNVs/INDELs',
                                    section_content=section_content,
                                    figures=[(mod_cgc_table.script, mod_cgc_table.div)])
        #  =======================
        #  BAF: HIGH CGC Tables
        #  =======================
        section_content = '''HIGH impact heterozygous SNVs in Tier 1 Cancer Census Genes. Calls with AF < 1% in 1000G and gnomAD were excluded. The variant is assumed to have high (disruptive) impact in the protein, probably causing protein truncation, loss of function or triggering nonsense mediated decay.\n'''
        md_content.update_doc(section_header='Germline: HIGH het SNVs',
                                      section_content=section_content,
                                      figures=[(high_cgc_baf_table.script, high_cgc_baf_table.div)])
        #  =======================
        #  BAF: MODERATE CGC Tables
        #  =======================
        section_content = '''MODERATE impact High Confidence SNVs/INDELs in Tier 1 Cancer Census Genes. MODERATE variants are non-disruptive variants that might change protein effectiveness.\n'''
        md_content.update_doc(section_header='Germline: MODERATE het SNVs',
                                    section_content=section_content,
                                    figures=[(mod_cgc_baf_table.script, mod_cgc_baf_table.div)])
        #  =======================
        #  AMP CGC Tables
        #  =======================
        section_content = '''Tier 1 and Tier 2 genes from CNV amplifications overlapping at least one Tier 1 Cancer Census Genes.\n'''
        md_content.update_doc(section_header='Amplifications',
                              section_content=section_content,
                              figures=[(cnv_amp_table.script, cnv_amp_table.div)])
        #  =======================
        #  DEL CGC Tables
        #  =======================
        section_content = '''Tier 1 and Tier 2 genes from CNV deletions overlapping at least one Tier 1 Cancer Census Genes.\n'''
        md_content.update_doc(section_header='Deletions',
                            section_content=section_content,
                            figures=[(cnv_del_table.script, cnv_del_table.div)])
        #  =======================
        #  Severe Tables
        #  =======================
        if results.severe:
            section_content = '''Variants or variants in genes annotated as potentially
                significant in cancer.\n'''
            md_content.update_doc(section_header='Relevant annotations table',
                                  section_content=section_content,
                                  figures=[(severe_table.script, severe_table.div)])
#        #  =======================
        #  HLA predictions
        #  =======================
        section_content = '''HLA allele predictions with 2 field allele designation [HLA nomenclature](http://hla.alleles.org/nomenclature/naming.html) on MHC class I genes from OptiType run on normal sample\n'''
        md_content.update_doc(section_header='HLA-typing',
                              section_content=section_content,
                              figures=[(hla_table.script, hla_table.div)])
        #  =======================
        #  Mantis
        #  =======================
        section_content = '''MSI status derived using Step-Wise Difference metrics from MANTIS.\n'''
        md_content.update_doc(section_header='MSI status',
                            section_content=section_content,
                            figures=[(mantis_table.script, mantis_table.div)])
        #  =======================
        #  Mutational Signatures
        #  =======================
        section_content = '''Mutational profile and [COSMIC signatures v2](https://cancer.sanger.ac.uk/cosmic/signatures_v2) for the tumor sample as determined by deconstructSigs.\n'''
        md_content.update_doc(section_header='Mutational profile',
                              section_content=section_content,
                              figures=[(mut_sigs.script, mut_sigs.div),(mut_sigs_table.script, mut_sigs_table.div)])
        #  =======================
#        #  Mutational Signatures
#        #  =======================
#        section_content = '''Mutational profiles from COSMIC for the tumor sample. Below are the Tumor mutational profile, the reconstructed profile and the SSE between the two as esitmated by deconstructSigs. The profiles are calculated from the High Confidence SNVs/INDELs. The profiles are shown as a fraction of the total calls\n'''
#        md_content.update_doc(section_header='Mutational Signatures contribution',
#                             section_content=section_content,
#                             figures=[(mut_sigs_table.script, mut_sigs_table.div)])
        
        if appendix:
            log.info('PLOTTING: make report supplemental')
    #        out_md = results.out_dir + results.report_supplemental_name
            section_content = '''The output below is from the [NYGC](https://www.nygenome.org) somatic pipeline workflow. The pipeline relies on [BWA-MEM](https://arxiv.org/abs/1303.3997) when aligning to the GRCh38 genome. Several callers are run on the resulting alignments.
        
                '''
            md_content = Md(report=report,
                            header='NYGC Annotated Somatic Supplemental Report',
                            section_header='Overview',
                            section_content=section_content,
                            figures = None)
            #  =======================
            #  Section
            #  =======================
            section_content = 'Joined plots shared x-axis. Calls in genes listed in the CancerGeneCensus and/or calls classified as severe are shown if they are SNV or MNV calls made by the current tool. These CGC and severe calls are shown even if not in the HighConfidence or PASS categories...\n\n'
            md_content = Md(report=report,
                            header=None,
    #                        default='hide',
                            section_header='Appendix A: Joined plots',
                            section_content=section_content,
                            figures=[variants_all_plots.html_file])
            #  =======================
            #  Section
            #  =======================   
            #section_content = ''.join(['\n\n<b>VEP version: </b>' + results.metadata['VEP'] + '\n\n<b>COSMIC version: </b>' + results.metadata['COSMIC']])
            section_content = '''Tool and resource versions for alignment, calling, and annotation'''
            md_content.update_doc(section_header='Appendix B: Version info',
                    section_content=section_content,
                    figures=[(version_table.script, version_table.div)])
            
        #  =======================
        #  Write file
        #  =======================
#        for line in md_content.write():
#            md_content.report.write(line)

