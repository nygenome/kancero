import os
import re
import plot
# basic viewing
from bokeh.layouts import gridplot
# export to html
from bokeh.plotting import output_file, save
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
                 doc_top=False,
                 header='NYGC Annotated Somatic Variant Report',
                 default='show',
                 section_header='Overview',
                 section_content='''CancerGeneCensus(CGC):  indicates a variant is on a tier 1 gene listed in the CancerGeneCensus. Variant may be anywhere in the gene (e.g. coding or intronic regions)
                     ''',
                 figures = None,
                 plotly=False,
                 format='html'):
        if doc_top:
            self.header = '%' + header + '\n'
#            self.header += '![NYGC]("/Users/jshelton/Desktop/bokeh_report/draft/NYGC_Logo.png")\n'
        else:
            self.header = ''
        self.report = report
        self.section_header = '\n# ' + section_header + '\n'
        self.section_content = section_content + '\n'
        if default == 'show':
            self.section_content = '\n<details open><summary>Hide</summary>\n' + self.section_content
        elif default == 'hide':
            self.section_content = '\n<details><summary>Show</summary>\n' + self.section_content
        if not figures:
            self.figures = []
        else:
            self.figures = figures
        if format == 'html':
            self.figure_lines = self.import_figure(plotly)
        self.figure_lines += ['\n</details>\n']
        for content in self.write():
            self.report.write(content)


    def import_figure(self, plotly=False):
        '''
            Read in figures.
        '''
        skip_lines = ['<html lang="en">',
                      '<!DOCTYPE html>', '</html>']
        deindent_lines = ['<script>', '<link>', '<div>', '</script>', '</link>', '</div>']
        start_pattern = re.compile(r'^(\s+)')
        lines = []
        for figure_file in self.figures:
            with open(figure_file) as fig:
                html = [line for line in fig]
                bad_lines = [line for x in skip_lines for line in html if x in line]
                indent_check_lines = [line for x in deindent_lines for line in html if x in line]
                starts = [re.match(start_pattern, indent_check_line) for indent_check_line in indent_check_lines]
                try:
                    deindent = max([len(start.group(1)) for start in starts if start])
                    deindent_pattern = re.compile(r'^\s{0,' + str(deindent) + '}')
                    for line in html:
                        if not line in bad_lines:
                            lines.append(re.sub(deindent_pattern, '', line))
                except ValueError:
                    # skip deindenting lines without and left whitespace
                    pass
        return lines


    def write(self):
        '''
            Write out MD file
        '''
        for section in [self.header, self.section_header, self.section_content]:
            yield section
        for line in self.figure_lines:
            yield line


class Plot_bokeh(object):
    
    
    def __init__(self, p, name, dir,
                 png_file=False, title=False,
                 plot_width=450, plot_height=450,
                 h=4.5, w=4.5, from_png=False):
        self.p = p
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
#        curdoc().add_root(static_plot)
        self.p = static_plot


def make_files(results, appendix=False):
    '''
        Print out plots made for report.
        Removed :
        severe\n: indicates the variant is High Confidence and has on or more of the following anotations\n\n* VariantEffectPredictor(VEP) predicts impact as "HIGH"\n\n* VEP annotates Clinical Significance as "pathogenic" or "likely_pathogenic"\n\n* SIFT prediction for the variant is "deleterious"\n\n* FATHMM SOMATIC annotation for the variant is "CANCER".\n\n
    '''
    legend = Plot_bokeh(results.p_legend, name='legend',
                        dir=results.out_dir)
#    if appendix:
    log.info('PLOTTING: appendix')
    if results.tumor_only:
        if results.library == 'WGS':
            if results.internal:
                p = gridplot([[results.link_p_translocation],
                              [results.link_p_head_to_head],
                              [results.link_p_tandem_dup],
                              [results.link_p_deletion],
                              [results.link_cnv],
                              [results.link_p_widgetbox],
                              [results.link_p_vaf],
                              [results.link_p_dist]])
            else:
                p = gridplot([[results.link_p_translocation],
                              [results.link_p_head_to_head],
                              [results.link_p_tandem_dup],
                              [results.link_p_deletion],
                              [results.link_cnv],
                              [results.link_p_vaf],
                              [results.link_p_dist]])
        else:
            if results.internal:
                p = gridplot([[results.link_cnv],
                              [results.link_p_widgetbox],
                              [results.link_p_vaf],
                              [results.link_p_dist]])
            else:
                p = gridplot([[results.link_cnv],
                              [results.link_p_vaf],
                              [results.link_p_dist]])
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
                              [results.link_p_dist]])
            else:
                p = gridplot([[results.link_p_translocation],
                              [results.link_p_head_to_head],
                              [results.link_p_tandem_dup],
                              [results.link_p_deletion],
                              [results.link_cnv],
                              [results.link_p_baf],
                              [results.link_p_vaf],
                              [results.link_p_dist]])
        else:
            if results.internal:
                p = gridplot([[results.link_cnv],
                              [results.link_baf_widgetbox],
                              [results.link_p_baf],
                              [results.link_p_widgetbox],
                              [results.link_p_vaf],
                              [results.link_p_dist]])
            else:
                p = gridplot([[results.link_cnv],
                              [results.link_p_baf],
                              [results.link_p_vaf],
                              [results.link_p_dist]])
    variants_all_plots = Plot_bokeh(p, name='variants_all_plots',
                                  dir=results.out_dir)
    results.plot_vaf_baf(linked=False, internal=True)
    results.plot_cnv(linked=False)
    if results.library == 'WGS':
        results.plot_fusions(linked=False)
    results.plot_p_dist(linked=False)
    results.plot_vafs_by_tool(internal=results.internal)
    results.plot_vaf_vaf_plots(internal=results.internal)
#    else:
    p = gridplot([[results.p_small_upset, results.p_upset_small_table]])
    small_upset = Plot_bokeh(p=p, name='upset_small_var',
                             dir=results.out_dir,
                             title='SNV and MNV upset plot')
    p = gridplot([[results.p_large_upset, results.p_upset_large_table]])
    large_upset = Plot_bokeh(p=p, name='upset_large_var',
                          dir=results.out_dir,
                          title='INDEL and COMPLEX variant upset plot')
    if results.library == 'WGS':
        p = gridplot([[results.p_sv_upset, results.p_upset_sv_table]])
        sv_upset = Plot_bokeh(p=p, name='upset_sv_var',
                              dir=results.out_dir,
                              title='SV upset plot')
        log.info('PLOTTING: individual views')
        p = gridplot([[results.p_translocation],
                      [results.p_head_to_head],
                      [results.p_tandem_dup],
                      [results.p_deletion]])
        sv_position = Plot_bokeh(p, name='sv_position',
                                 dir=results.out_dir)
    else:
        log.info('PLOTTING: individual views')
    cgc_table = Plot_bokeh(results.p_cgc_table, name='cgc_table',
                           dir=results.out_dir)
    if results.severe:
        severe_table = Plot_bokeh(results.p_severe_table, name='severe_table',
                                  dir=results.out_dir)
    p = gridplot([[results.cnv]])
    cnv_position = Plot_bokeh(p, name='cnv_position',
                            dir=results.out_dir)
    if not results.tumor_only:
        if results.internal:
            p = gridplot([[results.baf_widgetbox],
                          [results.p_baf]])
        else:
            p = gridplot([[results.p_baf]])
        baf_position = Plot_bokeh(p, name='baf_position',
                                dir=results.out_dir)
    p = gridplot([[results.p_dist]])
    snv_density = Plot_bokeh(p, name='snv_density',
                            dir=results.out_dir)
    if results.internal:
        p = gridplot([[results.p_widgetbox],
                      [results.p_vaf]])
    else:
        p = gridplot([[results.p_vaf]])
    vaf_position = Plot_bokeh(p, name='vaf_position',
                             dir=results.out_dir)
    p2 = gridplot([[results.p_vafs_by_tool]])
    caller_agreement = Plot_bokeh(p2, name='caller_agreement',
                                  dir=results.out_dir)
    evidence_in_normal = Plot_bokeh(results.vaf_vaf_plots, name='evidence_in_normal',
                                    dir=results.out_dir)
    evidence_in_normal_pass = Plot_bokeh(results.vaf_vaf_plots_pass,
                                         name='evidence_in_normal_high',
                                         dir=results.out_dir)
    cnv = Plot_bokeh(results.cnv,
                  name='cnv',
                  dir=results.out_dir)
    if not appendix:
        log.info('PLOTTING: make report')
        out_md = results.out_dir + results.report_name
        with open(results.out_md, 'w') as report:
            section_content = 'The output below is from the [NYGC](https://www.nygenome.org) somatic pipeline workflow. The pipeline relies on [BWA-MEM](https://arxiv.org/abs/1303.3997) when aligning to the GRCh38 genome. Several callers are run on the resulting alignments.\n\nReport details\n\nAnalyst\n: ' + results.analyst + '\n\nProject\n: ' + results.project_name + '\n\nSample\n: ' + results.sample_id + '\n\nLibrary\n: ' + results.library + '\n\n'
            md_content = Md(report=report,
                            doc_top=True,
                            header='NYGC Annotated Somatic Variant Report',
                            section_header='Overview',
                            section_content=section_content,
                            figures = None)
            #  =======================
            #  Section (try 1 newline) try this next   ~
            #  =======================
            section_content = 'Report definitions\n\nAll somatic\n: variants that were not filtered by any caller or filtered because they overlap NYGC "Panel of Normal" sites or because they are common germline variants (filters=PASS)\n\nHigh Confidence\n: "All somatic" calls that are called by two or more tools or called by one caller and one or more supporting caller\n\nCancerGeneCensus(CGC)\n: indicates a variant is High Confidence and is on a gene listed in the CancerGeneCensus. Variant may be anywhere in the gene (e.g. coding or intronic regions). Must also be Tier 1 and a variant with HIGH or MODERATE impact.\n\n'
            md_content = Md(report=report,
                            doc_top=False,
                            header=None,
                            section_header='Report key',
                            section_content=section_content,
                            figures=[legend.html_file])
            #  =======================
            #  Section
            #  =======================
            section_content = '''Agreement between callers in Upset plot. Plot shows all SNV and MNV calls from Mutect2, Strelka2 and Lancet. In the top barplot, High Confidence calls are shown in dark blue and AllSomatic calls are shown in medium blue. Also in the top barplot, NYGC-filtered calls are shown in light blue. <b>Note that Lancet is only run in the exonic regions of the genome. Lancet is also run to confirm non-exonic variants that were only called by one caller.</b>\n\n'''
            md_content = Md(report=report,
                            doc_top=False,
                            header=None,
                            section_header='Caller agreement: SNVs, MNVs',
                            section_content=section_content,
                            figures=[small_upset.html_file])
            #  =======================
            #  Section
            #  =======================
            section_content = '''Agreement between callers in Upset plot. Plot shows all INDELs and COMPLEX called by Mutect2, Svaba, Strelka2 and Lancet. In the top barplot, High Confidence calls are shown in dark blue and AllSomatic calls are shown in medium blue. Also in the top barplot, NYGC-filtered calls are shown in light blue. <b>Note that Lancet is only run in the exonic regions of the genome. Lancet is also run to confirm non-exonic variants that were only called by one caller.</b>\n\n'''
            md_content = Md(report=report,
                            doc_top=False,
                            header=None,
                            section_header='Caller agreement: INDELs and COMPLEX',
                            section_content=section_content,
                            figures=[large_upset.html_file])
            #  =======================
            #  Section
            #  =======================
            if results.library == 'WGS':
                section_content = '''Agreement between callers in Upset plot. In the top barplot, High Confidence calls are shown in dark blue and AllSomatic calls are shown in medium blue. Also in the top barplot, NYGC-filtered calls are shown in light blue. Plot shows all SVs called by  Manta, Svaba, Lumpy.\n\n'''
                md_content = Md(report=report,
                                doc_top=False,
                                header=None,
                                section_header='Caller agreement: SVs',
                                section_content=section_content,
                                figures=[sv_upset.html_file])
            #  =======================
            #  Section
            #  =======================
            section_content = 'Agreement between callers. Diagram shows all High Confidence SNV calls. High Confidence calls are shown in dark blue. All Somatic calls are shown in medium blue.'
            md_content = Md(report=report,
                            doc_top=False,
                            header=None,
                            section_header='Caller VAF',
                            section_content=section_content,
                            figures=[caller_agreement.html_file])
            if results.internal:
                #  =======================
                #  Section
                #  =======================
                section_content = 'Evidence of tumor call in normal sample. Diagram shows all passing SNV calls. Calls in genes listed in the CancerGeneCensus and/or calls classified as severe are shown if they are SNV calls made by the current tool...'
                md_content = Md(report=report,
                                doc_top=False,
                                header=None,
                                section_header='Evidence in Normal',
                                section_content=section_content,
                                figures=[evidence_in_normal.html_file])
            #  =======================
            #  CGC Tables
            #  =======================
            section_content = '''CancerGeneCensus Tier 1 high confidence calls with HIGH or MODERATE impact.\n'''
            md_content = Md(report=report,
                            doc_top=False,
                            header=None,
                            section_header='CancerGeneCensus table',
                            section_content=section_content,
                            figures=[cgc_table.html_file])
            #  =======================
            #  Severe Tables
            #  =======================
            if results.severe:
                section_content = '''Variants or variants in genes annotated as potentially
                    significant in cancer.\n'''
                md_content = Md(report=report,
                                doc_top=False,
                                header=None,
                                section_header='Relevant annotations table',
                                section_content=section_content,
                                figures=[severe_table.html_file])
#            #  =======================
#            #  Main linked Section
#            #  =======================
            section_content = '''Large and small variants by position.\n\nSV\n: Plot shows all High Confidence SV calls\n\nCNV\n: Amplification is with a log2 FC greater than 0.2. A deletion is any call with a log2 FC less than -0.235. Amplifications and deletions that are > 4 and < -4 are plotted on the top or bottom of the y-axis.\n\nBAFs\n: B-Allele Frequency (BAF) plot\n\nVAFs\n: Variant allele frequency (VAF) for High Confidence SNVs and CGC calls\n\nDistance between SNVs\n: Distance to previous variant. Plot shows all High Confidence SNV calls\n\n'''
            md_content = Md(report=report,
                            doc_top=False,
                            header=None,
                            section_header='Variants by position',
                            section_content=section_content,
                            figures=[variants_all_plots.html_file])
#            #  =======================
#            #  Circos diagram
#            #  =======================
#            section_content = '''Large and small variants by position.\n\nSV\n: Plot shows all High Confidence SV calls\n\nCNV\n: Amplification is with a log2 FC greater than 0.2. A deletion is any call with a log2 FC less than -0.235. Amplifications and deletions that are > 4 and < -4 are plotted on the top or bottom of the y-axis.\n\nBAFs\n: B-Allele Frequency (BAF) plot\n\nVAFs\n: Variant allele frequency (VAF) for High Confidence SNVs and CGC calls\n\nDistance between SNVs\n: Distance to previous variant. Plot shows all High Confidence SNV calls\n\n'''
#            md_content = Md(report=report,
#                            doc_top=False,
#                            header=None,
#                            plotly=True,
#                            section_header='Circos plot',
#                            section_content=section_content,
#                            figures=[results.circos_plot])

    else:
        log.info('PLOTTING: make report supplemental')
#        out_md = results.out_dir + results.report_supplemental_name
        with open(results.out_md, 'w') as report:
            section_content = '''The output below is from the [NYGC](https://www.nygenome.org) somatic pipeline workflow. The pipeline relies on [BWA-MEM](https://arxiv.org/abs/1303.3997) when aligning to the GRCh38 genome. Several callers are run on the resulting alignments.
        
                '''
            md_content = Md(report=report,
                            doc_top=True,
                            header='NYGC Annotated Somatic Supplemental Report',
                            section_header='Overview',
                            section_content=section_content,
                            figures = None)
            #  =======================
            #  Section
            #  =======================
            section_content = 'Joined plots shared x-axis. Calls in genes listed in the CancerGeneCensus and/or calls classified as severe are shown if they are SNV or MNV calls made by the current tool. These CGC and severe calls are shown even if not in the HighConfidence or PASS categories...\n\n'
            md_content = Md(report=report,
                            doc_top=False,
                            header=None,
    #                        default='hide',
                            section_header='Appendix A: Joined plots',
                            section_content=section_content,
                            figures=[variants_all_plots.html_file])
            #  =======================
            #  Section
            #  =======================
            section_content = 'Caller and annotation versions...\n\n'
            md_content = Md(report=report,
                            doc_top=False,
                            header=None,
                            #                        default='hide',
                            section_header='Appendix B: version info',
                            section_content=section_content,
                            figures=[])

