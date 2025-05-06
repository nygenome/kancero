# coding: utf-8
import logging as log
import numpy as np
from math import pi
import pandas as pd
# basic viewing
from bokeh.plotting import figure, show
from bokeh.layouts import gridplot
# tools and view
from bokeh.models import ColumnDataSource, FixedTicker, PrintfTickFormatter, HoverTool, BoxZoomTool, ResetTool, TapTool, FuncTickFormatter
from bokeh.models.widgets import Button

from bokeh.models import CDSView, BooleanFilter
# color
from bokeh.palettes import Spectral6, Spectral7, Set2
from bokeh.transform import factor_cmap
# lines for annotation
from bokeh.models import Span
# export to html
from bokeh.resources import CDN
from bokeh.embed import file_html
# density plots
from numpy import linspace
from scipy.stats.kde import gaussian_kde
# vaf plots
from bokeh.transform import jitter
# fusion plots
from bokeh.models.glyphs import Ellipse
# VAF and joint call plots
from scipy.stats import gaussian_kde
from bokeh.models import LinearAxis, Range1d, DataRange1d
from bokeh.models import Band
from bokeh.models import Legend
# venn
#from matplotlib_venn import venn2, venn2_circles , venn3_circles, venn3
import matplotlib.pyplot as plt
import seaborn as sns
# upset
from matplotlib import pyplot
import itertools
# sliders
from bokeh.layouts import column, row
from bokeh.layouts import row, widgetbox
from bokeh.models import CustomJS, Slider
# tables
from bokeh.models.widgets import (DataTable, TableColumn,
                                  StringFormatter, NumberFormatter, HTMLTemplateFormatter,
                                  StringEditor, IntEditor, NumberEditor, SelectEditor)
from bokeh.layouts import Spacer
from scipy.interpolate import make_interp_spline, BSpline






#  =======================
#  Colors
#  =======================

class Colors(object):
    '''
        Track colors for a given type of variant or tool.
#    '''
    def __init__(self):
        self.amplification = '#f75f5f' # '#ff0000' # '#C06C84'
        self.high_amplification = '#aa1b1b' #'#8b0000' # '#6C5B7B'
        self.deletion = '#6e93e6' # '#147EFB' # '#4DBBD5'
        self.deep_deletion = '#31487b' #'#0000FF'  # '#3C5488'
        self.inversion = '#2b2d1f' # black
        self.mnv_mutation = '#39FF14'
        self.mutation = '#458B00' # mint #39FF14 # (neon)
        self.germline = '#0080ff'
        self.overall = '#0080ff' # bright blue
        self.high_overall = 'rgba(0,128,255,1)'
        self.low_overall = 'rgba(0,128,255,0.5)'
        self.circos_bg = '#DCDCDC' # grey
        self.msi = '#39FF14' # (neon) https://www.google.com/search?q=hex+colors+palettes&tbm=isch&source=univ&sa=X&ved=2ahUKEwiNp-jrrvrgAhWDY98KHciaBHsQsAR6BAgDEAE&biw=818&bih=753#imgrc=e7Sj--EtDeU1hM:
        self.non_msi = '#6B8E23' # olive drab
        self.msi_unknown = 'grey' # olive drab
#        self.cancer_gene_census = '#00ffff' # teal
#        self.cancer_gene_census = 'black' # teal
        self.cancer_gene_census = '#FF00FF' # neon magenta
        self.tool_colors = self.make_tool_colors(tools_list=[])
        self.severe = '#39FF14' # neon green
        self.substitution_colors = {'C>A' : 'blue',
                                    'C>G' : 'black',
                                    'C>T' : 'red',
                                    'T>A' : 'grey',
                                    'T>C' : '#33FF33',
                                    'T>G' : '#F6BCBA'
                                    }
        self.substitutions = ['C>A', 'C>G', 'C>T',
                              'T>A', 'T>C', 'T>G']
        self.mutsig_colors = ["#999999", "#E69F00", "#56B4E9",
                                "#009E73", "#F0E442", "#0072B2"]
        self.mutsig_dict = dict(zip(self.substitutions, self.mutsig_colors))
        self.tumor = 'rgb(102,194,165)'
        self.normal = 'rgb(253,174,97)'

    
    def make_tool_colors(self, tools_list):
        '''
            Get colors for all tools.
        '''
#        possible_colors = Set2[6] * 8
        tool_colors = {'mutect2' : '#DF57BC',
                        'strelka2' : '#F59CA9',
                        'lancet' : '#F6828C',
                        'manta' : '#A03E99',
                        'strelka2_SNVs' : 'black',
                        'svaba' : '#371E30'}
#        tool_colors = {tool : possible_colors[i] for i, tool in enumerate(tools_list)}
        tool_colors['NA'] = 'black'
        return tool_colors


    def make_agree_colors(self, agree_types):
        '''
            Get colors for numbers of callers agreeing.
        '''
        try:
            extra_palette = Set2[len(agree_types) - 3]
        except KeyError:
            extra_palette = Set2[8]
        palette = ['#ffd92f', '#20b2aa', '#e78ac3'] + extra_palette
        self.agree_colors_palette = palette
        self.agree_colors = {agree_type : palette[i] for i, agree_type in enumerate(agree_types)}
        return self.agree_colors

    def make_circos_colors(self, chroms):
        chrom_colors = ['rgb(153,102,0)',
                        'rgb(102,102,0)',
                        'rgb(153,153,30)',
                        'rgb(204,0,0)',
                        'rgb(255,0,0)',
                        'rgb(255,0,204)',
                        'rgb(255,204,204)',
                        'rgb(255,153,0)',
                        'rgb(255,204,0)',
                        'rgb(255,255,0)',
                        'rgb(204,255,0)',
                        'rgb(0,255,0)',
                        'rgb(53,128,0)',
                        'rgb(0,0,204)',
                        'rgb(102,153,255)',
                        'rgb(153,204,255)',
                        'rgb(0,255,255)',
                        'rgb(204,255,255)',
                        'rgb(153,0,204)',
                        'rgb(204,51,255)',
                        'rgb(204,153,255)',
                        'rgb(102,102,102)',
                        'rgb(153,153,153)',
                        'rgb(153,153,153)',
                        'rgb(204,204,204)',
                        'rgb(204,204,204)',
                        'rgb(204,204,153)',
                        'rgb(204,204,153)',
                        'rgb(121,204,61)',
                        'rgb(255,255,255)']
        chrom_color_dict = dict(zip(chroms, chrom_colors))
        return chrom_color_dict

plot_colors = Colors()


def make_cov_density(density_data, chrom, x=400, color='red',
                     max_density=False, last=False, title=False):
    '''
        Make a panel in the coverage by chrom plots.
    '''
    if title:
        p = figure(x_range=(0, 2),
                   y_range=(0, max_density),
                   plot_width=600,
                   plot_height=70,
                   sizing_mode='scale_width',
                   title=title)
    else:
        p = figure(x_range=(0, 2),
                   y_range=(0, max_density),
                   plot_width=600,
                   plot_height=70,
                   sizing_mode='scale_width')
    source = ColumnDataSource(density_data)
    leg_i = p.line('normalized_coverage', 'density',
                   source=source,
                   line_width=1,
                   line_color=color)
    band = Band(base='normalized_coverage',
                lower='base', upper='density',
                        source=source, level='underlay',
                        fill_alpha=0.5, fill_color=color, line_width=0.5,
                        line_color='black')
    p.add_layout(band)
    TOOL_TIPS = [('Normalized coverage', '@normalized_coverage{1.11}')]
    hover = HoverTool(tooltips=TOOL_TIPS)
    p.add_tools(hover)
    p.yaxis.axis_label = chrom
    p.axis.minor_tick_line_color = None
    p.axis.major_tick_line_color = None
    p.axis.axis_line_color = None
    p.yaxis.major_label_text_font_size = '5pt'
    p.yaxis.major_label_orientation = 2 * np.pi
    if last:
        p.xaxis.major_label_text_font_size = '5pt'
        p.xaxis.axis_label = 'Normalized coverage'
    else:
        p.xaxis.major_label_text_font_size = '0pt' # turn off x-axis tick labels
    p.ygrid.grid_line_color = None
    p.xgrid.grid_line_color = None
    p.yaxis.axis_label_text_font_size = "12pt"
    p.toolbar.logo = None
    return p


def get_density(data, min_density=0, x=400):
    '''
        Make density values for plot.
        '''
    # convert to density
    density = gaussian_kde(data.normalized_coverage)
    xs = np.linspace(0, 2, x)
    # make density dataframe
    density_data = pd.DataFrame({'normalized_coverage' : xs, 'density' : density(xs)})
    density_data['base'] = min_density
    return density_data


def compile_density(data, chroms):
    '''
        Get per chrom density plots.
    '''
    density_datasets = {}
    max_density = 0
    data.rename(columns={'NORMALIZED_SIZE' : 'normalized_coverage', 'CHROM' : 'chrom'}, inplace=True)
    for chrom in chroms:
        data_chrom = data[(data.chrom == chrom)].copy()
        density_data = get_density(data=data_chrom,
                                    min_density=0,
                                    x=100)
        if max_density < max(density_data.density):
            max_density = max(density_data.density)
        density_datasets[chrom] = density_data
    return density_datasets, max_density


def plot_cov_by_chrom(density_datasets_n,density_datasets_t,
                      max_density_n, max_density_t, chroms):
    '''
        Make density plots of coverage by chromosome.
    '''
    chrom_plots = []
    chrom_color_dict = plot_colors.make_circos_colors(chroms)
    for chrom in chroms:
        last = False
        title = False
        if chrom == chroms[-1]:
            last = True
        elif chrom == chroms[0]:
            title = 'Normal'
        p_n = make_cov_density(density_datasets_n[chrom], chrom=chrom,
                               color=chrom_color_dict[chrom],
                               max_density=max_density_n,
                               last=last,
                               title=title)
        vline = Span(location=1, dimension='height', line_color='grey',
                    line_width=0.5, line_dash='dashed')
        p_n.renderers.extend([vline])
        if chrom == chroms[0]:
            title = 'Tumor'
        p_t = make_cov_density(density_datasets_t[chrom], chrom=chrom,
                               color=chrom_color_dict[chrom],
                               max_density=max_density_t,
                               last=last,
                               title=title)
        vline = Span(location=1, dimension='height', line_color='grey',
                     line_width=0.5, line_dash='dashed')
        p_n.renderers.extend([vline])
        chrom_plots.append([p_n, p_t])
    return gridplot(chrom_plots,
                    toolbar_options={'logo': None})


def plot_mutation(data, plot, sample, last=False):
    '''
        Add all contexts for each mutation.
        '''
    mutations = plot_colors.substitutions
    colors = plot_colors.mutsig_colors
    legend_items = []
    columns = list(data.columns)
    for num, i in enumerate(range(0, 81, 16)):
        sub_data = data[columns[i:(i + 16)]].copy()
        if last:
            leg_i = plot.vbar(x=list(sub_data.columns),
                         top=sub_data.loc[sample],
                         color=colors[num],
                         width=0.9)
            legend_items.append((mutations[num], [leg_i]))
        else:
            plot.vbar(x=list(sub_data.columns),
                     top=sub_data.loc[sample],
                     color=colors[num],
                     width=0.9)
    plot.yaxis.axis_label = "Fraction"
    if last:
        legend = Legend(items=legend_items,
                    location='center')
        plot.xaxis.axis_label = "Trinucleotide context"
        plot.xaxis.major_label_orientation = pi/2
        plot.xaxis.major_label_text_font_size = '3pt'
        plot.add_layout(legend, 'right')
        plot.legend.label_text_font_size = '5pt'
    else:
        plot.xaxis.major_label_text_font_size = '0pt'
        plot.xaxis.major_tick_line_color = None
        plot.xaxis.minor_tick_line_color = None
    plot.xgrid.grid_line_color = None
    plot.ygrid.grid_line_color = None
    return plot


def plot_sigs(sample, tri_nuc, reconstructed_data, mp_v_reconstructed_mp, sizing_mode="scale_both"):
    '''
    Plot mutational signatures
    '''
    p = figure(x_range=list(tri_nuc.columns),
               y_range=(0, tri_nuc.max(axis=1)[0] * 1.05),
               plot_height=200,
               plot_width=1200)
    p = plot_mutation(tri_nuc, p, sample=sample, last=True)
    p.toolbar.logo = None
    return p
#    p_recon = figure(x_range=list(reconstructed_data.columns),
#               y_range=(0, 0.25),
#               plot_height=200,
#               plot_width=600,
#               title="Reconstructed mutational profile")
#    p_recon = plot_mutation(reconstructed_data, p_recon,
#                            sample=sample, last=True)
#    return p_recon
#    p_err = figure(x_range=list(mp_v_reconstructed_mp.columns),
#                   y_range=(-0.2, 0.2),
#                   plot_height=200,
#                   plot_width=600,
#                   title="SSE between mutational profile and reconstructed mutational profile")
#    p_err = plot_mutation(mp_v_reconstructed_mp, p_err,
#                          sample=sample, last=True)
#    return gridplot([[p], [p_recon], [p_err]],
#                    sizing_mode=sizing_mode)


def make_report_legend(plot_colors=Colors()):
    '''
        Make legend for entire report.
    '''
    # figure_table = {'Category' : ['SNV', 'MNV', 'Deletion', 'Deep deletion',
    #                               'Amplification', 'High amplification',
    #                               'Cancer Gene Census', 'Severe'],
    #                 'Color' : [plot_colors.mutation, plot_colors.mnv_mutation,
    #                           plot_colors.deletion, plot_colors.deep_deletion,
    #                           plot_colors.amplification, plot_colors.high_amplification,
    #                           plot_colors.cancer_gene_census, plot_colors.severe]}
#    figure_table = {'Category' : ['SNV', 'MNV', 'Deletion',
#                                  'Amplification',
#                                  'Cancer Gene Census', 'Severe'],
#        'Color' : [plot_colors.mutation, plot_colors.mnv_mutation,
#                   plot_colors.deletion,
#                   plot_colors.amplification,
#                   plot_colors.cancer_gene_census, plot_colors.severe]}
    figure_table = {'Category' : ['SNV', 'MNV', 'Deletion',
                                  'Amplification',
                                  'Cancer Gene Census'],
                    'Color' : [plot_colors.mutation, plot_colors.mnv_mutation,
                              plot_colors.deletion,
                              plot_colors.amplification,
                              plot_colors.cancer_gene_census]}
    table_data = pd.DataFrame(figure_table)
    rows = 1 + 5
    columns = 2
    tops = []
    bottoms = []
    lefts = []
    rights = []
    colors=[]
    xs = []
    ys = []
    circ_colors = []
    bold_xs = []
    bold_ys = []
    texts = []
    bold_texts = []
    color_rows = (['white', '#F5F5F5'] * int(rows / 2))
#    color_rows = (['white', '#F5F5F5'] * int(rows / 2)) + ['white']
    # fill table
    for row in range(rows):
            upper_row = -row
            lower_row = -row - 1
            for col in range(columns):
                if row == 0 or col == 0:
                    if row == 0:
                        text = table_data.columns[col]
                    else:
                        text = table_data.iloc[row - 1, col]
                    if row == 0 or col == 0:
                        bold_texts.append(text)
                        bold_xs.append(col + 0.5)
                        bold_ys.append(upper_row - 0.5)
                else:
                    xs.append(col + 0.5)
                    ys.append(upper_row - 0.5)
                    circ_colors.append(table_data.iloc[row - 1, col])
                colors.append(color_rows[row])
                tops.append(upper_row)
                bottoms.append(lower_row)
                lefts.append(col)
                rights.append(col + 1)
    p = figure(x_range=(0, columns),
                   y_range=(-rows, 0),
                   plot_width=350,
                   tools=[],
                   plot_height=(50 * rows))
    p.quad(top=tops, bottom=bottoms, left=lefts,
           right=rights, color=colors)
    p.text(bold_xs, bold_ys, text=bold_texts,
               text_baseline="middle", text_color="#282828",
               text_align="center", text_font_style='bold')
    p.circle(xs, ys, color=circ_colors, size=30, alpha=0.9, line_alpha=0)
    p.yaxis.visible = False
    p.xaxis.visible = False
    p.toolbar_location = None
    p.toolbar.logo = None
    return p


def x_for_chroms(p, chroms, lengths, running_lengths, x_axis=True, full_x_axis=True):
    '''
        plot dividing by chromosome
    '''
    for pos in running_lengths:
        vline = Span(location=pos, dimension='height', line_color='grey',
                     line_width=0.5, line_dash='dashed')
        p.renderers.extend([vline])
    label_dict = {int(running_lengths[i] + (lengths[i]/2)) : chroms[i] for i in list(range(len(chroms)))}
    p.xaxis.ticker = FixedTicker(ticks=list(label_dict.keys()))
    p.xaxis.major_label_overrides = label_dict
    if x_axis:
        p.xaxis.major_label_orientation = 'horizontal'
    if full_x_axis:
        p.xaxis.axis_label = "Genomic position"
    p.grid.visible = False
    return p


#  =======================
#  Copy number results
#  =======================


def cumul_x_cn(x, chrom, running_lengths, chroms):
    """
    Get the position of the event along
    the chromosome arranged end-to-end
    in order.
    """
    earlier_bases = {str(chrom) : running_lengths[i] for i, chrom in enumerate(chroms)}
    return x + earlier_bases[chrom]


def get_x_cn(filename, chroms):
    """Get the copy number info for a given chromosome from a file. (NOT NEEDED?)"""
    # Rewritten for .bed files
    fields = ["chrom", "start", "end", "name", "CN"]
    df = pd.read_csv(filename,
                     sep = '\t',
                     names = fields)
    df['cumul_start'] = [cumul_x_cn(df.loc[idx, 'start'], df.loc[idx, 'chrom'], running_lengths=running_lengths, chroms=chroms) for idx in range(len(df))]
    x = df['cumul_start']
    depth = df['CN']
    return x, depth

#  =======================
#  Upset table creation
#  =======================


def get_col_widths(table_data):
    '''
        Get max row width per column
    '''
    col_widths = []
    for col in table_data.columns:
       col_widths.append(max([len(str(cell)) for cell in list(table_data[col].unique()) + list(table_data.columns)]) * 3)
    total = sum(col_widths)
    col_widths = [wid/float(total) for wid in col_widths]
    columns = np.append(np.cumsum(np.array(col_widths)), 0)
    columns = columns * (len(table_data.columns))
    col_mid = [col - (columns[i] - columns[i-1])/2.0 for i, col in enumerate(columns)]
    columns = np.insert(columns, 0, 0)
    return columns[:-1], col_mid[:-1]


def get_download_button(table_data,
                        label='Download',
                        sizing_mode='scale_width',
                        filename='data.csv',
                        count=4):
    '''
        Make a button to download table data.
    '''
    source = ColumnDataSource(table_data)
    button = Button(label=label, button_type="primary",
                    sizing_mode=sizing_mode, width=200,
                    height=30)
    javaScript = '''
        function table_to_csv(source) {
        const columns = Object.keys(source.data)
        const nrows = source.get_length()
        const lines = [columns.join(',')]
        
        for (let i = 0; i < nrows; i++) {
        let row = [];
        for (let j = 0; j < columns.length; j++) {
        const column = columns[j]
        row.push(source.data[column][i].toString())
        }
        lines.push(row.join(','))
        }
        return lines.join('\\n').concat('\\n')
        }
        
        
        const filename = \''''

    javaScript += filename
    javaScript += '''\'
        filetext = table_to_csv(source)
        const blob = new Blob([filetext], { type: 'text/csv;charset=utf-8;' })
        
        //addresses IE
        if (navigator.msSaveBlob) {
        navigator.msSaveBlob(blob, filename)
        } else {
        const link = document.createElement('a')
        link.href = URL.createObjectURL(blob)
        link.download = filename
        link.target = '_blank'
        link.style.visibility = 'hidden'
        link.dispatchEvent(new MouseEvent('click'))
        }
        '''
    spacer_list = [Spacer(width=200, height=30)] * count
    button.callback = CustomJS(args=dict(source=source), code=javaScript)
    button_layout = gridplot([[button] + spacer_list],
                             sizing_mode=sizing_mode,
                             toolbar_options={'logo': None})
    return  button_layout


def bold(string):
    '''
        Bold text
    '''
#    return '<b>' + string + '</b>'
    return string

def make_html_table(table_data, name, col_widths, links=False, searching=False, scroll=False):
    pd.set_option('display.max_colwidth', -1)
    if len(table_data.columns) != len(col_widths):
        log.error('Number of columns in table and col_widths does not match')
        return
    class html_table:
        width_string = ''
        for i, width in enumerate(col_widths):
            if links and i == 0:
                width_string = width_string + '{"width": "'+ width +'''", 
                     "render": function(data, type, row, meta){
                        if(type === 'display'){
                            data = '<a target="_blank" href="https://www.genecards.org/cgi-bin/carddisp.pl?gene=' + data + '">' + data + '</a>';
                        }
                        return data;
                    }
                },'''
            elif links and i == 4:
                 width_string = width_string + '{"width": "'+ width +'''", 
                     "render": function(data, type, row, meta){
                        if(type === 'display'){
                            data = '<a target="_blank" href="https://cancer.sanger.ac.uk/cosmic/mutation/overview?id=' + data.replace('COSM','') + '">' + data + '</a>';
                        }
                        return data;
                    }
                },'''
            else:
                width_string = width_string + '{"width": "'+ width +'"},'
        
        if searching:
            search_bool = 'true'
        else:
            search_bool = 'false'
            
        if scroll:
            scroll_string = '"scrollY": "320px", "scrollCollapse": true,'
        else:
            scroll_string = ''
              
        
 #               setInterval(function () {
 #                   $($.fn.dataTable.tables( true ) ).DataTable().columns.adjust().draw();
 #               },500)
        script = '''<script>
            $(document).ready(function() {
                $("#''' + name + '''").DataTable({
                    dom: 'Bfrtip',
                    "columns": [''' + width_string + '''],
                    "paging": false,
                    "searching":''' + search_bool + ''',
                    "info": false,
                    "autoWidth": false,
                    buttons: [{extend:'copy', text: 'Copy to clipboard'}],
                    "order": [],
                    ''' + scroll_string + '''
                });
                $($.fn.dataTable.tables( true ) ).DataTable().columns.adjust().draw();
                $(window).resize(function(){
                    $($.fn.dataTable.tables( true ) ).DataTable().columns.adjust().draw();
                });

            });
        </script>'''
        div = table_data.to_html(table_id=name, index=False, classes=['display '])
    
    return html_table


def round_table(table_data, to_round=False):
    '''
        Round columns in a data table
    '''
    table_data = table_data.reset_index(drop=True)
    if to_round:
        for col in to_round:
            if col in table_data.columns:
                try:
                    table_data[col] = table_data.apply(lambda row : round(row[col], 2), axis=1).copy()
                except ValueError:
                    if not table_data.empty:
                        log.error('failed to round column :' + col)
            else:
                print(col, table_data.columns)
    return table_data.copy()


def make_table(table_data, column_widths=False, headers=False, link=False,
               width=500, height=False, to_round=False):
    '''
        Make tables from dataframes
    '''
    table_data = table_data.reset_index(drop=True)
    if to_round:
        for col in to_round:
            if col in table_data.columns:
                try:
                    table_data[col] = table_data.apply(lambda row : round(row[col], 2), axis=1).copy()
                except ValueError:
                    if not table_data.empty:
                        log.error('failed to round column :' + col)
            else:
                print(col, table_data.columns)
    if not width:
        width = len(table_data.columns) * 250
    if len(table_data.index) < 20:
        height = 25 * (len(table_data.index) + 1)
    elif not height:
        height = 25 * 21
    if headers:
        table_data.columns = headers
#    if not table_data.empty:
#        table_data[table_data.columns[0]] = table_data.apply(lambda row: bold(str(row[table_data.columns[0]])), axis=1)
    source = ColumnDataSource(table_data)
    columns = []
    for i, col in enumerate(table_data.columns):
        if link and col in link.values():
            pass
        elif link and col in link.keys():
            if column_widths:
                columns.append(TableColumn(field=col, 
                                           title=bold(col),
                                           formatter=HTMLTemplateFormatter(template='<a href="<%= {} %>" target="_blank"><%= {} %> </a>'.format(link[col], col)),
                                           width=column_widths[i]
                                          )
                              )
            else:
                columns.append(TableColumn(field=col, 
                                           title=bold(col),
                                           formatter=HTMLTemplateFormatter(template='<a href="<%= {} %>" target="_blank"><%= {} %> </a>'.format(link[col], col))
                                          )
                              )
        else:
            if column_widths:
                columns.append(TableColumn(field=col, 
                                           title=bold(col),
                                           width=column_widths[i]
                                          )
                              )
            else:
                columns.append(TableColumn(field=col, 
                                           title=bold(col)
                                          )
                              )
    data_table = DataTable(source=source, columns=columns,
                           index_position=None,
                           editable=True,
                           reorderable=True,
                           fit_columns=True,
                           scroll_to_selection=True,
                           selectable=True,
                           width=width,
                           height=height)
    return data_table
                                   


def make_key(table_data, headers=False):
    '''
        Make a table from a datframe.
    '''
    if headers:
        table_data.columns = headers
    columns, col_mids = get_col_widths(table_data)
    rows = 1 + len(table_data.index)
#    columns = len(table_data.columns)
    tops = []
    bottoms = []
    lefts = []
    rights = []
    colors=[]
    xs = []
    ys = []
    bold_xs = []
    bold_ys = []
    texts = []
    bold_texts = []
    if rows % 2 == 0:
        color_rows = ['white', '#F5F5F5'] * int(rows / 2)
    else:
        color_rows = ['white', '#F5F5F5'] * int(rows / 2) + ['white']
    for row in range(rows):
        upper_row = -row
        lower_row = -row - 1
        for i, col in enumerate(columns[:-1]):
            if row == 0:
                text = table_data.columns[i]
            else:
                text = table_data.iloc[row - 1, i]
            if i == 0 or col == 0 or row == 0:
                bold_texts.append(text)
                bold_xs.append(col_mids[i])
                bold_ys.append(upper_row - 0.5)
            else:
                texts.append(text)
                xs.append(col_mids[i])
                ys.append(upper_row - 0.5)
            colors.append(color_rows[row])
            tops.append(upper_row)
            bottoms.append(lower_row)
            lefts.append(columns[i])
            rights.append(columns[i + 1])

    width = int(columns[-1] * 180)
    height = 50 * rows
    if height < 250:
        height = 250
    p = figure(x_range=(0, int(columns[-1])),
               y_range=(-rows, 0),
               plot_width=width,
               tools=[],
               plot_height=height)
    p.quad(top=tops, bottom=bottoms, left=lefts,
           right=rights, color=colors)
    p.text(bold_xs, bold_ys, text=bold_texts,
           text_baseline="middle", text_color="#282828",
           text_align="center", text_font_style='bold')
    p.text(xs, ys, text=texts,
           text_baseline="middle", text_color="#282828",
           text_align="center")
    p.line([0, columns[-1]], [-1, -1], line_width=2, color="#282828")
    p.yaxis.visible = False
    p.xaxis.visible = False
    p.toolbar.logo = None
    p.toolbar_location = None
    return p


#  =======================
#  Venn creation
#  =======================

def compare_sets(row, callers, var_type):
    '''
    '''
    if sorted(row.callers) == sorted(callers) and \
            row.call_type == var_type:
        return True
    return False



def prep_overlap_venn(data, var_type):
    '''
        Plot Venn plot for variant calls.
    '''
    
    type_map = {'SNV' : ('strelka2', 'mutect2', 'lancet'), #'mutect2', 'strelka2', 'lancet'
                'DEL' : ('strelka2', 'mutect2', 'lancet'), #'strelka2', 'mutect2', 'lancet', 'svaba', 'manta'
                'INS' : ('strelka2', 'mutect2', 'lancet'), #'mutect2', 'strelka2', 'svaba', 'lancet', 'manta'
                'MNV' : ('strelka2_SNVs', 'mutect2', 'lancet')} #'mutect2', 'strelka2', 'lancet'
    if var_type in type_map:
        query = type_map[var_type]
        if isinstance(type_map[var_type], str):
            tools = False # skip variants only called by one caller
        else:
            tools = list(type_map[var_type])
    else:
        log.error('ERROR: var_type not in type_map ' + var_type)
    if tools:
        venn_version = venn3
        # Abc
        callers = (type_map[var_type][0],)
        Abc = len([x for x in data.apply(lambda row: compare_sets(row, callers, var_type), axis=1) if x])
        # aBc
        callers = (type_map[var_type][1],)
        aBc = len([x for x in data.apply(lambda row: compare_sets(row, callers, var_type), axis=1) if x])
        # ABc
        callers = (type_map[var_type][0], type_map[var_type][1])
        ABc = len([x for x in data.apply(lambda row: compare_sets(row, callers, var_type), axis=1) if x])
        # abC
        callers = (type_map[var_type][2], )
        abC = len([x for x in data.apply(lambda row: compare_sets(row, callers, var_type), axis=1) if x])
        # AbC
        callers = (type_map[var_type][0], type_map[var_type][2])
        AbC = len([x for x in data.apply(lambda row: compare_sets(row, callers, var_type), axis=1) if x])
        # aBC
        callers = (type_map[var_type][1], type_map[var_type][2])
        aBC = len([x for x in data.apply(lambda row: compare_sets(row, callers, var_type), axis=1) if x])
        # ABC
        callers = (type_map[var_type][0], type_map[var_type][1], type_map[var_type][2])
        ABC = len([x for x in data.apply(lambda row: compare_sets(row, callers, var_type), axis=1) if x])
        subsets=(Abc, aBc, ABc,
                 abC, AbC, aBC,
                 ABC)
        set_labels=('strelka2', 'mutect2', 'lancet')
        return venn_version, subsets, set_labels
    return False, False, False

#  =======================
#  Generic VCF processing
#  =======================

def color_sub(substitution):
    '''
    Return a color based on the kind of substitution
    '''
    col_sub = {'C>A': '#66c2a5',
            'C>G' : '#fc8d62',
            'C>T' : 'red',
            'T>A' : '#e78ac3',
            'T>C' : '#a6d854',
            'T>G' : '#ffd92f'}
    if substitution in col_sub:
        return col_sub[substitution]
    else:
        return 'black'


#  =======================
#  Plot Venn diagram
#  =======================


def plot_overlap_venn(data, output_file):
    '''
        Plot Venn diagrams in separate windows
    '''
    good_var_types = ['SNV', 'DEL', 'INS', 'MNV']
    palette = sns.color_palette('Set2') * 8
    window_count = len(good_var_types)
    col_count = 2
    row_count = 2
    fig, ax = plt.subplots(nrows=row_count, ncols=col_count,
                           figsize=(14, 14))
    #  ============================
    #  multiple bar plots
    #  ============================
    indices = []
    col_values = list(range(col_count))
    col_values.reverse()
    row_values = list(range(row_count))
    row_values.reverse()
    for i in row_values:
        for j in col_values:
            indices.append([i,j])
    for i, var_type in enumerate(good_var_types):
        # Find the right spot on the plot
        i = (row_count * col_count) - i - 1 # reverse plot cycle
        venn_version, subsets, set_labels = prep_overlap_venn(data,
                                                              var_type)
        current_ax = ax[indices[i][0], indices[i][1]]
        if venn_version:
            ax_plot = venn_version(subsets=subsets,
                                   set_labels=set_labels,
                                   alpha=0.6,
                                   ax=current_ax)
            current_ax.set_title(var_type,
                                 color=palette[i], fontsize=20)
    plt.savefig(output_file, dpi=300, format='png')
    return fig, ax



#  =======================
#  Plot VAFs and joint calls
#  =======================


def plot_density(kind, data, min_density=0, internal=True):
    '''
        Make density values for plot.
    '''
    if internal:
        kind_data = data[(data.tool == kind)].copy()
    else:
        kind_data = data[(data.call_type == kind)].copy()
    # drop nan values
    kind_data_notna = kind_data.dropna(subset=['vaf'])
    # convert to density
    if len(kind_data_notna.vaf) > 1:
            density = gaussian_kde(kind_data_notna.vaf)
            xs = np.linspace(0, 100, 400)
    # make density dataframe
    if internal:
        kind_name = 'tool'
    else:
        kind_name = 'type'
    if len(kind_data_notna.vaf) > 1:
        vaf_density_data = pd.DataFrame({'vaf' : xs, 'density' : density(xs), kind_name : kind})
        vaf_density_data['base'] = min_density
    else:
        vaf_density_data = pd.DataFrame({'vaf' : [], 'density' : [],
                                        kind_name : [], 'base': []})
    return vaf_density_data


def plot_hist(kind, data, internal=True, bins=100):
    if internal:
        kind_data = data[(data.tool == kind)].copy()
    else:
        kind_data = data[(data.call_type == kind)].copy()
    kind_data = kind_data[kind_data.vaf.notnull()].copy()
    # make density dataframe
    hist, edges = np.histogram(kind_data.vaf,range=(0,100), density=False, bins=bins)
    return hist, edges, kind_data.vaf


def plot_vafs_hist(data, tools_list, internal=True):
    '''
        Plot density of total calls at a given VAF.
    '''
    kind_colors = plot_colors.make_tool_colors(tools_list)
    if not internal:
        kind_colors = {'MNV' : plot_colors.mnv_mutation,
                        'SNV' : plot_colors.mutation}
    tools = ["reset"]
    if internal:
        kind_list = tools_list
    else:
        kind_list = ['SNV']
#    max_density = max(hist) + 10
    p = figure(plot_width=1200,
               plot_height=300,
               sizing_mode='scale_width',
               min_border_right=100,
               x_range=(0, 104),
               tools=tools,
               toolbar_location="right")
    legend_items = []
    for i, kind in enumerate(reversed(kind_list)):
        # histogram
        hist, edges, vaf = plot_hist(kind, data, internal=internal)
        vaf_density_data = plot_density(kind, data, internal=internal)
        source_density = ColumnDataSource(vaf_density_data)
        if internal:
            count_bar = p.quad(top=hist, bottom=0,
                   left=edges[:-1], right=edges[1:],
                   fill_color=kind_colors[kind],
                   line_color="white", alpha=0.5,
                   legend=kind)
            density_line = p.line('vaf', 'density', source=source_density, 
                   line_width=2, line_color='black',y_range_name="Density")
        else:
            count_bar = p.quad(top=hist, bottom=0,
                   left=edges[:-1], right=edges[1:],
                   fill_color=kind_colors[kind],
                   line_color="white", alpha=1)
            density_line = p.line('vaf', 'density', source=source_density, 
                   line_width=2, line_color='black',y_range_name="Density")
            
    p.xaxis.formatter = PrintfTickFormatter(format="%d")
    p.axis.axis_line_color = None
    p.xaxis.axis_label = "Variant allele frequency (%)"
    p.yaxis.axis_label = "Counts"
    p.extra_y_ranges = {"Density": Range1d(start=0-(vaf_density_data['density'].max()*0.05) ,end=vaf_density_data['density'].max() * 1.05)}
    p.add_layout(LinearAxis(y_range_name="Density", axis_label='Density'), 'right')
    p.axis.minor_tick_line_color = None
    p.axis.major_tick_line_color = None
    legend = Legend(items=[
        ('Counts', [count_bar]),
        ('Density', [density_line])
    ], location=(0, 0))
    p.add_layout(legend,"above")
    p.legend.orientation = "horizontal"
    if internal:
        p.legend.click_policy="hide"
    p.toolbar.logo = None
    return p


def plot_vafs(data, tools_list, internal=True):
    '''
        Plot density of total calls at a given VAF.
    '''
    kind_colors = plot_colors.make_tool_colors(tools_list)
    if not internal:
        kind_colors = {'MNV' : plot_colors.mnv_mutation,
                        'SNV' : plot_colors.mutation}
    tools = ["reset"]
    if internal:
        kind_list = tools_list
    else:
        kind_list = ['SNV']
    max_density = max([max(plot_density(kind, data, internal=internal).density)
                       for kind in kind_list])
    min_density = min([min(plot_density(kind, data, internal=internal).density)
                       for kind in kind_list])
    p = figure(title="Density plot of variant allele frequency (VAF) by tool",
               y_range=(0, max_density),
               plot_width=1200,
               plot_height=200,
               x_range=(0, 104),
               tools=tools,
               toolbar_location="right")
    legend_items = []
    for i, kind in enumerate(reversed(kind_list)):
        # density
        vaf_density_data = plot_density(kind, data, min_density,
                                        internal=internal)
        source_density = ColumnDataSource(vaf_density_data)
        leg_i = p.line('vaf', 'density',
               source=source_density,
               line_width=4,
               muted_alpha=1.0,
               muted_color=kind_colors[kind],
               line_alpha=0.0, line_color=kind_colors[kind])
        legend_items.append((kind, [leg_i]))
        band = Band(base='vaf', lower='base', upper='density',
                    source=source_density, level='underlay',
                    fill_alpha=0.05, fill_color='Grey', line_width=1,
                    line_color='black')
        p.add_layout(band)
    if internal:
        TOOL_TIPS = [('VAF', '@vaf{1.11}'),
                     ('caller', '@tool')]
    else:
        TOOL_TIPS = [('VAF', '@vaf{1.11}'),
                     ('type', '@type')]
    hover = HoverTool(tooltips=TOOL_TIPS)
    p.add_tools(hover)
    p.xaxis.major_label_orientation = 'vertical'
    legend = Legend(items=legend_items,
                    location='center')
    p.add_layout(legend, 'right')
    p.legend.click_policy="mute"
    p.xaxis.formatter = PrintfTickFormatter(format="%d%%")
    p.yaxis.formatter = PrintfTickFormatter(format="%d%%")
    p.axis.minor_tick_line_color = None
    p.axis.major_tick_line_color = None
    p.axis.axis_line_color = None
    p.xaxis.axis_label = "Variant allele frequency"
    p.yaxis.axis_label = "Vaf Density"
    p.toolbar.logo = None
    return p


#  =======================
#  Plot CNV
#  =======================

def plot_cnv(cnv_data, source,
             chroms, lengths, running_lengths,
             shared_x_range=False, library='WGS',
             threshold=3):
    '''
        plot CNV plot
    '''
    plot_colors = Colors()
    cnv_data = cnv_data[['chr', 'log2', 'ys', 'xs', 'start', 'end']].copy() # 'chrom' after col name change
    cnv_data['color'] = 'black'
    # set plot color
    cnv_data.rename(columns={'chr' : 'chrom'}, inplace=True)
    cnv_data.loc[(cnv_data['log2'] <= 0.2) &
                     (cnv_data['log2'] >= -0.235),
                     'color'] = 'grey'
    cnv_data.loc[(cnv_data['log2'] > threshold),
                      'color'] = plot_colors.high_amplification
    cnv_data.loc[(cnv_data['log2'] > 0.2 ) &
               (cnv_data['log2'] <= threshold),
               'color'] = plot_colors.amplification
    cnv_data.loc[(cnv_data['log2'] < -threshold ),
                  'color'] = plot_colors.deep_deletion
    cnv_data.loc[(cnv_data['log2'] < -0.235)&
                   (cnv_data['log2'] >= -threshold),
                   'color'] = plot_colors.deletion
    # set CNV type
    cnv_data['cnv_type'] = ''
#    cnv_data.loc[(cnv_data['log2'] <= 0.2 ) &
#                     (cnv_data['log2'] >= -0.235),
#                     'cnv_type'] = ''
    cnv_data.loc[(cnv_data['log2'] > threshold),
                      'cnv_type'] = 'high amplification'
    cnv_data.loc[(cnv_data['log2'] > 0.2 ) &
               (cnv_data['log2'] <= threshold),
               'cnv_type'] = 'amplification'
    cnv_data.loc[(cnv_data['log2'] < -threshold ),
                  'cnv_type'] = 'deep deletion'
    cnv_data.loc[(cnv_data['log2'] < -0.235)&
                   (cnv_data['log2'] >= -threshold),
                   'cnv_type'] = 'deletion'
    # set y-axis for extremes
    for index, row in cnv_data.iterrows():
        if row['log2'] > threshold:
            cnv_data.at[index, 'ys'] = [threshold + 1, threshold + 1]
    for index, row in cnv_data.iterrows():
        if row['log2'] < -threshold:
            cnv_data.at[index, 'ys'] = [-(threshold + 1), -(threshold + 1)]
    tools = ["box_zoom", 'xpan', 'xwheel_zoom', "reset"]
    if not shared_x_range:
        x_range = Range1d(0, running_lengths[-1], bounds='auto')
    else:
        x_range = shared_x_range.x_range
    legend_items = []
    p = figure(x_range=x_range,
               y_range=(-(threshold + 1.1), (threshold + 1.1)),
               min_border_right=100,
               plot_width=1200,
               plot_height=250,
               tools=tools,
               toolbar_location="right",
               title="")
    pd.set_option('display.max_columns', 500)
    source = ColumnDataSource(cnv_data)
    p.multi_line('xs', 'ys', source=source,
                 color='color', line_width=3.5)
    TOOL_TIPS = [('chrom', '@chrom'),
                 ('start', '@start'),
                 ('end', '@end'),
                 ('log2', '@log2{0.00}')]
    hover = HoverTool(tooltips=TOOL_TIPS)
    p.add_tools(hover)
    hline = Span(location=0, dimension='width', line_color='grey',
                 line_width=0.5, line_dash='dashed')
    p.renderers.extend([hline])
    # Vertical line for chromosomes
    p = x_for_chroms(p, chroms, lengths, running_lengths, full_x_axis=False)
    # label y-xais
    label_dict = {i : str(i) for i in list(range(-threshold,(threshold + 1)))}
    label_dict[-(threshold + 1)] = '< -' + str(threshold)
    label_dict[(threshold + 1)] = '> ' + str(threshold)
    p.yaxis.ticker = FixedTicker(ticks=list(label_dict.keys()))
    p.yaxis.major_label_overrides = label_dict
    p.yaxis.axis_label = "CNV Log2"
    p.xaxis.minor_tick_line_color = None
    p.xaxis.major_tick_line_color = None
    legend = Legend(items=legend_items,
                    location='center')
    p.add_layout(legend, 'right')
    p.toolbar.logo = None
    return p

#  =======================
#  Plot Distance to last SNV
#  =======================


def plot_distance_to_last(data, tools_list, source,
                          chroms, lengths, running_lengths,
                          shared_x_range, library='WGS',
                          internal=True):
    '''
    plot rainfall plot for SNVs (length must = 3 when adding REF and ALT and >)
    '''
    tools = ["box_zoom", 'xpan', 'xwheel_zoom', "reset"]
    # color by substitution
    data = data[(data.uniq_call == True)].copy()
    if internal:
        data = data[['vaf', 'callers', 'cumulative_position', 'distance_to_last', 'position', 'vcf_chrom', 'variant_effect', 'substitution']].copy()
    else:
        data = data[['cumulative_position', 'distance_to_last', 'substitution']].copy()
    if not shared_x_range:
        x_range = Range1d(0, running_lengths[-1], bounds='auto')
    else:
        x_range = shared_x_range.x_range
    p = figure(x_range=x_range,
               y_axis_type="log",
               min_border_right=100,
               plot_width=1200,
               plot_height=300,
               tools=tools,
               toolbar_location="above",
               title="")
    seen_substitutions = data.substitution.unique()
    substitutions = [substitution for substitution in plot_colors.substitutions if substitution in seen_substitutions]
    legend_items = []
    if library == 'WGS':
        point_size = 5 # was 4
    else:
        point_size = 5 # was 4
#        point_size = 7
    data = Downsample(data).data
    for num, substitution in enumerate(substitutions):
        sub_data = data[(data['substitution'] == substitution)].copy()
        source = ColumnDataSource(sub_data)
        leg_i = p.circle(x='cumulative_position',
                         y='distance_to_last',
                         size=point_size,
                         line_alpha=0,
                         color=plot_colors.mutsig_colors[num],
#                         color=plot_colors.substitution_colors[substitution],
                         source=source,
                         name='dist')
        legend_items.append((substitution, [leg_i]))
    # Vertical line for chromosomes
    p = x_for_chroms(p, chroms, lengths, running_lengths, full_x_axis=True)
    # set hover tools
    if internal:
        TOOL_TIPS = [('VAF', '@vaf{1.11}'),
                     ('variant_effect', '@variant_effect'),
                     ('callers', '@callers'),
                     ('substitution', '@substitution'),
                     ('position', '@position'),
                     ('chromosome', '@vcf_chrom')]
        hover = HoverTool(tooltips=TOOL_TIPS, names=['dist'])
        p.add_tools(hover)
    p.yaxis.axis_label = "Intermutation distance (log scale)"
#    legend = Legend(items=legend_items,
#                    location=(0, -30))
    legend = Legend(items=legend_items,
                    location='center')
    p.add_layout(legend, 'right')
    p.legend.click_policy="hide"
    p.xaxis.minor_tick_line_color = None
    p.xaxis.major_tick_line_color = None
#     p.yaxis.axis_label_text_font_size = "12pt"
#     p.yaxis.major_label_orientation = 'horizontal'
#     p.xaxis.axis_label_text_font_size = "12pt"
#     p.xaxis.major_label_orientation = 'horizontal'
    p.yaxis[0].formatter = FuncTickFormatter(code="""
      var str = Math.log10(tick).toString(); //get exponent
      var newStr = "";
      for (var i=0; i<str.length;i++)
      {
        var code = str.charCodeAt(i);
        switch(code) {
          case 45: // "-"
            newStr += "⁻";
            break;
          case 49: // "1"
            newStr +="¹";
            break;
          case 50: // "2"
            newStr +="²";
            break;
          case 51: // "3"
            newStr +="³"
            break;
          default: // all digit superscripts except 1, 2, and 3 can be generated by adding 8256
            newStr += String.fromCharCode(code+8256)

        }
      }
      return 10+newStr;
    """)
    p.toolbar.logo = None
    return p, source


#  =======================
#  Plot BAF by position
#  =======================
from bokeh.util.hex import hexbin
from bokeh.transform import linear_cmap


def estimate_baf(baf_tumor, purity, ploidy_tumor, ploidy_normal=2, baf_normal=0.5):
        '''
        Return BAF of some number of copies given the sample ploidy and purity
        '''
        purity = purity / 100.0
        baf_adjusted = (( baf_tumor * ploidy_tumor * purity) + ( baf_normal * ploidy_normal * (1-purity)))
        total_copies = ((ploidy_tumor * purity) + (ploidy_normal * (1-purity)))
        baf = (baf_adjusted / total_copies) * 100
        return baf


def baf_position_sliders(running_lengths, p):
    '''
        Create sliders for BAF position.
    '''
    # Add BAF adjusted for purity and ploidy
    sources = {}
    for i in [0, 1]:
        standard_baf = estimate_baf(baf_tumor=i, purity=100, ploidy_tumor=2)
        sources['source_baf' + str(i)] = (ColumnDataSource(pd.DataFrame({'x' : [1, running_lengths[-1]],
                                                                     'y' : [standard_baf] * 2})))
        p.line('x', 'y', source=sources['source_baf' + str(i)],
               line_width=2, line_dash='dashed',
               line_alpha=0.6, line_color='black')
    callback_baf = CustomJS(args=sources, code="""
        var data0 = source_baf0.data;
        var data1 = source_baf1.data;
        var Ploidy_normal = 2;
        var Baf_normal = 0.5;
        var Ploidy_tumor = ploidy.value;
        var Purity = purity.value;
        Purity = Purity/100;
        //set line locations
        //Baf of 0
        var Baf_tumor = 0;
        var Baf_adjusted = (( Baf_tumor * Ploidy_tumor * Purity) + ( Baf_normal * Ploidy_normal * (1-Purity))) ;
        var Total_copies = ((Ploidy_tumor * Purity) + (Ploidy_normal * (1-Purity)));
        var Baf = (Baf_adjusted / Total_copies) * 100;
        var x = data0['x']
        var y = data0['y']
        for (i = 0; i < x.length; i++) {
            y[i] = Baf;
        }
        source_baf0.change.emit();
        //BAF of 1
        Baf_tumor = 1;
        Baf_adjusted = (( Baf_tumor * Ploidy_tumor * Purity) + ( Baf_normal * Ploidy_normal * (1-Purity))) ;
        Baf = (Baf_adjusted / Total_copies) * 100;
        x = data1['x']
        y = data1['y']
        for (i = 0; i < x.length; i++) {
            y[i] = Baf;
        }
        source_baf1.change.emit();
        """)
    ploidy_slider_baf = Slider(start=1, end=6, value=2, step=1,
                               title="Ploidy", callback=callback_baf,
                               height=25, width=225,
                               bar_color=plot_colors.overall)
    callback_baf.args["ploidy"] = ploidy_slider_baf
    purity_slider_baf = Slider(start=0.0, end=100.0, value=100,
                               step=1, title="Purity", callback=callback_baf,
                               height=25, width=225,
                               bar_color=plot_colors.overall)
    callback_baf.args["purity"] = purity_slider_baf
    p_widgetbox = row([ploidy_slider_baf, purity_slider_baf],
                      sizing_mode='scale_both', width=225)
#    p_widgetbox = widgetbox([ploidy_slider_baf, purity_slider_baf],
#                            sizing_mode='fixed',
#                            height=20, width=500)
    p.xaxis.minor_tick_line_color = None
    p.xaxis.major_tick_line_color = None
    return p_widgetbox


def plot_baf_by_position(baf_data, cgc_baf_data, running_lengths, chroms,
                         shared_x_range, lengths,
                         library='WGS', internal=True):
    '''
    Plot B-Allele frequency relative to the original B-allele frequency
    'chrom', 'start', 'RefBase', 'RefCount', 'NRefBase', 'NRefCount'
    '''
    if library == 'WGS':
        baf_data = Downsample(baf_data).data
    baf_data = baf_data[['BAF', 'cumulative_position']].copy()
    if not isinstance(cgc_baf_data, type(None)):
        cgc_baf_data = cgc_baf_data[['baf', 'cumulative_position', 'gene', 'HGVSp', 'impact', 'variant_effect', 'coordinates']].copy()
    source = ColumnDataSource(baf_data)
    tools = ["box_zoom", 'xpan', 'xwheel_zoom', "reset"]
    if library == 'WGS':
        point_size = 5 # was 4
        alpha = 0.2
    else:
        point_size = 5 # was 4
        alpha = 0.2
    if not shared_x_range:
        x_range = Range1d(0, running_lengths[-1], bounds='auto')
    else:
        x_range = shared_x_range.x_range
    legend_items = []
    p = figure(x_range=x_range,
               y_range=(-2, 102),
               plot_width=1200,
               plot_height=250,
               min_border_right=100,
               tools=tools,
               toolbar_location="above",
               title="")
    leg_i = p.circle(x='cumulative_position',
             y='BAF',
             size=point_size,
             line_alpha=0,
             alpha=alpha,
             color=plot_colors.germline,
             source=source)
    legend_items.append(("SNV", [leg_i]))
    if not isinstance(cgc_baf_data, type(None)):
        cgc_baf_data_clean = cgc_baf_data[(cgc_baf_data.baf != 'MISSING')].copy()
        source = ColumnDataSource(cgc_baf_data_clean)
        leg_i = p.circle(x='cumulative_position',
                         y='baf',
                         size=5,
                         alpha=1.0,
                         line_alpha=0,
                         fill_color=plot_colors.cancer_gene_census,
                         source=source,
                         name='cgc')
        legend_items.append(("CGC", [leg_i]))
        TOOL_TIPS = [('gene', '@gene'),
                     ('HGVSp','@HGVSp'),
                     ('impact', '@impact'),
                     ('variant_classification', '@variant_effect'),
                     ('coordinates', '@coordinates'),
                     ('BAF', '@baf{1.11}')]
        hover = HoverTool(tooltips=TOOL_TIPS, names=['cgc'])
        p.add_tools(hover)
    legend = Legend(items=legend_items,
                    location='center')
    p.add_layout(legend, 'right')
    p.legend.click_policy = "hide"
    if internal:
        p_widgetbox = baf_position_sliders(running_lengths, p)
    else:
        p_widgetbox = False
    # Vertical line for chromosomes
    p = x_for_chroms(p, chroms, lengths, running_lengths, full_x_axis=False)
    # label plots
    p.yaxis.axis_label = "B-allele frequency"
    p.toolbar.logo = None
    return p, p_widgetbox


#  =======================
#  Plot VAF by position
#  =======================

def estimate_vafs(purity=100, ploidy=2):
    '''Estimate the VAF for 0,1..n copies of a gene given the estimated purity
    and ploidy
    '''
    standard_vafs = list(np.arange(0, 1, 1/ploidy) * purity) + [1 * purity]
    return standard_vafs

class Downsample():
    '''
        Downsample data to hit some approximate max number of
        points in a plot.
    '''
    
    def __init__(self, data, max=30000):
        self.max = max
        self.data = data
        self.call_count = data.shape[0]
        if self.call_count > self.max:
            self.prob = self.get_prob_for_plot()
            self.data = self.use_prob_for_plot()

    def get_prob_for_plot(self):
        '''
            Determine the probability that a point should be included.
        '''
        prob_true = float(self.max) / self.call_count
        prob_false = 1 - prob_true
        return [prob_false, prob_true]
    
    def use_prob_for_plot(self):
        '''
            Determine the probability that a point should be included.
        '''
        booleans = [bool(self.roll(x)) for x in range(self.call_count)]
        return self.data[(booleans)]
    
    def roll(self, x):
        return bool(np.random.choice(a=[0, 1], p=self.prob))



def vaf_position_sliders(running_lengths, p):
    '''
        Create sliders for VAF by position plots.
    '''
       # plot single copy changes
    standard_vafs = estimate_vafs(purity=100, ploidy=2)
    sources = {}
    for i in list(range(7)):
        if i < len(standard_vafs):
            copy_number = i
            associated_vaf = standard_vafs[i]
        else:
            copy_number = len(standard_vafs) - 1
            associated_vaf = standard_vafs[-1] # overdraw extras
        sources['source' + str(i)] = (ColumnDataSource(pd.DataFrame({'x' : [1, running_lengths[-1]],
                                                                     'y' : [associated_vaf] * 2})))
        p.line('x', 'y', source=sources['source' + str(i)],
               line_width=2, line_dash='dashed',
               line_alpha=0.6, line_color='black')
    callback = CustomJS(args=sources, code="""
        var data0 = source0.data;
        var data1 = source1.data;
        var data2 = source2.data;
        var data3 = source3.data;
        var data4 = source4.data;
        var data5 = source5.data;
        var data6 = source6.data;
        var Ploidy = ploidy.value;
        var Purity = purity.value;
        //set line locations
        var Vafs = [0]
        for (i = 1; i <= 6; i++) {
          console.log(Vafs);
          if (i <= Ploidy) {
              Vafs[i] = (i / Ploidy) * Purity
          } else {
              Vafs[i] = Vafs[Vafs.length - 1]
          }
        }
        //zero copies
        x = data0['x']
        y = data0['y']
        for (i = 0; i < x.length; i++) {
            y[i] = Vafs[0]
        }
        source0.change.emit();
        //one copy
        x = data1['x']
        y = data1['y']
        for (i = 0; i < x.length; i++) {
            y[i] = Vafs[1]
        }
        source1.change.emit();
        //two copies
        x = data2['x']
        y = data2['y']
        for (i = 0; i < x.length; i++) {
            y[i] = Vafs[2]
        }
        source2.change.emit();
        //three copies
        x = data3['x']
        y = data3['y']
        for (i = 0; i < x.length; i++) {
            y[i] = Vafs[3]
        }
        source3.change.emit();
        //four copies
        x = data4['x']
        y = data4['y']
        for (i = 0; i < x.length; i++) {
            y[i] = Vafs[4]
        }
        source4.change.emit();
        //five copies
        x = data5['x']
        y = data5['y']
        for (i = 0; i < x.length; i++) {
            y[i] = Vafs[5]
        }
        source5.change.emit();
        //six copies
        x = data6['x']
        y = data6['y']
        for (i = 0; i < x.length; i++) {
            y[i] = Vafs[6]
        }
        source6.change.emit();
    """)
    ploidy_slider = Slider(start=1, end=6, value=2, step=1,
                           title="Ploidy", callback=callback,
                           height=25, width=225,
                           bar_color=plot_colors.overall)
    callback.args["ploidy"] = ploidy_slider
    purity_slider = Slider(start=0.0, end=100.0, value=100, step=1,
                           title="Purity", callback=callback,
                           height=25, width=225,
                           bar_color=plot_colors.overall)
    callback.args["purity"] = purity_slider
    p_widgetbox = row([ploidy_slider, purity_slider],
                      sizing_mode='scale_both', width=225)
#    p_widgetbox = widgetbox([ploidy_slider, purity_slider], sizing_mode='fixed',
#                            height=20, width=500)
    return p_widgetbox



def plot_vaf_position(data, data_severe, data_cgc, tools_list,
                      chroms, lengths, running_lengths,
                      library='WGS', internal=True, severe=False):
    '''
    plot VAF by genomic position plot
    '''
    # plot_height=250
    data = data[(data.uniq_call == True)].copy()
    call_types = ['SNV']
    if library == 'WGS':
        point_size = 5 # was 4
        alpha = 0.4
    else:
        point_size = 5 # was 4
        alpha = 0.8
#        point_size = 7
    booleans = data.apply(lambda row: row.uniq_call and (row.call_type in call_types), axis=1)
    data_snv = data[booleans].copy()
    # shrink columns
    data_snv = data_snv[['vaf', 'cumulative_position', 'call_type']].copy()
    data_severe = data_severe[['vaf', 'cumulative_position', 'call_type', 'gene', 'HGVSp', 'impact', 'variant_effect', 'coordinates']].copy()
    data_cgc = data_cgc[['vaf', 'cumulative_position', 'call_type', 'gene', 'HGVSp', 'impact', 'variant_effect', 'coordinates']].copy()
    palette = [plot_colors.mutation, plot_colors.mnv_mutation]
    call_colors = {call_type : palette[i] for i, call_type in enumerate(call_types)}
#     view_snv = CDSView(source=source, filters=[BooleanFilter(booleans)])
    tools = ["box_zoom", 'xpan', 'xwheel_zoom', "reset"]
    # color by substitution
    p = figure(y_range=(-2, 102),
               x_range=Range1d(0, running_lengths[-1], bounds='auto'),
               plot_width=1200,
               plot_height=250,
               tools=tools,
               min_border_right=100,
               toolbar_location="above",
               title="")
    # plot circles
    legend_items = []
    for call_type in call_types:
        data_snv_call = data_snv[(data_snv.call_type == call_type)].copy()
        data_snv_call = Downsample(data_snv_call).data
        source = ColumnDataSource(data_snv_call)
        leg_i = p.circle(x='cumulative_position',
                 y='vaf',
                 size=point_size,
                 alpha=alpha,
                 line_alpha=0,
                 fill_color=call_colors[call_type],
                 hover_color='olive', hover_alpha=1.0,
                 source=source,
                 name='vaf')
        legend_items.append((call_type, [leg_i]))
#    callback = CustomJS(args={'title': p.title}, code="""
#        const chrom = cb_data.chrom;
#        title.text = 'Hovering over points: ' + chrom
#        """)
#    hover = HoverTool(names=['vaf'])
#    p.add_tools(hover)
#    p.hover.tooltips=None
#    p.hover.callback=callback
    # plot variants with a cancer genome census tier
    booleans = data_cgc.apply(lambda row: (row.call_type in call_types), axis=1)
    tool_data_cgc = data_cgc[booleans].copy()
    source = ColumnDataSource(tool_data_cgc)
    leg_i = p.circle(x='cumulative_position',
             y='vaf',
             size=6, # was 5
             alpha=1.0,
             line_alpha=0,
             fill_color=plot_colors.cancer_gene_census,
             source=source,
             name='severe')
    legend_items.append(("CGC", [leg_i]))
    # plot variants with a cancer genome census tier
    if severe:
        booleans = data_severe.apply(lambda row: (row.call_type in call_types), axis=1)
        tool_data_severe = data_severe[booleans].copy()
        source = ColumnDataSource(tool_data_severe)
        leg_i = p.circle(x='cumulative_position',
                 y='vaf',
                 size=point_size,
                 alpha=1.0,
                 line_alpha=0,
                 fill_color=plot_colors.severe,
                 source=source,
                 name='severe')
        legend_items.append(("Severe", [leg_i]))
    TOOL_TIPS = [('gene', '@gene'),
                 ('HGVSp','@HGVSp'),
                 ('impact', '@impact'),
                 ('variant_classification', '@variant_effect'),
                 ('coordinates', '@coordinates'),
                 ('VAF', '@vaf{1.11}')]
    hover = HoverTool(tooltips=TOOL_TIPS, names=['severe'])
    p.add_tools(hover)
    if internal:
        p_widgetbox = vaf_position_sliders(running_lengths, p)
    else:
        p_widgetbox = False
    # plot chromosome names
    p = x_for_chroms(p, chroms, lengths, running_lengths, full_x_axis=False)
    # label plots
    p.yaxis.axis_label = "Variant allele frequency"
    legend = Legend(items=legend_items,
                    location='center')
    p.add_layout(legend, 'right')
    p.legend.click_policy = "hide"
    p.xaxis.minor_tick_line_color = None
    p.xaxis.major_tick_line_color = None
    p.toolbar.logo = None
    return p, p_widgetbox, source


#  =======================
#  Plot VAF VAF
#  =======================

from bokeh.models import CategoricalColorMapper

def make_plot_rows(plots, n):
    '''
        split a list into chunks of n or less.
    '''
    row_plots = [plots[i * n:(i + 1) * n] for i in
                 range((len(plots) + n - 1) // n )]
    return row_plots


def plot_vaf_vaf(data, data_severe, data_cgc, tools_list,
                 library='WGS', internal=True, sizing_mode="scale_both"):
    '''
    plot SNV tumor VAF against normal VAF
    '''
    # plot_height=250
    plots = []
    legend_items = []
    call_types = ['SNV']
    booleans = data.apply(lambda row: (row.call_type in call_types), axis=1)
    data_snv = data[booleans].copy()
    data_snv['callers_agree'] = data_snv.callers_agree.astype(str)
    if internal:
        col_count = 3
        agree_types = data_snv.callers_agree.unique()
        try:
            extra_palette = Set2[len(agree_types) - 3]
        except KeyError:
            extra_palette = Set2[8]
        colors = plot_colors.make_agree_colors(agree_types)
        categories = agree_types
    else: # loop thourgh SNV and MNV
        col_count = 1
        palette = [plot_colors.mutation, plot_colors.mnv_mutation]
        colors = {call_type : palette[i] for i, call_type in enumerate(call_types)}
        categories = call_types
    tool_colors = plot_colors.make_tool_colors(tools_list)
    if internal:
        data_frames = []
        for i, tool in enumerate(tools_list):
            booleans = data_snv.apply(lambda row: (row.tool == tool), axis=1)
            tool_data = data_snv[booleans].copy()
            booleans = data_cgc.apply(lambda row: (row.tool == tool) and (row.call_type in call_types), axis=1)
            tool_data_cgc = data_cgc[booleans].copy()
            booleans = data_severe.apply(lambda row: (row.tool == tool) and (row.call_type in call_types), axis=1)
            tool_data_severe = data_severe[booleans].copy()
            data_frames.append((tool, tool_data, tool_data_cgc, tool_data_severe))
            
    else:
        kind_data_cgc = data_cgc[(data_cgc.call_type.isin(call_types))].copy()
        kind_data_severe = data_severe[(data_severe.call_type.isin(call_types))].copy()
        data_frames = [('NA', data_snv, kind_data_cgc, kind_data_severe)]
    for i, tool_data_frame in enumerate(data_frames):
        tool, data_tool, tool_data_cgc, tool_data_severe = tool_data_frame
        tools = ["pan", "box_zoom", "reset"]
        # color by substitution
        if internal:
            title = tool + " : tumor VAF to normal VAF"
        else:
            title = "Tumor VAF to normal VAF"
        p = figure(y_range=(-2, 100),
                   x_range=(-2, 100),
                   plot_width=300,
                   plot_height=300,
                   tools=tools,
                   toolbar_location="above",
                   title=title)
    #     Diagonal line for chromosomes
        p.line(x=list(range(101)), y=list(range(101)),
               line_color=tool_colors[tool])
        for kind in categories:
            if internal:
                tool_data_kind = data_tool[(data_tool.callers_agree == kind)].copy()
            else:
                tool_data_kind = data_tool[(data_tool.call_type == kind)].copy()
            source = ColumnDataSource(tool_data_kind)
            leg_i = p.circle(x='normal_vaf',
                             y='vaf',
                             size=5,
                             alpha=0.5,
                             line_alpha=0,
                             legend=kind,
                             fill_color=colors[kind],
                             source=source,
                             name='kind')
            legend_items.append((kind, [leg_i]))
        # set hover
        if internal:
            TOOL_TIPS = [('VAF', '@vaf{1.11}'),
                         ('variant_effect', '@variant_effect'),
                         ('callers', '@callers'),
                         ('substitution', '@substitution'),
                         ('position', '@position'),
                         ('chromosome', '@vcf_chrom'),
                         ('gene', '@gene')]
            hover = HoverTool(tooltips=TOOL_TIPS, names=['kind'])
            p.add_tools(hover)
        # plot variants with a cancer genome census tier
        source = ColumnDataSource(tool_data_cgc)
        p.circle(x='normal_vaf',
                 y='vaf',
                 size=5,
                 line_alpha=0,
                 legend="CGC",
                 alpha=1.0,
                 fill_color=plot_colors.cancer_gene_census,
                 source=source,
                 name='severe')
#        source = ColumnDataSource(tool_data_severe)
#        leg_i = p.circle(x='normal_vaf',
#                         y='vaf',
#                         size=5,
#                         alpha=1.0,
#                         line_alpha=0,
#                         fill_color=plot_colors.severe,
#                         legend='Severe',
#                         source=source,
#                         name='severe')
#        legend_items.append(('severe', [leg_i]))
        TOOL_TIPS = [('VAF', '@vaf{1.11}'),
                     ('tier', '@tier'),
                     ('impact', '@impact'),
                     ('clinical sig', '@clin_sig'),
                     ('sift', '@sift'),
                     ('fathmm somatic', '@fathmm_somatic'),
                     ('variant_effect', '@variant_effect'),
                     ('callers', '@callers'),
                     ('substitution', '@substitution'),
                     ('position', '@position'),
                     ('chromosome', '@vcf_chrom'),
                     ('gene', '@gene')]
        hover = HoverTool(tooltips=TOOL_TIPS, names=['severe'])
        p.add_tools(hover)
        p.title.text_color = tool_colors[tool]
        p.legend.label_text_font_size = '5pt'
#        legend = Legend(items=legend_items,
#                        location=(0, -30))
#        p.add_layout(legend, 'right')
        p.legend.location = "bottom_right"
        p.legend.click_policy = "hide"
        p.xaxis.axis_label = "Variant allele frequency in normal"
        p.yaxis.axis_label = "Variant allele frequency in tumor"
        p.toolbar.logo = None
        plots.append(p)
    row_plots = make_plot_rows(plots, n=col_count)
    return gridplot(row_plots,
                    sizing_mode=sizing_mode,
                    toolbar_options={'logo': None})


#  =======================
#  Plot VAF by Caller agreement
#  =======================

def plot_vaf_columns(data, tools_list, chroms, lengths, running_lengths, library='WGS'):
    source = ColumnDataSource(data=data)
    # plot_height=250
    data['callers_agree'] = data.callers_agree.astype(str)
    agree_colors = plot_colors.make_agree_colors(data.callers_agree.unique())
    tools = ["reset"]
    # color by agreement (normal)
    p = figure(x_range=(tools_list),
               tools=tools,
               plot_width=900,
               plot_height=100,
               toolbar_location="above",
               title="Normal VAF by tool")
    p.circle(x=jitter('tool', width=0.6, range=p.x_range),
             y='normal_vaf',
             size=5,
             line_alpha=0,
             legend="callers_agree",
             alpha=0.5,
             fill_color=factor_cmap('callers_agree',
                                    palette=plot_colors.agree_colors_palette,
                                    factors=data.callers_agree.unique()),
             source=source,
             name='norm_vaf')
    p.xaxis.axis_label = "Tool"
    p.yaxis.axis_label = "Normal variant allele frequency"
    # color by agreement (tumor)
    p_tumor = figure(x_range=(tools_list),
                     tools=tools,
                     plot_width=900,
                     plot_height=300,
                     toolbar_location="above",
                     title="Tumor VAF by tool")
    p_tumor.circle(x=jitter('tool', width=0.6, range=p.x_range),
                  y='vaf',
                  size=5,
                  legend="callers_agree",
                  alpha=0.5,
                  fill_color=factor_cmap('callers_agree',
                                         palette=plot_colors.agree_colors_palette,
                                         factors=data.callers_agree.unique()),
                  line_alpha=0.5,
                  source=source,
                  name='tumor_vaf')
                  # set hover
    TOOL_TIPS = [('VAF', '@vaf{1.11}'),
               ('variant_effect', '@variant_effect'),
               ('position', '@position'),
               ('chromosome', '@vcf_chrom'),
               ('callers', '@callers')]
    hover = HoverTool(tooltips=TOOL_TIPS, names=['norm_vaf', 'tumor_vaf'])
    p.add_tools(hover)
    p_tumor.add_tools(hover)
    p_tumor.xaxis.axis_label = "Tool"
    p_tumor.yaxis.axis_label = "Tumor variant allele frequency"
    
    # color by effect
    booleans = [result for result in data.uniq_call]
    view_uniq = CDSView(source=source, filters=[BooleanFilter(booleans)])
    variant_effect_list = data.variant_effect.unique()
    pe = figure(x_range=variant_effect_list,
                plot_width=900,
                plot_height=100,
                tools=tools,
                toolbar_location="above",
                title="VAF by variant effect")
    tool_count = len(variant_effect_list)
    palette = []
    while len(palette) < tool_count:
        palette += Set2[8]
    pe.circle(x=jitter('variant_effect', width=0.6, range=pe.x_range),
              y='vaf',
              size=5,
              legend=None,
              alpha=0.5,
              fill_color=factor_cmap('callers_agree',
                                     palette=plot_colors.agree_colors_palette,
                                     factors=data.callers_agree.unique()),
              source=source,
              view=view_uniq,
              name='vaf_effect')
    # set hover tool features
    TOOL_TIPS = [('VAF', '@vaf{1.11}'),
                 ('variant_effect', '@variant_effect'),
                 ('callers', '@callers')]
    hover = HoverTool(tooltips=TOOL_TIPS, names=['vaf_effect'])
    pe.add_tools(hover)
    pe.xaxis.axis_label = "Variant effect"
    pe.yaxis.axis_label = "Variant allele frequency"
    # fix all axis labels
    p.xaxis.major_label_orientation = 'vertical'
    pe.xaxis.major_label_orientation = 'vertical'
    p.toolbar.logo = None
    p_tumor.toolbar.logo = None
    pe.toolbar.logo = None
    return p, p_tumor, pe, source


def plot_gene_annotation(knownGene_intervals,
                         running_lengths, lengths, chroms,
                        shared_x_range):
    '''
        Having an issue plotting at the moment.
    '''
    source = ColumnDataSource(knownGene_intervals)
    tools = ["box_zoom", 'xpan', 'xwheel_zoom', "reset"]
    p = figure(y_range=['Known genes'],
#               x_range=shared_x_range.x_range,
               plot_width=1200,
               plot_height=70,
               tools=tools,
               toolbar_location="above",
               title="Known genes",
               name='known_genes')
#    TOOL_TIPS = [('chrom', '@chrom'),
#                 ('start', '@start')]
#    hover = HoverTool(tooltips=TOOL_TIPS, names=['known_genes'])
#    p.add_tools(hover)
    knownGene_intervals['top'] = 1
    knownGene_intervals['bottom'] = 0
    p.quad(top=knownGene_intervals.top,
           bottom=knownGene_intervals.bottom,
           left=knownGene_intervals.cumulative_start,
           right=knownGene_intervals.cumulative_end,
           alpha=0.3,
           color="#99d594",
           name='known')
    p.ygrid.grid_line_color = None
    p.outline_line_color = None
    p.toolbar.logo = None
    return p


#  =======================
#  Plot fusions
#  =======================


def plot_fusion(fusion_data, fusion_type, fusion_color,
                running_lengths, fusion_title,
                lengths, chroms, shared_x_range=False,
                label_x=False, label_y=False):
    '''
    Plot breakpoints according to whether they may stem from a translocation,
    deletion, tandem duplication or an inversion
    # maybe inverted_triangle is best for deletions
    '''
    
    fusion_data_type = fusion_data[(fusion_data.fusion_type == fusion_type)].copy()
    fusion_data_type['span'] = fusion_data_type['bp2'] - fusion_data_type['bp1']
    if fusion_type == 'translocation':
        fusion_data_type['height'] = [((num / max(fusion_data_type['span'])) * 3) + 1 for num in fusion_data_type['span']]
    else:
        fusion_data_type['height'] = [((num / max(fusion_data_type['span'])) * 2) + 2 for num in fusion_data_type['span']]
    source = ColumnDataSource(fusion_data_type)
    tools = ["box_zoom", 'xpan', 'xwheel_zoom', "reset"]
    if shared_x_range:
        x_range = shared_x_range.x_range
    else:
        x_range = Range1d(0, running_lengths[-1], bounds='auto')
    if label_x:
        plot_height = 130
    else:
        plot_height = 70
    if fusion_type == 'translocation':
        plot_height = 110
    p = figure(title=fusion_title,
               y_range=(0,2.2),
               x_range=x_range,
               min_border_right=100,
               plot_width=1200,
               plot_height=plot_height,
               tools=tools,
               toolbar_location="above")
    glyph = Ellipse(x="center", y="y",
                 width="diameter", height='height',
                 angle=0.0, fill_alpha = 0.0,
                 line_color=fusion_color,
                 line_width=0.5)
    p.add_glyph(source, glyph)
    p.circle(x='bp1',
             y='y_circ',
             size=8,
             alpha=0.5,
             line_alpha=0,
             color=fusion_color,
             source=source,
             name='bp1')
    p.circle(x='bp2',
             y='y_circ',
             size=8,
             alpha=0.5,
             line_alpha=0,
             color=fusion_color,
             source=source,
             name='bp2')
    # set hover attributes
    TOOL_TIPS = [('coordinates', '@fusion')]
    hover = HoverTool(tooltips=TOOL_TIPS, names=['bp1', 'bp2'])
    p.add_tools(hover)
    # Vertical line for chromosomes
    if not label_x:
        p = x_for_chroms(p, chroms, lengths, running_lengths, x_axis=False, full_x_axis=False)
        p.xaxis.major_label_text_font_size = '0pt'  # turn off x-axis tick labels
        p.yaxis.major_label_text_font_size = '0pt'  # turn off y-axis tick labels
    else:
        p = x_for_chroms(p, chroms, lengths, running_lengths, x_axis=True, full_x_axis=False)
    p.ygrid.grid_line_color = None
    if not label_y:
        p.yaxis.axis_label = None
    else:
        p.yaxis.axis_label = 'SV'
    p.outline_line_color = None
    p.xgrid.grid_line_color = None
    p.ygrid.grid_line_color = None
    p.yaxis.major_label_text_color = None
    p.yaxis.minor_tick_line_color = None
    p.yaxis.major_tick_line_color = None
    p.xaxis.minor_tick_line_color = None
    p.xaxis.major_tick_line_color = None
    p.toolbar.logo = None
    return p

#  =======================
#  Plot Upset plots
#  =======================

def rename_lancet(tool, library):
    '''
        Replace lancet without appending extra exomes
        '''
    if 'lancet*' in tool:
        return tool
    else:
        if library == 'WGS':
            return tool.replace('lancet', 'lancet*')
    return tool


def arrange_upset(upset_data, side_data, title,
                  color='red', sizing_mode='scale_width',
                  table_top=None, table_bottom=None,
                  library='WGS', internal=False):
    '''
        Make and organize panels in upset plot.
    '''
    if library == 'WGS':
        side_data['tool'] = [rename_lancet(tool, library) for tool in side_data.tool]
        upset_data['caller_description'] = [rename_lancet(caller_description, library) for caller_description in upset_data.caller_description]
    dots = plot_dot(upset_data, side_data, library=library)
    side = plot_upside(side_data,
                       dots=dots)
    top = plot_uptop(upset_data,
                     dots=dots, color=color,
                     internal=internal)
    left_top = title_plot(title, side, top)
    p = gridplot([[left_top, top, table_top],
                  [side, dots, table_bottom]],
                 sizing_mode=sizing_mode,
                 toolbar_options={'logo': None})
    return p



# plot bars
def plot_uptop(upset_data, dots,
               color='red', internal=False):
    pd.set_option('display.max_columns', None)
    source = ColumnDataSource(upset_data)
    p = figure(x_range=dots.x_range,
               tools=[],
               plot_height=300,
               plot_width=300)
    if 'counts_pass_filter' in upset_data.columns:
        upset_data['callQ'] = 'High confidence'
        upset_data['hover_counts'] = upset_data['counts_high_confidence']-upset_data['counts_bottom']
        source = ColumnDataSource(upset_data)
        high_confidence = p.vbar(x='caller_description', width=0.5, source=source,
               top='counts_high_confidence', bottom='counts_bottom',
               alpha=1, color=color)
        upset_data['callQ'] = 'Low confidence'
        upset_data['hover_counts'] = upset_data['counts_all_somatic']-upset_data['counts_all_somatic_bottom']
        source = ColumnDataSource(upset_data)
        low_confidence = p.vbar(x='caller_description', width=0.5, source=source,
              top='counts_all_somatic', bottom='counts_all_somatic_bottom',
              alpha=0.5, color=color)
        if internal:
            upset_data['callQ'] = 'NYGC rejected'
            upset_data['hover_counts'] = upset_data['counts_pass_filter']-upset_data['counts_all_somatic']
            source = ColumnDataSource(upset_data)
            nygc_rejected = p.vbar(x='caller_description', width=0.5, source=source,
                  top='counts_pass_filter', bottom='counts_all_somatic',
                  alpha=0.20, color=color)
            legend = Legend(items=[
                                 ('NYGC rejected',   [nygc_rejected]),
                                 ('Low confidence',   [low_confidence]),
                                 ('High confidence',   [high_confidence]),
                                 ], location=(0, 0))
        else:
            legend = Legend(items=[
                                   ('Low confidence',   [low_confidence]),
                                   ('High confidence',   [high_confidence]),
                                   ], location=(0, 0))
    else:
        upset_data['callQ'] = 'High confidence'
        upset_data['hover_counts'] = upset_data['counts_high_confidence']-upset_data['counts_high_confidence_bottom']
        source = ColumnDataSource(upset_data)
        high_confidence = p.vbar(x='caller_description', width=0.5, source=source,
               top='counts_high_confidence', bottom='counts_high_confidence_bottom',
               alpha=1, color=color)
        upset_data['callQ'] = 'Low confidence'
        upset_data['hover_counts'] = upset_data['counts_all_somatic']-upset_data['counts_all_somatic_bottom']
        source = ColumnDataSource(upset_data)
        low_confidence = p.vbar(x='caller_description', width=0.5, source=source,
              top='counts_all_somatic', bottom='counts_all_somatic_bottom',
              alpha=0.5, color=color)
        legend = Legend(items=[('Low confidence',   [low_confidence]),
                             ('High confidence',   [high_confidence]),
                             ], location=(0, 0))
    TOOL_TIPS = [('CallQ', '@callQ'),
                 ('Counts', '@hover_counts')]
    hover = HoverTool(tooltips=TOOL_TIPS)
    p.add_tools(hover)
    p.add_layout(legend, 'above')
    p.legend.orientation = 'horizontal'
    p.legend.label_text_font_size = "7pt"
    p.xgrid.grid_line_color = None
    p.ygrid.grid_line_color = None
    p.xaxis.major_label_text_font_size = '0pt'  # turn off x-axis tick labels
    p.xaxis.major_tick_line_color = None  # turn off x-axis major ticks
    p.xaxis.minor_tick_line_color = None  # turn off x-axis minor ticks
    p.toolbar.logo = None
    p.toolbar_location = None
    p.toolbar.logo = None
    return p


def title_plot(title, side_plot, top_plot):
    '''
        Create a blank plot to hold the bokeh title.
    '''
    p = figure(x_range=side_plot.x_range,
               y_range=top_plot.y_range,
               plot_width=300,
               tools=[],
               title=title,
               plot_height=300)
    p.yaxis.visible = False
    p.xaxis.visible = False
    p.toolbar.logo = None
    p.toolbar_location = None
    p.xgrid.grid_line_color = None
    p.ygrid.grid_line_color = None
    p.outline_line_color = None
    return p


def plot_upside(side_data, dots,
                color='red'):
    side_data['counts_bottom'] = 0
    source = ColumnDataSource(side_data)
    p = figure(y_range=dots.y_range,
               tools=[],
               plot_width=300,
               plot_height=200)
    p.hbar(y='tool', height=0.5, source=source, left='counts',
           alpha=1, right='counts_bottom', color='#464E51')
#    if isinstance(support_side_data, pd.DataFrame):
#        p.hbar(y='tool', height=0.5, source=source, left='supported_counts',
#               alpha=0.5, right='supported_counts_bottom', color=color)
    p.x_range = Range1d(max(side_data.counts) + max(side_data.counts) * 0.1 , 0)
    TOOL_TIPS = [('Count', '@counts'),
                 ('Callers', '@tool')]
    hover = HoverTool(tooltips=TOOL_TIPS)
    p.add_tools(hover)
    p.xgrid.grid_line_color = None
    p.ygrid.grid_line_color = None
    p.yaxis.major_label_text_font_size = '0pt'  # turn off y-axis tick labels
    p.yaxis.major_tick_line_color = None  # turn off y-axis major ticks
    p.yaxis.minor_tick_line_color = None  # turn off y-axis minor ticks
    p.toolbar.logo = None
    p.toolbar_location = None
    return p


def make_upset_legend(title, plot_colors=Colors()):
    '''
        Make legend for upset plots.
    '''
    figure_table = {' ' : [0.2,
                           0.5,
                           1],
        'Confidence' : ['NYGC rejected',
                        'Low confidence',
                        'High confidence']}
    table_data = pd.DataFrame(figure_table)
    rows = 4
    columns = 2
    tops = []
    bottoms = []
    lefts = []
    rights = []
    colors=[]
    xs = []
    ys = []
    circ_alpha = []
    bold_xs = []
    bold_ys = []
    texts = []
    bold_texts = []
    color_rows = (['white', '#F5F5F5'] * int(rows / 2))
#    color_rows = (['white', '#F5F5F5'] * int(rows / 2)) + ['white']
    # fill table
    for row in range(rows):
        upper_row = -row
        lower_row = -row - 1
        for col in range(columns):
            if row == 0 or col == 1:
                if row == 0:
                    text = table_data.columns[col]
                else:
                    text = table_data.iloc[row - 1, col]
                if row == 0 or col == 1:
                    bold_texts.append(text)
                    bold_xs.append(col + 0.5)
                    bold_ys.append(upper_row - 0.5)
            else:
                xs.append(col + 0.5)
                ys.append(upper_row - 0.5)
                circ_alpha.append(table_data.iloc[row - 1, col])
            colors.append(color_rows[row])
            tops.append(upper_row)
            bottoms.append(lower_row)
            lefts.append(col)
            rights.append(col + 1)
    p = figure(x_range=(0, columns),
               y_range=(-rows, 0),
               plot_width=600,
               plot_height=400,
               tools=[],
               title=title)
    p.quad(top=tops, bottom=bottoms, left=lefts,
           right=rights, color=colors)
    p.text(bold_xs, bold_ys, text=bold_texts,
           text_baseline="middle", text_color="#282828",
           text_align="center", text_font_style='bold')
    p.circle(xs, ys, color=plot_colors.overall,
             size=30, alpha=circ_alpha, line_alpha=0)
    p.yaxis.visible = False
    p.xaxis.visible = False
    p.toolbar.logo = None
    p.toolbar_location = None
    return p


def plot_dot(upset_data, side_data, color='red', library='WGS'):
    '''
        Plot dots in upset plot
    '''
    sort_side_data = side_data.sort_values(by=['counts'], ascending=False).copy()
    ys = []
    xs = []
    ys_all = []
    xs_all = []
    # all lines
    y_pairs = []
    x_pairs = []
    for callers in upset_data.relevant_callers:
        named_callers = tuple([rename_lancet(tool, library) for tool in callers])
        new_y_pairs = [x for x in itertools.combinations(named_callers, 2)]
        y_pairs += new_y_pairs
        x_pairs += [[','.join(named_callers), ','.join(named_callers)] for i in range(len(new_y_pairs))]
    # all points
    for callers in upset_data.relevant_callers:
        named_callers = tuple([rename_lancet(tool, library) for tool in callers])
        for caller in side_data.tool:
            ys_all.append(caller)
            xs_all.append(','.join(named_callers))
    # matches
    for callers in upset_data.relevant_callers:
        named_callers = tuple([rename_lancet(tool, library) for tool in callers])
        for caller in named_callers:
            ys.append(caller)
            xs.append(','.join(named_callers))
    p = figure(y_range=sort_side_data.tool,
               x_range=upset_data.caller_description,
               plot_width=300,
               plot_height=200,
               tools=[],
               toolbar_location=None)
    # all
    data = pd.DataFrame({'tool' : ys_all,
                         'tools' : xs_all})
    source = ColumnDataSource(data)
    p.circle(y='tool', x='tools',
             size=11,
             line_alpha=0,
             source=data, color = "#e3e3e4") # grey
    # connections
    connects = pd.DataFrame({'x_pairs' : x_pairs,
                         'y_pairs' : y_pairs})
    source = ColumnDataSource(connects)
    p.multi_line('x_pairs', 'y_pairs', source=source,
                 color='#464E51', line_width=3)
    # matches
    data = pd.DataFrame({'tool' : ys,
                         'tools' : xs})
    source = ColumnDataSource(data)
    p.circle(y='tool', x='tools',
             size=11,
             line_alpha=0,
             source=data, color='#464E51')
    p.xgrid.grid_line_color = None
    p.ygrid.grid_line_color = None
    p.xaxis.major_label_text_color = None
    p.xaxis.major_tick_line_color = None  # turn off x-axis major ticks
    p.xaxis.minor_tick_line_color = None  # turn off x-axis minor ticks
    p.toolbar.logo = None
    p.toolbar_location = None
    return p


#def plot_indels(pass_data):
#    side_data['tool'] = [tool.replace('lancet', 'lancet exome') for tool in side_data.tool]
#    side_data['counts_bottom'] = 0
#    if isinstance(support_side_data, pd.DataFrame):
#        side_data['supported_counts'] = support_side_data.counts.copy()
#        side_data['supported_counts_bottom'] = side_data.counts.copy()
#        side_data['supported_counts_top'] = side_data.supported_counts + side_data.counts
#        side_data = side_data.fillna(0).copy()
#    source = ColumnDataSource(side_data)
#    p = figure(y_range=dots.y_range,
#               tools=[],
#               plot_width=250,
#               plot_height=100)
#               p.hbar(y='tool', height=0.5, source=source, left='counts',
#                      alpha=1, right='counts_bottom', color=color)
#               if isinstance(support_side_data, pd.DataFrame):
#                   p.hbar(y='tool', height=0.5, source=source, left='supported_counts',
#                          alpha=0.5, right='supported_counts_bottom', color=color)
               #    if support_side_data:
#        source = ColumnDataSource(unsupport_side_data)
#        p.hbar(y='tool', height=0.5, source=source, left='counts',
#               alpha=1, right=0, color=color)
#    p.x_range = Range1d(max(side_data.counts) + max(side_data.counts) * 0.1 , 0)
#TOOL_TIPS = [('Count', '@counts'),
#             ('Callers', '@tool')]
#hover = HoverTool(tooltips=TOOL_TIPS)
#p.add_tools(hover)
#p.xgrid.grid_line_color = None
#    p.ygrid.grid_line_color = None
#    p.yaxis.major_label_text_font_size = '0pt'  # turn off y-axis tick labels
#    p.yaxis.major_tick_line_color = None  # turn off y-axis major ticks
#    p.yaxis.minor_tick_line_color = None  # turn off y-axis minor ticks
#    p.toolbar.logo = None
#    p.toolbar_location = None
#    return p



