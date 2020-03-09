import pandas as pd
import numpy as np
import pysam
import itertools
import prep
import os
import sys
import json
import re
import plot
from collections import OrderedDict

import plotly.offline as po
import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import SubplotRef
from plotly import tools
from plotly.subplots import make_subplots
import colorlover as cl
import logging as log


def set_height(data=False, count=False):
    '''
        Adjust plot height
        len(data.sample_id.unique()) * 20 + 25
    '''
    if count:
        height = (count * 30) + 25
    else:
        height = (len(list(data.columns)) * 30) + 25
#    height = axis_len * 50
    if height < 150:
        return 150
    return height

def add_plots(main_fig, sub_fig, row, col, legendgroup='default', showlegend=True):
    '''
        Add subplots to plots
    '''
    for trace in sub_fig.data:
        trace['legendgroup'] = legendgroup
        trace['showlegend'] = showlegend
        main_fig.add_trace(trace,
                           row=row, col=col)
    main_fig_legend = main_fig.layout.legend.to_plotly_json()
    sub_fig_legend = sub_fig.layout.legend.to_plotly_json()
#    quick_join = {**main_fig_legend, **sub_fig_legend}
#    conflicting = set(main_fig_legend.keys()).intersection(set(sub_fig_legend.keys()))
#    for feature in conflicting:
#        print(feature)
#        # fig.layout.legend['tracegroupgap']
#        pass
    return main_fig


def style_hover(fig, template='%{x}', hovermode='y', textposition='outside'):
    '''
        change hover style to earlier version of hover.
        'hoverlabel': {'namelength': 0},
        'hovertemplate': ('<b>%{hovertext}</b><br><br>too' ... 'stomdata[0]}<br>sample_id=%{y}'),
        'hovertext': array(['lancet', 'lancet', 'lancet', 'lancet', 'lancet', 'lancet', 'lancet', 'lancet', 'lancet', 'lancet', 'lancet', 'lancet'], dtype=object),
    '''
    for trace in fig.data:
        draft_template = trace.hovertemplate # unused currently
        trace.legendgroup = trace.legendgroup.split('=')[-1] # legend name and clear hovername
        trace.name = trace.name.split('=')[-1]
        trace.hoverlabel['namelength'] = -1
        trace.hovertemplate = template # hover text
        try:
            trace.textposition = textposition
        except ValueError:
            pass
            # allowed = ['top left', 'top center', 'top right', 'middle left',
            #           'middle center', 'middle right', 'bottom left', 'bottom center', 'bottom right']
        fig.layout.hovermode = hovermode
        fig = style_plot(fig)
    return fig


def style_plot(fig):
    '''
        Set standard layout.
    '''
    fig.update_layout(template='plotly_white', margin=dict(l=5,r=5,t=25,b=15))
    return fig

class CNV_plot():
    '''Plot CNVs accross all samples'''

    def __init__(self, cnv_data, running_lengths, chroms,
                 amp_threshold=0.2, del_threshold=-0.235,
                 high_amp_threshold=0.584, deep_del_threshold=-1.0):
        self.high_amp_threshold = high_amp_threshold
        self.amp_threshold = amp_threshold
        self.del_threshold = del_threshold
        self.deep_del_threshold = deep_del_threshold
        self.cnv_data = cnv_data
        self.running_lengths = running_lengths
        self.chroms = chroms
        self.plot_colors = plot.Colors()
        self.fig = self.plot()
    
    def plot(self):
        '''
            draft plot for all CNVs.
        '''
        hover_data = ['coordinates', 'log2_hover', 'kind', 'Cancer_census_tier1_wrap']
        color_continuous_scale = self.compose_color_scale()
#        color_continuous_scale = self.compose_color_scale_discrete()
        color_discrete_map = {'HIGH AMP' : self.plot_colors.high_amplification,
                                'AMP' : self.plot_colors.amplification,
                                'neutral' : 'white',
                                'DEL' : self.plot_colors.deletion,
                                'DEEP DEL' : self.plot_colors.deep_deletion,
                                'UNMEASURED' : 'grey'
                                }
        if len(self.cnv_data.sample_id.unique()) < 6:
            height = len(self.cnv_data.sample_id.unique()) * 100
            fig_log = px.bar(self.cnv_data, x="length", y="sample_id", color='log2', orientation='h',
                             hover_data=hover_data,
                             hover_name='sample_id',
                             height=height,
                             barmode='relative',
                             color_continuous_scale=color_continuous_scale)
#                             color_discrete_map=color_discrete_map)
        else:
            fig_log = px.bar(self.cnv_data, x="length", y="sample_id", color='log2', orientation='h',
                             hover_data=hover_data,
                             hover_name='sample_id',
                             barmode='relative',
                             color_continuous_scale=color_continuous_scale)
#                             color_discrete_map=color_discrete_map)
        fig_log.update_traces(marker_line_width=0)
        # add secondary yaxis
        fig_log._grid_str = 'This is the format of your plot grid:\n[ (1,1) x,y,y2 ]\n'
        fig_log._grid_ref = [[(SubplotRef(subplot_type='xy', layout_keys=('xaxis', 'yaxis'),
                                          trace_kwargs={'xaxis': 'x', 'yaxis': 'y'}),
                               SubplotRef(subplot_type='xy', layout_keys=('xaxis', 'yaxis2'),
                                          trace_kwargs={'xaxis': 'x', 'yaxis': 'y2'}))]]
        fig_log._layout['yaxis2'] = {'anchor': 'x', 'overlaying': 'y', 'side': 'right'}
        fig_log.layout['yaxis2'] =  {'anchor': 'x', 'overlaying': 'y', 'side': 'right'}
        # add lines
        for i, start in enumerate(self.running_lengths[:-1]):
            fig_log.add_trace(self.add_lines(x=start), secondary_y=True)
        # format lines
        fig_log.layout['yaxis2']['range'] = [0.1, 0.9]
        # format chrom axis
        centers = []
        for i, length in enumerate(self.running_lengths[:-1]):
            centers.append(length + ((self.running_lengths[i + 1] - length)/float(2)))
        template='<b>%{hovertext}</b><br>Coordinates: %{customdata[0]}<br>Log2: %{customdata[1]}<br>Kind: %{customdata[2]}<br>CGC: %{customdata[3]}'
        fig_log = style_hover(fig_log, template=template, hovermode='closest')
        fig_log.layout['xaxis']['tickvals'] = centers
        fig_log.layout['xaxis']['ticktext'] = self.chroms
        fig_log.layout['xaxis']['tickfont']['size'] = 8
#        fig_log.layout['yaxis']['tickfont']['size'] = 10
        fig_log.layout['yaxis']['showticklabels'] = False
        fig_log.layout['yaxis2']['showticklabels'] = False
        fig_log.layout['xaxis']['showspikes'] = True
        fig_log.layout['xaxis']['spikethickness'] = 1
        fig_log.layout['xaxis']['spikesnap'] = 'cursor'
        fig_log.layout['xaxis']['spikemode'] = 'across'
        # format bars
        fig_log.layout['bargap'] = 0.0
        # format plot
        fig_log.layout.plot_bgcolor = 'white'
        fig_log.update_yaxes(title_text='')
        fig_log.update_xaxes(title_text='Genomic position')
        fig_log.update_layout(xaxis_showgrid=False,
                              yaxis_showgrid=False,
                              showlegend=False)
        return fig_log
        
    def compose_color_scale_discrete(self):
        '''Create list of tuples with the threshold and its color on the CNV plot'''
        # find location
        self.high_amplification = self.get_colorscale(log2=self.high_amp_threshold)
        self.amplification = self.get_colorscale(log2=self.amp_threshold)
        self.neutral = self.get_colorscale()
        self.deletion = self.get_colorscale(log2=self.del_threshold)
        self.deep_deletion = self.get_colorscale(log2=self.deep_del_threshold)
        scale = [[0, self.plot_colors.deep_deletion],
                 [self.deep_deletion, self.plot_colors.deep_deletion],
                 [self.deep_deletion, self.plot_colors.deletion],
                 [self.deletion, self.plot_colors.deletion],
                 [self.deletion, 'white'],
                 [self.amplification, 'white'],
                 [self.amplification, self.plot_colors.amplification],
                 [self.high_amplification, self.plot_colors.amplification],
                 [self.high_amplification, self.plot_colors.high_amplification],
                 [1, self.plot_colors.high_amplification]]
        if self.deletion < 0:
            scale = scale[2:]
            scale[0][0] = 0.0
        elif self.deep_deletion < 0:
            scale = scale[1:]
            scale[0][0] = 0.0
        if self.amplification > 1:
            scale = scale[:-2]
            scale[-1][0] = 1.0
        elif self.high_amplification > 1:
            scale = scale[:-1]
            scale[-1][0] = 1.0
        return scale
    
    def compose_color_scale(self):
        '''Create list of tuples with the threshold and its color on the CNV plot'''
        self.high_amplification = self.get_colorscale(log2=self.high_amp_threshold)
        self.amplification = self.get_colorscale(log2=self.amp_threshold)
        self.almost_amplification = self.get_colorscale(log2=self.amp_threshold - 0.010)
        self.neutral = self.get_colorscale()
        self.almost_deletion = self.get_colorscale(log2=self.del_threshold + 0.010)
        self.deletion = self.get_colorscale(log2=self.del_threshold)
        self.deep_deletion = self.get_colorscale(log2=self.deep_del_threshold)
#        scale = [[0, '#223256'], #dark deep del
#                 [self.deep_deletion, self.plot_colors.deep_deletion], # 0.584
#                 [self.deletion, self.plot_colors.deletion], # -0.235
#                 [self.almost_deletion, '#FFFEF2'], # white -0.225
#                 [self.neutral, 'white'], # 0
#                 [self.almost_amplification, '#FFFEF2'], #  white 0.19
#                 [self.amplification, self.plot_colors.amplification], # 0.2
#                 [self.high_amplification, self.plot_colors.high_amplification], #0.584
#                 [1, '#440A0A']] # dark high amp
#        scale = [[0, '#223256'], #dark deep del
#                 [self.deep_deletion, self.plot_colors.deep_deletion], # 0.584
#                 [self.deletion - 0.010, self.plot_colors.deletion], # -0.245
#                 [self.deletion - 0.001, self.plot_colors.deletion], # -0.234
#                 [self.deletion, '#F0F4FC'], # -0.235
#                 [self.almost_deletion, 'white'], # white -0.225
#                 [self.almost_amplification, 'white'], #  white 0.19
#                 [self.amplification, '#FEEFEF'], # 0.2
#                 [self.amplification + 0.001, self.plot_colors.amplification], # 0.201
#                 [self.amplification + 0.010, self.plot_colors.amplification], # 0.210
#                 [self.high_amplification, self.plot_colors.high_amplification], #0.584
#                 [1, '#440A0A']] # dark high amp
        scale = [[0, '#223256'], #dark deep del
                 [self.deep_deletion, self.plot_colors.deep_deletion], # 0.584
                 [self.deletion - 0.010, self.plot_colors.deletion], # -0.245
                 [self.deletion - 0.0001, self.plot_colors.deletion], # -0.234
                 [self.deletion, '#F0F4FC'], # -0.235
                 [self.deletion + 0.0001, 'white'], # -0.235
                 [self.amplification - 0.0001, 'white'], #  white 0.19
                 [self.amplification, '#FEEFEF'], # 0.2
                 [self.amplification + 0.0001, self.plot_colors.amplification], # 0.201
                 [self.amplification + 0.010, self.plot_colors.amplification], # 0.210
                 [self.high_amplification, self.plot_colors.high_amplification], #0.584
                 [1, '#440A0A']] # dark high amp
        if self.deep_deletion < 0:
             scale = scale[1:]
             scale[0][0] = 0.0
        if self.high_amplification > 1:
            scale = scale[:-1]
            scale[-1][0] = 1.0
        return scale

    def get_colorscale(self, log2=0.0):
        '''Find midpoint'''
        max_value = self.cnv_data.log2.max()
        min_value = self.cnv_data.log2.min()
        co_range = max_value - min_value
        dist_from_min = log2 - min_value
        return dist_from_min / co_range

    def add_lines(self, x):
        ''' add dashed lines between chroms'''
        line_data = pd.DataFrame({'x' : [x, x],
                                 'y': [0.0, 1.0]})
        line = px.line(line_data, x="x", y="y", width=10,
                       color_discrete_sequence=['grey'])
        line.data[0]['line']['dash'] = 'dash'
        line.data[0]['line']['width'] = 0.5
        line.update_traces(hovertemplate=None,
                           hoverinfo='skip'
                           )
        return line.data[0]



def plot_vaf(data, pair_names, count, format):
    '''
        Plot VAF distribution for each sample_id
        Susample (except for projects with too few variants to subsample).
    '''
    try:
        data = data.sample(n=30000, random_state=1)
    except ValueError:
        pass
    if format == 'full':
        height = set_height(data=data) * 2.5
    else:
        height = set_height(count=count)
    layout = go.Layout(
                       barmode='group',
                       paper_bgcolor='rgba(0,0,0,0)',
                       plot_bgcolor='rgba(0,0,0,0)',
                       height=height,
                       yaxis=go.layout.YAxis(
                                             automargin=True,
                                             title=go.layout.yaxis.Title(text='')
                                             ),
                       xaxis=go.layout.XAxis(
                                             title=go.layout.xaxis.Title(text='VAF (%)')
                                             ),
                       legend=go.layout.Legend(traceorder="normal")
                       )
    data_list = []
#    colors = cl.scales['8']['qual']['Set3']
#    scale = cl.scales['9']['div']['Spectral']
    scale = ['rgb(213,62,79)', 'rgb(244,109,67)', 'rgb(253,174,97)', 'rgb(254,224,139)', 'rgb(171,221,164)', 'rgb(102,194,165)', 'rgb(50,136,189)']
    colors = cl.interp(scale, len(data.columns))
    tmp_pair_names = list(pair_names)
    tmp_pair_names.reverse()

    for i, individual in enumerate(tmp_pair_names):
        x = [round(x, 2) for x in data[individual]]
        y = [individual] * len(x)
        band = go.Violin(x=x,
                         name=individual,
                         hovertext=individual,
                         box_visible=False,
                         meanline_visible=False,
                         points="all",
                         orientation='h',
                         line_color=colors[i],
                         hoverinfo='x+text',
                         hovertemplate = '%{hovertext}, %{x:.2f} %',
                         showlegend=False,
                         hoveron='points+kde')
        data_list.append(band)
    fig = go.Figure(data=data_list, layout=layout)
    fig.update_xaxes(range=[0, 101])
    fig.update_traces(side='positive', width=3, points=False) # turn off to create violin plots
    fig.update_layout(margin=dict(t=25,b=15,r=250), xaxis_zeroline=False)
    fig = compress_fig(fig, format, axis_type='yaxis')
    fig.layout['yaxis']['tickfont']['size'] = 8
    return fig


def plot_signatures(data, sample_ids, count, format):
    '''
        Plot stacked barplot that shows the
        contribution of a signature to the variants
        for each sample_id
    '''
    colors = ["#32af2a","#7e25a7","#8eba00",
              "#b578ff","#01db79","#d94fd1",
              "#70dba1","#ff2b80","#018e72",
              "#ff59c6","#ffb62b","#036ee7",
              "#807800","#8398ff","#d21c25",
              "#00abc1","#ce003c","#c5cc7e",
              "#970f83","#59541d","#b599ff",
              "#885200","#424b9b","#ff8d6c",
              "#723d85","#8f3610","#ff8fd8",
              "#aa004d","#de99b5","#ff7486"]
    color_discrete_map = dict(zip(data.signature.unique(), colors))
    if format == 'full':
        height = set_height(count=len(data.sample_id.unique()))
    else:
        height = set_height(count=count)
    fig = px.bar(data, x='contribution', y='sample_id',
                 category_orders={'sample_id': sample_ids},
                 orientation='h',
                 color='signature',
                 template='plotly_white',
                 hover_name='signature',
                 hover_data=['contribution'],
                 color_discrete_map=color_discrete_map,
                 labels={'contribution' : 'Contribution'})
    fig = style_hover(fig, template='%{x} %')
    fig.update_yaxes(title_text='')
    fig.update_layout(height=height)
    fig.update_layout(margin=dict(t=40,b=25), xaxis_zeroline=False)
    fig.layout['xaxis']['fixedrange'] = True
    fig.layout['yaxis']['fixedrange'] = True
    fig.update_traces(marker_line_width=0)
    fig = compress_fig(fig, format, axis_type='yaxis',
                       keep_label_width=True)
    fig.layout['yaxis']['tickfont']['size'] = 8
    return fig


def plot_substitutions(data, mutsig_dict,
                       substitutions):
    '''
        Plot stacked barplot that shows SNVs by substition
        for each sample_id
    '''
    layout = {
        'xaxis': {'title': 'Sample'},
        'yaxis': {'title': 'Count'},
        'barmode' : 'stack',
        'title': 'SNV counts per sample',
    }
    data_list = []
    for sub in data.index:
        y = data.loc[sub]
        x = data.columns
        band = go.Bar(x=x,
                      y=y,
                      name=sub,
                      hoverinfo='name',
                      marker={'color' : mutsig_dict[sub]},
                      hovertemplate = '<i>Count</i>: %{y}',
                      showlegend = True)
        data_list.append(band)
    fig = go.Figure(data=data_list, layout=layout)
    return fig


def plot_confidence(data, sample_ids):
    '''
        Confidence plots
    '''
    if isinstance(data, type(None)):
        return None
    plot_colors = plot.Colors()
    data = data.sort_values(by=['confidence'], ascending=True) # order by ['HighConfidence', 'LowConfidence']
    fig = px.bar(data, x='count', y='sample_id',
                 facet_col='call_type',
                 category_orders={'sample_id': sample_ids},
                 orientation='h',
                 color='confidence',
                 template='plotly_white',
                 hover_name='confidence',
                 hover_data=['count'],
                 color_discrete_map={'HighConfidence': plot_colors.high_overall,
                 'LowConfidence':plot_colors.low_overall},
                 labels={'count' : 'Variant count'})
    if len(sample_ids) > 15:
        template = '<b>Sample:</b> %{y}<br><b>Count:</b> %{x}'
    else:
        template = '<b>Count:</b> %{x}'
    fig = style_hover(fig, template=template)
    height = set_height(data=data) * 0.60
    fig.update_traces(marker_line_width=0)
    fig.update_layout(barmode='stack', height=height)
    fig.layout['xaxis']['fixedrange'] = True
    fig.layout['yaxis']['fixedrange'] = True
    fig.layout['yaxis']['tickfont']['size'] = 8
    return fig


def plot_tool(data, bad_callers, sample_ids):
    '''
        Plots all non-excluded tools in a dataset
    '''
    plot_colors = plot.Colors()
    tool_colors = plot.Colors().tool_colors
    fig = px.bar(data, x='count', y='sample_id',
                 category_orders={'sample_id': sample_ids},
                 orientation='h',
                 hover_name='tool',
                 hover_data=['count'],
                 template='plotly_white',
                 barmode='group',
                 color_discrete_map=tool_colors,
                 color='tool',
                 labels={'count' : 'Variant count'})
    fig.update_yaxes(title_text='')
    fig = style_hover(fig, hovermode='closest')
    return fig


def plot_insert_size(data):
    plot_colors = plot.Colors()
    data = data.drop_duplicates()
    fig = px.line(data, x='insert_size', y='All_Reads.fr_count',
                  template='plotly_white',
                  line_group='sample_id',
                  hover_name='sample_id',
                  hover_data=['median'],
                  color='sample_type',
                  color_discrete_map={'tumor': plot_colors.tumor, 'normal': plot_colors.normal},
                  labels={'insert_size': 'Insert size (bp)', 'All_Reads.fr_count': 'Density'},
                  render_mode='svg'
                 )
    fig = style_hover(fig, template='<b>%{hovertext}</b><br>Median: %{customdata[0]}', textposition='middle right', hovermode='closest')
    fig.update_traces(line=dict(width=1))
    return(fig)


def plot_quality(data):
    '''
        Plot base quality by cycle
    '''
    plot_colors = plot.Colors()
    data = data.drop_duplicates()
    fig = px.line(data, x='CYCLE', y='MEAN_QUALITY',
                  template='plotly_white',
                  line_group='sample_id',
                  hover_name='sample_id',
                  color='sample_type',
                  color_discrete_map={'tumor': plot_colors.tumor, 'normal': plot_colors.normal},
                  labels={'CYCLE': 'Cycle', 'MEAN_QUALITY': 'Quality'},
                  render_mode='svg'
                 )
    fig = style_hover(fig, template='<b>%{hovertext}</b>', textposition='middle right', hovermode='closest')
    fig.update_traces(line=dict(width=1))
    return(fig)


def plot_flagstat(data):
    plot_colors = plot.Colors()
    data = data.drop_duplicates()
    fig = px.box(data,
                 x='flagstat',y='value',
                 points='all',
                 color_discrete_sequence=[plot_colors.overall],
                 range_y = [0, 100],
                 template='plotly_white',
                 hover_name='sample_ids'
                )
    for trace in fig.data:
        trace.hovertemplate = '<b>%{hovertext}</b><br>Value: %{y:.2f}' # hover text  
        fig.layout.hovermode = 'closest'
        trace.hoveron = 'points'
        trace.pointpos = 0
        trace.jitter = 0.8
    fig.update_layout(margin=dict(t=10,b=10), height = 350)
    return(fig)


def plot_coverage(data, sample_ids):
    '''
        Plot results from GATK(formerly Picard) CollectWgsMetrics for WGS.
        Plot results from GATK(formerly Picard) HsMetrics for Exome.
    '''
    plot_colors = plot.Colors()
    data = data.drop_duplicates(subset=['sample_id'])
    fig = px.bar(data, x='mean_cov', y='sample_id',
                 category_orders={'sample_id': sample_ids},
#                 title='Coverage',
                 orientation='h',
                 template='plotly_white',
                 color='sample_type',
                 hover_name='sample_id',
                 color_discrete_map={'tumor': plot_colors.tumor, 'normal': plot_colors.normal},
                 labels={'sample_id':'Sample', 'mean_cov':'Mean coverage'}
                )
    template = '<b>Sample:</b> %{hovertext}<br><b>Cov:</b> %{x:.2f}'
    fig = style_hover(fig, hovermode='closest', template=template)
    height = set_height(count=(len(data.sample_id.unique()) * 2))
    fig.update_layout(height=height)
    fig.layout['xaxis']['fixedrange'] = True
    fig.layout['yaxis']['fixedrange'] = True
    return(fig)


def fix_size(fig, count):
    '''
        Reduce size accross the board as the sample count increases
        '''
    scale = 10.0/(count + 5)
    for index in range(len(fig.data[0]['marker']['size'])):
        fig.data[0]['marker']['size'][index] *= scale
    return fig


def plot_concordance(data, columns):
    '''
        Plot tumor tumor or tumor normal concordance plots.
    '''
    plot_colors = plot.Colors()
    # color_continuous_scale = ['#AED6F1', plot_colors.overall],
    fig = px.scatter(data, x="second_sample", y="first_sample",
                     template='plotly_white',
                     size="concordance",
                     title="Concordance",
                     hover_name='concordance',
                     color="concordance",
                     color_continuous_scale = ['#AED6F1', '#0080ff'],
                     labels={'first_sample': columns[0], 'second_sample': columns[1]} # customize axis label
                     )
    fig = fix_size(fig, count=len(data.first_sample.unique()))
    if len(data.second_sample) > 15:
        template = '<b>' + columns[0] + ':</b> %{y}<br><b>' + columns[1] + ':</b> %{x}<br><b>Concordance:</b> %{hovertext}'
    else:
        template = '<b>Concordance:</b> %{hovertext}'
    fig = style_hover(fig, hovermode='closest', template=template)
    height = set_height(count=(len(data.first_sample.unique())))
    fig.update_layout(height=height)
    # manually set?
#    fig.layout['coloraxis'].colorscale = ((0.0, '#C3E4ED'), (1.0, '#0080ff'))
    return(fig)


def plot_mantis(data, pair_ids):
    '''
        Make plot of MSI status. Must plot from the version with the final adjusted threshold.
    '''
    plot_colors = plot.Colors()
    fig = px.bar(data, x='filler', y='sample_id',
                 category_orders={'sample_id': pair_ids},
                 #                 title='Coverage',
                 orientation='h',
                 template='plotly_white',
                 color='MSI_Status',
                 hover_name='sample_id',
                 color_discrete_map={'Stable': plot_colors.non_msi,
                 'Unstable': plot_colors.msi},
                 labels={'sample_id': '', 'MSI_Score':'Instability score'}
                 )
    fig = style_hover(fig, hovermode='closest', template='%{y}')
    height = set_height(count=len(pair_ids))
    fig.update_layout(height=height, xaxis=dict(showticklabels=False))
    return fig


def plot_autocorr(data, sample_ids, library='WGS'):
    '''
        Plot autocorrelation for WGS projects. Adds a vertical line to indicate
        Autocorrelation threshhold. Note currently all autocorrelation is on WGS samples.
    '''
    plot_colors = plot.Colors()
    data = data.drop_duplicates(subset=['sample_id'])
    fig = px.bar(data, x='autocorrelation', y='sample_id',
                 category_orders={'sample_id': sample_ids},
                 orientation='h',
                 template='plotly_white',
                 color='sample_type',
                 range_x = [0, 0.15],
                 hover_name='sample_id',
                 color_discrete_map={'tumor': plot_colors.tumor, 'normal': plot_colors.normal},
                 labels={'sample_id':'Sample', 'autocorrelation':'Autocorrelation'}
                )
    if library == 'WGS':
        line_data = pd.DataFrame({'x' : [0.1] * len(sample_ids),
                                 'y': sample_ids,
                                 'threshold' : ['High autocorrelation'] * len(sample_ids)})
        line = px.line(line_data, x="x", y="y", hover_name='threshold')
        line = style_hover(line, hovermode='closest', template='High autocorrelation')
        fig.add_trace(line.data[0])
    template = '<b>Sample:</b> %{hovertext}<br><b>Autocorrelation:</b> %{x:.2f}'
    #fig = style_hover(fig, hovermode='closest', template=template)
    fig.update_layout(height=len(data.sample_id.unique()) * 20 + 25)
    fig.layout['xaxis']['fixedrange'] = True
    fig.layout['yaxis']['fixedrange'] = True
    return(fig)


class Sub_plots():
    '''
        Class to keep track of metadata about grid plots for plotly.
    '''
    def __init__(self, fig, rows, cols, nones):
        
        assert rows[0] == 1, 'Rows for plotly plots must start with 1'
        assert cols[0] == 1, 'Columns for plotly plots must start with 1'
        self.plot_colors = plot.Colors()
        self.fig = fig
        self.nones = nones # list of indices for missing figures
        self.data = self.fig.data
        self.layout = self.fig.layout
        self.rows = rows
        self.cols = cols
        self.map_axes()
        self.format_title()
    
    def insert_nones(self, axis_set):
        '''
            Insert None in location of missing fig
        '''
        for index in self.nones:
            axis_set.insert(index, None)
        return axis_set
    
    def map_axes(self):
        ''' Record axis names for quick lookups later'''
        axis_options = [trace['xaxis'] for trace in self.data]
        x_axis_set = self.insert_nones(list(OrderedDict.fromkeys(axis_options)))
        axis_options = [trace['yaxis'] for trace in self.data]
        y_axis_set = self.insert_nones(list(OrderedDict.fromkeys(axis_options)))
        self.axes = {}
        n = 0
        for i in self.rows:
            if not i in self.axes.keys():
                self.axes[i] = {}
            for j in self.cols:
                if y_axis_set[n] != None:
                    if not j in self.axes[i].keys():
                        self.axes[i][j] = {}
                    if not 'xaxis' in self.axes[i][j]:
                        self.axes[i][j]['xaxis'] = {}
                        self.axes[i][j]['yaxis'] = {}
                    short_y = y_axis_set[n]
                    short_x = x_axis_set[n]
                    self.axes[i][j]['xaxis']['axis'] = short_x[0] + 'axis' + short_x[1:]
                    self.axes[i][j]['yaxis']['axis'] = short_y[0] + 'axis' + short_y[1:]
                    self.axes[i][j]['xaxis']['short'] = short_x
                    self.axes[i][j]['yaxis']['short'] = short_y
                n += 1

    def order_axis(self, row, col, fig, axis_type='yaxis'):
        '''Order axis labels based on the original figure order'''
        axis = self.axes[row][col][axis_type]['axis']
        if 'categoryarray' in fig.layout[axis_type]:
            self.layout[axis]['categoryarray'] = fig.layout[axis_type]['categoryarray']
            self.layout[axis]['categoryorder'] = 'array'
        return self.layout

    def range_axis(self, row, col, fig, axis_type='yaxis'):
        '''Set axis range based on the original figure range'''
        axis = self.axes[row][col][axis_type]['axis']
        if 'range' in fig.layout[axis_type]:
            self.layout[axis]['range'] = fig.layout[axis_type]['range']
        if 'fixedrange' in fig.layout[axis_type]:
            self.layout[axis]['fixedrange'] = fig.layout[axis_type]['fixedrange']
        return self.layout

    def add_axis_label(self, row, col, title, axis_type):
        ''' Add a title to an axis based on row and col'''
        assert axis_type in ['xaxis', 'yaxis'], 'Axis choices are only xaxis or yaxis : ' + axis_type
        axis = self.axes[row][col][axis_type]['axis']
        self.layout[axis]['title'] = {'text' : title, 'font' : {'size': 10}}
        return self.layout
    
    def hide_axis_label(self, row, col, axis_type):
        ''' Hide axis labels for an axis based on row and col'''
        assert axis_type in ['xaxis', 'yaxis'], 'Axis choices are only xaxis or yaxis : ' + axis_type
        short_axis = self.axes[row][col][axis_type]['short']
        axis = self.axes[row][col][axis_type]['axis']
#        print('short_axis', short_axis)
#        print('matches', self.layout[axis]['matches'])
        self.layout[axis]['matches'] = short_axis # list axis to apply show rules to
        self.layout[axis]['showticklabels'] = False
        self.layout[axis]['title_text'] = ''
        return self.layout

    def format_title(self):
        ''' Set title format'''
        for i, x in enumerate(self.fig.layout['annotations']):
            self.layout['annotations'][i]['font'] = {'color' : self.plot_colors.overall}
        return self.layout



def compress_fig(fig, format, axis_type='yaxis', keep_label_width=False):
    '''
        Hide axis for
    '''
    if format == 'compress':
        if not keep_label_width:
            fig.layout[axis_type]['showticklabels'] = False
        else:
            fig.layout[axis_type]['tickfont']['color'] = 'white'
    elif format != 'full':
        log.error('format must be either compress or full not :' + format)
    return fig

def reorder_samples(bysample ,data, by, sample_list, ascending=False):
    '''
        return sample list sorted by magnitude 
    '''
    if not bysample:
        df = data.groupby('sample_id').sum()
        df[by] = df[by].astype(float)
        df.sort_values(by=by, inplace=True, ascending=ascending)
        sample_list_sort = df.index.tolist()
        #add any missing samples to sorted sample list
        sample_list_sort = sample_list_sort + list(set(sample_list).difference(sample_list_sort))
    else:
        sample_list_sort = sample_list
    return sample_list_sort
    
def join_plots(figs, names, count,
               xs, ys,
               format='full',
               shared_yaxes=False,
               yaxes=True, xaxes=False, showlegends=None,
               barmode='stack',
               col_widths=None,
               keep_label_width=False
              ):
    '''
        Join two plots side by side. names are a list
        of Figure titles. xs and ys are lists of axis titles.
        xs = [['x row 1 col 1', 'x row 1 col 2', 'x row 1 col 3'],
                ['x row 2 col 1', 'x row 2 col 2', 'x row 2 col 3']]
        ys = [['y row 1 col 1', 'y row 1 col 2', 'y row 1 col 3'],
                ['y row 2 col 1', 'y row 2 col 2', 'y row 2 col 3']]
    '''
    cols_count = len(xs[0])
    rows_count = len(xs)
    rows = list(range(1, rows_count + 1))
    cols = list(range(1, cols_count + 1))
    # set xaxes
    if not xaxes:
        xaxes = [['True' for j in cols] for i in cols]
    if showlegends == None:
        showlegends = [[True, True]] * rows_count
    if col_widths == None:
        main_fig = make_subplots(rows=rows[-1], cols=cols[-1],
                             shared_yaxes=shared_yaxes,
                             subplot_titles=names
                            )
    else:
        main_fig = make_subplots(rows=rows[-1], cols=cols[-1],
                                 shared_yaxes=shared_yaxes,
                                 subplot_titles=names, 
                                 column_widths=col_widths
                                )
    assert len(rows) == len(ys), 'Must have as many lists in ys as rows in xs'
    assert len(cols) == len(ys[0]), 'Must have sublists in ys as long as num of cols in xs'
    n = 0
    nones = []
    for i, row in enumerate(rows):
        for j, col in enumerate(cols):
            showlegend = showlegends[i][j]
            if figs[n] != None:
                main_fig = add_plots(main_fig, figs[n], row=row, col=col, showlegend=showlegend)
            else:
                nones.append(n)
            n += 1
    height = set_height(count=count) * len(rows)
    main_fig.update_layout(barmode=barmode, height=height)
    fig_info = Sub_plots(main_fig, rows=rows, cols=cols, nones=nones)
    #  =========================
    #  Customize multiplot axes
    #  =========================
    n = 0
    for i, row in enumerate(fig_info.rows):
        for j, col in enumerate(fig_info.cols):
            if figs[n] != None:
                fig_info.add_axis_label(row, col, title=xs[i][j], axis_type='xaxis')
                fig_info.add_axis_label(row, col, title=ys[i][j], axis_type='yaxis')
                fig_info.order_axis(row, col, fig=figs[n], axis_type='yaxis')
                fig_info.order_axis(row, col, fig=figs[n], axis_type='xaxis')
                fig_info.range_axis(row, col, fig=figs[n], axis_type='yaxis')
                fig_info.range_axis(row, col, fig=figs[n], axis_type='xaxis')
                if not shared_yaxes:
                    if not yaxes[i][j]:
                        fig_info.hide_axis_label(row, col, axis_type='yaxis')
                if not all(xaxes[i]):
                    if not xaxes[i][j]:
                        fig_info.hide_axis_label(row, col, axis_type='xaxis')
                if format == 'compress':
                    if not keep_label_width:
                        fig_info.hide_axis_label(row, col, axis_type='yaxis')
                    else:
                        fig.layout['yaxis']['tickfont']['color'] = 'white'
                elif format != 'full':
                    log.error('format must be either compress or full not :' + format)
            n += 1
    main_fig = style_plot(fig_info.fig)
    return main_fig


def plot_contamination(data, sample_ids, library='WGS'):
    ''' Plot conpair contamination results.
        If contamination is over 1% it is considered high.
        Plots conpair for matched samples and GATK for unmatched.
    '''
    plot_colors = plot.Colors()
    data = data.drop_duplicates(subset=['sample_id'])
    fig = px.bar(data, x='contamination', y='sample_id',
                 category_orders={'sample_id': sample_ids},
                 orientation='h',
                 template='plotly_white',
                 color='sample_type',
                 range_x = [0, 2],
                 hover_name='sample_id',
                 color_discrete_map={'tumor': plot_colors.tumor, 'normal': plot_colors.normal},
                 labels={'sample_id':'Sample', 'contamination':'contamination'}
                 )
    template = 'Sample:</b> %{hovertext}<br><b>Contamination: </b> %{x:.2f}'
#    fig.update_yaxes(title_text='Contamination', type='category', categoryorder='total ascending')
    fig = style_hover(fig, hovermode='closest', template=template)
    if library == 'WGS':
        line_data = pd.DataFrame({'x' : [1.0] * len(sample_ids),
                                 'y': sample_ids,
                                 'threshold' : ['High contamination'] * len(sample_ids)})
        line = px.line(line_data, x="x", y="y", hover_name='threshold')
        line = style_hover(line, hovermode='closest', template='High contamination')
        fig.add_trace(line.data[0])
    height = set_height(count=(len(data.sample_id.unique()) * 2))
    fig.update_layout(height=height)
    fig.layout['xaxis']['fixedrange'] = True
    fig.layout['yaxis']['fixedrange'] = True
    return(fig)

def plot_resources(data):
    data = data.applymap(lambda x: x.replace("'", ""))
    fig = go.Figure(data=[go.Table(
            header = dict(values=list(data.columns), align='left'),
            cells = dict(values=[data.Tool, data.Version], align='left')
        )])
    fig.update_layout(width=300)
    fig = style_plot(fig)
    return fig

def main():
    print('Plot Project from kancero')

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
