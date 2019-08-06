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


import plotly.offline as po
import plotly.graph_objects as go
import plotly.express as px
from plotly import tools
import colorlover as cl


def set_height(axis_len):
    '''
        Adjust plot height
    '''
    height = axis_len * 50
    if height < 500:
        return 500
    return height

def plot_vaf(data):
    '''
        Plot VAF distribution for each sample_id
    '''
    height = set_height(len(list(data.columns)))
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
    for i, individual in enumerate(data.columns):
        x = [round(x, 2) for x in data[individual]]
        y = [individual] * len(x)
        band = go.Violin(x=x,
                         name=individual,
                         box_visible=False,
                         meanline_visible=False,
                         points="all",
                         orientation='h',
                         line_color=colors[i],
                         hoverinfo='x+name',
                         hovertemplate = '%{x} %',
                         showlegend=False,
                         hoveron='kde')
        data_list.append(band)
    fig = go.Figure(data=data_list, layout=layout)
    fig.update_xaxes(range=[0, 101])
    fig.update_traces(side='positive', width=1.9, points=False) # turn off to create violin plots
#    fig.update_layout(showlegend=False)
    return fig


def plot_signatures(data):
    '''
        Plot stacked barplot that shows the
        contribution of a signature to the variants
        for each sample_id
    '''
    layout = {
        'xaxis': {'title': 'Contribution (%)'},
        'yaxis': {'title': '',
            'automargin' : True},
        'barmode' : 'stack',
    'legend' : go.layout.Legend(traceorder="normal")
    }
    data_list = []
#    colors = cl.scales['8']['qual']['Set2'] * 2
    colors = ['#D4CB92', '#50C9CE',
              '#72A1E5', '#9883E5',
              '#FCD3DE', '#E6E1C5',
              '#BCD3F2', '#554640'] * 2
    mock_trace = go.Bar(x=[None],
                        y=data.columns,
                        name='Signature',
                        orientation='h',
                        hoverinfo='name',
                        hovertemplate = '%{x} %',
                        marker={'color' : 'rgba(0, 0, 0, 0)'},
                        showlegend = True)
    data_list.append(mock_trace)
    for i, sig in enumerate(data.index):
        x = data.loc[sig] * 100
        y = data.columns
        band = go.Bar(x=x,
                      y=y,
                      name=sig,
                      hoverinfo='name',
                      orientation='h',
                      marker={'color' : colors[i]},
                      hovertemplate = '%{x} %',
                      showlegend = True)
        data_list.append(band)
    fig = go.Figure(data=data_list, layout=layout)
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
#                      '<br><b>Substitution</b>: %{sub}<br>',
                      showlegend = True)
        data_list.append(band)
    fig = go.Figure(data=data_list, layout=layout)
    return fig


def create_html(fig, remove_buttons=['sendDataToCloud',
                                           'toggleSpikelines',
                                           'hoverCompareCartesian',
                                           'zoom2d',
                                           'zoomIn2d',
                                           'zoomOut2d',
                                           'autoScale2d',
                                           'resetScale2d',
                                           'select2d',
                                           'lasso2d']):
    '''
        Get div for fig
    '''
    plotly_div = po.plot(fig,
                         include_plotlyjs=False,
                         output_type='div',
                         config={'modeBarButtonsToRemove':
                             remove_buttons},
                         auto_open=False)
    plotly_div = re.sub(r'\n\s+' , '\n', plotly_div)
    div_list = plotly_div.split('</div>')
    div = '\n' + div_list[0].strip() + '</div>\n'
    script = '\n' + div_list[1].split('<div')[-1] + '\n'
    return script, div



def plot_confidence(data, sample_ids):
    plot_colors = plot.Colors()
    fig = px.bar(data, x='count', y='sample_id',
                 category_orders={'sample_id': sample_ids},
                 orientation='h',
#                 hover_data=['LowConfidence'],
                 color='confidence',
                 template='plotly_white',
                 hover_name='confidence',
                 hover_data=['count'],
                 color_discrete_map={'HighConfidence': plot_colors.high_overall,
                    'LowConfidence':plot_colors.low_overall},
                 labels={'count' : 'Variant count'})
    fig.update_yaxes(title_text='')
#    trace2 = px.bar(data, x='HighConfidence', y='Sample_id',
#                category_orders={'Sample_id': sample_ids},
#                orientation='h',
#                opacity=1,
#                #                 hover_data=['LowConfidence'],
#                color=plot_colors.overall)
#    #                 labels={'LowConfidence':'count'})
#    bars = [trace2, trace1]
#    plot_colors = plot.Colors()
#    if (data.index=='LowConfidence').any():
#        trace1 = go.Bar(
#                        y=data.columns,
#                        x=data.loc['LowConfidence'],
#                        name='LowConfidence',
#                        marker={'color' : plot_colors.overall},
#                        opacity=0.5,
#                        orientation='h'
#                        )
#        bars.append(trace1)
#
#        if (data.index=='HighConfidence').any():
#            trace2 = go.Bar(
#                            y=data.columns,
#                            x=data.loc['HighConfidence'],
#                            name='HighConfidence',
#                            marker={'color' : plot_colors.overall},
#                            opacity=1.0,
#                            orientation='h'
#                            )
#        bars.append(trace2)

#    bars = [trace2, trace1]
#    layout = go.Layout(
#        barmode='stack',
#        yaxis=go.layout.YAxis(
#                              automargin=True
#                              ),
#        xaxis=go.layout.XAxis(
#                             title=go.layout.xaxis.Title(text='Count')
#                             )
#        )
#    fig = go.Figure(data=bars, layout=layout)
    return fig


#def plot_confidence(data):
#    bars = []
#    plot_colors = plot.Colors()
#    if (data.index=='LowConfidence').any():
#        trace1 = go.Bar(
#                        y=data.columns,
#                        x=data.loc['LowConfidence'],
#                        name='LowConfidence',
#                        marker={'color' : plot_colors.overall},
#                        opacity=0.5,
#                        orientation='h'
#                        )
#        bars.append(trace1)
#
#        if (data.index=='HighConfidence').any():
#            trace2 = go.Bar(
#                            y=data.columns,
#                            x=data.loc['HighConfidence'],
#                            name='HighConfidence',
#                            marker={'color' : plot_colors.overall},
#                            opacity=1.0,
#                            orientation='h'
#                            )
#        bars.append(trace2)
#
#    bars = [trace2, trace1];
#    layout = go.Layout(
#        barmode='stack',
#        yaxis=go.layout.YAxis(
#                              automargin=True
#                              ),
#        xaxis=go.layout.XAxis(
#                             title=go.layout.xaxis.Title(text='Count')
#                             )
#        )
#    fig = go.Figure(data=bars, layout=layout)
#    return fig


def make_tool_trace(data, tool, tool_colors,
                    opacity=1.0):
    '''
        Add a bar to a plot of calls by tool.
    '''
    trace = go.Bar(
                   y=data.columns,
                   x=data.loc[tool],
                   name=tool,
                   marker={'color' : tool_colors[tool]},
                   opacity=opacity,
                   orientation='h'
                   )
    return trace


def plot_tool(data, bad_callers, sample_ids):
    '''
        Plots all non-excluded tools in a dataset
    '''
    plot_colors = plot.Colors()
    fig = px.bar(data, x='count', y='sample_id',
                 category_orders={'sample_id': sample_ids},
                 orientation='h',
                 hover_name='tool',
                 hover_data=['count'],
                 template='plotly_white',
                 #                 hover_data=['LowConfidence'],
                 color='tool',
                 labels={'count' : 'Variant count'})
    fig.update_yaxes(title_text='')
    print(fig.data)
#    bars = []
#    tool_colors = plot.Colors().tool_colors
#    tools = data.index.unique()
#    traces = []
#    for tool in tools:
#        traces.append(make_tool_trace(data, tool,
#                                      tool_colors))
#    height = set_height(len(list(data.columns)) * 1.5)
#    layout = go.Layout(
#                       barmode='group',
#                       height=height,
#                       paper_bgcolor='rgba(255,255,255,1)',
#                       plot_bgcolor='rgba(255,255,255,1)',
#                       yaxis=go.layout.YAxis(
#                                             automargin=True,
#                                             title=go.layout.yaxis.Title(text='')
#                                             ),
#                       xaxis=go.layout.XAxis(
#                                             title=go.layout.xaxis.Title(text='Count')
#                                             )
#                       )
#    fig = go.Figure(data=traces, layout=layout)
    return fig

def plot_insert_size(data):
    layout = {
        'xaxis': {'title': 'Insert Size (bp)'},
        'yaxis': {'title': 'Distribution'},
    }
    data_list = []
    for sample in data.columns:
        data_list.append(
            go.Scatter(x=data.index,y=data[sample], name=sample)
        )
    fig = go.Figure(data = data_list, layout = layout)
    return(fig)

def plot_quality(data, tumor_list, normal_list):
    layout = {
        'xaxis': {'title': 'Cycle'},
        'yaxis': {'title': 'Quality'},
    }
    data_list = []
    for sample in data.columns:
        if sample in tumor_list:
            color = 'rgb(102,194,165)'
        if sample in normal_list:
            color = 'rgb(253,174,97)'
        data_list.append(
            go.Scatter(x=data.index,y=data[sample], name=sample, marker={'color':color})
        )
    fig = go.Figure(data = data_list, layout = layout)
    return(fig)

def plot_flagstat(data):
    data_list = []
    layout = {
        'yaxis': {'title': 'Percent'}
    }
    for value in data.index:
        data_list.append(
            go.Box(y=data.loc[value], name = value, hoverinfo = "all", showlegend=False)
        )
    fig = go.Figure(data=data_list, layout=layout)
    return(fig)

def plot_coverage(data):
    layout = {
        'barmode':'group',
        'bargroupgap': 0,
        'xaxis': {'title': 'Mean coverage'}
    }
    data_list = [
        go.Bar(name='Tumor', y=data.columns, x=data.iloc[0], orientation='h'),
        go.Bar(name='Normal', y=data.columns, x=data.iloc[1], orientation='h')
    ]
    fig = go.Figure(data = data_list, layout=layout)
    return(fig)

def main():
    print('Plot Project from kancero')

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
