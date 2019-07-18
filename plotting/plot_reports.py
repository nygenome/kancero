import pandas as pd
import numpy as np
import pysam
import itertools
import prep
import os
import sys
import json
import re

import plotly.plotly as py
import plotly.offline as po
import plotly.graph_objs as go
from plotly import tools
import colorlover as cl


def plot_vaf(data):
    '''
        Plot VAF distribution for each sample_id
    '''
    layout = {
        'xaxis': {'title': 'VAF (%)'},
        'yaxis': {'title': '',
            'automargin' : True},
        'legend' : go.layout.Legend(traceorder="normal")
    }
    data_list = []
#    colors = cl.scales['8']['qual']['Set3']
    scale = cl.scales['9']['div']['Spectral']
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
                         hoveron='kde')
        data_list.append(band)
    fig = go.Figure(data=data_list, layout=layout)
    fig.update_xaxes(range=[0, 101])
    fig.update_traces(side='positive', width=2.5, points=False) # turn off to create violin plots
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
    colors = cl.scales['8']['qual']['Set2']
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


def plot_confidence(data):
    bars = []
    if (data.index=='LowConfidence').any():
        trace1 = go.Bar(
          y=data.columns, 
          x=data.loc['LowConfidence'], 
          name='LowConfidence', 
          orientation='h'
        )
        bars.append(trace1)
        
    if (data.index=='HighConfidence').any():
        trace2 = go.Bar(
          y=data.columns,  
          x=data.loc['HighConfidence'], 
          name='HighConfidence', 
          orientation='h'
        )
        bars.append(trace2)
        
    bars = [trace2, trace1];
    layout = go.Layout(
        barmode='stack',
        yaxis=go.layout.YAxis(
            automargin=True
        )
    )
    fig = go.Figure(data=bars, layout=layout)
    return fig

def plot_tool(data):
    bars = []
    if (data.index=='mutect2').any():
        trace1 = go.Bar(
          y=data.columns, 
          x=data.loc['mutect2'], 
          name='mutect2', 
          orientation='h'
        )
        bars.append(trace1)
    if (data.index=='strelka2').any():
        trace2 = go.Bar(
          y=data.columns,  
          x=data.loc['strelka2'], 
          name='strelka2', 
          orientation='h'
        )
        bars.append(trace2)
    if (data.index=='lancet').any():
        trace3 = go.Bar(
          y=data.columns, 
          x=data.loc['lancet'], 
          name='lancet',
          orientation='h'
        )
        bars.append(trace3)
    layout = go.Layout(
        barmode='group',
        yaxis=go.layout.YAxis(
            automargin=True
        )
    )
    fig = go.Figure(data=bars, layout=layout)
    return fig

def main():
    print('Plot Project')

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
