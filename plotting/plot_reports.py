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
        'title': 'SNV counts per sample'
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
        
    if (data.index=='NYGCfiltered').any():
        trace3 = go.Bar(
          y=data.columns, 
          x=data.loc['NYGCfiltered'], 
          name='NYGCfiltered',
          orientation='h'
        )
        bars.append(trace3)
        
    bars = [trace1, trace2, trace3];
    layout = go.Layout(
        barmode='group',
        yaxis=go.layout.YAxis(
            automargin=True
        )
    )
    fig = go.Figure(data=bars, layout=layout)
    return fig

def plot_overlap(data):
    bars = []
    if (data.index==1).any():
        trace1 = go.Bar(
          y=data.columns, 
          x=data.loc[1], 
          name='1', 
          orientation='h'
        )
        bars.append(trace1)
    if (data.index==2).any():
        trace2 = go.Bar(
          y=data.columns,  
          x=data.loc[2], 
          name='2', 
          orientation='h'
        )
        bars.append(trace2)
    if (data.index==3).any():
        trace3 = go.Bar(
          y=data.columns, 
          x=data.loc[3], 
          name='3',
          orientation='h'
        )
        bars.append(trace3)
    layout = go.Layout(
        barmode='stack',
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
