import pandas as pd
import numpy as np
import pysam
import itertools
import prep
import os
import sys
import json


import plotly.plotly as py
import plotly.offline as po
import plotly.graph_objs as go

def plot_substitutions(data, substitution_colors,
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
    print(data)
    print(type(data))
    for sub in data.index:
        print('sub', sub)
        y = data.loc[sub]
        x = data.columns
        band = go.Bar(x=x,
                      y=y,
                      name=sub,
                      hoverinfo='name',
                      marker={'color' : substitution_colors[sub]},
                      hovertemplate = '<i>Count</i>: %{y}',
#                      '<br><b>Substitution</b>: %{sub}<br>',
                      showlegend = True)
        data_list.append(band)
    fig = go.Figure(data=data_list, layout=layout)
    po.plot(fig, filename='test-project-report.html')



def main():
    print('Plot Project')

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
