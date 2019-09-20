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
from plotly.subplots import make_subplots
import colorlover as cl


def set_height(data):
    '''
        Adjust plot height
    '''
    height = (len(list(data.columns)) * 30) + 25
#    height = axis_len * 50
    if height < 100:
        return 100
    return height

def add_plots(main_fig, sub_fig, row, col):
    '''
        Add subplots to plots
        '''
    for trace in sub_fig.data:
        trace['legendgroup'] = 'same'
        main_fig.add_trace(trace,
                           row=row, col=col)
    main_fig_legend = main_fig.layout.legend.to_plotly_json()
    sub_fig_legend = sub_fig.layout.legend.to_plotly_json()
    quick_join = {**main_fig_legend, **sub_fig_legend}
    conflicting = set(main_fig_legend.keys()).intersection(set(sub_fig_legend.keys()))
    for feature in conflicting:
        # fig.layout.legend['tracegroupgap']
        pass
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
        trace.textposition = textposition
        fig.layout.hovermode = hovermode
        fig.update_layout(template='plotly_white', margin=dict(l=5,r=5,t=20,b=5))
#        fig.layout.margin =dict(t=10,b=10)
    return fig




def plot_vaf(data):
    '''
        Plot VAF distribution for each sample_id
    '''
    data = data.sample(n=30000, random_state=1)
    height = set_height(data)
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
                         hovertemplate = '%{x:.2f} %',
                         showlegend=False,
                         hoveron='kde')
        data_list.append(band)
    fig = go.Figure(data=data_list, layout=layout)
    fig.update_xaxes(range=[0, 101])
    fig.update_traces(side='positive', width=3, points=False) # turn off to create violin plots
    fig.update_layout(margin=dict(t=10,b=10,r=250),xaxis_zeroline=False)
    return fig


def plot_signatures(data, sample_ids):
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
    fig.update_layout(height=len(data.sample_id.unique())* 25 + 30)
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


def create_html(fig, remove_buttons=['sendDataToCloud',
                                           'toggleSpikelines',
                                           'autoScale2d',
                                           'resetScale2d',
                                           'select2d',
                                           'lasso2d']):
    '''
        Get div for fig
        ['sendDataToCloud',
        'toggleSpikelines',
        'hoverCompareCartesian',
        'zoom2d',
        'zoomIn2d',
        'zoomOut2d',
        'autoScale2d',
        'resetScale2d',
        'select2d',
        'lasso2d']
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



def plot_confidence(snv_data,
                    indel_data,
                    sample_ids):
    plot_colors = plot.Colors()
    print('sample_ids', sample_ids)
    main_fig = make_subplots(rows=1, cols=2, shared_yaxes=True,
                             subplot_titles=('INDEL','SNV'))
    fig = px.bar(snv_data, x='count', y='sample_id',
                 facet_col='call_type',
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
    fig = add_plots(main_fig, fig, row=1, col=1)
#    fig = add_plots(main_fig, fig, row=1, col=1)
    fig2 = px.bar(indel_data, x='count', y='sample_id',
                 facet_col='call_type',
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
    fig = add_plots(main_fig, fig2, row=1, col=2)
    fig = style_hover(fig, template='<b>count:</b> %{x}')
#    fig = style_hover(fig, template='<b>count:</b> %{x}<br><b>sample:</b> %{y}',
#                      hovermode='closest')

#    fig = make_subplots(rows=1, cols=2, shared_yaxes=True, subplot_titles=('INDEL','SNV'))
#    indel_data = data[data.call_type == 'INDEL']
#    samples = data['sample_id'].unique()
#    high_indel_data = indel_data[indel_data.confidence=='HighConfidence']
#    fig.add_trace(
#        go.Bar(name='HighConfidence',
#               x=high_indel_data['count'],
#               y=samples, orientation='h',
#               marker_color=plot_colors.high_overall,
#               showlegend=False),
#        row=1, col=1
#    )
#    low_indel_data = indel_data[indel_data.confidence=='LowConfidence']
#    fig.add_trace(
#        go.Bar(name='LowConfidence',
#               x=low_indel_data['count'],
#               y=samples,
#               orientation='h',
#               marker_color=plot_colors.low_overall,
#               showlegend=False),
#        row=1, col=1
#    )
#    snv_data = data[data.call_type == 'SNV']
#    high_snv_data = snv_data[snv_data.confidence=='HighConfidence']
#    fig.add_trace(
#        go.Bar(name='HighConfidence',
#               x=high_snv_data['count'],
#               y=samples, orientation='h',
#               marker_color=plot_colors.high_overall),
#        row=1, col=2
#    )
#    low_snv_data = snv_data[snv_data.confidence=='LowConfidence']
#    fig.add_trace(
#        go.Bar(name='LowConfidence',
#               x=low_snv_data['count'],
#               y=samples,
#               orientation='h',
#               marker_color=plot_colors.low_overall),
#        row=1, col=2
#    )
#    fig.update_yaxes(title_text='')
    height = set_height(snv_data)
    # len(samples)* 20 + 25
    fig.update_layout(barmode='stack', height=height)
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

def plot_insert_size(data, tumor_list, normal_list):
    plot_colors = plot.Colors()
    fig = px.line(data, x='insert_size', y='All_Reads.fr_count',
                  template='plotly_white',
                  line_group='sample_id',
                  hover_name='sample_id',
                  hover_data=['median'],
                  color='sample_type',
                  color_discrete_map={'tumor': plot_colors.tumor, 'normal': plot_colors.normal},
                  labels={'insert_size': 'Insert size (bp)', 'All_Reads.fr_count': 'Density'}
                 )
    fig = style_hover(fig, template='<b>%{hovertext}</b><br>Median: %{customdata[0]}', textposition='middle right', hovermode='closest')
    return(fig)

def plot_quality(data, tumor_list, normal_list):
    plot_colors = plot.Colors()
    fig = px.line(data, x='CYCLE', y='MEAN_QUALITY',
                  template='plotly_white',
                  line_group='sample_id',
                  hover_name='sample_id',
                  color='sample_type',
                  color_discrete_map={'tumor': plot_colors.tumor, 'normal': plot_colors.normal},
                  labels={'CYCLE': 'Cycle', 'MEAN_QUALITY': 'Quality'}
                 )
    fig = style_hover(fig, template='<b>%{hovertext}</b>', textposition='middle right', hovermode='closest')
    return(fig)

def plot_insert_quality(insert_data, quality_data, tumor_list, normal_list):
    plot_colors = plot.Colors()
    insert_data = insert_data.drop_duplicates()
    quality_data = quality_data.drop_duplicates()
    fig = make_subplots(rows=1, cols=2, subplot_titles=('Insert Size Distribution','Quality by Cycle'))
    for sample in insert_data.sample_id.unique():
        data = insert_data[insert_data.sample_id == sample]
        if sample in tumor_list:
            color = plot_colors.tumor
        if sample in normal_list:
            color = plot_colors.normal
        fig.add_trace(
            go.Scatter(x=data.insert_size,
                       y=data['All_Reads.fr_count'],
                       marker={'color':color},
                       showlegend=False,
                       hovertext=data['median'],
                       name=sample,
                       hovertemplate='Median: %{hovertext}',
                       line=dict(width=1)
                      )
            ,row=1, col=1
        )
    for sample in quality_data.sample_id.unique():
        data = quality_data[quality_data.sample_id == sample]
        if sample in tumor_list:
            color = plot_colors.tumor
        if sample in normal_list:
            color = plot_colors.normal
        fig.add_trace(
            go.Scatter(x=data.CYCLE,
                       y=data.MEAN_QUALITY,
                       marker={'color':color},
                       showlegend=False,
                       hovertext=sample,
                       name=sample,
                       hoverinfo='text',
                       line=dict(width=1)
                      )
            ,row=1, col=2
        )
    fig.update_layout(template='plotly_white', margin=dict(l=5,r=5,t=20,b=5), height=200)
    return(fig)

def plot_flagstat(data):
    data = data.drop_duplicates()
    fig = px.box(data, x='flagstat',y='value',
                 points='all',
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

def plot_coverage(data):
    plot_colors = plot.Colors()
    data = data.drop_duplicates(subset=['sample_id'])
    fig = px.bar(data, x='mean_cov', y='sample_id',
                 #category_orders={'sample_id': data['sample_id']},
                 orientation='h',
                 template='plotly_white',
                 color='sample_type',
                 hover_name='sample_id',
                 color_discrete_map={'tumor': plot_colors.tumor, 'normal': plot_colors.normal},
                 labels={'sample_id':'Sample', 'mean_cov':'Mean coverage'}
                )
    fig.update_yaxes(title_text='', type='category', categoryorder='total ascending')
    fig = style_hover(fig, hovermode='closest', template='<b>%{hovertext}:</b> %{x:.2f}')
    fig.update_layout(height=len(data.sample_id.unique()) * 20 + 25)
    return(fig)

def plot_mantis(data):
    data['Value'] = data['Value'].astype(float)
    data = data.round(2)
    fig = go.Figure(data=[go.Table(
        header=dict(values=['Sample', 'Value', 'MSI status']),
        cells=dict(values=[data.sample_id, data.Value, data.Status])
    )])
    fig.layout.margin =dict(t=10,b=10)
    fig.update_layout(height=data.shape[0] * 25 + 40)
    return(fig)

def plot_autocorr(data):
    plot_colors = plot.Colors()
    data = data.drop_duplicates(subset=['sample_id'])
    fig = px.bar(data, x='autocorrelation', y='sample_id',
                 #category_orders={'sample_id': data['sample_id']},
                 orientation='h',
                 template='plotly_white',
                 color='sample_type',
                 hover_name='sample_id',
                 color_discrete_map={'tumor': plot_colors.tumor, 'normal': plot_colors.normal},
                 labels={'sample_id':'Sample', 'autocorrelation':'Autocorrelation'}
                )
    fig.update_yaxes(title_text='', type='category', categoryorder='total ascending')
    fig = style_hover(fig, hovermode='closest', template='<b>%{hovertext}:</b> %{x:.2f}')
    fig.update_layout(height=len(data.sample_id.unique()) * 20 + 25)
    return(fig)

def plot_contamination(data):
    fig = go.Figure(data=[go.Table(
        header=dict(values=['Tumor', 'Sample contamination', 'Normal', 'Sample contamination']),
        cells=dict(values=[data.Tumor, data.Tumor_contamination, data.Normal, data.Normal_contamination],
                   fill_color=[np.repeat('#ebf0f8',data.shape[0]),
                               data.Tumor_color,
                               np.repeat('#ebf0f8',data.shape[0]),
                               data.Normal_color
                              ])
    )])
    fig.layout.margin =dict(t=10,b=10)
    fig.update_layout(height=data.shape[0] * 25 + 40)
    return(fig)

def main():
    print('Plot Project from kancero')

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
