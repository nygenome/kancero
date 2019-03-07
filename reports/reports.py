#!/usr/bin/env python
#	USAGE: import uge_resource_summary
#   DESCRIPTION: Functions returns resource and run run details for a given uge
#   JOB_ID. For more details see help(uge_resource_summary).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 0.1
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
import logging as log
#import datetime
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
import re
import csv
import math
import matplotlib
from bokeh.palettes import Set2
plt.switch_backend('agg')
##########################################################################
##############                  Custom functions              ############
##########################################################################


def layout_qc(out_prefix, library, reformatted_manifest):
    '''
        Arrange plots for report.
    '''
#    samples = ['CA-0105T-D-E', 'CA-0105N-D-E']
    samples = ['CA-0105T-D-E', 'CA-0105N-D-E', 'CA-0103T-D-E', 'CA-0103N-D-E']
    manifest = pd.read_csv(reformatted_manifest, sep='\t')
    flagstat_file = manifest.iloc[0]['flagstat_file_reformatted']
    quality_by_cycle_file = manifest.iloc[0]['qual_by_cycle_file_reformatted']
    quality_by_cycle_file = manifest.iloc[0]['qual_by_cycle_file_reformatted']
    insert_size_file =  manifest.iloc[0]['insert_size_file_reformatted']
    coverage_file = manifest.iloc[0]['depth_of_coverage_exome_file_reformatted']
    quality_dist_file = manifest.iloc[0]['quality_dist_file_reformatted']
    quality_dist_before_file = manifest.iloc[0]['quality_dist_file_reformatted_before']
    #  ============================
    #  quality distribution and BQSR
    #  ============================
    plt.clf()
    data_values_t = prep_quality_distribution(quality_dist_file,
                                              samples=samples)
    data_values_t_before = prep_quality_distribution(quality_dist_before_file,
                                                     samples=samples)
    for number, sucess in enumerate(plot_quality_distribution(data_values_t,
                                                              data_values_t_before)):
        plt.tight_layout()
        out_file = ''.join([out_prefix + '_' + str(number) + '_quality_distribution.png'])
        plt.savefig(out_file, dpi=600)
        plt.clf()
    #  ============================
    #  Coverage
    #  ============================
    plt.clf()
    fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(14, 10))
    data = prep_coverage(coverage_file, samples=samples)
    ax = plot_coverage(data, library, ax)
    plt.tight_layout()
    out_file = ''.join([out_prefix + '_coverage.png'])
    plt.savefig(out_file, dpi=600)
    #  ============================
    #  flagstat
    #  ============================
    plt.clf()
    fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(14, 10))
    data_melt = prep_flagstat(flagstat_file, samples=samples)
    ax = plot_flagstat(data_melt, ax)
    plt.tight_layout()
    out_file = ''.join([out_prefix + '_flagstat.png'])
    plt.savefig(out_file, dpi=600)
    #  ============================
    #  quality_by_cycle
    #  ============================
    plt.clf()
    data_values_t = prep_quality_by_cycle(quality_by_cycle_file, samples=samples)
    for number, sucess in enumerate(plot_quality_by_cycle(data_values_t)):
        plt.tight_layout()
        out_file = ''.join([out_prefix + '_' + str(number) + '_quality_by_cycle.png'])
        plt.savefig(out_file, dpi=600)
        plt.clf()
    #  ============================
    #  Insert size
    #  ============================
    plt.clf()
    data_values_t = prep_insert_size(insert_size_file, samples=samples)
    plot_insert_size(data_values_t)
    plt.tight_layout()
    out_file = ''.join([out_prefix + '_insert_size.png'])
    plt.savefig(out_file, dpi=600)
    plt.clf()

    return True


def prep_coverage(coverage_file, samples):
    '''
        Prep project-level summary of Picard Depth of Coverage results (Exome)
        or Picard CollectWgsMetrics coverage (WGS).
        Subsampled to list in tumor-normal pairs.
    '''
    data = pd.read_csv(coverage_file, sep='\t')
    try:
        data = data[data.sample_id.isin(samples)]
    except AttributeError:
        data = data[data.SAMPLE.isin(samples)]
    return data


def prep_gc_bias(gc_bias_file, samples):
    '''
        Prep project-level summary of GC Bias file.
        Subsampled to list in tumor-normal pairs.
        '''
    data = pd.read_csv(gc_bias_file, sep='\t')
    try:
        data = data[data.sample_id.isin(samples)]
    except AttributeError:
        data = data[data.SAMPLE.isin(samples)]
        data['sample_id'] = data.SAMPLE
#    at_gc_data = pd.melt(data[['sample_id', 'AT_DROPOUT', 'GC_DROPOUT', 'type']], id_vars=['sample_id', 'type'],
#                         var_name='metric', value_name='dropout')
    return data


def prep_hs_metrics(hs_metrics_file, samples, type_dict):
    '''
        Prep project-level summary of hs_metrics on target bases file.
        Subsampled to list in tumor-normal pairs.
    '''
    data = pd.read_csv(hs_metrics_file, sep='\t')
    data = data[data.BAIT_SET.isin(samples)]
    data['type'] = [type_dict[sample_id] for sample_id in data.BAIT_SET]
    return data


def prep_hs_metrics_hist(hs_metrics_hist_file, samples):
    '''
        Prep project-level summary of hs_metrics on target depth
        of coverage histograms.
        Subsampled to list in tumor-normal pairs.
    '''
    data = pd.read_csv(hs_metrics_hist_file, sep='\t')
    data = data[['READ_DEPTH'] + samples]
    return data


def prep_autocorrelation(autocorrelation_file, samples, type_dict):
    '''
        Prep project-level summary of autocorrelation file.
        Subsampled to list in tumor-normal pairs.
        '''
    data = pd.read_csv(autocorrelation_file, sep='\t')
    data = data[data.Sample.isin(samples)]
    data['type'] = [type_dict[sample_id] for sample_id in data.Sample]
    return data


def prep_insert_size(insert_size_file, samples):
    '''
        Prep project-level summary of Picard Multiple Metrics insert size
        results. Subsampled to list in tumor-normal pairs.
    '''
    data = pd.read_csv(insert_size_file, sep='\t')
    data = data[data.SAMPLE.isin(samples)]
    data_values = data[list(data.columns[1:len(data.columns)])]
    data_values_t = data_values.transpose()
    data_values_t.columns = data.SAMPLE
    data_values_t.index.name = 'insert_size'
    data_values_t.reset_index(inplace=True)
    data_values_t['insert_size'] = data_values_t.apply(lambda row: int(row.insert_size), axis=1)
    #  ============================
    #  Convert to density
    #  ============================
    for sample_id in samples:
        data_values_t[sample_id] = data_values_t.apply(lambda row : row[sample_id] / float(sum(data_values_t[sample_id])), axis = 1)
    return data_values_t


def prep_quality_distribution(quality_dist_file, samples):
    '''
        Prep project-level summary of Picard Multiple Metrics base quality 
        distribution results. Subsampled to list in tumor-normal pairs.
        '''
    data = pd.read_csv(quality_dist_file, sep='\t')
    data = data[data.SAMPLE.isin(samples)]
    data_values = data[list(data.columns[1:len(data.columns)])]
    data_values_t = data_values.transpose()
    data_values_t.columns = data.SAMPLE
    data_values_t.index.name = 'phred_quality_score'
    data_values_t.reset_index(inplace=True)
    data_values_t['phred_quality_score'] = data_values_t.apply(lambda row: int(row.phred_quality_score), axis=1)
    return data_values_t


def prep_quality_by_cycle(quality_by_cycle_file, samples):
    '''
        Prep project-level summary of Picard Multiple Metrics Quality by 
        cycle results. Subsampled to list in tumor-normal pairs.
        '''
    data = pd.read_csv(quality_by_cycle_file, sep='\t')
    data = data[data.SAMPLE.isin(samples)]
    data_values = data[list(data.columns[1:len(data.columns)])]
    data_values_t = data_values.transpose()
    data_values_t.columns = data.SAMPLE
    data_values_t.index.name = 'cycle'
    data_values_t.reset_index(inplace=True)
    data_values_t['cycle'] = data_values_t.apply(lambda row: int(row.cycle), axis=1)
    return data_values_t


def plot_autocorrelation(data, library, ax):
    '''
        Plot project-level summary of autocorrelation
    '''
    ax_plot = sns.barplot(x="Sample", y="Autocorrelation",
                          hue='type',
                          palette="Set2",
                          data=data, ax=ax, dodge=False)
    ax_plot.axes.set_title("Autocorrelation",fontsize=20)
    ax_plot.set_ylabel("Autocorrelation",fontsize=16)
    ax_plot.set_xlabel("Sample",fontsize=16)
    ax_plot.set_ylim([0, 0.1])
    ax_plot.tick_params(labelsize=10)
    leg = ax_plot.legend(loc='best', fontsize=10)
    leg.set_title('Sample type',prop={'size':15})
    x_min, x_max = ax.get_xlim()
    current_palette = sns.color_palette('Set2')
    plt.xticks(rotation=90)
    return ax



def plot_gc_bias(data, library, current_ax, y='GC_DROPOUT'):
    '''
        Plot project-level summary of GCbias results
    '''
    ax_plot = sns.barplot(x="sample_id", y=y,
                          hue="type", palette="Set2",
                          data=data, ax=current_ax, dodge=False,
                          hue_order=['tumor', 'normal'])
    title = y.replace('_', ' ')
    current_ax.set_ylim(0, 100)
    # Add title
    current_ax.set_title(title, loc='left', fontsize=48, fontweight=0 )
    current_ax.set_xlabel('Sample',fontsize=32)
    current_ax.set_ylabel(title,fontsize=32)
    ax_plot.tick_params(labelsize=24)
    ax_plot.set_xticklabels(ax_plot.get_xticklabels(), rotation=65)
    return True


def plot_hs_metrics(data, library, current_ax, y='ON_BAIT_VS_SELECTED'):
    '''
        Plot project-level summary of HS Metrics results
    '''
    data = data.replace('?', np.nan).copy()
    data[y] = data[y] * 100
    ax_plot = sns.barplot(x="BAIT_SET", y=y,
                          hue="type", palette="Set2",
                          data=data, ax=current_ax, dodge=False,
                          hue_order=['tumor', 'normal'])
    title = y.replace('_', ' ')
    current_ax.set_ylim(0, 100)
    # Add title
    current_ax.set_title(title, loc='left', fontsize=48, fontweight=0 )
    current_ax.set_xlabel('Sample',fontsize=32)
    current_ax.set_ylabel(title,fontsize=32)
    ax_plot.tick_params(labelsize=24)
    ax_plot.set_xticklabels(ax_plot.get_xticklabels(), rotation=65)
    return True


def plot_hs_metrics_hist(data_values_t):
    '''
        Plot project-level summary of HS Metrics target read depth
        results.
    '''
    samples = data_values_t.columns[1:]
    plt.style.use('seaborn-white')
    # get best plot dimensions
    window_count = len(data_values_t.columns) - 1
    col_count = 3
    row_count = float(window_count) / col_count
    if row_count % 1 > 0:
        row_count = int(row_count) + 1
    else:
        row_count = int(row_count)
    palette = Set2[8] * row_count
    fig, ax = plt.subplots(nrows=row_count, ncols=col_count, figsize=(24, 8 * row_count))
    main_data = data_values_t[[data_values_t.columns[0]] + list(data_values_t.columns[1:])]
    #  ============================
    #  multiple line plots
    #  ============================
    indices = []
    col_values = list(range(col_count))
    col_values.reverse()
    row_values = list(range(row_count))
    row_values.reverse()
    for i in row_values:
        for j in col_values:
            indices.append([i,j])
    remainder = 0
    if window_count <= (row_count * col_count):
        remainder = (row_count * col_count) - window_count
    #  ============================
    #  plot multiple line plots
    #  ============================
    for num, column in enumerate(main_data.drop('READ_DEPTH', axis=1)):
        # Find the right spot on the plot
        i = (row_count * col_count) - num - 1 # reverse plot cycle
        try:
            current_ax = ax[indices[i][0], indices[i][1]]
        except (TypeError, IndexError) as e:
            if len(ax.shape) == 1 and ax.shape[0]:
                current_ax = ax[num,] # for plots with only one row when matplot leaves second value blank
            else:
                current_ax = ax
        # plot every group, but in grey
        for v in data_values_t.drop('READ_DEPTH', axis=1):
            current_plot = current_ax.plot(data_values_t['READ_DEPTH'], data_values_t[v], marker='', color='grey', linewidth=2, alpha=0.3)
        # Plot the lineplot in color
        current_plot = current_ax.plot(main_data['READ_DEPTH'], main_data[column], marker='', color=palette[num], linewidth=3, alpha=1, label=column)
        # Same limits for everybody!
        xlim = data_values_t.READ_DEPTH.iloc[-1]
        if xlim == 0:
            xlim = 1
        current_ax.set_xlim(0, xlim)
        current_ax.set_ylim(0, data_values_t[samples].max().max() + 1)
#        current_ax.set_ylim(0, 1)
        # Add title
        current_ax.set_title(column, loc='left', fontsize=24, fontweight=0, color=palette[num] )
        current_ax.set_xlabel('Read depth',fontsize=16)
        current_ax.set_ylabel('Density',fontsize=16)
    #  ============================
    #  remaining blank plots
    #  ============================
    if remainder > 0:
        for num in list(range(remainder)):
            i = (row_count * col_count) - remainder + num # continue cycle
            if not len(ax.shape) == 1 and ax.shape[0]:
                i = (row_count * col_count) - i - 1 # reverse plot cycle
            try:
                current_ax = ax[indices[i][0], indices[i][1]]
            except (TypeError, IndexError) as e:
                if len(ax.shape) == 1 and ax.shape[0]:
                    current_ax = ax[(row_count * col_count) - num - 1,] # for plots with only one row when matplot leaves second value blank
                else:
                    current_ax = ax
            current_ax.axes.get_xaxis().set_visible(False)
            current_ax.axes.get_yaxis().set_visible(False)
            for child in current_ax.get_children():
                if isinstance(child, matplotlib.spines.Spine):
                    child.set_color('#ffffff')


def plot_coverage_wgs(data, library, ax):
    '''
        Plot project-level summary of Picard CollectWgsMetrics results (WGS)
    '''
    current_palette = sns.color_palette('Set2')
    tumor_color = current_palette[0]
    normal_color = current_palette[1]
    target_cov={'WGS' : {'tumor' : 80,
                'normal' : 40},
                'Exome' : {'tumor' : 300,
                'normal' : 150}}
    ax_plot = sns.barplot(x="SAMPLE", y="MEAN_COVERAGE",
                          hue="type", palette="Set2",
                          data=data, ax=ax, dodge=False,
                          hue_order=['tumor', 'normal'])
    ax_plot.axes.set_title("Coverage",fontsize=20)
    ax_plot.set_ylabel("Mean coverage",fontsize=16)
    ax_plot.set_xlabel("Sample",fontsize=16)
    ax_plot.set_ylim([0, data['MEAN_COVERAGE'].max() + 10])
    ax_plot.tick_params(labelsize=10)
    leg = ax_plot.legend(loc='best', fontsize=10)
    leg.set_title('Sample type',prop={'size':15})
    x_min, x_max = ax.get_xlim()
    ax.plot([x_min, x_max], [target_cov[library]['normal'],
                             target_cov[library]['normal']],
            color=normal_color,
            linestyle='--')
    ax.plot([x_min, x_max], [target_cov[library]['tumor'],
                             target_cov[library]['tumor']],
            color=tumor_color,
            linestyle='--')
    plt.xticks(rotation=90)
    return ax


def plot_coverage(data, library, ax):
    '''
        Plot project-level summary of Picard Depth of Coverage results (Exome)
    '''
    current_palette = sns.color_palette('Set2')
    tumor_color = current_palette[0]
    normal_color = current_palette[1]
    target_cov={'WGS' : {'tumor' : 80,
                'normal' : 40},
                'Exome' : {'tumor' : 300,
                'normal' : 150}}
    ax_plot = sns.barplot(x="sample_id", y="mean", hue="type", palette="Set2",
                          data=data, ax=ax, dodge=False, hue_order=['tumor', 'normal'])
    ax_plot.axes.set_title("Coverage",fontsize=20)
    ax_plot.set_ylabel("Mean coverage",fontsize=16)
    ax_plot.set_xlabel("Sample",fontsize=16)
    ax_plot.set_ylim([0, data['mean'].max() + 10])
    ax_plot.tick_params(labelsize=10)
    leg = ax_plot.legend(loc='best', fontsize=10)
    leg.set_title('Sample type',prop={'size':15})
    x_min, x_max = ax.get_xlim()
    ax.plot([x_min, x_max], [target_cov[library]['normal'],
                             target_cov[library]['normal']],
            color=normal_color,
            linestyle='--')
    ax.plot([x_min, x_max], [target_cov[library]['tumor'],
                             target_cov[library]['tumor']],
            color=tumor_color,
            linestyle='--')
    plt.xticks(rotation=90)
    return ax



def plot_insert_size(data_values_t):
    '''
        Plot project-level summary of Picard Multiple Metrics insert size
        results.
    '''
    plt.style.use('seaborn-white')
    # get best plot dimensions
    window_count = len(data_values_t.columns) - 1
    col_count = 3
    row_count = float(window_count) / col_count
    if row_count % 1 > 0:
        row_count = int(row_count) + 1
    else:
        row_count = int(row_count)
    palette = Set2[8] * row_count
    fig, ax = plt.subplots(nrows=row_count, ncols=col_count, figsize=(24, 8 * row_count))
    main_data = data_values_t[[data_values_t.columns[0]] + list(data_values_t.columns[1:])]
    #  ============================
    #  multiple line plots
    #  ============================
    indices = []
    col_values = list(range(col_count))
    col_values.reverse()
    row_values = list(range(row_count))
    row_values.reverse()
    for i in row_values:
        for j in col_values:
            indices.append([i,j])
    remainder = 0
    if window_count <= (row_count * col_count):
        remainder = (row_count * col_count) - window_count
    #  ============================
    #  plot multiple line plots
    #  ============================
    for num, column in enumerate(main_data.drop('insert_size', axis=1)):
        # Find the right spot on the plot
        i = (row_count * col_count) - num - 1 # reverse plot cycle
        try:
            current_ax = ax[indices[i][0], indices[i][1]]
        except (TypeError, IndexError) as e:
            if len(ax.shape) == 1 and ax.shape[0]:
                current_ax = ax[num,] # for plots with only one row when matplot leaves second value blank
            else:
                current_ax = ax
        # plot every group, but in grey
        for v in data_values_t.drop('insert_size', axis=1):
            current_plot = current_ax.plot(data_values_t['insert_size'], data_values_t[v], marker='', color='grey', linewidth=2, alpha=0.3)
        # Plot the lineplot in color
        current_plot = current_ax.plot(main_data['insert_size'], main_data[column], marker='', color=palette[num], linewidth=3, alpha=1, label=column)
        # Same limits for everybody!
        current_ax.set_xlim(0, data_values_t.insert_size.iloc[-1])
        current_ax.set_ylim(0, data_values_t.drop('insert_size', axis=1).max().max())
#        current_ax.set_ylim(0, 1)
        # Add title
        current_ax.set_title(column, loc='left', fontsize=24, fontweight=0, color=palette[num] )
        current_ax.set_xlabel('Insert size (bp)',fontsize=16)
        current_ax.set_ylabel('Density',fontsize=16)
    #  ============================
    #  remaining blank plots
    #  ============================
    if remainder > 0:
        for num in list(range(remainder)):
            i = (row_count * col_count) - remainder + num # continue cycle
            if not len(ax.shape) == 1 and ax.shape[0]:
                i = (row_count * col_count) - i - 1 # reverse plot cycle
            try:
                current_ax = ax[indices[i][0], indices[i][1]]
            except (TypeError, IndexError) as e:
                if len(ax.shape) == 1 and ax.shape[0]:
                    current_ax = ax[(row_count * col_count) - num - 1,] # for plots with only one row when matplot leaves second value blank
                else:
                    current_ax = ax
            current_ax.axes.get_xaxis().set_visible(False)
            current_ax.axes.get_yaxis().set_visible(False)
            for child in current_ax.get_children():
                if isinstance(child, matplotlib.spines.Spine):
                    child.set_color('#ffffff')



def plot_quality_by_cycle(data_values_t):
    '''
        Plot project-level summary of Picard Multiple Metrics Quality by
        cycle results.
    '''
    plt.style.use('seaborn-white')
    # get best plot dimensions
    window_count = len(data_values_t.columns) - 1
    col_count = 3
    row_count = float(window_count) / col_count
    if row_count % 1 > 0:
        row_count = int(row_count) + 1
    else:
        row_count = int(row_count)
    palette = Set2[8] * row_count
    fig, ax = plt.subplots(nrows=row_count, ncols=col_count, figsize=(24, 8 * row_count))
    main_data = data_values_t[[data_values_t.columns[0]] + list(data_values_t.columns[1:])]
    #  ============================
    #  multiple line plots
    #  ============================
    indices = []
    col_values = list(range(col_count))
    col_values.reverse()
    row_values = list(range(row_count))
    row_values.reverse()
    for i in row_values:
        for j in col_values:
            indices.append([i,j])
    remainder = 0
    if window_count <= (row_count * col_count):
        remainder = (row_count * col_count) - window_count
    #  ============================
    #  plot multiple line plots
    #  ============================
    for num, column in enumerate(main_data.drop('cycle', axis=1)):
        # Find the right spot on the plot
        i = (row_count * col_count) - num - 1 # reverse plot cycle
        # Find the right spot on the plot
        try:
            current_ax = ax[indices[i][0], indices[i][1]]
        except (TypeError, IndexError) as e:
            if len(ax.shape) == 1 and ax.shape[0]:
                current_ax = ax[num,] # for plots with only one row when matplot leaves second value blank
            else:
                current_ax = ax
        # plot every group, but in grey
        for v in data_values_t.drop('cycle', axis=1):
            current_plot = current_ax.plot(data_values_t['cycle'],
                                           data_values_t[v], marker='',
                                           color='grey', linewidth=2,
                                           alpha=0.3)
        # Plot the lineplot in color
        current_plot = current_ax.plot(main_data['cycle'], main_data[column],
                                       marker='', color=palette[num],
                                       linewidth=3, alpha=1, label=column)
        # Same limits for everybody!
        current_ax.set_xlim(0, data_values_t.cycle.iloc[-1] + 3)
        # current_ax.set_ylim(0, data_values_t.drop('cycle', axis=1).max().max())
        current_ax.set_ylim(0, 50)
        # Add title
        current_ax.set_title(column, loc='left', fontsize=24, fontweight=0,
                             color=palette[num] )
        current_ax.set_xlabel('Cycle',fontsize=16)
        current_ax.set_ylabel('Quality',fontsize=16)
    #  ============================
    #  remaining blank plots
    #  ============================
    if remainder > 0:
        for num in list(range(remainder)):
            i = (row_count * col_count) - remainder + num # continue cycle
            i = (row_count * col_count) - i - 1 # reverse plot cycle
            try:
                current_ax = ax[indices[i][0], indices[i][1]]
            except (TypeError, IndexError) as e:
                if len(ax.shape) == 1 and ax.shape[0]:
                    current_ax = ax[(row_count * col_count) - num - 1,] # for plots with only one row when matplot leaves second value blank
                else:
                    current_ax = ax
            current_ax.axes.get_xaxis().set_visible(False)
            current_ax.axes.get_yaxis().set_visible(False)
            for child in current_ax.get_children():
                if isinstance(child, matplotlib.spines.Spine):
                    child.set_color('#ffffff')


def plot_quality_distribution(data_values_t, data_values_t_before):
    '''
        Plot project-level summary of Picard Multiple Metrics base quality
        distribution results. Values before BQSR are plotted with dashed lines.
    '''
    plt.style.use('seaborn-white')
    window_count = len(data_values_t.columns) - 1
    col_count = 3
    row_count = float(window_count) / col_count
    if row_count % 1 > 0:
        row_count = int(row_count) + 1
    else:
        row_count = int(row_count)
    palette = Set2[8] * row_count
    fig, ax = plt.subplots(nrows=row_count, ncols=col_count, figsize=(24, 8 * row_count))
    main_data = data_values_t[[data_values_t.columns[0]] + list(data_values_t.columns[1:])]
    main_data_before = data_values_t_before[[data_values_t_before.columns[0]] + list(data_values_t_before.columns[1:])]
    #  ============================
    #  multiple line plots
    #  ============================
    indices = []
    col_values = list(range(col_count))
    col_values.reverse()
    row_values = list(range(row_count))
    row_values.reverse()
    for i in row_values:
        for j in col_values:
            indices.append([i,j])
    remainder = 0
    if window_count <= (row_count * col_count):
        remainder = (row_count * col_count) - window_count
    #  ============================
    #  multiple line plot
    #  ============================
    for num, column in enumerate(main_data.drop('phred_quality_score', axis=1)):
        # Find the right spot on the plot
        i = (row_count * col_count) - num - 1 # reverse plot cycle
        # Find the right spot on the plot
        try:
            current_ax = ax[indices[i][0], indices[i][1]]
        except (TypeError, IndexError) as e:
            if len(ax.shape) == 1 and ax.shape[0]:
                current_ax = ax[num,] # for plots with only one row when matplot leaves second value blank
            else:
                current_ax = ax
        # plot every group, but in grey
        for v in data_values_t.drop('phred_quality_score', axis=1):
            current_plot = current_ax.plot(data_values_t['phred_quality_score'],
                                           data_values_t[v], marker='',
                                           color='grey', linewidth=2,
                                           alpha=0.3)
        # Plot the lineplot in color
        current_plot = current_ax.plot(main_data['phred_quality_score'],
                                       main_data[column], marker='',
                                       color=palette[num], linewidth=3,
                                       alpha=1, label=column)
        # Plot the lineplot for before BQSR
        current_plot = current_ax.plot(main_data_before['phred_quality_score'],
                                       main_data_before[column], marker='',
                                       color=palette[num], linewidth=3,
                                       alpha=1, label=column, linestyle=':')
        # Same limits for everybody!
        current_ax.set_xlim(0, data_values_t.phred_quality_score.iloc[-1])
        # current_ax.set_ylim(0, data_values_t.drop('phred_quality_score', axis=1).max().max())
        # Add title
        current_ax.set_title(column, loc='center', fontsize=24, fontweight=0,
                             color=palette[num] )
        current_ax.set_xlabel('Phred quality score',fontsize=16)
        current_ax.set_ylabel('Count',fontsize=16)
        #  ============================
        #  remaining blank plots
        #  ============================
        if remainder > 0:
            for num in list(range(remainder)):
                i = (row_count * col_count) - remainder + num # continue cycle
                i = (row_count * col_count) - i - 1 # reverse plot cycle
                try:
                    current_ax = ax[indices[i][0], indices[i][1]]
                except (TypeError, IndexError) as e:
                    if len(ax.shape) == 1 and ax.shape[0]:
                        current_ax = ax[(row_count * col_count) - num - 1,] # for plots with only one row when matplot leaves second value blank
                    else:
                        current_ax = ax
                current_ax.axes.get_xaxis().set_visible(False)
                current_ax.axes.get_yaxis().set_visible(False)
                for child in current_ax.get_children():
                    if isinstance(child, matplotlib.spines.Spine):
                        child.set_color('#ffffff')


def prep_flagstat(flagstat_file, samples):
    '''
        Prep project-level summary of Flagstat results. Subsampled to list in
        tumor-normal pairs.
    '''
    data = pd.read_csv(flagstat_file, sep='\t')
    data = data.rename(index=str, columns={'sample': 'sample_id'})
    data['unmapped'] = data.apply(lambda row : row.total - row.mapped, axis=1)
    data['not_paired'] = data.apply(lambda row : row.total - row['properly paired'], axis=1)
    data_percent = data[['sample_id', 'duplicates', 'unmapped', 'not_paired', 'singletons', 'with mate mapped to a different chr', 'total']].copy()
    data_percent['duplicates'] = data_percent.apply(lambda row : (row.duplicates / float(row.total)) * 100, axis=1)
    data_percent['unmapped'] = data_percent.apply(lambda row : (row.unmapped / float(row.total)) * 100, axis=1)
    data_percent['not_paired'] = data_percent.apply(lambda row : (row.not_paired / float(row.total)) * 100, axis=1)
    data_percent['singletons'] = data_percent.apply(lambda row : (row.singletons / float(row.total)) * 100, axis=1)
    data_percent['with mate mapped to a different chr'] = data_percent.apply(lambda row : (row['with mate mapped to a different chr'] / float(row.total)) * 100, axis=1)
    data_percent.columns = ['sample_id', 'duplicates', 'unmapped', 'not_paired', 'singletons', 'mate_diff_chr', 'total']
    data_percent = data_percent.drop(columns=['total'])
    data_melt = pd.melt(data_percent,
                        id_vars=['sample_id'],
                        value_vars=['duplicates', 'unmapped', 'not_paired', 'singletons', 'mate_diff_chr'],
                        var_name='Metric',
                        value_name='Percent')
    data_melt = data_melt[data_melt.sample_id.isin(samples)]
    return data_melt


def plot_flagstat(data_melt, ax):
    '''
        Plot project-level summary of Flagstat results
    '''
    ax_plot = sns.boxplot(x="Metric", y="Percent", palette="Set2",
                          data=data_melt, ax=ax)
    ax_plot = sns.stripplot(x="Metric", y="Percent", data=data_melt,
                             size=4, alpha=0.50, jitter=True,
                            edgecolor="gray", color='black',
                            linewidth=1, ax=ax)
    ax_plot.axes.set_title("Alignment stats",fontsize=20)
    ax_plot.set_ylabel("Percent of total reads",fontsize=16)
    ax_plot.set_xlabel("QC metric",fontsize=16)
    max_value = data_melt.Percent.max()
    if max_value > 50:
        ax_plot.set_ylim([0, max_value + 10])
    else:
        ax_plot.set_ylim([0, 50])
    ax_plot.tick_params(labelsize=15)
    return ax


def main():
    reformatted_manifest = sys.argv[1]
    library = sys.argv[2]
    out_prefix = sys.argv[3]
    layout_qc(out_prefix, library, reformatted_manifest)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
