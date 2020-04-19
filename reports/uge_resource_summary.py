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
import re
import csv
plt.switch_backend('agg')
##########################################################################
##############                  Custom functions              ############
##########################################################################


def get_samples(TN_file):
    '''
        Return list of tumor normal tuples.
    '''
    if not os.path.exists(TN_file):
        log.error('Tumor-normal file {0} cannot be found.\n'.format(TN_file))
        sys.exit(1)
    samples = list()
    with open(TN_file) as TN:
        for line in TN:
            if not '#'==line[0]:
                toks = line.strip().split()
                tumor = toks[0]
                try:
                    normal = toks[1]
                except:
                    continue
                samples.append(tumor)
                samples.append(normal)
    return set(samples)



def generalize_jobname(jobname, samples):
    '''
        Convert jobname to generalized version.
    '''
    if samples:
        matches = [sample_id for sample_id in samples if sample_id in jobname]
        for sample_id in sorted(matches, key=len, reverse=True):
            jobname = jobname.replace(sample_id, '')
        jobname = jobname.rstrip('--').rstrip('_')
    return jobname


def generalize_column(results, samples):
    '''
        Convert jobname to generalized version in dataframe.
    '''
    #  ============================
    #  change jobname
    #  ============================
    results['jobname'] = results.apply(lambda row: generalize_jobname(row.jobname,
                                                                      samples), axis=1)
    return results


def convert_to_GB(mem, mem_units):
    '''
        Convert all units to same scale.
    '''
    if mem_units == 'M':
        mem = mem / 1024.0
        return mem
    elif mem_units == 'G':
        return mem
    elif mem_units == 'B':
        mem = mem / 1024.0 / 1024.0 / 1024.0
        return mem
    else:
        log.error('Unknown units for mem : ' + mem_units)
        sys.exit(0)


def format_columns(results, samples):
    '''
        Calculate time elapsed and convert timestamps to datetime objects.
    '''
    results['queue_time'] = pd.to_datetime(results.queue_time, infer_datetime_format=True)
    week = ['Monday',
            'Tuesday',
            'Wednesday',
            'Thursday',
            'Friday',
            'Saturday',
            'Sunday']
    results['queue_weekday'] = results.apply(lambda row : week[row.queue_time.weekday()], axis=1)
    results['start_time'] = pd.to_datetime(results.start_time, infer_datetime_format=True)
    results['end_time'] = pd.to_datetime(results.end_time, infer_datetime_format=True)
    results['wait_time'] = results['start_time'] - results['queue_time']
    results['wait_time_m'] = results.apply(lambda row: (row.wait_time.total_seconds() / 60.0), axis=1)
    results['run_time'] = results['end_time'] - results['start_time']
    results['run_time_m'] = results.apply(lambda row: (row.run_time.total_seconds() / 60.0), axis=1)
    results['wait_run_time'] = results['end_time'] - results['queue_time']
    results['wait_run_time_m'] = results.apply(lambda row: (row.wait_run_time.total_seconds() / 60.0), axis=1)
    results['top_mem'] = results.apply(lambda row: convert_to_GB(row.top_mem, row.top_mem_units), axis=1)
    results['top_mem_units'] = results.apply(lambda row: 'G', axis=1)
    results['requested_mem'] = results.apply(lambda row: convert_to_GB(row.requested_mem, row.requested_mem_units), axis=1)
    results['requested_mem_units'] = results.apply(lambda row: 'G', axis=1)
    results = generalize_column(results, samples)
    grouped = results.groupby('jobname')
    results['total_core_hours'] = results.apply(lambda row: float(row.requested_cores) * float(grouped.sum().run_time_m[row.jobname]) / 60 , axis=1)
    results['avg_core_hours'] = results.apply(lambda row: (row.total_core_hours / float(row.components)) , axis=1)
    # eventually split this up by adding a identifier
    # (e.g. sample, pair or project accordingly to the job_ids file)
    return results


def layout_first(results, out_prefix):
    '''
        Arrange plots for report.
    '''
    #  ============================
    #  First boxplots
    #  ============================
    plt.clf()
    fig = plt.figure(figsize=(14, 10))
    ax1 = fig.add_subplot(2, 2, 1)
    axes = [ax1] + [fig.add_subplot(2, 2, i, sharey=ax1, sharex=ax1) for i in range(2, 4)]
    axes.append(fig.add_subplot(2, 2, 4, sharey=ax1))
    axes = make_boxplots(axes, results)
    plt.tight_layout()
    out_file = ''.join([out_prefix + '_resources_1.png'])
    plt.savefig(out_file, dpi=600)
    
def layout_second(results, out_prefix):
    '''
        Arrange plots for report.
    '''
    #  ============================
    #  Second violin plots
    #  ============================
    plt.clf()
    fig = plt.figure(figsize=(14, 10))
    ax1 = fig.add_subplot(2, 2, 1)
    axes = [ax1] + [fig.add_subplot(2, 2, i, sharey=ax1, sharex=ax1) for i in range(2, 3)]
    axes += [fig.add_subplot(2, 2, i, sharex=ax1) for i in range(3, 5)]
    axes = make_violin_plots(axes, results)
    axes = make_violin_plots_mem(axes, results)
    plt.tight_layout()
    out_file = ''.join([out_prefix + '_resources_2.png'])
    plt.savefig(out_file, dpi=600)
    out_job_file = out_prefix + '_plot_results.csv'
    results.to_csv(out_job_file, index=False, quoting=csv.QUOTE_NONE)
    return True


def make_boxplots(axes, results):
    '''
        Plots run time, wait time and end-to-end time.
        Also plots wait time by day of the week.
    '''
    ax1_plot = sns.boxplot(x="jobname", y="wait_time_m", palette="Set2", data=results, ax=axes[0])
    ax1_plot = sns.stripplot(x="jobname", y="wait_time_m", data=results,
                             size=4, alpha=0.50, jitter=True, edgecolor="gray", color='black', linewidth=1, ax=axes[0])
    ax1_plot.axes.set_title("Wait time (m)",fontsize=20)
    ax1_plot.set_xlabel("Job name",fontsize=16)
    ax1_plot.set_ylabel("Wait time (m)",fontsize=16)
    ax1_plot.tick_params(labelsize=10)
    ax1_plot.set_xticklabels(ax1_plot.get_xticklabels(), rotation=65)
    ax2_plot = sns.boxplot(x="jobname", y="run_time_m", palette="Set2", data=results, ax=axes[1])
    ax2_plot = sns.stripplot(x="jobname", y="run_time_m", data=results,
                          size=4, alpha=0.50, jitter=True, edgecolor="gray", color='black', linewidth=1, ax=axes[1])
    ax2_plot.axes.set_title("Run time (m)",fontsize=20)
    ax2_plot.set_xlabel("Job name",fontsize=16)
    ax2_plot.set_ylabel("Run time (m)",fontsize=16)
    ax2_plot.tick_params(labelsize=10)
    ax2_plot.set_xticklabels(ax2_plot.get_xticklabels(), rotation=65)
    ax3_plot = sns.boxplot(x="jobname", y="wait_run_time_m", palette="Set2", data=results, ax=axes[2])
    ax3_plot = sns.stripplot(x="jobname", y="wait_run_time_m", data=results,
                          size=4, alpha=0.50, jitter=True, edgecolor="gray", color='black', linewidth=1, ax=axes[2])
    ax3_plot.axes.set_title("Combined wait and run time (m)",fontsize=20)
    ax3_plot.set_xlabel("Job name",fontsize=16)
    ax3_plot.set_ylabel("Total time (m)",fontsize=16)
    ax3_plot.tick_params(labelsize=10)
    ax3_plot.set_xticklabels(ax3_plot.get_xticklabels(), rotation=65)
    ax4_plot = sns.boxplot(x="queue_weekday", y="wait_run_time_m", palette="Set2", data=results, ax=axes[3])
    ax4_plot = sns.stripplot(x="queue_weekday", y="wait_run_time_m", data=results,
                             size=4, alpha=0.50, jitter=True, edgecolor="gray", color='black', linewidth=1, ax=axes[3])
    ax4_plot.axes.set_title("Wait time by day queued (m)",fontsize=20)
    ax4_plot.set_xlabel("Day",fontsize=16)
    ax4_plot.set_ylabel("Wait time (m)",fontsize=16)
    ax4_plot.tick_params(labelsize=10)
    return axes


def make_violin_plots(axes, results):
    '''
        Plots run time, wait time and end-to-end time.
        Takes exit status into account.
    '''
    ax5_plot = sns.violinplot(x="jobname", y="wait_time_m", scale='count',
                              inner="points", palette="Set2", hue="exit_status",
                              data=results, ax=axes[0])
    leg = ax5_plot.legend(loc='best', fontsize=10)
    leg.set_title('Exit status',prop={'size':15})
    ax5_plot.axes.set_title("Wait time (m)",fontsize=20)
    ax5_plot.set_xlabel("Job name",fontsize=16)
    ax5_plot.set_ylabel("Wait time (m)",fontsize=16)
    ax5_plot.tick_params(labelsize=10)
    ax5_plot.set_xticklabels(ax5_plot.get_xticklabels(), rotation=65)
    ax6_plot = sns.violinplot(x="jobname", y="run_time_m", scale='count',
                              inner="points", palette="Set2", hue="exit_status",
                              data=results, ax=axes[1])
    leg = ax6_plot.legend(loc='best', fontsize=10)
    leg.set_title('Exit status',prop={'size':15})
    ax6_plot.axes.set_title("Run time (m)",fontsize=20)
    ax6_plot.set_xlabel("Job name",fontsize=16)
    ax6_plot.set_ylabel("Run time (m)",fontsize=16)
    ax6_plot.tick_params(labelsize=10)
    ax6_plot.set_xticklabels(ax6_plot.get_xticklabels(), rotation=65)
    ax7_plot = sns.boxplot(x="jobname", y="avg_core_hours", palette="Set2",
                           data=results, ax=axes[2])
    ax7_plot = sns.stripplot(x="jobname", y="avg_core_hours", data=results,
                             linewidth=1, size=12, jitter=False, palette="Set2",
                             ax=axes[2])
    ax7_plot.axes.set_title("Average core hours",fontsize=20)
    ax7_plot.set_xlabel("Job name",fontsize=16)
    ax7_plot.set_ylabel("Core hours (h)",fontsize=16)
    ax7_plot.tick_params(labelsize=10)
    ax7_plot.set_xticklabels(ax7_plot.get_xticklabels(), rotation=65)
    return axes


def make_violin_plots_mem(axes, results):
    '''
        Plots max mem used by a program.
        Converts units where needed (e.g. M to G).
        Takes exit status into account.
    '''
    import matplotlib.patches as mpatches
    ax8_plot = sns.violinplot(x="jobname", y="top_mem", scale='count', inner="points", palette="Set2", hue="exit_status", data=results, ax=axes[3])
    ax8_plot = sns.stripplot(x="jobname", y="requested_mem", data=results, size=20,
                             marker='_', color="#cb00f5",
                             linewidth=1, ax=axes[3])
    handles, labels = ax8_plot.axes.get_legend_handles_labels()
    requested_patch = mpatches.Patch(color="#cb00f5", label='Requested mem')
    leg = ax8_plot.legend(handles=handles + [requested_patch],
                          labels=labels + ['Requested mem'],
                          loc='best', fontsize=10)
    leg.set_title('Exit status',prop={'size':15})
    ax8_plot.axes.set_title("Mem usage",fontsize=20)
    ax8_plot.set_xlabel("Job name",fontsize=16)
    ax8_plot.set_ylabel("Mem (GB)",fontsize=16)
    ax8_plot.tick_params(labelsize=10)
    ax8_plot.set_xticklabels(ax8_plot.get_xticklabels(), rotation=65)
    return axes


def report_summary(results, out_prefix):
    '''
        Give project-wide stats.
    '''
    pipeline_runtime = max(results['end_time']) - min(results['queue_time'])
    out_file = ''.join([out_prefix, '_summary.txt'])
    grouped_results = results.groupby('jobname')
    with open(out_file, 'w') as out:
        log.info('PIPELINE RUNTIME : ' + str(pipeline_runtime) + '\n')
        log.info('RUNTIME METRICS BY JOBNAME:\n')
        log.info(str(grouped_results.run_time.describe()))
        out.write('PIPELINE RUNTIME : ' + str(pipeline_runtime) + '\n')
        out.write('RUNTIME METRICS BY JOBNAME:' + '\n')
        out.write(str(grouped_results.run_time.describe() ))


def run_analysis(results_file, out_prefix, samples):
    '''
        Run program from main or kancero.
    '''
    results = pd.read_csv(results_file)
    results = format_columns(results, samples)
    layout_first(results, out_prefix)
    layout_second(results, out_prefix)
    report_summary(results, out_prefix)


def main():
    results_file = sys.argv[1]
    out_prefix = sys.argv[2]
    samples = False
    if len(sys.argv) > 3:
        TN_file = sys.argv[3]
        samples = get_samples(TN_file)
    run_analysis(results_file, out_prefix, samples)


##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
