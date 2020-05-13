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
    results['jobname'] = results.apply(lambda row: generalize_jobname(row.jobname, samples), axis=1)
    return results


def convert_to_GB(mem, mem_units):
    '''
        Convert all units to same scale.
    '''
    if str(mem) == 'nan':
        return 0
    # convert mem per node (e.g. Mn) to units for mem
    mem_units = str(mem_units).replace('nan', 'B')
    mem_units = re.sub('n$', '', mem_units)
    if str(mem_units) == 'B':
        mem = mem / 1024.0 / 1024.0 / 1024.0
        return mem
    elif mem_units == 'K':
        mem = mem / 1024.0 / 1024.0
        return mem
    elif mem_units == 'M':
        mem = mem / 1024.0
        return mem
    elif mem_units == 'G':
        return mem
    else:
        log.error('Unknown units for mem : ' + str(mem) + '|' + str(mem_units) + '|')
        sys.exit(0)


def format_columns(results, samples):
    '''
        Calculate time elapsed and convert timestamps to datetime objects.
    '''
    results = results[(results.end_time != '-/-')].copy()
    results['queue_time'] = pd.to_datetime(results.queue_time, infer_datetime_format=True)
    week = ['Monday',
            'Tuesday',
            'Wednesday',
            'Thursday',
            'Friday',
            'Saturday',
            'Sunday']
    results['queue_weekday'] = results.apply(lambda row : week[row.queue_time.weekday()], axis=1)
    results['start_time'] = pd.to_datetime(results.start_time, infer_datetime_format=True, errors='coerce')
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



def layout(results, out_prefix):
    '''
        Arrange plots for report.
    '''
    plt.clf()
    fig = plt.figure(figsize=(14, 10))
    ax1 = fig.add_subplot(2, 4, 1)
    axes = [ax1] + [fig.add_subplot(2, 4, i, sharey=ax1) for i in range(2, 7)]
    axes.append(fig.add_subplot(2, 4, 7))
    axes.append(fig.add_subplot(2, 4, 8))
#    fig, ((ax1, ax2, ax3, ax4),(ax5, ax6, ax7, ax8)) = plt.subplots(nrows=2,
#                                                                    ncols=4,
#                                                                    sharey=True)
#    fig.set_size_inches(14, 10)

    axes = make_boxplots(axes, results)
    axes = make_violin_plots(axes, results)
    axes = make_violin_plots_mem(axes, results)
    plt.tight_layout()
    out_file = ''.join([out_prefix + '_resources.png'])
    plt.savefig(out_file, dpi=600)
    out_job_file = out_prefix + '_plot_results.csv'
    results = results[['jobname', 'job_id', 'taskid', 'exit_status', 'failed_code', 'failed_message',
                       'ru_wallclock', 'cpu_eff', 'mem_eff',
                       'top_mem', 'top_mem_units',  'requested_mem', 'requested_mem_units',
                       'cpu_time', 'cpu_total', 'end_time',
                        'maxrss', 'maxrss_units', 'maxvmem', 'maxvmem_units', 'mem_type',
                        'ncpus', 'queue_time', 'requested_cores', 'start_time',
                        'workflow', 'queue_weekday',
                        'wait_time', 'wait_time_m', 'run_time', 'run_time_m',
                        'wait_run_time', 'wait_run_time_m', 'total_core_hours',
                        'avg_core_hours', 'components']]
    results.sort_values(['exit_status', 'failed_code'], ascending=False).to_csv(out_job_file,
                                                                                index=False,
                                                                                quoting=csv.QUOTE_NONE)
    return True


def make_boxplots(axes, results):
    '''
        Plots run time, wait time and end-to-end time.
        Also plots wait time by day of the week.
    '''
    ax1_plot = sns.boxplot(x="jobname", y="wait_time_m", palette="Set2", data=results, ax=axes[0])
    ax1_plot = sns.stripplot(x="jobname", y="wait_time_m", data=results,
                             size=4, alpha=0.50, jitter=True, edgecolor="gray", color='black', linewidth=1, ax=axes[0])
    ax1_plot.axes.set_title("Wait time (m)",fontsize=10)
    ax1_plot.set_xlabel("Job name",fontsize=8)
    ax1_plot.set_ylabel("Wait time (m)",fontsize=8)
    ax1_plot.tick_params(labelsize=5)
    ax1_plot.set_xticklabels(ax1_plot.get_xticklabels(), rotation=65)
    ax2_plot = sns.boxplot(x="jobname", y="run_time_m", palette="Set2", data=results, ax=axes[1])
    ax2_plot = sns.stripplot(x="jobname", y="run_time_m", data=results,
                          size=4, alpha=0.50, jitter=True, edgecolor="gray", color='black', linewidth=1, ax=axes[1])
    ax2_plot.axes.set_title("Run time (m)",fontsize=10)
    ax2_plot.set_xlabel("Job name",fontsize=8)
    ax2_plot.set_ylabel("Run time (m)",fontsize=8)
    ax2_plot.tick_params(labelsize=5)
    ax2_plot.set_xticklabels(ax2_plot.get_xticklabels(), rotation=65)
    ax3_plot = sns.boxplot(x="jobname", y="wait_run_time_m", palette="Set2", data=results, ax=axes[2])
    ax3_plot = sns.stripplot(x="jobname", y="wait_run_time_m", data=results,
                          size=4, alpha=0.50, jitter=True, edgecolor="gray", color='black', linewidth=1, ax=axes[2])
    ax3_plot.axes.set_title("Combined wait and run time (m)",fontsize=10)
    ax3_plot.set_xlabel("Job name",fontsize=8)
    ax3_plot.set_ylabel("Total time (m)",fontsize=8)
    ax3_plot.tick_params(labelsize=5)
    ax3_plot.set_xticklabels(ax3_plot.get_xticklabels(), rotation=65)
    ax4_plot = sns.boxplot(x="queue_weekday", y="wait_run_time_m", palette="Set2", data=results, ax=axes[3])
    ax4_plot = sns.stripplot(x="queue_weekday", y="wait_run_time_m", data=results,
                             size=4, alpha=0.50, jitter=True, edgecolor="gray", color='black', linewidth=1, ax=axes[3])
    ax4_plot.axes.set_title("Wait time by day queued (m)",fontsize=10)
    ax4_plot.set_xlabel("Day",fontsize=8)
    ax4_plot.set_ylabel("Wait time (m)",fontsize=8)
    ax4_plot.tick_params(labelsize=5)
    return axes


def make_violin_plots(axes, results):
    '''
        Plots run time, wait time and end-to-end time.
        Takes exit status into account.
    '''
    ax5_plot = sns.violinplot(x="jobname", y="wait_time_m", scale='count',
                              inner="points", palette="Set2", hue="exit_status",
                              data=results, ax=axes[4])
    leg = ax5_plot.legend(loc='best', fontsize=5)
    leg.set_title('Exit status',prop={'size':5})
    ax5_plot.axes.set_title("Wait time (m)",fontsize=10)
    ax5_plot.set_xlabel("Job name",fontsize=8)
    ax5_plot.set_ylabel("Wait time (m)",fontsize=8)
    ax5_plot.tick_params(labelsize=5)
    ax5_plot.set_xticklabels(ax5_plot.get_xticklabels(), rotation=65)
    ax6_plot = sns.violinplot(x="jobname", y="run_time_m", scale='count',
                              inner="points", palette="Set2", hue="exit_status",
                              data=results, ax=axes[5])
    leg = ax6_plot.legend(loc='best', fontsize=5)
    leg.set_title('Exit status',prop={'size':5})
    ax6_plot.axes.set_title("Run time (m)",fontsize=10)
    ax6_plot.set_xlabel("Job name",fontsize=8)
    ax6_plot.set_ylabel("Run time (m)",fontsize=8)
    ax6_plot.tick_params(labelsize=5)
    ax6_plot.set_xticklabels(ax6_plot.get_xticklabels(), rotation=65)
    ax7_plot = sns.boxplot(x="jobname", y="avg_core_hours", palette="Set2",
                           data=results, ax=axes[6])
    ax7_plot = sns.stripplot(x="jobname", y="avg_core_hours", data=results,
                             linewidth=1, size=6, jitter=False, palette="Set2",
                             ax=axes[6])
    ax7_plot.axes.set_title("Average core hours",fontsize=10)
    ax7_plot.set_xlabel("Job name",fontsize=8)
    ax7_plot.set_ylabel("Core hours (h)",fontsize=8)
    ax7_plot.tick_params(labelsize=5)
    ax7_plot.set_xticklabels(ax7_plot.get_xticklabels(), rotation=65)
    return axes


def make_violin_plots_mem(axes, results):
    '''
        Plots max mem used by a program.
        Converts units where needed (e.g. M to G).
        Takes exit status into account.
    '''
    import matplotlib.patches as mpatches
    ax8_plot = sns.violinplot(x="jobname", y="top_mem", scale='count', inner="points", palette="Set2", hue="exit_status", data=results, ax=axes[7])
    ax8_plot = sns.stripplot(x="jobname", y="requested_mem", data=results, size=20,
                             marker='_', color="#cb00f5",
                             linewidth=1, ax=axes[7])
    handles, labels = ax8_plot.axes.get_legend_handles_labels()
    requested_patch = mpatches.Patch(color="#cb00f5", label='Requested mem')
    leg = ax8_plot.legend(handles=handles + [requested_patch],
                          labels=labels + ['Requested mem'],
                          loc='best', fontsize=5)
    leg.set_title('Exit status',prop={'size':5})
    ax8_plot.axes.set_title("Mem usage",fontsize=10)
    ax8_plot.set_xlabel("Job name",fontsize=8)
    ax8_plot.set_ylabel("Mem (GB)",fontsize=8)
    ax8_plot.tick_params(labelsize=5)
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
    if not results.empty:
        results = format_columns(results, samples)
        layout(results, out_prefix)
        report_summary(results, out_prefix)
    else:
        log.warning('No jobs have completed yet')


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
