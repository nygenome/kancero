#!/usr/bin/env python
#	USAGE: import uge_resource
#   DESCRIPTION: Functions returns resource and run run details for a given uge
#   JOB_ID. For more details see help(uge_resource).
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2015) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
# Version: 0.1
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################
import sys
import os
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
util_dir = os.path.abspath(parent_dir + '/../util')
sys.path.append(util_dir)
import logging as log
import re
from subprocess import Popen, PIPE
import datetime
import pprint
import pandas as pd
import numpy as np
from collections import OrderedDict, defaultdict
import csv
##########################################################################
##############                  Custom functions              ############
##########################################################################

# ('results', '==============================================================\nqname        long.q              \nhostname     pi2dc4-0044.nygenome.org\ngroup        users               \nowner        jshelton            \nproject      compbio             \ndepartment   defaultdepartment   \njobname      strelka2_exome      \njobnumber    2213978             \ntaskid       2                   \naccount      sge                 \npriority     0                   \ncwd          NONE                \nsubmit_host  jshelton-vm.nygenome.org\nsubmit_cmd   /opt/uge/bin/lx-amd64/qsub -sync no -t 1-3 -P compbio -pe smp 4 -l h_rss=8G -N strelka2_exome -o /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_beta/logs/strelka2_exome_$JOB_ID_$TASK_ID.o.txt -e /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_beta/logs/strelka2_exome_$JOB_ID_$TASK_ID.e.txt -hold_jid {} /gpfs/commons/home/jshelton/pipelines/somatic/util/run_array.sh /data/analysis/NYGC/Project_preprocess_somatic_GRCh37_beta/scripts/qsub_strelka2_exome.txt\nqsub_time    01/08/2018 10:56:10.351\nstart_time   01/08/2018 10:56:12.431\nend_time     01/08/2018 10:56:14.514\ngranted_pe   smp                 \nslots        4                   \nfailed       0    \ndeleted_by   NONE\nexit_status  1                   \nru_wallclock 2.083        \nru_utime     0.211        \nru_stime     0.167        \nru_maxrss    11288               \nru_ixrss     0                   \nru_ismrss    0                   \nru_idrss     0                   \nru_isrss     0                   \nru_minflt    21639               \nru_majflt    13                  \nru_nswap     0                   \nru_inblock   30440               \nru_oublock   256                 \nru_msgsnd    0                   \nru_msgrcv    0                   \nru_nsignals  0                   \nru_nvcsw     3748                \nru_nivcsw    206                 \nwallclock    3.063        \ncpu          0.379        \nmem          0.001             \nio           0.003             \niow          0.000             \nioops        745                 \nmaxvmem      220.938M\nmaxrss       2.773M\nmaxpss       515.000K\narid         undefined\njc_name      NONE\n')


def get_job_ids(job_ids_file):
    '''
        Grab from file with one id per line. If
        two lines exist the second is the number of components.
        This can be used to calculate core hours for a sample.
    '''
    if not os.path.isfile(job_ids_file): # no file
        sys.exit(0)
    job_ids = []
    data = pd.read_csv(job_ids_file, header=None)
    if data.dropna().empty: # no data
        sys.exit(0)
    elif data.columns.size == 3:
        columns = ['job_id', 'components', 'workflow']
        data.columns = columns
    elif data.columns.size == 2:
        columns = ['job_id', 'components']
        data.columns = columns
    elif data.columns.size == 1:
        columns = ['job_id']
        data.columns = columns
        data['components'] = False
    else:
        log.error('should have between 1 and 3 columns')
        print(data)
        sys.exit(1)
    data['job_id'] = data['job_id'].astype(str)
    return data


def refine_times(times):
    '''
        Return the longest match to the runtime results.
    '''
    new_times = [max(time, key=len) for time in times]
    return new_times


def get_job_metrics(job_id, components, workflow=np.nan):
    '''
        For a given JOB_ID the function calls qacct on an uge cluster and 
        returns the job's maxvmem, maxvmem units, ru_wallclock (s) and
        exit_status.
    '''
    lines = []
    if len(job_id) < 7:
        return False
    results = Popen(['qacct' , '-j', job_id], stdout=PIPE).communicate()
    if '' == results[0]:
        log.warning('No record of job ' + job_id + '. Job may still be running.')
        return False
    # get mem, exit status and time from uge
    exit_status_info = re.findall('exit_status\s+(\d+).*\n', results[0])
    cpu_info = re.findall('cpu\s+(\d+[.]\d+)', results[0])
    ru_wallclock_info = re.findall('ru_wallclock\s+(\d+[.]\d+)', results[0])
    maxvmem_info = re.findall('maxvmem\s+(\d+[.]\d+)(\w+)\n', results[0])
    maxrss_info = re.findall('maxrss\s+(\d+[.]\d+)(\w+)\n', results[0])
    jobnames = re.findall('jobname\s+(\S+)\s*\n', results[0]) # job name can include any non-whitespace character
    failed = re.findall('failed\s+(\d+)\s+:\s+(.*)\n', results[0])
    qsub_times = re.findall('qsub_time\s+(\d+/\d+/\d+ \d+:\d+:\d+[.]\d+)\n|qsub_time\s+(-/-)\n', results[0])
    qsubs = re.findall('submit_cmd\s+.*pe\s+smp\s+(\d+)\s+\-l\s+h_rss=(\d+)(\w+)\s+\-N', results[0])
    mem_type = 'rss'
    if len(qsubs) == 0:
        qsubs = re.findall('submit_cmd\s+.*pe\s+smp\s+(\d+)\s+\-l\s+h_vmem=(\d+)(\w+)\s+\-N', results[0])
        mem_type = 'vmem'
    start_times = re.findall('start_time\s+(\d+/\d+/\d+ \d+:\d+:\d+[.]\d+)\n|start_time\s+(-/-)\n', results[0])
    end_times = re.findall('end_time\s+(\d+/\d+/\d+ \d+:\d+:\d+[.]\d+)\n|end_time\s+(-/-)\n', results[0])
    taskids = re.findall('taskid\s+(\d+)\s+\n', results[0])
    if exit_status_info is not None:
        for num, exit_status in enumerate(exit_status_info):
            cpu_time = cpu_info[num][0]
            maxvmem = maxvmem_info[num][0]
            maxrss = maxrss_info[num][0]
            maxrss_units = maxrss_info[num][1]
            maxvmem_units = maxvmem_info[num][1]
            requested_cores = qsubs[num][0]
            requested_mem = qsubs[num][1]
            requested_mem_units = qsubs[num][2]
            try:
                failed_code = failed[num][0]
                failed_message = failed[num][1]
            except IndexError:
                failed_code = np.nan
                failed_message = np.nan
            if str(maxvmem_units).isdigit():
                maxvmem = maxvmem + maxvmem_units
                maxvmem_units = 'B'
            elif str(maxvmem_units) == '':
                maxvmem = 0
                maxvmem_units = 'B'
            if str(maxrss_units).isdigit():
                maxrss = maxrss + maxrss_units
                maxrss_units = 'B'
            elif str(maxrss_units) == '':
                maxrss = 0
                maxrss_units = 'B'
            ru_wallclock = ru_wallclock_info[num]
            jobname = jobnames[num]
            qsub_time = qsub_times[num]
            start_time = start_times[num]
            end_time = end_times[num]
            taskid = taskids[num]
            if mem_type == 'vmem':
                top_mem = maxvmem
                top_mem_units = maxvmem_units
            elif mem_type == 'rss':
                top_mem = maxrss
                top_mem_units = maxrss_units
            lines += [{'jobname' : jobname,
                      'job_id' : job_id,
                      'taskid' : taskid,
                      'maxvmem' : maxvmem,
                      'maxrss' : maxrss,
                      'top_mem' : top_mem,
                      'top_mem_units' : top_mem_units,
                      'mem_type' : mem_type,
                      'maxvmem_units' : maxvmem_units,
                      'ru_wallclock' : ru_wallclock,
                      'exit_status' : exit_status,
                      'qsub_time' : qsub_time,
                      'start_time' : start_time,
                      'end_time' : end_time,
                      'requested_cores' : requested_cores,
                      'requested_mem' : requested_mem,
                      'requested_mem_units' : requested_mem_units,
                      'failed_code' : str(failed_code),
                      'failed_message' : failed_message,
                      'cpu_time' : cpu_time,
                      'workflow' : workflow,
                      'components' : components}]
    return lines


def get_results(job_ids_file, out_prefix):
    '''
        Run program from main or kancero.
    '''
    data = get_job_ids(job_ids_file)
    if 'workflow' in data.columns:
        data['lines'] = data.apply(lambda row: get_job_metrics(row.job_id, row.components, row.workflow), axis=1)
    elif 'components' in data.columns:
        data['lines'] = data.apply(lambda row: get_job_metrics(row.job_id, row.components, np.nan), axis=1)
    else:
        data['lines'] = data.apply(lambda row: get_job_metrics(row.job_id, 1, np.nan), axis=1)
    out_job_file = out_prefix + '_results.csv'
    data = data[(data.lines != False)].copy()
    tasks = [task for array in data['lines'] for task in array]
    results = pd.DataFrame(tasks)
    results.replace({'-/-' : np.nan},
                    regex=True)
    try:
        if results.job_id.count() > 0:
            results['qsub_time'] = refine_times(results.qsub_time.values)
            results['start_time'] = refine_times(results.start_time.values)
            results['end_time'] = refine_times(results.end_time.values)
            results.to_csv(out_job_file, index=False, quoting=csv.QUOTE_NONE, escapechar='\\')
            return True
    except AttributeError:
        log.warning('no job_id in file ' + job_ids_file)
    return False


def main():
    job_ids_file = sys.argv[1]
    job_ids_file_name = os.path.basename(job_ids_file).replace('.txt', '')
    job_ids_dir = os.path.dirname(job_ids_file)
    job_ids_file_prefix = os.path.join(job_ids_dir, job_ids_file_name)
    data = get_job_ids(job_ids_file)
    get_results(job_ids_file, job_ids_file_prefix)

##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
