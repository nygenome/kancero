#!/usr/bin/env python2.7
################################################################################
#	USAGE:
#   DESCRIPTION: Script to submit jobs to the project queue.
#   Created by Jennifer M Shelton
################################################################################
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2017) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 0.1
# Author: Jennifer M Shelton Vladimir Vacic (vvacic@nygenome.org)
##################### /COPYRIGHT ###############################################
################################################################################
import os
import re
import sys
import subprocess
from subprocess import Popen, PIPE
import logging as log
import random

queue_submit = re.compile('Your job (\d+) \(')

def run_script(interpreter, script, testing=False):
    '''
        Run script
    '''
    ################################
    # Write comand
    ################################
    command_list = [interpreter, script]
    command_line = ' '.join(command_list) # Join for grammatically correct command :)
    sys.stdout.write(command_line + '\n')
    ################################
    # run command
    ################################
    if testing: # add fake job ids for tests
        print('Fake run of script...')
        return True
    else:
        ################################
        # run
        ################################
        run = Popen(command_list, stdout=PIPE,stderr=subprocess.STDOUT) # split
        # for proper Popend call
        while True:
            line = run.stdout.readline()
            if line != '':
                sys.stdout.write(line)
            if line == '' and run.poll() != None:
                break
        run.wait()
        if run.returncode == 0:
            log.info('Completed running script without reporting an error')
            return True
        else:
            log.error('failed with exit status: ' + str(run.returncode))
            return False


def submit_job(script, arg_list, logfile="output.txt", cores=1, wait_for=None, job_name=None, h_vmem=None, q_project='compbio', sync="no", additional_args=None, testing=False):
    '''
        Submit qsubs from scripts, creates a file of qsub commands (and 
        displays them on screen). Writes/appends to a qdel command for 
        the days projects to <logfile_directory>/qdel_command_Y-m-d.sh.
        execute with
        bash <project_directory>/QSUB_OUT_ERR/qdel_command_Y-m-d.sh
        e.g.
        bash <project_directory>/QSUB_OUT_ERR/qdel_command_2016-08-25.sh
        
        Makes all created files and directories group writable.
    '''
    if additional_args is None:
        additional_args=[]
    ################################
    # Make qdel file for days jobs
    ################################
    from time import strftime # custom module
    from datetime import datetime, timedelta
    time_stamp = strftime("%Y-%m-%d")
    log_dir = os.path.dirname(logfile)
    qdel_file = log_dir + '/qdel_command_' + time_stamp + '.sh' # make a file for deletion of jobs later
    if not os.path.isdir(log_dir):
        os.mkdir(log_dir, 0770)
    if not os.path.isfile(qdel_file):
        with open(qdel_file,'w') as qdel:
            qdel.write('#!/bin/bash\n')
            qdel.write('qdel ')
        try:
            os.chmod(qdel_file, 0660)
        except OSError:
            pass # group members can't chmod but if the file exists it was already 660
    ################################
    # Fix variables
    ################################
    QSUB = "/opt/uge/bin/lx-amd64/qsub"
    if job_name is None:
        name = ''
    else:
        name = "-N " + job_name
        
    if wait_for is None:
        wait_for = ''
    else:
        if isinstance(wait_for, list):
            jobs = [wait for wait in wait_for if wait != '']
            if len(jobs) > 0:
                wait_for = ",".join(jobs)
            else:
                wait_for = '{}'
        wait_for = "-hold_jid " + wait_for
    if h_vmem is None:
        h_vmem = ''
    else:
        h_vmem = "-l h_vmem=" + h_vmem
        
    add_args = " ".join(additional_args) # additional args to qsub go here
    ################################
    # Write comand
    ################################
    command_list = [QSUB,
                    '-sync', sync,
                    add_args,
                    '-P', q_project,
                    '-pe smp', str(cores),
                    h_vmem,
                    name,
                    '-j', 'yes',
                    '-o', logfile,
                    '-e', logfile,
                    wait_for,
                    script] + arg_list
    command_line = ' '.join(command_list)
    sys.stdout.write(command_line + '\n')
    ################################
    # Write qsub
    ################################
    time_stamp_long = strftime("%Y-%m-%dT%H:%M:%S")
    i = 1
    # ==============================
    # hack switch to taking
    # project dir as arg
    # ==============================
    script_dir = re.sub('QSUB_OUT_ERR','scripts',os.path.dirname(logfile))
    script_dir = re.sub('logs','scripts',os.path.dirname(logfile))
    if not os.path.isdir(script_dir):
        os.mkdir(script_dir, 0770)
    while True:
        qsub_file = script_dir + '/qsub_' + job_name + '_' + str(i) + '_' \
            + time_stamp_long + '.sh'
        if not os.path.isfile(qsub_file):
            with open(qsub_file,'w') as qsub:
                qsub.write('#!/bin/bash\n')
                qsub.write(command_line + '\n')
                break
            try:
                os.chmod(qsub_file, 0660)
            except OSError:
                pass # group members can't chmod but if the file exists it was already 660
        else:
            i += 1
    ################################
    # Create fake job ids (if needed)
    ################################
    if testing: # add fake job ids for tests
        job_id = ''.join([str(x) for x in random.sample(range(0,10), 5)])
        print('Fake submission of ' + job_id)
    else:
        ################################
        # Submit qsub
        ################################
        run = Popen(['bash', qsub_file ], stdout=PIPE,stderr=subprocess.STDOUT) # split
        # for proper Popend call
        job_id = ''
        while True:
            line = run.stdout.readline()
            if line != '':
                sys.stdout.write(line)
                if queue_submit.match(line) != None:
                    job_id = queue_submit.match(line).group(1)
            if line == '' and run.poll() != None:
                break
        run.wait()
        if run.returncode == 0:
            log.info('Completed qsub without cluster reporting an error: ' + str(job_id))
        else:
            log.error('submission failed with exit status: ' + str(run.returncode))
            job_id = ''.join([str(x) for x in random.sample(range(0,10), 5)])
            print('Fake submission id of ' + job_id)
    ################################
    # Update qdel file for day's jobs
    ################################
    if logfile is not None:
        with open(qdel_file,'a') as qdel:
            qdel.write(job_id + ' ')
    return(job_id)


def submit_array_job(script, arg_list,
                     logfile="output.txt",
                     cores=1, wait_for='{}', job_name='kancero_job',
                     h_vmem='1G', q_project='compbio', sync="no",
                     additional_args=None,
                     array_count=1, testing=False):
    '''
        Submit array job qsubs from scripts, creates a file of qsub commands (and
        displays them on screen). Writes/appends to a qdel command for
        the days projects to <logfile_directory>/qdel_command_Y-m-d.sh.
        execute with
        bash <project_directory>/QSUB_OUT_ERR/qdel_command_Y-m-d.sh
        e.g.
        bash <project_directory>/QSUB_OUT_ERR/qdel_command_2016-08-25.sh
        
        Makes all created files and directories group writable.
    '''
    ################################
    # Make qdel file for days jobs
    ################################
    from time import strftime # custom module
    from datetime import datetime, timedelta
    time_stamp = strftime("%Y-%m-%d")
    log_dir = os.path.dirname(logfile)
    qdel_file = log_dir + '/qdel_command_' + time_stamp + '.sh' # make a file for deletion of jobs later
    if not os.path.isdir(log_dir):
        os.mkdir(log_dir, 0770)
    if not os.path.isfile(qdel_file):
        with open(qdel_file,'w') as qdel:
            qdel.write('#!/bin/bash\n')
            qdel.write('qdel ')
        try:
            os.chmod(qdel_file, 0660)
        except OSError:
            pass # group members can't chmod but if the file exists it was already 660
    ################################
    # Fix variables
    ################################
    QSUB = "/opt/uge/bin/lx-amd64/qsub"
    if not wait_for == '{}':
        jobs = [wait for wait in wait_for if wait != '']
        if len(jobs) > 0:
            wait_for = ",".join(jobs)
        else:
            wait_for = '{}'

    if additional_args is None:
        additional_args=[]
    add_args = " ".join(additional_args) # -V
    ################################
    # Write comand
    ################################
    command_list = [QSUB,'-sync', sync, add_args,
                    '-t', '1-' + str(array_count),
                    '-tc', '200',
                    '-P', q_project,
                    '-pe smp', str(cores),
                    '-l h_vmem=' + h_vmem,
                    '-N', job_name,
                    '-j', 'yes',
                    '-o', logfile,
                    '-e', logfile,
                    '-hold_jid ', wait_for,
                    script] + arg_list
    command_line = ' '.join(command_list) # Join for grammatically correct command :)
    sys.stdout.write(command_line + '\n')
    ################################
    # Write qsub
    ################################
    time_stamp_long = strftime("%Y-%m-%dT%H:%M:%S")
    i = 1
    # ==============================
    # hack switch to taking
    # project dir as arg
    # ==============================
    script_dir = re.sub('QSUB_OUT_ERR','scripts',os.path.dirname(logfile))
    script_dir = re.sub('logs','scripts',os.path.dirname(logfile))
    if not os.path.isdir(script_dir):
        os.makedirs(script_dir, 0770)
    while True:
        qsub_file = script_dir + '/qsub_' + job_name + '_' + str(i) + '_' \
            + time_stamp_long + '.sh'
        if not os.path.isfile(qsub_file):
            with open(qsub_file,'w') as qsub:
                qsub.write('#!/bin/bash\n')
                qsub.write(command_line + '\n')
                break
            try:
                os.chmod(qsub_file, 0660)
            except OSError:
                pass # group members can't chmod but if the file exists it was already 660
        else:
            i += 1
    ################################
    # Create fake jobids (if needed)
    ################################
    if testing: # add fake job ids for tests
        job_id = ''.join([str(x) for x in random.sample(range(0,10), 5)])
        print('Fake submission of ' + job_id)
    else:
        ################################
        # Submit qsub
        ################################
        run = Popen(['bash', qsub_file ], stdout=PIPE,stderr=subprocess.STDOUT) # split
        # for proper Popend call
        job_id = ''
        array_submit = re.compile('.*job-array (.*)\.1-.*')
        while True:
            line = run.stdout.readline()
            if line != '':
                sys.stdout.write(line)
                if array_submit.match(line) != None:
                    job_id = array_submit.match(line).group(1)
            if line == '' and run.poll() != None:
                break
        run.wait()
        if run.returncode == 0:
            log.info('Completed qsub without cluster reporting an error: ' + str(job_id))
        else:
            log.error('failed with exit status: ' + str(run.returncode))
            log.error('submission failed with exit status: ' + str(run.returncode))
            job_id = ''.join([str(x) for x in random.sample(range(0,10), 5)])
            print('Fake submission id of ' + job_id)
    ################################
    # Update qdel file for day's jobs
    ################################
    if logfile is not None: #why test logfile?
        with open(qdel_file,'a') as qdel:
            qdel.write(job_id + ' ')
    return(job_id)

