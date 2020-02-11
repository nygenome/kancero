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

queue_submit = re.compile('Submitted\s+batch\s+job\s+(\d+)')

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


def submit_job(script, arg_list, logfile="output.txt", cores=1, wait_for=None,
               job_name=None, pipe_name=None,
               h_vmem='1G', q_project='compbio', sync="no",
               additional_args=None, testing=False):
    '''
        Submit sbatches from scripts, creates a file of sbatch commands (and
        displays them on screen). Writes/appends to a scancel command for
        the days projects to <logfile_directory>/scancel_command_Y-m-d.sh.
        execute with
        bash <project_directory>/scripts/scancel_command_Y-m-d.sh
        e.g.
        bash <project_directory>/scripts/scancel_command_2016-08-25.sh
        
        Makes all created files and directories group writable.
        additional_args will modify the sbatch command
        arg_list will modify the script called by the cluster
    '''
    if additional_args is None:
        additional_args=[]
    ################################
    # Make scancel file for days jobs
    ################################
    from time import strftime # custom module
    from datetime import datetime, timedelta
    time_stamp = strftime("%Y-%m-%d")
    log_dir = os.path.dirname(logfile)
    scancel_file = log_dir + '/scancel_command_' + time_stamp + '.sh' # make a file for deletion of jobs later
    if not os.path.isdir(log_dir):
        os.mkdir(log_dir, 0770)
    if not os.path.isfile(scancel_file):
        with open(scancel_file,'w') as scancel:
            scancel.write('#!/bin/bash\n')
            scancel.write('scancel ')
        try:
            os.chmod(scancel_file, 0660)
        except OSError:
            pass # group members can't chmod but if the file exists it was already 660
    ################################
    # Fix variables
    ################################
    sbatch = "/usr/bin/sbatch"
    if len(wait_for) > 0:
#        wait_for = '--depend=afterok:' + ','.join(set(wait_for))
        # job can begin execution after the specified jobs have terminated
        wait_for = '--depend=afterany:' + ','.join(set(wait_for))
    else:
        wait_for = ''
    if h_vmem is None:
        h_vmem = '1G'
    add_args = " ".join(additional_args) # additional args to sbatch go here
    ################################
    # Write comand
    ################################
    command_list = [sbatch,
                    '-o', logfile,
                    add_args,
                    '--wckey', q_project,
                    '--job-name=' + pipe_name,
                    '-n', str(cores),
                    '--mem=' + h_vmem,
                    wait_for,
                    script] + arg_list
    command_line = ' '.join(command_list)
    sys.stdout.write(command_line + '\n')
    ################################
    # Write sbatch
    ################################
    time_stamp_long = strftime("%Y-%m-%dT%H:%M:%S")
    i = 1
    # ==============================
    # Write sbatches
    # ==============================
    script_dir = re.sub('logs','scripts',os.path.dirname(logfile))
    if not os.path.isdir(script_dir):
        os.mkdir(script_dir, 0770)
    while True:
        sbatch_file = script_dir + '/sbatch_' + job_name + '_' + str(i) + '_' \
            + time_stamp_long + '.sh'
        if not os.path.isfile(sbatch_file):
            with open(sbatch_file,'w') as sbatch:
                sbatch.write('#!/bin/bash\n')
                sbatch.write(command_line + '\n')
            try:
                os.chmod(sbatch_file, 0660)
            except OSError:
                pass # group members can't chmod but if the file exists it was already 660
            break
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
        # Submit sbatch
        ################################
        run = Popen(['bash', sbatch_file ], stdout=PIPE,stderr=subprocess.STDOUT) # split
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
            log.info('Completed sbatch without cluster reporting an error: ' + str(job_id))
        else:
            log.error('submission failed with exit status: ' + str(run.returncode))
            job_id = ''.join([str(x) for x in random.sample(range(0,10), 5)])
            print('Fake submission id of ' + job_id)
    ################################
    # Update scancel file for day's jobs
    ################################
    if logfile is not None:
        with open(scancel_file,'a') as scancel:
            scancel.write(job_id + ' ')
    return job_id


def submit_array_job(script, arg_list,
                     logfile="output.txt",
                     cores=1, wait_for='{}', job_name='kancero_job',
                     pipe_name=None,
                     h_vmem='1G', q_project='compbio', sync="no",
                     additional_args=None,
                     array_count=1, testing=False):
    '''
        Submit array job sbatches from scripts, creates a file of sbatch commands (and
        displays them on screen). Writes/appends to a scancel command for
        the days projects to <logfile_directory>/scancel_command_Y-m-d.sh.
        execute with
        bash <project_directory>/scripts/scancel_command_Y-m-d.sh
        e.g.
        bash <project_directory>/scripts/scancel_command_2016-08-25.sh
        
        Makes all created files and directories group writable.
        additional_args will modify the sbatch command
        arg_list will modify the script called by the cluster
    '''
    ################################
    # Make scancel file for days jobs
    ################################
    from time import strftime # custom module
    from datetime import datetime, timedelta
    time_stamp = strftime("%Y-%m-%d")
    log_dir = os.path.dirname(logfile)
    scancel_file = log_dir + '/scancel_command_' + time_stamp + '.sh' # make a file for deletion of jobs later
    if not os.path.isdir(log_dir):
        os.mkdir(log_dir, 0770)
    if not os.path.isfile(scancel_file):
        with open(scancel_file,'w') as scancel:
            scancel.write('#!/bin/bash\n')
            scancel.write('scancel ')
        try:
            os.chmod(scancel_file, 0660)
        except OSError:
            pass # group members can't chmod but if the file exists it was already 660
    ################################
    # Fix variables
    ################################
    sbatch = "/usr/bin/sbatch"
    if len(wait_for) > 0:
#        wait_for = '--depend=afterok:' + ','.join(set(wait_for))
        # job can begin execution after the specified jobs have terminated
        wait_for = '--depend=afterany:' + ','.join(set(wait_for))
    else:
        wait_for = ''
    if additional_args is None:
        additional_args=[]
    add_args = " ".join(additional_args)
    ################################
    # Write comand
    ################################
    command_list = [sbatch,
                    '-o', logfile,
                    add_args,
                    '--wckey', q_project,
                    '--job-name=' + pipe_name,
                    '-n', str(cores),
                    '--mem=' + h_vmem,
                    wait_for,
                    script] + arg_list
    command_line = ' '.join(command_list)
    
    
    command_list = [sbatch, add_args,
                    '-o', logfile,
                    '--array=1-' + str(array_count) + '%200',
                    '--wckey', q_project,
                    '-n', str(cores),
                    '--mem=' + h_vmem,
                    '--job-name=' + pipe_name,
                    wait_for,
                    script] + arg_list
    command_line = ' '.join(command_list) # Join for grammatically correct command :)
    sys.stdout.write(command_line + '\n')
    ################################
    # Write sbatch
    ################################
    time_stamp_long = strftime("%Y-%m-%dT%H:%M:%S")
    i = 1
    # ==============================
    # make sbatch files unique
    # ==============================
    script_dir = re.sub('logs','scripts',os.path.dirname(logfile))
    if not os.path.isdir(script_dir):
        os.makedirs(script_dir, 0770)
    while True:
        sbatch_file = script_dir + '/sbatch_' + job_name + '_' + str(i) + '_' \
            + time_stamp_long + '.sh'
        if not os.path.isfile(sbatch_file):
            with open(sbatch_file,'w') as sbatch:
                sbatch.write('#!/bin/bash\n')
                sbatch.write(command_line + '\n')
            try:
                os.chmod(sbatch_file, 0660)
            except OSError:
                pass # group members can't chmod but if the file exists it was already 660
            break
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
        # Submit sbatch
        ################################
        run = Popen(['bash', sbatch_file ], stdout=PIPE,stderr=subprocess.STDOUT) # split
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
            log.info('Completed sbatch without cluster reporting an error: ' + str(job_id))
        else:
            log.error('failed with exit status: ' + str(run.returncode))
            log.error('submission failed with exit status: ' + str(run.returncode))
            job_id = ''.join([str(x) for x in random.sample(range(0,10), 5)])
            print('Fake submission id of ' + job_id)
    ################################
    # Update scancel file for day's jobs
    ################################
    if logfile is not None: #why test logfile?
        with open(scancel_file,'a') as scancel:
            scancel.write(job_id + ' ')
    return(job_id)

