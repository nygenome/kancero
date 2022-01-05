#!/usr/bin/env python2.7
################################################################################
#	USAGE: python2.7 pipe.py
#   DESCRIPTION: Script to compose a shell script pipeline. Will validate all
#    pre-existing files and directories. Will also validate that the resulting
#   chain of steps (the pipeline) produces all non-preexisting input for
#    any downstream steps.
#   Created by Jennifer M Shelton
################################################################################
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2016) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 0.2
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################
import os
import sys
import argparse
import json
import QueueIO
import ast
from subprocess import Popen, PIPE
import logging as log
import re
import time
import datetime
import scandir # fast recursive file searches
import glob
import itertools
import collections
import gzip
import pysam
import getpass
from collections import OrderedDict

#######################################
# Generic function that calls each
# "segment" of the pipeline
#######################################


def make_pipelines(info, pipe_segment,
                   filenamer,
                   pipeline_steps,
                   prior_segments=None,
                   sample=False,
                   run_validate_pipeline=False,
                   time=False):
    '''
        Creates one pipeline pipe_segment
        (one step or series of steps) 
        if pipe_segment is in runsteps.
        If step is a dry run then will only
        validate the pipeline and end.
        Note: set h_vmem, cores in info first
    '''
    # =================================
    # Run segment
    # =================================
    if pipe_segment in info.run_steps:
        info.chain_name = pipe_segment
        info.pipe_name = pipe_segment
        if sample:
            info.sbatch_commands_file = info.script_dir + '/sbatch_' + pipe_segment + '_' + sample + '.txt'
        else:
            info.sbatch_commands_file = info.script_dir + '/sbatch_' + pipe_segment + '.txt'
        with open(info.sbatch_commands_file, 'w') as sbatch_commands:
            pass
        cores = str(info.cores)
        h_vmem = str(info.h_vmem)
        # Where components are the number samples for each job id
        if sample:
            pipeline_steps, components = filenamer(pipeline_steps=pipeline_steps,
                                                   info=info, sample=sample)
        else:
            pipeline_steps, components = filenamer(pipeline_steps=pipeline_steps,
                                                   info=info)
        if run_validate_pipeline:
            if validate_pipeline(pipeline_steps):
                sys.stdout.write('# pipeline validated\n')
            else:
                sys.stdout.write('# pipeline not validated\n')
                sys.exit(0)
        # =================================
        # Create object to run
        # =================================
        new_pipe = Pipe(pipeline_steps=pipeline_steps,
                        prior_segments=prior_segments,
                        old_pipeline_steps=info.pipeline_steps,
                        sample=sample,
                        info=info,
                        time=time)
        # =================================
        # Submit jobs (updates job ids)
        # =================================
        pipeline_steps = new_pipe.submit(components=components)
    return pipeline_steps


def read_template(parent_dir, config_file):
    '''
        Read in JSON template of analysis steps in dictionary form.
    '''
    if config_file.startswith('/'):
        config_file = config_file[1:]
    steps_file = os.path.join(parent_dir, config_file)
    with open(steps_file) as steps:
        step_templates = json.load(steps)
        if len(step_templates) == 0:
            log.error('Config file missing options or not able to load: '
                      '{0}'.format(steps_file))
            sys.exit(1)
    return(step_templates)


class Pipe(object):
    '''
        Creates an object for a list of steps in a pipeline. Object can manage:
            - job submission
            - related files
    '''
    def __init__(self, pipeline_steps, old_pipeline_steps=False, pipe_name='',
                 out_dir='', job_type='array', parent_dir='', q_project='',
                 wait_for=None, script=None, sbatch_commands_file=None, cores=1,
                 h_vmem='16G', info=False, prior_segments=False, sample='',
                 testing=False, dry_run=False, cwl=False, time=False):
        '''
            List of pipeline steps to be run in one batch or array job. If 
            testing is true the file system will not be touched.
        '''
        if info:
            self.pipe_name=info.pipe_name
            self.out_dir = info.out_dir
            self.job_type = info.job_type
            self.parent_dir = info.parent_dir
            self.cores = info.cores
            self.h_vmem = info.h_vmem
            self.testing = info.testing
            self.dry_run = info.dry_run
            self.q_project = info.q_project
            self.sbatch_commands_file = info.sbatch_commands_file # only needed for array jobsinfo
            self.wait_for = info.wait_for
            self.cwl = info.cwl
            self.time = time
        else:
            self.job_type = job_type # options are batch or array
            self.parent_dir = parent_dir
            self.pipe_name = pipe_name
            self.out_dir = out_dir
            self.cores = cores
            self.h_vmem = h_vmem
            self.testing = testing
            self.dry_run = dry_run
            self.q_project = q_project
            self.sbatch_commands_file = sbatch_commands_file # only needed for array jobs
            self.cwl = cwl
            self.time = False
        self.sample = sample
        self.pipeline_steps = pipeline_steps
        self.prior_segments = prior_segments
        self.old_pipeline_steps = old_pipeline_steps
        if self.sample:
            self.file_prefix = self.pipe_name + '_' + self.sample
        else:
            self.file_prefix = self.pipe_name
        if self.wait_for == None:
            self.wait_for = []
        #  ========================
        #  V6+ handling of wait for
        #  ========================
        self.wait_for += get_wait_for(self.pipeline_steps, info=info,
                                      prior_segments=self.prior_segments,
                                      sample=self.sample)
        if old_pipeline_steps:
            self.wait_for += get_wait_for(self.old_pipeline_steps, info=info,
                                          prior_segments=self.prior_segments,
                                          sample=self.sample)
        self.script = script
        self.log_dir = self.out_dir + '/compbio/logs/'
        self.job_id = ''
        #  ========================
        #  Array specific
        #  ========================
        self.array_count = 0

    
    def get_array_count(self, sbatch_commands_file):
        '''
            Calculate the number of scripts listed in the
            sbatch_commands_file. Each line of the file will be
            executed as an array job.
        '''
        if os.path.isfile(sbatch_commands_file):
            with open(sbatch_commands_file) as sbatch_commands:
                array_count = len(sbatch_commands.readlines())
        else:
            array_count = 0 # if no steps are to be run (e.g. for this library type)
        return array_count
                        
        
    def submit(self, components=False):
        '''
            Submit array or batch jobs.
        '''
        # =================================
        # Run arrays
        # =================================
        self.job_id = ''
        additional_args=[]
        if self.pipe_name == 'usage':
            user = getpass.getuser()
            additional_args = ['--mail-user=' + user + '@nygenome.org',
                               '--mail-type=END,FAIL']
        if self.time:
            # shorten to 1:00:00
            time='--time=' + self.time
            additional_args.append(time)
        if self.job_type == 'array':
            script = self.parent_dir + '/util/run_array.sh'
            self.array_count = self.get_array_count(self.sbatch_commands_file)
            if self.array_count > 0:
                self.sbatch_out_err = self.log_dir + '/' + self.pipe_name + '.o.%A.%a'
                self.job_id = QueueIO.submit_array_job(script=script,
                                                       additional_args=additional_args,
                                                       logfile=self.sbatch_out_err,
                                                       cores=self.cores,
                                                       pipe_name=self.pipe_name,
                                                       job_name=self.file_prefix,
                                                       h_vmem=self.h_vmem,
                                                       wait_for=self.wait_for,
                                                       q_project=self.q_project,
                                                       sync='no',
                                                       arg_list = [self.sbatch_commands_file],
                                                       array_count=self.array_count,
                                                       testing=self.dry_run)
        # =================================
        # Run batch jobs
        # =================================
        if self.job_type == 'batch':
            if os.path.isfile(self.script):
                self.sbatch_out_err = self.log_dir + '/' + self.pipe_name + '.o.%A'
                self.job_id = QueueIO.submit_job(script=self.script,
                                                 arg_list = [],
                                                 additional_args=additional_args,
                                                 logfile=self.sbatch_out_err,
                                                 wait_for=self.wait_for,
                                                 cores=self.cores,
                                                 pipe_name=self.pipe_name,
                                                 job_name=self.file_prefix,
                                                 h_vmem=self.h_vmem,
                                                 q_project=self.q_project,
                                                 sync='no',
                                                 testing=self.dry_run)
        # =================================
        # Write CWL version
        # =================================
        if self.cwl:
            for pipeline_step in self.pipeline_steps:
                if pipeline_step.submitted == False:
                    script_dir = os.path.dirname(pipeline_step.shell_script)
                    cwl_file = script_dir + '/cwl_' + pipeline_step.step_name + '_' + pipeline_step.id + '_' + pipeline_step.chain_name + '.cwl'
                    yml_file = script_dir + '/cwl_' + pipeline_step.step_name + '_' + pipeline_step.id + '_' + pipeline_step.chain_name + '.yml'
                    with open(cwl_file, 'w') as cwl_out:
                        for line in pipeline_step.cwl_lines:
                            cwl_out.write(line + '\n')
                    with open(yml_file, 'w') as yml_out:
                        for line in pipeline_step.yml_lines:
                            yml_out.write(line + '\n')
        # =================================
        # Update records with array job id
        # =================================
        for pipeline_step in self.pipeline_steps:
            if pipeline_step.submitted == False:
                pipeline_step.components = components
                pipeline_step.job_id = self.job_id
                pipeline_step.submitted = True # mark as submitted
        return(self.pipeline_steps)


def get_wait_for(pipeline_steps, id=False, info=False, prior_segments=False, sample=False, testing=False):
    '''
        Get job_ids from all prior steps in pipeline that have a job id 
        (i.e. submitted steps).
        If a pipeline id is provided only prior steps with matching pipeline 
        ids will be checked for job ids.
    '''
    if not prior_segments:
        prior_segments = []
    # match job to sample
    if sample in info.pair_names:
        normal = info.pair_info[sample].normal
        tumor = info.pair_info[sample].tumor
        pipeline_steps_sample = list(set([pipeline_step for pipeline_step in
                                           pipeline_steps
                                           if pipeline_step.sample in [tumor, normal, sample] or
                                           sample == False]))
    elif sample:
        pipeline_steps_sample = list(set([pipeline_step for pipeline_step in
                                           pipeline_steps if pipeline_step.sample == sample or
                                           sample == False]))
    else:
        pipeline_steps_sample = list(set([pipeline_step for pipeline_step in
                                          pipeline_steps]))
    # filter non-job_id steps and match job to prior segments for this step
    old_pipeline_steps = list(set([pipeline_step for pipeline_step in
                                   pipeline_steps_sample if pipeline_step.job_id != '' and
                                   pipeline_step.chain_name in prior_segments]))
    # match id if available
    job_ids = list(set([ pipeline_step.job_id for pipeline_step in
                        old_pipeline_steps if pipeline_step.id == id or
                        not id]))
    return job_ids


def make_chain(chain_name='', shell_id='', step_names=None, old_job_ids=None,
               old_pipeline_steps=None, json_templates='',
               sbatch_commands_file='', script_dir='', job_type='array',
               parent_dir='', library='', sample='', id='',
               split_files=False,  new_script_file=True, first_step=True,
               info=False, testing=False, dry_run=False, port=False, cwl=False):
    '''
        Add chain of steps to growing pipeline if the steps are for the current
        library type. Updates pipeline steps with th name of their shell
        script and if applicable their sbatch commands file.
        
        Will either write all commands in order in the same shell script 
        (split_files False) or will write them each in separate shell scripts
        (spilt_files True). The latter will allow all array jobs to launch at
        once.
        
        Run with one or more steps meant to be run in order.
    '''
    if info:
        chain_name=info.chain_name
        json_templates = info.json_templates_file
        sbatch_commands_file = info.sbatch_commands_file
        script_dir = info.script_dir
        job_type = info.job_type
        parent_dir = info.parent_dir
        library = info.library
        dry_run = info.dry_run
        testing = info.testing
        port = info.port
        cwl = info.cwl
    step_templates = read_template(parent_dir, json_templates)
    last_step = False
    if old_job_ids == None:
        old_job_ids = []
    if old_pipeline_steps == None:
        old_pipeline_steps = []
    step_num = 0
    if not testing:
        if not split_files:
            if shell_id == '':
                shell_file = script_dir + '/run_' + sample + '_'+ chain_name + '.sh'
            else:
                shell_file = script_dir + '/run_' + sample + '_'+ chain_name + '_' + shell_id + '.sh'
            if new_script_file:
                with open(shell_file, 'w') as shell:
                    shell.write('#!/bin/bash\n') # initialize
    else:
        shell_file = '/fake/fake_shell_script.sh'
    # =================================
    # Cycle through steps
    # =================================
    any_libraries_match = False
    for step_name in step_names:
        if not testing:
            if split_files:
                if shell_id == '':
                    shell_file = script_dir + '/run_' + sample + '_'+ step_name + '.sh'
                else:
                    shell_file = script_dir + '/run_' + sample + '_' + step_name + '_' + shell_id + '.sh'
                if new_script_file:
                    with open(shell_file, 'w') as shell:
                        shell.write('#!/bin/bash\n') # initialize
        step_libraries = step_templates[step_name]['libraries']
        if library in step_libraries: # add if this is the correct library type
            any_libraries_match = True
            if step_num == len(step_names) - 1:
                last_step = True
            step_num += 1
            # =================================
            # Make new pipeline step
            # =================================
            new_step = Step(step_templates=step_templates,
                            step_name=step_name,
                            old_job_ids=old_job_ids,
                            parent_dir=parent_dir,
                            chain_name=chain_name,
                            first_step=first_step,
                            last_step=last_step,
                            testing=testing,
                            port=port,
                            cwl=cwl,
                            sample=sample)
            if not split_files: # automatically make as not first if next in batch
                first_step = False
            if not testing:
                with open(shell_file, 'a') as shell:
                     shell.write(new_step.command)
            if split_files:
                if job_type == 'array':
                    # =================================
                    # Add job to array job list
                    # =================================
                    if not testing and new_script_file:
                        with open(sbatch_commands_file, 'a') as sbatch_commands:
                            sbatch_commands.write(shell_file + '\n')
            new_step.sbatch_commands_file = sbatch_commands_file
            new_step.id = id
            new_step.shell_script = shell_file
            old_pipeline_steps.append(new_step)
        if not testing: # remove empy shells and files
            if os.path.isfile(shell_file):
                if os.stat(shell_file).st_size == 0:
                    os.remove(shell_file)
    # =================================
    # Print command for unsplit jobs
    #  (all steps in one file)
    # =================================
    if any_libraries_match:
        if not split_files:
            if job_type == 'array':
                # =================================
                # Add job to array job list
                # =================================
                if not testing and new_script_file:
                    with open(sbatch_commands_file, 'a') as sbatch_commands:
                        sbatch_commands.write(shell_file + '\n')
    if os.path.isfile(sbatch_commands_file):
        if os.stat(sbatch_commands_file).st_size == 0:
            os.remove(sbatch_commands_file)
    return(old_pipeline_steps)



class Step(object):
    '''
        Creates a step in a pipeline.
    '''
    def __init__(self, step_templates, step_name, parent_dir, old_job_ids,
                 chain_name, last_step=False, first_step=False,
                 testing=False, soft_fail=False, dry_run=False, port=False,
                 cwl=False, sample=''):
        '''
            Load initial variables and compose command. If testing is true 
            the file system will not be touched (except to load the JSON file). 
            If soft fail is selected the pipeline will not fail if this step 
            is missing output or input. If testing is selected the object
            never touches the filesystem.
        '''
        print('Step name : ' + step_name)
        self.submitted = False # can be updated when job is submitted
        self.class_type = 'step'
        self.step_name = step_name
        self.parent_dir = parent_dir
        self.job_id = ''
        self.id = '' # unique id (can be used to split off array jobs)
        self.step_template = step_templates[self.step_name]
        self.first_step = first_step
        self.last_step = last_step
        self.testing = testing
        self.vcf_command = ''
        self.command = '# ' + self.step_name + '\n'
        self.sbatch_commands_file = ''
        self.shell_script = ''
        self.chain_name = chain_name # can use to narrow wait_for selection
        self.dry_run = dry_run
        self.port=port
        self.sample = sample
        # =================================
        # create a file for porting requirments
        # =================================
        if self.port:
            self.porting_file = 'porting_requirements.pmd'
        # =================================
        # Set enviroment
        # =================================
        self.environment = list(self.step_template['environment'])
        self.command += '\n'.join(self.environment) + '\n'
        # =================================
        # Verify former jobs
        # =================================
        if self.first_step:
            self.old_job_ids = old_job_ids
            self.old_job_check = self.check_exit_status(self.old_job_ids)
            self.command += self.old_job_check
        # =================================
        # Verify pre-existing files
        # =================================
        self.input_exist = self.convert_to_full(self.step_template['input_exist'])
        if not self.input_exist:
            if len(self.step_template['input_exist']) > 0:
                log.error(self.step_template['input_exist'])
                log.error('Pre-existing input files not found :' + self.step_name)
        self.check_files_exist(self.input_exist)
        # =================================
        # Verify program
        # =================================
        self.program = self.get_program(self.step_name)
        self.validate_program(self.program, self.testing)
        # =================================
        # Verify files at runtime
        # =================================
        self.input_runtime = self.convert_to_full(self.step_template['input_runtime'])
        if not self.input_runtime:
            if len(self.step_template['input_runtime']) > 0:
                log.error('Run time input files not found or made in earlier step :' + self.step_name)
        if not soft_fail:
            self.command += self.check_files_at_runtime(self.input_runtime, self.testing)
        # =================================
        # run command
        # =================================
        self.command += self.compose_command(self.step_template, self.program)
        self.vcf_command = self.compose_vcf_command(self.step_template, self.program)
        self.output = self.convert_to_full(self.step_template['output'])
        if self.last_step:
            # =================================
            # Verify ouput files after run
            # =================================
            if not soft_fail:
                self.command += self.check_files_at_runtime(self.output, self.testing)
        # =================================
        # Set group permissions after checking that files exist
        # =================================
        self.command += self.set_permissions(self.output)
        # =================================
        # verify directories and create if needed
        # =================================
        self.check_dirs(self.input_runtime, self.testing)
        self.check_dirs(self.output, self.testing)
        # =================================
        # Convert to CWL
        # =================================
        if cwl:
            self.cwl_lines, self.yml_lines = convert_to_cwl(self)
    
    
    def write_porting_section(self, command_alone):
        '''
            write porting requirments.
            Appends to any existing porting file
        '''
        project_Exome = '/gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_Exome_porting'
        project_WGS = '/gpfs/commons/groups/compbio/jshelton/tests/Project_preprocess_somatic_GRCh38_WGS_porting'
        smaller = '/PROJECT_DIR'
        log.info('writing to ' + self.porting_file + '\n')
        self.porting_file_header = self.porting_file + 'header'
        if os.path.isfile(self.porting_file):
            open_style = 'a'
        else:
            open_style = 'w'
            with open(self.porting_file_header, 'w') as porting_h:
                porting_h.write('% NYGC Somatic pipeline\n')
                porting_h.write('% Jennifer Shelton\n')
                porting_h.write('% Mar 2019\n\n')
                porting_h.write('```python, echo=False\n')
                porting_h.write('from pylab import *\n')
                porting_h.write('import scipy.signal as signal\n')
                porting_h.write('```\n\n')
                porting_h.write('Table of Contents\n')
                porting_h.write('-------------------------\n\n')
        with open(self.porting_file_header, 'a') as porting_h:
            porting_h.write('* [' + self.step_name + '](#' + self.step_name + ')' + '\n')
        with open(self.porting_file, open_style) as porting:
            porting.write('\n<a name="' + self.step_name + '"/>\n\n')
            porting.write('# STEP: ' + self.step_name + '\n')
            porting.write('-----------------------------------------\n\n')
            porting.write('\n'.join([' * IN HOUSE: ',
                                     self.step_template['inhouse']]) + '\n')
            porting.write('\n'.join([' * VERSION: ',
                                     self.step_template['version']]) + '\n')
            porting.write(' * LOCATION OF UTILITY: ' + '\n')
            porting.write('```python, evaluate=False' + '\n')
            porting.write(eval(self.step_template['program']) + '\n\n')
            porting.write('```' + '\n')
            porting.write(' * DEPENDENCIES: '+ '\n')
            porting.write('```python, evaluate=False' + '\n')
            porting.write('\n'.join(['\n'.join(self.step_template['dependencies']),
                                     '\n'.join(self.step_template['environment'])]) + '\n')
            porting.write('```' + '\n')
            porting.write(' * REFERENCE FILES: '+ '\n')
            porting.write('```python, evaluate=False' + '\n')
            if len(self.step_template['input_exist']) > 0:
                porting.write('\n'.join([file.replace(project_Exome, smaller).replace(project_WGS, smaller) for files, type in self.step_template['input_exist'] for file in eval(files)]) + '\n')
            else:
                porting.write('\n')
            porting.write('```' + '\n')
            porting.write(' * INPUTS: '+ '\n')
            porting.write('```python, evaluate=False' + '\n')
            if len(self.step_template['input_runtime']) > 0:
                porting.write('\n'.join([file.replace(project_Exome, smaller).replace(project_WGS, smaller) for files, type in self.step_template['input_runtime'] for file in eval(files)]) + '\n')
            else:
                porting.write('\n')
            porting.write('```' + '\n')
            porting.write(' * OUTPUTS: '+ '\n')
            porting.write('```python, evaluate=False' + '\n')
            if len(self.step_template['output']) > 0:
                porting.write('\n'.join([file.replace(project_Exome, smaller).replace(project_WGS, smaller) for files, type in self.step_template['output'] for file in eval(files)]) + '\n')
            else:
                porting.write('\n')
            porting.write('```' + '\n')
            porting.write(' * RETURN CODES:\n')
            porting.write('\n'.join(['\t* 0', '\t* Output exists and has content']) + '\n')
            porting.write(' * ERROR CODES:\n')
            porting.write('\n'.join(['\t* non-0', '\t* Output does not exist or has no content']) + '\n')
                          
            porting.write(' * COMMAND: '+ '\n')
            porting.write('```python, evaluate=False' + '\n')
            command_alone = command_alone.replace(project_Exome, smaller)
            command_alone = command_alone.replace(project_WGS, smaller)
            porting.write(command_alone + '\n')
            porting.write('```' + '\n')



    def convert_to_full(self, files_info):
        '''
            Make full paths from templates.
        '''
        full_files = []
        try:
            for files, type in files_info:
                files = eval(files)
                # =================================
                # Missing files
                # =================================
                for file in files:
                    if not isinstance(file, basestring):
                        if not file:
                            return False
                if len(files) == 0:
                    return False
                # =================================
                # Existing files
                # =================================
                for file in files:
                    full_files.append([[file], type])
        except ValueError:
            log.error('Files listed for pre and post run checks must be \
                      in lists within a main list. For example: \
                      [["list_of_txt_files", "txt"],[["\'a.vcf\'", "\'b.vcf\'"], "vcf"]]')
        return(full_files)


    def eval_arg_line(self, sub_line, parts):
        '''
            Evaluate most JSON recipe lines of a command. If the first
            Argument is a dictionary decompose this line as a array of commands
            similar to a common workflow language array.
        '''
        program = self.program
        if isinstance(sub_line[0], collections.Mapping):
            # =================================
            # Test values
            # =================================
            if isinstance(eval(sub_line[-1]), basestring):
                log.error('First item in JSON step recipe is a dictionary \
                          but the second item is not an iterable. This \
                          style of entry is reserved for array-style flags \
                          see examples for more details.')
                sys.exit(1)
            if len(sub_line) > 2:
                log.error('First item in JSON step recipe is a dictionary \
                          so the only other element in this list should be an \
                          interable. This style of entry is reserved for \
                          array-style flags see examples for more details.')
                sys.exit(1)
            # =================================
            # array type
            # =================================
            if sub_line[0]['type'] == 'array':
                if 'prefix' in sub_line[0]:
                    prefix = eval(sub_line[0]['prefix'])
                else:
                    prefix = ''
                separator = ' '
                if 'separate' in sub_line[0]:
                    if not eval(sub_line[0]['separate']):
                        separator = ''
                for value in eval(sub_line[-1]):
                    parts.append(separator.join([prefix, value]))
            else:
                log.error('For more complex arguments Pipe currently only \
                          supports array input lines')
                sys.exit(1)
        else:
            try:
                parts.append(' '.join([eval(arg) for arg in sub_line]))
            except TypeError:
                log.warning('go to next command line if a value is not defined',
                            ' '.join([str(arg) for arg in sub_line]))
                log.warning('evals to...',
                            ' '.join([eval(arg) for arg in sub_line]))
                pass # go to next command line if a value is not defined
        return parts


    def set_permissions(self, files_info):
        '''
            Make files and directories group readable.
        '''
        command = ''
        for files, type in files_info:
            command = ''
            command += '# Set group permissions...\n'
        for files, type in files_info:
            for file in files:
                if type == 'dir':
                    chmod_script = os.path.join(self.parent_dir, 'util/chmod_dir.sh')
                    command += 'bash ' + chmod_script + ' ' + file + '\n'
                else:
                    chmod_script = os.path.join(self.parent_dir, 'util/chmod_file.sh')
                    command += 'bash ' + chmod_script + ' ' + file + '\n'
        return(command)


    def compose_vcf_command(self, step_template, program):
        '''
            Compose command from template (fits
            on one line for VCF format).
        '''
        command = ''
        parts = []
        for sub_line in step_template['arguments']:
            parts = self.eval_arg_line(sub_line, parts)
        command += ' '.join(parts)
        return(command)


    def compose_command(self, step_template, program):
        '''
            Compose command from template.
        '''
        command = ''
        parts = []
        command += '# Run command...\n'
        for sub_line in step_template['arguments']:
            parts = self.eval_arg_line(sub_line, parts)
        command += ' \\\n'.join(parts) + '\n'
        if self.port:
            self.write_porting_section(command)
        return(command)

    
    def load_json(self, config_file):
        '''
            Load a json file as a dictionary.
        '''
        with open(config_file) as config:
            dict = json.load(config)
            if len(dict) == 0:
                log.error('Config file missing options or not able to load: '
                          '{0}'.format(config_file))
                sys.exit(1)
        return(dict)


    def get_program(self, step_name):
        '''
            grab the program name
        '''
        program = str(eval(self.step_template['program']))
        return(program)
    
    
    def validate_program(self, program, testing):
        '''
            Verify program
        '''
        log.info('# Checking program...')
        if not testing:
            if program.find('.jar') != -1:
                validate = os.path.exists(program)
            elif program.find('.py') != -1:
                validate = os.path.exists(program)
            elif program.find('.pl') != -1:
                validate = os.path.exists(program)
            elif program.find('.R') != -1:
                validate = os.path.exists(program)
            elif program.find('.r') != -1:
                validate = os.path.exists(program)
            else:
                if not os.path.exists(program):
                    # check for unix commands
                    run = Popen(['which', program ], stdout=PIPE) # split
                    while True:
                        line = run.stdout.readline().decode('ascii') # convert for python3
                        if line != '':
                            program = line.rstrip()
                        if str(line) == '' and run.poll() != None:
                            break
                        run.wait()
                    if run.returncode == 0:
                        log.info('Attempted to lookup command path')
                        log.info('Unix program :'  + program)
                validate = os.path.exists(program) and os.access(program, os.X_OK)
            if not validate:
                log.error('validation failed for program: ' + str(program))
                assert validate, 'Failed to validate ' + program
        else:
            validate = True
        return(validate)


    def validate_file(self, path, type, testing):
        ''' 
            Python call to script to check file formats. Checks txt, vcf, bam,
            txt0 (possibly empty files), pdfs etc.
        '''
        if type == 'vcf':
            validate = os.path.join(self.parent_dir, 'util/validate_vcf.sh')
        elif type == 'vcf_formatless':
            validate = os.path.join(self.parent_dir, 'util/validate_vcf_formatless.sh')
        elif type == 'vcf_formatless_germ':
            validate = os.path.join(self.parent_dir, 'util/validate_vcf_formatless_germ.sh')
        elif type == 'vcf_annotated':
            validate = os.path.join(self.parent_dir, 'util/validate_vcf_annotated.sh')
        elif type == 'pdf':
            validate = os.path.join(self.parent_dir, 'util/validate_pdf.sh')
        elif type == 'txt':
            validate = os.path.join(self.parent_dir, 'util/validate_txt.sh')
        elif type == 'txt0':
            validate = os.path.join(self.parent_dir, 'util/validate_txt0.sh')
        elif type == 'bam':
            validate = os.path.join(self.parent_dir, 'util/validate_bam.sh')
        elif type == 'tbi':
            validate = os.path.join(self.parent_dir, 'util/validate_index.sh')
        elif type == 'bai':
            validate = os.path.join(self.parent_dir, 'util/validate_bai.sh')
        elif type == 'dir':
            validate = self.check_dirs([[[path], type]], testing)
            return(True)
        else:
            log.error('file type not supported: ' + str(type))
        if not testing:
            run = Popen(['bash', validate, path ], stdout=PIPE) # split
            while True:
                line = run.stdout.readline().decode('ascii') # convert for python3
                if line != '':
                    validation = line.rstrip()
                if str(line) == '' and run.poll() != None:
                    break
                run.wait()
            if run.returncode == 0:
                log.info('Completed file validation')
                return(ast.literal_eval(validation))  # convert to true/false boolean
            else:
                log.error('validation failed with exit status: ' + str(run.returncode))
                log.error('failed on: ' + path + ' ' + type)
                sys.exit(1)
        else:
            return(True)
                
                
    def validate_file_command(self, path, type, testing):
        '''
            Commandline call to script to check file formats. Checks txt, vcf, maf and
            txt0 (possibly empty files)
        '''
        if type == 'vcf':
            validate = os.path.join(self.parent_dir, 'util/validate_vcf.sh')
        elif type == 'vcf_formatless':
            validate = os.path.join(self.parent_dir, 'util/validate_vcf_formatless.sh')
        elif type == 'vcf_formatless_germ':
            validate = os.path.join(self.parent_dir, 'util/validate_vcf_formatless_germ.sh')
        elif type == 'vcf_annotated':
            validate = os.path.join(self.parent_dir, 'util/validate_vcf_annotated.sh')
        elif type == 'pdf':
            validate = os.path.join(self.parent_dir, 'util/validate_pdf.sh')
        elif type == 'txt':
            validate = os.path.join(self.parent_dir, 'util/validate_txt.sh')
        elif type == 'txt0':
            validate = os.path.join(self.parent_dir, 'util/validate_txt0.sh')
        elif type == 'tbi':
            validate = os.path.join(self.parent_dir, 'util/validate_index.sh')
        elif type == 'bai':
            validate = os.path.join(self.parent_dir, 'util/validate_bai.sh')
        elif type == 'bam':
            validate = os.path.join(self.parent_dir, 'util/validate_bam.sh')
        elif type == 'dir':
            self.check_dirs([[[path], type]], testing)
            return('')
        else:
            log.error('file type not supported: ' + str(type))
        command = ['validated=$(bash ', validate, ' ', path, ')\n',
                   'if [ ${validated} == "False" ]; then\n',
                   'echo "ERROR: could not validate ', path, '"\n'
                   'exit 1\n',
                   'fi\n']
        command = ''.join(command)
        return(command)


    def check_files_exist(self, files_info):
        '''
            Confirm pre-existing files exist and are valid. Generally used for
            reference files.
        '''
        log.info('Checking input files...')
        for files, type in files_info:
            for file in files:
                assert self.validate_file(path=file,
                                          type=type,
                                          testing=self.testing), 'Failed to validate ' + file + '\nstep :' + self.step_template['name']
        return(True)


    def check_files_at_runtime(self, files_info, testing):
        '''
            Check input files at runtime
        '''
        command = ''
        command += '# Check files...\n'
        for files, type in files_info:
            for file in files:
                command += self.validate_file_command(file, type, testing)
        return(command)
                        
                        
    def check_dirs(self, files_info, testing):
        '''
            Check that input or output directories are valid
        '''
        log.info('# Check input/output directories...')
        for files, type in files_info:
            for file in files:
                if not testing:
                    dir = os.path.dirname(file)
                    if dir == '':
                        pass
                    elif not os.path.isdir(dir):
                        try:
                            os.makedirs(dir, 0770)
                        except OSError:
                            log.error('could not create output directory: ' + dir)
        return(True)


    def check_exit_status(self, old_job_ids):
        '''
            Commands to check old job exit status values (and break if needed) 
            before starting a new script.
        '''
        command = ''
        if old_job_ids:
            for job_id in old_job_ids:
                command += '. /etc/profile.d/uge.sh\n'
                command += 'exit_status=$(qacct -j ' + job_id + '| grep "exit_status" | tail -1 | cut -d " " -f 3)\n'
                command += ('if [ ${exit_status} -ne 0 ]; then\n'
                           'echo "job, ' + job_id + ', failed with status ${exit_status}."\n'
                           'exit 1\n'
                           'fi\n')
        return(command)


class Sample(object):
    '''
        Sets info about the tumor and normal in a pair for the pipe namespace.
    '''
    def __init__(self, sample, project, out_dir):
        '''
            Construct common paths.
        '''
        self.sample = sample
        self.project = project
        self.out_dir = out_dir
        self.sample_dir_in = [self.project + '/Sample_' + self.sample + '/compbio'] # directory for  input
        self.sample_dir = [self.out_dir + '/Sample_' + self.sample + '/compbio'] # directory for each sample's output
        self.sample = self.sample
        self.qc_dir = [self.sample_dir[0] + '/qc']
        self.final_bam = [self.sample_dir_in[0] + '/analysis/' + self.sample + '.final.bam']
        self.bam_index = [self.final_bam[0] + '.bai']
        self.out_final_bam = [self.sample_dir[0] + '/analysis/' + self.sample + '.final.bam'] # for use when creating BAM
        self.out_bam_index = [self.out_final_bam[0] + '.bai']
        self.out_bam_index_short = [re.sub(r'.bam$', '.bai', self.out_final_bam[0])]


    def get_chrom_bam(self, chrom, full_bam):
        '''
            Return the chrom BAM path based on the full BAM path.
        '''
        chrom_bam = [full_bam[0].replace('.final.bam', '_' + chrom + '.final.bam')]
        return chrom_bam


class Pair(object):
    '''
        Stores info about the tumor and normal in a pair.
    '''
    def __init__(self, tumor, normal, project, out_dir):
        '''
            Sets info about the tumor and normal in a pair for the pipe namespace.
        '''
        self.tumor = tumor
        self.normal = normal
        self.project = project
        self.out_dir = out_dir
        self.sample = self.tumor + '--' + self.normal
        self.tumor_dir_in = [self.project + '/Sample_' + tumor + '/compbio'] # directory for  input
        self.tumor_dir = [self.out_dir + '/Sample_' + tumor + '/compbio'] # directory for each sample's output
        self.temp_dir = [self.tumor_dir[0] + '/analysis/compbio/tmp']
        self.tumor_qc_dir = [self.tumor_dir[0] + '/qc']
        self.tumor_final_bam = [self.tumor_dir_in[0] + '/analysis/' + self.tumor + '.final.bam']
        self.normal_dir_in = [self.project + '/Sample_' + normal + '/compbio'] # directory for  input
        self.normal_dir = [self.out_dir + '/Sample_' + normal + '/compbio'] # directory for each sample's output
        self.sample_dir_in = [self.project + '/compbio/Somatic_analysis/' + self.sample ] # directory for somatic analysis input
        self.sample_dir = [self.out_dir + '/compbio/Somatic_analysis/' + self.sample ] # directory for each sample's somatic analysis output
        self.normal_qc_dir = [self.normal_dir[0] + '/qc']
        self.normal_final_bam = [self.normal_dir_in[0] + '/analysis/' + self.normal + '.final.bam']
        self.out_prefix = self.tumor_dir[0] + '/analysis/' + self.sample
        self.normal_out_prefix = self.normal_dir[0] + '/analysis/' + self.sample
        self.hla_safe_tumor_final_bam = [self.temp_dir[0] + '/analysis/' + self.tumor + '.final.bam']
        self.hla_safe_normal_final_bam = [self.temp_dir[0] + '/analysis/' + self.normal + '.final.bam']


    def get_chrom_bam(self, chrom, full_bam):
        '''
            Return the chrom BAM path based on the full BAM path.
        '''
        chrom_bam = [full_bam[0].replace('.final.bam', '_' + chrom + '.final.bam')]
        return chrom_bam


class Project(object):
    '''
        Stores info about the project and current step.
    '''
    def __init__(self, pipeline_steps, pipe_name, out_dir, project, library,
                 genome_templates_file, json_templates_file, interval_list, reference,
                 TN_file, job_type, parent_dir, q_project, run_steps, wait_for=None,
                 script=None, sbatch_commands_file=None, cores=1, h_vmem='16G',
                 resolve=False, alternate_project_dirs=False, dry_run=False, high_mem=False,
                 testing=False, port=False, cwl=False, interval_templates_file=False,
                 need_bams=True, cosmic_v3=False, no_circos=False):
        self.pipeline_steps = pipeline_steps
        self.pipe_name = pipe_name
        self.chain_name = ''
        self.out_dir = out_dir
        self.project = project
        self.pipeline_version = ''
        self.library = library
        self.parent_dir = parent_dir
        self.genome_templates_file = genome_templates_file
        self.genome_templates = self.get_genome_templates()
        self.json_templates_file = json_templates_file
        self.reference = reference
        # skip requirments for steps like report writing
        if self.reference != '':
            self.reference_fa = [self.genome_templates[self.reference]['reference']]
        self.interval_templates_file = interval_templates_file
        #  ========================================
        #  More robust interval-related file lookup
        #  ========================================
        self.interval_list = interval_list
        if self.interval_templates_file:
            self.interval_list_templates = self.get_interval_list_templates()
            self.interval_list_file = self.get_shared_interval_list_file()
        self.TN_file = TN_file
        self.job_type = job_type
        self.q_project = q_project
        self.wait_for = wait_for
        self.script = script
        self.sbatch_commands_file = sbatch_commands_file
        self.cores = cores
        self.h_vmem = h_vmem
        self.resolve = resolve
        self.run_steps = run_steps # pipe_names to run
        self.dry_run = dry_run
        self.high_mem = high_mem
        self.testing = testing
        self.script_dir = self.out_dir + '/compbio/scripts'
        self.make_dir(self.script_dir)
        self.log_dir = self.out_dir + '/compbio/logs'
        self.make_dir(self.log_dir)
        self.port = port
        self.cwl = cwl
        self.need_bams = need_bams
        self.cosmic_v3 = cosmic_v3
        self.no_circos = no_circos
        if not alternate_project_dirs:
            self.alternate_project_dirs = [] # alternate input directories to check
        else:
            self.alternate_project_dirs = alternate_project_dirs
        if self.TN_file:
            self.pairs = self.get_pairs(self.TN_file)
            self.pair_names = list(OrderedDict.fromkeys([pair[0] + '--' +  pair[1] for pair in self.pairs]))
            all_samples = reduce(lambda samples, pair: samples + pair, self.pairs)
            self.samples = list(OrderedDict.fromkeys(all_samples))
            self.pair_info = self.get_pair_info(resolve=self.resolve,
                                                need_bams=self.need_bams)
            self.sample_info = self.get_sample_info(resolve=self.resolve,
                                                    need_bams=self.need_bams)
        # skip requirments for steps like report writing
        if self.reference != '':
            self.y = self.make_y(self.reference, self.genome_templates)
            self.m = self.make_m(self.reference, self.genome_templates)
            self.chroms = self.make_chroms(self.reference, self.genome_templates)
            if 'hla_safe_reference' in self.genome_templates[self.reference]:
                self.hla_safe_reference_fa = [self.genome_templates[self.reference]['hla_safe_reference']]
                self.hla_alias = [self.parent_dir + '/data/' + self.genome_templates[self.reference]['hla_alias']]

                    
    def observe_read_length_fastq(self, fastq, testing=False):
        '''
            Reports the maxium read length obsevered in the first 10000 FASTQ reads.
        '''
        if not testing:
            lengths = []
            with gzip.open(fastq, 'rb') as fastq_lines:
                for num, line in enumerate(fastq_lines):
                    if num >= 10000:
                        break
                    seq = fastq_lines.next()
                    second_header = fastq_lines.next()
                    qual = fastq_lines.next()
                    lengths.append(len(seq))
            read_length = max(lengths)
            return(str(read_length))
        else:
            return('100') # value to use in tests


    def observe_read_length_bam(self, bam, testing=False):
        '''
            Reports the maxium read length obsevered in the first 10000 BAM reads.
        '''
        if not testing:
            lengths = []
            sam = pysam.AlignmentFile(bam, 'rb')
            for num, record in enumerate(sam):
                if num >= 10000:
                    break
                lengths.append(len(record.query_sequence))
            read_length = max(lengths)
            return(str(read_length))
        else:
            return('100') # value to use in tests



    def make_dir(self, dir):
        '''
            Make a directory if needed.
        '''
        if not os.path.isdir(dir):
            try:
                os.makedirs(dir, 0770)
            except OSError:
                log.error('could not create output directory: ' + dir)
        return True


    def get_pair_info(self, resolve=False, need_bams=True):
        '''
            Get info on filenames for each pair
        '''
        pair_info = {}
        for tumor, normal in self.pairs:
            pair_name = tumor + '--' + normal
            pair_info[pair_name] = Pair(tumor=tumor,
                                        normal=normal,
                                        project=self.project,
                                        out_dir=self.out_dir)
            if resolve and need_bams:
                pair_info[pair_name].tumor_final_bam = self.resolve_input_path(pair_info[pair_name].tumor_final_bam)
                pair_info[pair_name].normal_final_bam = self.resolve_input_path(pair_info[pair_name].normal_final_bam)
        return pair_info



    def get_sample_info(self, resolve=False, need_bams=True):
        '''
            Get info on filenames for each sample
        '''
        sample_info = {}
        for sample in self.samples:
            sample_info[sample] = Sample(sample=sample,
                                         project=self.project,
                                         out_dir=self.out_dir)
            if resolve and need_bams:
                sample_info[sample].final_bam = self.resolve_input_path(sample_info[sample].final_bam)
        return sample_info


    def resolve_input_path(self, file, fast=False, report_missing=True):
        '''
            Input paths that pre-exist a run may be in a new directory
            Function recursively searches potential alternate parent
            directories for the input filename. Takes the first match.
            If fast is True only the first quick searches will be run.
            Will look for paths with a version printed after the tool type in the
            path.
        '''
        pattern = '(/Somatic_analysis/+?[^/]+/+?)([^/]+)(/+?)'
        caller_pat = re.compile(pattern)
        if self.testing:
            return 'fake_path.txt'
        if isinstance(file, basestring):
            log.warning('file is not in a list ' + file)
            return False
        if self.port:
            return file
        basename = os.path.basename(file[0])
        # ER output
        likely_paths = glob.glob(os.path.dirname(file[0]).replace('groups/compbio', 'groups/COMPBIO').replace('/compbio', '').replace('/COMPBIO', '/compbio') + '/' + basename)
        likely_paths +=  glob.glob(caller_pat.sub(r"\1\2*\3", file[0])) # try allowing version number after tool directory
        # compbio output
        likely_paths += glob.glob(file[0])
        # delivery locations
            # delivery ER
        delivery_paths = [glob.glob(re.sub(self.project, alt_project, file[0]).replace('groups/compbio', 'groups/COMPBIO').replace('/compbio', '').replace('/COMPBIO', '/compbio'))
                          for alt_project in self.alternate_project_dirs]
        delivery_paths = list(itertools.chain.from_iterable(delivery_paths))
        likely_paths += delivery_paths
            # delivery compbio
        delivery_compbio_paths = [glob.glob(re.sub(self.project, alt_project, file[0])) for alt_project in self.alternate_project_dirs]
        delivery_compbio_paths = list(itertools.chain.from_iterable(delivery_compbio_paths))
        likely_paths += delivery_compbio_paths
        if len(likely_paths) > 0:
            log.info('Found :' + basename)
            return [likely_paths[0]]
        if not fast:
            # Run slower but low-mem search if path cannot be found
            log.warning('file not found in standard locations.')
            log.warning('Recursively checking all project and alternate project directories for file :'
                        + basename)
            parents = [parent for parent in [self.project] + self.alternate_project_dirs]
            generators = [os.walk(dir) for dir in parents]
            for search_generator in generators:
                for root, subdirs, files in search_generator:
                    if basename in files:
                        log.info('Found :' + basename)
                        return [root + '/' + basename]
        if report_missing:
            log.warning('missing file :' + basename)
        return False
    
    
    def get_shared_interval_list_file(self):
        '''
            Get path to interval list. Screen 
            files that don't match genome.
            Use shared file
        '''
        if self.interval_list == '':
            return ''
        if self.interval_list in self.interval_list_templates[self.reference]:
            interval_list_file = self.interval_list_templates[self.reference][self.interval_list]['interval_list']
            return interval_list_file
        else:
            log.error('Genome ,' + self.reference + ', does not match interval list abbreviation, ' + self.interval_list)
            sys.exit(0)

    
    def get_interval_list_templates(self):
        '''
            Return dictionary of interval-list related paths.
        '''
        interval_list_templates = read_template(self.parent_dir, self.interval_templates_file)
        return interval_list_templates


    def record_job_ids(self, workflow):
        '''
            Make record of job ids. If parts is specified the core hours 
            can be calculated based on the total number of jobs per sample.
        '''
        job_ids = {pipeline_step.job_id : pipeline_step.components for pipeline_step in self.pipeline_steps if pipeline_step.job_id != ''}
        time_stamp = datetime.datetime.now().strftime("%d-%m-%y_%H-%M")
        log_file = self.log_dir + '/' + time_stamp + '_job_ids.txt'
        if not self.dry_run:
            with open(log_file, 'a') as log_job_ids:
                for job_id in job_ids:
                    components = str(job_ids[job_id])
                    log_job_ids.write(','.join([job_id, components, workflow]) + '\n')
        self.job_ids_file = log_file
        return job_ids

            
    def finish_and_port(self):
        '''
            Join porting table of contents and body.
            Notify the pipeline is finished.
        '''
        if self.port:
            filenames = ['porting_requirements.pmdheader',
                         'porting_requirements.pmd']
            with open('porting_requirements_final.pmd', 'w') as outfile:
                for fname in filenames:
                    with open(fname) as infile:
                        outfile.write(infile.read())
            for fname in filenames:
                os.remove(fname)
        log.info('Pipeline complete')
                    
        
    def run_usage(self):
        '''
            Queue job to record other job exit status etc.
        '''
        import Usage
        info = Usage.run_usage(info)
        info.pipe_name = 'usage'
        info.cores = 1
        info.h_vmem = '1G'
        prior_segments = [pipeline_step.step_name for pipeline_step in self.pipeline_steps if pipeline_step.job_id != '']
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='create_reports',
                                             filenamer=create_reports,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             run_validate_pipeline=False)
    


    def add_to_pipe(self, key):
        '''
            Get commonly needed variables for the pipe namespace. 
            Returns result in a list.
        '''
        value = [self.genome_templates[self.reference][key]]
        return value
    
    
    def get_genome_templates(self):
        '''
            Return dictionary of reference paths.
        '''
        genome_templates = read_template(self.parent_dir, self.genome_templates_file)
        return genome_templates
    
    
    def get_software_version(self, step_name, json_templates_file=False):
        '''
            Return software version for any step
        '''
        if not json_templates_file:
            json_templates_file = self.json_templates_file
        step_templates = read_template(self.parent_dir, json_templates_file) # to get software versions
        version = eval(step_templates[step_name]['version'])
        return version
        
        
    def get_pairs(self, TN_file):
        '''
            Return list of tumor normal tuples.
        '''
        if not os.path.exists(TN_file):
            log.error('Tumor-normal file {0} cannot be found.\n'.format(TN_file))
            sys.exit(1)
        pairs = list()
        with open(TN_file) as TN:
            for line in TN:
                if not '#'==line[0]:
                    toks = line.strip().split('\t')
                    tumor = toks[0]
                    try:
                        normal = toks[1]
                    except:
                        continue
                    pairs.append((tumor, normal))
        return pairs
    
    
    def make_chroms(self, reference, genome_templates):
        '''
            Make autosome lists. Ignores M and Y.
        '''
        chrom_list_file = self.add_to_pipe('chrom_lengths')
        chroms = []
        with open(str(chrom_list_file[0])) as chrom_list:
            for line in chrom_list:
                chrom = line.split('\t')[0]
                if not re.search('[M|Y]', chrom):
                    chroms.append(chrom)
        return chroms

    def make_y(self, reference, genome_templates):
        '''
            Get Y chrom name.
        '''
        chrom_list_file = self.add_to_pipe('chrom_lengths')
        chroms = []
        with open(str(chrom_list_file[0])) as chrom_list:
            for line in chrom_list:
                chrom = line.split('\t')[0]
                if re.search('[Y]', chrom):
                    chroms.append(chrom)
        return chroms[0]


    def make_m(self, reference, genome_templates):
        '''
            Get mitocondria chrom name.
        '''
        chrom_list_file = self.add_to_pipe('chrom_lengths')
        chroms = []
        with open(str(chrom_list_file[0])) as chrom_list:
            for line in chrom_list:
                chrom = line.split('\t')[0]
                if re.search('[M]', chrom):
                    chroms.append(chrom)
        return chroms[0]


def validate_pipeline(steps, testing=False):
    '''
        Check that prior pipeline steps create any input files that do not 
        pre-exist the pipeline run.
    '''
    for i in xrange(len(steps)):
        #  ==========================
        #  Confirm steps are properly
        #  ordered
        #  ==========================
        if not steps[i].first_step:
            created = set([file for step in steps[0:i] for output in step.output for file in output[0]]) # prior outputs
            created = created.union(set([file for step in steps[0:i] for input_runtime in step.input_runtime for file in input_runtime[0]])) # prior inputs
            for input in steps[i].input_runtime:
                for file in input[0]:
                    if input[1] != 'dir':
                        if file not in created:
                            files_info = [input]
                            if steps[i].check_files_exist(files_info):
                                pass
                            else:
                                log.error(steps[i].step_name)
                                log.error('Failure for step ' + str(i) + ': ' + file + ' input not created by prior step. Files created so far are\n' + '\n'.join(created) + '\n')
                                if not testing:
                                    sys.exit(1)
                                return(False)
        #  ==========================
        #  Confirm files are stored
        #  in lists
        #  ==========================
        for input in steps[i].input_runtime:
            assert isinstance(input, (list, tuple)), 'Runtime input must be a list of files. For step: ' + steps[i].step_name + ' :\n' + input
        if len(steps[i].input_runtime) > 100:
            log.warning('You may have entered a string')
            log.warning('Runtime input must be a list of files. For step: ' + steps[i].step_name + ' :')
            log.warning('\n'.join([', '.join(filenames) for filenames, type in steps[i].input_runtime]))
        for input in steps[i].input_exist:
            assert isinstance(input, (list, tuple)), 'Pre-existing input must be a list of files. For step: ' + steps[i].step_name + ' :\n' + input
        if len(steps[i].input_exist) > 100:
            log.warning('You may have entered a string')
            log.warning('Pre-existing input must be a list of files. For step: ' + steps[i].step_name + ' :')
            log.warning('\n'.join([', '.join(filenames) for filenames, type in steps[i].input_exist]))
        for output in steps[i].output:
            assert isinstance(output, (list, tuple)), 'Output must be a list of files. For step: ' + steps[i].step_name + ' :\n' + output
        if len(steps[i].output) > 100:
            log.warning('You may have entered a string')
            log.warning('Output must be a list of files. For step: ' + steps[i].step_name + ' :')
            log.warning('\n'.join([', '.join(filenames) for filenames, type in steps[i].output]))
    return(True)


#######################################
# Convert to CWL
#######################################


def parse_environment(environment):
    '''
        Get paths to add to commands.
    '''
    paths = []
    for env in environment:
        if env.startswith('export PATH='):
            path = env.split('export PATH=')[1]
            path = re.sub(':\$PATH$', '', path)
            paths.append(path)
    return paths


def write_header():
    '''
        Compose YML and CWL lines for the environment
    '''
    yml_lines = []
    cwl_lines = []
    cwl_lines += ['cwlVersion: v1.0']
    cwl_lines += ['class: CommandLineTool']
    return cwl_lines, yml_lines



def write_environment(paths, cwl_lines, yml_lines,
                      tab = '    '):
    '''
        Compose YML and CWL lines for the environment
    '''
    if len(paths) > 0:
        cwl_lines += ['requirements:']
        cwl_lines += [tab * 1 + 'EnvVarRequirement:']
        cwl_lines += [tab * 2 + 'envDef:']
        path_yml_variable = ''
        path_bash_variable = []
        path_line = ':'.join(paths + ['$PATH'])
        cwl_lines += [tab * 3 + 'PATH: $(inputs.path)']
        yml_lines += ['path: ' + path_line]
    return cwl_lines, yml_lines


def write_base_command(step_template, step_name,
                       program, cwl_lines, yml_lines,
                       tab = '    '):
    '''
        Compose YML and CWL lines for the base command
    '''
    cwl_lines += ['baseCommand: [']
    seen_program = False
    pos = 1
    files_in_command = []
    outputs = [item for outlist in step_template['output'] for item in eval(outlist[0])]
    input_list = step_template['input_runtime'] + step_template['input_exist']
    inputs = [item for inlist in input_list for item in eval(inlist[0])]
    outputs = set(outputs) - set(inputs)
    base_args = []
    for sub_line in step_template['arguments']:
        if isinstance(sub_line[0], collections.Mapping):
            log.warning('Your command is includes and array input. \
                        Currently this command may not be correctly converted \
                        to CWL. You will need to manually recheck :' + step_name)
        if not seen_program:
            for arg in sub_line:
                base_args += [eval(arg)]
                if arg == 'program':
                    seen_program = True
            if seen_program:
                    cwl_lines[-1] += ', '.join(base_args)
                    cwl_lines[-1] += ']'
                    cwl_lines += ['inputs:']
        else:
            #  ===========
            #  type
            #  ===========
            real_arg_type = False
            separator = True
            arg_prefix = False
            out_file = False
            if isinstance(sub_line[0], collections.Mapping):
                # =================================
                # array type
                # =================================
                if sub_line[0]['type'] == 'array':
                    real_arg_type = 'array'
                    if 'prefix' in sub_line[0]:
                        arg_prefix = eval(sub_line[0]['prefix'])
                    else:
                        arg_prefix = ''
                    separator = False
                    if 'separate' in sub_line[0]:
                        if not eval(sub_line[0]['separate']):
                            separator = ''
                else:
                    log.error('For more complex arguments Pipe currently only \
                              supports array input lines')
                    sys.exit(1)
            else:
                if sub_line[0].startswith("'-"):
                    arg_prefix = sub_line[0].replace("'", "")
            if '[0]' in sub_line[-1]:
                if eval(sub_line[-1]) in outputs:
                    out_file = True
                    arg_type = 'string'
                else:
                    arg_type = 'File'
            elif not isinstance(eval(sub_line[-1]), basestring):
                if eval(sub_line[-1])[0] in outputs:
                    out_file = True
                    arg_type = 'string'
                else:
                    arg_type = 'File'
            elif sub_line[-1].replace("'", "").isdigit():
                arg_type = 'int'
            elif sub_line[-1].replace("'", "").replace('.','',1).isdigit():
                arg_type = 'float'
            elif len(sub_line) == 1 and arg_prefix and arg_prefix.startswith("'-"):
                arg_type = 'boolean'
            else:
                arg_type = 'string'
            #  ===========
            #  arg ID
            #  ===========
            if arg_type == 'File' or out_file:
                arg_id = sub_line[-1].replace("'", "").replace('[0]', '').replace('-', '')
                files_in_command += arg_id
            else:
                if real_arg_type:
                    arg_id = arg_prefix.replace("'", "").replace('-', '')
                else:
                    arg_id = sub_line[0].replace("'", "").replace('-', '')
            cwl_lines += [tab + arg_id + ':']
            if real_arg_type:
                cwl_lines += [tab * 2 + 'type: ' + real_arg_type]
                cwl_lines += [tab * 2 + 'items: ' + arg_type]
            else:
                cwl_lines += [tab * 2 + 'type: ' + arg_type]
            #  ===========
            #  bindings
            #  ===========
            cwl_lines += [tab * 2 + 'inputBinding:']
            arg_pos = str(pos)
            pos += 1
            cwl_lines += [tab * 3 + 'position: ' + arg_pos]
            #  ===========
            # flag
            #  ===========
            # need exception for java-options?
            if arg_prefix:
                cwl_lines += [tab * 3 + 'prefix: ' + arg_prefix]
                if separator:
                    if separator == '':
                        cwl_lines += [tab * 3 + 'separate: false']
            if arg_type == 'File':
                yml_lines += [arg_id + ':']
                yml_lines += [tab * 1 + 'class: File']
                if real_arg_type:
                    yml_lines += [tab * 1 + 'path: [' + ','.join(eval(sub_line[-1])) + ']']
                else:
                    yml_lines += [tab * 1 + 'path: ' + eval(sub_line[-1])]
            elif real_arg_type:
                yml_lines += [arg_id + ': [' + ','.join(eval(sub_line[-1])) + ']']
            else:
                yml_lines += [arg_id + ': ' + eval(sub_line[-1])]
    if len(step_template['output']) > 0:
        cwl_lines += ['outputs: ']
        for i, output in enumerate(step_template['output']):
            cwl_lines += [tab * 1 + 'output_file' + str(i) + ':']
            cwl_lines += [tab * 2 + 'type: File']
            cwl_lines += [tab * 2 + 'outputBinding:']
            output_var = str(output[0].replace("'", ""))
            if output_var in files_in_command:
                cwl_lines += [tab * 3 + 'glob: $(inputs.' + str(output[0].replace("'", "")) + ')']
            else:
                cwl_lines += [tab * 3 + 'glob: ' + eval(output[0])[0]]

    return cwl_lines, yml_lines


def convert_to_cwl(pipe_info):
    '''
        Compose CWL command.
    '''
    paths = parse_environment(pipe_info.environment)
    cwl_lines, yml_lines = write_header()
    cwl_lines, yml_lines = write_environment(paths, cwl_lines, yml_lines)
    cwl_lines, yml_lines = write_base_command(pipe_info.step_template,
                                              pipe_info.step_name,
                                              pipe_info.program,
                                              cwl_lines, yml_lines)
#    import pprint
#    pprint.pprint(cwl_lines)
#    pprint.pprint(yml_lines)
    return cwl_lines, yml_lines

#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################

def main():
    '''
        Script to run test workflow for...
    '''
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
