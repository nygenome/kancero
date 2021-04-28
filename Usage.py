#!/usr/bin/env python2.7
#
#   USAGE:
#   DESCRIPTION:
################################################################################
##################### COPYRIGHT ################################################
# New York Genome Center

# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2018) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.

# Version: 1.0
# Author: Jennifer M Shelton, Nicolas Robine
##################### /COPYRIGHT ###############################################
################################################################################
import os
import sys
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))
bin_dir = os.path.abspath(parent_dir + '/bin')
sys.path.append(bin_dir)
util_dir = os.path.abspath(parent_dir + '/util')
sys.path.append(util_dir)
import logging as log
import pipe
import host
##########################################################################
##############                    Functions                   ############
##########################################################################



#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################


def usage(info, pipeline_steps):
    '''
        Make array jobs for Usage.
    '''
    host_info = host.Host()
    if not host_info.host:
        tool = 'usage'
        type = 'usage'
    else:
        tool = 'usage_' + host_info.host
        type = 'usage_' + host_info.host
    step_names = [tool]
    pipe.job_ids_file = [info.job_ids_file]
    pipe.slurm_resource = info.parent_dir + '/util/slurm_resource.py'
    time_stamp = os.path.basename(info.job_ids_file).replace('_job_ids.txt', '')
    pipe.job_ids_results_file = [info.job_ids_file.replace('_job_ids.txt',
                                                           '_job_ids_results.csv')]
    job_ids_file_dir = os.path.dirname(info.job_ids_file)
    job_ids_filename_prefix = os.path.basename(info.job_ids_file).replace('.txt', '')
    pipe.out_prefix = '/'.join([job_ids_file_dir,
                                job_ids_filename_prefix])
    step_names.append('slurm_resource_summary')
    if not info.TN_file:
        TN_file = pipe.out_prefix + 'mock_pairs_file.txt'
        with open(TN_file, 'w') as tn:
            tn.write('\t'.join(['mock_tumor', 'mock_normal']) + '\n')
        info.TN_file = TN_file
    pipe.TN_file = [info.TN_file]
    pipe.slurm_resource_summary = info.parent_dir + '/util/slurm_resource_summary.py'
    pipe.job_ids_results_plots = [info.job_ids_file.replace('_job_ids.txt',
                                                            '_job_ids_resources.png')]
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=time_stamp,
                                      info=info)
    return pipeline_steps, 1


def run_usage(info):
    '''
        Function to run test workflow for Usage report from kancero.
    '''
    pipeline_steps = info.pipeline_steps
    info.pipe_name = 'usage'
    info.cores = 1
    info.h_vmem = '1G'
    prior_segments = [pipeline_step.chain_name for pipeline_step in
                       info.pipeline_steps if pipeline_step.job_id != '']
    pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                         filenamer=usage,
                                         prior_segments=prior_segments,
                                         pipeline_steps=pipeline_steps)
    info.pipeline_steps = pipeline_steps
    return info



def main():
    '''
        Script to run test workflow for Report.
    '''
    sys.stdout.write('Run from kancero\n')
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
