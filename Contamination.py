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
import argparse
import logging as log
import pipe
import re
import Colorer
import json
import pandas as pd
import datetime
##########################################################################
##############                    Functions                   ############
##########################################################################

def make_pipelines(info, pipe_segment,
                   filenamer,
                   pipeline_steps,
                   prior_segements=None,
                   validate_pipeline=True):
    '''
        Creates one pipeline pipe_segment
        (one step or series of steps) 
        if pipe_segment in runsteps.
        If not a dry run then will only
        validate the pipeline and end.
        Note: set h_vmem, cores in info first
    '''
    # =================================
    # Run segment
    # =================================
    if pipe_segment in info.run_steps:
        info.chain_name = pipe_segment
        info.pipe_name = pipe_segment
        info.qsub_commands_file = info.script_dir + '/qsub_' + pipe_segment + '.txt'
        with open(info.qsub_commands_file, 'w') as qsub_commands:
            pass
        pipe.cores = str(info.cores)
        pipe.h_vmem = str(info.h_vmem)
        pipeline_steps, components = filenamer(pipeline_steps=pipeline_steps,
                                               info=info)
        if validate_pipeline:
            pipe.validate_pipeline(pipeline_steps)
            sys.stdout.write('# pipeline validated\n')
        # =================================
        # Create object to run
        # =================================
        new_pipe = pipe.Pipe(pipeline_steps=pipeline_steps,
                             prior_segements=prior_segements,
                             info=info)
        # =================================
        # Submit jobs (updates job ids)
        # =================================
        pipeline_steps = new_pipe.submit(components=components)
    return pipeline_steps


#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################


def calculate_contamination(pipeline_steps, info):
    '''
        Make array jobs for GATK4 CalculateContamination.
    '''
    pipe.reference_fa = info.reference_fa
    for pair_name in info.pair_names:
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        pipe.contamination_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/calculate_contamination/output']
        pipe.tumor_pileups_table = [pipe.contamination_dir[0] + '/' + info.pair_info[pair_name].tumor + '_pileups_table.table']
        pipe.normal_pileups_table = [pipe.contamination_dir[0] + '/' + info.pair_info[pair_name].normal + '_pileups_table.table']
        # =================================
        # Pileups
        # =================================
        step_names = ['pileup']
        pipe.final_bam = pipe.tumor_final_bam
        pipe.gnomad_biallelic = info.add_to_pipe('gnomad_biallelic')
        pipe.pileups_table = list(pipe.tumor_pileups_table)
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
        pipe.final_bam = pipe.normal_final_bam
        pipe.pileups_table = list(pipe.normal_pileups_table)
        # =================================
        # Run tumor-only
        # =================================
        step_names.append('calculate_contamination')
        pipe.contamination_table = [pipe.contamination_dir[0] + '/' + info.pair_info[pair_name].tumor + '_contamination.table']
        pipe.pileups_table = list(pipe.tumor_pileups_table)
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          new_script_file=False,
                                          info=info)
        # =================================
        # Run paired
        # =================================
        step_names = ['calculate_contamination_paired']
        pipe.contamination_dir_final = [info.pair_info[pair_name].sample_dir[0] + '/calculate_contamination']
        pipe.contamination_table = [pipe.contamination_dir_final[0] + '/' + pair_name + '_contamination_paired.table']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          new_script_file=False,
                                          info=info)
    return pipeline_steps, len(info.pair_names)


def calculate_contam_single(pipeline_steps, info):
    '''
        Make array jobs for GATK4 CalculateContamination.
        Only runs for one sample.
    '''
    pipe.reference_fa = info.reference_fa
    for sample in set(info.samples):
        pipe.final_bam = info.sample_info[sample].out_final_bam
        pipe.contamination_dir = [info.sample_info[sample].sample_dir[0] + '/tmp/calculate_contamination/output']
        # =================================
        # Pileups
        # =================================
        step_names = ['pileup']
        pipe.gnomad_biallelic = info.add_to_pipe('gnomad_biallelic')
        pipe.pileups_table = [pipe.contamination_dir[0] + '/' + sample + '_pileups_table.table']
        # =================================
        # Run sample-only
        # =================================
        step_names.append('calculate_contamination')
        pipe.contamination_dir_final = [info.sample_info[sample].sample_dir[0] + '/qc']
        pipe.contamination_table = [pipe.contamination_dir_final[0] + '/' + sample + '_contamination.table']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=sample,
                                          info=info)
    return pipeline_steps, len(set(info.samples))




def run_pipeline(info):
    '''
        Function to run test workflow for Contamination workflow from kancero.
    '''
    pipeline_steps = []
    info.pipe_name = 'calculate_contamination'
    info.cores = 8
    info.h_vmem = '40G'
    pipeline_steps += make_pipelines(info, pipe_segment='calculate_contamination',
                                     filenamer=calculate_contamination,
                                     prior_segements=[],
                                     pipeline_steps=pipeline_steps)
    info.pipeline_steps = pipeline_steps
    info.record_job_ids()
    return True


def main():
    '''
        Script to run test workflow for Contamination workflow.
    '''
    sys.stdout.write('Run from kancero\n')
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
