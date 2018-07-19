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
third_party_dir = os.path.abspath(parent_dir + '/third-party')
sys.path.append(third_party_dir)
import argparse
import logging as log
import pipe
import re
import Colorer
import json
import pandas as pd
import datetime
import pairend_distro_function
import csv
import numpy as np
import pipe
##########################################################################
##############                    Functions                   ############
##########################################################################

class Tool_basics(object):
    '''
        Object for referencing tool output
    '''
    def __init__(self, tool, step_name, type, info):
        self.step_name = step_name
        self.tool = tool
        self.type = type
        self.info = info
        self.version = self.get_version()
    
    
    def get_version(self):
        '''
            Return the caller software version
        '''
        version = self.info.get_software_version(self.step_name,
                                                 json_templates_file='config/PipelineSNV_beta.json')
        return version


class Tool_result(object):
    '''
        Object for finding VCF output files
        '''
    def __init__(self, info, tool_metadata, tool, type):
        self.info = info
        self.tool = tool
        self.type = type
        self.tool_metadata = tool_metadata
        self.version = self.info.pipeline_version
        self.final_vcfs = self.get_finals()
        
        
    def get_finals(self):
        '''
            Compose final VCF path for each tool.
        '''
        final_vcfs = {}
        for tool_name in self.tool_metadata:
            tool_info = self.tool_metadata[tool_name]
            if not tool_info.tool in final_vcfs:
                final_vcfs[tool_info.tool] = {}
            final_vcfs[tool_info.tool][tool_info.type] = {}
            for pair_name in self.info.pair_names:
                final_dir = self.info.pair_info[pair_name].sample_dir_in[0] + '/' + tool_info.tool
                final_vcfs[tool_info.tool][tool_info.type][pair_name] = final_dir + '/' + pair_name + '.' + tool_info.type + '.' + tool_info.tool + '.v' + tool_info.version + '.vcf'
        return final_vcfs


def make_normal_tumor_names(info, pair_name, normal_tumor_names_file):
    '''
        Write file to make temp renamed VCF files.
    '''
    dir = os.path.dirname(normal_tumor_names_file)
    if not os.path.isdir(dir):
        os.makedirs(dir)
    with open(normal_tumor_names_file, 'w') as normal_tumor_names:
        for name in [info.pair_info[pair_name].normal, info.pair_info[pair_name].tumor]:
            normal_tumor_names.write(name + '\n')
    return True


def prep_vcfs(info, pipeline_steps):
    '''
        Prep VCF files by correcting REF bases and correcting 
        sample names.
    '''
    tool = 'union'
    type = '' # either .snv, .indel or ''
    pipe.reference_fa = info.reference_fa
    if info.library == 'Exome':
        tool_metadata = {'lancet' : Tool_basics(tool='lancet',
                                                step_name='lancet_exome',
                                                type='indel',
                                                info=info),
                         'strelka2_indel' : Tool_basics(tool='strelka2',
                                                 step_name='strelka2_exome',
                                                 type='indel',
                                                 info=info),
                         'strelka2_snv' : Tool_basics(tool='strelka2',
                                                      step_name='strelka2_exome',
                                                      type='snv',
                                                      info=info),
                         'mutect2' : Tool_basics(tool='mutect2',
                                                 step_name='mutect2_exome',
                                                 type='snv',
                                                 info=info),
                         'svaba' : Tool_basics(tool='svaba',
                                               step_name='svaba_exome',
                                               type='indel',
                                               info=info)}
    if info.library == 'WGS':
        tool_metadata = {'lancet' : Tool_basics(tool='lancet',
                                                step_name='lancet_exome',
                                                type='indel',
                                                info=info),
                        'strelka2_indel' : Tool_basics(tool='strelka2',
                                                       step_name='strelka2',
                                                       type='indel',
                                                       info=info),
                        'strelka2_snv' : Tool_basics(tool='strelka2',
                                                     step_name='strelka2',
                                                     type='snv',
                                                     info=info),
                        'mutect2' : Tool_basics(tool='mutect2',
                                                step_name='mutect2_wgs',
                                                type='snv',
                                                info=info),
                        'svaba' : Tool_basics(tool='svaba',
                                              step_name='svaba_wgs',
                                              type='indel',
                                              info=info),
                        'manta' : Tool_basics(tool='manta',
                                              step_name='manta_wgs',
                                              type='sv',
                                              info=info)}
    #  =================
    #  Get filenames
    #  =================
    results = Tool_result(info, tool_metadata, tool, type)
    for num, pair_name in enumerate(info.pair_names):
        #  =================
        #  Rename VCF samples
        #  =================
        pipe.temp_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/' + tool]
        pipe.normal_tumor_names = [pipe.temp_dir[0] + '/normal_tumor_names.txt']
        make_normal_tumor_names(info, pair_name, pipe.normal_tumor_names[0])
        for tool_name in ['svaba', 'manta', 'strelka2_indel', 'strelka2_snv']:
            step_names = ['reheader_vcf'] # step can't require VCF files until svaba outputs sample name rather than path
            if tool_name in tool_metadata:
                tool_info = tool_metadata[tool_name]
                pipe.vcf = [results.final_vcfs[tool_info.tool][tool_info.type][pair_name]]
                pipe.vcf_corrected = [pipe.temp_dir[0] + '/' + pair_name  + '.' + tool_info.type + '.' + tool_info.tool + '.v' + tool_info.version + '.reheader.vcf']
                pipeline_steps += pipe.make_chain(step_names=step_names,
                                                  sample=pair_name,
                                                  split_files=True,
                                                  first_step=True,
                                                  shell_id=tool_name,
                                                  info=info)
                results.final_vcfs[tool_info.tool][tool_info.type][pair_name] = pipe.vcf_corrected[0] # temp for renamed
        #  =================
        #  Clean lancet REFs
        #  =================
        step_names = ['ref_check']
        pipe.reference_2bit = info.add_to_pipe('reference_2bit')
        pipe.ref_check_vcf = parent_dir + '/util/ref_check_vcf.py'
        pipe.vcf = [results.final_vcfs['lancet']['indel'][pair_name]]
        pipe.vcf_corrected = [results.final_vcfs['lancet']['indel'][pair_name].replace('.vcf', '.corrected.vcf')]
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          split_files=True,
                                          first_step=True,
                                          info=info)
        results.final_vcfs['lancet']['indel'][pair_name] = pipe.vcf_corrected[0] # temp for bad ref base
    info.results = results
    return pipeline_steps, len(info.pair_names)
        
        
        
def merge(info, pipeline_steps):
    '''
        Merge VCF files after correcting REF bases.
        '''
    tool = 'union'
    type = '' # either .snv, .indel or ''
    pipe.reference_fa = info.reference_fa
    for num, pair_name in enumerate(info.pair_names):
        #  =================
        #  Merge files
        #  =================
        step_names = ['merge_vcfs_exome']
        step_names.append('merge_vcfs_wgs')
        if info.library == 'WGS':
            pipe.manta_vcf = [info.results.final_vcfs['manta']['sv'][pair_name]]
        pipe.lancet_vcf = [info.results.final_vcfs['lancet']['indel'][pair_name]]
        pipe.strelka2_indel_vcf = [info.results.final_vcfs['strelka2']['indel'][pair_name]]
        pipe.strelka2_snv_vcf = [info.results.final_vcfs['strelka2']['snv'][pair_name]]
        pipe.mutect2_vcf = [info.results.final_vcfs['mutect2']['snv'][pair_name]]
        pipe.svaba_vcf = [info.results.final_vcfs['svaba']['indel'][pair_name]]

        final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool
        union_vcf = final_dir + '/' + pair_name + type + '.' + tool + '.v' + info.results.version + '.vcf'
        pipe.merge_vcf = [union_vcf]
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
    return pipeline_steps, len(info.pair_names)


def run_pipeline(info):
    '''
        Function to run test workflow for caller VCF merging from kancero.
    '''
    pipeline_steps = []
    info.pipe_name = 'prep_vcfs'
    info.cores = 1
    info.h_vmem = '10G'
    pipeline_steps = pipe.make_pipelines(info, pipe_segment='prep_vcfs',
                                         filenamer=prep_vcfs,
                                         prior_segements=[],
                                         pipeline_steps=pipeline_steps)
    info.pipe_name = 'merge'
    info.cores = 2
    info.h_vmem = '32G'
    pipeline_steps = pipe.make_pipelines(info, pipe_segment='merge',
                                         filenamer=merge,
                                         prior_segements=['prep_vcfs'],
                                         pipeline_steps=pipeline_steps)
    info.pipeline_steps = pipeline_steps
    info.record_job_ids()
    return True


def main():
    '''
        Script to run test workflow for merging Somatic pipeline caller results.
    '''
    sys.stdout.write('Run from kancero\n')
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
