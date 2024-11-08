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
##########################################################################
##############                    Functions                   ############
##########################################################################


class Parallel_run(object):
    '''
        Object for jobs with multiple output files
    '''
    def __init__(self, info, tool, tool_v, step_name, type):
        self.info = info
        self.tool = tool
        self.tool_v = tool_v
        self.step_name = step_name
        if type != '':
            self.type = '.' + type
        else:
            self.type = type
        self.version = self.info.get_software_version(step_name)
        self.vcfs_to_merge = {}
        self.other_vcfs_to_merge = {} # hash for possible extra VCFs
        for pair_name in self.info.pair_names:
            self.vcfs_to_merge[pair_name] = []


    def caller_post(self, pipeline_steps,
                    alignment_step_names, pair_name,
                    additional_alignment_step_names=False):
        '''
            Make array jobs for caller output split by tool sort, merge and reorder.
        '''
        #  ========================================
        #  Create Caller pipeline object for
        #  each sample
        #  ========================================
        pipe.reference_fa = self.info.reference_fa
        pipe.reference = self.info.reference
        pipe.dict = self.info.add_to_pipe('dict')
        pipe.tumor = self.info.pair_info[pair_name].tumor
        pipe.normal = self.info.pair_info[pair_name].normal
        step_names = []
        final_dir = self.info.pair_info[pair_name].sample_dir[0] + '/' + self.tool_v
        tmp_out_prefix = self.info.pair_info[pair_name].sample_dir[0] + '/' + self.tool_v + '/tmp'
        pipe.temp_dir = [tmp_out_prefix]
        if len(self.vcfs_to_merge[pair_name]) > 0:
            # =================================
            # Merge sort variables
            # =================================
            step_name='gatk4_merge_sort_vcf'
            step_names = [step_name]
            pipe.temp_chrom_vcfs = self.vcfs_to_merge[pair_name]
            pipe.sorted_vcf = [pipe.temp_dir[0] + '/' + pair_name + self.type + '.' + self.tool + '.v' + self.version + '.sorted.vcf']
            pipe.sorted_vcf_idx = [pipe.temp_dir[0] + '/' + pair_name + self.type + '.' + self.tool + '.v' + self.version + '.sorted.vcf.idx']
            out_vcf = final_dir + '/' + pair_name + '.' + self.type + self.tool + '.v' + self.version + '.vcf'
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              info=self.info)
            #  =====================
            #  add vcf command indel
            #  =====================
            pipeline_steps = add_command(in_vcf=pipe.sorted_vcf,
                                         out_vcf=[out_vcf],
                                         pipeline_steps=pipeline_steps,
                                         step_names=alignment_step_names,
                                         pair_info=self.info.pair_info[pair_name],
                                         info=self.info,
                                         tool=self.tool_v)
        for i in self.other_vcfs_to_merge:
            if additional_alignment_step_names:
                # =================================
                # Merge sort variables
                # =================================
                suffix = self.other_vcfs_to_merge[i][pair_name]['suffix']
                step_name='gatk4_merge_sort_vcf'
                step_names = [step_name]
                pipe.temp_chrom_vcfs = self.other_vcfs_to_merge[i][pair_name]['files']
                pipe.sorted_vcf = [pipe.temp_dir[0] + '/' + pair_name + '.' + self.tool + '.v' + self.version + '.' + suffix + '.sorted.vcf']
                pipe.sorted_vcf_idx = [pipe.temp_dir[0] + '/' + pair_name + '.' + self.tool + '.v' + self.version + '.' + suffix + '.sorted.vcf.idx']
                out_vcf = final_dir + '/' + pair_name + '.' + self.tool + '.v' + self.version + '.' + suffix + '.vcf'
                pipeline_steps += pipe.make_chain(step_names=step_names,
                                                  sample=pair_name,
                                                  shell_id=str(i),
                                                  info=self.info)
                #  =====================
                #  add vcf command indel
                #  =====================
                pipeline_steps = add_command(in_vcf=pipe.sorted_vcf,
                                             out_vcf=[out_vcf],
                                             pipeline_steps=pipeline_steps,
                                             step_names=additional_alignment_step_names,
                                             pair_info=self.info.pair_info[pair_name],
                                             info=self.info,
                                             json_id=additional_alignment_step_names[0],
                                             tool=self.tool_v,
                                             shell_id=str(i))
        return pipeline_steps



def write_delly_config(tumor, normal, dev):
    '''
        Write out a config file for a Delly2 run.
    '''
    dev.write(('\t').join([tumor, 'tumor']) + '\n')
    dev.write(('\t').join([normal, 'control']) + '\n')
    return True


def add_command(in_vcf, out_vcf, pipeline_steps,
                step_names, pair_info, info, tool, shell_id='',
                json_id='', sort=False):
    '''
        Add finishing steps to caller output files. 
        Add caller commands.
    '''
    #  =====================
    #  Test if library matches
    #  =====================
    step_templates = pipe.read_template(info.parent_dir, info.json_templates_file)
    step_libraries = [libraries for step_name in step_names
                      for libraries in step_templates[step_name]['libraries']]
    caller_step_names = step_names
    if info.library in step_libraries:
        step_names = []
        lines = {}
        tmp_out_prefix = pair_info.sample_dir[0] + '/' + tool + '/tmp'
        pipe.temp_dir = [tmp_out_prefix]
        pipe.json_log = [tmp_out_prefix + '/' + tool + '_' + json_id + pair_info.sample + '.json']
        if not os.path.isdir(os.path.dirname(pipe.json_log[0])):
            os.makedirs(os.path.dirname(pipe.json_log[0]), 0770)
        #  =====================
        #  optional sort VCF
        #  =====================
        if sort:
            caller_step_names.append('gatk4_merge_sort_vcf')
            step_names.append('gatk4_merge_sort_vcf')
            pipe.dict = info.add_to_pipe('dict')
            pipe.temp_chrom_vcfs = list(in_vcf)
            pipe.sorted_vcf = [in_vcf[0] + '.sorted.vcf']
            pipe.sorted_vcf_idx = [in_vcf[0] + '.sorted.vcf.idx']
        #  =====================
        #  add vcf command
        #  =====================
        for pipeline_step in pipeline_steps:
            if pipeline_step.step_name in caller_step_names:
                if pair_info.sample == pipeline_step.sample:
                    key = '__'.join([pair_info.sample, pipeline_step.step_name, 'command'])
                    if key in lines:
                        num = 0
                        kind = 'command'
                        try:
                            sample, step_name, kind = key.split('__')
                        except ValueError:
                            sample, num, step_name, kind = key.split('__')
                        while key in lines:
                            num = int(num) + 1
                            key = '__'.join([sample, str(num), step_name, kind])
                    line = pipeline_step.vcf_command
                    lines[key] = line
        with open(pipe.json_log[0], 'w') as outfile:
            json.dump(lines, outfile)
        step_names.append('add_vcf_command')
        pipe.add_vcf_command = info.parent_dir + '/postprocess/add_command.py'
        if sort:
            pipe.in_vcf = list(pipe.sorted_vcf)
        else:
            pipe.in_vcf = list(in_vcf)
        pipe.out_vcf = [in_vcf[0] + '_w_command.vcf']
        #  =====================
        #  reorder vcf
        #  =====================
        step_names.append('reorder_vcf_columns')
        pipe.reorder_vcf = info.parent_dir + '/util/reorder_vcf.py'
        pipe.raw_snv_vcf = list(pipe.out_vcf)
        pipe.unfiltered_snv_vcf = list(out_vcf)
        pipe.normal = pair_info.normal
        pipe.tumor = pair_info.tumor
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_info.sample,
                                          new_script_file=False,
                                          shell_id=shell_id,
                                          info=info)
    else:
        log.info('PASSING calling step named:' + ' '.join([' '.join(step_names),
                                             'tool: ' + tool, 'current: ' + info.library,
                                             'required: ' + ' '.join(step_libraries)]))
    return pipeline_steps


def make_data_prep_file(data_prep_source_file, info, pair_name,
                        excavator2_dir_tumor, excavator2_dir_normal):
    '''
     Make data prep file for Excavator2
    '''
    with open(data_prep_source_file, 'w') as data_prep_source:
        data_prep_source.write(' '.join([info.pair_info[pair_name].tumor_final_bam[0],
                                         excavator2_dir_tumor,
                                         info.pair_info[pair_name].tumor]) + '\n')
        data_prep_source.write(' '.join([info.pair_info[pair_name].normal_final_bam[0],
                                         excavator2_dir_normal,
                                         info.pair_info[pair_name].normal]) + '\n')
    return True


def make_data_analysis_source_file(data_analysis_source_file, info, pair_name,
                                   excavator2_dir_tumor, excavator2_dir_normal):
    '''
    make EXCAVATORDataAnalysis.txt file with sample type, path to output directories and sample name
    '''
    with open(data_analysis_source_file, 'w') as data_analysis_source:
        tumor = info.pair_info[pair_name].tumor
        normal = info.pair_info[pair_name].normal
        data_analysis_source.write(' '.join(['T1',
                                             excavator2_dir_tumor,
                                             tumor]) + '\n')
        data_analysis_source.write(' '.join(['C1',
                                             excavator2_dir_normal,
                                             normal])+ '\n')
    return True


def make_mappa_source_file(mappa_source_file, info):
    '''
        Make config file that includes the path
        to mappability bigwig file. Also sets the value for 
        pipe.mappability_bigwig.
    '''
    with open(mappa_source_file, 'w') as mappa_source:
        length_key = False
        for read_length in info.genome_templates[info.reference]['mappability_bigwig']:
            if np.isclose(int(info.read_length), int(read_length), atol=2):
                length_key = read_length
        if length_key:
            pipe.mappability_bigwig = [info.genome_templates[info.reference]['mappability_bigwig'][length_key]]
        else:
            log.error('mappability file does not exist for read length ' + info.read_length)
        mappa_source.write(' '.join([pipe.mappability_bigwig[0],
                                     info.reference_fa[0]]) + '\n')
    return True



#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################

def gridss(info, pipeline_steps, sample):
    '''
        Make array jobs for GRIDSS.
    '''
    step_names = []
    pipe.cores = str(info.cores)
    pipe.threads = str(info.cores)
    pair_name = sample
    pipe.gridss_jar = ['/gpfs/commons/home/whooper/software/gridss/gridss-2.10.2/gridss-2.10.2-gridss-jar-with-dependencies.jar']
    pipe.gridss_reference_fa = info.add_to_pipe('gridss_reference_fa') # only exists for GRCh38 now
    tool = 'gridss'
    gridss_version = info.get_software_version('gridss_assemble')
    if info.port:
        tool_v = 'gridss'
    else:
        tool_v = 'gridss_' + gridss_version
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    pipe.gridss_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/']
    pipe.gridss_reference_fa = info.add_to_pipe('gridss_reference_fa')
    # preprocess
    pipe.final_bam = list(pipe.tumor_final_bam)
    bam_base = os.path.basename(pipe.tumor_final_bam[0])
    grid_file_dir = pipe.gridss_dir[0] + '/' + bam_base + '.gridss.working/'
    pipe.tumor_sv_bam = [grid_file_dir + '/' + bam_base + '.sv.bam']
    pipe.tumor_idsv_metrics = [grid_file_dir + '/' + bam_base + '.idsv_metrics']
    pipe.tumor_insert_size_metrics = [grid_file_dir + '/' + bam_base + '.insert_size_metrics']
    pipe.tumor_mapq_metrics = [grid_file_dir + '/' + bam_base + '.mapq_metrics']
    pipe.tumor_tag_metrics = [grid_file_dir + '/' + bam_base + '.tag_metrics']
    pipe.tumor_cigar_metrics = [grid_file_dir + '/' + bam_base + '.cigar_metrics']
    pipe.sv_bam = list(pipe.tumor_sv_bam)
    pipe.idsv_metrics = list(pipe.tumor_idsv_metrics)
    pipe.insert_size_metrics = list(pipe.tumor_insert_size_metrics)
    pipe.mapq_metrics = list(pipe.tumor_mapq_metrics)
    pipe.tag_metrics = list(pipe.tumor_tag_metrics)
    pipe.cigar_metrics = list(pipe.tumor_cigar_metrics)
    step_name = 'gridss_preprocess'
    step_names.append(step_name)
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
    step_name = 'gridss_preprocess'
    step_names = [step_name]
    pipe.final_bam = list(pipe.normal_final_bam)
    bam_base = os.path.basename(pipe.normal_final_bam[0])
    grid_file_dir = pipe.gridss_dir[0] + '/' + bam_base + '.gridss.working/'
    pipe.normal_sv_bam = [grid_file_dir + '/' + bam_base + '.sv.bam']
    pipe.normal_idsv_metrics = [grid_file_dir + '/' + bam_base + '.idsv_metrics']
    pipe.normal_insert_size_metrics = [grid_file_dir + '/' + bam_base + '.insert_size_metrics']
    pipe.normal_mapq_metrics = [grid_file_dir + '/' + bam_base + '.mapq_metrics']
    pipe.normal_tag_metrics = [grid_file_dir + '/' + bam_base + '.tag_metrics']
    pipe.normal_cigar_metrics = [grid_file_dir + '/' + bam_base + '.cigar_metrics']
    pipe.sv_bam = list(pipe.normal_sv_bam)
    pipe.idsv_metrics = list(pipe.normal_idsv_metrics)
    pipe.insert_size_metrics = list(pipe.normal_insert_size_metrics)
    pipe.mapq_metrics = list(pipe.normal_mapq_metrics)
    pipe.tag_metrics = list(pipe.normal_tag_metrics)
    pipe.cigar_metrics = list(pipe.normal_cigar_metrics)
    # assemble chunks
    pipe.gridssassembly_bam = [pipe.gridss_dir[0] + '/' +  pair_name + '.gridssassembly.bam']
    pipe.assemble_chunks = "5"
    for i in range(int(pipe.assemble_chunks)):
        step_names.append('gridss_assemble_chunk')
        pipe.job_index = str(i)
        gridssassembly_bam_dir = pipe.gridss_dir[0] + '/' +  pair_name + '.gridssassembly.bam.gridss.working/'
        pipe.excluded = [gridssassembly_bam_dir + pair_name + '.gridssassembly.bam.excluded_' + str(i) + '.bed']
        pipe.subsetCalled = [gridssassembly_bam_dir + pair_name + '.gridssassembly.bam.subsetCalled_' + str(i) + '.bed']
        pipe.downsampled = [gridssassembly_bam_dir + pair_name + '.gridssassembly.bam.downsampled_' + str(i) + '.bed']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
#                                           shell_id=str(i),
                                          new_script_file=False,
                                          info=info)
        step_names = []
    step_names.append('gridss_assemble')
    pipe.gridssassembly_sv_bam = [gridssassembly_bam_dir + pair_name + '.gridssassembly.bam.sv.bam']
    step_names.append('gridss_calling')
    pipe.gridss_unfiltered_vcf = [pipe.gridss_dir[0] + '/' +  pair_name + '.sv.' + tool + '.v' + gridss_version + '.unfiltered.vcf']
    step_names.append('gridss_filter')
    pipe.tumourordinal = '2'
    pipe.bsgenome = info.add_to_pipe('deconstructsigs_bs')[0]
    pipe.gridss_pondir = info.add_to_pipe('gridss_pondir')
    pipe.gridss_filtered_vcf = [pipe.gridss_dir[0] + '/' +  pair_name + '.sv.' + tool + '.v' + gridss_version + '.vcf']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          new_script_file=False,
                                          info=info)
    return pipeline_steps, len(info.pair_names)


def excavator2(info, pipeline_steps, sample):
    '''
        Make array jobs for Excavator2.
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    if info.library == 'Exome' and info.genome_templates[info.reference]['organism'] == 'Human':
        pipe.cores = str(info.cores)
        excavator2_version = info.get_software_version('excavator2')
        tool = 'excavator2'
        if info.port:
            tool_v = 'excavator2'
        else:
            tool_v = 'excavator2_' + excavator2_version
        pipe.reference_fa = info.reference_fa
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        info.read_length = info.observe_read_length_bam(pipe.normal_final_bam[0])
        tumor = info.pair_info[pair_name].tumor
        normal = info.pair_info[pair_name].normal
        #  =================
        #  make config files
        #  =================
        tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
        excavator2_dir = tmp_out_prefix + '/output'
        excavator2_dir_tumor = excavator2_dir + '/' + tumor
        excavator2_dir_normal = excavator2_dir + '/' + normal
        if not os.path.isdir(excavator2_dir):
            os.makedirs(excavator2_dir)
        if not os.path.isdir(excavator2_dir_tumor):
            os.makedirs(excavator2_dir_tumor)
        if not os.path.isdir(excavator2_dir_normal):
            os.makedirs(excavator2_dir_normal)
        pipe.data_prep_source_file = [excavator2_dir + '/source_data_prep.txt']
        make_data_prep_file(pipe.data_prep_source_file[0], info, pair_name,
                            excavator2_dir_tumor, excavator2_dir_normal)
        pipe.data_analysis_source_file = [excavator2_dir + '/source_data_analysis.txt']
        make_data_analysis_source_file(pipe.data_analysis_source_file[0], info,
                                       pair_name,
                                       excavator2_dir_tumor,
                                       excavator2_dir_normal)
        #  =================
        #  generate GC and mappability
        #  =================
        pipe.merged_bed_file = [info.interval_list_templates[info.reference][info.interval_list]['excavator2_bed']]
        pipe.mappa_source_file = [excavator2_dir + '/source_target_mappa.txt']
        make_mappa_source_file(pipe.mappa_source_file[0], info)
        pipe.mappa_out_name = 'excavator2-v' + excavator2_version
        pipe.excavator2_reference = info.add_to_pipe('excavator2_reference')[0]
        pipe.excavator2_dir = [excavator2_dir] # mappa_out
        pipe.target_txt = [pipe.excavator2_dir[0] + '/data/targets/'
                           +  pipe.excavator2_reference + '/'
                           + pipe.mappa_out_name + '/'
                           + pipe.mappa_out_name
                           + '_chromosome.txt']
        pipe.target_dat = [pipe.excavator2_dir[0] + '/data/targets/'
                          +  pipe.excavator2_reference + '/'
                          + pipe.mappa_out_name + '/'
                          + pipe.mappa_out_name
                          + '.RData']
        step_names = ['excavator2_target']
        #  =================
        #  Create EXCAVATORDataPrepare.txt
        #  =================
        pipe.rc_dats = [excavator2_dir_tumor + '/RC/'
                         + tumor + '.RC.'
                         + chrom + '.RData' for chrom in info.chroms]
        pipe.rc_dats += [excavator2_dir_normal + '/RC/'
                         + normal + '.RC.'
                         + chrom + '.RData' for chrom in info.chroms]
        pipe.rc_norm = [excavator2_dir_tumor + '/RCNorm/'
                        + tumor + '.NRC.RData']
        pipe.rc_norm += [excavator2_dir_normal + '/RCNorm/'
                         + normal + '.NRC.RData']
        step_names.append('excavator2_data_prepare')
        #  =================
        #  Create EXCAVATORDataAnalysis.txt
        #  =================
        pipe.tumor = tumor
        pipe.output = [info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/' + pair_name]
        out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/'
        pipe.excavator2_HSLMResults = [out_prefix + '/Results/HSLMResults_' + tumor + '.txt']
        pipe.excavator2_fastcalls = [out_prefix + '/Results/FastCallResults_' + tumor + '.txt']
        pipe.excavator2_regioncalls = [out_prefix + '/Results/EXCAVATORRegionCall_' + tumor + '.vcf']
        pipe.excavator2_windowcalls = [out_prefix + '/Results/EXCAVATORWindowCall_' + tumor + '.vcf']
        pipe.excavator2_plots = []
        for chrom in info.chroms:
            pipe.excavator2_plots.append(out_prefix + '/Plots/PlotResults_' + chrom + '.pdf')
        step_names.append('excavator2')
        
        #  =================
        #  Index file for command
        #  =================
        pipe.temp_dir = [tmp_out_prefix]
        pipe.vcf = list(pipe.excavator2_regioncalls)
        pipe.vcf_gz = [ excavator2_dir + '/EXCAVATORRegionCall_' + tumor + '.vcf.gz']
        pipe.RegionCall_vcf_gz = list(pipe.vcf_gz)
        pipe.vcf_index = [ excavator2_dir + '/EXCAVATORRegionCall_' + tumor + '.vcf.gz.csi']
        step_names.append('index_vcf')
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
        #  =================
        #  Index file for command
        #  =================
        pipe.vcf = list(pipe.excavator2_windowcalls)
        pipe.vcf_gz = [ excavator2_dir + '/EXCAVATORWindowCall_' + tumor + '.vcf.gz']
        pipe.WindowCall_vcf_gz = list(pipe.vcf_gz)
        pipe.vcf_index = [ excavator2_dir + '/EXCAVATORWindowCall_' + tumor + '.vcf.gz.csi']
        step_names = ['index_vcf']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          new_script_file=False,
                                          info=info)
        pipeline_steps = add_command(in_vcf=list(pipe.RegionCall_vcf_gz),
                                     out_vcf=list(pipe.excavator2_regioncalls),
                                     pipeline_steps=pipeline_steps,
                                     step_names=['excavator2'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     tool=tool_v)
        pipeline_steps = add_command(in_vcf=list(pipe.WindowCall_vcf_gz),
                                     out_vcf=list(pipe.excavator2_windowcalls),
                                     pipeline_steps=pipeline_steps,
                                     step_names=['excavator2'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     tool=tool_v)
    return pipeline_steps, len(info.pair_names)


def facets(info, pipeline_steps, sample):
    '''
        Make array jobs for FACETs.
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    pipe.facets_markers = info.add_to_pipe('facets_markers') # only exists for GRCh37 and GRCh38 now
    if info.library == 'Exome' and len(pipe.facets_markers[0]) > 0:
            facets_version = info.get_software_version('facets_exome')
            tool = 'facets'
            if info.port:
                tool_v = 'facets'
            else:
                tool_v = 'facets_' + facets_version
            pipe.reference_fa = info.reference_fa
            facets_version = info.get_software_version('facets_exome')
            pipe.facets_genome = info.add_to_pipe('facets_genome')[0]
            pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
            pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
            tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
            pipe.facets_dir = [tmp_out_prefix + '/output']
            pipe.facets_dir_final = [info.pair_info[pair_name].sample_dir[0] + '/' + tool_v ]
            pipe.bed_file = [info.interval_list_templates[info.reference][info.interval_list]['bed']]
            step_name = 'facets_make_bed'
            step_names = [step_name]
            pipe.custom_marker_vcf = [pipe.facets_dir[0] + '/' + os.path.basename(info.interval_list_file) + '_custom_marker.vcf']
            step_name = 'get_counts'
            step_names.append(step_name)
            pipe.counts_txt = [pipe.facets_dir[0] + '/' + os.path.basename(info.interval_list_file) + '_counts.txt']
            step_name = 'facets_exome'
            step_names.append(step_name)
            pipe.facets_genome = info.add_to_pipe('facets_genome')[0]
            #  ============================
            #  Check if match normal exists
            #  ============================
            if info.pair_info[pair_name].normal in ['NA12878', 'C57BL-6J-TruSeqPCRfree-Mouse']:
                pipe.run_FACETS_R = parent_dir + '/callers/facets/run_FACETS_unmatched.R'
            else:
                pipe.run_FACETS_R = parent_dir + '/callers/facets/run_FACETS.R'
            pipe.sample = pair_name
            pipe.purity_ploidy = [pipe.facets_dir[0] + '/' + pair_name + '.purity_ploidy.cnv.' + tool + '.v' + facets_version + '.txt']
            pipe.facets_table = [pipe.facets_dir[0] + '/' + pair_name + '.cnv.' + tool + '.v' + facets_version + '.txt']
            pipe.facets_plot = [pipe.facets_dir[0] + '/' + pair_name + '.cnv.' + tool + '.v' + facets_version + '.png']
            pipe.facets_procSample_jseg = [pipe.facets_dir[0] + '/' + pair_name + '.procSample-jseg.cnv.' + tool + '.v' + facets_version + '.txt']
            pipe.facets_procSample_out = [pipe.facets_dir[0] + '/' + pair_name + '.procSample-out.cnv.' + tool + '.v' + facets_version + '.txt']
            #  ============================
            #  Final output move
            #  ============================
            pipe.purity_ploidy_final = [pipe.facets_dir_final[0] + '/' + pair_name + '.purity_ploidy.cnv.' + tool + '.v' + facets_version + '.txt']
            pipe.facets_table_final = [pipe.facets_dir_final[0] + '/' + pair_name + '.cnv.' + tool + '.v' + facets_version + '.txt']
            pipe.facets_plot_final = [pipe.facets_dir_final[0] + '/' + pair_name + '.cnv.' + tool + '.v' + facets_version + '.png']
            pipe.facets_procSample_jseg_final = [pipe.facets_dir_final[0] + '/' + pair_name + '.procSample-jseg.cnv.' + tool + '.v' + facets_version + '.txt']
            pipe.facets_procSample_out_final = [pipe.facets_dir_final[0] + '/' + pair_name + '.procSample-out.cnv.' + tool + '.v' + facets_version + '.txt']
            
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              info=info)
    return pipeline_steps, len(info.pair_names)


def delly2(info, pipeline_steps, sample):
    '''
        Make array jobs for Delly2.
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    delly_version = info.get_software_version('delly2_wgs')
    tool = 'delly2'
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + delly_version
    pipe.reference_fa = info.reference_fa
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
    pipe.delly_dir = [tmp_out_prefix + '/output']
    for sv_type in ['DEL', 'DUP', 'INV', 'BND', 'INS']:
        step_names = ['delly2_wgs']
        pipe.sv_type = sv_type
        pipe.delly_bcf = [pipe.delly_dir[0] + '/' + pair_name + '_' + sv_type + '.bcf']
        step_name = 'delly2_filter_wgs'
        step_names.append(step_name)
        pipe.delly_filtered_bcf = [pipe.delly_dir[0] + '/' + pair_name + '_' + sv_type + '.filtered.bcf']
        pipe.samples_tsv = [pipe.delly_dir[0] + '/' + pair_name + '_' + sv_type + '.samples.tsv']
        if not os.path.isdir(os.path.dirname(pipe.samples_tsv[0])):
            try:
                os.makedirs(os.path.dirname(pipe.samples_tsv[0]), 0770)
            except OSError:
                log.error('could not create output directory: ' + os.path.dirname(pipe.samples_tsv[0]))
        with open(pipe.samples_tsv[0], 'w') as samples_tsv:
            write_delly_config(tumor=info.pair_info[pair_name].tumor,
                               normal=info.pair_info[pair_name].normal,
                               dev=samples_tsv)
        step_name = 'bcf_to_vcf'
        step_names.append(step_name)
        pipe.bcf = list(pipe.delly_bcf)
        pipe.vcf = [pipe.delly_dir[0] + '/' + pair_name + '_' + sv_type + '.vcf']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          shell_id=sv_type,
                                          info=info)
        step_names = [step_name]
        pipe.bcf = list(pipe.delly_filtered_bcf)
        pipe.vcf = [pipe.delly_dir[0] + '/' + pair_name + '_' + sv_type + '.filtered.vcf']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          shell_id=sv_type,
                                          new_script_file=False,
                                          info=info)
    return pipeline_steps, len(info.pair_names)


def lumpy(info, pipeline_steps, sample):
    '''
        Make array jobs for lumpy.
    '''
    pipe.cores = str(info.cores)
    pipe.h_vmem = str(info.h_vmem)
    pair_name = sample
    #  =================
    #  SKIP MAKING PRELIM FILES FOR LUMPY IF EXOME
    #  =================
    if info.library == 'WGS':
        lumpy_version = info.get_software_version('lumpy_wgs')
        tool = 'lumpy'
        if info.port:
            tool_v = tool
        else:
            tool_v = tool + '_' + lumpy_version
        pipe.reference_fa = info.reference_fa
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        info.read_length = info.observe_read_length_bam(pipe.normal_final_bam[0])
        tumor = info.pair_info[pair_name].tumor
        normal = info.pair_info[pair_name].normal
        #  =================
        #  make discordant bams
        #  =================
        step_names = ['get_discordant']
        tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
        pipe.lumpy_dir = [tmp_out_prefix + '/output']
        tumor_discordant_bam = pipe.lumpy_dir[0] + '/' + tumor + '_discordant.bam'
        pipe.final_bam = list(pipe.tumor_final_bam)
        pipe.discordant_bam = [tumor_discordant_bam]
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
        normal_discordant_bam = pipe.lumpy_dir[0] + '/' + normal + '_discordant.bam'
        pipe.final_bam = list(pipe.normal_final_bam)
        pipe.discordant_bam = [normal_discordant_bam]
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          new_script_file=False,
                                          info=info)
        #  =================
        #  make split-read bams
        #  =================
        step_names = ['extractSplitReads_BwaMem']
        pipe.extractSplitReads_BwaMem = parent_dir + '/third-party/extractSplitReads_BwaMem'
        tumor_split_read_bam = pipe.lumpy_dir[0] + '/' + tumor + '_split_read.bam'
        pipe.final_bam = list(pipe.tumor_final_bam)
        pipe.split_read_bam = [tumor_split_read_bam]
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          new_script_file=False,
                                          info=info)
        normal_split_read_bam = pipe.lumpy_dir[0] + '/' + normal + '_split_read.bam'
        pipe.final_bam = list(pipe.normal_final_bam)
        pipe.split_read_bam = [normal_split_read_bam]
        #  =================
        #  get PE template size
        #  =================
        if info.library == 'WGS':
            pipe.normal_paired_end_histo = [pipe.lumpy_dir[0] + '/' + normal + '_paired_end.histo']
            
            normal_mean, normal_stdev = pairend_distro_function.get_paired_end_metrics(bam=pipe.normal_final_bam[0],
                                                                         output_file=pipe.normal_paired_end_histo[0],
                                                                         read_length=info.read_length,
                                                                         extend=5,
                                                                         number=10000,
                                                                         mads=10)
            pipe.tumor_paired_end_histo = [pipe.lumpy_dir[0] + '/' + tumor + '_paired_end.histo']
            mean, stdev = pairend_distro_function.get_paired_end_metrics(bam=pipe.tumor_final_bam[0],
                                                                         output_file=pipe.tumor_paired_end_histo[0],
                                                                         read_length=info.read_length,
                                                                         extend=5,
                                                                         number=10000,
                                                                         mads=10)
        #  =================
        #  run lumpy
        #  =================
        step_name = 'lumpy_wgs'
        min_mapping_threshold = '20'
        back_distance = '10'
        discordant_z = '5'
        weight = '1'
        pipe.genomic_exclusions = info.add_to_pipe('genomic_exclusions')
        pipe.lumpy_vcf = [pipe.lumpy_dir[0] + '/' + pair_name + '.lumpy.v' + lumpy_version + '.vcf']
        pipe.temp_file = pipe.lumpy_dir[0] + '/' + pair_name
        pipe.sr_tumor_line = ['bam_file:', tumor_split_read_bam,
                              ',back_distance:', back_distance,
                              ',weight:', weight,
                              ',id:', tumor,
                              ',min_mapping_threshold:', min_mapping_threshold]
        pipe.sr_tumor_line = ''.join(pipe.sr_tumor_line)
        pipe.pe_tumor_line = ['bam_file:', tumor_discordant_bam,
                              ',histo_file:', pipe.tumor_paired_end_histo[0],
                              ',mean:', str(mean),
                              ',stdev:', str(stdev),
                              ',read_length:', str(info.read_length),
                              ',min_non_overlap:', str(info.read_length),
                              ',discordant_z:', discordant_z,
                              ',back_distance:', back_distance,
                              ',weight:', weight,
                              ',id:', tumor,
                              ',min_mapping_threshold:', min_mapping_threshold]
        pipe.pe_tumor_line = ''.join(pipe.pe_tumor_line)
        pipe.sr_normal_line = ['bam_file:', normal_split_read_bam,
                               ',back_distance:', back_distance,
                               ',weight:', weight,
                               ',id:', normal,
                               ',min_mapping_threshold:', min_mapping_threshold]
        pipe.sr_normal_line = ''.join(pipe.sr_normal_line)
        pipe.pe_normal_line = ['bam_file:', normal_discordant_bam,
                              ',histo_file:', pipe.normal_paired_end_histo[0],
                              ',mean:', str(normal_mean),
                              ',stdev:', str(normal_stdev),
                              ',read_length:', str(info.read_length),
                              ',min_non_overlap:', str(info.read_length),
                              ',discordant_z:', discordant_z,
                              ',back_distance:', back_distance,
                              ',weight:', weight,
                              ',id:', normal,
                              ',min_mapping_threshold:', min_mapping_threshold]
        pipe.pe_normal_line = ''.join(pipe.pe_normal_line)
        step_names.append(step_name)
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          new_script_file=False,
                                          info=info)
        #  =================
        #  deliver raw lumpy
        #  =================
        final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v
        pipe.lumpy_vcf_final = [final_dir + '/' + pair_name + '.' + tool + '.v' + lumpy_version + '.vcf']
        pipeline_steps = add_command(in_vcf=list(pipe.lumpy_vcf),
                                     out_vcf=list(pipe.lumpy_vcf_final),
                                     pipeline_steps=pipeline_steps,
                                     step_names=['lumpy_wgs'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     tool=tool_v,
                                     sort=True)
                                     
        #  =================
        #  filter lumpy
        #  =================
        step_name = 'lumpy_filter'
        pipe.lumpy_filter = parent_dir + '/callers/lumpy/lumpy_filter.pl'
        pipe.tumor = tumor
        pipe.normal = normal
        pipe.lumpy_vcf_filtered = [pipe.lumpy_dir[0] + '/' + pair_name + '.lumpy.v' + lumpy_version + '.filtered.vcf']
        step_names = [step_name]
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          new_script_file=False,
                                          info=info)
        #  =================
        #  deliver filtered lumpy
        #  =================
        pipe.lumpy_vcf_filtered_final = [final_dir + '/' + pair_name + '.' + tool + '.v' + lumpy_version + '.filtered.vcf']
        pipeline_steps = add_command(in_vcf=list(pipe.lumpy_vcf_filtered),
                                     out_vcf=list(pipe.lumpy_vcf_filtered_final),
                                     pipeline_steps=pipeline_steps,
                                     step_names=['lumpy_filter'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     json_id='lumpy_filter',
                                     tool=tool_v,
                                     sort=True)
        #  =================
        #  split lumpy
        #  =================
        step_name = 'lumpy_split'
        pipe.svtyper_split = parent_dir + '/callers/lumpy/svtyper_split.py'
        pipe.lumpy_vcfs = []
        pipe.vcf_out_file_prefix = pipe.lumpy_dir[0] + '/' + pair_name + '.lumpy.v' + lumpy_version + '.filtered'
        pipe.chrom_list_file = info.add_to_pipe('chrom_lengths')
        for chrom in info.chroms:
            raw_vcf = pipe.vcf_out_file_prefix + '.' + str(chrom) + '.vcf'
            pipe.lumpy_vcfs.append(raw_vcf)
        step_names = [step_name]
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          new_script_file=False,
                                          info=info)
    return pipeline_steps, len(info.pair_names)


def svtyper(info, pipeline_steps, sample):
    '''
        Make array jobs for svtyper sort, merge and reorder.
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    #  =================
    #  SKIP MAKING PRELIM FILES FOR LUMPY IF EXOME
    #  =================
    lumpy_version = info.get_software_version('lumpy_wgs')
    svtyper_version = info.get_software_version('svtyper')
    svtyper_tool = 'svtyper'
    tool = 'lumpy'
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + lumpy_version
    pipe.reference_fa = info.reference_fa
    #  =================
    #  Run Y with chroms
    #  =================
    info.old_chroms = list(info.chroms)
    info.chroms = list(info.chroms) + [info.y]
    if info.library == 'WGS':
        info.run_info = Parallel_run(info, tool=tool,
                                     tool_v=tool_v,
                                     step_name='lumpy_wgs',
                                     type='')
        info.run_info.other_vcfs_to_merge[0] = {} # unfiltered variants
        final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
        pipe.lumpy_dir = [tmp_out_prefix + '/output']
        #  =================
        #  svtyper lumpy
        #  =================
        pipe.lumpy_vcf_filtered = [final_dir + '/' + pair_name + '.' + tool + '.v' + lumpy_version + '.filtered.vcf']
        pipe.lumpy_filter = parent_dir + '/callers/lumpy/svtyper_split.py'
        pipe.typed_lumpy_vcfs = []
        pipe.filtered_vcf_out_file_prefix = pipe.lumpy_dir[0] + '/' + pair_name + '.lumpy.v' + lumpy_version + '.filtered'
        pipe.vcf_out_file_prefix = pipe.lumpy_dir[0] + '/' + pair_name + '.lumpy.v' + lumpy_version + '.filtered.typed'
        for chrom in info.chroms:
            step_names = ['svtyper']
            pipe.lumpy_chrom_vcf = [pipe.filtered_vcf_out_file_prefix + '.' + str(chrom) + '.vcf']
            pipe.typed_lumpy_chrom_vcf = [pipe.vcf_out_file_prefix + '.' + str(chrom) + '.vcf']
            pipe.typed_lumpy_vcfs.append(pipe.typed_lumpy_chrom_vcf[0])
            pipe.header_blank_vcf = parent_dir + '/util/header_blank_vcf.py'
            step_names.append('header_blank_vcf')
            pipe.remove_bad_ref_meta = parent_dir + '/util/remove_bad_ref_meta.py'
            pipe.remove_bad_ref_meta_vcf = list(pipe.typed_lumpy_chrom_vcf)
            step_names.append('remove_bad_ref_meta')
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              shell_id=chrom,
                                              info=info)
            pipe.remove_contig = parent_dir + '/util/remove_contig.py'
            pipe.remove_chrom_vcf = list(pipe.typed_lumpy_chrom_vcf)
            step_names = ['remove_contig']
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              shell_id=chrom,
                                              new_script_file=False,
                                              info=info)
        info.run_info.other_vcfs_to_merge[0][pair_name] = {}
        info.run_info.other_vcfs_to_merge[0][pair_name]['suffix'] = svtyper_tool + '.v' + svtyper_version
        info.run_info.other_vcfs_to_merge[0][pair_name]['files'] = list(pipe.typed_lumpy_vcfs)
    info.chroms = list(info.old_chroms)
    return pipeline_steps, len(info.pair_names)


def lumpy_post(info, pipeline_steps, sample):
    '''
        Make array jobs for lumpy sort, merge and reorder
        the svtyper steps run per chromosome.
    '''
    #  ========================================
    #  Create Caller pipeline object for
    #  each sample
    #  ========================================
    pair_name = sample
    alignment_step_names = ['lumpy_wgs']
    if info.library == 'WGS':
        pipeline_steps = info.run_info.caller_post(pipeline_steps,
                                                   alignment_step_names=alignment_step_names,
                                                   pair_name=pair_name,
                                                   additional_alignment_step_names=['svtyper'])
    return pipeline_steps, len(info.pair_names)


def svtyper_filter(info, pipeline_steps, sample):
    '''
        Make array jobs for to filter SVTyper results.
    '''
    pipe.cores = str(info.cores)
    #  ========================================
    #  Create Caller pipeline object for
    #  each sample
    #  ========================================
    pair_name = sample
    if info.library == 'WGS':
        lumpy_version = info.get_software_version('lumpy_wgs')
        svtyper_version = info.get_software_version('svtyper')
        svtyper_tool = 'svtyper'
        tool = 'lumpy'
        if info.port:
            tool_v = tool
        else:
            tool_v = tool + '_' + lumpy_version
        pipe.reference_fa = info.reference_fa
        step_names = ['svtyper_filter']
        pipe.svtyper_filter = parent_dir + '/callers/lumpy/svtyper_filter.py'
        final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v
        pipe.typed_lumpy_vcf = [final_dir + '/' + pair_name + '.' + tool + '.v' + lumpy_version + '.' + svtyper_tool + '.v' + svtyper_version + '.vcf']
        pipe.typed_filtered_lumpy_vcf = [pipe.lumpy_dir[0] + '/' + pair_name + '.lumpy.v' + lumpy_version + '.' + svtyper_tool + '.v' + svtyper_version + '.filtered.vcf']
        pipe.tumor = info.pair_info[pair_name].tumor
        pipe.normal = info.pair_info[pair_name].normal
        step_names.append('index_vcf_gatk')
        pipe.vcf = list(pipe.typed_filtered_lumpy_vcf)
        pipe.vcf_index = [pipe.lumpy_dir[0] + '/' + pair_name + '.lumpy.v' + lumpy_version + '.' + svtyper_tool + '.v' + svtyper_version + '.filtered.vcf.idx']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
        pipe.typed_filtered_lumpy_vcf_final = [final_dir + '/' + pair_name + '.' + tool + '.v' + lumpy_version + '.' + svtyper_tool + '.v' + svtyper_version + '.filtered.vcf']
        pipeline_steps = add_command(in_vcf=list(pipe.typed_filtered_lumpy_vcf),
                                     out_vcf=list(pipe.typed_filtered_lumpy_vcf_final),
                                     pipeline_steps=pipeline_steps,
                                     step_names=['svtyper_filter'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     json_id='svtyper_filter',
                                     tool=tool_v,)
    return pipeline_steps, len(info.pair_names)


def lancet(info, pipeline_steps, sample, filenames=False):
    '''
        Make array jobs for lancet.
        Default lancet padding is 300 so no need to add 300 here
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    if info.pipe_name == 'lancet_wgs':
        step = 'lancet_wgs'
    else:
        step = 'lancet_exome'
    lancet_version = info.get_software_version(step)
    tool = 'lancet'
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + lancet_version
    pipe.reference_fa = info.reference_fa
    info.run_info = Parallel_run(info, tool=tool,
                                 tool_v=tool_v,
                                 step_name=step,
                                 type='')
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
    pipe.lancet_dir = [tmp_out_prefix + '/output']
    pipe.lancet_exome_vcfs = []
    for chrom in info.chroms:
        step_names = [step]
        pipe.region = chrom
        pipe.lancet_chr_dir = [pipe.lancet_dir[0] + '/' + str(chrom) + '/']
        pipe.chrom_bed = [info.interval_list_templates[info.reference][info.interval_list]['bed_split_prefix'] + str(chrom) + '.bed']
        pipe.lancet_chrom_vcf = [pipe.lancet_dir[0] + '/' + str(chrom) + '/' + pair_name + '_' + str(chrom) + '.' + tool + '.v' + lancet_version + '.vcf']
        pipe.lancet_exome_vcfs.append(pipe.lancet_chrom_vcf[0])
        if not filenames:
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              shell_id=chrom,
                                              info=info)
    info.run_info.vcfs_to_merge[pair_name] = list(pipe.lancet_exome_vcfs)
    return pipeline_steps, len(info.pair_names)


def lancet_post(info, pipeline_steps, sample):
    '''
        Make array jobs for lancet sort, merge and reorder.
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    if not 'run_info' in info.__dict__ \
            or not pair_name in info.run_info.vcfs_to_merge \
            or not pair_name in info.run_info.other_vcfs_to_merge:
        tmp_pipeline_steps, pair_len = lancet(info, pipeline_steps, pair_name, filenames=True)
    if info.pipe_name == 'lancet_post_wgs':
        step = 'lancet_wgs'
    else:
        step = 'lancet_exome'
    #  ========================================
    #  Create Caller pipeline object for
    #  each sample
    #  ========================================
    alignment_step_names = [step]
    pipeline_steps = info.run_info.caller_post(pipeline_steps,
                                               alignment_step_names=alignment_step_names,
                                               pair_name=pair_name)
    return pipeline_steps, len(info.pair_names)


def svaba(info, pipeline_steps, sample):
    '''
        Make array jobs for svaba.
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    svaba_version = info.get_software_version('svaba_wgs')
    tool = 'svaba'
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + svaba_version
    pipe.reference_fa = info.reference_fa
    pipe.svaba_bed = [info.interval_list_templates[info.reference][info.interval_list]['bed']] # this sets padding to 0 (orginally it was set to 50)
    pipe.dbsnp = [info.genome_templates[info.reference]['svaba_dbsnp']]
    pipe.pair_name = pair_name
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    step_names = ['svaba_wgs']
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
    pipe.svaba_dir = [tmp_out_prefix + '/output']
    pipe.svaba_gz = [pipe.svaba_dir[0] + '/' + pair_name + '.svaba.somatic.sv.vcf.gz']
    pipe.svaba_indel_gz = [pipe.svaba_dir[0] + '/' + pair_name + '.svaba.somatic.indel.vcf.gz']
    step_names += ['svaba_exome']
    #  =================
    #  Internal output
    #  files to save
    #  =================
    pipe.svaba_internal_input = [pipe.svaba_dir[0] + '/' + pair_name + '.alignments.txt.gz',
                                 pipe.svaba_dir[0] + '/' + pair_name + '.bps.txt.gz',
                                 pipe.svaba_dir[0] + '/' + pair_name + '.contigs.bam',
                                 pipe.svaba_dir[0] + '/' + pair_name + '.discordant.txt.gz',
                                 pipe.svaba_dir[0] + '/' + pair_name + '.log',
                                 pipe.svaba_dir[0] + '/' + pair_name + '.svaba.germline.indel.vcf.gz',
                                 pipe.svaba_dir[0] + '/' + pair_name + '.svaba.germline.sv.vcf.gz',
                                 pipe.svaba_dir[0] + '/' + pair_name + '.svaba.unfiltered.germline.indel.vcf.gz',
                                 pipe.svaba_dir[0] + '/' + pair_name + '.svaba.unfiltered.germline.sv.vcf.gz',
                                 pipe.svaba_dir[0] + '/' + pair_name + '.svaba.unfiltered.somatic.indel.vcf.gz',
                                 pipe.svaba_dir[0] + '/' + pair_name + '.svaba.unfiltered.somatic.sv.vcf.gz']
    if info.library == 'Exome':
        pipe.svaba_internal_input += [pipe.svaba_dir[0] + '/' + pair_name + '.svaba.somatic.sv.vcf.gz']
    pipe.mv_files = list(pipe.svaba_internal_input)
    pipe.mv_files_list = ' '.join(pipe.mv_files)
    out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/' + pair_name
    pipe.mv_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/']
    pipe.svaba_internal_output = [out_prefix + '.alignments.txt.gz',
                                  out_prefix + '.bps.txt.gz',
                                  out_prefix + '.contigs.bam',
                                  out_prefix + '.discordant.txt.gz',
                                  out_prefix + '.log',
                                  out_prefix + '.svaba.germline.indel.vcf.gz',
                                  out_prefix + '.svaba.germline.sv.vcf.gz',
                                  out_prefix + '.svaba.unfiltered.germline.indel.vcf.gz',
                                  out_prefix + '.svaba.unfiltered.germline.sv.vcf.gz',
                                  out_prefix + '.svaba.unfiltered.somatic.indel.vcf.gz',
                                  out_prefix + '.svaba.unfiltered.somatic.sv.vcf.gz',]
    if info.library == 'Exome':
        pipe.svaba_internal_output += [out_prefix + '.svaba.somatic.sv.vcf.gz']
    pipe.moved_files = list(pipe.svaba_internal_output)
    step_names += ['mv']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/' + pair_name
    final_vcf = out_prefix + '.' + 'sv' + '.' + tool + '.v' + svaba_version + '.vcf'
    final_indel_vcf = out_prefix + '.' + 'indel' + '.' + tool + '.v' + svaba_version + '.vcf'
    pipeline_steps = add_command(in_vcf=list(pipe.svaba_gz),
                                 out_vcf=[final_vcf],
                                 pipeline_steps=pipeline_steps,
                                 step_names=['svaba_wgs'],
                                 pair_info=info.pair_info[pair_name],
                                 info=info,
                                 tool=tool_v)
    pipeline_steps = add_command(in_vcf=list(pipe.svaba_indel_gz),
                                 out_vcf=[final_indel_vcf],
                                 pipeline_steps=pipeline_steps,
                                 step_names=['svaba_wgs', 'svaba_exome'],
                                 pair_info=info.pair_info[pair_name],
                                 info=info,
                                 tool=tool_v)
    return pipeline_steps, len(info.pair_names)


def manta(info, pipeline_steps, sample):
    '''
        Make array jobs for manta.
    '''
    pipe.cores = str(info.cores)
    pipe.h_vmem = str(info.h_vmem)
    pair_name = sample
    manta_version = info.get_software_version('manta_wgs')
    tool = 'manta'
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + manta_version
    pipe.reference_fa = info.reference_fa
    pipe.int_h_vmem = info.h_vmem.replace('G', '')
    pipe.mv_temp = info.parent_dir + '/callers/strelka2/mv_temp.py'
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    step_names = ['manta_wgs']
    pipe.manta_dir = [tmp_out_prefix + '/output']
    pipe.manta_gz = [pipe.manta_dir[0] + '/results/variants/somaticSV.vcf.gz']
    pipe.call_regions = info.add_to_pipe('call_regions')
    pipe.runWorkflow = [pipe.manta_dir[0] + '/runWorkflow.py']
    pipe.final_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + tool_v]
    pipe.variants_dir = [pipe.manta_dir[0] + '/results/variants']
    pipe.stats_dir = [pipe.manta_dir[0] + '/results/stats']
    
    pipe.candidateSmallIndels = [pipe.manta_dir[0] + '/results/variants/candidateSmallIndels.vcf.gz']
    pipe.candidateSmallIndels_index = [pipe.manta_dir[0] + '/results/variants/candidateSmallIndels.vcf.gz.tbi']
    pipe.candidateSV = [pipe.manta_dir[0] + '/results/variants/candidateSV.vcf.gz']
    pipe.candidateSmallIndels = [pipe.manta_dir[0] + '/results/variants/candidateSmallIndels.vcf.gz']
    pipe.candidateSV_index = [pipe.manta_dir[0] + '/results/variants/candidateSV.vcf.gz.tbi']
    pipe.diploidSV = [pipe.manta_dir[0] + '/results/variants/diploidSV.vcf.gz']
    pipe.diploidSV_index = [pipe.manta_dir[0] + '/results/variants/diploidSV.vcf.gz.tbi']
    pipe.candidateSV = [pipe.manta_dir[0] + '/results/variants/somaticSV.vcf.gz']
    pipe.candidateSV_index = [pipe.manta_dir[0] + '/results/variants/somaticSV.vcf.gz.tbi']

    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    out_prefix = pipe.final_dir[0] + '/' + pair_name
    indel_final_vcf = out_prefix + '.' + tool + '.v' + manta_version + '.vcf'
    pipeline_steps = add_command(in_vcf=list(pipe.manta_gz),
                                 out_vcf=[indel_final_vcf],
                                 pipeline_steps=pipeline_steps,
                                 step_names=['manta_wgs'],
                                 pair_info=info.pair_info[pair_name],
                                 info=info,
                                 tool=tool_v)
    #  =================
    #  Filer Manta
    #  =================
    step_names = ['filter_nonpass']
    final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v
    pipe.vcf = [final_dir + '/' + pair_name + '.' + tool + '.v' + manta_version + '.vcf']
    pipe.out_vcf = [final_dir + '/' + pair_name + '.' + tool + '.v' + manta_version + '.filtered.vcf']
    #  =====================
    #  reorder vcf
    #  =====================
    step_names.append('reorder_vcf_columns')
    pipe.reorder_vcf = info.parent_dir + '/util/reorder_vcf.py'
    pipe.raw_snv_vcf = list(pipe.out_vcf)
    pipe.unfiltered_snv_vcf = list(pipe.out_vcf)
    pipe.normal = info.pair_info[pair_name].normal
    pipe.tumor = info.pair_info[pair_name].tumor
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      new_script_file=False,
                                      info=info)

    return pipeline_steps, len(info.pair_names)


def haplotypecaller(info, pipeline_steps, sample):
    '''
        Make array jobs for haplotypecaller.
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    haplotypecaller_version = info.get_software_version('haplotypecaller_wgs')
    tool = 'haplotypecaller'
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + haplotypecaller_version
    pipe.reference_fa = info.reference_fa
    pipe.interval_list = [info.interval_list_file]
    pipe.padding = info.padding
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    #  =================
    #  WGS step
    #  =================
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
    pipe.temp_dir = [tmp_out_prefix]
    step_names = ['haplotypecaller_wgs']
    #  =================
    #  WGS step
    #  =================
    step_names += ['haplotypecaller_exome']
    pipe.haplotypecaller_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/output']
    pipe.haplotypecaller_vcf = [pipe.haplotypecaller_dir[0] + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.vcf']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/' + pair_name
    germ_final_vcf = out_prefix  + '.' + tool + '.v' + haplotypecaller_version + '.vcf'
    pipeline_steps = add_command(in_vcf=list(pipe.haplotypecaller_vcf),
                                 out_vcf=[germ_final_vcf],
                                 pipeline_steps=pipeline_steps,
                                 step_names=['haplotypecaller_wgs',
                                             'haplotypecaller_exome'],
                                 pair_info=info.pair_info[pair_name],
                                 info=info,
                                 tool=tool_v)
    return pipeline_steps, len(info.pair_names)


def mantis(info, pipeline_steps, sample):
    '''
        Make array jobs for mantis.
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    mantis_version = info.get_software_version('mantis_wgs')
    tool = 'mantis'
    pipe.normal = info.pair_info[pair_name].normal
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + mantis_version
    pipe.reference_fa = info.reference_fa
    pipe.interval_list = [info.interval_list_file]
    pipe.mantis_bed = info.add_to_pipe('mantis_bed')
    if not pipe.mantis_bed[0] == "":
        step_names = []
        tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
        mantis_dir = tmp_out_prefix + '/output'
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        pipe.tumor_final_bai = [info.pair_info[pair_name].tumor_final_bam[0] + '.bai']
        pipe.normal_final_bai = [info.pair_info[pair_name].normal_final_bam[0] + '.bai']
        if not info.testing:
            if not os.path.isfile(pipe.tumor_final_bai[0]):
                if os.path.islink(pipe.tumor_final_bai[0]):
                    os.unlink(pipe.tumor_final_bai[0])
                os.symlink(re.sub(r'.bam$', '.bai', pipe.tumor_final_bam[0]),
                           pipe.tumor_final_bai[0])
            if not os.path.isfile(pipe.normal_final_bai[0]):
                if os.path.islink(pipe.normal_final_bai[0]):
                    os.unlink(pipe.normal_final_bai[0])
                os.symlink(re.sub(r'.bam$', '.bai', pipe.normal_final_bam[0]),
                           pipe.normal_final_bai[0])
        #  =================
        #  combine interval list and bed file
        #  =================
        step_names += ['bedtools_intersect']
        if info.library == 'Exome':
            pipe.interval_list_bed = [info.interval_list_templates[info.reference][info.interval_list]['bed']]
        elif info.library == 'WGS':
            interval_list_name = info.interval_list_templates[info.reference]['default_interval_list']['name']
            pipe.interval_list_bed = [info.interval_list_templates[info.reference][interval_list_name]['bed']]
        pipe.mantis_bed_by_interval_list = [mantis_dir + '/' + os.path.basename(pipe.interval_list_bed[0].replace('.bed', '')) + '_by_' + os.path.basename(pipe.mantis_bed[0]) + '.bed']
        #  =================
        #  Mantis Exome
        #  =================
        step_names += ['mantis_exome']
        pipe.temp_dir = [mantis_dir]
        out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/' + pair_name
        if info.library == 'Exome':
            pipe.mantis_exome_txt = [out_prefix + '.' + tool + '.v' + mantis_version + '.WXS.txt']
            pipe.mantis_wxs_status = [out_prefix + '.' + tool + '.v' + mantis_version + '.WXS.txt.status']
            pipe.mantis_wxs_kmer_counts_filtered = [out_prefix + '.' + tool + '.v' + mantis_version + '.WXS.kmer_counts_filtered.txt']
            pipe.mantis_wxs_kmer_counts = [out_prefix + '.' + tool + '.v' + mantis_version + '.WXS.kmer_counts.txt']
            pipe.mantis_wxs_kmer_counts_final = [mantis_dir + '/' + pair_name + '.' + tool + '.v' + mantis_version + '.WXS.kmer_counts.txt']
            pipe.mantis_status_final = [out_prefix + '.' + tool + '.v' + mantis_version + '.WXS.status.final.tsv']
        #  =================
        #  Mantis WGS
        #  =================
        if info.library == 'WGS':
            pipe.mantis_exome_txt = [out_prefix + '.' + tool + '.v' + mantis_version + '.WGS-targeted.txt']
            pipe.mantis_wxs_status = [out_prefix + '.' + tool + '.v' + mantis_version + '.WGS-targeted.txt.status']
            pipe.mantis_wxs_kmer_counts_filtered = [out_prefix + '.' + tool + '.v' + mantis_version + '.WGS-targeted.kmer_counts_filtered.txt']
            pipe.mantis_wxs_kmer_counts = [out_prefix + '.' + tool + '.v' + mantis_version + '.WGS-targeted.kmer_counts.txt']
            pipe.mantis_wxs_kmer_counts_final = [mantis_dir + '/' + pair_name + '.' + tool + '.v' + mantis_version + '.WGS-targeted.kmer_counts.txt']
            pipe.mantis_status_final = [out_prefix + '.' + tool + '.v' + mantis_version + '.WGS-targeted.status.final.tsv']
        #  =================
        #  Fix threshold
        #  =================
        step_names.append('mantis_rethreshold')
        pipe.reset_mantis = info.parent_dir + '/postprocess/reset_mantis.py'
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
    return pipeline_steps, len(info.pair_names)


def mutect2(info, pipeline_steps, sample, filenames=False):
    '''
        Make array jobs for mutect2.
        Mutect2 have padding flag so no need to add padding here
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    pipe.reference_fa = info.reference_fa
    pipe.interval_list = [info.interval_list_file]
    pipe.padding = info.padding
    if info.library == 'WGS':
        mutect2_version = info.get_software_version('mutect2_wgs')
    elif info.library == 'Exome':
        mutect2_version = info.get_software_version('mutect2_exome')
    tool = 'mutect2'
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + mutect2_version
    if info.library == 'WGS':
        info.run_info = Parallel_run(info, tool=tool,
                                     tool_v=tool_v,
                                     step_name='mutect2_wgs',
                                     type='')
    elif info.library == 'Exome':
        info.run_info = Parallel_run(info, tool=tool,
                                     tool_v=tool_v,
                                     step_name='mutect2_exome',
                                     type='')
    pipe.mutect2_version = mutect2_version
    info.run_info.other_vcfs_to_merge[1] = {} # unfiltered variants
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
    pipe.temp_dir = [tmp_out_prefix]
    pipe.tumor = info.pair_info[pair_name].tumor
    pipe.normal = info.pair_info[pair_name].normal
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    pipe.mutect2_dir = [tmp_out_prefix + '/output']
    mutect2_vcfs = []
    mutect2_vcfs_unfiltered = []
    for chrom in info.chroms:
        pipe.chrom = chrom
        #  ========================================
        #  Run Mutect2 WGS
        #  ========================================
        step_names = ['mutect2_wgs']
        pipe.mutect2_chrom_raw_vcf = [pipe.mutect2_dir[0] + '/' + str(chrom) + '/' + pair_name + '_' + str(chrom) + '.' + tool +  '.v' + mutect2_version + '.raw.vcf']
        pipe.mutect2_chrom_raw_vcf_stats = [pipe.mutect2_dir[0] + '/' + str(chrom) + '/' + pair_name + '_' + str(chrom) + '.' + tool +  '.v' + mutect2_version + '.raw.vcf.stats']
        #  ========================================
        #  Run Mutect2 exome
        #  ========================================
        step_names += ['mutect2_exome']
        pipe.chrom_bed = [info.interval_list_templates[info.reference][info.interval_list]['bed_split_prefix'] + str(chrom) + '.bed']
        #  ========================================
        #  Filter Mutect2
        #  ========================================
        step_names += ['mutect2_filter']
        pipe.mutect2_chrom_vcf = [pipe.mutect2_dir[0] + '/' + str(chrom) + '/' + pair_name + '_' + str(chrom) + '.' + tool +  '.v' + mutect2_version + '.vcf']
        mutect2_vcfs.append(pipe.mutect2_chrom_vcf[0])
        mutect2_vcfs_unfiltered.append(pipe.mutect2_chrom_raw_vcf[0])
        if not filenames:
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              shell_id=chrom,
                                              info=info)
    info.run_info.vcfs_to_merge[pair_name] = list(mutect2_vcfs)
    info.run_info.other_vcfs_to_merge[1][pair_name] = {}
    info.run_info.other_vcfs_to_merge[1][pair_name]['suffix'] = 'unfiltered'
    info.run_info.other_vcfs_to_merge[1][pair_name]['files'] = list(mutect2_vcfs_unfiltered)
    return pipeline_steps, len(info.pair_names)


def mutect2_post(info, pipeline_steps, sample):
    '''
        Make array jobs for lancet sort, merge and reorder.
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    if not 'run_info' in info.__dict__ \
            or not pair_name in info.run_info.vcfs_to_merge \
            or not pair_name in info.run_info.other_vcfs_to_merge:
        tmp_pipeline_steps, pair_len = mutect2(info, pipeline_steps, pair_name, filenames=True)
    #  ========================================
    #  Create Caller pipeline object for
    #  each sample
    #  ========================================
    if info.library == 'WGS':
        alignment_step_names = ['mutect2_wgs']
    elif info.library == 'Exome':
        alignment_step_names = ['mutect2_exome']
    pipeline_steps = info.run_info.caller_post(pipeline_steps,
                                               alignment_step_names=alignment_step_names,
                                               pair_name=pair_name,
                                               additional_alignment_step_names=['mutect2_filter'])
    return pipeline_steps, len(info.pair_names)


def strelka2(info, pipeline_steps, sample):
    ''' 
        Make array jobs for strelka2.
        Requires .bam.bai name.
        One array job runs each step (or chain of steps) for all samples.
        - Create the variables for the input and output files
        - Run pipe.make_chain for one or more commands
        that must run in order
        - return the list of pipeline step objects
        NOTE: need to add these to indel and snv vcfs
        sed -i "1a##calling_variants_date=$TODAYS_DATE" ${TARGET_DIR}/${SAMPLE_NAME}.snv.strelka.v${STRELKA_VERSION}.vcf
        sed -i "1a##calling_variants_command=${THIS_SCRIPT} $COMMAND_LINE" ${TARGET_DIR}/${SAMPLE_NAME}.snv.strelka.v${STRELKA_VERSION}.vcf

    '''
    pair_name = sample
    pipe.cores = str(info.cores)
    #  ========================================
    #  Create Caller pipeline object for
    #  each sample
    #  ========================================
    strelka2_version = info.get_software_version('strelka2')
    tool = 'strelka2'
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + strelka2_version

    manta_version = info.get_software_version('manta_wgs')
    if info.port:
        tool_v_manta = 'manta'
    else:
        tool_v_manta = 'manta' + '_' + manta_version
    pipe.mv_temp = info.parent_dir + '/callers/strelka2/mv_temp.py'
    pipe.reference_fa = info.reference_fa
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    step_names = []
    #  =================
    #  strelka2
    #  =================
    step_name = 'strelka2'
    pipe.call_regions = info.add_to_pipe('call_regions')
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
    pipe.strelka_dir = [tmp_out_prefix + '/output']
    tmp_out_prefix_manta = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v_manta + '/tmp'
    pipe.manta_dir = [tmp_out_prefix_manta + '/output']
    pipe.int_h_vmem = info.h_vmem.replace('G', '')
    pipe.runWorkflow = [pipe.strelka_dir[0] + '/runWorkflow.py']
    pipe.strelka_gz_snv = [pipe.strelka_dir[0] + '/results/variants/somatic.snvs.vcf.gz']
    pipe.strelka_gz_indel = [pipe.strelka_dir[0]  + '/results/variants/somatic.indels.vcf.gz']
    pipe.candidateSmallIndels = [pipe.manta_dir[0] + '/results/variants/candidateSmallIndels.vcf.gz']
    step_names.append(step_name)
    step_name = 'strelka2_exome'
    step_names.append(step_name)
    #  =====================
    #  snv select variant
    #  =====================
    step_name = 'select_variants'
    pipe.padding = info.padding
    pipe.interval_list = [info.interval_list_file]
    out_prefix = pipe.strelka_dir[0] + '/' + pair_name
    pipe.vcf = list(pipe.strelka_gz_snv)
    snv_out_vcf = out_prefix + '.snv.strelka2.v' + strelka2_version + '.vcf'
    pipe.out_vcf = [snv_out_vcf]
    step_names.append(step_name)
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    #  =====================
    #  indel select variant
    #  =====================
    step_name = 'select_variants'
    pipe.strelka_dir[0]
    indel_out_vcf = out_prefix + '.indel.strelka2.v' + strelka2_version + '.vcf'
    pipe.vcf = list(pipe.strelka_gz_indel)
    pipe.out_vcf = [indel_out_vcf]
    step_names = [step_name]
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      new_script_file=False,
                                      info=info)
    #  =====================
    #  add vcf command indel
    #  =====================
    if info.library == 'WGS':
        # no select variant step needed for WGS strelka
        indel_out_vcf = pipe.strelka_gz_indel[0]
        snv_out_vcf = pipe.strelka_gz_snv[0]
    out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/' + pair_name
    snv_final_vcf = out_prefix + '.snv.strelka2.v' + strelka2_version + '.vcf'
    pipeline_steps = add_command(in_vcf=[snv_out_vcf],
                                 out_vcf=[snv_final_vcf],
                                 pipeline_steps=pipeline_steps,
                                 step_names=['strelka2_exome', 'strelka2', 'select_variants'],
                                 pair_info=info.pair_info[pair_name],
                                 info=info,
                                 tool=tool_v)
    indel_final_vcf = out_prefix + '.indel.strelka2.v' + strelka2_version + '.vcf'
    pipeline_steps = add_command(in_vcf=[indel_out_vcf],
                                 out_vcf=[indel_final_vcf],
                                 pipeline_steps=pipeline_steps,
                                 step_names=['strelka2_exome', 'strelka2', 'select_variants'],
                                 pair_info=info.pair_info[pair_name],
                                 info=info,
                                 tool=tool_v)
    return pipeline_steps, len(info.pair_names)


def reformat_multiple_metrics(multiple_metrics_out,
                              start_text, value_column):
    '''
        MultipleMetrics files. Only grabs lines describing
        value in the given column.
    '''
    read = False
    reformatted = False
    for line in multiple_metrics_out:
        if line != '\n':
            toks = line.rstrip().split('\t')
            if read:
                metrics_dict = dict(zip(headers, toks))
                reformatted = metrics_dict[value_column]
                read = False
            if toks[0] == start_text: # start reading in correct section of STDOUT
                read = True
                headers = toks
    return reformatted


def read_file(file):
    '''
        Read in file and output a list of lines.
        '''
    buffer = []
    with open(file) as content:
        for line in content:
            buffer.append(line)
    return(buffer)


def get_insert_size(insert_size_file, info):
    '''
     Get MultipleMetrics.insert_size_metrics
    '''
    reformatted = False
    if not os.path.isfile(insert_size_file):
        insert_size_file_list = info.resolve_input_path([insert_size_file])
#        print('insert_size_file_list', insert_size_file_list)
        if insert_size_file_list:
            insert_size_file = insert_size_file_list[0]
        else:
            log.error('could not find insert_size_file : ' + insert_size_file)
            sys.exit(1)
    insert_size_out = read_file(insert_size_file)
    median_insert_size = reformat_multiple_metrics(insert_size_out,
                                                 'MEDIAN_INSERT_SIZE',
                                                 value_column='MEDIAN_INSERT_SIZE')
    if median_insert_size:
        return median_insert_size
    return False


def write_bicseq2_config(info, tumor, normal,
                         tmp_out_prefix):
    '''
        Write out a config file for a Bicseq2 run.
    '''
    if not os.path.isdir(tmp_out_prefix):
        os.makedirs(tmp_out_prefix, 0770)
    length_key = False
    for read_length in info.genome_templates[info.reference]['uniq_coord']:
        if np.isclose(int(info.read_length), int(read_length), atol=5):
            length_key = read_length
    if length_key:
        uniq_coord_dir = info.genome_templates[info.reference]['uniq_coord'][length_key]
    else:
        log.error('uniq_coord dir does not exist for read length ' + info.read_length)
    reference_fa_prefix = re.sub(r'.fa.*', '', os.path.basename(info.reference_fa[0]))
    pipe.chrom_fastas = []
    pipe.uniq_coords = []
    pipe.temp_tumor_seqs = []
    pipe.temp_normal_seqs = []
    tumor_configs = []
    normal_configs = []
    tumor_norms = []
    normal_norms = []
    header = ['chrom_name', 'fa_file', 'mappability', 'readPosFile', 'bin_file_normalized']
    tumor_configs.append(header)
    normal_configs.append(header)
    for chrom in info.chroms:
        chrom_fasta_dir = info.genome_templates[info.reference]['chrom_fasta_dir']
        chrom_fasta = chrom_fasta_dir + '/' + reference_fa_prefix + '_' + chrom + '.fasta'
        pipe.chrom_fastas.append(chrom_fasta)
        pipe.temp_tumor_prefix = tmp_out_prefix + '/' + tumor + '/' + tumor + '_'
        pipe.temp_normal_prefix = tmp_out_prefix + '/' + normal + '/' + normal + '_'
        pipe.temp_tumor_seq = [pipe.temp_tumor_prefix + chrom + '.seq']
        pipe.temp_normal_seq = [pipe.temp_normal_prefix + chrom + '.seq']
        pipe.temp_tumor_seqs.append(pipe.temp_tumor_seq[0])
        pipe.temp_normal_seqs.append(pipe.temp_normal_seq[0])
        pipe.temp_tumor_norm = [pipe.temp_tumor_prefix + chrom + '.norm.bin.txt']
        tumor_norms.append(pipe.temp_tumor_norm[0])
        pipe.temp_normal_norm = [pipe.temp_normal_prefix + chrom + '.norm.bin.txt']
        normal_norms.append(pipe.temp_normal_norm[0])
        uniq_coord = uniq_coord_dir + '/' + chrom + '.uniq.txt'
        pipe.uniq_coords.append(uniq_coord)
        tumor_configs.append([chrom,
                         chrom_fasta,
                         uniq_coord,
                         pipe.temp_tumor_seq[0],
                         pipe.temp_tumor_norm[0]])
        normal_configs.append([chrom,
                          chrom_fasta,
                          uniq_coord,
                          pipe.temp_normal_seq[0],
                          pipe.temp_normal_norm[0]])
    return tumor_configs, normal_configs, uniq_coord_dir, tumor_norms, normal_norms


def write_bicseq2_seg_config(info, tumor, normal,
                             tmp_out_prefix, uniq_coord_dir):
    '''
        Write out a segmentation config file for a Bicseq2 run.
    '''
    configs = []
    header = ['chr', 'case', 'control']
    configs.append(header)
    pipe.uniq_coords = []
    for chrom in info.chroms:
        temp_tumor_prefix = tmp_out_prefix + '/' + tumor + '/' + tumor + '_'
        temp_normal_prefix = tmp_out_prefix + '/' + normal + '/' + normal + '_'
        temp_tumor_norm = [temp_tumor_prefix +  chrom + '.norm.bin.txt']
        temp_normal_norm = [temp_normal_prefix + chrom + '.norm.bin.txt']
        uniq_coord = uniq_coord_dir + '/' + chrom + '.uniq.txt'
        pipe.uniq_coords.append(uniq_coord)
        configs.append([chrom,
                        temp_tumor_norm[0],
                        temp_normal_norm[0]])
    return configs
        

def write_file(dev, lines, sep='\t'):
    '''
        Write file from a list of lists. Each sublist will 
        be separated on one line.
    '''
    for line in lines:
        dev.write((sep).join(line) + '\n')
    return True


def bicseq2(info, pipeline_steps, sample):
    '''
        Make array jobs for bicseq2. Run for
        chr 1-22, X and Y
    '''
    pipe.cores = str(info.cores)
    pair_name = sample
    pipe.reference_fa = info.reference_fa
    pipe.interval_list = [info.interval_list_file]
    pipe.read_length = str(info.read_length)
    pipe.padding = info.padding
    bicseq2_version = info.get_software_version('bicseq2_wgs')
    tool = 'bicseq2'
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + bicseq2_version
    info.old_chroms = list(info.chroms)
    info.chroms = list(info.chroms) + [info.y]
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
    pipe.temp_dir = [tmp_out_prefix]
    pipe.tumor = info.pair_info[pair_name].tumor
    pipe.normal = info.pair_info[pair_name].normal
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    info.read_length = info.observe_read_length_bam(pipe.normal_final_bam[0])
    pipe.bicseq2_dir = [tmp_out_prefix + '/output']
    MultipleMetrics_base = info.pair_info[pair_name].tumor_dir_in[0] + '/qc/' + pipe.tumor + '.MultipleMetrics'
    tumor_insert_size_metrics = [MultipleMetrics_base + '.insert_size_metrics']
    MultipleMetrics_base = info.pair_info[pair_name].normal_dir_in[0] + '/qc/' + pipe.normal + '.MultipleMetrics'
    normal_insert_size_metrics = [MultipleMetrics_base + '.insert_size_metrics']
    #  ========================
    #  Config files
    #  ========================
    tumor_config_file = [tmp_out_prefix +  '/' + pipe.tumor + 'bicseq2.config']
    normal_config_file = [tmp_out_prefix +  '/' + pipe.normal + 'bicseq2.config']
    tumor_configs, normal_configs, uniq_coord_dir, tumor_norms, normal_norms = write_bicseq2_config(info,
                                                                         pipe.tumor,
                                                                         pipe.normal,
                                                                         tmp_out_prefix)
    with open(tumor_config_file[0], 'w') as tumor_dev:
        write_file(tumor_dev,
                   tumor_configs,
                   sep='\t')
    with open(normal_config_file[0], 'w') as normal_dev:
        write_file(normal_dev,
                   normal_configs,
                   sep='\t')
    configs = write_bicseq2_seg_config(info, pipe.tumor,
                                       pipe.normal,
                                       tmp_out_prefix,
                                       uniq_coord_dir)
    pipe.seg_config_file = [tmp_out_prefix +  '/' + pair_name + 'bicseq2.seg.config']
    with open(pipe.seg_config_file[0], 'w') as dev:
        write_file(dev,
                   configs,
                   sep='\t')
    #  ========================
    #  get unique reads
    #  ========================
    step_names = ['uniq_reads']
    #  ========================
    #  Normalize Tumor
    #  ========================
    pipe.GCvsRD = [tmp_out_prefix + '/' + pipe.tumor + '.GCvsRD.pdf']
    pipe.sample_temp_dir = [tmp_out_prefix + '/' + pipe.tumor + '/']
    pipe.params = [pipe.sample_temp_dir[0] + '/' + pipe.tumor + '.params.out']
    pipe.config_file = tumor_config_file
    pipe.median_insert_size = get_insert_size(tumor_insert_size_metrics[0], info)
    pipe.temp_norm = list(tumor_norms)
    step_names.append('bicseq2_norm')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      new_script_file=True,
                                      info=info)
    #  ========================
    #  Normalize Normal
    #  ========================
    pipe.GCvsRD = [tmp_out_prefix + '/' + pipe.normal + '.GCvsRD.pdf']
    pipe.sample_temp_dir = [tmp_out_prefix + '/' + pipe.normal + '/']
    pipe.params = [pipe.sample_temp_dir[0] + '/' + pipe.normal + '.params.out']
    pipe.median_insert_size = get_insert_size(normal_insert_size_metrics[0], info)
    pipe.config_file = normal_config_file
    pipe.temp_norm = list(normal_norms)
    step_names = ['bicseq2_norm']
    #  ========================
    #  Run segmentation
    #  ========================
    final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v
    pipe.bicseq2_png = [final_dir + '/' + pair_name + '.' + tool + '.v' + bicseq2_version + '.png']
    pipe.bicseq2 = [final_dir + '/' + pair_name + '.' + tool + '.v' + bicseq2_version + '.txt']
    pipe.pair_name = pair_name
    pipe.temp_tumor_norms = list(tumor_norms)
    pipe.temp_normal_norms = list(normal_norms)
    step_names.append('bicseq2_wgs')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      new_script_file=False,
                                      info=info)
    info.chroms = list(info.old_chroms)
    return pipeline_steps, len(info.pair_names)


def optitype(info, pipeline_steps, sample):
    '''
        Make array jobs for optitype.
    '''
    pipe.cores = str(info.cores)
    normal = sample
    if info.genome_templates[info.reference]['organism'] == 'Human':
        pipe.reference_fa = info.reference_fa
        optitype_version = info.get_software_version('optitype')
        tool = 'optitype'
        if info.port:
            tool_v = tool
        else:
            tool_v = tool + '_' + optitype_version
        tmp_out_prefix = info.sample_info[normal].sample_dir[0] + '/analysis/' + tool_v + '/tmp'
        pipe.temp_dir = [tmp_out_prefix]
        pipe.normal_final_bam = info.sample_info[normal].final_bam
        bam_basename = re.sub('.bam', '', os.path.basename(pipe.normal_final_bam[0]))
        pipe.optitype_dir = [tmp_out_prefix + '/output']
        # =================================
        # Add chr 6
        # =================================
        pipe.normal_final_bai = [pipe.normal_final_bam[0] + '.bai']
        pipe.normal_final_bai_2 = [re.sub(r'.bam$', '.bai', pipe.normal_final_bam[0])]
        if not info.testing:
            if not os.path.isfile(pipe.normal_final_bai[0]):
                if os.path.islink(pipe.normal_final_bai[0]):
                    os.unlink(pipe.normal_final_bai[0])
                os.symlink(pipe.normal_final_bai_2[0],
                           pipe.normal_final_bai[0])
        pipe.subset_bam = parent_dir + '/util/subset_bam.py'
        pipe.chr6_bam = [tmp_out_prefix + '/' + bam_basename + '_chr6.bam']
        step_names = ['get_chr6_bam']
        # =================================
        # Add non-canonical
        # =================================
        pipe.exclude_bam = parent_dir + '/util/exclude_bam.py'
        pipe.non_canonical_bam = [tmp_out_prefix + '/' + bam_basename + '_non_canonical.bam']
        step_names += ['get_non_canonical_bam']
        # =================================
        # Merge FASTQ from BAMs
        # =================================
        pipe.non_canonical_and_chr6_fastq1 = [tmp_out_prefix + '/' + normal + '.non_canonical_and_chr6_1.fastq']
        pipe.non_canonical_and_chr6_fastq2 = [tmp_out_prefix + '/' + normal + '.non_canonical_and_chr6_2.fastq']
        step_names += ['merge_bam']
        # =================================
        # Align FASTQ to HLA ref
        # =================================
        # Use bwa to take the reads that mapped to chr6 or non-canonical
        # chromosomes, and now map to an HLA reference.
        pipe.hla_reference = ['/gpfs/commons/groups/nygcfaculty/kancero/data/hla_reference_dna.fasta']
        pipe.non_canonical_and_chr6_fastq_prefix = [tmp_out_prefix + '/' + normal + '.non_canonical_and_chr6']
        pipe.fished_fastq1 = [tmp_out_prefix + '/' + normal + '.R1.fished.fastq']
        step_names += ['align_to_hla1']
        pipe.fished_fastq2 = [tmp_out_prefix + '/' + normal + '.R2.fished.fastq']
        step_names += ['align_to_hla2']
        # =================================
        # Run Optitype
        # =================================
        pipe.optitype_config = ['/gpfs/commons/datasets/old-nygc-resources/RNASeqPipelineResources/optitype_config.txt']
        pipe.optitype_log = [tmp_out_prefix + '/' + normal + '_OptiType_error.log']
        pipe.optitype_prefix = normal + '_' + tool + '.v' + optitype_version
        pipe.final_optitype_dir = [info.sample_info[normal].sample_dir[0] + '/analysis/' + tool_v ]
        out_prefix = info.sample_info[normal].sample_dir[0] + '/analysis/' + tool_v + '/' + normal
        pipe.optitype_final_out = [out_prefix + '_' + tool + '.v' + optitype_version + '_result.tsv']
        step_names += ['optitype']
        # =================================
        # Write jobs
        # =================================
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=normal,
                                          info=info)
    return pipeline_steps, len(info.normals)


def kourami(info, pipeline_steps, sample):
    '''
        Make array jobs for kourami. (only runs on human GRCh38)
    '''
    pipe.cores = str(info.cores)
    normal = sample
    if info.reference in ['Human_GRCh38_full_analysis_set_plus_decoy_hla',
                          'Human_GRCh38_full_analysis_set_plus_decoy_hla_faculty']:
        pipe.reference_fa = info.reference_fa
        kourami_version = info.get_software_version('kourami')
        tool = 'kourami'
        if info.port:
            tool_v = tool
        else:
            tool_v = tool + '_' + kourami_version
        tmp_out_prefix = info.sample_info[normal].sample_dir[0] + '/' + tool_v + '/tmp'
        pipe.temp_dir = [tmp_out_prefix]
        pipe.normal = normal
        pipe.normal_final_bam = info.sample_info[normal].final_bam
        pipe.kourami_dir = [tmp_out_prefix + '/output']
        pipe.kourami_final_dir = [info.sample_info[normal].sample_dir[0] + '/' + tool_v]
        # =================================
        # Extract reads and align
        # =================================
        pipe.kourami_ref = ['/nfs/sw/kourami/kourami-0.9.6/resources/hs38NoAltDH.fa']
        pipe.KouramiPanel_bam = [pipe.kourami_dir[0] + '/' + pipe.normal + '_on_KouramiPanel.bam']
        step_names = ['kourami_prepare']
        # =================================
        # run kourami
        # =================================
        pipe.kourami_db = ['/nfs/sw/kourami/kourami-0.9.6/db']
        pipe.kourami_result = [pipe.kourami_dir[0] + '/' + pipe.normal + '.result']
        pipe.kourami_typed_drb1 = [pipe.kourami_dir[0] + '/' + pipe.normal + '_DRB1.typed.fa']
        pipe.kourami_typed_dqb1 = [pipe.kourami_dir[0] + '/' + pipe.normal + '_DQB1.typed.fa']
        pipe.kourami_typed_dqa1 = [pipe.kourami_dir[0] + '/' + pipe.normal + '_DQA1.typed.fa']
        pipe.kourami_typed_a = [pipe.kourami_dir[0] + '/' + pipe.normal + '_A.typed.fa']
        pipe.kourami_typed_b = [pipe.kourami_dir[0] + '/' + pipe.normal + '_B.typed.fa']
        pipe.kourami_typed_c = [pipe.kourami_dir[0] + '/' + pipe.normal + '_C.typed.fa']
        pipe.kourami_result_mv = [pipe.kourami_final_dir[0] + '/' + pipe.normal + '.result']
        pipe.kourami_typed_drb1_mv = [pipe.kourami_final_dir[0] + '/' + pipe.normal + '_DRB1.typed.fa']
        pipe.kourami_typed_dqb1_mv = [pipe.kourami_final_dir[0] + '/' + pipe.normal + '_DQB1.typed.fa']
        pipe.kourami_typed_dqa1_mv = [pipe.kourami_final_dir[0] + '/' + pipe.normal + '_DQA1.typed.fa']
        pipe.kourami_typed_a_mv = [pipe.kourami_final_dir[0] + '/' + pipe.normal + '_A.typed.fa']
        pipe.kourami_typed_b_mv = [pipe.kourami_final_dir[0] + '/' + pipe.normal + '_B.typed.fa']
        pipe.kourami_typed_c_mv = [pipe.kourami_final_dir[0] + '/' + pipe.normal + '_C.typed.fa']
        pipe.kourami_log = [pipe.kourami_dir[0] + '/' + pipe.normal + '.log']
        step_names += ['kourami']
        # =================================
        # Write jobs
        # =================================
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=normal,
                                          info=info)
    return pipeline_steps, len(info.normals)







def run_pipeline(info):
    '''
        Function to run test workflow for Strelka2 from kancero.
    '''
    pipeline_steps = info.pipeline_steps
    prior_segments = ['prep_flowcell', 'merge', 'dna_qc']
    for pair_name in set(info.pair_names):
        if info.library == 'Exome':
            info.pipe_name = 'excavator2'
            if not info.high_mem:
                info.cores = 4
                info.h_vmem = '8G'
                time='3:00:00'
            else:
                info.cores = 6
                info.h_vmem = '16G'
                time='24:00:00'
            pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                                 filenamer=excavator2,
                                                 prior_segments=prior_segments,
                                                 sample=pair_name,
                                                 pipeline_steps=pipeline_steps,
                                                 time=time)
        info.pipe_name = 'manta'
        info.cores = 8
        info.h_vmem = '64G'
        if not info.high_mem:
            time='6:00:00'
        else:
            time='96:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=manta,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        info.pipe_name = 'strelka2'
        if not info.high_mem:
            info.cores = 4
            if info.library == 'Exome':
                info.h_vmem = '4G'
            elif info.library == 'WGS':
                info.h_vmem = '16G'
            time='10:00:00'
        else:
            info.cores = 8
            if info.library == 'Exome':
                info.h_vmem = '16G'
            elif info.library == 'WGS':
                info.h_vmem = '40G'
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=strelka2,
                                             prior_segments=['manta'],
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        info.pipe_name = 'lancet'
        if not info.high_mem:
            if info.library == 'Exome':
        #        info.cores = 6
                info.cores = 6
                info.h_vmem = '4G'
            elif info.library == 'WGS':
        #        info.cores = 8
                info.cores = 6
                info.h_vmem = '16G'
        else:
            if info.library == 'Exome':
        #        info.cores = 6
                info.cores = 6
                info.h_vmem = '16G'
            elif info.library == 'WGS':
        #        info.cores = 8
                info.cores = 6
                info.h_vmem = '40G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=lancet,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)
        info.h_vmem = '8G'
        info.pipe_name = 'lancet_post'
        if not info.high_mem:
            time='0:20:00'
        else:
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='lancet_post',
                                             filenamer=lancet_post,
                                             prior_segments=['lancet'],
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             run_validate_pipeline=False,
                                             time=time)
        info.pipe_name = 'lancet_wgs'
        if info.library == 'Exome':
            info.cores = 6
            info.h_vmem = '16G'
        elif info.library == 'WGS':
            info.cores = 6
            info.h_vmem = '16G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=lancet,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)
        info.pipe_name = 'lancet_post_wgs'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=lancet_post,
                                             prior_segments=['lancet_wgs'],
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             run_validate_pipeline=False)
        info.pipe_name = 'gridss'
        info.h_vmem = '32G'
        info.cores = 8
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=gridss,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)
        
        info.pipe_name = 'lumpy'
        if not info.high_mem:
            info.cores = 4
            #    info.h_vmem = '120G' # 90G failed on 10X genomics data
            info.h_vmem = '60G' # 120G failed on 10X genomics data. Now 140G failed on a linked reads set
        else:
            info.cores = 4
        #    info.h_vmem = '120G' # 90G failed on 10X genomics data
            info.h_vmem = '140G' # 120G failed on 10X genomics data. Now 140G failed on a linked reads set
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=lumpy,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)
        info.pipe_name = 'svtyper'
        info.cores = 1
        if not info.high_mem:
            info.h_vmem = '8G'
            time='4:00:00'
        else:
            info.h_vmem = '50G'
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=svtyper,
                                             prior_segments=['lumpy'],
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        info.pipe_name = 'lumpy_post'
        info.cores = 1
        if not info.high_mem:
            info.h_vmem = '4G'
            time='0:20:00'
        else:
            info.h_vmem = '32G'
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=lumpy_post,
                                             prior_segments=['svtyper'],
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        info.pipe_name = 'svtyper_filter'
        info.cores = 1
        if not info.high_mem:
            info.h_vmem = '4G'
            time='0:20:00'
        else:
            info.h_vmem = '20G'
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=svtyper_filter,
                                             prior_segments=['lumpy_post'],
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        info.pipe_name = 'delly2'
        info.cores = 1
        info.h_vmem = '20G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=delly2,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)
        info.pipe_name = 'facets'
        info.cores = 1
        if not info.high_mem:
            info.h_vmem = '4G'
            time='3:00:00'
        else:
            info.h_vmem = '20G'
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=facets,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        info.pipe_name = 'mantis'
        info.cores = 2
        if not info.high_mem:
            info.h_vmem = '4G'
            time='4:00:00'
        else:
            info.h_vmem = '40G'
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=mantis,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        info.pipe_name = 'mutect2'
        info.cores = 1
        if not info.high_mem:
            info.h_vmem = '8G'
        else:
            info.h_vmem = '32G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=mutect2,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)
        info.pipe_name = 'mutect2_post'
        if not info.high_mem:
            info.h_vmem = '8G'
            time='0:20:00'
        else:
            info.h_vmem = '8G'
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=mutect2_post,
                                             prior_segments=['mutect2'],
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             run_validate_pipeline=False,
                                             time=time)
        info.pipe_name = 'svaba'
        if not info.high_mem:
            info.cores = 4
            info.h_vmem = '12G'
        else:
            info.cores = 8
            info.h_vmem = '32G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=svaba,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)
        info.pipe_name = 'bicseq2'
        info.cores = 1
        info.h_vmem = '8G'
        if not info.high_mem:
            time='10:00:00'
        else:
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=bicseq2,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
    info.normals = [normal for tumor, normal in info.pairs]
    for normal in set(info.normals):
        info.pipe_name = 'optitype'
        if not info.high_mem:
            info.cores = 8
            info.h_vmem = '4G'
            time='10:00:00'
        else:
            info.cores = 8
            info.h_vmem = '32G'
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=optitype,
                                             prior_segments=prior_segments,
                                             sample=normal,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        info.pipe_name = 'kourami'
        info.cores = 8
        if not info.high_mem:
            info.h_vmem = '8G'
            time='1:00:00'
        else:
            info.h_vmem = '16G'
            time='24:00:00'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=kourami,
                                             prior_segments=prior_segments,
                                             sample=normal,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
    info.pipeline_steps = pipeline_steps
    return info


def main():
    '''
        Script to run test workflow for Strelka2.
    '''
    sys.stdout.write('Run from kancero\n')
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
