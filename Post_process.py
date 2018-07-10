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
    def __init__(self, info, tool, step_name, type):
        self.info = info
        self.tool = tool
        self.step_name = step_name
        self.type = type
        self.version = self.info.get_software_version(step_name)
        self.vcfs_to_merge = {}
        for pair_name in self.info.pair_names:
            self.vcfs_to_merge[pair_name] = []


    def caller_post(self, pipeline_steps, alignment_step_names):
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
        for pair_name in self.info.pair_names:
            pipe.tumor = self.info.pair_info[pair_name].tumor
            pipe.normal = self.info.pair_info[pair_name].normal
            step_names = []
            final_dir = self.info.pair_info[pair_name].sample_dir[0] + '/' + self.tool
            pipe.temp_dir = [self.info.pair_info[pair_name].sample_dir[0] + '/tmp/' + self.tool + '_' + self.version]
            if len(self.vcfs_to_merge[pair_name]) > 0:
                # =================================
                # Merge sort variables
                # =================================
                step_name='gatk4_merge_sort_vcf'
                step_names = [step_name]
                pipe.temp_chrom_vcfs = self.vcfs_to_merge[pair_name]
                pipe.sorted_vcf = [pipe.temp_dir[0] + '/' + pair_name + '.' + self.type + '.' + self.tool + '.v' + self.version + '.sorted.vcf']
                pipe.sorted_vcf_idx = [pipe.temp_dir[0] + '/' + pair_name + '.' + self.type + '.' + self.tool + '.v' + self.version + '.sorted.vcf.idx']
                out_vcf = final_dir + '/' + pair_name + '.' + self.type + '.' + self.tool + '.v' + self.version + '.vcf'
#                # =================================
#                # Concate variables
#                # =================================
#                step_name='vcf_concat'
#                step_names = [step_name]
#                pipe.temp_chrom_vcfs_list = ' '.join(pipe.temp_chrom_vcfs)
#                pipe.concat_vcf = [pipe.temp_dir[0] + '/' + pair_name + '.' + self.type + '.' + self.tool + '.v' + self.version + '.concat.vcf']
#                # =================================
#                # Sort variables
#                # =================================
#                step_name='gatk4_sort_vcf'
#                step_names.append(step_name)
#                pipe.dict = self.info.add_to_pipe('dict')
#                pipe.sorted_vcf = [pipe.temp_dir[0] + '/' + pair_name + '.' + self.type + '.' + self.tool + '.v' + self.version + '.sorted.vcf']
#                pipe.sorted_vcf_idx = [pipe.temp_dir[0] + '/' + pair_name + '.' + self.type + '.' + self.tool + '.v' + self.version + '.sorted.vcf.idx']
#                out_vcf = final_dir + '/' + pair_name + '.' + self.type + '.' + self.tool + '.v' + self.version + '.vcf'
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
                                             tool=self.tool,
                                             type=self.type)
        return pipeline_steps


def make_pipelines(info, pipe_segment,
                   filenamer,
                   pipeline_steps,
                   prior_segements=None,
                   validate_pipeline=True):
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
        info.qsub_commands_file = info.script_dir + '/qsub_' + pipe_segment + '.txt'
        with open(info.qsub_commands_file, 'w') as qsub_commands:
            pass
        pipe.cores = str(info.cores)
        pipe.h_vmem = str(info.h_vmem)
        # Where components are the number samples for each job id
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


def write_delly_config(tumor, normal, dev):
    '''
        Write out a config file for a Delly2 run.
    '''
    dev.write(('\t').join([tumor, 'tumor']) + '\n')
    dev.write(('\t').join([normal, 'control']) + '\n')
    return True


def make_tool_bed(interval_list_file, tool_dir, tool,
                  padding, chroms, format='interval_list'):
    '''
        Create BED file from interval list for Mutect2 and Lancet Exome.
        Converts the 1-based interval list to a 0-based BED file.
    '''
    
    bed_data = pd.read_csv(interval_list_file,
                           sep='\t',
                           comment='@',
                           names=['chrom', 'start', 'end', 'orientation', 'name'],
                           low_memory=False)
    bed_data['chrom'] = bed_data.apply(lambda row: str(row.chrom), axis=1)
    if format == 'interval_list':
        bed_data['new_start'] = bed_data.apply(lambda row: row.start - int(padding) - 1, axis=1)
    elif format == 'bed':
        bed_data['new_start'] = bed_data.apply(lambda row: row.start - int(padding), axis=1)
    else:
        log.error("Input file must be in one of the following formats ['bed', 'interval_list']")
        sys.exit(1)
    bed_data['new_end'] = bed_data.apply(lambda row: row.end + int(padding), axis=1)
    for chrom in chroms:
        out_dir = tool_dir + '/' + str(chrom)
        if not os.path.isdir(out_dir):
            os.makedirs(out_dir)
        bedfile = out_dir + '/' + tool + '.bed'
        chrom_bed_data = bed_data.loc[bed_data['chrom'] == chrom]
        new_bed_data = chrom_bed_data[['chrom', 'new_start', 'new_end']]
        new_bed_data.to_csv(bedfile,
                            sep='\t',
                            header=False,
                            quoting=csv.QUOTE_NONE,
                            index=False)
    return True


def add_command(in_vcf, out_vcf, pipeline_steps,
                step_names, pair_info, info, tool, type):
    '''
        Add finishing steps to caller output files. 
        Add caller commands.
    '''
    lines = {}
    pipe.json_log = [pair_info.sample_dir[0] + '/tmp/' + tool + '_' + type + '_' + pair_info.sample + '.json']
    if not os.path.isdir(os.path.dirname(pipe.json_log[0])):
        os.makedirs(os.path.dirname(pipe.json_log[0]))
    #  =====================
    #  add vcf command
    #  =====================
    for pipeline_step in pipeline_steps:
        if pipeline_step.step_name in step_names:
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
    pipe.add_vcf_command = info.parent_dir + '/postprocess/add_command.py'
    pipe.in_vcf = list(in_vcf)
    pipe.out_vcf = list(out_vcf)
    pipeline_steps += pipe.make_chain(step_names=['add_vcf_command'],
                                      sample=pair_info.sample,
                                      new_script_file=False,
                                      info=info)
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

def excavator2(info, pipeline_steps):
    '''
        Make array jobs for Excavator2.
        '''
    tool = 'excavator2'
    type = 'cnv'
    pipe.reference_fa = info.reference_fa
    excavator2_version = info.get_software_version('excavator2')
    for num, pair_name in enumerate(info.pair_names):
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        tumor = info.pair_info[pair_name].tumor
        normal = info.pair_info[pair_name].normal
        #  =================
        #  make config files
        #  =================
        excavator2_dir = info.pair_info[pair_name].sample_dir[0] + '/tmp/excavator2_' + excavator2_version + '/output'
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
        #  bed version of intervals
        #  =================
        step_names = ['interval_list_to_bed']
        pipe.interval_list_to_bed = parent_dir + '/util/interval_list_to_bed.py'
        pipe.interval_list = [info.interval_list_file]
        pipe.bed_file = [excavator2_dir + '/' + os.path.basename(info.interval_list_file) + '.bed']
        #  =================
        #  Remove 1-base overlaps
        #  =================
        step_names += ['merge_intervals']
        pipe.merged_bed_file = [excavator2_dir + '/' + os.path.basename(info.interval_list_file) + '.merge.bed']
        #  =================
        #  generate GC and mappability
        #  =================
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
        step_names.append('excavator2_target')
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
        out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool + '/' + pair_name
        pipe.output = out_prefix
        pipe.excavator2_HSLMResults = [out_prefix + '/Results/' + tumor + '/HSLMResults_' + tumor + '.txt']
        pipe.excavator2_fastcalls = [out_prefix + '/Results/' + tumor +  '/FastCallResults_' + tumor + '.txt']
        pipe.excavator2_regioncalls = [out_prefix + '/Results/' + tumor +  '/EXCAVATORRegionCall_' + tumor + '.vcf']
        pipe.excavator2_windowcalls = [out_prefix + '/Results/' + tumor +  '/EXCAVATORWindowCall_' + tumor + '.vcf']
        step_names.append('excavator2')
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
        pipeline_steps = add_command(in_vcf=list(pipe.excavator2_regioncalls),
                                     out_vcf=list(pipe.excavator2_regioncalls),
                                     pipeline_steps=pipeline_steps,
                                     step_names=['excavator2'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     tool=tool,
                                     type=type)
        pipeline_steps = add_command(in_vcf=list(pipe.excavator2_windowcalls),
                                     out_vcf=list(pipe.excavator2_windowcalls),
                                     pipeline_steps=pipeline_steps,
                                     step_names=['excavator2'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     tool=tool,
                                     type=type)

    return pipeline_steps, len(info.pair_names)


def facets(info, pipeline_steps):
    '''
        Make array jobs for FACETs.
    '''
    tool = 'facets'
    type = 'cnv'
    pipe.reference_fa = info.reference_fa
    facets_version = info.get_software_version('facets_exome')
    pipe.facets_markers = info.add_to_pipe('facets_markers') # only exists for GRCh37 and GRCh38 now
    pipe.facets_genome = info.add_to_pipe('facets_genome')[0]
    if len(pipe.facets_markers[0]) > 0:
        for pair_name in info.pair_names:
            pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
            pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
            pipe.facets_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/facets_exome_' + facets_version + '/output']
            pipe.facets_dir_final = [info.pair_info[pair_name].sample_dir[0] + '/' + tool ]
            step_names = ['interval_list_to_bed']
            pipe.interval_list_to_bed = parent_dir + '/util/interval_list_to_bed.py'
            pipe.interval_list = [info.interval_list_file]
            pipe.bed_file = [pipe.facets_dir[0] + '/' + os.path.basename(info.interval_list_file) + '.bed']
            step_name = 'facets_make_bed'
            step_names.append(step_name)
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
            if info.pair_info[pair_name].normal == 'NA12878':
                pipe.run_FACETS_R = parent_dir + '/callers/facets/run_FACETS_unmatched.R'
            else:
                pipe.run_FACETS_R = parent_dir + '/callers/facets/run_FACETS.R'
            pipe.sample = pair_name
            pipe.purity_ploidy = [pipe.facets_dir[0] + '/' + pair_name + '.purity_ploidy.' + type + '.' + tool + '.v' + facets_version + '.txt']
            pipe.facets_table = [pipe.facets_dir[0] + '/' + pair_name + '.' + type + '.' + tool + '.v' + facets_version + '.txt']
            pipe.facets_plot = [pipe.facets_dir[0] + '/' + pair_name + '.' + type + '.' + tool + '.v' + facets_version + '.png']
            pipe.purity_ploidy_final = [pipe.facets_dir_final[0] + '/' + pair_name + '.purity_ploidy.' + type + '.' + tool + '.v' + facets_version + '.txt']
            pipe.facets_table_final = [pipe.facets_dir_final[0] + '/' + pair_name + '.' + type + '.' + tool + '.v' + facets_version + '.txt']
            pipe.facets_plot_final = [pipe.facets_dir_final[0] + '/' + pair_name + '.' + type + '.' + tool + '.v' + facets_version + '.png']
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              info=info)
    return pipeline_steps, len(info.pair_names)


def delly2(info, pipeline_steps):
    '''
        Make array jobs for Delly2.
    '''
    tool = 'delly2'
    type = 'sv'
    pipe.reference_fa = info.reference_fa
    delly_version = info.get_software_version('delly2_wgs')
    for pair_name in info.pair_names:
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        pipe.delly_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/delly_wgs_' + delly_version + '/output']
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


def lumpy(info, pipeline_steps):
    '''
        Make array jobs for lumpy.
    '''
    #  =================
    #  SKIP MAKING PRELIM FILES FOR LUMPY IF EXOME
    #  =================
    if info.library == 'WGS':
        tool = 'lumpy'
        type = 'sv'
        pipe.reference_fa = info.reference_fa
        lumpy_version = info.get_software_version('lumpy_wgs')
        for pair_name in info.pair_names:
            pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
            pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
            tumor = info.pair_info[pair_name].tumor
            normal = info.pair_info[pair_name].normal
            #  =================
            #  make discordant bams
            #  =================
            step_names = ['get_discordant']
            pipe.lumpy_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/lumpy_wgs_' + lumpy_version + '/output']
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
                pipe.normal_paired_end_histo = [pipe.lumpy_dir[0] + '/' + normal + '_tumor_paired_end.histo']
                
                normal_mean, normal_stdev = pairend_distro_function.get_paired_end_metrics(bam=pipe.normal_final_bam[0],
                                                                             output_file=pipe.normal_paired_end_histo[0],
                                                                             read_length=info.read_length,
                                                                             extend=5,
                                                                             number=10000,
                                                                             mads=10)
                pipe.tumor_paired_end_histo = [pipe.lumpy_dir[0] + '/' + tumor + '_tumor_paired_end.histo']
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
            pipe.exclusion_region_bed = [parent_dir + '/data/interval_lists/btu356_LCR-hs37d5.bed']
            pipe.lumpy_vcf = [pipe.lumpy_dir[0] + '/' + pair_name + '.lumpy.v' + lumpy_version + '.vcf']
            pipe.sr_tumor_line = ['-sr bam_file:', tumor_split_read_bam,
                                  ',back_distance:', back_distance,
                                  ',weight:', weight,
                                  ',id:Tumor_SR',
                                  ',min_mapping_threshold:', min_mapping_threshold]
            pipe.sr_tumor_line = ''.join(pipe.sr_tumor_line)
            pipe.pe_tumor_line = ['-pe bam_file:', tumor_discordant_bam,
                                  ',histo_file:', pipe.tumor_paired_end_histo[0],
                                  ',mean:', str(mean),
                                  ',stdev:', str(stdev),
                                  ',read_length:', str(info.read_length),
                                  ',min_non_overlap:', str(info.read_length),
                                  ',discordant_z:', discordant_z,
                                  ',back_distance:', back_distance,
                                  ',weight:', weight,
                                  ',id:Tumor_PE',
                                  ',min_mapping_threshold:', min_mapping_threshold]
            pipe.pe_tumor_line = ''.join(pipe.pe_tumor_line)
            pipe.sr_normal_line = ['-sr bam_file:', normal_split_read_bam,
                                   ',back_distance:', back_distance,
                                   ',weight:', weight,
                                   ',id:Normal_SR',
                                   ',min_mapping_threshold:', min_mapping_threshold]
            pipe.sr_normal_line = ''.join(pipe.sr_normal_line)
            pipe.pe_normal_line = ['-pe bam_file:', normal_discordant_bam,
                                  ',histo_file:', pipe.normal_paired_end_histo[0],
                                  ',mean:', str(normal_mean),
                                  ',stdev:', str(normal_stdev),
                                  ',read_length:', str(info.read_length),
                                  ',min_non_overlap:', str(info.read_length),
                                  ',discordant_z:', discordant_z,
                                  ',back_distance:', back_distance,
                                  ',weight:', weight,
                                  ',id:Normal_PE',
                                  ',min_mapping_threshold:', min_mapping_threshold]
            pipe.pe_normal_line = ''.join(pipe.pe_normal_line)
            step_names.append(step_name)
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              new_script_file=False,
                                              info=info)
    return pipeline_steps, len(info.pair_names)


def lancet(info, pipeline_steps):
    '''
        Make array jobs for lancet.
    '''
    pipe.reference_fa = info.reference_fa
    lancet_version = info.get_software_version('lancet_exome')
    info.run_info = Parallel_run(info, tool='lancet',
                                 step_name='lancet_exome',
                                 type='indel')
    lancet_shared_dir = info.out_dir + '/compbio/tmp/lancet_' + lancet_version
    if not os.path.isdir(lancet_shared_dir):
        os.makedirs(lancet_shared_dir)
    if info.library == 'WGS':
        format='bed'
    else:
        format='interval_list'
    make_tool_bed(info.interval_list_file,
                  lancet_shared_dir,
                  'lancet',
                  0, # default lancet padding is 300 so no need to add 300 here
                  info.chroms,
                  format='bed')
    for pair_name in info.pair_names:
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        pipe.lancet_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/lancet_' + lancet_version + '/output']
        pipe.lancet_exome_vcfs = []
        for chrom in info.chroms:
            step_names = ['lancet_exome']
            pipe.chrom_bed = [lancet_shared_dir + '/' + str(chrom) + '/lancet.bed']
            pipe.lancet_chrom_vcf = [pipe.lancet_dir[0] + '/' + str(chrom) + '/' + pair_name + '_' + str(chrom) + '.lancet.v' + lancet_version + '.vcf']
            pipe.lancet_exome_vcfs.append(pipe.lancet_chrom_vcf[0])
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              shell_id=chrom,
                                              info=info)
        info.run_info.vcfs_to_merge[pair_name] = list(pipe.lancet_exome_vcfs)
    return pipeline_steps, len(info.pair_names)


def lancet_post(info, pipeline_steps):
    '''
        Make array jobs for lancet sort, merge and reorder.
    '''
    #  ========================================
    #  Create Caller pipeline object for
    #  each sample
    #  ========================================
    alignment_step_names = ['lancet_exome']
    pipeline_steps = info.run_info.caller_post(pipeline_steps,
                                               alignment_step_names=alignment_step_names)
    return pipeline_steps, len(info.pair_names)


def manta(info, pipeline_steps):
    '''
        Make array jobs for manta.
    '''
    tool = 'manta'
    type = 'sv'
    pipe.reference_fa = info.reference_fa
    manta_version = info.get_software_version('manta_wgs')
    pipe.int_h_vmem = info.h_vmem.replace('G', '')
    for pair_name in info.pair_names:
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        step_names = ['manta_wgs']
        pipe.manta_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/manta_wgs_' + manta_version + '/output']
        pipe.manta_gz = [pipe.manta_dir[0] + '/results/variants/somaticSV.vcf.gz']
        pipe.runWorkflow = [pipe.manta_dir[0] + '/runWorkflow.py']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
        out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool + '/' + pair_name
        indel_final_vcf = out_prefix + '.' + type + '.' + tool + '.v' + manta_version + '.vcf'
        pipeline_steps = add_command(in_vcf=list(pipe.manta_gz),
                                     out_vcf=[indel_final_vcf],
                                     pipeline_steps=pipeline_steps,
                                     step_names=['manta_wgs'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     tool=tool,
                                     type=type)
    return pipeline_steps, len(info.pair_names)


def haplotypecaller(info, pipeline_steps):
    '''
        Make array jobs for haplotypecaller.
    '''
    tool = 'haplotypecaller'
    type = 'snv'
    pipe.reference_fa = info.reference_fa
    pipe.interval_list = [info.interval_list_file]
    pipe.padding = info.padding
    haplotypecaller_version = info.get_software_version('haplotypecaller_wgs')
    for pair_name in info.pair_names:
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        #  =================
        #  WGS step
        #  =================
        pipe.temp_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/' + tool + '_' + haplotypecaller_version]
        step_names = ['haplotypecaller_wgs']
        #  =================
        #  WGS step
        #  =================
        step_names += ['haplotypecaller_exome']
        pipe.haplotypecaller_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/haplotypecaller_' + haplotypecaller_version + '/output']
        pipe.haplotypecaller_vcf = [pipe.haplotypecaller_dir[0] + '/' + pair_name + '.' + type + '.' + tool + '.v' + haplotypecaller_version + '.vcf']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
        out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool + '/' + pair_name
        germ_final_vcf = out_prefix + '.' + type + '.' + tool + '.v' + haplotypecaller_version + '.vcf'
        pipeline_steps = add_command(in_vcf=list(pipe.haplotypecaller_vcf),
                                     out_vcf=[germ_final_vcf],
                                     pipeline_steps=pipeline_steps,
                                     step_names=['haplotypecaller_wgs',
                                                 'haplotypecaller_exome'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     tool=tool,
                                     type=type)
    return pipeline_steps, len(info.pair_names)


def mantis(info, pipeline_steps):
    '''
        Make array jobs for mantis.
    '''
    tool = 'mantis'
    type = 'msi'
    pipe.reference_fa = info.reference_fa
    pipe.interval_list = [info.interval_list_file]
    pipe.mantis_bed = info.add_to_pipe('mantis_bed')
    mantis_version = info.get_software_version('mantis_wgs')
    for pair_name in info.pair_names:
        step_names = []
        mantis_dir = info.pair_info[pair_name].sample_dir[0] + '/tmp/mantis_' + mantis_version + '/output'
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        #  =================
        #  bed version of intervals
        #  =================
        step_names += ['interval_list_to_bed']
        pipe.interval_list_to_bed = parent_dir + '/util/interval_list_to_bed.py'
        pipe.bed_file = [mantis_dir + '/' + os.path.basename(info.interval_list_file) + '.bed']
        #  =================
        #  combine interval list and bed file
        #  =================
        step_names += ['bedtools_intersect']
        pipe.interval_list_to_bed = parent_dir + '/util/interval_list_to_bed.py'
        pipe.interval_list_bed = list(pipe.bed_file)
        pipe.mantis_bed_by_interval_list = [mantis_dir + '/' + os.path.basename(info.interval_list_file) + '_by_' + os.path.basename(pipe.mantis_bed[0]) + '.bed']
        #  =================
        #  Mantis Exome
        #  =================
        step_names += ['mantis_exome']
        out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool + '/' + pair_name
        pipe.mantis_exome_txt = [out_prefix + '.' + type + '.' + tool + '.v' + mantis_version + '.WXS.txt']
        #  =================
        #  Mantis WGS
        #  =================
        step_names += ['mantis_wgs']
        pipe.mantis_wgs_txt = [out_prefix + '.' + type + '.' + tool + '.v' + mantis_version + '.WGS-targeted.txt']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
    return pipeline_steps, len(info.pair_names)


def mutect2(info, pipeline_steps):
    '''
        Make array jobs for mutect2.
    '''
    pipe.reference_fa = info.reference_fa
    pipe.interval_list = [info.interval_list_file]
    pipe.padding = info.padding
    tool = 'mutect2'
    if info.library == 'WGS':
        mutect2_version = info.get_software_version('mutect2_wgs')
        info.run_info = Parallel_run(info, tool=tool,
                                     step_name='mutect2_wgs',
                                     type='snv')
    elif info.library == 'Exome':
        mutect2_version = info.get_software_version('mutect2_exome')
        info.run_info = Parallel_run(info, tool=tool,
                                     step_name='mutect2_exome',
                                     type='snv')
    pipe.mutect2_version = mutect2_version
    mutect2_shared_dir = info.out_dir + '/compbio/tmp/mutect2_' + mutect2_version
    if not os.path.isdir(mutect2_shared_dir):
        os.makedirs(mutect2_shared_dir)
    if info.library == 'Exome':
        make_tool_bed(info.interval_list_file,
                      mutect2_shared_dir,
                      'mutect2',
                      0, # mutect2 have padding flag so no need to add padding here
                      info.chroms)
    for pair_name in info.pair_names:
        pipe.temp_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/' + tool + '_' + mutect2_version]
        pipe.tumor = info.pair_info[pair_name].tumor
        pipe.normal = info.pair_info[pair_name].normal
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        pipe.mutect2_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/mutect2_' + mutect2_version + '/output']
        pipe.mutect2_vcfs = []
        for chrom in info.chroms:
            pipe.chrom = chrom
            #  ========================================
            #  Run Mutect2 WGS
            #  ========================================
            step_names = ['mutect2_wgs']
            pipe.mutect2_chrom_raw_vcf = [pipe.mutect2_dir[0] + '/' + str(chrom) + '/' + pair_name + '_' + str(chrom) + '.' + tool +  '.v' + mutect2_version + '.raw.vcf']
            #  ========================================
            #  Run Mutect2 exome
            #  ========================================
            step_names += ['mutect2_exome']
            pipe.chrom_bed = [mutect2_shared_dir + '/' + str(chrom) + '/mutect2.bed']
            #  ========================================
            #  Filter Mutect2
            #  ========================================
            step_names += ['mutect2_filter']
            pipe.mutect2_chrom_vcf = [pipe.mutect2_dir[0] + '/' + str(chrom) + '/' + pair_name + '_' + str(chrom) + '.' + tool +  '.v' + mutect2_version + '.vcf']
            pipe.mutect2_vcfs.append(pipe.mutect2_chrom_vcf[0])
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              shell_id=chrom,
                                              info=info)
        info.run_info.vcfs_to_merge[pair_name] = list(pipe.mutect2_vcfs)
    return pipeline_steps, len(info.pair_names)


def mutect2_post(info, pipeline_steps):
    '''
        Make array jobs for lancet sort, merge and reorder.
        '''
    #  ========================================
    #  Create Caller pipeline object for
    #  each sample
    #  ========================================
    if info.library == 'WGS':
        alignment_step_names = ['mutect2_wgs']
    elif info.library == 'Exome':
        alignment_step_names = ['mutect2_exome']
    pipeline_steps = info.run_info.caller_post(pipeline_steps,
                                               alignment_step_names=alignment_step_names)
    return pipeline_steps, len(info.pair_names)


def strelka2(info, pipeline_steps):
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
    #  ========================================
    #  Create Caller pipeline object for
    #  each sample
    #  ========================================
    tool = 'strelka2'
    pipe.mv_temp = info.parent_dir + '/callers/strelka/mv_temp.py'
    pipe.reference_fa = info.reference_fa
    for pair_name in info.pair_names:
        pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
        pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
        step_names = []
        #  =================
        #  strelka2
        #  =================
        step_name = 'strelka2'
        strelka2_version = info.get_software_version(step_name)
        pipe.strelka_dir = [info.pair_info[pair_name].sample_dir[0] + '/tmp/strelka_exome_' + strelka2_version + '/output']
        pipe.int_h_vmem = info.h_vmem.replace('G', '')
        pipe.runWorkflow = [pipe.strelka_dir[0] + '/runWorkflow.py']
        pipe.strelka_gz_snv = [pipe.strelka_dir[0] + '/results/variants/somatic.snvs.vcf.gz']
        pipe.strelka_gz_indel = [pipe.strelka_dir[0]  + '/results/variants/somatic.indels.vcf.gz']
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
        out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool + '/' + pair_name
        snv_final_vcf = out_prefix + '.snv.strelka2.v' + strelka2_version + '.vcf'
        pipeline_steps = add_command(in_vcf=[snv_out_vcf],
                                     out_vcf=[snv_final_vcf],
                                     pipeline_steps=pipeline_steps,
                                     step_names=['strelka2', 'select_variants'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     tool=tool,
                                     type='snv')
        indel_final_vcf = out_prefix + '.indel.strelka2.v' + strelka2_version + '.vcf'
        pipeline_steps = add_command(in_vcf=[indel_out_vcf],
                                     out_vcf=[indel_final_vcf],
                                     pipeline_steps=pipeline_steps,
                                     step_names=['strelka2', 'select_variants'],
                                     pair_info=info.pair_info[pair_name],
                                     info=info,
                                     tool=tool,
                                     type='indel')
    return pipeline_steps, len(info.pair_names)


def run_pipeline(info):
    '''
        Function to run test workflow for Strelka2 from kancero.
    '''
    pipeline_steps = []
    info.pipe_name = 'excavator2'
    info.cores = 6
    info.h_vmem = '16G'
    pipeline_steps = make_pipelines(info, pipe_segment='excavator2',
                                    filenamer=excavator2,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'strelka2'
    info.cores = 8
    if info.library == 'Exome':
        info.h_vmem = '16G'
    elif info.library == 'WGS':
        info.h_vmem = '40G'
    pipeline_steps = make_pipelines(info, pipe_segment='strelka2',
                                    filenamer=strelka2,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'manta'
    info.cores = 8
    info.h_vmem = '64G'
    pipeline_steps = make_pipelines(info, pipe_segment='manta',
                                    filenamer=manta,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'lancet'
    if info.library == 'Exome':
#        info.cores = 6
        info.cores = 2
        info.h_vmem = '16G'
    elif info.library == 'WGS':
#        info.cores = 8
        info.cores = 2
        info.h_vmem = '40G'
    pipeline_steps = make_pipelines(info, pipe_segment='lancet',
                                    filenamer=lancet,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'lancet_post'
    pipeline_steps = make_pipelines(info, pipe_segment='lancet_post',
                                    filenamer=lancet_post,
                                    prior_segements=['lancet'],
                                    pipeline_steps=pipeline_steps,
                                    validate_pipeline=False)
    info.pipe_name = 'lumpy'
    info.cores = 8
    info.h_vmem = '64G'
    pipeline_steps = make_pipelines(info, pipe_segment='lumpy',
                                    filenamer=lumpy,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'delly2'
    info.cores = 1
    info.h_vmem = '20G'
    pipeline_steps = make_pipelines(info, pipe_segment='delly2',
                                    filenamer=delly2,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'facets'
    info.cores = 1
    info.h_vmem = '20G'
    pipeline_steps = make_pipelines(info, pipe_segment='facets',
                                    filenamer=facets,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'mantis'
    info.cores = 2
    info.h_vmem = '40G'
    pipeline_steps = make_pipelines(info, pipe_segment='mantis',
                                    filenamer=mantis,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'mutect2'
    info.cores = 1
    info.h_vmem = '32G'
    pipeline_steps = make_pipelines(info, pipe_segment='mutect2',
                                    filenamer=mutect2,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'mutect2_post'
    pipeline_steps = make_pipelines(info, pipe_segment='mutect2_post',
                                    filenamer=mutect2_post,
                                    prior_segements=['mutect2'],
                                    pipeline_steps=pipeline_steps,
                                    validate_pipeline=False)
    info.pipe_name = 'haplotypecaller'
    info.cores = 1
    info.h_vmem = '32G'
    pipeline_steps = make_pipelines(info, pipe_segment='haplotypecaller',
                                    filenamer=haplotypecaller,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipeline_steps = pipeline_steps
    info.record_job_ids()
    return True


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
