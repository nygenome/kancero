#!/usr/bin/env python2.7
################################################################################
#	USAGE: call from kancero pipeline pre-process
#   DESCRIPTION: Script to write a preprocessing pipeline for a particular
#    project.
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

# Version: 0.3
# Author: Jennifer M Shelton
##################### /COPYRIGHT ###############################################
################################################################################
import os
import sys
import argparse
import logging as log
import pipe
import glob
import re
import gzip
import itertools
import natsort

# =================================
# Set variables current
# =================================
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))

def get_read2_substring(read1_substring):
    '''
        Make the file suffix for the second fastq file in a paired end file.
    '''
    read2_substring = re.sub('1', '2', read1_substring, count=1)
    return read2_substring


def run_alignment(info):
    '''
        Create the complete pipeline. Use dry run to validate pipeline without 
        launching. Set dry run to false to launch pipeline and then validate 
        pipeline.
    '''
    all_sample_pipeline_steps = []
    for flowcell_lanes, sample in sample_info_gen(info):
        info.flowcell_lanes = flowcell_lanes
        info.lane_bams = make_lane_bams(info, sample)
        if 'prep_flowcell' in info.run_steps: # special case because this runs once per sample
            #  ===============
            #  prep_flowcell
            #  ===============
            pipeline_steps = []
            info.pipe_name = 'prep_flowcell'
#            info.run_steps.append(info.pipe_name)
            if not info.high_mem:
                info.cores = '8'
                info.h_vmem = '24G'
            else:
                info.cores = '8'
                if info.library == 'WGS':# filter bam was reporting mem issues at 40G
                    info.h_vmem = '60G'
                else:
                    info.h_vmem = '40G'
            pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                                 filenamer=prep_flowcell,
                                                 prior_segments=[],
                                                 sample=sample,
                                                 pipeline_steps=pipeline_steps)
        if 'merge' in info.run_steps:
            #  ===============
            #  build merge
            #  ===============
            info.pipe_name = 'merge'
#            info.run_steps.append(info.pipe_name)
            if info.gatk == 'gatk4':
                info.cores = '4'
            else:
                info.cores = '4'
            if not info.high_mem:
                info.h_vmem = '80G'
            else:
                info.h_vmem = '100G' # 60G failed too frequently
            pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                                 filenamer=sample_merge_pipe,
                                                 prior_segments=['prep_flowcell'],
                                                 sample=sample,
                                                 pipeline_steps=pipeline_steps)
        all_sample_pipeline_steps += pipeline_steps
    info.pipeline_steps = all_sample_pipeline_steps
    return info


def get_rg(sample, index, flowcell, lane, reference):
    '''
        Construct RG info line.
    '''
    genome_templates = pipe.read_template(parent_dir, 'config/dna_genome_references.json')
    production_key = genome_templates[reference]['production_key']
    rg_info=('\'@RG\\tID:' +
                  '_'.join([sample, index, flowcell, lane]) +
                  '\\tPL:illumina\\tPM:HiSeq-X' +
                  '\\tLB:' + sample +
                  '\\tDS:' +
                  production_key +
                  '\\tSM:' +
                  sample +
                  '\\tCN:NYGenome' +
                  '\\tPU:' +
                  '.'.join([flowcell, lane, index]) +
                  '\'')
    return(rg_info)


comment_pattern = re.compile('^#.*\n')


def split_set_number(fastq):
    '''
        Split set_number if it is included in the filename.
    '''
    # G15-28N-D    CGCTCATT    HNV3GCCXX   L002    001.R2.fastq.gz
    try:
        new_parts = [part for part in os.path.basename(fastq).split('_')][1:] + [fastq] + [os.path.basename(fastq).split('_')[4].split('.')[0]]
    except IndexError:
        new_parts = [part for part in os.path.basename(fastq).split('_')][1:] + [fastq] + ['001']
    return new_parts

def get_extension(fastq, read1_substring, read2_substring):
    if fastq.endswith(read1_substring + '.fastq.gz'):
        return read1_substring + '.fastq.gz'
    elif fastq.endswith(read2_substring + '.fastq.gz'):
        return read2_substring + '.fastq.gz'


def sample_info_gen(info):
    '''
        Gather run info for a sample.
    '''
    read2_substring = get_read2_substring(info.read1_substring)
    for sample in list(set(info.samples)):
        sample_dir = info.sample_info[sample].sample_dir_in[0] # directory for compbio output
        fastq_dir_er =  info.sample_info[sample].sample_dir_in[0].replace('groups/compbio', 'groups/COMPBIO').replace('/compbio', '').replace('/COMPBIO', '/compbio') + '/fastq/' # directory ER reads
        fastq_dir_kancero = sample_dir + '/fastq/' # directory compbio reads
        fastq_dir_kancero_out = info.sample_info[sample].sample_dir[0] + '/fastq/'
        alternate_project_er_fastq_dirs = [glob.glob(dir + '/Sample_' + sample + '/fastq/') for dir in info.alternate_project_dirs]
        alternate_project_kancero_fastq_dirs = [glob.glob(dir + '/Sample_' + sample + '/compbio/fastq/') for dir in info.alternate_project_dirs]
        alternate_project_fastq_dirs = alternate_project_er_fastq_dirs + alternate_project_er_fastq_dirs
        alternate_project_fastq_dirs = list(itertools.chain.from_iterable(alternate_project_fastq_dirs))
        for fastq_dir in glob.glob(fastq_dir_kancero) + glob.glob(fastq_dir_er) + alternate_project_fastq_dirs:
            fastqs_R1 = set(glob.glob(fastq_dir + '/*' + info.read1_substring + '.fastq.gz')) - set(glob.glob(fastq_dir + '/*trimmed*')) - set(glob.glob(fastq_dir + '/*mmu_filtered*'))
            fastqs_R2 = set(glob.glob(fastq_dir + '/*' + read2_substring + '.fastq.gz')) - set(glob.glob(fastq_dir + '/*trimmed*')) - set(glob.glob(fastq_dir + '/*mmu_filtered*'))
            fastqs = list(fastqs_R1.union(fastqs_R2))
            if len(fastqs) == 0:
                if 'compbio' in fastq_dir:
                    continue
                else:
                    log.error('no FASTQ files found, FASTQ substring may be incorrect')
                    log.error('currently looking in : ' + fastq_dir)
                    log.error('currently looking for : ' + info.read1_substring + ' ' + read2_substring)
            if info.use_header:
    #            @<instrument>:<run number>:<flowcell ID>:<lane>:<tile>:<x-pos>:<y-pos> <read>:<is filtered>:<control number>:<index sequence>
                parts_list = []
                for fastq in fastqs:
                    extension = get_extension(fastq, info.read1_substring, read2_substring)
                    with gzip.open(fastq, 'r') as fastq_peek:
                        header = next(fastq_peek)
                        set_number='0001' # place holder may need to be gathered or entered manually
                        try:
                            instrument, run_number, flowcell_ID, lane, tile, x_pos, y_pos_read = header.rstrip().split(':')
                            index_sequence = 'NNNNNNNN'
                            parts_list.append([sample, index_sequence, flowcell_ID, lane, extension, fastq, set_number])
                        except ValueError:
                            try:
                                instrument, run_number, flowcell_ID, lane, tile, x_pos, y_pos_read, is_filtered, control_number, index_sequence = header.rstrip().split(':')
                                parts_list.append([sample, index_sequence, flowcell_ID, lane, extension, fastq, set_number])
                            except ValueError:
                                try:
#                                    ['@C09DFACXX111207', '3', '1101', '10000', '100886/1']
                                    instrument, lane, tile, x_pos, y_pos_read = header.rstrip().split(':')
                                    index_sequence = 'NNNNNNNN'
                                    flowcell_ID = instrument
                                    parts_list.append([sample, index_sequence, flowcell_ID, lane, extension, fastq, set_number])
                                except ValueError:
                                    log.error('header format fails to be ')
                                    print(header.rstrip().split(':'))
                                    print(len(header.rstrip().split(':')))
                                    sys.exit(1)
            else:
                parts_list = [[sample] + split_set_number(fastq) for fastq in fastqs] # sample name even in in-house fastq can vary
            flowcell_lanes = {}
            for sample, index, flowcell, lane, extension, fastq, set_number in parts_list:
                if index in flowcell_lanes:
                    if flowcell in flowcell_lanes[index]:
                        if lane in flowcell_lanes[index][flowcell]:
                            if set_number in flowcell_lanes[index][flowcell][lane]:
                                if 'first' in flowcell_lanes[index][flowcell][lane][set_number] and \
                                        'second' in flowcell_lanes[index][flowcell][lane][set_number]:
                                    print(index, flowcell, flowcell_lanes)
                                    log.error('Mannually rewrite FASTQ filename. Cannot use header because too much information is mising. For each read pair include in the filename : index_flowcell_lane_extension.R1.fastq.gz index_flowcell_lane_extension.R2.fastq.gz')
                if info.read1_substring in extension:
                    read = 'first'
                elif read2_substring in extension:
                    read = 'second'
                if not index in flowcell_lanes:
                    flowcell_lanes[index] = {}
                if not flowcell in flowcell_lanes[index]:
                    flowcell_lanes[index][flowcell] = {}
                    
                if not lane in flowcell_lanes[index][flowcell] or not set_number in flowcell_lanes[index][flowcell][lane]:
                    rg_info = get_rg(sample, index, flowcell, lane, info.reference)
                    if not lane in flowcell_lanes[index][flowcell]:
                        flowcell_lanes[index][flowcell][lane] = {}
                    flowcell_lanes[index][flowcell][lane][set_number] = {'sample' : sample, # initialize the lane
                                                     'index' : index,
                                                     'flowcell' : flowcell,
                                                     'lane' : lane,
                                                     'rg_info' : rg_info,
                                                     read : fastq}

                else:
                    if not set_number in flowcell_lanes[index][flowcell][lane]:
                        flowcell_lanes[index][flowcell][lane][set_number] = {}
                    flowcell_lanes[index][flowcell][lane][set_number][read] = fastq # add the pair
                        
                if info.trim or info.cf_dna:
                    fastq_basename = os.path.basename(fastq)
                    if read == 'first':
                        if info.cf_dna:
                            suffix = '-trimmed-pair1.fastq.gz'
                            auto_suffix = suffix
                            flowcell_lanes[index][flowcell][lane][set_number]['trimmed_auto_out_prefix_' + read] = re.sub(re.escape(info.read1_substring) + r'\.f.*q\.gz',
                                                                                                                          '' ,
                                                                                                                          fastq_dir_kancero_out + '/' + fastq_basename)
                        else:
                            suffix = '_val_1.fq.gz'
                            auto_suffix = info.read1_substring + suffix
                        flowcell_lanes[index][flowcell][lane][set_number]['trimmed_auto_out_' + read] = re.sub(re.escape(info.read1_substring) + r'\.f.*q\.gz',
                                                                                            auto_suffix ,
                                                                                            fastq_dir_kancero_out + '/' + fastq_basename)
                        flowcell_lanes[index][flowcell][lane][set_number]['trimmed_' + read] = re.sub(re.escape(info.read1_substring) + r'\.f.*q\.gz',
                                                                                   info.read1_substring + '_trimmed' + info.read1_substring + '.fastq.gz' ,
                                                                                   fastq_dir_kancero_out + '/' + fastq_basename)
                    elif read == 'second':
                        if info.cf_dna:
                            suffix = '-trimmed-pair2.fastq.gz'
                            auto_suffix = suffix
                            flowcell_lanes[index][flowcell][lane][set_number]['trimmed_auto_out_prefix_' + read] = re.sub(re.escape(read2_substring) + r'\.f.*q\.gz',
                                                                                                                   '' ,
                                                                                                                   fastq_dir_kancero_out + '/' + fastq_basename)
                        else:
                            suffix = '_val_2.fq.gz'
                            auto_suffix = read2_substring + suffix
                        flowcell_lanes[index][flowcell][lane][set_number]['trimmed_auto_out_' + read] = re.sub(re.escape(read2_substring) + r'\.f.*q\.gz',
                                                                                            auto_suffix ,
                                                                                            fastq_dir_kancero_out + '/' + fastq_basename)
                        flowcell_lanes[index][flowcell][lane][set_number]['trimmed_' + read] = re.sub(re.escape(read2_substring) + r'\.f.*q\.gz',
                                                                                   read2_substring + '_trimmed' + read2_substring + '.fastq.gz' ,
                                                                                   fastq_dir_kancero_out + '/' + fastq_basename)

            try:
                if len(fastqs) > 0:
                    yield(flowcell_lanes, sample)
            except UnboundLocalError: # skip empty directories
                break


def prep_flowcell(pipeline_steps, info, sample):
    '''
        Function sets variables and creates a pipeline object to
        prep reads and align each lane of reads.
    '''
    pipe.sample = sample
    pipe.cores = info.cores
    pipe.reference_fa = info.reference_fa
    for index in info.flowcell_lanes:
        for flowcell in info.flowcell_lanes[index]:
            for lane in info.flowcell_lanes[index][flowcell]:
                for set_number in info.flowcell_lanes[index][flowcell][lane]:
                    step_names = []
                    shell_id = '_'.join([info.flowcell_lanes[index][flowcell][lane][set_number]['index'],
                                         flowcell,
                                         str(lane),
                                         str(set_number)])
                    sample_dir = info.sample_info[pipe.sample].sample_dir[0] # get from info
                    pipe.fastq_qc_dir = [sample_dir + '/fastq/qc']
                    pipe.read1 = [info.flowcell_lanes[index][flowcell][lane][set_number]['first']]
                    try:
                        pipe.read2 = [info.flowcell_lanes[index][flowcell][lane][set_number]['second']]
                    except KeyError:
                        log.error('no pair for forward reads for ' + pipe.read1)
                    info.read_length = info.observe_read_length_fastq(pipe.read1[0])
                    read2_substring = get_read2_substring(info.read1_substring)
                    pipe.fastq_dir = [sample_dir + '/fastq']
                    new_script_file = True
                    # =================================
                    # Add adapter trim step
                    # =================================
                    if info.trim or info.cf_dna:
                        pipe.read1_trimmed_auto_out = [info.flowcell_lanes[index][flowcell][lane][set_number]['trimmed_auto_out_first']]
                        pipe.read2_trimmed_auto_out = [info.flowcell_lanes[index][flowcell][lane][set_number]['trimmed_auto_out_second']]
                        pipe.read1_trimmed = [info.flowcell_lanes[index][flowcell][lane][set_number]['trimmed_first']]
                        pipe.read2_trimmed = [info.flowcell_lanes[index][flowcell][lane][set_number]['trimmed_second']]
                        if not info.trim_complete:
                            if info.cf_dna:
                                pipe.adapters_fa = ['/gpfs/commons/groups/nygcfaculty/kancero/data/skewer/adapters.fa']
                                pipe.fastq_prefix = info.flowcell_lanes[index][flowcell][lane][set_number]['trimmed_auto_out_prefix_first']
                                step_names.append('skewer')
                            else:
                                step_names.append('trim_adapter')
                            pipeline_steps += pipe.make_chain(step_names=step_names,
                                                              sample=pipe.sample,
                                                              shell_id=shell_id,
                                                              new_script_file=new_script_file,
                                                              info=info)
                            new_script_file = False
                    # =================================
                    # Add mouse step
                    # =================================
                    step_names = []
                    original_json_templates_file = info.json_templates_file
                    if info.filter_mouse:
                        info.json_templates_file = 'config/pdx_filter.json'
                        if info.trim:
                            pipe.read1 = [info.flowcell_lanes[index][flowcell][lane][set_number]['trimmed_first']]
                            pipe.read2 = [info.flowcell_lanes[index][flowcell][lane][set_number]['trimmed_second']]
                        else:
                            pipe.read1 = [info.flowcell_lanes[index][flowcell][lane][set_number]['first']]
                            pipe.read2 = [info.flowcell_lanes[index][flowcell][lane][set_number]['second']]
                        if info.genome_templates[info.reference]['organism'] != 'Human':
                            log.error('pdx flag does not work when the reference genome is that of a non-human.')
                            sys.exit(0)
                        pipe.reference_fa_mouse_human = [info.genome_templates[info.reference]['pdx_reference']['Mouse']['reference']]
                        base_fastq_suffix = info.read1_substring + '.fastq.gz'
                        base_fastq_suffix_2 = re.sub('1', '2', info.read1_substring) + '.fastq.gz'
                        # =================================
                        # Add align to mouse step
                        # =================================
                        pipe.lane_sai_mmu_hsa_list = []
                        pipe.lane_fastq_mmu_hsa_list = []
                        if not info.filter_mouse and \
                                not (info.trim or info.cf_dna):
                            new_script_file=True
                        else:
                            new_script_file = False
                        for read_pair in ['1', '2']:
                            if read_pair == '1':
                                pipe.read = list(pipe.read1)
                                bfs = base_fastq_suffix
                            elif read_pair == '2':
                                pipe.read = list(pipe.read2)
                                bfs = base_fastq_suffix_2
                            pipe.lane_sai_mmu_hsa = [pipe.read[0].replace(bfs, '_mmu_filtered' + bfs + '.sai')]
                            pipe.lane_sai_mmu_hsa_list += pipe.lane_sai_mmu_hsa # grow list for sampe step
                            pipe.lane_fastq_mmu_hsa_list += pipe.read # grow list for sampe step
                            step_names = ['align_bwa_aln_pdx']
                            pipeline_steps += pipe.make_chain(step_names=step_names,
                                                              sample=pipe.sample,
                                                              shell_id=shell_id,
                                                              new_script_file=new_script_file,
                                                              info=info)
                            new_script_file=False
                        # =================================
                        # Add sampe step
                        # =================================
                        pipe.lane_sai_mmu_hsas = ' '.join(pipe.lane_sai_mmu_hsa_list)
                        pipe.lane_fastq_mmu_hsas = ' '.join(pipe.lane_fastq_mmu_hsa_list)
                        base_fastq = info.flowcell_lanes[index][flowcell][lane][set_number]['first']
                        bam_precursor = sample_dir + '/analysis/' + os.path.basename(base_fastq)
                        pipe.lane_bam_mmu_hsa = [bam_precursor.replace(base_fastq_suffix,'_mmu_hsa.readgroup.bam')]
                        step_names = ['align_bwa_sampe_pdx']
                        # =================================
                        # Add filter bam step
                        # =================================
                        pipe.lane_fastq1_hsa = [pipe.read1[0].replace(base_fastq_suffix, '_mmu_filtered' + base_fastq_suffix)]
                        pipe.lane_fastq2_hsa = [pipe.read2[0].replace(base_fastq_suffix_2, '_mmu_filtered' + base_fastq_suffix_2)]
                        step_names += ['filter_bam']
                        pipeline_steps += pipe.make_chain(step_names=step_names,
                                                          sample=pipe.sample,
                                                          shell_id=shell_id,
                                                          new_script_file=False,
                                                          info=info)
                        info.flowcell_lanes[index][flowcell][lane][set_number]['mmu_filtered_first'] = pipe.lane_fastq1_hsa[0]
                        info.flowcell_lanes[index][flowcell][lane][set_number]['mmu_filtered_second'] = pipe.lane_fastq2_hsa[0]
                    # =================================
                    # Return to normal steps
                    # =================================
                    info.json_templates_file = original_json_templates_file
                    # =================================
                    # Align with BWA mem
                    # =================================
                    step_names = []
                    if info.filter_mouse:
                        pipe.read1 = [info.flowcell_lanes[index][flowcell][lane][set_number]['mmu_filtered_first']]
                        pipe.read2 = [info.flowcell_lanes[index][flowcell][lane][set_number]['mmu_filtered_second']]
                    elif info.trim or info.cf_dna:
                        pipe.read1 = [info.flowcell_lanes[index][flowcell][lane][set_number]['trimmed_first']]
                        pipe.read2 = [info.flowcell_lanes[index][flowcell][lane][set_number]['trimmed_second']]
                    else:
                        pipe.read1 = [info.flowcell_lanes[index][flowcell][lane][set_number]['first']]
                        pipe.read2 = [info.flowcell_lanes[index][flowcell][lane][set_number]['second']]
                    pipe.rg_info = info.flowcell_lanes[index][flowcell][lane][set_number]['rg_info']
                    base_fastq_suffix = info.read1_substring + '.fastq.gz'
                    bam_precursor = info.lane_bams[index][flowcell][lane][set_number]['bam_precursor']
                    pipe.lane_bam = [bam_precursor.replace(base_fastq_suffix,'.readgroup.bam')]
                    # =================================
                    # Add bwa mem step
                    # =================================
                    step_names += ['align_bwa_mem']
                    # =================================
                    # Add short alignment mark step
                    # =================================
                    if not info.cf_dna:
                        pipe.lane_bam_mark = [bam_precursor.replace(base_fastq_suffix,'.readgroup_mark.bam')]
                        pipe.read_length = info.read_length
                        step_names += ['short_align_mark']
                    else:
                        pipe.lane_bam_mark = list(pipe.lane_bam)
                    # =================================
                    # Add fixmate step
                    # =================================
                    pipe.lane_fixmate_bam = info.lane_bams[index][flowcell][lane][set_number]['lane_fixmate_bam']
                    pipe.temp_dir = [sample_dir + '/temp/']
                    step_names += ['fixmate']
                    pipeline_steps += pipe.make_chain(step_names=step_names,
                                                      sample=pipe.sample,
                                                      shell_id=shell_id,
                                                      new_script_file = new_script_file,
                                                      info=info)
    components = len(list(set(info.samples)))
    return pipeline_steps, components


def make_lane_bams(info, sample):
    '''
        Make lists of lane bams for each sample.
    '''
    lane_bams = {}
    sample_dir = info.sample_info[sample].sample_dir[0] # get from info
    for index in info.flowcell_lanes:
        lane_bams[index] = {}
        for flowcell in info.flowcell_lanes[index]:
            lane_bams[index][flowcell] = {}
            for lane in info.flowcell_lanes[index][flowcell]:
                lane_bams[index][flowcell][lane] = {}
                for set_number in info.flowcell_lanes[index][flowcell][lane]:
                    lane_bams[index][flowcell][lane][set_number] = {}
                    base_fastq_suffix = info.read1_substring + '.fastq.gz'
                    base_fastq = info.flowcell_lanes[index][flowcell][lane][set_number]['first']
                    bam_precursor = sample_dir + '/analysis/' + os.path.basename(base_fastq)
                    lane_bams[index][flowcell][lane][set_number]['bam_precursor'] = bam_precursor
                    lane_bams[index][flowcell][lane][set_number]['lane_fixmate_bam'] = [bam_precursor.replace(base_fastq_suffix,'.readgroup_fixmate.bam')]
    return lane_bams


def make_lane_bam_lists(info, sample):
    '''
        Make lists of lane bams for each sample. 
        Returns list in natural sort order.
    '''
    lane_bams = []
    sample_dir = info.sample_info[sample].sample_dir[0] # get from info
    for index in info.flowcell_lanes:
        for flowcell in info.flowcell_lanes[index]:
            for lane in info.flowcell_lanes[index][flowcell]:
                for set_number in info.flowcell_lanes[index][flowcell][lane]:
                    lane_bams += info.lane_bams[index][flowcell][lane][set_number]['lane_fixmate_bam']
    lane_bams_sorted = natsort.natsorted(lane_bams)
    return lane_bams_sorted


def sample_merge_pipe(pipeline_steps, info, sample):
    '''
        Make single job for alignment merging and QC.
    '''
    pipe.sample = sample
    sample_dir = info.sample_info[pipe.sample].sample_dir[0] # get from info
    step_names = []
    # =================================
    # Add novosort step
    # =================================
    pipe.reference_2bit = [info.genome_templates[info.reference]['reference_2bit']]
    lane_bams = make_lane_bam_lists(info, pipe.sample)
    pipe.lane_bams_list = ' '.join(lane_bams)
    pipe.lane_bams = lane_bams
    pipe.temp_dir = [sample_dir + '/temp/']
    pipe.merged_dedup_bam = [sample_dir + '/analysis/' + pipe.sample + '.merged_dedup.bam']
    merged_dedup_bai = [sample_dir + '/analysis/' + pipe.sample + '.merged_dedup.bam.bai']
    pipe.recal_grp = [sample_dir + '/qc/' + pipe.sample + '.recal_data.grp']
    pipe.novosort_merged_dedup_log = [sample_dir + '/qc/' + pipe.sample + '.novosort_dedup.log']
    pipe.final_bam = info.sample_info[pipe.sample].out_final_bam
    step_names += ['novosort_mark_dup']
    # =================================
    # Add index step
    # =================================
    pipe.bam = list(pipe.merged_dedup_bam)
    pipe.bam_index = list(merged_dedup_bai)
    step_names += ['index_bam']
    # =================================
    # Add Downsample step
    # =================================
    step_templates = pipe.read_template(info.parent_dir, info.json_templates_file)
    if 'downsample' in step_templates:
        pipe.downsample_merged_dedup_bam = [pipe.temp_dir[0] + '/' + pipe.sample + '.merged_dedup_10_percent.bam']
        step_names += ['downsample']
    # =================================
    # Add BSQR step
    # =================================
    pipe.interval_list = [info.interval_list]
    if info.library != 'WGS':
        pipe.padding = str(info.padding)
    VEP_version = info.genome_templates[info.reference]['annotation']['VEP_version']
    if VEP_version == 'GRCh38':
        if info.library == 'Exome' or info.library == 'Targeted':
            step_names += ['bqsr_38_exome']
        else:
            step_names += ['bqsr_38']
    elif VEP_version == 'GRCh37':
        if info.library == 'Exome' or info.library == 'Targeted':
            step_names += ['bqsr_37_exome']
        else:
            step_names += ['bqsr_37']
    elif VEP_version == 'GRCm38':
        if info.library == 'Exome' or info.library == 'Targeted':
            step_names += ['bqsr_37_Mouse_GRCm38_mm10_exome']
        else:
            step_names += ['bqsr_Mouse_GRCm38_mm10']
    elif info.reference in ['Rat_Rnor_6_0']:
        if info.library == 'Exome' or info.library == 'Targeted':
            log.error('Rat_Rnor_6_0 Exome run not yet supported')
        else:
            step_names += ['bqsr_Rat_Rnor_6_0']
    # =================================
    # Add print reads step
    # =================================
    step_names += ['print_reads']
    # =================================
    # Write jobs
    # =================================
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pipe.sample,
                                      info=info)
    components = len(list(set(info.samples)))
    return pipeline_steps, components




#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################


def main():
    '''
        Script to run test workflow for...
    '''
    sys.stdout.write('Run from kancero')
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
