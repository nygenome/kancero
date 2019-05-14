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




#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################


def baf(info, pipeline_steps, sample):
    '''
        Make array jobs for manta.
    '''
    pipe.cores = str(info.cores)
    pipe.h_vmem = str(info.h_vmem)
    pair_name = sample
    haplotypecaller_version = info.get_software_version('haplotypecaller_wgs')
    tool = 'haplotypecaller'
    if info.port:
        tool_v = tool
    else:
        tool_v = tool + '_' + haplotypecaller_version
    pipe.reference_fa = info.reference_fa
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp'
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    step_names = ['gentotype_gvcfs']
    pipe.baf_dir = [tmp_out_prefix + '/output']
    out_prefix = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/' + pair_name
    germ_final_vcf = out_prefix  + '.' + tool + '.v' + haplotypecaller_version + '.vcf'
    # gentotype_gvcfs
    pipe.haplotype_caller_vcf = [germ_final_vcf]
    pipe.geno_vcf = [pipe.baf_dir[0] + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.geno.vcf']
    # filter_for_het_snps
    step_names.append('filter_for_het_snps')
    pipe.normal = info.pair_info[pair_name].normal
    pipe.het_vcf = [pipe.baf_dir[0] + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.het.vcf']
    # allele_counts
    step_names.append('allele_counts')
    pipe.allele_counts = info.parent_dir + '/germ/parse_bam_generate_features_v3.py'
    pipe.allele_counts_txt = [pipe.baf_dir[0] + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.alleles.txt']
    # calc_baf
    step_names.append('calc_baf')
    pipe.calc_baf = info.parent_dir + '/germ/calc_baf.py'
    pipe.baf_txt = [out_prefix  + '.' + tool + '.v' + haplotypecaller_version + '.baf.txt']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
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


def annotate_hap(info, pipeline_steps, sample):
    '''
       Annotate VCF files.
    '''
    pair_name = sample
    tool = 'annotated'
    type = '' # either .snv, .indel or ''
    pipe.reference_fa = info.reference_fa
    #  =================
    #  Get filenames
    #  =================
    pipe.temp_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + tool + '/tmp/' ]
    #  =================
    #  Compress files
    #  =================
    step_names = ['compress_vcf']
    pipe.haplotypecaller_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/output']
    pipe.haplotypecaller_vcf = [pipe.haplotypecaller_dir[0] + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.vcf']
    pipe.vcf = [pipe.haplotypecaller_vcf[0]]
    pipe.vcf_compressed = [pipe.temp_dir[0] + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.vcf.gz']
    pipe.vcf_compressed_index = [pipe.temp_dir[0] + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.vcf.gz.tbi']
    step_names.append('index_vcf')
    pipe.VEP_version = info.genome_templates[info.reference]['annotation']['VEP_version']
    pipe.cacheDir = ['/gpfs/commons/resources/ensembl_vep']
    pipe.vep_fastaReference = [info.genome_templates[info.reference]['annotation']['vep_fastaReference']]
    pipe.pluginDir = ['/gpfs/commons/resources/vep_pipeline_custom/Plugins']
    # ================
    # final VCF naming
    # ================
    final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool
    pipe.vcf_annotated = [final_dir + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.annotated.vcf']
    if info.reference in ['Mouse_GRCm38_mm10']:
        pipe.vcf_annotated_vep = list(pipe.vcf_annotated)
    else:
        pipe.vcf_annotated_vep = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.results.version + '.vep.annotated.vcf']
    pipe.fathmm_py = [parent_dir + '/postprocess/fathmm.py']
    if info.reference in ['Mouse_GRCm38_mm10']:
        step_names.append('vep_mouse')
    else:
        #  =================
        #  Human steps
        #  =================
        step_names.append('vep')
        pipe.vep_caddSnp = [info.genome_templates[info.reference]['annotation']['vep_caddSnp']]
        pipe.vep_caddIndel = [info.genome_templates[info.reference]['annotation']['vep_caddIndel']]
        pipe.vep_gnomadExomes = [info.genome_templates[info.reference]['annotation']['vep_gnomadExomes']]
        pipe.vep_gnomadGenomes = [info.genome_templates[info.reference]['annotation']['vep_gnomadGenomes']]
        pipe.vep_clinvarXMLTrait = [info.genome_templates[info.reference]['annotation']['vep_clinvarXMLTrait']]
        pipe.vep_omim = [info.genome_templates[info.reference]['annotation']['vep_omim']]
        pipe.cosmic_coding = [info.genome_templates[info.reference]['cosmic_coding']]
        pipe.cosmic_noncoding = [info.genome_templates[info.reference]['cosmic_noncoding']]
        pipe.cosmic_census = [info.genome_templates[info.reference]['cosmic_census']]
        pipe.vcf_annotated_cancer_gene_census = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.results.version + '.cosmic_census.vep.annotated.vcf']
        pipe.add_cancer_gene_census = parent_dir + '/postprocess/add_cancer_gene_census.py'
        step_names.append('add_cosmic')
#        pipe.add_civic =  parent_dir + '/postprocess/add_civic.py'
#        pipe.vcf_annotated_civic = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.results.version + '.civic.vep.annotated.vcf']
#        step_names.append('add_civic')
        pipe.genome = info.reference
        step_names.append('add_cancer_resistance_mutations')
        pipe.cancer_resistance_mutations = [info.genome_templates[info.reference]['cancer_resistance_mutations']]
        pipe.vcf_annotated_resistance = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.results.version + '.resistance.vep.annotated.vcf']
        pipe.add_cancer_resistance_mutations = parent_dir + '/postprocess/add_cancer_resistance_mutations.py'
        step_names.append('annotate_id')
        pipe.annotate_id = parent_dir + '/postprocess/annotate_id.py'
        pipe.vcf_annotated_id = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.results.version + '.id.vep.annotated.vcf']
#        pipe.vcf_annotated_id = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.results.version + '.id.vep.annotated.vcf']
#        step_names.append('chasmplus')
#        pipe.chasmplus_version = info.genome_templates[info.reference]['annotation']['chasmplus_version']
#        pipe.vcf_annotated_chasmplus = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.results.version + '.chasmplus.vep.annotated.vcf']
#        pipe.out_basename = os.path.basename(pipe.vcf_annotated_chasmplus[0])
        step_names.append('rename_csq_vcf')
        pipe.rename_csq_vcf = parent_dir + '/postprocess/rename_csq_vcf.py'
        pipe.vcf_csq_renamed = list(pipe.vcf_annotated)
    # =========
    # main VCF
    # =========
    step_names.append('main_vcf')
    pipe.make_main_vcf = parent_dir + '/postprocess/make_main_vcf.py'
    main_indicator = '.snv.indel.final'
    pipe.main_vcf = [final_dir + '/' + pair_name +  main_indicator + '.v' + info.results.version + '.annotated.vcf']
    pipe.vcf_annotated_txt = [final_dir + '/' + pair_name + main_indicator + '.v' + info.results.version + '.annotated.txt']
    pipe.normal = info.pair_info[pair_name].normal
    pipe.tumor = info.pair_info[pair_name].tumor
    step_names.append('table_vcf')
    pipe.make_txt = parent_dir + '/postprocess/make_txt.py'
    
    pipe.make_maf = parent_dir + '/postprocess/make_maf.py'
    pipe.maf = [final_dir + '/' + pair_name + main_indicator + '.v' + info.results.version + '.annotated.maf']
    pipe.library = info.library
    step_names.append('vcf_to_maf')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    return pipeline_steps, len(info.pair_names)


def run_pipeline(info):
    '''
        Function to run test workflow for Strelka2 from kancero.
    '''
    pipeline_steps = info.pipeline_steps
    prior_segements = ['prep_flowcell', 'merge', 'dna_qc']
    for pair_name in set(info.pair_names):
        if info.genome_templates[info.reference]['organism'] == 'Human':
            info.pipe_name = 'haplotypecaller'
            info.cores = 1
            info.h_vmem = '32G'
            pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                                 filenamer=haplotypecaller,
                                                 prior_segements=prior_segements,
                                                 sample=pair_name,
                                                 pipeline_steps=pipeline_steps)
            info.pipe_name = 'baf'
            info.cores = 1
            info.h_vmem = '24G'
            prior_run_steps = prior_segements + ['haplotypecaller']
            pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                                 filenamer=baf,
                                                 prior_segements=prior_run_steps,
                                                 sample=pair_name,
                                                 pipeline_steps=pipeline_steps)
            # temp swap of templates for v6 annotation
            json_templates_file = info.json_templates_file
            info.json_templates_file = 'config/PipelineSNV_beta.json'
            info.pipe_name = 'annotate_hap'
            info.cores = 2
            info.h_vmem = '32G'
            prior_run_steps = prior_segements + ['haplotypecaller']
            pipeline_steps = pipe.make_pipelines(info, pipe_segment='annotate_hap',
                                              filenamer=annotate_hap,
                                              prior_segements=prior_run_steps,
                                              sample=pair_name,
                                              pipeline_steps=pipeline_steps)
            info.json_templates_file = json_templates_file
    info.pipeline_steps = pipeline_steps
    return info


def main():
    '''
        Script to run test workflow for Addition pipeline steps
        (new non-somatic calling steps).
    '''
    sys.stdout.write('Run from kancero\n')
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
