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
    def __init__(self, tool, step_name, type, info, ext):
        self.step_name = step_name
        self.tool = tool
        self.type = type
        self.info = info
        self.ext = ext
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
        svtyper_version = self.info.get_software_version('svtyper',
                                                         json_templates_file='config/PipelineSNV_beta.json')
        for tool_name in self.tool_metadata:
            tool_info = self.tool_metadata[tool_name]
            if self.info.port:
                tool_v = tool_info.tool
            else:
                tool_v = tool_info.tool + '_' + tool_info.version
            if tool_info.type != '':
                filename_type = '.' + tool_info.type
            else:
                filename_type = tool_info.type
            if not tool_info.tool in final_vcfs:
                final_vcfs[tool_info.tool] = {}
            final_vcfs[tool_info.tool][tool_info.type] = {}
            for pair_name in self.info.pair_names:
                final_dir = self.info.pair_info[pair_name].sample_dir_in[0] + '/' + tool_v
                final_vcfs[tool_info.tool][tool_info.type][pair_name] = final_dir + '/' + pair_name + filename_type + '.' + tool_info.tool + '.v' + tool_info.version + tool_info.ext
                if tool_name == 'lumpy':
                    final_vcfs[tool_info.tool][tool_info.type][pair_name] = final_dir + '/' + pair_name + filename_type + '.' + tool_info.tool + '.v' + tool_info.version + '.svtyper.v' + svtyper_version + '.filtered.vcf'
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
        Prep VCF files by gathering names for all VCF files.
    '''
    tool = 'union'
    type = '' # either .snv, .indel or ''
    pipe.reference_fa = info.reference_fa
    if info.library == 'Exome':
        tool_metadata = {'lancet' : Tool_basics(tool='lancet',
                                                step_name='lancet_exome',
                                                type='',
                                                info=info,
                                                ext='.vcf'),
                         'strelka2_indel' : Tool_basics(tool='strelka2',
                                                 step_name='strelka2_exome',
                                                 type='indel',
                                                        info=info,
                                                        ext='.vcf'),
                         'strelka2_snv' : Tool_basics(tool='strelka2',
                                                      step_name='strelka2_exome',
                                                      type='snv',
                                                      info=info,
                                                      ext='.vcf'),
                         'mutect2' : Tool_basics(tool='mutect2',
                                                 step_name='mutect2_exome',
                                                 type='',
                                                 info=info,
                                                 ext='.vcf'),
                         'facets' : Tool_basics(tool='facets',
                                                step_name='facets_exome',
                                                type='cnv',
                                                info=info,
                                                ext='.txt'),
                         'svaba' : Tool_basics(tool='svaba',
                                               step_name='svaba_exome',
                                               type='indel',
                                               info=info,
                                               ext='.vcf'),
                         'svaba_sv' : Tool_basics(tool='svaba',
                                                  step_name='svaba_exome',
                                                  type='sv',
                                                  info=info,
                                                  ext='.vcf')
                        }
    if info.library == 'WGS':
        tool_metadata = {'lancet' : Tool_basics(tool='lancet',
                                                step_name='lancet_exome',
                                                type='',
                                                info=info,
                                                ext='.vcf'),
                        'bicseq2' : Tool_basics(tool='bicseq2',
                                                step_name='bicseq2_wgs',
                                                type='',
                                                info=info,
                                                ext='.txt'),
                        'lumpy' : Tool_basics(tool='lumpy',
                                              step_name='lumpy_wgs',
                                              type='',
                                              info=info,
                                              ext='.vcf'),
                        'manta' : Tool_basics(tool='manta',
                                              step_name='manta_wgs',
                                              type='',
                                              info=info,
                                              ext='.vcf'),
                        'strelka2_indel' : Tool_basics(tool='strelka2',
                                                       step_name='strelka2',
                                                       type='indel',
                                                       info=info,
                                                       ext='.vcf'),
                        'strelka2_snv' : Tool_basics(tool='strelka2',
                                                     step_name='strelka2',
                                                     type='snv',
                                                     info=info,
                                                     ext='.vcf'),
                        'mutect2' : Tool_basics(tool='mutect2',
                                                step_name='mutect2_wgs',
                                                type='',
                                                info=info,
                                                ext='.vcf'),
                        'svaba' : Tool_basics(tool='svaba',
                                              step_name='svaba_wgs',
                                              type='indel',
                                              info=info,
                                              ext='.vcf'),
                      'svaba_sv' : Tool_basics(tool='svaba',
                                            step_name='svaba_wgs',
                                            type='sv',
                                               info=info,
                                               ext='.vcf'),
                        'manta' : Tool_basics(tool='manta',
                                              step_name='manta_wgs',
                                              type='',
                                              info=info,
                                              ext='.vcf')}
    #  =================
    #  Get filenames
    #  =================
    results = Tool_result(info, tool_metadata, tool, type)
    info.results = results
    return True


def deliver(info, pipeline_steps):
    '''
        Copy files to main directory.
    '''
    prep_vcfs(info, pipeline_steps)
    for pair_name in info.pair_names:
        #  =================
        #  Copy files
        #  =================
        if info.library == 'WGS':
            pipe.manta_vcf = [info.results.final_vcfs['manta'][''][pair_name]]
            pipe.bicseq2_txt = [info.results.final_vcfs['bicseq2'][''][pair_name]]
            pipe.lumpy_vcf = [info.results.final_vcfs['lumpy'][''][pair_name]]
            pipe.svaba_sv_vcf = [info.results.final_vcfs['svaba']['sv'][pair_name]]
        if info.library == 'Exome':
            pipe.facets_txt = [info.results.final_vcfs['facets']['cnv'][pair_name]]
        pipe.lancet_vcf = [info.results.final_vcfs['lancet'][''][pair_name]]
        pipe.strelka2_indel_vcf = [info.results.final_vcfs['strelka2']['indel'][pair_name]]
        pipe.strelka2_snv_vcf = [info.results.final_vcfs['strelka2']['snv'][pair_name]]
        pipe.mutect2_vcf = [info.results.final_vcfs['mutect2'][''][pair_name]]
        pipe.svaba_indel_vcf = [info.results.final_vcfs['svaba']['indel'][pair_name]]
        if info.library == 'WGS':
            pipe.deliverables = pipe.manta_vcf + pipe.bicseq2_txt + \
                                pipe.lumpy_vcf + pipe.svaba_sv_vcf + \
                                pipe.lancet_vcf + pipe.strelka2_indel_vcf + \
                                pipe.strelka2_snv_vcf + pipe.mutect2_vcf + \
                                pipe.svaba_indel_vcf
        if info.library == 'Exome':
            pipe.deliverables = pipe.facets_txt + \
                                pipe.lancet_vcf + pipe.strelka2_indel_vcf + \
                                pipe.strelka2_snv_vcf + pipe.mutect2_vcf + \
                                pipe.svaba_indel_vcf
        pipe.deliverables_list = ' '.join(pipe.deliverables)
        pipe.sample_dir = list(info.pair_info[pair_name].sample_dir)
        pipe.deliverables_copy = [pipe.sample_dir[0] + '/' + os.path.basename(deliverable)
                                  for deliverable in pipe.deliverables]
        step_names = ['deliver_calls']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
    return pipeline_steps, len(info.pair_names)





def merge(info, pipeline_steps):
    '''
        Merge VCF files.
    '''
    tool = 'union'
    type = '' # either .snv, .indel or ''
    pipe.reference_fa = info.reference_fa
    #  =================
    #  Get filenames
    #  =================
    prep_vcfs(info, pipeline_steps)
    for num, pair_name in enumerate(info.pair_names):
        pipe.temp_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + tool + '/tmp/' ]
        #  =================
        #  Merge files
        #  =================
        step_names = ['merge_vcfs_exome']
        step_names.append('merge_vcfs_wgs')
        if info.library == 'WGS':
            pipe.manta_vcf = [info.results.final_vcfs['manta'][''][pair_name]]
        pipe.lancet_vcf = [info.results.final_vcfs['lancet'][''][pair_name]]
        pipe.strelka2_indel_vcf = [info.results.final_vcfs['strelka2']['indel'][pair_name]]
        pipe.strelka2_snv_vcf = [info.results.final_vcfs['strelka2']['snv'][pair_name]]
        pipe.mutect2_vcf = [info.results.final_vcfs['mutect2'][''][pair_name]]
        pipe.svaba_vcf = [info.results.final_vcfs['svaba']['indel'][pair_name]]

        final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool
        union_vcf = final_dir + '/' + pair_name + type + '.' + tool + '.v' + info.results.version + '.vcf'
        pipe.merge_vcf = [union_vcf]
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
    return pipeline_steps, len(info.pair_names)


def annotate(info, pipeline_steps):
    '''
       Annotate VCF files.
    '''
    tool = 'annotated'
    type = '' # either .snv, .indel or ''
    pipe.reference_fa = info.reference_fa
    #  =================
    #  Get filenames
    #  =================
    for num, pair_name in enumerate(info.pair_names):
        pipe.temp_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + tool + '/tmp/' ]
        #  =================
        #  Compress files
        #  =================
        step_names = ['compress_vcf']
        final_merge_dir = info.pair_info[pair_name].sample_dir[0] + '/' + 'union'
        pipe.vcf = [final_merge_dir + '/' + pair_name + '.' + 'union' + '.v' + info.results.version + '.vcf']
        pipe.vcf_compressed = [pipe.temp_dir[0] + '/' + pair_name + '.' + 'union' + '.v' + info.results.version + '.vcf.gz']
        pipe.vcf_compressed_index = [pipe.temp_dir[0] + '/' + pair_name + '.' + 'union' + '.v' + info.results.version + '.vcf.gz.tbi']
        step_names.append('index_vcf')
        pipe.VEP_version = info.genome_templates[info.reference]['annotation']['VEP_version']
        pipe.cacheDir = ['/gpfs/commons/resources/ensembl_vep']
        pipe.vep_fastaReference = [info.genome_templates[info.reference]['annotation']['vep_fastaReference']]
        pipe.pluginDir = ['/gpfs/commons/resources/vep_pipeline_custom/Plugins']
        pipe.vep_caddSnp = [info.genome_templates[info.reference]['annotation']['vep_caddSnp']]
        pipe.vep_caddIndel = [info.genome_templates[info.reference]['annotation']['vep_caddIndel']]
        pipe.vep_gnomadExomes = [info.genome_templates[info.reference]['annotation']['vep_gnomadExomes']]
        pipe.vep_gnomadGenomes = [info.genome_templates[info.reference]['annotation']['vep_gnomadGenomes']]
        pipe.vep_clinvarXMLTrait = [info.genome_templates[info.reference]['annotation']['vep_clinvarXMLTrait']]
        pipe.vep_omim = [info.genome_templates[info.reference]['annotation']['vep_omim']]
        pipe.cosmic_coding = [info.genome_templates[info.reference]['cosmic_coding']]
        pipe.cosmic_noncoding = [info.genome_templates[info.reference]['cosmic_noncoding']]
        pipe.vcf_annotated_vep = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.results.version + '.vep.annotated.vcf']
        step_names.append('vep')
        pipe.cosmic_census = [info.genome_templates[info.reference]['cosmic_census']]
        pipe.vcf_annotated_cancer_gene_census = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.results.version + '.cosmic_census.vep.annotated.vcf']
        pipe.add_cancer_gene_census = parent_dir + '/postprocess/add_cancer_gene_census.py'
        step_names.append('add_cosmic')
        pipe.genome = info.reference
        pipe.cancer_resistance_mutations = [info.genome_templates[info.reference]['cancer_resistance_mutations']]
        final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool
        pipe.vcf_annotated = [final_dir + '/' + pair_name + '.' + 'annotated' + '.v' + info.results.version + '.vcf']
        pipe.add_cancer_resistance_mutations = parent_dir + '/postprocess/add_cancer_resistance_mutations.py'
        step_names.append('add_cancer_resistance_mutations')
        
        pipe.vcf_annotated_txt = [final_dir + '/' + pair_name + '.' + 'annotated' + '.v' + info.results.version + '.txt']
        step_names.append('table_vcf')
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
    return pipeline_steps, len(info.pair_names)


def run_pipeline(info):
    '''
        Function to run test workflow for caller VCF merging from kancero.
    '''
    pipeline_steps = info.pipeline_steps
    info.pipe_name = 'deliver'
    info.cores = 1
    info.h_vmem = '4G'
    prior_run_steps=['strelka2', 'lancet',  'lancet_post', 'manta', 'facets', 'excavator2', 'svaba', 'mutect2', 'mutect2_post', 'mantis', 'lumpy', 'svtyper', 'lumpy_post', 'svtyper_filter', 'bicseq2', 'optitype']
    pipeline_steps = pipe.make_pipelines(info, pipe_segment='deliver',
                                         filenamer=deliver,
                                         prior_segements=prior_run_steps,
                                         pipeline_steps=pipeline_steps)
    info.pipe_name = 'merge'
    info.cores = 2
    info.h_vmem = '32G'
    prior_run_steps=['strelka2', 'lancet',  'lancet_post', 'manta', 'facets', 'excavator2', 'svaba', 'mutect2', 'mutect2_post', 'mantis', 'lumpy', 'svtyper', 'lumpy_post', 'svtyper_filter', 'bicseq2', 'optitype']
    pipeline_steps = pipe.make_pipelines(info, pipe_segment='merge',
                                         filenamer=merge,
                                         prior_segements=prior_run_steps,
                                         pipeline_steps=pipeline_steps)
    info.pipe_name = 'annotate'
    info.cores = 2
    info.h_vmem = '32G'
    prior_run_steps=['merge']
    pipeline_steps = pipe.make_pipelines(info, pipe_segment='annotate',
                                      filenamer=annotate,
                                      prior_segements=prior_run_steps,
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
