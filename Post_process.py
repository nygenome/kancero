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
import pairend_distro_function
import csv
import numpy as np
import Report
##########################################################################
##############                    Functions                   ############
##########################################################################

class Tool_basics(object):
    '''
        Object for referencing tool output
    '''
    def __init__(self, tool, step_name, type, info, ext, json_templates_file='config/Pipeline_calling.json', er_suffix=False):
        self.step_name = step_name
        self.ran_step_name = [step_name]
        if tool == 'lumpy':
           self.ran_step_name = ['svtyper_filter']
        # imperfect
        elif tool in ['lancet', 'mutect2']:
            self.ran_step_name = [self.step_name, 'reorder_vcf_columns']
        self.tool = tool
        self.type = type
        self.info = info
        self.ext = ext
        self.er_suffix = er_suffix
        self.json_templates_file = json_templates_file
        #  ==========================================
        #  check if tool run in current kancero call
        #  ==========================================
        self.run = False
        for ran_step_name in self.ran_step_name:
            if ran_step_name in info.prior_run_segments:
                self.run = True
        self.version = self.get_version()
    
    def get_version(self):
        '''
            Return the caller software version
        '''
        version = self.info.get_software_version(self.step_name,
                                                 json_templates_file=self.json_templates_file)
        return version


class Tool_result(object):
    '''
        Object for finding VCF output files
        '''
    def __init__(self, info, tool_metadata, tool, type):
        self.delivered = ['manta', 'strelka2_indel', 'strelka2_snv', 'lumpy', 'lancet', 'mutect2',
                              'svaba_sv', 'svaba_indel', 'bicseq2', 'facets'] # list of tools that get delivered to the main directory
        self.info = info
        self.tool = tool
        self.type = type
        self.tool_metadata = tool_metadata
        self.version = self.info.pipeline_version
        self.final_vcfs = self.get_finals()
        
    def get_compressed(self):
        for tool_name, tool_type in [('strelka2', 'indel'), ('strelka2', 'snv'),
                                     ('mutect2', ''), ('svaba', 'indel'),
                                     ('lancet', ''), ('manta', '')]:
            if tool_type == '':
                tool_type_suffix = tool_type
            else:
                tool_type_suffix = '.' + tool_type
            for pair_name in self.info.pair_names:
                self.info.all_vcf_compressed[pair_name] = []
                self.info.all_vcf_compressed_indices[pair_name] = []
                mnv_vcf = self.get_intermediate(info=self.info,
                                                pair_name=pair_name,
                                                tool_name=tool_name,
                                                type=tool_type_suffix,
                                                filter='split_mnvs')
                self.info.all_vcf_compressed[pair_name].append(mnv_vcf[0] +'.gz')
                self.info.all_vcf_compressed_indices[pair_name].append(mnv_vcf[0] +'.gz.tbi')
    
    def get_finals(self):
        '''
            Compose final VCF path for each tool.
        '''
        final_vcfs = {}
        svtyper_version = self.info.get_software_version('svtyper',
                                                         json_templates_file='config/Pipeline_calling.json')
        for tool_name in self.tool_metadata:
            tool_info = self.tool_metadata[tool_name]
            if tool_name == 'lumpy':
                tool_info.ext = '.svtyper.v' + svtyper_version + '.filtered.vcf'
            if not tool_info.run and self.delivered:
                input_exist = True
                delivered = True
            else:
                input_exist = False
                delivered = False
            tool_v = self.get_tool_v(tool_info, input_exist=input_exist)
            filename_type = self.get_filename_type(tool_info)
            if not tool_info.tool in final_vcfs:
                final_vcfs[tool_info.tool] = {}
            final_vcfs[tool_info.tool][tool_info.type] = {}
            for pair_name in self.info.pair_names:
                file = self.get_final_vcf(tool_v, pair_name, filename_type, tool_info, delivered=delivered)
                #  ==================================================
                #  resolve path if tool not run in this kancero call
                #  ==================================================
                if not tool_info.run:
                    file = self.info.resolve_input_path([file], fast=True)
                    #  ==================================================
                    #  check for caller being done but kancero not delivering
                    #  ==================================================
                    if not file:
                        delivered_oppposite = not delivered
                        file = self.get_final_vcf(tool_v, pair_name, filename_type, tool_info, delivered=delivered_oppposite)
                        file = self.info.resolve_input_path([file], fast=True)
                        if not file and tool_info.er_suffix:
                            file = self.get_final_vcf(tool_v, pair_name, filename_type, tool_info,
                                                      delivered=delivered_oppposite, er_suffix=tool_info.er_suffix)
                            file = self.info.resolve_input_path([file], fast=True)
                        #  ==================================================
                        #  Recursive search
                        #  ==================================================
                        if not file:
                            file = self.get_final_vcf(tool_v, pair_name, filename_type, tool_info, delivered=delivered)
                            file = self.info.resolve_input_path([file], fast=False)
                            if not file and tool_info.er_suffix:
                                file = self.get_final_vcf(tool_v, pair_name, filename_type, tool_info,
                                                          delivered=delivered_oppposite, er_suffix=tool_info.er_suffix)
                                file = self.info.resolve_input_path([file], fast=False)
                    if file:
                        file = file[0]
                    else:
                        file = 'NA'
                final_vcfs[tool_info.tool][tool_info.type][pair_name] = file
        return final_vcfs
    
    def get_tool_v(self, tool_info, input_exist=False):
        '''
            pipeline resolve_input_path will test for directories with version added and without.
            If kancero is being used to run the callers add the version info.
            If kancero is being used to print ER instructions leave the version out.
        '''
        if input_exist:
            tool_v = tool_info.tool
        else:
            if self.info.port:
                tool_v = tool_info.tool
            else:
                tool_v = tool_info.tool + '_' + tool_info.version
        return tool_v

    def get_filename_type(self, tool_info):
        '''
        Add snv, indel, etc for those tools that create multiple output files.
        '''
        if tool_info.type != '':
            filename_type = '.' + tool_info.type
        else:
            filename_type = tool_info.type
        return filename_type

    def get_final_vcf(self, tool_v, pair_name, filename_type, tool_info, delivered=False, er_suffix=False):
        '''
            Construct the vcf path
        '''
        if delivered:
            final_dir = self.info.pair_info[pair_name].sample_dir_in[0]
        else:
            final_dir = self.info.pair_info[pair_name].sample_dir_in[0] + '/' + tool_v
        if er_suffix:
            final_vcf = final_dir + '/' + pair_name + filename_type + '.' + tool_info.tool + '.v' + tool_info.version + tool_info.er_suffix
        else:
            final_vcf = final_dir + '/' + pair_name + filename_type + '.' + tool_info.tool + '.v' + tool_info.version + tool_info.ext
        return final_vcf

    def get_intermediate(self, info, pair_name, tool_name, type='', filter=''):
        '''
            Get an intermediate file to prep for the merge.
        '''
        if type == '':
            tool_info = self.tool_metadata[tool_name]
        else:
            tool_info = self.tool_metadata['_'.join([tool_name, type.replace('.', '')])]
        if self.info.port:
            tool_v = tool_info.tool
        else:
            tool_v = tool_info.tool + '_' + tool_info.version
        self.temp_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v + '/tmp/'
        temp_vcf = [self.temp_dir + '/' + pair_name + type + '.' + tool_info.tool + '.v' + tool_info.version + '.' + filter + '.vcf']
        return temp_vcf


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


def prep_vcfs(info):
    '''
        Prep VCF files by gathering names for all VCF files.
    '''
    tool = 'merged'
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
                         'svaba_indel' : Tool_basics(tool='svaba',
                                                     step_name='svaba_exome',
                                                     type='indel',
                                                     info=info,
                                                     ext='.vcf'),
                         'facets' : Tool_basics(tool='facets',
                                                step_name='facets_exome',
                                                type='cnv',
                                                info=info,
                                                ext='.txt')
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
                                              er_suffix='.filtered.fixed.vcf',
                                              ext='.filtered.vcf'),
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
                        'svaba_indel' : Tool_basics(tool='svaba',
                                              step_name='svaba_wgs',
                                              type='indel',
                                              info=info,
                                              ext='.vcf'),
                      'svaba_sv' : Tool_basics(tool='svaba',
                                            step_name='svaba_wgs',
                                            type='sv',
                                               info=info,
                                               ext='.vcf')}
    #  =================
    #  Get filenames
    #  =================
    info.results = Tool_result(info, tool_metadata, tool, type)
    return True


class CNV_files():
    def __init__(self, info, pair_name):
        '''
            Search for files created and "delivered" to a main directory by a perl pipeline.
        '''
        self.info = info
        self.pair_name = pair_name
        self.cnv_bed = self.lookup(path_from_pair_dir='/' + pair_name + '.cnv.annotated.v' + info.pipeline_version + '.final.bed')
        self.cnv_bed_supp = self.lookup(path_from_pair_dir='/SVAnnotation/CNV/' + pair_name + '.cnv.annotated.v' + info.pipeline_version + '.supplemental.bed')
        if info.library == 'WGS':
            self.sv_final_bed_pe = self.lookup(path_from_pair_dir='/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.final.bedpe')
            self.sv_somatic_final_bed_pe = self.lookup(path_from_pair_dir='/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.somatic.final.bedpe')
            self.sv_somatic_high_final_bed_pe = self.lookup(path_from_pair_dir='/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.somatic.high_confidence.final.bedpe')
            self.sv_supp_bed_pe = self.lookup(path_from_pair_dir='/SVAnnotation/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.somatic.supplemental.bedpe')
            self.sv_somatic_supp_bed_pe = self.lookup(path_from_pair_dir='/SVAnnotation/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.somatic.high_confidence.supplemental.bedpe')
    
    def lookup(self, path_from_pair_dir, steps=['annotate_sv_wgs', 'annotate_cnv_exome']):
        '''Search first in the current project dir and then in the input project dir for
            a file'''
        file = Report.resolve(self.info,
                              older_dir=self.info.pair_info[self.pair_name].sample_dir_in[0],
                              newer_dir=self.info.pair_info[self.pair_name].sample_dir[0],
                              path=path_from_pair_dir,
                              steps=steps)
        return file


def get_deliverables(info, pair_name):
    '''
        Copy files to main directory.
    '''
    #  =================
    #  Copy files
    #  =================
    pipe.sample_dir = list(info.pair_info[pair_name].sample_dir)
    if info.library == 'WGS':
        manta_vcf = [info.results.final_vcfs['manta'][''][pair_name]] # should be manta filtered for delivery
        bicseq2_txt = [info.results.final_vcfs['bicseq2'][''][pair_name]]
        bicseq2_png = [bicseq2_txt[0].replace('.txt', '.png')]
        lumpy_vcf = [info.results.final_vcfs['lumpy'][''][pair_name]]
        svaba_sv_vcf = [info.results.final_vcfs['svaba']['sv'][pair_name]]
    if info.library == 'Exome':
        facets_txt = [info.results.final_vcfs['facets']['cnv'][pair_name]]
        facets_png = [facets_txt[0].replace('.txt', '.png')]
    lancet_vcf = [info.results.final_vcfs['lancet'][''][pair_name]]
    strelka2_indel_vcf = [info.results.final_vcfs['strelka2']['indel'][pair_name]]
    strelka2_snv_vcf = [info.results.final_vcfs['strelka2']['snv'][pair_name]]
    mutect2_vcf = [info.results.final_vcfs['mutect2'][''][pair_name]]
    svaba_indel_vcf = [info.results.final_vcfs['svaba']['indel'][pair_name]]
    final_vcf = [pipe.sample_dir[0] + '/annotated/' + pair_name + '.snv.indel.final.v' + info.pipeline_version + '.annotated.vcf']
    final_txt = [pipe.sample_dir[0] + '/annotated/' + pair_name + '.snv.indel.final.v' + info.pipeline_version + '.annotated.txt']
    organism = info.genome_templates[info.reference]['organism']
    final_maf = [pipe.sample_dir[0] + '/annotated/' + pair_name + '.snv.indel.final.v' + info.pipeline_version + '.annotated.maf']
    supplemental_vcf = [pipe.sample_dir[0] + '/' + '/annotated/' + pair_name + '.snv.indel.supplemental.v' + info.pipeline_version + '.annotated.vcf']
    # bed files
    cnv_files = CNV_files(info, pair_name)
    if info.library == 'WGS':
        deliverables = manta_vcf + bicseq2_txt + \
                            lumpy_vcf + svaba_sv_vcf + \
                            lancet_vcf + strelka2_indel_vcf + \
                            strelka2_snv_vcf + mutect2_vcf + \
                            svaba_indel_vcf
        cnv_deliverables = [cnv_files.cnv_bed, cnv_files.sv_final_bed_pe,
                            cnv_files.sv_somatic_final_bed_pe, cnv_files.sv_somatic_high_final_bed_pe]
    if info.library == 'Exome':
        deliverables = facets_txt + \
                            lancet_vcf + strelka2_indel_vcf + \
                            strelka2_snv_vcf + mutect2_vcf + \
                            svaba_indel_vcf
        cnv_deliverables = [cnv_files.cnv_bed]
    if organism in ['Human']:
        deliverables += final_vcf + \
                                final_txt + \
                                final_maf + \
                                supplemental_vcf
    else:
        deliverables += final_vcf + \
                                final_txt + \
                                supplemental_vcf
    deliverables_list = ' '.join(deliverables)
    deliverables_copy = [pipe.sample_dir[0] + '/' + os.path.basename(deliverable)
                              for deliverable in deliverables]
    return deliverables, deliverables_copy, deliverables_list, cnv_deliverables


def deliver(info, pipeline_steps, sample):
    '''
        Copy files to main directory.
    '''
    pair_name = sample
    pipe.deliverables, pipe.deliverables_copy, pipe.deliverables_list, cnv_deliverables = get_deliverables(info, pair_name)
    step_names = ['deliver_calls']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    return pipeline_steps, len(info.pair_names)


def prep(info, pipeline_steps, sample):
    '''
        Prep VCF files.
    '''
    pair_name = sample
    tool = 'prep'
    type = '' # either .snv, .indel or ''
    pipe.reference_fa = info.reference_fa
    info.all_vcf_compressed[pair_name] = []
    info.all_vcf_compressed_indices[pair_name] = []
    #  =================
    #  Get filenames
    #  =================
    pipe.temp_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + 'merged' + '/tmp']
    for tool_name, tool_type in [('strelka2', 'indel'), ('strelka2', 'snv'),
                  ('mutect2', ''), ('svaba', 'indel'),
                  ('lancet', ''), ('manta', '')]:
        if info.library != 'WGS' and tool_name in ['manta']:
            continue
        if tool_type == '':
            tool_type_suffix = tool_type
        else:
            tool_type_suffix = '.' + tool_type
        #  =================
        #  Rename metadata
        #  =================
        step_names = ['rename_metadata']
        pipe.rename_metadata = parent_dir + '/postprocess/rename_metadata.py'
        if tool_name == 'manta':
            # manta delivers the filtered file but merges the regular
            file = [info.results.final_vcfs[tool_name][tool_type][pair_name].replace('.filtered.fixed.vcf', '.vcf').replace('.filtered.vcf', '.vcf')] # is manta unfiltered for small variant validation
            if not 'manta_wgs' in info.prior_run_segments:
                file_path = Report.resolve(info,
                                      older_dir=info.pair_info[pair_name].sample_dir_in[0],
                                      newer_dir=info.pair_info[pair_name].sample_dir[0],
                                      path='/' + tool_name,
                                      path_post_tool=['/' + os.path.basename(file[0])],
                                      json_templates_file='config/Pipeline_calling.json',
                                      steps=['manta_wgs'])
                file = [file_path]
            pipe.caller_vcf = file
        else:
            pipe.caller_vcf = [info.results.final_vcfs[tool_name][tool_type][pair_name]]
        pipe.tool = tool_name
        pipe.rename_meta_vcf = info.results.get_intermediate(info=info,
                                                             pair_name=pair_name,
                                                             tool_name=tool_name,
                                                             type=tool_type_suffix,
                                                             filter='rename_metadata')
        #  =================
        #  Prep VCF file
        #  =================
        if tool_name == 'manta':
            step_names.append('merge_prep_support')
        else:
            step_names.append('merge_prep')
        pipe.merge_prep = parent_dir + '/postprocess/merge_prep.py'
        pipe.prep_caller_vcf = info.results.get_intermediate(info=info,
                                                             pair_name=pair_name,
                                                             tool_name=tool_name,
                                                             type=tool_type_suffix,
                                                             filter='merge_prep')
        #  =================
        #  Rename VCF w/ tool
        #  =================
        step_names.append('rename_vcf')
        pipe.rename_vcf_py = parent_dir + '/util/rename_vcf.py'
        pipe.normal = info.pair_info[pair_name].normal
        pipe.tumor = info.pair_info[pair_name].tumor
        pipe.rename_vcf = info.results.get_intermediate(info=info,
                                                        pair_name=pair_name,
                                                        tool_name=tool_name,
                                                        type=tool_type_suffix,
                                                        filter='rename')
        #  =================
        #  Compress files
        #  =================
        step_names.append('compress_vcf')
        pipe.vcf = list(pipe.rename_vcf)
        pipe.vcf_compressed = [pipe.rename_vcf[0] + '.gz']
        pipe.vcf_compressed_index = [pipe.rename_vcf[0] + '.gz.tbi']
        step_names.append('index_vcf')
        #  =================
        #  Split multi-allelic
        #  =================
        step_names.append('split_multi_allelic')
        pipe.split_vcf = info.results.get_intermediate(info=info,
                                                       pair_name=pair_name,
                                                       tool_name=tool_name,
                                                       type=tool_type_suffix,
                                                       filter='split')
        #  =================
        #  Split MNVs
        #  =================
        step_names.append('split_mnv')
        pipe.split_mnvs = parent_dir + '/postprocess/split_mnv.py'
        pipe.mnv_vcf = info.results.get_intermediate(info=info,
                                                     pair_name=pair_name,
                                                     tool_name=tool_name,
                                                     type=tool_type_suffix,
                                                     filter='split_mnvs')
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          shell_id=tool_name + tool_type_suffix,
                                          info=info)
        step_names = []
        #  =================
        #  Remove svaba disordered contigs
        #  =================
        # remove after Split multi-allelic b/c bcftools will add back contigs missing the length
        # remove after Split MNVs because must be indexed to be without contigs section_
        if tool_name == 'svaba':
            step_names.append('remove_contig')
            pipe.remove_contig = parent_dir + '/util/remove_contig.py'
            pipe.remove_chrom_vcf = list(pipe.mnv_vcf)
        # =================================
        # Merge sort variables
        # =================================
        step_name='gatk4_merge_sort_vcf'
        step_names.append(step_name)
        pipe.dict = [info.genome_templates[info.reference]['dict']]
        pipe.temp_chrom_vcfs = list(pipe.mnv_vcf)
        pipe.sorted_vcf = [pipe.mnv_vcf[0] + '.gz']
        pipe.sorted_vcf_idx = [pipe.mnv_vcf[0] + '.gz.tbi']
        info.all_vcf_compressed[pair_name].append(pipe.sorted_vcf[0])
        info.all_vcf_compressed_indices[pair_name].append(pipe.sorted_vcf_idx[0])
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          shell_id=tool_name + tool_type_suffix,
                                          new_script_file=False,
                                          info=info)
    return pipeline_steps, len(info.pair_names)
        


def merge_callers(info, pipeline_steps, sample):
    '''
        Merge VCF files for each chrom. Run lancet if
        Lancet may offer needed support
    '''
    pair_name = sample
    tool = 'merge_callers'
    type = '' # either .snv, .indel or ''
    pipe.reference_fa = info.reference_fa
    pipe.dict = [info.genome_templates[info.reference]['dict']]
    info.final_chrom_vcfs = {}
    info.final_chrom_vcfs[pair_name] = []
    pipe.temp_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + 'merged' + '/tmp']
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    for chrom in info.chroms:
        #  =================
        #  merge chromosomes
        #  =================
        step_names = ['merge_callers']
        pipe.temp_chrom_dir = [pipe.temp_dir[0] + '/' + chrom]
        pipe.chrom = chrom
        pipe.all_vcf_compressed = list(info.all_vcf_compressed[pair_name])
        pipe.all_vcf_compressed_indices = list(info.all_vcf_compressed_indices[pair_name])
        pipe.all_vcf_compressed_list = ' '.join(pipe.all_vcf_compressed)
        pipe.merged_chrom_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'merged' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
        if info.library == 'WGS':
            #  =================
            #  start candidate list
            #  =================
            step_names.append('start_candidates')
            interval_list_templates = pipe.read_template(parent_dir, 'config/interval_lists_references.json')
            pipe.known_gene_bed = [interval_list_templates[info.reference][info.interval_list]['bed']]
#                pipe.compressed_mnv_vcf = list(pipe.vcf_compressed)
            pipe.start_chrom_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'start' + '.' + 'merged' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
            #  =================
            #  finish candidate list
            #  =================
            step_names.append('get_candidates')
            pipe.get_candidates = parent_dir + '/postprocess/get_candidates.py'
            pipe.candidate_chrom_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'candidate' + '.' + 'merged' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
            #  =================
            #  convert VCF to BED
            #  =================
            step_names.append('vcf_to_bed')
            pipe.vcf_to_bed = parent_dir + '/util/vcf_to_bed.py'
            pipe.candidate_chrom_bed = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'candidate' + '.' + 'merged' + '.v' + info.pipeline_version + '.' + chrom + '.bed']
            #  =================
            #  run lancet to confirm calls
            #  =================
            step_names.append('lancet_confirm')
            pipe.cores = str(info.cores)
            pipe.lancet_chrom_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'lancet' + '.' + 'merged' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
            #  =================
            #  Compress files
            #  =================
            step_names.append('compress_vcf')
            pipe.vcf = list(pipe.lancet_chrom_vcf)
            pipe.vcf_compressed = [pipe.lancet_chrom_vcf[0] + '.gz']
            pipe.vcf_compressed_index = [pipe.lancet_chrom_vcf[0] + '.gz.tbi']
            pipe.vcf_compressed_lancet = list(pipe.vcf_compressed)
            pipe.vcf_compressed_index_lancet = list(pipe.vcf_compressed_index)
            step_names.append('index_vcf')
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              shell_id=chrom,
                                              info=info)
            #  =================
            #  Compress files
            #  =================
            step_names = ['compress_vcf']
            pipe.vcf = list(pipe.candidate_chrom_vcf)
            pipe.vcf_compressed = [pipe.candidate_chrom_vcf[0] + '.gz']
            pipe.vcf_compressed_index = [pipe.candidate_chrom_vcf[0] + '.gz.tbi']
            pipe.vcf_compressed_candidate = list(pipe.vcf_compressed)
            pipe.vcf_compressed_index_candidate = list(pipe.vcf_compressed_index)
            step_names.append('index_vcf')
            #  =================
            #  Intersect
            #  =================
            step_names.append('intersect_vcfs')
            pipe.vcf_confirmed_candidate = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'confirmed_lancet' + '.' + 'merged' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
            #  =================================================================
            #                   Prep supporting Lancet calls
            #  =================================================================
            #  =================
            #  Rename metadata
            #  =================
            step_names.append('rename_metadata')
            pipe.rename_metadata = parent_dir + '/postprocess/rename_metadata.py'
            pipe.caller_vcf = list(pipe.vcf_confirmed_candidate)
            pipe.tool = 'lancet'
            pipe.rename_meta_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'confirmed_lancet' + '.' + 'rename_metadata' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
            #  =================
            #  Prep VCF file
            #  =================
            step_names.append('merge_prep_support')
            pipe.merge_prep = parent_dir + '/postprocess/merge_prep.py'
            pipe.prep_caller_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'confirmed_lancet' + '.' + 'merge_prep' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
            #  =================
            #  Rename VCF w/ tool
            #  =================
            step_names.append('rename_vcf')
            pipe.rename_vcf_py = parent_dir + '/util/rename_vcf.py'
            pipe.normal = info.pair_info[pair_name].normal
            pipe.tumor = info.pair_info[pair_name].tumor
            pipe.rename_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'confirmed_lancet' + '.' + 'rename' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              shell_id=chrom,
                                              new_script_file=False,
                                              info=info)
            #  =================
            #  Compress files
            #  =================
            step_names = ['compress_vcf']
            pipe.vcf = list(pipe.rename_vcf)
            pipe.vcf_compressed = [pipe.rename_vcf[0] + '.gz']
            pipe.vcf_compressed_index = [pipe.rename_vcf[0] + '.gz.tbi']
            step_names.append('index_vcf')
            #  =================
            #  Split multi-allelic
            #  =================
            step_names.append('split_multi_allelic')
            pipe.split_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'confirmed_lancet' + '.' + 'split' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
            #  =================
            #  Split MNVs
            #  =================
            step_names.append('split_mnv')
            pipe.split_mnvs = parent_dir + '/postprocess/split_mnv.py'
            pipe.mnv_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'confirmed_lancet' + '.' + 'split_mnvs' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
            #  =================
            #  Remove lancet disordered contigs
            #  =================
            # remove after Split multi-allelic b/c bcftools will add back contigs missing the length
            # remove after Split MNVs because must be indexed to be without contigs section
            step_names.append('remove_contig')
            pipe.remove_contig = parent_dir + '/util/remove_contig.py'
            pipe.remove_chrom_vcf = list(pipe.mnv_vcf)
            # =================================
            # Merge sort variables
            # =================================
            step_name='gatk4_merge_sort_vcf'
            step_names.append(step_name)
            pipe.dict = [info.genome_templates[info.reference]['dict']]
            pipe.temp_chrom_vcfs = list(pipe.mnv_vcf)
            pipe.sorted_vcf = [pipe.mnv_vcf[0] + '.gz']
            pipe.sorted_vcf_idx = [pipe.mnv_vcf[0] + '.gz.tbi']
            confirmed_lancet_compressed = list(pipe.sorted_vcf)
            confirmed_lancet_compressed_index = list(pipe.sorted_vcf_idx)
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=pair_name,
                                              shell_id=chrom,
                                              new_script_file=False,
                                              info=info)
            #  =================
            #  Compress files
            #  =================
            step_names = ['compress_vcf']
            pipe.vcf = list(pipe.merged_chrom_vcf)
            pipe.vcf_compressed = [pipe.merged_chrom_vcf[0] + '.gz']
            pipe.vcf_compressed_index = [pipe.merged_chrom_vcf[0] + '.gz.tbi']
            step_names.append('index_vcf')
            #  =================
            #  merge callers
            #  =================
            step_names.append('merge_callers')
            pipe.temp_chrom_dir = [pipe.temp_dir[0] + '/' + chrom]
            pipe.chrom = chrom
            pipe.all_vcf_compressed = [pipe.vcf_compressed[0],
                                       confirmed_lancet_compressed[0]]
            pipe.all_vcf_compressed_indices = [pipe.vcf_compressed_index[0],
                                               confirmed_lancet_compressed_index[0]]
            pipe.all_vcf_compressed_list = ' '.join([pipe.vcf_compressed[0],
                                                    confirmed_lancet_compressed[0]])
            pipe.merged_chrom_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'merged_supported' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
        #  =================
        #  merge columns
        #  =================
        step_names.append('merge_columns')
        pipe.merge_columns = parent_dir + '/postprocess/merge_columns.py'
        pipe.supported_chrom_vcf = list(pipe.merged_chrom_vcf)
        pipe.column_chrom_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'single_column' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
        pipe.normal = info.pair_info[pair_name].normal
        pipe.tumor = info.pair_info[pair_name].tumor
        #  =================
        #  add vcf counts
        #  =================
        step_names.append('add_nygc_allele_counts_to_vcf')
        pipe.add_nygc_allele_counts_to_vcf = parent_dir + '/postprocess/add_nygc_allele_counts_to_vcf.py'
        pipe.pre_counts_chrom_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'pre_count' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
        step_names.append('add_final_allele_counts_to_vcf')
        pipe.add_final_allele_counts_to_vcf = parent_dir + '/postprocess/add_final_allele_counts_to_vcf.py'
        pipe.counts_chrom_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'final' + '.v' + info.pipeline_version + '.' + chrom + '.vcf']
        if info.library == 'WGS':
            new_script_file = False
        else:
            new_script_file = True
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          shell_id=chrom,
                                          new_script_file=new_script_file,
                                          info=info)
        #  =================
        #  Filter Panel of Normals (PON)
        #  =================
        if info.pon:
            pipe.pon_file = [info.pon]
        elif info.library == 'WGS':
            pipe.pon_file = [info.genome_templates[info.reference]['panel_of_normals']['wgs']]
        elif info.library == 'Exome':
            pipe.pon_file = [info.genome_templates[info.reference]['panel_of_normals']['exome']]
        if info.no_filter == False:
            if pipe.pon_file[0] != '':
                step_names = ['filter_pon']
                pipe.filter_pon = parent_dir + '/postprocess/filter_pon.py'
                pipe.counts_chrom_vcf = list(pipe.counts_chrom_vcf)
                pipe.chrom = chrom
                filter = '.pon'
                pipe.pon_out_file = [pipe.temp_chrom_dir[0] + '/' + pair_name + filter + '.' + 'final' + '.v' + info.pipeline_version + '.vcf']
            else:
                pipe.pon_out_file = list(pipe.counts_chrom_vcf)
            #  =================
            #  Filter Germline
            #  =================
            step_names.append('filter_vcf')
            pipe.filter_vcf = parent_dir + '/postprocess/filter_vcf.py'
            pipe.filtered_out_file = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'final' + '.v' + info.pipeline_version + '.filtered.vcf']
            pipe.germ_file = [info.genome_templates[info.reference]['known_germline_variants']]
        else:
            pipe.filtered_out_file = list(pipe.counts_chrom_vcf)
        #  =================
        #  Join SNVs to MNVs
        #  =================
        step_names.append('SNVsToMNVs_CountsBasedFilter_AnnotateHighConf')
        pipe.SNVsToMNVs = parent_dir + '/postprocess/SNVsToMNVs_CountsBasedFilter_AnnotateHighConf.py'
        pipe.final_chrom_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'mnv' + '.' + 'final' + '.v' + info.pipeline_version + '.filtered.vcf']
        #  =================
        #  Add to list
        #  =================
        info.final_chrom_vcfs[pair_name].append(pipe.final_chrom_vcf[0])
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          shell_id=chrom,
                                          new_script_file=False,
                                          info=info)

    return pipeline_steps, len(info.pair_names)


def merge_chroms(info, pipeline_steps, sample):
    '''
        Merge the filtered VCF files.
    '''
    pair_name = sample
    tool = 'merged'
    type = '' # either .snv, .indel or ''
    # =================================
    # Merge sort variables
    # =================================
    step_name='gatk4_merge_sort_vcf'
    step_names = [step_name]
    final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool
    pipe.dict = [info.genome_templates[info.reference]['dict']]
    name_vcfs = False
    try:
        if not pair_name in info.final_chrom_vcfs:
            name_vcfs = True
    except AttributeError:
        name_vcfs = True
    if name_vcfs:
        info.final_chrom_vcfs = {}
        info.final_chrom_vcfs[pair_name] = []
        pipe.temp_dir = [info.pair_info[pair_name].sample_dir[0] + '/' + 'merged' + '/tmp']
        for chrom in info.chroms:
            pipe.temp_chrom_dir = [pipe.temp_dir[0] + '/' + chrom]
            pipe.final_chrom_vcf = [pipe.temp_chrom_dir[0] + '/' + pair_name + '.' + 'mnv' + '.' + 'final' + '.v' + info.pipeline_version + '.filtered.vcf']
            info.final_chrom_vcfs[pair_name].append(pipe.final_chrom_vcf[0])
    pipe.temp_chrom_vcfs = list(info.final_chrom_vcfs[pair_name])
    pipe.sorted_vcf = [final_dir + '/' + pair_name + '.' + tool + '.v' + info.pipeline_version + '.vcf']
    pipe.sorted_vcf_idx = [final_dir + '/' + pair_name + '.' + tool + '.v' + info.pipeline_version + '.vcf.idx']
    #  =================
    #  Reorder column
    #  =================
    step_names.append('reorder_vcf_columns')
    pipe.reorder_vcf = parent_dir + '/util/reorder_vcf.py'
    pipe.normal = info.pair_info[pair_name].normal
    pipe.tumor = info.pair_info[pair_name].tumor
    pipe.raw_snv_vcf = [final_dir + '/' + pair_name + '.' + tool + '.v' + info.pipeline_version + '.vcf']
    pipe.unfiltered_snv_vcf = [final_dir + '/' + pair_name + '.' + tool + '.v' + info.pipeline_version + '.vcf']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    return pipeline_steps, len(info.pair_names)


def annotate(info, pipeline_steps, sample):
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
    final_merge_dir = info.pair_info[pair_name].sample_dir[0] + '/' + 'merged'
    pipe.vcf = [final_merge_dir + '/' + pair_name + '.' + 'merged' + '.v' + info.pipeline_version + '.vcf']
    pipe.vcf_compressed = [pipe.temp_dir[0] + '/' + pair_name + '.' + 'merged' + '.v' + info.pipeline_version + '.vcf.gz']
    pipe.vcf_compressed_index = [pipe.temp_dir[0] + '/' + pair_name + '.' + 'merged' + '.v' + info.pipeline_version + '.vcf.gz.tbi']
    step_names.append('index_vcf')
    pipe.VEP_version = info.genome_templates[info.reference]['annotation']['VEP_version']
    pipe.cacheDir = ['/gpfs/commons/resources/ensembl_vep']
    pipe.vep_fastaReference = [info.genome_templates[info.reference]['annotation']['vep_fastaReference']]
    pipe.pluginDir = ['/gpfs/commons/resources/vep_pipeline_custom/Plugins']
    # ================
    # final VCF naming
    # ================
    final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool
    pipe.vcf_annotated = [final_dir + '/' + pair_name + '.snv.indel.supplemental' + '.v' + info.pipeline_version + '.annotated.vcf']
    pipe.vcf_annotated_vep = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.pipeline_version + '.vep.annotated.vcf']
    pipe.fathmm_py = [parent_dir + '/postprocess/fathmm.py']
    if pipe.VEP_version == 'GRCm38':
        step_names.append('vep_mouse')
        step_names.append('annotate_id')
        pipe.annotate_id = parent_dir + '/postprocess/annotate_id.py'
        pipe.vcf_annotated_resistance = list(pipe.vcf_annotated_vep) # stand in if non-human sample
        pipe.vcf_annotated_id = list(pipe.vcf_annotated)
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
        pipe.vcf_annotated_cancer_gene_census = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.pipeline_version + '.cosmic_census.vep.annotated.vcf']
        pipe.add_cancer_gene_census = parent_dir + '/postprocess/add_cancer_gene_census.py'
        step_names.append('add_cosmic')
#        pipe.add_civic =  parent_dir + '/postprocess/add_civic.py'
#        pipe.vcf_annotated_civic = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.pipeline_version + '.civic.vep.annotated.vcf']
#        step_names.append('add_civic')
        pipe.genome = info.reference
        step_names.append('add_cancer_resistance_mutations')
        pipe.cancer_resistance_mutations = [info.genome_templates[info.reference]['cancer_resistance_mutations']]
        pipe.vcf_annotated_resistance = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.pipeline_version + '.resistance.vep.annotated.vcf']
        pipe.add_cancer_resistance_mutations = parent_dir + '/postprocess/add_cancer_resistance_mutations.py'
        step_names.append('annotate_id')
        pipe.annotate_id = parent_dir + '/postprocess/annotate_id.py'
        pipe.vcf_annotated_id = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.pipeline_version + '.id.vep.annotated.vcf']
#        pipe.vcf_annotated_id = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.pipeline_version + '.id.vep.annotated.vcf']
#        step_names.append('chasmplus')
#        pipe.chasmplus_version = info.genome_templates[info.reference]['annotation']['chasmplus_version']
#        pipe.vcf_annotated_chasmplus = [pipe.temp_dir[0] + '/' + pair_name + '.v' + info.pipeline_version + '.chasmplus.vep.annotated.vcf']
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
    pipe.main_vcf = [final_dir + '/' + pair_name +  main_indicator + '.v' + info.pipeline_version + '.annotated.vcf']
    pipe.vcf_annotated_txt = [final_dir + '/' + pair_name + main_indicator + '.v' + info.pipeline_version + '.annotated.txt']
    pipe.normal = info.pair_info[pair_name].normal
    pipe.tumor = info.pair_info[pair_name].tumor
    step_names.append('table_vcf')
    pipe.make_txt = parent_dir + '/postprocess/make_txt.py'
    if info.genome_templates[info.reference]['organism'] == 'Human':
        pipe.make_maf = parent_dir + '/postprocess/make_maf.py'
        pipe.maf = [final_dir + '/' + pair_name + main_indicator + '.v' + info.pipeline_version + '.annotated.maf']
        pipe.ensembl_entrez = [info.genome_templates[info.reference]['ensembl_entrez']]
        pipe.library = info.library
        step_names.append('vcf_to_maf')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    return pipeline_steps, len(info.pair_names)


def deconstructsig(info, pipeline_steps, sample):
    '''
        Run DeconstructSig for mutational signatures
    '''
    pair_name = sample
    pipe.pair_name = pair_name
    tool = 'deconstructsig'
    type = '' # either .snv, .indel or ''
    deconstructsig_version = info.get_software_version('deconstructsig')
    if info.port:
        tool_v = 'deconstructsig'
    else:
        tool_v = 'deconstructsig_' + deconstructsig_version
    pipe.reference_fa = info.reference_fa
    pipe.tumor = info.pair_info[pair_name].tumor
    if 'annotate' in info.run_steps:
        annotated_final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + 'annotated'
    else:
        annotated_final_dir = info.pair_info[pair_name].sample_dir_in[0] + '/'
    main_indicator = '.snv.indel.final'
    pipe.main_vcf = [annotated_final_dir + '/' + pair_name +  main_indicator + '.v' + info.pipeline_version + '.annotated.vcf']
    if not 'annotate' in info.run_steps:
        pipe.main_vcf = info.resolve_input_path(pipe.main_vcf)
    final_dir = info.pair_info[pair_name].sample_dir[0] + '/' + 'annotated'
    tool_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool_v
    pipe.header = [parent_dir + '/mutational_sig/header.txt']
    pipe.highconfidence = [tool_dir + '/' + pair_name + '.annotated.highconfidence.txt']
    pipe.diff = [tool_dir + '/' + pair_name + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.diff.txt']
    pipe.input = [tool_dir + '/' + pair_name + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.input.txt']
    pipe.old = [tool_dir + '/' + pair_name + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.old.txt']
    pipe.trinuc = [tool_dir + '/' + pair_name + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.trinucleotidecounts.txt']
    pipe.highconfidence_png = [tool_dir + '/' + pair_name + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.png']
    pipe.highconfidence_txt = [tool_dir + '/' + pair_name + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.txt']
    pipe.reconstructed = [tool_dir + '/' + pair_name + '.deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence.reconstructed.txt']
    VEP_version = info.genome_templates[info.reference]['annotation']['VEP_version']
    if VEP_version == 'GRCh38':
        step_names = ['deconstructsig_prep_38']
    elif VEP_version == 'GRCh37':
        step_names = ['deconstructsig_prep_37']
    pipe.deconstructSig = parent_dir + '/mutational_sig/run_deconstructSigs.v2.R'
    pipe.plotting = [parent_dir + '/mutational_sig/plotting.R']
    if info.library == 'WGS':
        pipe.customFasta = [info.genome_templates[info.reference]['deconstructsigs']]
        pipe.deconstructsigs_bed = [info.genome_templates[info.reference]['deconstructsigs_bed']]
    else:
        pipe.customFasta = [info.interval_list_templates[info.reference][info.interval_list]['deconstructsigs']['fasta']]
        pipe.deconstructsigs_bed = [info.interval_list_templates[info.reference][info.interval_list]['deconstructsigs']['bed']]
    pipe.deconstructsigs_bs = info.genome_templates[info.reference]['deconstructsigs_bs']
    pipe.suffix = 'deconstructSigs.v' + deconstructsig_version + '.signatures.highconfidence'
    step_names.append('deconstructsig')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    return pipeline_steps, len(info.pair_names)



def annotate_sv_cnv(info, pipeline_steps, sample):
    '''
        Merge and annotate BED files. Script
        files have lots of hard coded paths
        will need to be changed if anything is updated for
        CNV SV pipeline!!!
    '''
    pair_name = sample
    tool = 'SVAnnotation'
    type = '' # either .snv, .indel or ''
    pipe.reference_fa = info.reference_fa
    pipe.VEP_version = info.genome_templates[info.reference]['annotation']['VEP_version']
    pipe.read_length = info.read_length
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    #  =================
    #  Get filenames
    #  =================
    step_names = []
    if info.library == 'Exome':
        pipe.facets_txt = [info.results.final_vcfs['facets']['cnv'][pair_name]]
        tool_info = info.results.tool_metadata['facets']
        pipe.tool_v = tool_info.tool + '_' + tool_info.version
    elif info.library == 'WGS':
        tool_info = info.results.tool_metadata['bicseq2']
        pipe.tool_v = tool_info.tool + '_' + tool_info.version
        pipe.manta_vcf = [info.results.final_vcfs['manta'][''][pair_name]] # should be manta filtered for SV annotation
        pipe.bicseq2_txt = [info.results.final_vcfs['bicseq2'][''][pair_name]]
        pipe.lumpy_vcf = [info.results.final_vcfs['lumpy'][''][pair_name]]
        pipe.svaba_sv_vcf = [info.results.final_vcfs['svaba']['sv'][pair_name]]
    step_names.append('annotate_sv_wgs')
    pipe.project = [info.out_dir]
    pipe.pair_name = pair_name
    pipe.sample_dir = info.pair_info[pair_name].sample_dir
    pipe.SVAnnotation_dir = [info.pair_info[pair_name].sample_dir[0] + '/SVAnnotation/']
    final_dir = info.pair_info[pair_name].sample_dir[0]
    tool_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool
    # input
    pipe.main_cnv = [tool_dir + '/CNV/' + pair_name + '/' + pair_name + '.meta.merged.anno.genes.main.bed']
    pipe.supplemental_cnv = [tool_dir + '/CNV/' + pair_name + '/' + pair_name + '.meta.merged.anno.genes.gFeatures.supplemental.bed']
    pipe.genes_splazers3 = [tool_dir + '/' + pair_name + '/' + pair_name + '.meta.merged.anno.genes.splazers3.tumor.normal.bedpe']
    pipe.main_splazers3_somatic = [tool_dir + '/' + pair_name + '/' + pair_name + '.meta.merged.anno.genes.splazers3.tumor.normal.somatic.main.bedpe']
    pipe.supplemental_gFeatures = [tool_dir + '/' + pair_name + '/' + pair_name + '.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.supplemental.bedpe']
    pipe.main_high_conf_main = [tool_dir + '/' + pair_name + '/' + pair_name + '.meta.merged.anno.genes.splazers3.tumor.normal.somatic.high.conf.main.bedpe']
    pipe.supplemental_high_conf = [tool_dir + '/' + pair_name + '/' + pair_name + '.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.high.conf.supplemental.bedpe']
    pipe.genes_log2 = [tool_dir + '/CNV/' + pair_name + '/qc/' + pair_name + '.cnv.genes.log2']
    # output
    pipe.deliv_final_bedpe = [info.pair_info[pair_name].sample_dir[0] + '/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.somatic.final.bedpe']
    pipe.deliv_high_final_bedpe = [info.pair_info[pair_name].sample_dir[0] + '/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.somatic.high_confidence.final.bedpe']
    pipe.supplemental_bedpe = [tool_dir + '/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.somatic.supplemental.bedpe']
    pipe.high_supplemental_bedpe = [tool_dir + '/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.somatic.high_confidence.supplemental.bedpe']
    step_names.append('annotate_cnv_exome')
    pipe.supplemental_bed = [tool_dir + '/CNV/' + pair_name + '.cnv.annotated.v' + info.pipeline_version + '.supplemental.bed']
    pipe.final_bed = [final_dir + '/' + pair_name + '.cnv.annotated.v' + info.pipeline_version + '.final.bed']
    step_names.append('deliver_sv_cnv')
    step_names.append('deliver_sv_cnv_exome')
    if info.library == 'Exome':
        pipe.wes = '1'
    elif info.library == 'WGS':
        pipe.wes = '0'
    pipe.CNV_main_header = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/benchmark/SV_scripts/sv_calling_and_annotation/annotation_bedpe_v6/CNV_main.header.txt']
    pipe.CNV_main_supp = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/benchmark/SV_scripts/sv_calling_and_annotation/annotation_bedpe_v6/CNV_supp.header.txt']
    pipe.SV_main_header = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/benchmark/SV_scripts/sv_calling_and_annotation/annotation_bedpe_v6/SV_main.header.txt']
    pipe.SV_main_supp = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/benchmark/SV_scripts/sv_calling_and_annotation/annotation_bedpe_v6/SV_supp.header.txt']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    return pipeline_steps, len(info.pair_names)


def run_pipeline(info):
    '''
        Function to run test workflow for caller VCF merging from kancero.
    '''
    pipeline_steps = info.pipeline_steps
    info.prior_run_segments = [pipeline_step.step_name for pipeline_step in pipeline_steps if pipeline_step.job_id != '']
    info.tools_to_prep = ['strelka2_indel', 'strelka2_snv',
                          'mutect2', 'svaba_indel',
                          'lancet', 'manta']
    info.all_vcf_compressed = {}
    info.all_vcf_compressed_indices = {}
    if 'prep' in info.run_steps or 'merge_callers' in info.run_steps or 'annotate_sv_cnv' in info.run_steps or 'deliver' in info.run_steps:
        prep_vcfs(info)
    if 'merge_callers' in info.run_steps and 'prep' not in info.run_steps:
        info.results.get_compressed()
    for pair_name in set(info.pair_names):
        info.pipe_name = 'prep'
        info.cores = 2
        if not info.high_mem:
            info.h_vmem = '8G'
            time='4:00:00'
        else:
            info.h_vmem = '32G'
            time='24:00:00'
        prior_run_steps=['strelka2', 'lancet',  'lancet_post', 'manta', 'svaba', 'mutect2', 'mutect2_post']
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='prep',
                                             filenamer=prep,
                                             prior_segments=prior_run_steps,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        info.pipe_name = 'merge_callers'
        if not info.high_mem:
            info.cores = 4
            info.h_vmem = '40G'
            time='30:00:00'
        else:
            info.cores = 8
            info.h_vmem = '60G'
            time='48:00:00'
        prior_run_steps=['prep']
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='merge_callers',
                                             filenamer=merge_callers,
                                             prior_segments=prior_run_steps,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             run_validate_pipeline=False,
                                             time=time)
        info.pipe_name = 'merge_chroms'
        if not info.high_mem:
            info.cores = 4
            info.h_vmem = '4G'
            time='0:20:00'
        else:
            info.cores = 8
            info.h_vmem = '16G'
            time='24:00:00'
        prior_run_steps=['merge_callers']
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='merge_chroms',
                                             filenamer=merge_chroms,
                                             prior_segments=prior_run_steps,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             run_validate_pipeline=False,
                                             time=time)
        info.pipe_name = 'annotate'
        if not info.high_mem:
            info.cores = 4
            info.h_vmem = '8G'
            time='3:00:00'
        else:
            info.cores = 4
            info.h_vmem = '32G'
            time='24:00:00'
        VEP_version = info.genome_templates[info.reference]['annotation']['VEP_version']
        if VEP_version == 'GRCm38':
            info.h_vmem = '64G' # '32G' failed due to mem for a mouse project
        prior_run_steps=['merge_chroms']
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='annotate',
                                             filenamer=annotate,
                                             prior_segments=prior_run_steps,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        if info.genome_templates[info.reference]['organism'] == 'Human':
            info.pipe_name = 'deconstructsig'
            info.cores = 1
            info.h_vmem = '8G'
            prior_run_steps=['annotate']
            pipeline_steps = pipe.make_pipelines(info, pipe_segment='deconstructsig',
                                                 filenamer=deconstructsig,
                                                 prior_segments=prior_run_steps,
                                                 sample=pair_name,
                                                 pipeline_steps=pipeline_steps,
                                                 time='0:20:00')
        info.pipe_name = 'annotate_sv_cnv'
        info.cores = 1
        info.h_vmem = '4G'
        if not info.high_mem:
            time='3:00:00'
        else:
            time='24:00:00'
        sv_prior_run_steps=['manta', 'facets', 'excavator2', 'svaba', 'lumpy',
                            'svtyper', 'lumpy_post', 'svtyper_filter', 'bicseq2']
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='annotate_sv_cnv',
                                             filenamer=annotate_sv_cnv,
                                             prior_segments=sv_prior_run_steps,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time=time)
        info.pipeline_steps = pipeline_steps
        prior_run_steps=['strelka2', 'lancet',  'lancet_post', 'manta', 'facets', 'excavator2', 'svaba', 'mutect2', 'mutect2_post', 'mantis', 'lumpy', 'svtyper', 'lumpy_post', 'svtyper_filter', 'bicseq2', 'optitype', 'annotate', 'merge_chroms', 'deconstructsig', 'merge_callers', 'prep']
        info.pipe_name = 'deliver'
        info.cores = 1
        info.h_vmem = '4G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='deliver',
                                             filenamer=deliver,
                                             prior_segments=prior_run_steps,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps,
                                             time='0:20:00')
        info.pipeline_steps = pipeline_steps
    return info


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
