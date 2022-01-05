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
import getpass
import bs4
##########################################################################
##############                    Functions                   ############
##########################################################################

def find_older_dir(info, older_dir, newer_dir):
    '''
        The original input dir is replaced by the output dir when the full pipeline is run.
        The original input dir is used as the final alternat dir for info.
    '''
    if older_dir == newer_dir and len(info.alternate_project_dirs) > 0:
        original_pattern = info.alternate_project_dirs[-1]
        older_dir = older_dir.replace(info.project, original_pattern)
        return older_dir
    return older_dir



def resolve(info, older_dir, newer_dir, path,
            steps, path_post_tool=False,
            json_templates_file='config/Post_process.json',
            fast=True, override_resolve=False):
    '''
        Locate file if possible. Skip if this runs as part of an
        entire pipeline (then default filename should work)
    '''
    older_dir = find_older_dir(info, older_dir, newer_dir)
    run = [step for step in steps if step in info.prior_run_segments]
    # decide to resolve path
    if len(run) > 0:
        dir = newer_dir
        resolve = False
    else:
        dir = older_dir
        resolve = True
    # determine tool version if needed
    tool_version = ''
    if path_post_tool:
        currently_queued = False
        for step in steps:
            if step in info.prior_run_segments:
                currently_queued = step
                version = info.get_software_version(step,
                                                    json_templates_file=json_templates_file)
        if info.port or not currently_queued:
            version = info.get_software_version(steps[0],
                                                json_templates_file=json_templates_file)
            tool_version = ''
        else:
            version = info.get_software_version(currently_queued,
                                                json_templates_file=json_templates_file)
            tool_version = '_' + version
        path_post_tool_str = version.join(path_post_tool)
    else:
        path_post_tool_str = ''
    file = dir + path + tool_version + path_post_tool_str
    if resolve:
        file = info.resolve_input_path([file], fast=fast)
        # check prior ER runs to out dir
        if not file:
            dir = newer_dir
            file = ''.join([x for x in [dir, path, tool_version, path_post_tool_str] if x])
            file = info.resolve_input_path([file], fast=fast)
            # check prior kancero runs to out dir
            if not file and len(steps) > 0:
                try:
                    version = info.get_software_version(steps[0],
                                                        json_templates_file=json_templates_file)
                    tool_version = '_' + version
                except KeyError:
                    version = ''
                    tool_version = ''
                if path_post_tool:
                    path_post_tool_str = version.join(path_post_tool)
                else:
                    path_post_tool_str = path_post_tool
                file = ''.join([x for x in [dir, path, tool_version, path_post_tool_str] if x])
                file = info.resolve_input_path([file], fast=fast)
                # check prior kancero runs to in dir
                if not file:
                    dir = older_dir
                    file = ''.join([x for x in [dir, path, tool_version, path_post_tool_str] if x])
                    file = info.resolve_input_path([file], fast=fast)
                    if not file:
                        return 'NA'
            elif len(steps) == 0:
                return 'NA'
        return file[0]
    return file


def reconcile(dict_a, dict_b):
    '''
        Grab files in alt input directories if they exist there.
        Only runs on highly convoluted projects with a high mix of
        ER and kancero run steps and directories.
    '''
    new_dict = {}
    for key in dict_a.keys():
        try:
            alt = dict_a[key][0]
        except (KeyError, TypeError):
            alt = 'NA'
        try:
            alt_b = dict_b[key][0]
        except (KeyError, TypeError):
            alt_b = 'NA'
        if dict_a[key] == 'NA' or alt == 'NA':
            if dict_b[key] != 'NA' or alt_b != 'NA':
                new_dict[key] = dict_b[key]
            else:
                new_dict[key] = dict_a[key]
        else:
            new_dict[key] = dict_a[key]
    return new_dict



def get_version(step_name, info, json_templates_file='config/Pipeline_calling.json'):
    '''
    Return the caller software version
    '''
    step_templates = pipe.read_template(info.parent_dir, json_templates_file)
    version = step_templates[step_name]['version']
    libraries = step_templates[step_name]['libraries']
    if info.library in libraries:
        return version
    return False

def lookup_signatures(pair_name, sample_id, info, cosmicv3 = False):
    '''Check for file using TUMOR.suffix or TUMOR--NORMAL.suffix'''
    tool = 'deconstructSigs'
    if cosmicv3:
        signatures = resolve(info,
                       older_dir=info.pair_info[pair_name].sample_dir_in[0],
                       newer_dir=info.pair_info[pair_name].sample_dir[0],
                       path='/' + tool.lower()[:-1],
                       path_post_tool=['/' + sample_id + '.' + tool + '.v1.9.0.signatures.highconfidence.cosmicv3.txt'],
                           json_templates_file='config/Post_process.json',
                                steps=['deconstructsig'])
    else:
        signatures = resolve(info,
                         older_dir=info.pair_info[pair_name].sample_dir_in[0],
                         newer_dir=info.pair_info[pair_name].sample_dir[0],
                         path='/' + tool.lower()[:-1],
                         path_post_tool=['/' + sample_id + '.' + tool + '.v',
                                         '.signatures.highconfidence.txt'],
                         json_templates_file='config/Post_process.json',
                         steps=['deconstructsig'])
    tri_nuc_file = resolve(info,
                           older_dir=info.pair_info[pair_name].sample_dir_in[0],
                           newer_dir=info.pair_info[pair_name].sample_dir[0],
                           path='/' + tool.lower()[:-1],
                           path_post_tool=['/' + sample_id + '.' + tool + '.v',
                                           '.signatures.highconfidence.trinucleotidecounts.txt'],
                           json_templates_file='config/Post_process.json',
                           steps=['deconstructsig'])
    reconstructed = resolve(info,
                            older_dir=info.pair_info[pair_name].sample_dir_in[0],
                            newer_dir=info.pair_info[pair_name].sample_dir[0],
                            path='/' + tool.lower()[:-1],
                            path_post_tool=['/' + sample_id + '.' + tool + '.v',
                                            '.signatures.highconfidence.reconstructed.txt'],
                            json_templates_file='config/Post_process.json',
                            steps=['deconstructsig'])
    diff_txt = resolve(info,
                       older_dir=info.pair_info[pair_name].sample_dir_in[0],
                       newer_dir=info.pair_info[pair_name].sample_dir[0],
                       path='/' + tool.lower()[:-1],
                       path_post_tool=['/' + sample_id + '.' + tool + '.v',
                                       '.signatures.highconfidence.diff.txt'],
                           json_templates_file='config/Post_process.json',
                                steps=['deconstructsig'])
    return signatures, tri_nuc_file, reconstructed, diff_txt

def make_manifest(info, pair_name):
    '''
        Write manifest for reports script.
    '''
    report_info = {}
    # ========================
    # General info
    # ========================
    report_info['project'] = info.project
    report_info['project_name'] = info.project_name
    report_info['library'] = info.library
    report_info['sample_id'] = pair_name
    report_info['organism'] = info.genome_templates[info.reference]['organism']
    report_info['severe'] = info.severe
    report_info['samples'] = info.samples
    report_info['pair_names'] = info.pair_names
    tumor = info.pair_info[pair_name].tumor
    normal = info.pair_info[pair_name].normal
    report_info['tumor'] = tumor
    report_info['normal'] = normal
    # ========================
    # Tool info
    # ========================
    # Alignment
    align_names = ['BWA', 'ShortAlignMark', 'GATK', 'Novosort']
    align_tools = ['align_bwa_mem', 'short_align_mark', 'fixmate', 'novosort_mark_dup']
    align_versions = [get_version(step_name, info, json_templates_file='config/preprocess_beta.json') for step_name in align_tools]
    report_info['align_refs'] = {'Tool' : align_names,
                'Version' : align_versions}
    # Calling
    calling_names = ['Strelka2', 'Lancet', 'Manta', 'Facets',
                     'Excavator2', 'Svaba', 'Svaba', 'Mutect2', 'Mutect2',
                     'Mantis', 'Mantis', 'Lumpy', 'SVtyper', 'Bicseq2',
                     'OptiType', 'Kourami', 'HaplotypeCaller']
    calling_tools = ['strelka2', 'lancet_exome', 'manta_wgs', 'facets_exome',
                     'excavator2_target', 'svaba_wgs', 'svaba_exome',
                     'mutect2_wgs', 'mutect2_exome', 'mantis_wgs', 'mantis_exome', 'lumpy_wgs',
                     'svtyper', 'bicseq2_wgs', 'optitype',
                     'kourami', 'haplotypecaller']
    calling_versions = [get_version(step_name, info,
                                    json_templates_file='config/Pipeline_calling.json')
                        for step_name in calling_tools]
    report_info['calling_refs'] = {'Tool' : calling_names,
                                    'Version' : calling_versions}
    # Annotation
    annot_names = ['VEP']
    annot_tools = ['vep']
    annot_versions = [get_version(step_name, info, json_templates_file='config/Post_process.json') for step_name in annot_tools]
    report_info['annot_refs'] = {'Tool' : annot_names,
                'Version' : annot_versions}
    report_info['VEP_version'] = info.genome_templates[info.reference]['annotation']['VEP_version']
    report_info['pipeline_version'] = info.pipeline_version
    report_info['platform'] = 'platform'
    # COSMIC v3
    report_info['cosmic_v3'] = info.cosmic_v3
    report_info['no_circos'] = info.no_circos
    # ========================
    # VCF files
    # ========================
    report_info['reports_out_dir'] = info.out_dir + '/compbio/Reports'
    report_info['chroms'] = info.chroms
    report_info['out_dir'] = info.out_dir + '/compbio/Reports/tmp/' + pair_name + '/'
    union_annotated_vaf = resolve(info,
                                  older_dir=info.pair_info[pair_name].sample_dir_in[0],
                                  newer_dir=info.pair_info[pair_name].sample_dir[0],
                                  path='/' + pair_name + '.snv.indel.supplemental.v' + info.pipeline_version + '.annotated.vcf',
                                  steps=['vep', 'vep_mouse'])
    if union_annotated_vaf == 'NA':
        log.error('Missing union_annotated_vaf ' + union_annotated_vaf)
    report_info['union_annotated_vaf'] = [union_annotated_vaf]
    # MAF
    maf = resolve(info,
                  older_dir=info.pair_info[pair_name].sample_dir_in[0],
                  newer_dir=info.pair_info[pair_name].sample_dir[0],
                  path='/' + pair_name + '.snv.indel.final.v' + info.pipeline_version + '.annotated.maf',
                  steps=['vcf_to_maf'])
    if maf == 'NA':
        log.error('Missing maf ' + maf)
    report_info['maf'] = [maf]
    # Mutational Sigs
    signatures, tri_nuc_file, reconstructed, diff_txt = lookup_signatures(pair_name,
                                                                          sample_id=pair_name,
                                                                          info=info, cosmicv3=info.cosmic_v3)
    if not signatures:
        signatures, tri_nuc_file, reconstructed, diff_txt = lookup_signatures(pair_name,
                                                                              sample_id=report_info['tumor'],
                                                                              info=info, cosmicv3=info.cosmic_v3)
    report_info['tri_nuc_file'] = [tri_nuc_file]
    report_info['reconstructed'] = [reconstructed]
    report_info['diff_txt'] = [diff_txt]
    report_info['signatures'] = [signatures]
    # Mantis
    tool = 'mantis'
    if info.library == 'WGS':
        library = info.library
    elif info.library == 'Exome':
        library = 'WXS'
    if info.library == 'Exome':
        mantis_file = resolve(info,
                              older_dir=info.pair_info[pair_name].sample_dir_in[0],
                              newer_dir=info.pair_info[pair_name].sample_dir[0],
                              path='/' + tool,
                              path_post_tool=['/' + pair_name + '.' + tool + '.v',
                                              '.'  + library + '.status.final.tsv'],
                              json_templates_file='config/Pipeline_calling.json',
                              steps=['mantis_exome', 'mantis_wgs'])
        # try old output name
        if mantis_file == 'NA':
            mantis_file = resolve(info,
                                  older_dir=info.pair_info[pair_name].sample_dir_in[0],
                                  newer_dir=info.pair_info[pair_name].sample_dir[0],
                                  path='/' + tool,
                                  path_post_tool=['/' + pair_name + '.' + tool + '.v',
                                                  '.'  + library + '-targeted.status.final.tsv'],
                                  json_templates_file='config/Pipeline_calling.json',
                                  steps=['mantis_exome', 'mantis_wgs'])
    elif info.library == 'WGS':
        mantis_file = resolve(info,
                              older_dir=info.pair_info[pair_name].sample_dir_in[0],
                              newer_dir=info.pair_info[pair_name].sample_dir[0],
                              path='/' + tool,
                              path_post_tool=['/' + pair_name + '.' + tool + '.v',
                                              '.'  + library + '-targeted.status.final.tsv'],
                              json_templates_file='config/Pipeline_calling.json',
                              steps=['mantis_exome', 'mantis_wgs'])
    report_info['mantis'] = [mantis_file]
    tool = 'optitype'
    hla_file = resolve(info,
                       older_dir=info.sample_info[normal].sample_dir_in[0],
                       newer_dir=info.sample_info[normal].sample_dir[0],
                       path='/analysis/' + tool,
                       path_post_tool=['/' + normal + '_' + tool + '.v',
                                       '_result.tsv'],
                       json_templates_file='config/Pipeline_calling.json',
                       steps=['optitype'])
    # get old HLA filename
    if hla_file == 'NA':
        hla_file = resolve(info,
                           older_dir=info.pair_info[pair_name].sample_dir_in[0],
                           newer_dir=info.pair_info[pair_name].sample_dir[0],
                           path='/' + tool,
                           path_post_tool=['/' + pair_name + '_' + tool + '.v',
                                           '_result.tsv'],
                           json_templates_file='config/Pipeline_calling.json',
                           steps=['optitype'])
    report_info['hla_file'] = [hla_file]
    # kourami
    tool = 'kourami'
    kourami_file = resolve(info,
                           older_dir=info.sample_info[normal].sample_dir_in[0],
                           newer_dir=info.sample_info[normal].sample_dir[0],
                           path='/analysis/' + tool,
                           path_post_tool=['/' + normal + '.result'],
                           json_templates_file='config/Pipeline_calling.json',
                           steps=['kourami'])
    if not kourami_file:
        kourami_file = resolve(info,
                               older_dir=info.sample_info[normal].sample_dir_in[0],
                               newer_dir=info.sample_info[normal].sample_dir[0],
                               path='/' + tool,
                               path_post_tool=['/' + normal + '.result'],
                               json_templates_file='config/Pipeline_calling.json',
                               steps=['kourami'])
    report_info['kourami_file'] = [kourami_file]
    tool = 'haplotypecaller'
    if normal in ['NA12878', 'C57BL-6J-TruSeqPCRfree-Mouse']:
        baf_txt = 'NA' # placeholder file for tumor-only projects
    else:
        tool = 'haplotypecaller' # needs haplotype caller version
        version = info.get_software_version('haplotypecaller',
                                            json_templates_file='config/Pipeline_plus.json')
        baf_txt = resolve(info,
                          older_dir=info.pair_info[pair_name].sample_dir_in[0],
                          newer_dir=info.pair_info[pair_name].sample_dir[0],
                          path='/baf/' + pair_name + '.haplotypecaller.v' + version + '.baf.txt',
                          json_templates_file='config/Pipeline_plus.json',
                          steps=['calc_baf'])
    report_info['baf_file'] = [baf_txt]
    if info.genome_templates[info.reference]['organism'] == 'Human':
        hc_vcf = resolve(info,
                          older_dir=info.sample_info[normal].sample_dir_in[0],
                          newer_dir=info.sample_info[normal].sample_dir[0],
                          path='/variants/' + normal + '.recalibrated.haplotypeCalls.norm.annotated.vcf',
                          steps=['germ_vep'])
    else:
        hc_vcf = resolve(info,
                         older_dir=info.sample_info[normal].sample_dir_in[0],
                         newer_dir=info.sample_info[normal].sample_dir[0],
                         path='/variants/' + normal + '.haplotypeCalls.norm.annotated.downsample.vcf',
                         steps=['germ_vep_mouse'])
    report_info['hc_vcf'] = [hc_vcf]
    if info.library == 'WGS':
        sv_bedpe = resolve(info,
                           older_dir=info.pair_info[pair_name].sample_dir_in[0],
                           newer_dir=info.pair_info[pair_name].sample_dir[0],
                           path='/SVAnnotation/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.somatic.supplemental.bedpe',
                           steps=['annotate_sv_wgs', 'annotate_cnv_exome'])
        report_info['sv_bedpe'] = [sv_bedpe]
        sv_bedpe_high = resolve(info,
                           older_dir=info.pair_info[pair_name].sample_dir_in[0],
                           newer_dir=info.pair_info[pair_name].sample_dir[0],
                           path='/SVAnnotation/' + pair_name + '.sv.annotated.v' + info.pipeline_version + '.somatic.high_confidence.supplemental.bedpe',
                           steps=['annotate_sv_wgs', 'annotate_cnv_exome'])
        report_info['sv_bedpe_high'] = [sv_bedpe_high]
    cnv_file = resolve(info,
                       older_dir=info.pair_info[pair_name].sample_dir_in[0],
                       newer_dir=info.pair_info[pair_name].sample_dir[0],
                       path='/SVAnnotation/CNV/' + pair_name + '.cnv.annotated.v' + info.pipeline_version + '.supplemental.bed',
                       steps=['annotate_sv_wgs', 'annotate_cnv_exome'])
    report_info['cnv_file'] = [cnv_file]
    wgs_cov_n = resolve(info,
                       older_dir=info.sample_info[normal].sample_dir_in[0],
                       newer_dir=info.sample_info[normal].sample_dir[0],
                       path='/qc/' + normal + '.binest.coverage.txt',
                       steps=[])
    report_info['wgs_cov_n'] = [wgs_cov_n]
    wgs_cov_t = resolve(info,
                          older_dir=info.sample_info[tumor].sample_dir_in[0],
                          newer_dir=info.sample_info[tumor].sample_dir[0],
                          path='/qc/' + tumor + '.binest.coverage.txt',
                          steps=[])
    report_info['wgs_cov_t'] = [wgs_cov_t]
    exome_cov_n = resolve(info,
                       older_dir=info.sample_info[normal].sample_dir_in[0],
                       newer_dir=info.sample_info[normal].sample_dir[0],
                       path='/qc/' + normal + '.DepthOfCoverage.sample_interval_summary',
                       steps=[])
    report_info['exome_cov_n'] = [exome_cov_n]
    exome_cov_t = resolve(info,
                          older_dir=info.sample_info[tumor].sample_dir_in[0],
                          newer_dir=info.sample_info[tumor].sample_dir[0],
                          path='/qc/' + tumor + '.DepthOfCoverage.sample_interval_summary',
                          steps=[])
    report_info['exome_cov_t'] = [exome_cov_t]
    report_info['karyotype'] = [info.genome_templates[info.reference]['karyotype']]
    report_info['cosmic_census'] = [info.genome_templates[info.reference]['cosmic_census']]
    #files for QC figures
    if info.library == 'WGS':
        coverage_file = resolve(info,
                              older_dir=info.sample_info[tumor].sample_dir_in[0],
                              newer_dir=info.sample_info[tumor].sample_dir[0],
                              path='/qc/' + tumor + '.CollectWgsMetrics.txt',
                              steps=[])
        report_info['coverage_file'] = [coverage_file]

        coverage_file_normal = resolve(info,
                              older_dir=info.sample_info[normal].sample_dir_in[0],
                              newer_dir=info.sample_info[normal].sample_dir[0],
                              path='/qc/' + normal + '.CollectWgsMetrics.txt',
                              steps=[])
        report_info['coverage_file_normal'] = [coverage_file_normal]
    else:
        coverage_file = resolve(info,
                              older_dir=info.sample_info[tumor].sample_dir_in[0],
                              newer_dir=info.sample_info[tumor].sample_dir[0],
                              path='/qc/' + tumor + '.HsMetrics.txt',
                              steps=[])
        report_info['coverage_file'] = [coverage_file]

        coverage_file_normal = resolve(info,
                              older_dir=info.sample_info[normal].sample_dir_in[0],
                              newer_dir=info.sample_info[normal].sample_dir[0],
                              path='/qc/' + normal + '.HsMetrics.txt',
                              steps=[])
        report_info['coverage_file_normal'] = [coverage_file_normal]
        
    insert_dist_file = resolve(info,
                          older_dir=info.sample_info[tumor].sample_dir_in[0],
                          newer_dir=info.sample_info[tumor].sample_dir[0],
                          path='/qc/' + tumor + '.MultipleMetrics.insert_size_metrics',
                          steps=[])
    report_info['insert_dist_file'] = [insert_dist_file]
    
    insert_dist_file_normal = resolve(info,
                          older_dir=info.sample_info[normal].sample_dir_in[0],
                          newer_dir=info.sample_info[normal].sample_dir[0],
                          path='/qc/' + normal + '.MultipleMetrics.insert_size_metrics',
                          steps=[])
    report_info['insert_dist_file_normal'] = [insert_dist_file_normal]
    
    quality_cycle_file = resolve(info,
                          older_dir=info.sample_info[tumor].sample_dir_in[0],
                          newer_dir=info.sample_info[tumor].sample_dir[0],
                          path='/qc/' + tumor + '.MultipleMetrics.quality_by_cycle_metrics',
                          steps=[])
    report_info['quality_cycle_file'] = [quality_cycle_file]
    
    quality_cycle_file_normal = resolve(info,
                          older_dir=info.sample_info[normal].sample_dir_in[0],
                          newer_dir=info.sample_info[normal].sample_dir[0],
                          path='/qc/' + normal + '.MultipleMetrics.quality_by_cycle_metrics',
                          steps=[])
    report_info['quality_cycle_file_normal'] = [quality_cycle_file_normal]
    
    flagstat_file = resolve(info,
                          older_dir=info.sample_info[tumor].sample_dir_in[0],
                          newer_dir=info.sample_info[tumor].sample_dir[0],
                          path='/qc/' + tumor + '.FlagStat.txt',
                          steps=[])
    report_info['flagstat_file'] = [flagstat_file]
    
    flagstat_file_normal = resolve(info,
                          older_dir=info.sample_info[normal].sample_dir_in[0],
                          newer_dir=info.sample_info[normal].sample_dir[0],
                          path='/qc/' + normal + '.FlagStat.txt',
                          steps=[])
    report_info['flagstat_file_normal'] = [flagstat_file_normal]
    
    autocorr_file_normal = resolve(info,
                          older_dir=info.sample_info[normal].sample_dir_in[0],
                          newer_dir=info.sample_info[normal].sample_dir[0],
                          path='/qc/' + normal + '.autocorroutput.1.100.txt',
                          steps=[])
    report_info['autocorr_file_normal'] = [autocorr_file_normal]
    
    autocorr_file_tumor = resolve(info,
                          older_dir=info.sample_info[tumor].sample_dir_in[0],
                          newer_dir=info.sample_info[tumor].sample_dir[0],
                          path='/qc/' + tumor + '.autocorroutput.1.100.txt',
                          steps=[])
    report_info['autocorr_file_tumor'] = [autocorr_file_tumor]
    #  ==================
    #  contamination files
    #  ==================
    if normal in ['NA12878', 'C57BL-6J-TruSeqPCRfree-Mouse']:
        conpair_contamination_file = 'NA'
        for extension in ['.contamination.table', '_contamination.table']:
            if conpair_contamination_file == 'NA':
                conpair_contamination_file = resolve(info,
                                                     older_dir=info.sample_info[tumor].sample_dir_in[0],
                                                     newer_dir=info.sample_info[tumor].sample_dir[0],
                                                     path='/qc/' + tumor + extension,
                                                     steps=[])
    else:
        conpair_contamination_file = 'NA'
        for extension in ['.contamination.conpair-20160318.01.txt', '.contamination.conpair-0.1.txt']:
            if conpair_contamination_file == 'NA':
                conpair_contamination_file = resolve(info,
                                                     older_dir=info.sample_info[tumor].sample_dir_in[0],
                                                     newer_dir=info.sample_info[tumor].sample_dir[0],
                                                     path='/qc/' + pair_name + extension,
                                                     steps=[])
        if conpair_contamination_file == 'NA':
            for extension in ['.contamination.conpair-20160318.01.txt', '.contamination.conpair-0.1.txt']:
                if conpair_contamination_file == 'NA':
                    conpair_contamination_file = resolve(info,
                                                         older_dir=info.pair_info[pair_name].sample_dir_in[0],
                                                         newer_dir=info.pair_info[pair_name].sample_dir[0],
                                                         path='/conpair/' + pair_name + extension,
                                                         steps=[])
    report_info['conpair_contamination_file'] = [conpair_contamination_file]
    #  ==================
    #  concordance files
    #  ==================
    conpair_concordance_file = 'NA'
    for extension in ['.concordance.all.conpair-20160318.01.txt', '.concordance.all.conpair-0.1.txt']:
        if conpair_concordance_file == 'NA':
            conpair_concordance_file = resolve(info,
                                  older_dir=info.sample_info[tumor].sample_dir_in[0],
                                  newer_dir=info.sample_info[tumor].sample_dir[0],
                                  path='/qc/' + pair_name + extension,
                                  steps=[])
    if conpair_concordance_file == 'NA':
        for extension in ['.concordance.all.conpair-20160318.01.txt', '.concordance.all.conpair-0.1.txt']:
            if conpair_concordance_file == 'NA':
                conpair_concordance_file = resolve(info,
                                                     older_dir=info.pair_info[pair_name].sample_dir_in[0],
                                                     newer_dir=info.pair_info[pair_name].sample_dir[0],
                                                     path='/conpair/' + pair_name + extension,
                                                     steps=[])
    report_info['conpair_concordance_file'] = [conpair_concordance_file]
    
    return report_info


def write_report_config(report_info, create_reports_json):
    '''
        Write JSON file with sample name and location for report writing.
    '''
    with open(create_reports_json[0], 'w') as outfile:
        json.dump(report_info, outfile, indent=4)
    return True


def make_nav(sample_id, out_file, path, library):
    '''
        Customize Nav bar to include sample name.
    '''
    if library == 'WGS':
        nav_file = path + '/nav_wgs'
    elif library == 'Exome':
        nav_file = path + '/nav_exome'
    with open(nav_file) as nav:
        soup = bs4.BeautifulSoup(nav, "html.parser")
        for hyperlink in soup.findAll("a", {"class": "navbar-brand"}):
            hyperlink.string = hyperlink.string + ': ' + sample_id
        with open(out_file, 'w') as out:
            out.write(soup.prettify())


#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################

def get_genes(genes_file):
    '''
        Get genes candidates for oncoprint from a file.
        By default all genes are considered and the top 15 are
        shown in oncoprint. If a file is provided only genes from
        the file can be included in the top 15 shown in the oncoprint.
    '''
    if genes_file:
        data = pd.read_csv(genes_file, header=None)
        return data[0].tolist()
    else:
        return False


def create_project_level(info, pipeline_steps):
    '''
        Make array jobs for project-level reports.
    '''
    tool = 'project_reports'
    type = 'project_reports'
    pipe.reference = info.reference
    pipe.parent = [info.parent_dir]
    pipe.pipeline_version = info.pipeline_version
    pipe.input_vcfs  = []
    pipe.input_files = []
    reports_out_dir = info.out_dir + '/compbio/Reports'
    # ========================
    # Make working directory
    # ========================
    reports_tmp_dir = reports_out_dir + '/tmp/' + info.project_name + '/'
    if not os.path.isdir(reports_tmp_dir):
        os.makedirs(reports_tmp_dir, 0770)
    pipe.reports_tmp_dir = [reports_tmp_dir]
    # ========================
    # Make file manifests
    # ========================
    pipe.create_reports_json = [reports_tmp_dir + '/project_report_v'  + pipe.pipeline_version
                                + '.json']
    try:
        meta = info.meta
    except AttributeError:
        meta = False
    if info.genes:
        genes = get_genes(info.genes)
    else:
        genes = info.genes
    report_info = {
        'out_dir' : info.out_dir + '/compbio/Reports/tmp/' + info.project_name + '/',
        'sample_metadata' : meta,
        'primary_level' : info.primary_level,
        'genes' : genes,
        'group' : info.group,
        'project' : info.project,
        'project_name' : info.project_name,
        'library' : info.library,
        'report_sort_qc_by_sample': info.report_sort_qc_by_sample,
        'report_sort_varcount_by_sample': info.report_sort_varcount_by_sample,
        'sample_ids' : {}}
    for pair_name in set(info.pair_names):
        report_info['sample_ids'][pair_name] = make_manifest(info, pair_name)
        pipe.input_vcfs.append(report_info['sample_ids'][pair_name]['union_annotated_vaf'][0])
        pipe.input_files.append(report_info['sample_ids'][pair_name]['maf'][0])
        pipe.input_files.append(report_info['sample_ids'][pair_name]['signatures'][0])
    # add concordance
    t_n_concordance_txt = resolve(info,
                                  older_dir=info.project + '/compbio/Conpair/',
                                  newer_dir=info.out_dir + '/compbio/Conpair/',
                                  path='/tumor_normal_concordance_matrix.tab',
                                  json_templates_file='config/Post_process.json',
                                  steps=[])
    t_t_concordance_txt = resolve(info,
                                  older_dir=info.project + '/compbio/Conpair/',
                                  newer_dir=info.out_dir + '/compbio/Conpair/',
                                  path='/tumor_tumor_concordance_matrix.tab',
                                  json_templates_file='config/Post_process.json',
                                  steps=[])
    report_info['t_t_concordance_file'] = [t_t_concordance_txt]
    report_info['t_n_concordance_file'] = [t_n_concordance_txt]
    write_report_config(report_info, pipe.create_reports_json)
    pipe.report_project = parent_dir + '/plotting/report_project.py'
    if info.cosmic_v3:
        pipe.report_md_external = [reports_tmp_dir + '/' + info.project_name + '.v6.cosmicv3.final.report.md']
        pipe.report_md_internal = [reports_tmp_dir + '/' + info.project_name + '.v6.cosmicv3.supplemental.report.md']
        pipe.report_html_external = [reports_out_dir + '/' + info.project_name + '.v6.cosmicv3.final.report.html']
        pipe.report_html_internal = [reports_out_dir + '/' + info.project_name + '.v6.cosmicv3.supplemental.report.html']
    else:
        pipe.report_md_external = [reports_tmp_dir + '/' + info.project_name + '.v6.final.report.md']
        pipe.report_md_internal = [reports_tmp_dir + '/' + info.project_name + '.v6.supplemental.report.md']
        pipe.report_html_external = [reports_out_dir + '/' + info.project_name + '.v6.final.report.html']
        pipe.report_html_internal = [reports_out_dir + '/' + info.project_name + '.v6.supplemental.report.html']
    # ========================
    # Make sample reports
    # ========================
    for report_type in ['external', 'internal']:
        step_names = []
        pipe.toc_sidebarL = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/pandoc-toc-sidebar/toc-sidebar.html']
        pipe.pandoc_toc_sidebar_dir = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/pandoc-toc-sidebar/']
        if info.library == 'WGS':
            pipe.nav = [pipe.pandoc_toc_sidebar_dir[0] + 'nav_wgs']
        elif info.library == 'Exome':
            pipe.nav = [pipe.pandoc_toc_sidebar_dir[0] + 'nav_exome']

        if report_type == 'external':
            # external
            step_names.append('project_report_md_external')
            pipe.report_md = list(pipe.report_md_external)
            pipe.report_html = list(pipe.report_html_external)
            pipe.header_file = [reports_tmp_dir + '/' + info.project_name + '.v6.report_header.txt']
            step_names.append('report_html')
        elif report_type == 'internal':
            # plot internal
            step_names.append('project_report_md_internal')
            step_names.append('report_html')
            pipe.header_file = [reports_tmp_dir + '/' + info.project_name + '.v6.supplemental.report_header.txt']
            pipe.report_md = list(pipe.report_md_internal)
            pipe.report_html = list(pipe.report_html_internal)
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          shell_id=report_type,
                                          info=info)
    return pipeline_steps, 1


def create_reports(info, pipeline_steps, sample):
    '''
        Make array jobs for create_reports.
    '''
    pair_name = sample
    tool = 'create_reports'
    type = 'create_reports'
    pipe.reference = info.reference
    pipe.parent = [info.parent_dir]
    pipe.pipeline_version = info.pipeline_version
    reports_out_dir = info.out_dir + '/compbio/Reports'
    # ========================
    # Make working directory
    # ========================
    reports_tmp_dir = reports_out_dir + '/tmp/' + pair_name + '/'
    if not os.path.isdir(reports_tmp_dir):
        os.makedirs(reports_tmp_dir, 0770)
    pipe.reports_tmp_dir = [reports_tmp_dir]
    # ========================
    # Make file manifests
    # ========================
    pipe.create_reports_json = [reports_tmp_dir + '/' + pair_name
                                + '_v'  + pipe.pipeline_version
                                + '.json']
    report_info = make_manifest(info, pair_name)
    write_report_config(report_info, pipe.create_reports_json)
    # ========================
    # Organize input
    # ========================
    pipe.union_annotated_vaf = report_info['union_annotated_vaf']
    normal = info.pair_info[pair_name].normal
    pipe.trinuc = report_info['tri_nuc_file']
    pipe.reconstructed = report_info['reconstructed']
    pipe.diff = report_info['diff_txt']
    pipe.baf = report_info['baf_file']
    if info.library == 'WGS':
        pipe.sv_bedpe = report_info['sv_bedpe']
        pipe.sv_bedpe_high = report_info['sv_bedpe_high']
    pipe.cnv_file = report_info['cnv_file']
    pipe.karyotype = report_info['karyotype']
    if info.cosmic_v3:
        pipe.report_md = [reports_tmp_dir + '/' + pair_name + '.v6.cosmicv3.final.report.md']
        pipe.report_md_internal = [reports_tmp_dir + '/' + pair_name + '.v6.cosmicv3.supplemental.report.md']
    else:
        pipe.report_md = [reports_tmp_dir + '/' + pair_name + '.v6.final.report.md']
        pipe.report_md_internal = [reports_tmp_dir + '/' + pair_name + '.v6.supplemental.report.md']
    # ========================
    # Make sample reports
    # ========================
    for report_type in ['external', 'internal']:
        step_names = []
        if report_type == 'internal':
            step_names.append('report_md_internal')
            step_names.append('report_md_internal_exome')
        elif report_type == 'external':
            step_names.append('report_md_external')
            step_names.append('report_md_external_exome')
        pipe.prep_vcf = parent_dir + '/plotting/prep_vcf.py'
        if info.cosmic_v3:
            pipe.report_html = [reports_out_dir + '/' + pair_name + '.v6.cosmicv3.final.report.html']
            pipe.report_html_internal = [reports_out_dir + '/' + pair_name + '.v6.cosmicv3.supplemental.report.html']
        else:
            pipe.report_html = [reports_out_dir + '/' + pair_name + '.v6.final.report.html']
            pipe.report_html_internal = [reports_out_dir + '/' + pair_name + '.v6.supplemental.report.html']

        pipe.evidence_in_normal_high = [reports_tmp_dir  + '/' + 'evidence_in_normal_high'  + '.html']
        pipe.cnv = [reports_tmp_dir  + '/' + 'cnv'  + '.html']
        pipe.evidence_in_normal = [reports_tmp_dir  + '/' + 'evidence_in_normal'  + '.html']
        pipe.snv_density = [reports_tmp_dir  + '/' + 'snv_density'  + '.html']
        pipe.vaf_position = [reports_tmp_dir  + '/' + 'vaf_position'  + '.html']
        pipe.caller_agreement = [reports_tmp_dir  + '/' + 'caller_agreement'  + '.html']
        pipe.cnv_position = [reports_tmp_dir  + '/' + 'cnv_position'  + '.html']
        pipe.baf_position = [reports_tmp_dir  + '/' + 'baf_position'  + '.html']
        pipe.upset_sv_var = [reports_tmp_dir  + '/' + 'upset_sv_var'  + '.html']
        pipe.upset_small_var = [reports_tmp_dir  + '/' + 'upset_small_var'  + '.html']
        pipe.upset_large_var = [reports_tmp_dir  + '/' + 'upset_large_var'  + '.html']
        pipe.sv_position = [reports_tmp_dir  + '/' + 'sv_position'  + '.html']
        pipe.variants_all_plots = [reports_tmp_dir  + '/' + 'variants_all_plots'  + '.html']
        pipe.legend = [reports_tmp_dir  + '/' + 'legend'  + '.html']
        pipe.toc_sidebarL = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/pandoc-toc-sidebar/toc-sidebar.html']
        pipe.pandoc_toc_sidebar_dir = ['/gpfs/commons/groups/nygcfaculty/kancero/bin/pandoc-toc-sidebar/']
        pipe.nav = [reports_tmp_dir + '/nav']
        make_nav(pair_name,
                 out_file=pipe.nav[0],
                 path=pipe.pandoc_toc_sidebar_dir[0],
                 library=info.library)
        if report_type == 'external':
            # plot external
            step_names.append('report_html')
            pipe.header_file = [reports_tmp_dir + '/' + pair_name + '.v6.report_header.txt']
        elif report_type == 'internal':
            # plot internal
            step_names.append('report_html')
            pipe.header_file = [reports_tmp_dir + '/' + pair_name + '.v6.supplemental.report_header.txt']
            pipe.report_md = list(pipe.report_md_internal)
            pipe.report_html = list(pipe.report_html_internal)
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          shell_id=report_type,
                                          info=info)
    return pipeline_steps, len(set(info.pair_names))


def run_reports(info):
    '''
        Function to run test workflow for Reports from kancero.
    '''
    pipeline_steps = info.pipeline_steps
    info.prior_run_segments = [pipeline_step.step_name for pipeline_step in pipeline_steps if pipeline_step.job_id != '']
    prior_segments = ['strelka2', 'lancet', 'lancet_post', 'manta', 'facets', 'excavator2',
                       'lancet_wgs', 'lancet_post_wgs', 'svaba,mutect2', 'mutect2_post',
                       'mantis', 'lumpy', 'svtyper', 'lumpy_post', 'svtyper_filter',
                       'bicseq2', 'optitype', 'kourami', 'annotate', 'annotate_sv_cnv',
                       'deliver', 'deconstructsig', 'baf', 'haplotypecaller', 'haplotypecaller_post', 'annotate_hap']
    for pair_name in set(info.pair_names):
        info.pipe_name = 'create_reports'
        info.cores = 1
        if not info.high_mem:
            info.h_vmem = '32G'
        else:
            info.h_vmem = '64G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='create_reports',
                                             filenamer=create_reports,
                                             prior_segments=prior_segments,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)

    info.pipe_name = 'create_project_level'
    info.cores = 1
    if not info.high_mem:
        info.h_vmem = '8G'
    else:
        info.h_vmem = '48G'
    pipeline_steps = pipe.make_pipelines(info, pipe_segment='create_project_level',
                                         filenamer=create_project_level,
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
