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
##########################################################################
##############                    Functions                   ############
##########################################################################


def resolve(file, info):
    '''
        Locate file if possible. Skip if this runs as part of an
        entire pipeline (then default filename should work)
    '''
    if info.resolve:
        file = info.resolve_input_path([file], fast=True)
        if not file:
            return 'NA'
        return file[0]
    return file


def get_dir(info, pair_name):
    '''
        Get sample dir if pipeline started earlier and
        VCFs are in the current output directory. Alternately,
        get the VCFs from the current input directory.
        '''
    if info.resolve:
        sample_dir = info.pair_info[pair_name].sample_dir_in[0]
    else:
        sample_dir = info.pair_info[pair_name].sample_dir[0]
    return sample_dir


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
    tumor = info.pair_info[pair_name].tumor
    normal = info.pair_info[pair_name].normal
    report_info['tumor'] = tumor
    report_info['normal'] = normal
    if info.analyst == 'False':
        analysts = pipe.read_template(info.parent_dir,
                                      'config/analysts.json')
        info.analyst = getpass.getuser()
        try:
            info.analyst = analysts[analyst]['name']
        except KeyError:
            log.error('Unknown analyst. Pleas use --analyst flag')
            sys.exit(0)
    report_info['analyst'] = info.analyst
    # ========================
    # chrom_lengths
    # ========================
    chrom_lengths = os.path.join(info.parent_dir,
                                       info.genome_templates[info.reference]['chrom_lengths'])
    chroms = {}
    with open(str(chrom_lengths)) as chrom_list:
        for line in chrom_list:
            line = line.rstrip()
            chrom = line.split('\t')[0]
            length = line.split('\t')[1]
            if not re.search('[M|Y]', chrom):
                chroms[chrom] = length
    report_info['chrom_lengths'] = chroms
    # ========================
    # VCF files
    # ========================
    original_json_templates_file = info.json_templates_file
    vcf_prefix = get_dir(info, pair_name)
    info.json_templates_file = 'config/PipelineSNV_beta.json'
    # ========================
    # strelka2
    # ========================
    strelka2_version = info.get_software_version('strelka2')
    if info.port:
        tool_v = 'strelka2'
    else:
        tool_v = 'strelka2_' + strelka2_version
    report_info['strelka_vcf_indel'] = vcf_prefix + '/' + tool_v + '/' + tumor + '--' + normal + '.indel.strelka2.v' + strelka2_version + '.vcf'
    report_info['strelka_vcf_indel'] = resolve(report_info['strelka_vcf_indel'], info)
    report_info['strelka_vcf_snv'] = vcf_prefix + '/' + tool_v + '/' + tumor + '--' + normal + '.snv.strelka2.v' + strelka2_version + '.vcf'
    report_info['strelka_vcf_snv'] = resolve(report_info['strelka_vcf_snv'], info)
    # ========================
    # lancet
    # ========================
    lancet_version = info.get_software_version('lancet_exome')
    if info.port:
        tool_v = 'lancet'
    else:
        tool_v = 'lancet_' + lancet_version
    report_info['lancet_vcf'] = vcf_prefix + '/' + tool_v + '/' + tumor + '--' + normal + '.lancet.v' + lancet_version + '.vcf'
    report_info['lancet_vcf'] = resolve(report_info['lancet_vcf'], info)
    # ========================
    # manta
    # ========================
    manta_version = info.get_software_version('manta_wgs')
    if info.port:
        tool_v = 'manta'
    else:
        tool_v = 'manta_' + manta_version
    report_info['manta_vcf'] = vcf_prefix + '/' + tool_v + '/' + tumor + '--' + normal + '.manta.v' + manta_version + '.vcf'
    report_info['manta_vcf'] = resolve(report_info['manta_vcf'], info)
    # ========================
    # mutect2
    # ========================
    mutect2_version = info.get_software_version('mutect2_wgs')
    if info.port:
        tool_v = 'mutect2'
    else:
        tool_v = 'mutect2_' + mutect2_version
    report_info['mutect2_vcf'] = vcf_prefix + '/' + tool_v + '/' + tumor + '--' + normal + '.mutect2.v' + mutect2_version + '.vcf'
    report_info['mutect2_vcf'] = resolve(report_info['mutect2_vcf'], info)
    info.json_templates_file = original_json_templates_file
    return report_info


def write_report_config(report_info, create_reports_json):
    '''
        Write JSON file with sample name and location for report writing.
    '''
    with open(create_reports_json[0], 'w') as outfile:
        json.dump(report_info, outfile)
    return True


#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################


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
    step_names = []
    # ========================
    # Make working directory
    # ========================
    reports_tmp_dir = info.out_dir + '/compbio/Reports/tmp/' + pair_name + '/'
    if not os.path.isdir(reports_tmp_dir):
        os.makedirs(reports_tmp_dir, 0770)
    pipe.reports_tmp_dir = [reports_tmp_dir]
    # ========================
    # Make file manifests
    # ========================
    pipe.create_reports_json = [reports_tmp_dir + '/report_somatic.json']
    report_info = make_manifest(info, pair_name)
    write_report_config(report_info, pipe.create_reports_json)
    # ========================
    # Organize input
    # ========================
    pipe.create_reports_template = [os.path.join(info.parent_dir,
                                                'reports/report_somatic.pmd')]
    pipe.local_create_reports_template = [reports_out_dir + '/' + pair_name
                                          + '_v'  + pipe.pipeline_version
                                          + '.pmd']
    step_names.append('copy')
    # ========================
    # Make sample reports
    # ========================
    pipe.report = [os.path.join(reports_out_dir + '/' + pair_name
                               + '_'  + pipe.pipeline_version
                               + '.html')]
    pipe.filtered_calls_fig = [os.path.join(reports_out_dir + '/figures/' + pair_name
                                            + '_'  + pipe.pipeline_version
                                            + '_filtered_calls_1.png')]
    pipe.passing_calls_fig = [os.path.join(reports_out_dir + '/figures/' + pair_name
                                          + '_'  + pipe.pipeline_version
                                          + '_passing_calls_1.png')]
    pipe.raw_calls_fig = [os.path.join(reports_out_dir + '/figures/' + pair_name
                                      + '_'  + pipe.pipeline_version
                                      + '_raw_calls_1.png')]
    step_names.append('report')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    return pipeline_steps, len(set(info.pair_names))


def run_reports(info):
    '''
        Function to run test workflow for Reports from kancero.
    '''
    for pair_name in set(info.pair_names):
        pipeline_steps = info.pipeline_steps
        if len(pipeline_steps) == 0:
            info.resolve = True
        else:
            info.resolve = False
        info.pipe_name = 'create_reports'
        info.cores = 1
        info.h_vmem = '24G'
        prior_segements = ['strelka2', 'lancet', 'lancet_post', 'manta', 'facets', 'excavator2',
                           'lancet_wgs', 'lancet_post_wgs', 'svaba,mutect2', 'mutect2_post',
                           'mantis', 'lumpy', 'svtyper', 'lumpy_post', 'svtyper_filter',
                           'bicseq2', 'optitype', 'kourami', 'annotate']
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='create_reports',
                                             filenamer=create_reports,
                                             prior_segements=prior_segements,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)
        info.pipeline_steps = pipeline_steps
        info.record_job_ids()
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
