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
import glob
##########################################################################
##############                    Functions                   ############
##########################################################################


def get_type(sample_id, info):
    '''
    return type based on pairing.
    '''
    tumors = [tumor for tumor, normal in info.pairs]
    normals = [normal for tumor, normal in info.pairs]
    if sample_id in tumors:
        return 'tumor'
    elif sample_id in normals:
        return 'normal'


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



def make_manifest(info, project_name):
    '''
        Write manifest for reports script.
    '''
    report_info = {}
    # ========================
    # General info
    # ========================
    report_info['project'] = info.project
    report_info['project_name'] = info.project_name
    report_info['parent'] = info.parent_dir
    report_info['report_manifest'] = info.out_dir + '/compbio/QC/report_manifest.csv'
    report_info['library'] = info.library
    report_info['samples'] = list(set(info.samples))
    # make this combine all available run info
    # ========================
    # Resource information
    # ========================
    all_results_files = glob.glob(info.project + '/compbio/logs/*_job_ids_results.csv')
    preprocess_results_files = []
    for file in all_results_files:
        with open(file) as all_results_file:
            preprocess = False
            for line in all_results_file:
                if 'prep_flowcell' in line:
                    preprocess = True
        if preprocess:
            preprocess_results_files.append(file)
    if len(preprocess_results_files) > 0:
        results_file = max(preprocess_results_files,
                           key=os.path.getctime)
    else:
        results_file = 'NA'
    
    report_info['results_file'] = results_file
    if info.analyst == 'False':
        analysts = pipe.read_template(info.parent_dir,
                                      'config/analysts.json')
        default_name = ''.join([getpass.getuser()[0].upper(),
                                ' ',
                                getpass.getuser()[1].upper(),
                                getpass.getuser()[2:]])
        try:
            info.analyst = analysts[info.analyst]['name']
        except KeyError:
            info.analyst = default_name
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
    return report_info


def write_report_config(report_info, create_reports_json):
    '''
        Write JSON file with sample name and location for report writing.
    '''
    with open(create_reports_json[0], 'w') as outfile:
        json.dump(report_info, outfile)
    return True


def get_dir(info, sample_id):
    '''
        Get sample dir if pipeline started earlier and
        BAMs are in the current output directory. Alternately,
        get the BAMs from the current input directory.
    '''
    if info.resolve:
        sample_dir = info.sample_info[sample_id].sample_dir_in[0]
    else:
        sample_dir = info.sample_info[sample_id].sample_dir[0]
    return sample_dir

#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################


def sample_reformat(pipeline_steps, info):
    '''
        Make array jobs for QC steps individually. One array job runs all steps
        for all samples.
    '''
    # =========================================================================
    #                          Reformat variables
    # =========================================================================
    pipe_name = 'reformat_qc'
    pipe.project_dir = [info.project]
    pipe.reformat_preprocess_qc =  os.path.join(info.parent_dir, 'plotting/reformat_preprocess_qc_beta.py')
    pipe.reformat_preprocess_qc_slow =  os.path.join(info.parent_dir, 'plotting/reformat_preprocess_qc_beta_slow.py')
    # =================================
    # reformat input
    # =================================
    # sample is now pair for python!!
    data = pd.DataFrame({'sample_id' : list(set(info.samples))})
    if info.library == 'WGS':
        data['wgs_metrics_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.CollectWgsMetrics.txt', info), axis=1)
        data['autocorrelation_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.autocorroutput.1.100.txt', info), axis=1)
        data['binest_cov_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.binest.coverage.txt', info), axis=1)
    if info.library == 'Exome':
        data['hs_metrics_ptc_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.HsMetrics.perTargetCoverage.txt', info), axis=1)
        data['depth_of_coverage_exome_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.DepthOfCoverage.sample_summary', info), axis=1)
    data['flagstat_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.FlagStat.txt', info), axis=1)
    data['alignment_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.MultipleMetrics.alignment_summary_metrics', info), axis=1)

    data['insert_size_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.MultipleMetrics.insert_size_metrics', info), axis=1)
    data['qual_by_cycle_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.MultipleMetrics.quality_by_cycle_metrics', info), axis=1)
    data['qual_by_cycle_file_pre_bqsr'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.dedup.MultipleMetrics.quality_by_cycle_metrics', info), axis=1)
    data['quality_dist_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.MultipleMetrics.quality_distribution_metrics', info), axis=1)
    data['quality_dist_file_pre_bqsr'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.dedup.MultipleMetrics.quality_distribution_metrics', info), axis=1)
    data['hs_metrics_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.HsMetrics.txt', info), axis=1)
    data['gc_bias_file'] = data.apply(lambda row: resolve(get_dir(info, row.sample_id) + '/qc/'  + row.sample_id + '.GcBiasMetrics.gc_bias_summary', info), axis=1)
    data['type'] = data.apply(lambda row: get_type(row.sample_id, info), axis=1)
    out_prefix = os.path.join(info.out_dir, 'compbio/QC')
    pipe.library = info.library
    pipe.reformat_manifest = [info.script_dir + '/reformat_manifest.csv']
    pipe.report_manifest = [out_prefix + '/report_manifest.csv']
    data.to_csv(pipe.reformat_manifest[0],
                index=False)
                
    # =================================
    # reformat output
    # =================================
    pipe.all_alignment_summary_metrics = data.alignment_file.values
    pipe.all_quality_by_cycle_metrics = data.qual_by_cycle_file.values
    pipe.all_quality_by_cycle_metrics_pre_bqsr = data.qual_by_cycle_file_pre_bqsr.values
    pipe.all_insert_size_metrics = data.insert_size_file.values
    pipe.all_quality_distribution_metrics = data.quality_dist_file.values
    pipe.all_quality_distribution_metrics_pre_bqsr = data.quality_dist_file_pre_bqsr.values
    pipe.all_FlagStat = data.flagstat_file.values
    pipe.all_HsMetrics = data.hs_metrics_file.values
    pipe.all_gc_bias_summary = data.gc_bias_file.values
    if info.library == 'Exome':
        pipe.all_depth_of_coverage_exome = data.depth_of_coverage_exome_file
        pipe.all_HsMetrics_perTargetCoverage = data.hs_metrics_ptc_file.values
    if info.library == 'WGS':
        pipe.all_CollectWgsMetrics = data.wgs_metrics_file.values
        pipe.all_autocorroutput_1_100 = data.autocorrelation_file.values
        pipe.all_binest_coverage = data.binest_cov_file.values
    pipe.out_prefix = [out_prefix]
    pipe.alignment_summary_metrics_pairs_sum = [os.path.join(out_prefix, 'alignment_summary_metrics_pairs.txt')]
    pipe.insert_size_metrics_sum = [os.path.join(out_prefix, 'insert_size_metrics.txt')]
    pipe.quality_by_cycle_metrics_sum = [os.path.join(out_prefix, 'quality_by_cycle_metrics.txt')]
    pipe.quality_distribution_metrics_sum = [os.path.join(out_prefix, 'quality_distribution_metrics.txt')]
    pipe.quality_distribution_metricsbeforeBQSR_sum = [os.path.join(out_prefix, 'quality_distribution_metrics.dedup.txt')]
    pipe.quality_by_cycle_metricsbeforeBQSR_sum = [os.path.join(out_prefix, 'quality_by_cycle_metrics.dedup.txt')]
    # =================================
    # reformat output WGS
    # =================================
    pipe.picard_coverage_histogram_sum = [os.path.join(out_prefix, 'picard_coverage_histogram.txt')]
    pipe.picard_coverage_metrics_sum = [os.path.join(out_prefix, 'picard_coverage_metrics.txt')]
    pipe.autocorrelation_sum = [os.path.join(out_prefix, 'autocorrelation.txt')]
    pipe.gc_bias_sum = [os.path.join(out_prefix, 'gc_bias.txt')]
    if info.no_autocorrelation == 'True': # no interval file for mouse (no autocorrelation)
        step_names = ['reformat_non_human_wgs']
    else:
        step_names = ['reformat_wgs']
    # =================================
    # reformat output Exome
    # =================================
    step_names += ['reformat_exome']
    step_names += ['reformat_exome_slow']
    pipe.hs_metrics_sum = [os.path.join(out_prefix, 'hs_metrics.txt')]
    pipe.hs_metrics_mean_coverage_per_target_sum = [os.path.join(out_prefix, 'hs_metrics_mean_coverage_per_target.txt')]
    pipe.hs_metrics_normalized_coverage_per_target_sum = [os.path.join(out_prefix, 'hs_metrics_normalized_coverage_per_target.txt')]
    pipe.hs_metrics_mean_coverage_per_target_histogram = [os.path.join(out_prefix, 'hs_metrics_mean_coverage_per_target_histogram.txt')]
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      split_files=True,
                                      info=info)
    return pipeline_steps, len(list(set(info.samples)))


def create_reports(info, pipeline_steps):
    '''
        Make array jobs for create_reports.
    '''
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
    reports_tmp_dir = info.out_dir + '/compbio/Reports/tmp/' + info.project_name + '/'
    if not os.path.isdir(reports_tmp_dir):
        os.makedirs(reports_tmp_dir, 0770)
    pipe.reports_tmp_dir = [reports_tmp_dir]
    # ========================
    # Make file manifests
    # ========================
    pipe.create_reports_json = [reports_tmp_dir + '/report_preprocess_somatic.json']
    report_info = make_manifest(info, info.project_name)
    write_report_config(report_info, pipe.create_reports_json)
    # ========================
    # Organize input
    # ========================
    if info.library == 'Exome':
        pipe.create_reports_template = [os.path.join(info.parent_dir,
                                                     'reports/report_preprocess_somatic_exome.pmd')]
    else:
        pipe.create_reports_template = [os.path.join(info.parent_dir,
                                                    'reports/report_preprocess_somatic.pmd')]
    pipe.local_create_reports_template = [reports_out_dir + '/' + info.project_name
                                          + '.qc.pmd']
    step_names.append('copy')
    # ========================
    # Make sample reports
    # ========================
    pipe.report = [os.path.join(reports_out_dir + '/' + info.project_name
                               + '.qc.html')]
    step_names.append('report')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=info.project_name,
                                      info=info)
    return pipeline_steps, 1


def run_reports(info):
    '''
        Function to run test workflow for Reports from kancero.
    '''
    pipeline_steps = info.pipeline_steps
    if len(pipeline_steps) == 0:
        info.resolve = True
    else:
        info.resolve = False
    #  ===============
    #  build reformat
    #  ===============
    info.pipe_name = 'reformat_qc'
    info.cores = 1
    info.h_vmem = '10G'
    pipeline_steps = pipe.make_pipelines(info, pipe_segment='reformat_qc',
                                    filenamer=sample_reformat,
                                    prior_segements=['dna_qc',
                                                     'calculate_contamination'],
                                    pipeline_steps=pipeline_steps)
    #  ===============
    #  Create reports
    #  ===============
    info.pipe_name = 'create_reports'
    info.cores = 1
    info.h_vmem = '24G'
    pipeline_steps = pipe.make_pipelines(info, pipe_segment='create_reports',
                                         filenamer=create_reports,
                                         prior_segements=['reformat_qc'],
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
