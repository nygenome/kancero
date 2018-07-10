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


def make_pipelines(info, pipe_segment,
                   filenamer,
                   pipeline_steps,
                   prior_segements=None,
                   validate_pipeline=True):
    '''
        Creates one pipeline pipe_segment
        (one step or series of steps) 
        if pipe_segment in runsteps.
        If not a dry run then will only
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
        # Where components are the number of job ids per sample.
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


def make_manifest(info, titan_ploidy='2'):
    '''
        Make a manifest of resolved paths for slide deck generation.
    '''
    tumor = [info.pair_info[pair_name].tumor for pair_name in set(info.pair_names)]
    normal = [info.pair_info[pair_name].normal for pair_name in set(info.pair_names)]
    # sample is now pair for python!!
    data = pd.DataFrame({'pair' : list(set(info.pair_names)),
                        'tumor' : tumor,
                        'normal' : normal})
    data['binest_tumor_coverage_files'] = data.apply(lambda row: resolve([info.sample_info[row.tumor].sample_dir_in[0] + '/qc/'  + row.tumor + '.binest.coverage.txt'], info), axis=1)
    data['binest_normal_coverage_files'] = data.apply(lambda row: resolve([info.sample_info[row.normal].sample_dir_in[0] + '/qc/'  + row.normal + '.binest.coverage.txt'], info), axis=1)
    data['bic_seq_files'] = data.apply(lambda row: resolve([info.sample_info[row.tumor].sample_dir_in[0] + '/analysis/structural_variants/' + row.pair + '.sv.bicseq.v0.7a.txt'], info), axis=1)
    data['titan_files'] = data.apply(lambda row: resolve([info.sample_info[row.tumor].sample_dir_in[0] + '/analysis/structural_variants/TitanCNA_initial_ploidy_' + titan_ploidy + '/' + row.tumor + '.tumour_counts_hetsnps_filtered_merged.txt'], info), axis=1)
    data['snv_files'] = data.apply(lambda row: resolve([info.sample_info[row.tumor].sample_dir_in[0] + '/analysis/' + row.pair + '.snv.union.v' + info.pipeline_version + '.annotated.txt'], info), axis=1)
    data['indel_files'] = data.apply(lambda row: resolve([info.sample_info[row.tumor].sample_dir_in[0] + '/analysis/' + row.pair + '.indel.union.v' + info.pipeline_version + '.annotated.txt'], info), axis=1)
    data['sv_union_files'] = data.apply(lambda row: resolve([info.sample_info[row.tumor].sample_dir_in[0] + '/analysis/structural_variants/annotation/' + row.pair + '.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.bedpe'], info), axis=1)
    data['sv_somatic_files'] = data.apply(lambda row: resolve([info.sample_info[row.tumor].sample_dir_in[0] + '/analysis/structural_variants/annotation/' + row.pair + '.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.bedpe'], info), axis=1)
    data['sv_high_conf_files'] = data.apply(lambda row: resolve([info.sample_info[row.tumor].sample_dir_in[0] + '/analysis/structural_variants/annotation/' + row.pair + '.meta.merged.anno.genes.gFeatures.splazers3.tumor.normal.somatic.high.conf.with_crest_only.bedpe'], info), axis=1)
    data['somatic_signatures_files'] = data.apply(lambda row: resolve([info.project + '/Summary/' + row.pair + '.snv.union.signatures.txt'], info), axis=1)
    data['binest_tumor_coverage_files'] = data.apply(lambda row: resolve([info.sample_info[row.tumor].sample_dir_in[0] + '/qc/'  + row.tumor + '.binest.coverage.txt'], info), axis=1)
    data['contamination_dirs'] = data.apply(lambda row: info.sample_info[row.tumor].sample_dir_in[0] + '/qc/', axis=1)
    data['contamination_files'] = data.apply(lambda row: resolve_contamination(row.contamination_dirs, row.pair, info, conpair_version='0.1', fast=True), axis=1)
    return data


def make_summary_manifest(info):
    '''
        Make a manifest of project summary files for resolved paths to use in 
        slide deck generation.
    '''
    data = {'insert_file' : resolve([info.project + '/compbio/QC/insert_size_metrics.txt'],
                                    info),
            'quality_by_cycle_file' : resolve([info.project + '/compbio/QC/quality_by_cycle_metrics.txt'],
                                    info),
            'picard_coverage_file' : resolve([info.project + '/compbio/QC/picard_coverage_metrics.txt'],
                                    info),
            'binest_coverage_file' : resolve([info.project + '/compbio/QC/Coverage/All_Samples_Coverage'],
                                    info),
            'flagstat_metrics_file' : resolve([info.project + '/compbio/QC/flagstat_metrics.txt'],
                                             info),
            'tumor_tumor_con_file' : resolve([info.project + '/compbio/Conpair/tumor_tumor_concordance_matrix.tab'],
                                              info),
            'tumor_normal_con_file' : resolve([info.project + '/compbio/Conpair/tumor_normal_concordance_matrix.tab'],
                                             info),
            'autocorrelation_file' : resolve([info.project + '/compbio/QC/autocorrelation.txt'],
                                              info)
    }
    data = pd.DataFrame([data])
    return data


def resolve_contamination(contamination_dir, pair, info,
                          conpair_version='0.1', fast=True):
    '''
        Pick from one of two possible Conpair filenames.
    '''
    compair_suffixes = ['.contamination.conpair-20160318.01.txt',
                        '.contamination.conpair-' + conpair_version + '.txt']
    for compair_suffix in compair_suffixes:
        file = contamination_dir + '/' + pair + compair_suffix
        contamination_file = info.resolve_input_path([file], fast=fast)
        if contamination_file:
            return contamination_file[0]
    # else guess that ER ran
    guess = contamination_dir + '/' + pair + compair_suffixes[0]
    return guess


def resolve(file, info):
    '''
        Locate file if possible.
    '''
    file = info.resolve_input_path(file, fast=True)
    if not file:
        return 'NA'
    return file[0]

#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################


def slide_deck(info, pipeline_steps):
    '''
        Make array jobs for slide_deck.
    '''
    tool = 'slide_deck'
    type = 'slide_deck'
    
    step_names = []
    pipe.create_production_pptx = os.path.join(info.parent_dir,
                                               'plotting/create_production_pptx.r')
    pipe.reference = info.reference
    pipe.parent = [info.parent_dir]
    pipe.genome_templates_file = [os.path.join(info.parent_dir,
                                              info.genome_templates_file)]
    pipe.sort_qc = info.sort_qc
    pipe.sort_results = info.sort_results
    pipe.project = info.project
    pipe.project_name = info.project_name
    pipe.chrom_lengths = [os.path.join(info.parent_dir,
                                       info.genome_templates[info.reference]['chrom_lengths'])]
    if info.analyst == 'False':
        analysts = pipe.read_template(info.parent_dir,
                                 'config/analysts.json')
        analyst = getpass.getuser()
        try:
            pipe.analyst = analysts[analyst]['name']
        except KeyError:
            log.error('Unknown analyst. Pleas use --analyst flag')
            sys.exit(0)
    else:
        pipe.analyst = info.analyst
    print('pipe.analyst', pipe.analyst)
    # ========================
    # Make file manifests
    # ========================
    summary_out_dir = info.out_dir + '/compbio/Summary'
    if not os.path.isdir(summary_out_dir):
        os.makedirs(summary_out_dir, 0770)
    data = make_manifest(info)
    pipe.slide_manifest = [summary_out_dir + '/slide_manifest.csv']
    data.to_csv(pipe.slide_manifest[0],
                index=False)
    summary_data = make_summary_manifest(info)
    pipe.summary_slide_manifest = [summary_out_dir + '/summary_slide_manifest.csv']
    summary_data.to_csv(pipe.summary_slide_manifest[0],
                        index=False)
    pipe.amp_log2_cutoff = info.amp_log2_cutoff
    pipe.del_log2_cutoff = info.del_log2_cutoff
    pipe.goal_covs = info.goal_covs
    pipe.output_prefix = summary_out_dir + '/' + info.project_name
    if info.two_plus == 'True':
        pipe.two_plus = '--two_plus'
    else:
        pipe.two_plus = ''
    pipe.pipeline_version = info.pipeline_version
    if info.genome_templates[info.reference]['organism'] == 'Mouse':
        pipe.mouse = '--mouse'
    else:
        pipe.mouse = ''
    if info.cbc == 'True':
        pipe.cbc = '--cbc'
    else:
        pipe.cbc = ''
    pipe.slide_deck = [pipe.output_prefix + '_report.pptx']
    step_names.append('slide_deck')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pipe.project_name,
                                      info=info)
    return pipeline_steps, 1


def run_slide_deck(info):
    '''
        Function to run test workflow for SlideDeck from kancero.
    '''
    pipeline_steps = []
    info.pipe_name = 'slide_deck'
    info.cores = 1
    info.h_vmem = '18G'
    pipeline_steps = make_pipelines(info, pipe_segment='slide_deck',
                                    filenamer=slide_deck,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipeline_steps = pipeline_steps
    info.record_job_ids()
    return True



def main():
    '''
        Script to run test workflow for SlideDeck.
    '''
    sys.stdout.write('Run from kancero\n')
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
