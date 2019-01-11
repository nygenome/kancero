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
import re
import pandas as pd
import Contamination

# =================================
# Set variables current
# =================================
parent_dir = os.path.abspath(os.path.join(os.path.dirname(__file__)))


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


def run_qc(info):
    '''
        Create the complete QC pipeline. If not a dry run then will only 
        validate the pipeline and end
    '''
    pipeline_steps = []
    #  ===============
    #  build QC
    #  ===============
    info.pipe_name = 'dna_qc'
    info.cores = 4
#    info.h_vmem = '30G'
    info.h_vmem = '40G'
    pipeline_steps = make_pipelines(info, pipe_segment='dna_qc',
                                    filenamer=sample_qc,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    #  ===============
    #  Contamination
    #  ===============
    if 'gnomad_biallelic' in info.genome_templates[info.reference] \
            and info.genome_templates[info.reference]['gnomad_biallelic'] != '':
        qc_json_templates_file = info.json_templates_file
        info.json_templates_file = 'config/Contamination.json' # GATK4
        info.pipe_name = 'calculate_contamination'
        pipeline_steps = make_pipelines(info, pipe_segment='calculate_contamination',
                                        filenamer=Contamination.calculate_contam_single,
                                        prior_segements=[],
                                        pipeline_steps=pipeline_steps)
        info.json_templates_file = qc_json_templates_file # reset step template
    info.pipeline_steps = pipeline_steps
    info.record_job_ids()
    return True


def sample_qc(pipeline_steps, info):
    '''
        Make array jobs for QC steps individually. One array job runs all steps
        for all samples.
    '''
    pipe.reference_fa = info.reference_fa
    pipe.reference_2bit = [info.genome_templates[info.reference]['reference_2bit']]
    #  ========================================
    #  Lists of output files for reformatting
    #  ========================================
    pipe.all_alignment_summary_metrics = []
    pipe.all_quality_by_cycle_metrics = []
    pipe.all_quality_distribution_metrics = []
    pipe.all_insert_size_metrics = []
    pipe.all_FlagStat = []
    pipe.all_HsMetrics = []
    pipe.all_HsMetrics_perTargetCoverage = []
    pipe.all_binest_coverage = []
    pipe.all_HsMetrics_perTargetCoverage_autocorr = []
    pipe.all_gc_bias_summary = []
    pipe.all_CollectWgsMetrics = []
    pipe.all_autocorroutput_1_100 = []
    pipe.all_quality_distribution_metrics_pre_bqsr = []
    pipe.all_quality_by_cycle_metrics_pre_bqsr = []
    #  ========================================
    #  Run QC for each sample
    #  ========================================
    for sample in set(info.samples):
        sample_dir = info.sample_info[sample].sample_dir[0] # get from info
        pipe.temp_dir = [sample_dir + '/temp/'] # temp dir for java tools
        pipe.sample_dir = [sample_dir ] # directory for each sample
        pipe.sample = sample
        if info.new_bam:
            pipe.final_bam = info.sample_info[sample].out_final_bam
        else:
            pipe.final_bam = info.resolve_input_path(info.sample_info[sample].final_bam)
        pipe.final_bai = [re.sub(r'.bam$', '.bai', pipe.final_bam[0])]
        MultipleMetrics_base = sample_dir + '/qc/' + sample + '.MultipleMetrics'
        pipe.MultipleMetrics_base = MultipleMetrics_base
        pipe.alignment_summary_metrics = [MultipleMetrics_base + '.alignment_summary_metrics']
        pipe.all_alignment_summary_metrics += [MultipleMetrics_base + '.alignment_summary_metrics']
        pipe.base_distribution_by_cycle_metrics = [MultipleMetrics_base + '.base_distribution_by_cycle_metrics']
        pipe.base_distribution_by_cycle_pdf = [MultipleMetrics_base + '.base_distribution_by_cycle.pdf']
        pipe.insert_size_Histogram_pdf = [MultipleMetrics_base + '.insert_size_Histogram.pdf']
        pipe.insert_size_metrics = [MultipleMetrics_base + '.insert_size_metrics']
        pipe.all_insert_size_metrics += [MultipleMetrics_base + '.insert_size_metrics']
        pipe.quality_by_cycle_metrics = [MultipleMetrics_base + '.quality_by_cycle_metrics']
        pipe.all_quality_by_cycle_metrics += [MultipleMetrics_base + '.quality_by_cycle_metrics']
        pipe.quality_by_cycle_pdf = [MultipleMetrics_base + '.quality_by_cycle.pdf']
        pipe.quality_distribution_metrics = [MultipleMetrics_base + '.quality_distribution_metrics']
        pipe.all_quality_distribution_metrics += [MultipleMetrics_base + '.quality_distribution_metrics']
        pipe.quality_distribution_pdf = [MultipleMetrics_base + '.quality_distribution.pdf']
        # =================================
        # Add multiple metrics step
        # =================================
        step_names = ['multiple_metrics']
        # =================================
        # Add pre BQSR multiple metrics step
        # =================================
        pipe.MultipleMetrics_base_pre_bqsr = sample_dir + '/qc/' + sample + '.dedup.MultipleMetrics'
        if info.new_bam:
            pipe.merged_dedup_bam = [sample_dir + '/analysis/' + sample + '.merged_dedup.bam']
            pipe.merged_dedup_bai = [sample_dir + '/analysis/' + sample + '.merged_dedup.bam.bai']
        else:
            pipe.merged_dedup_bam = info.resolve_input_path([info.sample_info[sample].sample_dir_in[0] + '/analysis/' + sample + '.merged_dedup.bam'])
            pipe.merged_dedup_bai = info.resolve_input_path([info.sample_info[sample].sample_dir_in[0] + '/analysis/' + sample + '.merged_dedup.bam.bai'])
        pipe.quality_distribution_metrics_pre_bqsr = [pipe.MultipleMetrics_base_pre_bqsr + '.quality_distribution_metrics']
        pipe.all_quality_distribution_metrics_pre_bqsr += [pipe.MultipleMetrics_base_pre_bqsr + '.quality_distribution_metrics']
        pipe.quality_distribution_pdf_pre_bqsr = [pipe.MultipleMetrics_base_pre_bqsr + '.quality_distribution.pdf']
        pipe.quality_by_cycle_metrics_pre_bqsr = [pipe.MultipleMetrics_base_pre_bqsr + '.quality_by_cycle_metrics']
        pipe.all_quality_by_cycle_metrics_pre_bqsr += [pipe.MultipleMetrics_base_pre_bqsr + '.quality_by_cycle_metrics']
        pipe.quality_by_cycle_pdf_pre_bqsr = [pipe.MultipleMetrics_base_pre_bqsr + '.quality_by_cycle.pdf']
        if pipe.merged_dedup_bam:
            step_names += ['multiple_metrics_pre_bqsr']
        else:
            log.warning('skipping pre-BQSR metrics because BAM file not found')
        # =================================
        # Add GC bias step
        # =================================
        step_names += ['collect_gc_bias_metrics']
        pipe.gc_bias_summary = [pipe.sample_dir[0] + '/qc/' + sample + '.GcBiasMetrics.gc_bias_summary']
        pipe.all_gc_bias_summary += [pipe.sample_dir[0] + '/qc/' + sample + '.GcBiasMetrics.gc_bias_summary']
        pipe.gc_bias_metrics = [pipe.sample_dir[0] + '/qc/' + sample + '.GcBiasMetrics.gc_bias_metrics']
        pipe.gc_bias_pdf = [pipe.sample_dir[0] + '/qc/' + sample + '.GcBiasMetrics.gc_bias.pdf']
        # =================================
        # Add flag stat step
        # =================================
        step_names += ['flagstat']
        pipe.FlagStat = [pipe.sample_dir[0] + '/qc/' + sample + '.FlagStat.txt']
        pipe.all_FlagStat += [pipe.sample_dir[0] + '/qc/' + sample + '.FlagStat.txt']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=sample,
                                          split_files=True,
                                          info=info)
        step_names = []
        # =================================
        # Add HsMetrics step output files
        # =================================
        pipe.HsMetrics = [pipe.sample_dir[0] + '/qc/' + sample + '.HsMetrics.txt']
        pipe.all_HsMetrics += [pipe.sample_dir[0] + '/qc/' + sample + '.HsMetrics.txt']
        pipe.HsMetrics_perTargetCoverage = [pipe.sample_dir[0] + '/qc/' + sample + '.HsMetrics.perTargetCoverage.txt']
        pipe.all_HsMetrics_perTargetCoverage += [pipe.sample_dir[0] + '/qc/' + sample + '.HsMetrics.perTargetCoverage.txt']
        if info.genome_templates[info.reference]['organism'] == 'Human': # no interval file for mouse
            # =================================
            # Add HsMetrics step WGS
            # =================================
#            step_names += ['DEPRECATED_calculate_hs_metrics'] # Current ER version
            step_names += ['hs_metrics']
            pipe.hs_metrics_intervals = [ info.genome_templates[info.reference]['hs_metrics_intervals'] ]
            # =================================
            # Format HsMetrics step WGS
            # =================================
            step_names += ['format_hs_metrics']
            pipe.create_autocorrelation_input = info.parent_dir + '/qc/create_autocorrelation_input.v.0.1.pl'
            pipe.HsMetrics_perTargetCoverage_autocorr = [pipe.sample_dir[0] + '/qc/' + sample + '.HsMetrics.perTargetCoverage.txt.autocorr']
            pipe.all_HsMetrics_perTargetCoverage_autocorr += [pipe.sample_dir[0] + '/qc/' + sample + '.HsMetrics.perTargetCoverage.txt.autocorr']
            # =================================
            # Individual autocorrelation WGS
            # =================================
            step_names += ['autocorrelations']
            pipe.qc_dir = [pipe.sample_dir[0] + '/qc/']
            pipe.ASP_modified_final = info.parent_dir + '/qc/ASP_modified_final.v.0.1.R'
            pipe.autocorroutput_1_100 = [pipe.sample_dir[0] + '/qc/' + sample + '.autocorroutput.1.100.txt']
            pipe.all_autocorroutput_1_100 += [pipe.sample_dir[0] + '/qc/' + sample + '.autocorroutput.1.100.txt']
            pipeline_steps += pipe.make_chain(step_names=step_names,
                                              sample=sample,
                                              shell_id='hs_metrics',
                                              split_files=False,
                                              info=info)
            step_names = []
        # =================================
        # Add HsMetrics step Exome
        # =================================
#        step_names += ['DEPRECATED_hs_metrics_exome'] # Current ER version
        step_names += ['hs_metrics_exome']
        pipe.interval_list = [info.interval_list]
        # =================================
        # CollectOxoGMetrics variables
        # =================================
        pipe.CollectOxoGMetrics = [pipe.sample_dir[0] + '/qc/' + sample + '.CollectOxoGMetrics.txt']
        pipe.interval_list = [info.interval_list]
        # =================================
        # CollectOxoGMetrics WGS
        # =================================
        step_names += ['collect_oxo_g_metrics_wgs']
        # =================================
        # CollectOxoGMetrics Exome
        # =================================
        step_names += ['collect_oxo_g_metrics_exome']
        # =================================
        # CollectWgsMetrics WGS
        # =================================
        interval_list_templates = pipe.read_template(info.parent_dir, 'config/interval_lists_references.json')
        pipe.random_intervals = [interval_list_templates[info.reference]['random_interval_list']['interval_list']]
        if pipe.random_intervals[0] != '':
            step_names += ['collect_wgs_metrics_wgs_decoy']
        else:
            step_names += ['collect_wgs_metrics_wgs']
        pipe.CollectWgsMetrics = [os.path.join(pipe.sample_dir[0] + '/qc/' + sample + '.CollectWgsMetrics.txt')]
        pipe.all_CollectWgsMetrics += [os.path.join(pipe.sample_dir[0] + '/qc/' + sample + '.CollectWgsMetrics.txt')]
        # =================================
        # DepthOfCoverage Exome
        # =================================
        step_names += ['depth_of_coverage_exome']
        genome_templates = pipe.read_template(info.parent_dir, 'config/dna_genome_references.json')
        pipe.RefSeq_gene_list = [genome_templates[info.reference]['ref_seq_gene_list']]
        pipe.DepthOfCoverage_prefix = os.path.join(pipe.sample_dir[0] + '/qc/' + sample + '.DepthOfCoverage')
        pipe.DepthOfCoverage_sample_summary = [pipe.DepthOfCoverage_prefix + '.sample_summary']
        pipe.DepthOfCoverage_sample_statistics = [pipe.DepthOfCoverage_prefix + '.sample_statistics']
        pipe.DepthOfCoverage_sample_gene_summary = [pipe.DepthOfCoverage_prefix + '.sample_gene_summary']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=sample,
                                          split_files=True,
                                          info=info)
        # =================================
        # Binest coverage
        # =================================
        step_names = []
        step_names += ['binest']
        pipe.binest = os.path.join(info.parent_dir, 'binest/binest')
        pipe.binest_cov = [pipe.sample_dir[0] + '/qc/' + sample + '.binest.coverage.txt']
        pipe.all_binest_coverage += pipe.binest_cov
        # =================================
        # Plot binest coverage
        # =================================
        step_names += ['plot_bin_cov']
        pipe.plot_bin_cov = os.path.join(info.parent_dir, 'binest/plot_bin_cov.R')
        pipe.genome_templates = [os.path.join(info.parent_dir, info.genome_templates_file)]
        pipe.norm_coverage_by_chr_png = [pipe.sample_dir[0] + '/qc/' + sample + '.binest.coverage.png']
        pipe.genome = info.reference
        pipe.sample = sample
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=sample,
                                          shell_id='binest',
                                          split_files=False,
                                          info=info)
    return pipeline_steps, len(list(set(info.samples)))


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


###########################################################################

#[bwa,
#$ -pe smp 4
#$ -l h_vmem=40G
#novosort_markduplicates, # requires 48G try 56 if this fails
#$ -l h_vmem=56G
#HsMetrics,
#$ -l h_vmem=8G
#qc_exome_v2,
#$ -pe smp 2
#$ -l h_vmem=12G
#qc_wgs_v2
#$ -pe smp 2
#$ -l h_vmem=12G]
#


#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################


def main():
    '''
        Script to run test workflow for sample DNA QC.
    '''
    sys.stdout.write('Run from kancero')
##########################################################################
#####       Execute main unless script is simply imported     ############
#####                for individual functions                 ############
##########################################################################
if __name__ == '__main__':
    main()
