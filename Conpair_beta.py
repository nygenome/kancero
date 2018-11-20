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


def prefix_mismatch_test(sample, chrom_list,
                         sample2, chrom_list2):
    '''
        If pileups are from different genome patches (note
        they have to be from the same build) and the patches 
        name the chromosomes differently, this returns the
        name of the sample to convert to chr prefix-free pileup.
    '''
    data = pd.read_csv(chrom_list, sep='\t')
    data2 = pd.read_csv(chrom_list2, sep='\t')
    starts_w_chr = data.iloc[:,0][0].startswith('chr')
    starts_w_chr2 = data2.iloc[:,0][0].startswith('chr')
    if starts_w_chr != starts_w_chr2:
        if starts_w_chr:
            return sample
        if starts_w_chr2:
            return sample2
    else:
        return False


class Conpair_sample(pipe.Project):
    
    '''
        Class to handle info for Conpair sample runs (may be multi project dir runs).
    '''
    
    def __init__(self, about, args, run_steps):
        pipe.Project.__init__(self,
                              pipeline_steps=[],
                              pipe_name='',
                              out_dir=about.out_dir,
                              project=about.project,
                              alternate_project_dirs=args['other_projects'],
                              library=about.library,
                              genome_templates_file='config/dna_genome_references.json',
                              json_templates_file = 'config/Conpair.json',
                              interval_list='',
                              resolve=False, # resolve input BAMs in case from ER
                              reference=about.genome,
                              TN_file=about.TN_file,
                              job_type='array',
                              parent_dir=parent_dir,
                              q_project=args['q_project'],
                              run_steps=run_steps,
                              dry_run=False,
                              testing=False)
        self.concordance_only = args['concordance_only']
        self.sample = args['sample']
        self.sample2 = args['sample2']
        self.samples = [self.sample, self.sample2]
        self.sample_library = args['sample_library']
        self.sample2_library = args['sample2_library']
        # ========================
        # make single-sample pair info
        # ========================
        self.pair_info = {}
        pair_name = self.sample + '--' + self.sample2
        self.pair_names = [pair_name]
        self.pair_info[pair_name] = pipe.Pair(tumor=self.sample,
                                              normal=self.sample2,
                                              project=self.project,
                                              out_dir=self.out_dir)
        # resolve:
        self.pair_info[pair_name].tumor_final_bam = self.resolve_input_path(self.pair_info[pair_name].tumor_final_bam)
        self.pair_info[pair_name].normal_final_bam = self.resolve_input_path(self.pair_info[pair_name].normal_final_bam)
        # ========================
        # make single-sample sample info
        # ========================
        self.sample_info = {}
        self.sample_info[self.sample] = pipe.Sample(sample=self.sample,
                                                    project=self.project,
                                                    out_dir=self.out_dir)
        #resolve
        self.sample_info[self.sample].final_bam = self.resolve_input_path(self.sample_info[self.sample].final_bam)
        self.sample_info[self.sample2] = pipe.Sample(sample=self.sample2,
                                                    project=self.project,
                                                    out_dir=self.out_dir)
        #resolve
        self.sample_info[self.sample2].final_bam = self.resolve_input_path(self.sample_info[self.sample2].final_bam)
        # get rna genome
        if self.sample_library == 'RNA' or \
                self.sample2_library == 'RNA':
            self.rna_genome_templates = pipe.read_template(self.parent_dir, 'config/rna_genome_references.json')
        if self.sample_library == 'RNA':
            self.sample_info[self.sample].chrom_lengths = self.rna_genome_templates[args['rna_genome']]['chrom_lengths']
            self.sample_info[self.sample].reference_fa = [self.rna_genome_templates[args['rna_genome']]['reference']]
            self.sample_info[self.sample].marker_prefix = self.rna_genome_templates[args['rna_genome']]['conpair']['marker']
        else:
            self.sample_info[self.sample].chrom_lengths = self.genome_templates[about.genome]['chrom_lengths']
            self.sample_info[self.sample].reference_fa = self.reference_fa
            self.sample_info[self.sample].marker_prefix = self.genome_templates[about.genome]['conpair']['marker']
        if self.sample2_library == 'RNA':
            self.sample_info[self.sample2].chrom_lengths = self.rna_genome_templates[args['rna_genome']]['chrom_lengths']
            self.sample_info[self.sample2].reference_fa = [self.rna_genome_templates[args['rna_genome']]['reference']]
            self.sample_info[self.sample2].marker_prefix = self.rna_genome_templates[args['rna_genome']]['conpair']['marker']
        else:
            self.sample_info[self.sample2].chrom_lengths = self.genome_templates[about.genome]['chrom_lengths']
            self.sample_info[self.sample2].reference_fa = self.reference_fa
            self.sample_info[self.sample2].marker_prefix = self.genome_templates[about.genome]['conpair']['marker']
        self.sample_info[self.sample].library = self.sample_library
        self.sample_info[self.sample2].library = self.sample2_library


#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################


def pileup(info, pipeline_steps):
    '''
        Make array jobs for pileups.
    '''
    tool = 'gatk'
    type = 'conpair'
    conpair_version = info.get_software_version('verify_concordance_all')
    pileup_version = info.get_software_version('pileup')
    for sample in set(info.samples):
        step_names = ['pileup']
        pipe.final_bam = info.sample_info[sample].final_bam
        if not pipe.final_bam:
            log.error('Tumor normal pairs file incorrect. No Bam file exists for :' + sample)
            sys.exit(0)
        pileup_dir = info.sample_info[sample].sample_dir[0] + '/tmp/pileup_' + pileup_version + '/output'
        # ========================
        # Set variables for Conpair sample
        # done in kancero Conpair_sample class
        # ========================
        if not 'sample_library' in info.__dict__:
            # ========================
            # Set variables for Conpair project
            # ========================
            info.sample_info[sample].marker_prefix = info.genome_templates[info.reference]['conpair']['marker']
            info.sample_info[sample].reference_fa = info.reference_fa
            info.sample_info[sample].library = info.library
        # marker file
        pipe.marker_file = [os.path.join(info.parent_dir, info.sample_info[sample].marker_prefix)]
        # ========================
        # Pile up sample
        # ========================
        pipe.reference_fa = info.sample_info[sample].reference_fa
        pipe.pileup = [pileup_dir + '/' + sample + '.pileup.conpair-v.' + conpair_version + '.txt']
        info.library = info.sample_info[sample].library
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=sample,
                                          info=info)
                        
    return pipeline_steps, len(set(info.samples))


def resolve_conpair_file(file_er, file_kancero, info):
    '''
        Conpair filenames vary wildy so resolve these in this function.
    '''
    # resolve kancero input:
    resolved_file = info.resolve_input_path([file_er], fast=True, report_missing=False)
    if resolved_file:
        return resolved_file[0]
    resolved_file = info.resolve_input_path([file_kancero], fast=True)
    try:
        return resolved_file[0]
    # return False if file is missing
    except TypeError:
        log.warning('no file was found for ' + file_er + ' or ' + file_kancero)
        return resolved_file



def conpair(info, pipeline_steps):
    '''
        Make array jobs for conpair.
    '''
    tool = 'conpair'
    type = 'conpair'
    conpair_version = info.get_software_version('verify_concordance_all')
    pileup_version = info.get_software_version('pileup')
    info.library = 'WGS'
    for pair_name in set(info.pair_names):
        step_names = []
        tumor = info.pair_info[pair_name].tumor
        normal = info.pair_info[pair_name].normal
        if not 'sample_library' in info.__dict__:
            info.sample_info[tumor].chrom_lengths = info.genome_templates[info.reference]['chrom_lengths']
            info.sample_info[normal].chrom_lengths = info.genome_templates[info.reference]['chrom_lengths']
        tumor_pileup_dir = info.pair_info[pair_name].tumor_dir[0] + '/tmp/pileup_' + pileup_version + '/output'
        pipe.tumor_pileup = [tumor_pileup_dir + '/' + tumor + '.pileup.conpair-v.' + conpair_version + '.txt']
        normal_pileup_dir = info.pair_info[pair_name].normal_dir[0] + '/tmp/pileup_' + pileup_version + '/output'
        pipe.normal_pileup = [normal_pileup_dir + '/' + normal + '.pileup.conpair-v.' + conpair_version + '.txt']
        # ========================
        # fix sample prefix
        # ========================
        fix_sample = prefix_mismatch_test(tumor,
                                          info.sample_info[tumor].chrom_lengths,
                                          normal,
                                          info.sample_info[normal].chrom_lengths)
        if fix_sample:
            if fix_sample == tumor:
                pipe.pileup = pipe.tumor_pileup
            elif fix_sample == normal:
                pipe.pileup = pipe.normal_pileup
            pipe.remove_col_prefix = os.path.join(info.parent_dir, 'util/remove_col_prefix.py')
            step_names.append('remove_col_prefix')
        # ========================
        # run verify_concordance
        # ========================
        # text file (same for RNA and DNA)
        marker_txt_prefix = info.genome_templates[info.reference]['conpair']['txt']
        pipe.marker_text_file = [os.path.join(info.parent_dir, marker_txt_prefix)]
        conpair_dir = info.pair_info[pair_name].sample_dir[0] + '/' + tool # out dir
        pipe.conpair_dir = [info.parent_dir + '/Conpair/'] # script dir
        # ========================
        # all
        # ========================
        step_names.append('verify_concordance_all')
        pipe.verify_concordance = pipe.conpair_dir[0] + '/scripts/verify_concordance.py'
        pipe.concordance_all = [conpair_dir + '/' + pair_name + '.concordance.all.conpair-' + conpair_version + '.txt']
        # ========================
        # homozygous
        # ========================
        step_names.append('verify_concordance_homoz')
        pipe.concordance_homoz = [conpair_dir + '/' + pair_name + '.concordance.homoz.conpair-' + conpair_version + '.txt']
        if 'concordance_only' in info.__dict__:
            # skip contamination only an option for conpair sample
            if info.concordance_only:
                pipeline_steps += pipe.make_chain(step_names=step_names,
                                                  sample=pair_name,
                                                  info=info)
                continue
        # ========================
        # contamination
        # ========================
        step_names.append('contamination')
        pipe.contamination_tool = pipe.conpair_dir[0] + '/scripts/estimate_tumor_normal_contamination.py'
        pipe.contamination = [conpair_dir + '/' + pair_name + '.contamination.conpair-' + conpair_version + '.txt']
        pipe.precision = '0.001'
        pipe.mmq = '10'
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=pair_name,
                                          info=info)
    return pipeline_steps, len(set(info.pair_names))


def summary(info, pipeline_steps):
    '''
        Make array jobs for summary.
    '''
    tool = 'conpair'
    type = 'conpair'
    step_names = []
    conpair_version = info.get_software_version('verify_concordance_all')
    pileup_version = info.get_software_version('pileup')
    info.library = 'WGS'
    pipe.project = [info.project]
    pipe.TN_file = [info.TN_file]
    pipe.conpair_dir = [info.parent_dir + '/Conpair/'] # script dir
    conpair_out_dir = info.out_dir + '/compbio/Conpair/'
    summary_out_dir = info.out_dir + '/compbio/Summary/'
    # ========================
    # summary: merge pileup
    # ========================
    pipe.genotype_matrix = [conpair_out_dir + '/genotypes.tab']
    pipe.calculate_merge_project_genotypes = pipe.conpair_dir[0] + '/scripts/calculate_merge_project_genotypes.py'
    marker_txt_prefix = info.genome_templates[info.reference]['conpair']['txt']
    pipe.marker_text_file = [os.path.join(info.parent_dir, marker_txt_prefix)]
    log.info('Checking East River directories...')
    pipe.pileups = [info.resolve_input_path([info.sample_info[sample].sample_dir_in[0] + '/analysis/' + sample + '.pileup.conpair-20160318.01.txt'], fast=True) for sample in set(info.samples)]
    files_exist = filter(lambda file: file, pipe.pileups)
    pipe.pileups = [file[0] for file in files_exist]
    if len(files_exist) > 0:
        conpair_dir = '/analysis/'
        conpair_suffix =  '.pileup.conpair-20160318.01.txt'
        log.info('files found :' + str(len(files_exist)))
    else:
        log.info('Checking kancero directories...')
        pipe.pileups = [info.resolve_input_path([info.sample_info[sample].sample_dir_in[0] + '/tmp/pileup_' + pileup_version + '/output/' + sample + '.pileup.conpair-v.' + conpair_version + '.txt'], fast=True) for sample in set(info.samples)]
        files_exist = filter(lambda file: file, pipe.pileups)
        pipe.pileups = [file[0] for file in files_exist]
        if len(files_exist) > 0:
            conpair_dir = '/tmp/pileup_' + pileup_version + '/output/'
            conpair_suffix = '.pileup.conpair-v.' + conpair_version + '.txt'
            log.info('files found :' + str(len(files_exist)))
        else:
            log.error('No pileup files found')
            sys.exit(0)
    # ========================
    # summary: write manifest
    # ========================
    samples = [sample for sample in set(info.samples)]
    samples_w_pileups = [sample for sample in set(info.samples) if info.resolve_input_path([info.sample_info[sample].sample_dir_in[0] + conpair_dir + sample + conpair_suffix], fast=True)]
    print(len(pipe.pileups))
    print(len(samples_w_pileups))
    pileup_data = {'pileup' : pipe.pileups,
                    'sample_id' : samples_w_pileups}
    pileup_manifest = pd.DataFrame(pileup_data)
    pipe.pileup_manifest_file = [info.script_dir + '/pileup_manifest.csv']
    pileup_manifest.to_csv(pipe.pileup_manifest_file[0], index=False)
    step_names.append('summary_merge_pileup')
    # ========================
    # summary: genotype stats
    # ========================
    pipe.create_genotype_stats = pipe.conpair_dir[0] + '/inhouse/create_genotype_stats.py'
    pipe.genotype_stats = [conpair_out_dir + '/genotype_stats.tab']
    step_names.append('summary_genotype_stats')
    # ========================
    # summary: plot genotype stats
    # ========================
    pipe.plot_genotype_stats = pipe.conpair_dir[0] + '/inhouse/plot_genotype_stats.r'
    pipe.genotype_stats_pdf = [conpair_out_dir + '/genotype_stats.pdf']
    step_names.append('summary_plot_genotype_stats')
    # ========================
    # summary: plot genotype mismatches
    # ========================
    pipe.parse_metadata_plot_genotype_mismatches = pipe.conpair_dir[0] + '/inhouse/parse_metadata_plot_genotype_mismatches.sh'
    pipe.genotype_mismatch_dir = [conpair_out_dir + '/SAMPLE_SAMPLE_CONCORDANCE']
    pipe.mismatches_pdfs = [pipe.genotype_mismatch_dir[0] + '/' + pair_name + '_mismatches.pdf' for pair_name in set(info.pair_names)]
    pipe.conpair_inhouse = [pipe.conpair_dir[0] + '/inhouse']
    pipe.chrom_lengths = [info.genome_templates[info.reference]['chrom_lengths']]
    step_names.append('summary_plot_genotype_mismatches')
    # ========================
    # summary: sample sample concordance
    # ========================
    pipe.sample_sample_concordance = pipe.conpair_dir[0] + '/inhouse/sample_sample_concordance.py'
    pipe.concordance_pdfs = [pipe.genotype_mismatch_dir[0] + '/' + pair_name + '_concordance.pdf' for pair_name in set(info.pair_names)]
    step_names.append('summary_sample_sample_concordance')
    # ========================
    # summary: concordance matrix
    # ========================
    pipe.concordance_matrix_script = pipe.conpair_dir[0] + '/inhouse/concordance_matrix.py'
    pipe.conpair_out_dir = [conpair_out_dir]
    pipe.tumor_normal_concordance_matrix = [conpair_out_dir + '/tumor_normal_concordance_matrix.tab']
    pipe.tumor_tumor_concordance_matrix = [conpair_out_dir + '/tumor_tumor_concordance_matrix.tab']
    pipe.normal_normal_concordance_matrix = [conpair_out_dir + '/normal_normal_concordance_matrix.tab']
    step_names.append('summary_concordance_matrix')
    # ========================
    # summary: plot vcf concordance
    # tumor_normal
    # ========================
    pipe.plot_vcf_concordance = pipe.conpair_dir[0] + '/inhouse/plot_vcf_concordance.r'
    pipe.concordance_matrix = [conpair_out_dir + '/tumor_normal_concordance_matrix.tab']
    pipe.concordance_matrix_pdf = [conpair_out_dir + '/tumor_normal_concordance_matrix.pdf']
    step_names.append('summary_plot_vcf_concordance')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    # ========================
    # summary: plot vcf concordance
    # tumor_tumor
    # ========================
    pipe.concordance_matrix = [conpair_out_dir + '/tumor_tumor_concordance_matrix.tab']
    pipe.concordance_matrix_pdf = [conpair_out_dir + '/tumor_tumor_concordance_matrix.pdf']
    step_names = ['summary_plot_vcf_concordance']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      new_script_file=False,
                                      info=info)
    # ========================
    # summary: plot vcf concordance
    # normal_normal
    # ========================
    pipe.concordance_matrix = [conpair_out_dir + '/normal_normal_concordance_matrix.tab']
    pipe.concordance_matrix_pdf = [conpair_out_dir + '/normal_normal_concordance_matrix.pdf']
    step_names = ['summary_plot_vcf_concordance']
    # ========================
    # summary: make summary report
    # ========================
    pipe.parse_metadata_create_concordance_report = pipe.conpair_dir[0] + '/inhouse/parse_metadata_create_concordance_report.py'
    
    contaminations = []
    for pair_name in set(info.pair_names):
        tumor = info.pair_info[pair_name].tumor
        normal = info.pair_info[pair_name].normal
        contaminations.append({'tumor' : tumor,
                              'normal' : normal,
                              'file_er' : info.pair_info[pair_name].tumor_dir_in[0] + '/qc/' + pair_name + '.contamination.conpair-20160318.01.txt',
                              'file_kancero' : info.pair_info[pair_name].sample_dir[0] + '/' + tool + '/' + pair_name + '.contamination.conpair-' + conpair_version + '.txt'})
    data = pd.DataFrame(contaminations)
    data['resolved_file'] = data.apply(lambda row : resolve_conpair_file(row.file_er, row.file_kancero, info),axis=1)
    # filter data for lines with missing files
    data = data[(data.resolved_file != False)].copy()
    data['file'] = data.resolved_file
    pipe.contamination_files = data.resolved_file.tolist()
    pipe.contamination_files_txt = [conpair_out_dir + '/contamination_files.txt']
    data.to_csv(pipe.contamination_files_txt[0],
                columns=['tumor', 'normal', 'file'],
                index=False,
                header=False)
    pipe.repository = [info.parent_dir]
    pipe.concordance_matrix_pdfs = [conpair_out_dir + '/tumor_normal_concordance_matrix.pdf',
                                    conpair_out_dir + '/normal_normal_concordance_matrix.pdf',
                                    conpair_out_dir + '/tumor_tumor_concordance_matrix.pdf']
    pipe.summary_out_dir = [summary_out_dir]
    project_name = re.sub('Project_', '', re.sub('\/$', '', info.project).split('/')[-1])
    pipe.report_tex = [pipe.summary_out_dir[0] + '/Concordance_' + project_name + '.tex']
    pipe.report = [pipe.summary_out_dir[0] + '/Concordance_' + project_name + '.pdf']
    step_names.append('summary_create_concordance_report')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      new_script_file=False,
                                      info=info)
    return pipeline_steps, 1


def run_conpair(info):
    '''
        Function to run test workflow for Strelka2 from kancero.
    '''
    pipeline_steps = []
    info.pipe_name = 'pileup'
    info.cores = 1
    info.h_vmem = '18G'
    pipeline_steps = make_pipelines(info, pipe_segment='pileup',
                                    filenamer=pileup,
                                    prior_segements=[],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'conpair'
    info.cores = 1
    info.h_vmem = '18G'
    pipeline_steps = make_pipelines(info, pipe_segment='conpair',
                                    filenamer=conpair,
                                    prior_segements=['pileup'],
                                    pipeline_steps=pipeline_steps)
    info.pipe_name = 'summary'
    info.cores = 1
    info.h_vmem = '4G'
    pipeline_steps = make_pipelines(info, pipe_segment='summary',
                                    filenamer=summary,
                                    prior_segements=['pileup','conpair'],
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
