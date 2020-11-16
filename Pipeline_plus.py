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

#######################################
# Main function writes shell scripts
# and organizes output directories
#######################################

def ascat(info, pipeline_steps, sample):
    ''' Run AscatNGS'''
    pair_name = sample
    step_names = []
    pipe.cores = str(info.cores)
    if info.ploidy:
        ploidy_data = pd.read_csv(info.ploidy)
        pipe.ploidy = str(ploidy_data[ploidy_data.pair_name == pair_name].ploidy.values[0])
        pipe.purity = str(ploidy_data[ploidy_data.pair_name == pair_name].purity.values[0])
    normal = info.pair_info[pair_name].normal
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    tool = 'ascat'
    ascat_version = info.get_software_version('ascat')
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/ascat' + ascat_version + '/tmp'
    pipe.markers = [info.genome_templates[info.reference]['ascat_markers']]
#     pipe.gender_loci = [tmp_out_prefix + '/tmp/' + pair_name + '.gender.loci']
#     step_names.append('build_gender')
    pipe.gender_chrom = info.y
    pipe.out_dir = info.pair_info[pair_name].sample_dir[0] + '/ascat' + ascat_version + '/'
    pipe.gender_loci = [info.genome_templates[info.reference]['ascat_gender_loci']]
    pipe.ascat_fasta = info.reference_fa
    pipe.organism = info.genome_templates[info.reference]['organism']
    pipe.production_key = info.genome_templates[info.reference]['production_key']
    if info.library == 'WGS':
        pipe.protocol = info.library
    elif info.library == 'Exome':
        pipe.protocol = 'WXS'
    if info.ploidy:
        step_names.append('ascat_custom')
    else:
        step_names.append('ascat')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    return pipeline_steps, len(info.pairs)

def ichor_prep(info, pipeline_steps, sample):
    '''Run cfDNA prep pipeline on each tumor sample
        Only supports GRCh37_decoy at the moment'''
    if info.genome_templates[info.reference]['organism'] in ['Human']:
        pipe.chroms = '\"c(' + ','.join([chrom for chrom in info.chroms]) + ')\"'
        pipe.chrom_list = ','.join([chrom for chrom in info.chroms])
        pipe.autosomes = '\"c(' + ','.join([chrom for chrom in info.chroms if (not 'x' in chrom.lower()) and (not 'y' in chrom.lower())]) + ')\"'
        sample_id = sample
        step_names = []
        pipe.final_bam = info.sample_info[sample_id].final_bam
        # read counter
#        pipe.bin_size = '1000000'
#        pipe.tumor_wig_file = [info.sample_info[sample_id].sample_dir[0] + '/read_count/tmp/' + sample_id + '.' + pipe.bin_size + '.wig']
#        step_names = ['read_counter']
        pipe.bin_size = '1000000'
        pipe.chrom_lengths = [info.genome_templates[info.reference]['chrom_lengths']]
        pipe.interval_bed = [info.sample_info[sample_id].sample_dir[0] + '/read_count/tmp/' + sample_id + '.intervals.' + pipe.bin_size + '.bed']
        step_names = ['get_intervals']
        pipe.get_wig = info.parent_dir + '/ichor/get_wig.py'
        pipe.tumor_wig_file = [info.sample_info[sample_id].sample_dir[0] + '/read_count/tmp/' + sample_id + '.' + pipe.bin_size + '.wig']
        step_names.append('get_wig')
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                  sample=sample_id,
                                  info=info)
    return pipeline_steps, len(info.tumors)

            
def ichor_cna(info, pipeline_steps, sample):
    '''Run cfDNA prep pipeline on each tumor sample
        Only supports GRCh37_decoy at the moment
        HD_ULP_PoN_1Mb_median_normAutosome_mapScoreFiltered_median.chrpre.rds
        '''
    if info.genome_templates[info.reference]['organism'] in ['Human']:
        # ichor CNA at 50%
        step_names = []
        step_names.append('ichor_cna')
        sample_id = sample
        pipe.sample_id = sample_id
        pipe.bin_size = '1000000'
        if not info.chroms[0].startswith('chr'):
            pipe.chroms = '\"c(' + ','.join(['\'' + 'chr' + chrom + '\'' for chrom in info.chroms]) + ')\"'
            pipe.autosomes = '\"c(' + ','.join(['\'' + 'chr' + chrom + '\''for chrom in info.chroms if (not 'x' in chrom.lower()) and (not 'y' in chrom.lower())]) + ')\"'
        else:
            pipe.chroms = '\"c(' + ','.join(['\'' + chrom + '\'' for chrom in info.chroms]) + ')\"'
            pipe.autosomes = '\"c(' + ','.join(['\'' + chrom + '\'' for chrom in info.chroms if (not 'x' in chrom.lower()) and (not 'y' in chrom.lower())]) + ')\"'
        pipe.chrom_list = ','.join([chrom for chrom in info.chroms])
        pipe.tumor_wig_file = [info.sample_info[sample_id].sample_dir[0] + '/read_count/tmp/' + sample_id + '.' + pipe.bin_size + '.wig']
        pipe.cna = [info.sample_info[sample_id].sample_dir[0] + '/ichorCNA_default/' + sample_id + '.' + pipe.bin_size + '.cna.seg']
        pipe.libdir = '/gpfs/commons/home/mshah/gitlab/cfdna-research/scripts/ichorCNA/ichorCNA/'
        pipe.gc_wig = [info.genome_templates[info.reference]['ichor_gc']]
        pipe.map_wig =[info.genome_templates[info.reference]['ichor_map']]
        pipe.genome_build = info.genome_templates[info.reference]['annotation']['chasmplus_version']
        # resource file hard coded in Rscript!
        # ichor CNA at 50%
        pipe.centromere = [info.genome_templates[info.reference]['ichor_centromere']]
        pipe.estimateNormal_panel = [info.genome_templates[info.reference]['ichor_pon']]
        pipe.tumor_fraction = '0.5'
        pipe.out_dir = [info.sample_info[sample_id].sample_dir[0] + '/ichorCNA_default/']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=sample_id,
                                      info=info)
        # ichor CNA at 99%
        step_names = ['ichor_cna']
        pipe.tumor_fraction = '0.99'
        pipe.out_dir = [info.sample_info[sample_id].sample_dir[0] + '/ichorCNA_low_tf/']
        pipe.cna = [info.sample_info[sample_id].sample_dir[0] + '/ichorCNA_low_tf/' + sample_id + '.' + pipe.bin_size + '.cna.seg']
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=sample_id,
                                      new_script_file=False,
                                      info=info)
    return pipeline_steps, len(info.tumors)

def baf(info, pipeline_steps, sample):
    '''
        Make array jobs for BAF calc.
    '''
    pair_name = sample
    step_names = []
    normal = info.pair_info[pair_name].normal
    pipe.normal_final_bam = info.pair_info[pair_name].normal_final_bam
    pipe.tumor_final_bam = info.pair_info[pair_name].tumor_final_bam
    tmp_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/baf/tmp'
    baf_out_prefix = info.pair_info[pair_name].sample_dir[0] + '/baf'
    if info.genome_templates[info.reference]['organism'] == 'Human':
        annotated_ext = '.recalibrated.haplotypeCalls.norm.annotated.vcf'
    elif info.genome_templates[info.reference]['organism'] == 'Mouse':
        annotated_ext = '.haplotypeCalls.norm.annotated.downsample.vcf'
    pipe.cores = str(info.cores)
    pipe.h_vmem = str(info.h_vmem)
    haplotypecaller_version = info.get_software_version('haplotypecaller')
    tool = 'haplotypecaller'
    pipe.haplotypecaller_dir = [info.sample_info[normal].sample_dir[0] + '/variants/']
    tmp_out_prefix = pipe.haplotypecaller_dir[0] + '/tmp'
    pipe.reference_fa = info.reference_fa
    pipe.normal_final_bam = info.sample_info[normal].final_bam
    if info.resolve_haplotypecaller_annot:
        haplotypecaller_dir_in = [info.sample_info[normal].sample_dir_in[0] + '/variants/']
        haplotypecaller_norm_vcf = [haplotypecaller_dir_in[0] + '/' + normal + annotated_ext]
        pipe.haplotypecaller_norm_vcf = info.resolve_input_path(haplotypecaller_norm_vcf)
    else:
        pipe.haplotypecaller_norm_vcf = [pipe.haplotypecaller_dir[0] + '/' + normal + annotated_ext]
    # multi_merge (join multiallelic sites onto one line)
    pipe.geno_vcf = list(pipe.haplotypecaller_norm_vcf)
    step_names.append('multi_merge')
    pipe.multiallelic_vcf = [tmp_out_prefix + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.multiallelic.vcf']
    # filter_for_het_snps
    step_names.append('filter_for_het_snps')
    pipe.normal = normal
    pipe.het_vcf = [tmp_out_prefix + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.het.vcf']
    if info.genome_templates[info.reference]['organism'] == 'Human':
        # filter for known variants
        step_names.append('filter_baf')
        pipe.filter_baf = info.parent_dir + '/postprocess/filter_baf.py'
    pipe.known_het_vcf = [tmp_out_prefix + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.known.het.vcf']
    if info.library != 'WGS' or info.genome_templates[info.reference]['organism'] != 'Human':
        pipe.known_het_vcf = list(pipe.het_vcf)
    # allele_counts
    step_names.append('allele_counts')
    pipe.allele_counts = info.parent_dir + '/germ/parse_bam_generate_features_v3.py'
    pipe.allele_counts_txt = [tmp_out_prefix + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.alleles.txt']
    # calc_baf
    step_names.append('calc_baf')
    pipe.calc_baf = info.parent_dir + '/germ/calc_baf.py'
    pipe.baf_txt = [baf_out_prefix + '/' + pair_name + '.' + tool + '.v' + haplotypecaller_version + '.baf.txt']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=pair_name,
                                      info=info)
    return pipeline_steps, len(info.pair_names)


def haplotypecaller(info, pipeline_steps, sample):
    '''
        Make array jobs for haplotypecaller. Run on
        autosomes and ChrM for mitochondrial annotation steps.
    '''
    normal = sample
    pipe.cores = str(info.cores)
    pipe.h_vmem = str(info.h_vmem)
    haplotypecaller_version = info.get_software_version('haplotypecaller')
    tool = 'haplotypecaller'
    pipe.reference_fa = info.reference_fa
    pipe.haplotypecaller_dir = [info.sample_info[normal].sample_dir[0] + '/variants/']
    tmp_out_prefix = pipe.haplotypecaller_dir[0] + '/tmp'
    pipe.normal_final_bam = info.sample_info[normal].final_bam
    info.vcfs_to_merge[normal] = []
    for chrom in list(info.chroms) + [info.m]:
        pipe.chrom = chrom
        #  =================
        #  HC step
        #  =================
        pipe.temp_dir = [tmp_out_prefix]
        step_names = ['haplotypecaller']
        pipe.haplotypecaller_chrom_vcf = [tmp_out_prefix + '/' + normal + '.' + chrom + '.haplotypeCalls.er.raw.vcf']
        info.vcfs_to_merge[normal].append(pipe.haplotypecaller_chrom_vcf[0])
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=normal,
                                          shell_id=chrom,
                                          info=info)
    return pipeline_steps, len(info.normals)


def make_filenames(info, sample):
    '''
        Make HC chrom filenames incase HC has been run and merge step needs to be run.
    '''
    normal = sample
    pipe.haplotypecaller_dir = [info.sample_info[normal].sample_dir[0] + '/variants/']
    tmp_out_prefix = pipe.haplotypecaller_dir[0] + '/tmp'
    info.vcfs_to_merge[normal] = []
    for chrom in list(info.chroms) + [info.m]:
        pipe.haplotypecaller_chrom_vcf = [tmp_out_prefix + '/' + normal + '.' + chrom + '.haplotypeCalls.er.raw.vcf']
        info.vcfs_to_merge[normal].append(pipe.haplotypecaller_chrom_vcf[0])


def haplotypecaller_post(info, pipeline_steps, sample):
    '''
        Make array jobs for running after haplotypecaller.
    '''
    normal = sample
    pipe.reference_fa = info.reference_fa
    pipe.dict = info.add_to_pipe('dict')
    step_names = []
    tmp_out_prefix = info.sample_info[normal].sample_dir[0] + '/analysis/tmp'
    pipe.temp_dir = [tmp_out_prefix]
    #  =================
    #  Merge VCFs
    #  =================
    step_names.append('gatk4_merge_sort_vcf')
    if not normal in info.vcfs_to_merge:
        make_filenames(info, normal)
    pipe.temp_chrom_vcfs = info.vcfs_to_merge[normal]
    pipe.temp_chrom_vcfs_list = ' '.join(info.vcfs_to_merge[normal])
    pipe.haplotypecaller_dir = [info.sample_info[normal].sample_dir[0] + '/analysis/']
    pipe.haplotypecaller_vcf = [pipe.haplotypecaller_dir[0] + '/' + normal + '.haplotypeCalls.er.raw.vcf'] # change to cause gatk to output compressed (after testing)
    pipe.sorted_vcf = list(pipe.haplotypecaller_vcf)
    pipe.sorted_vcf_idx = [pipe.haplotypecaller_dir[0] + '/' + normal + '.haplotypeCalls.er.raw.vcf.idx']
    #  =================
    #  Compress files
    #  =================
    step_names.append('compress_vcf')
    pipe.vcf = list(pipe.sorted_vcf)
    pipe.vcf_compressed = [pipe.sorted_vcf[0] + '.gz']
    pipe.vcf_compressed_index = [pipe.sorted_vcf[0] + '.gz.tbi']
    step_names.append('index_vcf')
    #  =================
    #  Genotype (both mouse and human)
    #  =================
    step_names.append('gentotype_gvcfs')
    pipe.haplotypecaller_geno_vcf = [tmp_out_prefix + '/' + normal + '.genotypeGVCFs.vcf']
    if info.genome_templates[info.reference]['organism'] == 'Human':
        #  =================
        #  Recalibration
        #  =================
        pipe.recal_snp = [tmp_out_prefix + '/' + normal + '.recalibrate_SNP.recal']
        pipe.tranches_snp = [tmp_out_prefix + '/' + normal + '.recalibrate_SNP.tranches']
        pipe.recalibrate_plots = [tmp_out_prefix + '/' + normal + '.recalibrate_SNP_plots.R']
        step_names.append('recal_vcfs_snp')
        pipe.dbsnp = [info.genome_templates[info.reference]['hc_files']['dbsnp']]
        pipe.omni = [info.genome_templates[info.reference]['hc_files']['omni']]
        pipe.hapmap = [info.genome_templates[info.reference]['hc_files']['hapmap']]
        pipe.onekG = [info.genome_templates[info.reference]['hc_files']['onekG']]
        step_names.append('recal_vcfs_indel')
        pipe.mills = [info.genome_templates[info.reference]['hc_files']['mills']]
        pipe.recal_indel = [tmp_out_prefix + '/' + normal + '.recalibrate_INDEL.recal']
        pipe.tranches_indel = [tmp_out_prefix + '/' + normal + '.recalibrate_INDEL.tranches']
        pipe.recalibrate_plots_indel = [tmp_out_prefix + '/' + normal + '.recalibrate_INDEL_plots.R']
        #  =================
        #  Apply Recalibration
        #  =================
        step_names.append('apply_recal')
        pipe.recal = list(pipe.recal_snp)
        pipe.tranches = list(pipe.tranches_snp)
        pipe.haplotypecaller_geno_vcf_apply = list(pipe.haplotypecaller_geno_vcf)
        pipe.haplotypecaller_geno_vcf_apply_snp_indel = [tmp_out_prefix + '/' + normal + '.SNP.apply_vqsr.vcf']
        pipe.mode = 'SNP'
        pipeline_steps += pipe.make_chain(step_names=step_names,
                                          sample=normal,
                                          info=info)
        step_names = ['apply_recal']
        pipe.recal = list(pipe.recal_indel)
        pipe.tranches = list(pipe.tranches_indel)
        pipe.haplotypecaller_geno_vcf_apply = list(pipe.haplotypecaller_geno_vcf_apply_snp_indel)
        pipe.haplotypecaller_geno_vcf_apply_snp_indel = [tmp_out_prefix + '/' + normal + '.SNP.INDEL.apply_vqsr.vcf']
        pipe.mode = 'INDEL'
        #  =================
        #  Filter VCF
        #  =================
        step_names.append('var_filter')
        pipe.haplotypecaller_dir = [info.sample_info[normal].sample_dir[0] + '/variants/']
        pipe.haplotypecaller_recal_vcf = [pipe.haplotypecaller_dir[0] + '/' + normal + '.recalibrated.haplotypeCalls.vcf']
        #  =================
        #  Compress files
        #  =================
        step_names.append('compress_vcf')
        pipe.vcf = list(pipe.haplotypecaller_recal_vcf)
        pipe.vcf_compressed = [pipe.haplotypecaller_recal_vcf[0] + '.gz']
        pipe.vcf_compressed_index = [pipe.haplotypecaller_recal_vcf[0] + '.gz.tbi']
        step_names.append('index_vcf')
    #  =================
    #  Normalize files (both mouse and human)
    #  =================
    step_names.append('vcf_norm')
    if info.genome_templates[info.reference]['organism'] == 'Human':
        new_script_file = False
        pipe.haplotypecaller_norm_vcf = [pipe.haplotypecaller_dir[0] + '/' + normal + '.recalibrated.haplotypeCalls.norm.vcf.gz']
    elif info.genome_templates[info.reference]['organism'] == 'Mouse':
        new_script_file = True
        pipe.haplotypecaller_recal_vcf = list(pipe.haplotypecaller_geno_vcf)
        pipe.haplotypecaller_norm_vcf = [pipe.haplotypecaller_dir[0] + '/' + normal + '.haplotypeCalls.norm.vcf.gz']
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=normal,
                                      new_script_file=new_script_file,
                                      info=info)
    step_names = ['index_vcf']
    pipe.vcf_compressed = list(pipe.haplotypecaller_norm_vcf)
    pipe.vcf_compressed_index = [pipe.haplotypecaller_norm_vcf[0] + '.tbi']
    # =====================
    #  summarize variants
    # =====================
    if info.genome_templates[info.reference]['organism'] == 'Human':
        step_names.append('var_eval')
        pipe.var_report = [pipe.haplotypecaller_dir[0] + '/' + normal + '.VariantEval.report.jg.txt']
        step_names.append('var_sum')
        pipe.var_summary = [pipe.haplotypecaller_dir[0] + '/' + normal + '.VariantEval.summary.jg.txt']
    elif info.genome_templates[info.reference]['organism'] == 'Mouse':
        # =====================
        #  Filter non-germline Mouse for BAF
        # =====================
        step_names.append('filter_for_germ')
        pipe.filter_for_germ = parent_dir + '/postprocess/filter_for_germ.py'
        pipe.haplotypecaller_norm_germ_vcf = [pipe.haplotypecaller_dir[0] + '/' + normal + '.haplotypeCalls.norm.germ.vcf.gz']
        pipe.dbsnp = [info.genome_templates[info.reference]['dbsnp']]
    else:
        log.error('Post processing is only supported for mouse and human currently')
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=normal,
                                      new_script_file=False,
                                      info=info)
    return pipeline_steps, len(info.normals)


def annotate_hap(info, pipeline_steps, sample):
    '''
       Annotate VCF files.
    '''
    normal = sample
    if info.genome_templates[info.reference]['organism'] == 'Human':
        norm_ext = '.recalibrated.haplotypeCalls.norm.vcf.gz'
    elif info.genome_templates[info.reference]['organism'] == 'Mouse':
        norm_ext = '.haplotypeCalls.norm.germ.vcf.gz'
    else:
        log.error('Post processing is only supported for mouse and human currently')
    step_names = []
    tool = 'annotated'
#    haplotypecaller_version = info.get_software_version('haplotypecaller')
    type = '' # either .snv, .indel or ''
    pipe.reference_fa = info.reference_fa
    #  =================
    #  Get filenames
    #  =================
    if info.resolve_haplotypecaller:
        haplotypecaller_dir_in = [info.sample_info[normal].sample_dir_in[0] + '/variants/']
        haplotypecaller_norm_vcf = [haplotypecaller_dir_in[0] + '/' + normal + norm_ext]
        pipe.haplotypecaller_norm_vcf = info.resolve_input_path(haplotypecaller_norm_vcf)
    else:
        pipe.haplotypecaller_norm_vcf = [pipe.haplotypecaller_dir[0] + '/' + normal + norm_ext]
    pipe.haplotypecaller_dir = [info.sample_info[normal].sample_dir[0] + '/variants/']
    pipe.temp_dir = [pipe.haplotypecaller_dir[0] + '/tmp/']
    pipe.haplotypecaller_vcf = list(pipe.haplotypecaller_norm_vcf)
    pipe.VEP_version = info.genome_templates[info.reference]['annotation']['VEP_version']
    pipe.cacheDir = ['/gpfs/commons/resources/ensembl_vep']
    pipe.vep_fastaReference = [info.genome_templates[info.reference]['annotation']['vep_fastaReference']]
    pipe.pluginDir = ['/gpfs/commons/resources/vep_pipeline_custom/Plugins']
    # ================
    # final VCF annotating and downsampling
    # ================
    pipe.fathmm_py = [parent_dir + '/postprocess/fathmm.py']
    pipe.vcf_compressed = list(pipe.haplotypecaller_vcf)
    if info.genome_templates[info.reference]['organism'] == 'Mouse':
        pipe.vcf_annotated = [pipe.haplotypecaller_dir[0] + '/' + normal + '.haplotypeCalls.norm.annotated.vcf']
        pipe.vcf_annotated_vep = list(pipe.vcf_annotated)
        step_names.append('germ_vep_mouse')
        pipe.random_filter = parent_dir + '/postprocess/filter_baf_mouse.py'
        pipe.vcf_annotated_downsample_vep = pipe.vcf_annotated = [pipe.haplotypecaller_dir[0] + '/' + normal + '.haplotypeCalls.norm.annotated.downsample.vcf']
        pipe.cosmic_census = [info.genome_templates[info.reference]['cosmic_census']]
        step_names.append('random_filter')
    elif info.genome_templates[info.reference]['organism'] == 'Human':
        pipe.vcf_annotated = [pipe.haplotypecaller_dir[0] + '/' + normal + '.recalibrated.haplotypeCalls.norm.annotated.vcf']
        pipe.vcf_annotated_vep = [pipe.temp_dir[0] + '/' + normal + '.v' + info.pipeline_version + '.vep.annotated.vcf']
        #  =================
        #  Human steps
        #  =================
        step_names.append('germ_vep')
        pipe.vep_caddSnp = [info.genome_templates[info.reference]['annotation']['vep_caddSnp']]
        pipe.vep_caddIndel = [info.genome_templates[info.reference]['annotation']['vep_caddIndel']]
        pipe.vep_gnomadExomes = [info.genome_templates[info.reference]['annotation']['vep_gnomadExomes']]
        pipe.vep_gnomadGenomes = [info.genome_templates[info.reference]['annotation']['vep_gnomadGenomes']]
        pipe.vep_clinvarXMLTrait = [info.genome_templates[info.reference]['annotation']['vep_clinvarXMLTrait']]
        pipe.vep_omim = [info.genome_templates[info.reference]['annotation']['vep_omim']]
        pipe.cosmic_coding = [info.genome_templates[info.reference]['cosmic_coding']]
        pipe.cosmic_noncoding = [info.genome_templates[info.reference]['cosmic_noncoding']]
        pipe.cosmic_census = [info.genome_templates[info.reference]['cosmic_census']]
        pipe.phylop100 = [info.genome_templates[info.reference]['phylop100']]
        pipe.phastcons100 = [info.genome_templates[info.reference]['phastcons100']]
        pipe.clinvarXMLDisease = [info.genome_templates[info.reference]['clinvarXMLDisease']]
        pipe.acmg = [info.genome_templates[info.reference]['acmg']]
        pipe.pgx = [info.genome_templates[info.reference]['pgx']]
        pipe.ar_extended = [info.genome_templates[info.reference]['ar_extended']]
        pipe.revel = [info.genome_templates[info.reference]['revel']]
        pipe.ccrs = [info.genome_templates[info.reference]['ccrs']]
        pipe.mitimpact = [info.genome_templates[info.reference]['mitimpact']]
        pipe.mtFuncLoc = [info.genome_templates[info.reference]['mtFuncLoc']]
        pipe.mitomapPolymorphisms = [info.genome_templates[info.reference]['mitomapPolymorphisms']]
        pipe.mitomapDisease = [info.genome_templates[info.reference]['mitomapDisease']]
        pipe.vcf_annotated_cancer_gene_census = [pipe.temp_dir[0] + '/' + normal + '.v' + info.pipeline_version + '.cosmic_census.vep.annotated.vcf']
        pipe.add_cancer_gene_census = parent_dir + '/postprocess/add_cancer_gene_census.py'
        step_names.append('add_cosmic')
        #        pipe.add_civic =  parent_dir + '/postprocess/add_civic.py'
        #        pipe.vcf_annotated_civic = [pipe.temp_dir[0] + '/' + normal + '.v' + info.pipeline_version + '.civic.vep.annotated.vcf']
        #        step_names.append('add_civic')
        pipe.genome = info.reference
        step_names.append('add_cancer_resistance_mutations')
        pipe.cancer_resistance_mutations = [info.genome_templates[info.reference]['cancer_resistance_mutations']]
        pipe.vcf_annotated_resistance = [pipe.temp_dir[0] + '/' + normal + '.v' + info.pipeline_version + '.resistance.vep.annotated.vcf']
        pipe.add_cancer_resistance_mutations = parent_dir + '/postprocess/add_cancer_resistance_mutations.py'
        step_names.append('annotate_id')
        pipe.annotate_id = parent_dir + '/postprocess/annotate_id.py'
        pipe.vcf_annotated_id = [pipe.temp_dir[0] + '/' + normal + '.v' + info.pipeline_version + '.id.vep.annotated.vcf']
        #        pipe.vcf_annotated_id = [pipe.temp_dir[0] + '/' + normal + '.v' + info.pipeline_version + '.id.vep.annotated.vcf']
        #        step_names.append('chasmplus')
        #        pipe.chasmplus_version = info.genome_templates[info.reference]['annotation']['chasmplus_version']
        #        pipe.vcf_annotated_chasmplus = [pipe.temp_dir[0] + '/' + normal + '.v' + info.pipeline_version + '.chasmplus.vep.annotated.vcf']
        #        pipe.out_basename = os.path.basename(pipe.vcf_annotated_chasmplus[0])
        step_names.append('rename_csq_vcf')
        pipe.rename_csq_vcf = parent_dir + '/postprocess/rename_csq_vcf.py'
        pipe.vcf_csq_renamed = list(pipe.vcf_annotated)
    pipeline_steps += pipe.make_chain(step_names=step_names,
                                      sample=normal,
                                      info=info)
    return pipeline_steps, len(info.normals)


def run_pipeline(info):
    '''
        Function to run test workflow for Strelka2 from kancero.
    '''
    info.resolve_haplotypecaller = False
    if not 'haplotypecaller_post' in info.run_steps:
        info.resolve_haplotypecaller = True
    info.resolve_haplotypecaller_annot = False
    if not 'annotate_hap' in info.run_steps:
        info.resolve_haplotypecaller_annot = True
    pipeline_steps = info.pipeline_steps
    prior_segments = ['prep_flowcell', 'dna_qc']
    #    prior_segments = ['prep_flowcell', 'merge', 'dna_qc'] # merge can be confused with later merges
    info.vcfs_to_merge = {}
    info.tumors = [tumor for tumor, normal in info.pairs]
    for tumor in info.tumors:
        info.pipe_name = 'ichor_prep'
        if not info.high_mem:
            info.cores = 2
            info.h_vmem = '12G'
        else:
            info.cores = 2
            info.h_vmem = '32G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=ichor_prep,
                                             prior_segments=prior_segments,
                                             sample=tumor,
                                             pipeline_steps=pipeline_steps)
        info.pipe_name = 'ichor_cna'
        if not info.high_mem:
            info.cores = 2
            info.h_vmem = '12G'
        else:
            info.cores = 2
            info.h_vmem = '32G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=ichor_cna,
                                             prior_segments=prior_segments + ['ichor_prep'],
                                             sample=tumor,
                                             pipeline_steps=pipeline_steps)
    info.normals = [normal for tumor, normal in info.pairs]
    for normal in set(info.normals):
        info.pipe_name = 'haplotypecaller'
        if not info.high_mem:
            info.cores = 2
            info.h_vmem = '12G'
        else:
            info.cores = 4
            info.h_vmem = '32G'
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=haplotypecaller,
                                             prior_segments=prior_segments,
                                             sample=normal,
                                             pipeline_steps=pipeline_steps)
#        if info.genome_templates[info.reference]['organism'] == 'Human':
        info.pipe_name = 'haplotypecaller_post'
        if not info.high_mem:
            info.cores = 4
            info.h_vmem = '32G'
        else:
            info.cores = 6
            info.h_vmem = '48G'
        prior_run_steps = prior_segments + ['haplotypecaller']
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                          filenamer=haplotypecaller_post,
                                          prior_segments=prior_run_steps,
                                          sample=normal,
                                          pipeline_steps=pipeline_steps)
        info.pipe_name = 'annotate_hap'
        if not info.high_mem:
            info.cores = 4
        else:
            info.cores = 4
        if info.library == 'WGS':
            if info.genome_templates[info.reference]['organism'] == 'Human':
                if not info.high_mem:
                    info.h_vmem = '28G'
                else:
                    info.h_vmem = '48G' # 32 failed on many cell line WGS projects
            else:
                info.h_vmem = '80G' # 48 failed on mouse WGS projects
        else:
            info.h_vmem = '28G'
        prior_run_steps = prior_segments + ['haplotypecaller', 'haplotypecaller_post', 'baf']
        pipeline_steps = pipe.make_pipelines(info, pipe_segment='annotate_hap',
                                           filenamer=annotate_hap,
                                           prior_segments=prior_run_steps,
                                           sample=normal,
                                           pipeline_steps=pipeline_steps)
    for pair_name in set(info.pair_names):
#        if info.genome_templates[info.reference]['organism'] == 'Human':
        info.pipe_name = 'ascat'
        info.cores = 2
        if not info.high_mem:
            info.h_vmem = '12G'
        else:
            info.h_vmem = '24G'
        prior_run_steps = prior_segments
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=ascat,
                                             prior_segments=prior_run_steps,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)
        
        info.pipe_name = 'baf'
        info.cores = 1
        if not info.high_mem:
            info.h_vmem = '12G'
        else:
            info.h_vmem = '24G'
        prior_run_steps = prior_segments + ['haplotypecaller', 'haplotypecaller_post', 'annotate_hap']
        pipeline_steps = pipe.make_pipelines(info, pipe_segment=info.pipe_name,
                                             filenamer=baf,
                                             prior_segments=prior_run_steps,
                                             sample=pair_name,
                                             pipeline_steps=pipeline_steps)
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
